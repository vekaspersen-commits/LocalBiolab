use std::path::PathBuf;

use eframe::egui;
#[cfg(target_os = "windows")]
use raw_window_handle::{HasWindowHandle, RawWindowHandle};
use wry::{
    dpi::{PhysicalPosition, PhysicalSize},
    Rect, WebContext, WebView, WebViewBuilder,
};

#[cfg(target_os = "windows")]
extern "system" {
    fn SetFocus(hwnd: isize) -> isize;
}

const VIEWER_BASE_URL: &str = "http://127.0.0.1:8765/api/viewer/structure";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WebViewSlot {
    /// Embedded native WebView owns the viewport (staying live during resize).
    Active,
    /// Native child WebView is unavailable (e.g., headless tests); caller may use fallback viewer.
    Unavailable,
}

fn percent_encode(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for byte in input.bytes() {
        match byte {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' => {
                out.push(byte as char);
            }
            _ => {
                out.push_str(&format!("%{byte:02X}"));
            }
        }
    }
    out
}

fn webview_data_dir() -> Option<PathBuf> {
    #[cfg(target_os = "windows")]
    {
        if let Some(local) = std::env::var_os("LOCALAPPDATA") {
            let dir = PathBuf::from(local).join("LocalBiolab").join("webview2");
            let _ = std::fs::create_dir_all(&dir);
            return Some(dir);
        }
    }
    #[cfg(not(target_os = "windows"))]
    {
        if let Some(home) = std::env::var_os("HOME") {
            let dir = PathBuf::from(home)
                .join(".cache")
                .join("localbiolab")
                .join("webview");
            let _ = std::fs::create_dir_all(&dir);
            return Some(dir);
        }
    }
    None
}

fn physical_rect(rect: egui::Rect, pixels_per_point: f32) -> (i32, i32, u32, u32) {
    let ppp = if pixels_per_point.is_finite() && pixels_per_point > 0.0 {
        pixels_per_point
    } else {
        1.0
    };
    let x = (rect.min.x * ppp).round() as i32;
    let y = (rect.min.y * ppp).round() as i32;
    let w = (rect.width().max(1.0) * ppp).round().max(1.0) as u32;
    let h = (rect.height().max(1.0) * ppp).round().max(1.0) as u32;
    (x, y, w, h)
}

fn clipped_physical_rect(
    rect: egui::Rect,
    viewport_rect: egui::Rect,
    pixels_per_point: f32,
) -> Option<(i32, i32, u32, u32)> {
    let clipped = rect.intersect(viewport_rect);
    if !clipped.is_positive()
        || !clipped.min.x.is_finite()
        || !clipped.min.y.is_finite()
        || !clipped.width().is_finite()
        || !clipped.height().is_finite()
        || clipped.width() < 8.0
        || clipped.height() < 8.0
    {
        return None;
    }
    let ppp = if pixels_per_point.is_finite() && pixels_per_point > 0.0 {
        pixels_per_point
    } else {
        1.0
    };
    let max_x = ((viewport_rect.max.x * ppp).floor() as i32).max(1);
    let max_y = ((viewport_rect.max.y * ppp).floor() as i32).max(1);
    let (mut px, mut py, mut pw, mut ph) = physical_rect(clipped, ppp);
    px = px.clamp(0, max_x.saturating_sub(1));
    py = py.clamp(0, max_y.saturating_sub(1));
    pw = pw.min((max_x - px).max(1) as u32);
    ph = ph.min((max_y - py).max(1) as u32);
    Some((px, py, pw, ph))
}

fn to_wry_rect(px: i32, py: i32, pw: u32, ph: u32) -> Rect {
    Rect {
        position: PhysicalPosition::new(px, py).into(),
        size: PhysicalSize::new(pw, ph).into(),
    }
}

#[derive(Default)]
pub struct StructureWebView {
    web_context: Option<WebContext>,
    webview: Option<WebView>,
    failed_reason: Option<String>,
    active_url: String,
    applied_bounds: Option<(i32, i32, u32, u32)>,
    visible: bool,
    shown_this_frame: bool,
    #[cfg(target_os = "windows")]
    parent_hwnd: Option<isize>,
    #[cfg(target_os = "linux")]
    gtk_ready: bool,
}

impl StructureWebView {
    pub fn is_visible(&self) -> bool {
        self.visible
    }

    pub fn restore_host_focus(&self) {
        #[cfg(target_os = "windows")]
        if let Some(hwnd) = self.parent_hwnd {
            if hwnd != 0 {
                // Return Win32 keyboard focus to the host eframe window once the
                // child WebView2 HWND yields focus, so egui TextEdit widgets type normally.
                unsafe {
                    SetFocus(hwnd);
                }
            }
        }
    }

    pub fn begin_frame(&mut self) {
        self.shown_this_frame = false;
        #[cfg(target_os = "linux")]
        if self.gtk_ready {
            while gtk::events_pending() {
                gtk::main_iteration_do(false);
            }
        }
    }

    pub fn end_frame(&mut self) {
        if !self.shown_this_frame && self.visible {
            if let Some(wv) = &self.webview {
                let _ = wv.set_visible(false);
            }
            self.visible = false;
            self.restore_host_focus();
        }
    }

    #[cfg(target_os = "linux")]
    fn ensure_linux_display(&mut self) -> Result<(), String> {
        if self.gtk_ready {
            return Ok(());
        }
        use gtk::prelude::DisplayExtManual;
        gtk::init().map_err(|e| format!("GTK init failed: {e}"))?;
        let display = gtk::gdk::Display::default()
            .ok_or_else(|| "No GDK display available for embedded WebView.".to_string())?;
        if display.backend().is_wayland() {
            return Err(
                "Wayland child WebView requires XWayland (WINIT_UNIX_BACKEND=x11).".to_string(),
            );
        }
        self.gtk_ready = true;
        Ok(())
    }

    /// Synchronize and display the embedded 3Dmol.js child WebView over `rect` clipped to
    /// `viewport_rect`. Keeps the live WebView visible while dragging/resizing and updates
    /// child bounds immediately while JS debounces backing WebGL resize.
    #[allow(clippy::too_many_arguments)]
    pub fn show(
        &mut self,
        egui_ctx: &egui::Context,
        frame: Option<&eframe::Frame>,
        rect: egui::Rect,
        viewport_rect: egui::Rect,
        pixels_per_point: f32,
        run_id: &str,
        rel_path: &str,
        is_dark: bool,
        popup_open: bool,
    ) -> WebViewSlot {
        let theme_q = if is_dark { "dark" } else { "light" };
        let url = format!(
            "{VIEWER_BASE_URL}?run={}&path={}&theme={theme_q}",
            percent_encode(run_id),
            percent_encode(rel_path),
        );
        self.show_url(egui_ctx, frame, rect, viewport_rect, pixels_per_point, &url, is_dark, popup_open)
    }

    /// Render a saved HTML report (e.g., fastp_report.html) inside the embedded child WebView.
    #[allow(clippy::too_many_arguments)]
    pub fn show_html_report(
        &mut self,
        egui_ctx: &egui::Context,
        frame: Option<&eframe::Frame>,
        rect: egui::Rect,
        viewport_rect: egui::Rect,
        pixels_per_point: f32,
        run_id: &str,
        rel_path: &str,
        is_dark: bool,
        popup_open: bool,
    ) -> WebViewSlot {
        let url = format!(
            "http://127.0.0.1:8765/api/runs/html?run={}&path={}",
            percent_encode(run_id),
            percent_encode(rel_path),
        );
        self.show_url(egui_ctx, frame, rect, viewport_rect, pixels_per_point, &url, is_dark, popup_open)
    }

    #[allow(clippy::too_many_arguments)]
    fn show_url(
        &mut self,
        _egui_ctx: &egui::Context,
        frame: Option<&eframe::Frame>,
        rect: egui::Rect,
        viewport_rect: egui::Rect,
        pixels_per_point: f32,
        url_str: &str,
        is_dark: bool,
        popup_open: bool,
    ) -> WebViewSlot {
        let Some(host_frame) = frame else {
            return WebViewSlot::Unavailable;
        };
        if self.failed_reason.is_some() {
            return WebViewSlot::Unavailable;
        }

        let Some(cur_bounds) = clipped_physical_rect(rect, viewport_rect, pixels_per_point) else {
            if let Some(wv) = &self.webview {
                if self.visible {
                    let _ = wv.set_visible(false);
                    self.visible = false;
                    self.restore_host_focus();
                }
            }
            self.shown_this_frame = false;
            return WebViewSlot::Active;
        };

        let (px, py, pw, ph) = cur_bounds;
        let url = url_str.to_string();

        #[cfg(target_os = "windows")]
        if self.parent_hwnd.is_none() {
            if let Ok(handle) = host_frame.window_handle() {
                if let RawWindowHandle::Win32(win32) = handle.as_raw() {
                    self.parent_hwnd = Some(win32.hwnd.get());
                }
            }
        }

        if self.webview.is_none() {
            #[cfg(target_os = "linux")]
            if let Err(err) = self.ensure_linux_display() {
                self.failed_reason = Some(err);
                return WebViewSlot::Unavailable;
            }

            let mut wctx = WebContext::new(webview_data_dir());
            let bg = if is_dark {
                (0x0F, 0x14, 0x1A, 0xFF)
            } else {
                (0xF8, 0xFA, 0xFC, 0xFF)
            };
            let built = WebViewBuilder::new_with_web_context(&mut wctx)
                .with_background_color(bg)
                .with_bounds(to_wry_rect(px, py, pw, ph))
                .with_url(&url)
                .with_visible(!popup_open)
                .build_as_child(host_frame);

            match built {
                Ok(wv) => {
                    self.active_url = url;
                    self.applied_bounds = Some(cur_bounds);
                    self.visible = !popup_open;
                    self.shown_this_frame = !popup_open;
                    self.web_context = Some(wctx);
                    self.webview = Some(wv);
                    return WebViewSlot::Active;
                }
                Err(err) => {
                    self.failed_reason = Some(err.to_string());
                    return WebViewSlot::Unavailable;
                }
            }
        }

        let Some(wv) = &self.webview else {
            return WebViewSlot::Unavailable;
        };

        if self.active_url != url {
            if wv.load_url(&url).is_ok() {
                self.active_url = url;
            }
            if self.applied_bounds != Some(cur_bounds)
                && wv.set_bounds(to_wry_rect(px, py, pw, ph)).is_ok()
            {
                self.applied_bounds = Some(cur_bounds);
            }
        } else if self.applied_bounds != Some(cur_bounds) {
            // Update child WebView bounds immediately on every frame where the host rect
            // changed; JS debounces WebGL backing resize so this call stays lightweight.
            if wv.set_bounds(to_wry_rect(px, py, pw, ph)).is_ok() {
                self.applied_bounds = Some(cur_bounds);
            }
        }

        let want_visible = !popup_open && pw >= 16 && ph >= 16;
        if self.visible != want_visible {
            let _ = wv.set_visible(want_visible);
            self.visible = want_visible;
            if !want_visible {
                self.restore_host_focus();
            }
        }
        self.shown_this_frame = want_visible;
        WebViewSlot::Active
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn percent_encode_preserves_unreserved_and_encodes_paths() {
        assert_eq!(
            percent_encode("autodock-gpu-1/top complexes.pdb"),
            "autodock-gpu-1%2Ftop%20complexes.pdb"
        );
    }

    #[test]
    fn physical_rect_scales_by_pixels_per_point() {
        let r = egui::Rect::from_min_size(egui::pos2(320.0, 100.0), egui::vec2(800.0, 600.0));
        assert_eq!(physical_rect(r, 1.5), (480, 150, 1200, 900));
    }

    #[test]
    fn clipped_physical_rect_never_exceeds_viewport() {
        let viewport = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(640.0, 480.0));
        let overhang = egui::Rect::from_min_size(egui::pos2(240.0, 90.0), egui::vec2(700.0, 500.0));
        let (px, py, pw, ph) =
            clipped_physical_rect(overhang, viewport, 1.5).expect("valid clipped rect");
        assert!(px >= 0 && py >= 0);
        assert!(px as u32 + pw <= 960);
        assert!(py as u32 + ph <= 720);
    }

    #[test]
    fn headless_show_returns_unavailable_cleanly() {
        let ctx = egui::Context::default();
        let mut wv = StructureWebView::default();
        wv.begin_frame();
        let r = egui::Rect::from_min_size(egui::pos2(10.0, 10.0), egui::vec2(400.0, 300.0));
        let vp = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(800.0, 600.0));
        assert_eq!(
            wv.show(&ctx, None, r, vp, 1.0, "run1", "node/out.pdb", true, false),
            WebViewSlot::Unavailable
        );
        wv.end_frame();
    }
}
