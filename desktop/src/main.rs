#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod api;
mod app;
mod dialogs;
mod graph;
mod icons;
mod models;
mod theme;
mod viewers;
mod webview;

use eframe::egui;

#[cfg(target_os = "windows")]
mod single_instance {
    use std::ffi::c_void;

    const ERROR_ALREADY_EXISTS: u32 = 183;
    const SW_RESTORE: i32 = 9;

    #[link(name = "kernel32")]
    extern "system" {
        fn CreateMutexW(
            lp_mutex_attributes: *const c_void,
            b_initial_owner: i32,
            lp_name: *const u16,
        ) -> *mut c_void;
        fn GetLastError() -> u32;
        fn CloseHandle(h_object: *mut c_void) -> i32;
    }

    #[link(name = "user32")]
    extern "system" {
        fn FindWindowW(lp_class_name: *const u16, lp_window_name: *const u16) -> *mut c_void;
        fn ShowWindow(h_wnd: *mut c_void, n_cmd_show: i32) -> i32;
        fn SetForegroundWindow(h_wnd: *mut c_void) -> i32;
    }

    fn to_wide(s: &str) -> Vec<u16> {
        s.encode_utf16().chain(std::iter::once(0)).collect()
    }

    pub struct Guard(*mut c_void);

    impl Drop for Guard {
        fn drop(&mut self) {
            if !self.0.is_null() {
                unsafe {
                    CloseHandle(self.0);
                }
            }
        }
    }

    pub fn acquire_or_focus() -> Option<Guard> {
        let name = to_wide("Local\\LocalBiolabDesktopSingleInstance");
        unsafe {
            let handle = CreateMutexW(std::ptr::null(), 0, name.as_ptr());
            if handle.is_null() {
                return Some(Guard(std::ptr::null_mut()));
            }
            if GetLastError() == ERROR_ALREADY_EXISTS {
                let title = to_wide("LocalBiolab");
                let hwnd = FindWindowW(std::ptr::null(), title.as_ptr());
                if !hwnd.is_null() {
                    ShowWindow(hwnd, SW_RESTORE);
                    SetForegroundWindow(hwnd);
                }
                CloseHandle(handle);
                return None;
            }
            Some(Guard(handle))
        }
    }
}

fn main() -> eframe::Result {
    #[cfg(target_os = "windows")]
    let _instance_guard = match single_instance::acquire_or_focus() {
        Some(g) => g,
        None => return Ok(()),
    };

    #[cfg(target_os = "linux")]
    if std::env::var_os("DISPLAY").is_some() && std::env::var_os("WINIT_UNIX_BACKEND").is_none() {
        std::env::set_var("WINIT_UNIX_BACKEND", "x11");
        std::env::set_var("GDK_BACKEND", "x11");
    }

    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("LocalBiolab")
            .with_icon(icons::app_window_icon())
            .with_inner_size([1360.0, 860.0])
            .with_min_inner_size([900.0, 600.0])
            .with_resizable(true)
            .with_minimize_button(true)
            .with_maximize_button(true),
        ..Default::default()
    };

    eframe::run_native(
        "LocalBiolab",
        options,
        Box::new(|cc| Ok(Box::new(app::LocalBiolabApp::new(cc)))),
    )
}
