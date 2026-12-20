#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod wsl;

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::sync::mpsc::{self, Receiver};
use std::thread;

use eframe::egui::{self, Color32, CornerRadius, RichText, Stroke, Vec2};
use wsl::{
    clear_preinstall_selection, detect_setup_state, has_preinstall_selection_file,
    install_selected_tools_in_wsl, launch_backend_and_desktop, provision_localbiolab_wsl,
    read_preinstall_selection, request_enable_wsl_admin, scan_local_tools, SetupEvent, SetupState,
    ToolCatalogItem,
};

const BG_SHELL: Color32 = Color32::from_rgb(12, 17, 22);
const BG_PANEL: Color32 = Color32::from_rgb(21, 28, 35);
const BG_INPUT: Color32 = Color32::from_rgb(15, 20, 26);
const BORDER: Color32 = Color32::from_rgb(36, 48, 59);
const INK: Color32 = Color32::from_rgb(234, 241, 240);
const INK_MUTED: Color32 = Color32::from_rgb(147, 166, 181);
const ACCENT: Color32 = Color32::from_rgb(16, 185, 129);
const WARN: Color32 = Color32::from_rgb(245, 158, 11);
const ERROR: Color32 = Color32::from_rgb(248, 113, 113);

fn app_window_icon() -> egui::IconData {
    const SIZE: usize = 64;
    let mut rgba = Vec::with_capacity(SIZE * SIZE * 4);
    let top = (32.0_f32, 18.0_f32);
    let left = (18.0_f32, 43.0_f32);
    let right = (46.0_f32, 43.0_f32);

    fn dist_seg(px: f32, py: f32, x1: f32, y1: f32, x2: f32, y2: f32) -> f32 {
        let dx = x2 - x1;
        let dy = y2 - y1;
        let l2 = dx * dx + dy * dy;
        if l2 == 0.0 {
            return (px - x1).hypot(py - y1);
        }
        let t = (((px - x1) * dx + (py - y1) * dy) / l2).clamp(0.0, 1.0);
        (px - (x1 + t * dx)).hypot(py - (y1 + t * dy))
    }

    for y in 0..SIZE {
        for x in 0..SIZE {
            let px = x as f32 + 0.5;
            let py = y as f32 + 0.5;
            let qx = (px - 32.0).abs() - 18.0;
            let qy = (py - 32.0).abs() - 18.0;
            let out = qx.max(0.0).hypot(qy.max(0.0)) + qx.max(qy).min(0.0) - 10.0;
            if out > 0.6 {
                rgba.extend_from_slice(&[0, 0, 0, 0]);
                continue;
            }
            let d_nodes = (px - top.0)
                .hypot(py - top.1)
                .min((px - left.0).hypot(py - left.1))
                .min((px - right.0).hypot(py - right.1));
            let (r, g, b) = if d_nodes <= 2.6 {
                (0x34, 0xD3, 0x99)
            } else if d_nodes <= 6.2
                || dist_seg(px, py, left.0, left.1, top.0, top.1) <= 1.8
                || dist_seg(px, py, top.0, top.1, right.0, right.1) <= 1.8
            {
                (0x10, 0xB9, 0x81)
            } else if dist_seg(px, py, left.0, left.1, right.0, right.1) <= 1.4 {
                (0x0C, 0x7C, 0x58)
            } else {
                (0x13, 0x1B, 0x22)
            };
            let a = ((0.6 - out).clamp(0.0, 1.0) * 255.0) as u8;
            rgba.extend_from_slice(&[r, g, b, a]);
        }
    }

    egui::IconData {
        rgba,
        width: SIZE as u32,
        height: SIZE as u32,
    }
}

fn resolve_install_dir() -> PathBuf {
    std::env::current_exe()
        .ok()
        .and_then(|p| p.parent().map(|d| d.to_path_buf()))
        .unwrap_or_else(|| PathBuf::from("."))
}

enum LaunchMsg {
    DesktopStarted,
    Finished(Result<(), String>),
}

struct LauncherApp {
    install_dir: PathBuf,
    forwarded_args: Vec<String>,
    state: SetupState,
    busy: bool,
    launching: bool,
    desktop_hidden: bool,
    step_text: String,
    progress: f32,
    error_text: Option<String>,
    info_text: Option<String>,
    show_logs: bool,
    logs: Vec<String>,
    tool_catalog: Vec<ToolCatalogItem>,
    selected_tools: BTreeSet<String>,
    tool_filter: String,
    show_tool_picker: bool,
    installing_tools: bool,
    setup_rx: Option<Receiver<SetupEvent>>,
    launch_rx: Option<Receiver<LaunchMsg>>,
    close_on_next_frame: bool,
}

impl LauncherApp {
    fn new(cc: &eframe::CreationContext<'_>, force_setup: bool, forwarded_args: Vec<String>) -> Self {
        let mut visuals = egui::Visuals::dark();
        visuals.panel_fill = BG_SHELL;
        visuals.window_fill = BG_PANEL;
        visuals.widgets.noninteractive.bg_fill = BG_PANEL;
        visuals.widgets.inactive.bg_fill = BG_INPUT;
        visuals.widgets.hovered.bg_fill = Color32::from_rgb(30, 41, 51);
        visuals.widgets.active.bg_fill = ACCENT;
        visuals.selection.bg_fill = ACCENT;
        cc.egui_ctx.set_visuals(visuals);

        let install_dir = resolve_install_dir();
        let state = detect_setup_state();
        let pending_preinstall = has_preinstall_selection_file(&install_dir);
        let show_tool_picker = force_setup || pending_preinstall || state != SetupState::Ready;
        let (tool_catalog, selected_tools) = if show_tool_picker {
            let catalog = scan_local_tools(&install_dir);
            let selected = read_preinstall_selection(&install_dir, &catalog);
            (catalog, selected)
        } else {
            (Vec::new(), BTreeSet::new())
        };
        let mut app = Self {
            install_dir,
            forwarded_args,
            state,
            busy: false,
            launching: false,
            desktop_hidden: false,
            step_text: match state {
                SetupState::WslUnavailable => {
                    "Windows Subsystem for Linux (WSL2) needs to be enabled.".into()
                }
                SetupState::DistroMissing => {
                    "Ready to create your isolated LocalBiolab Linux environment.".into()
                }
                SetupState::DistroNeedsBootstrap => {
                    "Ready to finish installing Python & Pixi inside LocalBiolab.".into()
                }
                SetupState::Ready => {
                    if pending_preinstall {
                        "Environment ready — review your selected tools to pre-install before launching.".into()
                    } else {
                        "Starting LocalBiolab workbench...".into()
                    }
                }
            },
            progress: 0.0,
            error_text: None,
            info_text: None,
            show_logs: false,
            logs: Vec::new(),
            tool_catalog,
            selected_tools,
            tool_filter: String::new(),
            show_tool_picker,
            installing_tools: false,
            setup_rx: None,
            launch_rx: None,
            close_on_next_frame: false,
        };

        if !force_setup && state == SetupState::Ready && !pending_preinstall {
            if single_instance::desktop_already_running() {
                single_instance::focus_existing_windows();
                app.close_on_next_frame = true;
            } else {
                app.start_desktop_launch(cc.egui_ctx.clone());
            }
        }
        app
    }

    fn start_provisioning(&mut self) {
        if self.busy || self.launching {
            return;
        }
        self.busy = true;
        self.installing_tools = false;
        self.error_text = None;
        self.info_text = None;
        self.progress = 0.02;
        self.logs.clear();
        self.step_text = "Starting LocalBiolab environment setup...".into();

        let (tx, rx) = mpsc::channel();
        self.setup_rx = Some(rx);
        thread::spawn(move || {
            let res = provision_localbiolab_wsl(&tx);
            let _ = tx.send(SetupEvent::Finished(res));
        });
    }

    fn start_tool_installs(&mut self, ctx: egui::Context) {
        if self.busy || self.launching {
            return;
        }
        let ids: Vec<String> = self
            .tool_catalog
            .iter()
            .filter(|t| self.selected_tools.contains(&t.id))
            .map(|t| t.id.clone())
            .collect();
        clear_preinstall_selection(&self.install_dir);
        if ids.is_empty() {
            self.start_desktop_launch(ctx);
            return;
        }
        self.busy = true;
        self.installing_tools = true;
        self.error_text = None;
        self.info_text = None;
        self.progress = 0.02;
        self.logs.clear();
        self.step_text = format!("Installing {} selected tool(s)...", ids.len());

        let dir = self.install_dir.clone();
        let (tx, rx) = mpsc::channel();
        self.setup_rx = Some(rx);
        thread::spawn(move || {
            let res = install_selected_tools_in_wsl(&dir, &ids, &tx);
            let _ = tx.send(SetupEvent::Finished(res));
        });
    }

    fn start_desktop_launch(&mut self, ctx: egui::Context) {
        if self.launching {
            return;
        }
        if single_instance::desktop_already_running() {
            single_instance::focus_existing_windows();
            self.close_on_next_frame = true;
            return;
        }
        self.launching = true;
        self.error_text = None;
        self.step_text = "Starting LocalBiolab backend & opening workbench...".into();
        let (tx, rx) = mpsc::channel();
        self.launch_rx = Some(rx);
        let dir = self.install_dir.clone();
        let args = self.forwarded_args.clone();
        thread::spawn(move || {
            let tx_started = tx.clone();
            let ctx_started = ctx.clone();
            let res = launch_backend_and_desktop(&dir, &args, move || {
                let _ = tx_started.send(LaunchMsg::DesktopStarted);
                ctx_started.request_repaint();
            });
            let _ = tx.send(LaunchMsg::Finished(res));
            ctx.request_repaint();
        });
    }

    fn poll_channels(&mut self, ctx: &egui::Context) {
        let mut finished_setup: Option<Result<(), String>> = None;
        if let Some(rx) = &self.setup_rx {
            while let Ok(ev) = rx.try_recv() {
                match ev {
                    SetupEvent::Step(msg) => self.step_text = msg,
                    SetupEvent::Progress(p) => self.progress = p.clamp(0.0, 1.0),
                    SetupEvent::Log(line) => {
                        if self.logs.len() >= 400 {
                            self.logs.remove(0);
                        }
                        self.logs.push(line);
                    }
                    SetupEvent::Finished(res) => {
                        finished_setup = Some(res);
                    }
                }
            }
        }
        if let Some(res) = finished_setup {
            self.setup_rx = None;
            self.busy = false;
            let was_tool_install = self.installing_tools;
            self.installing_tools = false;
            match res {
                Ok(()) => {
                    self.state = SetupState::Ready;
                    if !was_tool_install && !self.selected_tools.is_empty() {
                        self.start_tool_installs(ctx.clone());
                    } else if !was_tool_install && self.show_tool_picker && !self.tool_catalog.is_empty() {
                        self.step_text = "Environment ready! Select any tools to pre-install below, or click Launch LocalBiolab.".into();
                    } else {
                        self.start_desktop_launch(ctx.clone());
                    }
                }
                Err(err) => {
                    self.error_text = Some(err);
                    self.show_logs = true;
                    self.state = detect_setup_state();
                }
            }
        }

        let mut finished_launch: Option<Result<(), String>> = None;
        if let Some(rx) = &self.launch_rx {
            while let Ok(msg) = rx.try_recv() {
                match msg {
                    LaunchMsg::DesktopStarted => {
                        self.desktop_hidden = true;
                        ctx.send_viewport_cmd(egui::ViewportCommand::Visible(false));
                    }
                    LaunchMsg::Finished(res) => {
                        finished_launch = Some(res);
                    }
                }
            }
        }
        if let Some(res) = finished_launch {
            self.launch_rx = None;
            self.launching = false;
            match res {
                Ok(()) => {
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                }
                Err(err) => {
                    if self.desktop_hidden {
                        self.desktop_hidden = false;
                        ctx.send_viewport_cmd(egui::ViewportCommand::Visible(true));
                    }
                    self.error_text = Some(err);
                }
            }
        }

        if (self.busy || self.launching) && !self.desktop_hidden {
            ctx.request_repaint_after(std::time::Duration::from_millis(80));
        }
    }
}

impl eframe::App for LauncherApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        if self.close_on_next_frame {
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            return;
        }
        self.poll_channels(ctx);
        if self.close_on_next_frame || self.desktop_hidden {
            if self.close_on_next_frame {
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            return;
        }

        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(BG_SHELL).inner_margin(24.0))
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("LocalBiolab").size(22.0).strong().color(INK));
                    ui.add_space(8.0);
                    let badge_col = match self.state {
                        SetupState::Ready => ACCENT,
                        SetupState::WslUnavailable => WARN,
                        SetupState::DistroMissing | SetupState::DistroNeedsBootstrap => ACCENT,
                    };
                    let badge_txt = match self.state {
                        SetupState::Ready => "Ready",
                        SetupState::WslUnavailable => "Step 1: Enable WSL2",
                        SetupState::DistroMissing | SetupState::DistroNeedsBootstrap => {
                            "First-Time Setup"
                        }
                    };
                    egui::Frame::new()
                        .fill(BG_PANEL)
                        .stroke(Stroke::new(1.0_f32, badge_col))
                        .corner_radius(CornerRadius::same(4))
                        .inner_margin(egui::Margin::symmetric(8, 3))
                        .show(ui, |ui| {
                            ui.label(RichText::new(badge_txt).size(11.5).color(badge_col));
                        });
                });

                ui.add_space(6.0);
                ui.label(
                    RichText::new(
                        "One-click setup for your isolated bioinformatics workspace (WSL2 + Python + Pixi). Individual bioinformatics tools stay lightweight and install on demand inside the app.",
                    )
                    .size(13.0)
                    .color(INK_MUTED),
                );
                ui.add_space(16.0);

                egui::Frame::new()
                    .fill(BG_PANEL)
                    .stroke(Stroke::new(1.0_f32, BORDER))
                    .corner_radius(CornerRadius::same(6))
                    .inner_margin(16.0)
                    .show(ui, |ui| {
                        ui.set_min_width(ui.available_width());
                        ui.label(RichText::new(&self.step_text).size(14.0).strong().color(INK));
                        ui.add_space(10.0);

                        if self.busy {
                            ui.add(
                                egui::ProgressBar::new(self.progress)
                                    .show_percentage()
                                    .animate(true),
                            );
                            ui.add_space(10.0);
                        } else if self.launching {
                            ui.horizontal(|ui| {
                                ui.spinner();
                                ui.add_space(6.0);
                                ui.label(
                                    RichText::new("Launching local Python core & desktop window...")
                                        .size(13.0)
                                        .color(INK_MUTED),
                                );
                            });
                            ui.add_space(8.0);
                        }

                        if let Some(info) = &self.info_text {
                            ui.label(RichText::new(info).size(12.5).color(WARN));
                            ui.add_space(8.0);
                        }
                        if let Some(err) = &self.error_text {
                            ui.label(RichText::new(err).size(12.5).color(ERROR));
                            ui.add_space(8.0);
                        }

                        if !self.busy && !self.launching {
                            ui.horizontal(|ui| {
                                match self.state {
                                    SetupState::WslUnavailable => {
                                        let btn = egui::Button::new(
                                            RichText::new("Enable WSL2 (Admin)")
                                                .size(13.5)
                                                .strong()
                                                .color(BG_SHELL),
                                        )
                                        .fill(ACCENT)
                                        .min_size(Vec2::new(180.0, 34.0));
                                        if ui.add(btn).clicked() {
                                            match request_enable_wsl_admin() {
                                                Ok(()) => {
                                                    self.state = detect_setup_state();
                                                    if self.state == SetupState::WslUnavailable {
                                                        self.info_text = Some(
                                                            "WSL2 was enabled. Please restart Windows once, then reopen LocalBiolab to finish setup."
                                                                .into(),
                                                        );
                                                    } else {
                                                        self.start_provisioning();
                                                    }
                                                }
                                                Err(e) => self.error_text = Some(e),
                                            }
                                        }
                                        if ui.button("Re-check WSL2").clicked() {
                                            self.state = detect_setup_state();
                                            self.error_text = None;
                                        }
                                    }
                                    SetupState::DistroMissing
                                    | SetupState::DistroNeedsBootstrap => {
                                        let btn = egui::Button::new(
                                            RichText::new("Set Up LocalBiolab Automatically")
                                                .size(13.5)
                                                .strong()
                                                .color(BG_SHELL),
                                        )
                                        .fill(ACCENT)
                                        .min_size(Vec2::new(235.0, 34.0));
                                        if ui.add(btn).clicked() {
                                            self.start_provisioning();
                                        }
                                    }
                                    SetupState::Ready => {
                                        let sel_count = self.selected_tools.len();
                                        let launch_lbl = if sel_count > 0 {
                                            format!("Install {sel_count} Tool(s) & Launch")
                                        } else {
                                            "Launch LocalBiolab".to_string()
                                        };
                                        let btn = egui::Button::new(
                                            RichText::new(launch_lbl)
                                                .size(13.5)
                                                .strong()
                                                .color(BG_SHELL),
                                        )
                                        .fill(ACCENT)
                                        .min_size(Vec2::new(190.0, 34.0));
                                        if ui.add(btn).clicked() {
                                            if sel_count > 0 {
                                                self.start_tool_installs(ctx.clone());
                                            } else {
                                                clear_preinstall_selection(&self.install_dir);
                                                self.start_desktop_launch(ctx.clone());
                                            }
                                        }
                                        if sel_count > 0 && ui.button("Skip Tools & Launch").clicked() {
                                            clear_preinstall_selection(&self.install_dir);
                                            self.start_desktop_launch(ctx.clone());
                                        }
                                        if ui.button("Repair Environment").clicked() {
                                            self.start_provisioning();
                                        }
                                    }
                                }
                            });
                        }
                    });

                if !self.tool_catalog.is_empty() && self.show_tool_picker {
                    ui.add_space(10.0);
                    egui::Frame::new()
                        .fill(BG_PANEL)
                        .stroke(Stroke::new(1.0_f32, BORDER))
                        .corner_radius(CornerRadius::same(6))
                        .inner_margin(12.0)
                        .show(ui, |ui| {
                            ui.set_min_width(ui.available_width());
                            ui.horizontal_wrapped(|ui| {
                                ui.label(
                                    RichText::new(format!(
                                        "Optional: Pre-install Tools ({} selected)",
                                        self.selected_tools.len()
                                    ))
                                    .size(13.0)
                                    .strong()
                                    .color(INK),
                                );
                                ui.add_enabled_ui(!self.busy && !self.launching, |ui| {
                                    if ui.small_button("Select All").clicked() {
                                        for item in &self.tool_catalog {
                                            if item.db_size_gb < 10.0 {
                                                self.selected_tools.insert(item.id.clone());
                                            }
                                        }
                                    }
                                    if ui.small_button("Clear").clicked() {
                                        self.selected_tools.clear();
                                    }
                                });
                                ui.add(
                                    egui::TextEdit::singleline(&mut self.tool_filter)
                                        .hint_text("Filter tools...")
                                        .desired_width(150.0),
                                );
                            });
                            ui.add_space(6.0);

                            let q = self.tool_filter.trim().to_ascii_lowercase();
                            let mut by_cat: BTreeMap<String, Vec<&ToolCatalogItem>> = BTreeMap::new();
                            for item in &self.tool_catalog {
                                if !q.is_empty()
                                    && !item.name.to_ascii_lowercase().contains(&q)
                                    && !item.id.to_ascii_lowercase().contains(&q)
                                    && !item.category.to_ascii_lowercase().contains(&q)
                                {
                                    continue;
                                }
                                by_cat.entry(item.category.clone()).or_default().push(item);
                            }

                            egui::ScrollArea::vertical()
                                .max_height(175.0)
                                .auto_shrink([false, false])
                                .show(ui, |ui| {
                                    ui.add_enabled_ui(!self.busy && !self.launching, |ui| {
                                        for (cat, items) in &by_cat {
                                            let cat_ids: Vec<String> = items
                                                .iter()
                                                .filter(|t| t.db_size_gb < 10.0)
                                                .map(|t| t.id.clone())
                                                .collect();
                                            let mut cat_all = !cat_ids.is_empty()
                                                && cat_ids
                                                    .iter()
                                                    .all(|id| self.selected_tools.contains(id));
                                            if ui
                                                .checkbox(
                                                    &mut cat_all,
                                                    RichText::new(format!("{cat} ({})", items.len()))
                                                        .strong()
                                                        .color(INK),
                                                )
                                                .changed()
                                            {
                                                if cat_all {
                                                    for id in &cat_ids {
                                                        self.selected_tools.insert(id.clone());
                                                    }
                                                } else {
                                                    for id in &cat_ids {
                                                        self.selected_tools.remove(id);
                                                    }
                                                }
                                            }
                                            ui.indent(cat, |ui| {
                                                for item in items {
                                                    let mut checked =
                                                        self.selected_tools.contains(&item.id);
                                                    let label = if item.db_size_gb > 0.0 {
                                                        format!(
                                                            "{} ({:.0} MB + {:.0} GB DB)",
                                                            item.name, item.env_size_mb, item.db_size_gb
                                                        )
                                                    } else {
                                                        format!(
                                                            "{} ({:.0} MB)",
                                                            item.name, item.env_size_mb
                                                        )
                                                    };
                                                    if ui.checkbox(&mut checked, label).changed() {
                                                        if checked {
                                                            self.selected_tools
                                                                .insert(item.id.clone());
                                                        } else {
                                                            self.selected_tools.remove(&item.id);
                                                        }
                                                    }
                                                }
                                            });
                                        }
                                    });
                                });
                        });
                }

                ui.add_space(12.0);
                ui.horizontal(|ui| {
                    let toggle_label = if self.show_logs {
                        "Hide setup details"
                    } else {
                        "Show setup details"
                    };
                    if ui.small_button(toggle_label).clicked() {
                        self.show_logs = !self.show_logs;
                    }
                    ui.label(
                        RichText::new(format!("Install folder: {}", self.install_dir.display()))
                            .size(11.5)
                            .color(INK_MUTED),
                    );
                });

                if self.show_logs {
                    ui.add_space(8.0);
                    egui::Frame::new()
                        .fill(BG_INPUT)
                        .stroke(Stroke::new(1.0_f32, BORDER))
                        .corner_radius(CornerRadius::same(4))
                        .inner_margin(8.0)
                        .show(ui, |ui| {
                            egui::ScrollArea::vertical()
                                .max_height(150.0)
                                .stick_to_bottom(true)
                                .show(ui, |ui| {
                                    ui.set_min_width(ui.available_width());
                                    if self.logs.is_empty() {
                                        ui.label(
                                            RichText::new("No setup log lines yet.")
                                                .monospace()
                                                .size(11.5)
                                                .color(INK_MUTED),
                                        );
                                    } else {
                                        for line in &self.logs {
                                            ui.label(
                                                RichText::new(line)
                                                    .monospace()
                                                    .size(11.5)
                                                    .color(INK_MUTED),
                                            );
                                        }
                                    }
                                });
                        });
                }
            });
    }
}

#[cfg(target_os = "windows")]
mod single_instance {
    use std::ffi::c_void;

    const ERROR_ALREADY_EXISTS: u32 = 183;
    const SYNCHRONIZE: u32 = 0x0010_0000;
    const SW_RESTORE: i32 = 9;

    #[link(name = "kernel32")]
    extern "system" {
        fn CreateMutexW(
            lp_mutex_attributes: *const c_void,
            b_initial_owner: i32,
            lp_name: *const u16,
        ) -> *mut c_void;
        fn OpenMutexW(
            dw_desired_access: u32,
            b_inherit_handle: i32,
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

    fn focus_window(title: &str) -> bool {
        let w = to_wide(title);
        unsafe {
            let hwnd = FindWindowW(std::ptr::null(), w.as_ptr());
            if hwnd.is_null() {
                return false;
            }
            ShowWindow(hwnd, SW_RESTORE);
            SetForegroundWindow(hwnd);
            true
        }
    }

    pub fn focus_existing_windows() {
        if !focus_window("LocalBiolab") {
            let _ = focus_window("LocalBiolab Setup & Launcher");
        }
    }

    pub fn desktop_already_running() -> bool {
        let name = to_wide("Local\\LocalBiolabDesktopSingleInstance");
        unsafe {
            let handle = OpenMutexW(SYNCHRONIZE, 0, name.as_ptr());
            if handle.is_null() {
                false
            } else {
                CloseHandle(handle);
                true
            }
        }
    }

    pub fn acquire_or_focus() -> Option<Guard> {
        let name = to_wide("Local\\LocalBiolabLauncherSingleInstance");
        unsafe {
            let handle = CreateMutexW(std::ptr::null(), 0, name.as_ptr());
            if handle.is_null() {
                return Some(Guard(std::ptr::null_mut()));
            }
            if GetLastError() == ERROR_ALREADY_EXISTS {
                focus_existing_windows();
                CloseHandle(handle);
                return None;
            }
            Some(Guard(handle))
        }
    }
}

#[cfg(not(target_os = "windows"))]
mod single_instance {
    pub struct Guard;

    pub fn focus_existing_windows() {}

    pub fn desktop_already_running() -> bool {
        false
    }

    pub fn acquire_or_focus() -> Option<Guard> {
        Some(Guard)
    }
}

fn main() -> eframe::Result {
    let _instance_guard = match single_instance::acquire_or_focus() {
        Some(g) => g,
        None => return Ok(()),
    };

    let mut force_setup = false;
    let mut forwarded = Vec::new();
    for arg in std::env::args().skip(1) {
        if arg == "--setup" {
            force_setup = true;
        } else {
            forwarded.push(arg);
        }
    }

    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("LocalBiolab Setup & Launcher")
            .with_icon(app_window_icon())
            .with_inner_size([660.0, 560.0])
            .with_min_inner_size([560.0, 420.0])
            .with_resizable(true),
        ..Default::default()
    };

    eframe::run_native(
        "LocalBiolab",
        options,
        Box::new(move |cc| Ok(Box::new(LauncherApp::new(cc, force_setup, forwarded)))),
    )
}
