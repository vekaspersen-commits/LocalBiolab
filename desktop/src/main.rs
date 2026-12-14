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

fn main() -> eframe::Result {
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
