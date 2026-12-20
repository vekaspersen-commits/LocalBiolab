use std::path::PathBuf;

use eframe::egui::Color32;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ThemeMode {
    Dark,
    Light,
}

impl ThemeMode {
    pub fn as_str(self) -> &'static str {
        match self {
            ThemeMode::Dark => "dark",
            ThemeMode::Light => "light",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        if s.trim().eq_ignore_ascii_case("light") {
            ThemeMode::Light
        } else {
            ThemeMode::Dark
        }
    }

    fn pref_path() -> Option<PathBuf> {
        if cfg!(target_os = "windows") {
            if let Some(appdata) = std::env::var_os("APPDATA") {
                return Some(PathBuf::from(appdata).join("LocalBiolab").join("theme.txt"));
            }
            std::env::var_os("USERPROFILE")
                .map(|p| PathBuf::from(p).join(".localbiolab").join("theme.txt"))
        } else if let Some(xdg) = std::env::var_os("XDG_CONFIG_HOME") {
            Some(PathBuf::from(xdg).join("localbiolab").join("theme.txt"))
        } else {
            std::env::var_os("HOME").map(|h| {
                PathBuf::from(h)
                    .join(".config")
                    .join("localbiolab")
                    .join("theme.txt")
            })
        }
    }

    pub fn load_saved() -> Self {
        Self::pref_path()
            .and_then(|p| std::fs::read_to_string(p).ok())
            .map(|s| Self::from_str_lossy(&s))
            .unwrap_or(ThemeMode::Dark)
    }

    pub fn save(self) {
        if let Some(path) = Self::pref_path() {
            if let Some(parent) = path.parent() {
                let _ = std::fs::create_dir_all(parent);
            }
            let _ = std::fs::write(path, self.as_str());
        }
    }
}

#[derive(Clone, Copy)]
pub struct Palette {
    pub is_dark: bool,
    pub bg_shell: Color32,
    pub bg_canvas: Color32,
    pub grid_stroke: Color32,
    pub bg_panel: Color32,
    pub bg_surface: Color32,
    pub bg_input: Color32,
    pub bg_hover: Color32,
    pub border: Color32,
    pub border_strong: Color32,
    pub node_border: Color32,
    pub divider: Color32,
    pub ink: Color32,
    pub ink_secondary: Color32,
    pub node_port_ink: Color32,
    pub accent: Color32,
    pub accent_cta_ink: Color32,
    pub accent_dim: Color32,
    pub accent_ink: Color32,
    pub online_dim: Color32,
    pub online_ink: Color32,
    pub badge_muted_bg: Color32,
    pub warn: Color32,
    pub error: Color32,
    pub banner_err_bg: Color32,
}

impl Palette {
    pub fn for_mode(mode: ThemeMode) -> Self {
        match mode {
            ThemeMode::Dark => Self {
                is_dark: true,
                bg_shell: Color32::from_rgb(0x0C, 0x11, 0x16),
                bg_canvas: Color32::from_rgb(0x11, 0x16, 0x1C),
                grid_stroke: Color32::from_rgb(0x19, 0x21, 0x2A),
                bg_panel: Color32::from_rgb(0x15, 0x1C, 0x23),
                bg_surface: Color32::from_rgb(0x1C, 0x25, 0x2E),
                bg_input: Color32::from_rgb(0x0F, 0x14, 0x1A),
                bg_hover: Color32::from_rgb(0x1E, 0x29, 0x33),
                border: Color32::from_rgb(0x24, 0x30, 0x3B),
                border_strong: Color32::from_rgb(0x33, 0x44, 0x54),
                node_border: Color32::from_rgb(0x2E, 0x3D, 0x4B),
                divider: Color32::from_rgb(0x1F, 0x2A, 0x34),
                ink: Color32::from_rgb(0xEA, 0xF1, 0xF0),
                ink_secondary: Color32::from_rgb(0x93, 0xA6, 0xB5),
                node_port_ink: Color32::from_rgb(0xCB, 0xD8, 0xE2),
                accent: Color32::from_rgb(0x10, 0xB9, 0x81),
                accent_cta_ink: Color32::from_rgb(0x0C, 0x11, 0x16),
                accent_dim: Color32::from_rgb(0x11, 0x2D, 0x26),
                accent_ink: Color32::from_rgb(0x34, 0xD3, 0x99),
                online_dim: Color32::from_rgb(0x17, 0x2A, 0x45),
                online_ink: Color32::from_rgb(0x60, 0xA5, 0xFA),
                badge_muted_bg: Color32::from_rgb(0x1E, 0x29, 0x33),
                warn: Color32::from_rgb(0xF5, 0x9E, 0x0B),
                error: Color32::from_rgb(0xF8, 0x71, 0x71),
                banner_err_bg: Color32::from_rgb(0x2D, 0x16, 0x18),
            },
            ThemeMode::Light => Self {
                is_dark: false,
                bg_shell: Color32::from_rgb(0xF1, 0xF5, 0xF8),
                bg_canvas: Color32::from_rgb(0xF6, 0xF8, 0xFA),
                grid_stroke: Color32::from_rgb(0xE3, 0xE9, 0xEF),
                bg_panel: Color32::from_rgb(0xFF, 0xFF, 0xFF),
                bg_surface: Color32::from_rgb(0xFF, 0xFF, 0xFF),
                bg_input: Color32::from_rgb(0xF1, 0xF5, 0xF9),
                bg_hover: Color32::from_rgb(0xE9, 0xF0, 0xF5),
                border: Color32::from_rgb(0xD5, 0xDE, 0xE6),
                border_strong: Color32::from_rgb(0xB5, 0xC4, 0xD1),
                node_border: Color32::from_rgb(0xC4, 0xD0, 0xDC),
                divider: Color32::from_rgb(0xE4, 0xEB, 0xF1),
                ink: Color32::from_rgb(0x11, 0x19, 0x22),
                ink_secondary: Color32::from_rgb(0x52, 0x64, 0x76),
                node_port_ink: Color32::from_rgb(0x2B, 0x3A, 0x49),
                accent: Color32::from_rgb(0x05, 0x96, 0x69),
                accent_cta_ink: Color32::from_rgb(0xFF, 0xFF, 0xFF),
                accent_dim: Color32::from_rgb(0xD1, 0xFA, 0xE5),
                accent_ink: Color32::from_rgb(0x04, 0x78, 0x57),
                online_dim: Color32::from_rgb(0xDB, 0xEA, 0xFE),
                online_ink: Color32::from_rgb(0x1D, 0x4E, 0xD8),
                badge_muted_bg: Color32::from_rgb(0xE2, 0xE8, 0xF0),
                warn: Color32::from_rgb(0xB4, 0x53, 0x09),
                error: Color32::from_rgb(0xDC, 0x26, 0x26),
                banner_err_bg: Color32::from_rgb(0xFE, 0xE2, 0xE2),
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::ThemeMode;

    #[test]
    fn round_trips_theme_mode_string() {
        assert_eq!(ThemeMode::from_str_lossy(ThemeMode::Dark.as_str()), ThemeMode::Dark);
        assert_eq!(ThemeMode::from_str_lossy(ThemeMode::Light.as_str()), ThemeMode::Light);
        assert_eq!(ThemeMode::from_str_lossy("LIGHT\n"), ThemeMode::Light);
        assert_eq!(ThemeMode::from_str_lossy("unknown"), ThemeMode::Dark);
    }
}
