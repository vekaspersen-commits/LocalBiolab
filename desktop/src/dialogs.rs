use std::path::{Path, PathBuf};
use std::process::Command;

pub fn user_pipelines_dir() -> Option<PathBuf> {
    if cfg!(target_os = "windows") {
        if let Some(profile) = std::env::var_os("USERPROFILE") {
            return Some(
                PathBuf::from(profile)
                    .join("Documents")
                    .join("LocalBiolab")
                    .join("Pipelines"),
            );
        }
        std::env::var_os("APPDATA").map(|appdata| {
            PathBuf::from(appdata)
                .join("LocalBiolab")
                .join("Pipelines")
        })
    } else {
        std::env::var_os("HOME").map(|home| {
            PathBuf::from(home)
                .join(".local")
                .join("share")
                .join("localbiolab")
                .join("pipelines")
        })
    }
}

pub fn list_local_pipeline_files() -> Vec<PathBuf> {
    let Some(dir) = user_pipelines_dir() else {
        return Vec::new();
    };
    let Ok(entries) = std::fs::read_dir(&dir) else {
        return Vec::new();
    };
    let mut files: Vec<PathBuf> = entries
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            p.is_file()
                && p.extension()
                    .and_then(|s| s.to_str())
                    .map(|ext| matches!(ext.to_ascii_lowercase().as_str(), "yaml" | "yml"))
                    .unwrap_or(false)
        })
        .collect();
    files.sort();
    files
}

pub fn slugify_filename(name: &str) -> String {
    let mut out = String::new();
    let mut prev_dash = false;
    for ch in name.chars() {
        if ch.is_ascii_alphanumeric() {
            out.push(ch.to_ascii_lowercase());
            prev_dash = false;
        } else if !prev_dash && !out.is_empty() {
            out.push('-');
            prev_dash = true;
        }
    }
    let trimmed = out.trim_matches('-').to_string();
    if trimmed.is_empty() {
        "pipeline".to_string()
    } else {
        trimmed
    }
}

#[cfg_attr(not(target_os = "windows"), allow(dead_code))]
pub fn strip_wrapping_quotes(raw: &str) -> &str {
    let trimmed = raw.trim();
    if trimmed.len() >= 2
        && ((trimmed.starts_with('"') && trimmed.ends_with('"'))
            || (trimmed.starts_with('\'') && trimmed.ends_with('\'')))
    {
        trimmed[1..trimmed.len() - 1].trim()
    } else {
        trimmed
    }
}

pub fn mnt_path_to_windows(path: &str) -> Option<String> {
    let rest = path.strip_prefix("/mnt/")?;
    let mut parts = rest.splitn(2, '/');
    let drive = parts.next()?;
    if drive.len() != 1 || !drive.chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    let d_upper = drive.to_ascii_uppercase();
    match parts.next() {
        Some(sub) if !sub.is_empty() => Some(format!("{d_upper}:\\{}", sub.replace('/', "\\"))),
        _ => Some(format!("{d_upper}:\\")),
    }
}

pub fn windows_path_to_mnt(raw: &str) -> Option<String> {
    let path = strip_wrapping_quotes(raw);
    let normalized = path.replace('\\', "/");
    if let Some(after_slashes) = normalized.strip_prefix("//") {
        let lower = after_slashes.to_ascii_lowercase();
        let after_host = if lower.starts_with("wsl.localhost/") {
            Some(&after_slashes["wsl.localhost/".len()..])
        } else if lower.starts_with("wsl$/") {
            Some(&after_slashes["wsl$/".len()..])
        } else {
            None
        };
        if let Some(distro_and_rest) = after_host {
            let mut parts = distro_and_rest.splitn(2, '/');
            let distro = parts.next().unwrap_or("");
            if !distro.is_empty() {
                let clean_rest = parts.next().unwrap_or("").trim_start_matches('/');
                return if clean_rest.is_empty() {
                    Some("/".to_string())
                } else {
                    Some(format!("/{clean_rest}"))
                };
            }
        }
    }
    let bytes = path.as_bytes();
    if bytes.len() < 3 || !bytes[0].is_ascii_alphabetic() || bytes[1] != b':' {
        return None;
    }
    if bytes[2] != b'\\' && bytes[2] != b'/' {
        return None;
    }
    let drive = (bytes[0] as char).to_ascii_lowercase();
    let rest = path[3..].replace('\\', "/");
    let clean_rest = rest.trim_start_matches('/');
    if clean_rest.is_empty() {
        Some(format!("/mnt/{drive}"))
    } else {
        Some(format!("/mnt/{drive}/{clean_rest}"))
    }
}

pub fn normalize_selected_file_path(path: &Path, backend_is_wsl2: bool) -> String {
    let raw = path.to_string_lossy().into_owned();
    if cfg!(target_os = "windows") && backend_is_wsl2 {
        if let Some(mnt) = windows_path_to_mnt(&raw) {
            return mnt;
        }
    }
    raw
}

pub fn host_readable_path(raw: &str) -> PathBuf {
    let cleaned = strip_wrapping_quotes(raw);
    if cfg!(target_os = "windows") {
        if let Some(win) = mnt_path_to_windows(cleaned) {
            return PathBuf::from(win);
        }
        PathBuf::from(cleaned)
    } else {
        let direct = PathBuf::from(cleaned);
        if direct.exists() {
            return direct;
        }
        if let Some(mnt) = windows_path_to_mnt(cleaned) {
            return PathBuf::from(mnt);
        }
        direct
    }
}

pub fn open_folder_in_explorer(path: &str) -> Result<(), String> {
    #[cfg(target_os = "windows")]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        let win_path = if let Some(converted) = mnt_path_to_windows(path) {
            converted
        } else if path.starts_with('/') {
            let mut cmd = Command::new("wsl.exe");
            cmd.args(["--", "wslpath", "-w", path]);
            cmd.creation_flags(CREATE_NO_WINDOW);
            match cmd.output() {
                Ok(out) if out.status.success() => {
                    let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
                    if s.is_empty() { path.to_string() } else { s }
                }
                _ => path.to_string(),
            }
        } else {
            path.to_string()
        };
        Command::new("explorer.exe")
            .arg(&win_path)
            .spawn()
            .map_err(|e| format!("Could not launch Explorer for {win_path}: {e}"))?;
        Ok(())
    }
    #[cfg(not(target_os = "windows"))]
    {
        Command::new("xdg-open")
            .arg(path)
            .spawn()
            .map_err(|e| format!("Could not open folder {path}: {e}"))?;
        Ok(())
    }
}

pub fn open_url_in_browser(url: &str) -> Result<(), String> {
    let trimmed = url.trim();
    if !(trimmed.starts_with("https://") || trimmed.starts_with("http://")) {
        return Err("Invalid documentation URL.".to_string());
    }
    #[cfg(target_os = "windows")]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        Command::new("rundll32")
            .args(["url.dll,FileProtocolHandler", trimmed])
            .creation_flags(CREATE_NO_WINDOW)
            .spawn()
            .map_err(|e| format!("Could not open browser for {trimmed}: {e}"))?;
        Ok(())
    }
    #[cfg(not(target_os = "windows"))]
    {
        if std::env::var_os("WSL_DISTRO_NAME").is_some()
            && Command::new("explorer.exe").arg(trimmed).spawn().is_ok()
        {
            return Ok(());
        }
        Command::new("xdg-open")
            .arg(trimmed)
            .spawn()
            .map_err(|e| format!("Could not open browser for {trimmed}: {e}"))?;
        Ok(())
    }
}

pub fn pick_folder(title: &str) -> Option<PathBuf> {
    #[cfg(target_os = "windows")]
    {
        win32::pick_directory(title)
    }
    #[cfg(not(target_os = "windows"))]
    {
        unix::pick_directory(title)
    }
}

pub fn pick_open_pipeline_file(initial_dir: Option<&Path>) -> Option<PathBuf> {
    #[cfg(target_os = "windows")]
    {
        win32::run_dialog(
            true,
            initial_dir,
            "",
            "yaml",
            "LocalBiolab Pipelines (*.yaml;*.yml)\0*.yaml;*.yml\0All Files (*.*)\0*.*\0\0",
            "Open LocalBiolab Pipeline",
        )
    }
    #[cfg(not(target_os = "windows"))]
    {
        unix::pick_open(initial_dir, "Open LocalBiolab Pipeline", "*.yaml *.yml")
    }
}

pub fn pick_open_data_file(initial_dir: Option<&Path>) -> Option<PathBuf> {
    #[cfg(target_os = "windows")]
    {
        win32::run_dialog(
            true,
            initial_dir,
            "",
            "",
            "Bioinformatics & Data Files\0*.tsv;*.csv;*.fasta;*.fa;*.faa;*.fna;*.afa;*.aln;*.a3m;*.sto;*.stk;*.gb;*.gbk;*.fastq;*.fq;*.sam;*.bam;*.vcf;*.pdb;*.cif;*.mmcif;*.pdbqt;*.sdf;*.mol2;*.tar.gz;*.tgz;*.hmm;*.json;*.html;*.png\0All Files (*.*)\0*.*\0\0",
            "Select Data File",
        )
    }
    #[cfg(not(target_os = "windows"))]
    {
        unix::pick_open(initial_dir, "Select Data File", "*")
    }
}

pub fn pick_save_pipeline_file(initial_dir: Option<&Path>, default_name: &str) -> Option<PathBuf> {
    #[cfg(target_os = "windows")]
    {
        win32::run_dialog(
            false,
            initial_dir,
            default_name,
            "yaml",
            "LocalBiolab Pipelines (*.yaml)\0*.yaml;*.yml\0All Files (*.*)\0*.*\0\0",
            "Save LocalBiolab Pipeline",
        )
    }
    #[cfg(not(target_os = "windows"))]
    {
        unix::pick_save(initial_dir, default_name, "Save LocalBiolab Pipeline")
    }
}

pub fn pick_save_script_file(initial_dir: Option<&Path>, default_name: &str) -> Option<PathBuf> {
    #[cfg(target_os = "windows")]
    {
        win32::run_dialog(
            false,
            initial_dir,
            default_name,
            "py",
            "Python Scripts (*.py)\0*.py\0All Files (*.*)\0*.*\0\0",
            "Export Compiled Python Script",
        )
    }
    #[cfg(not(target_os = "windows"))]
    {
        unix::pick_save(initial_dir, default_name, "Export Compiled Python Script")
    }
}

pub fn pick_save_output_file(initial_dir: Option<&Path>, default_name: &str) -> Option<PathBuf> {
    #[cfg(target_os = "windows")]
    {
        let ext = Path::new(default_name)
            .extension()
            .and_then(|s| s.to_str())
            .unwrap_or("");
        win32::run_dialog(
            false,
            initial_dir,
            default_name,
            ext,
            "All Files (*.*)\0*.*\0\0",
            "Save Output File",
        )
    }
    #[cfg(not(target_os = "windows"))]
    {
        unix::pick_save(initial_dir, default_name, "Save Output File")
    }
}

#[cfg(target_os = "windows")]
mod win32 {
    use std::ffi::c_void;
    use std::mem::size_of;
    use std::path::{Path, PathBuf};

    const OFN_OVERWRITEPROMPT: u32 = 0x0000_0002;
    const OFN_NOCHANGEDIR: u32 = 0x0000_0008;
    const OFN_PATHMUSTEXIST: u32 = 0x0000_0800;
    const OFN_FILEMUSTEXIST: u32 = 0x0000_1000;
    const OFN_EXPLORER: u32 = 0x0008_0000;
    const BIF_RETURNONLYFSDIRS: u32 = 0x0000_0001;
    const BIF_NEWDIALOGSTYLE: u32 = 0x0000_0040;
    const COINIT_APARTMENTTHREADED: u32 = 0x0000_0002;

    #[repr(C)]
    #[allow(non_snake_case)]
    struct OpenFileNameW {
        lStructSize: u32,
        hwndOwner: *mut c_void,
        hInstance: *mut c_void,
        lpstrFilter: *const u16,
        lpstrCustomFilter: *mut u16,
        nMaxCustFilter: u32,
        nFilterIndex: u32,
        lpstrFile: *mut u16,
        nMaxFile: u32,
        lpstrFileTitle: *mut u16,
        nMaxFileTitle: u32,
        lpstrInitialDir: *const u16,
        lpstrTitle: *const u16,
        Flags: u32,
        nFileOffset: u16,
        nFileExtension: u16,
        lpstrDefExt: *const u16,
        lCustData: isize,
        lpfnHook: *const c_void,
        lpTemplateName: *const u16,
        pvReserved: *mut c_void,
        dwReserved: u32,
        FlagsEx: u32,
    }

    #[repr(C)]
    #[allow(non_snake_case)]
    struct BrowseInfoW {
        hwndOwner: *mut c_void,
        pidlRoot: *const c_void,
        pszDisplayName: *mut u16,
        lpszTitle: *const u16,
        ulFlags: u32,
        lpfn: *const c_void,
        lParam: isize,
        iImage: i32,
    }

    #[link(name = "comdlg32")]
    extern "system" {
        fn GetOpenFileNameW(lpofn: *mut OpenFileNameW) -> i32;
        fn GetSaveFileNameW(lpofn: *mut OpenFileNameW) -> i32;
    }

    #[link(name = "shell32")]
    extern "system" {
        fn SHBrowseForFolderW(lpbi: *mut BrowseInfoW) -> *mut c_void;
        fn SHGetPathFromIDListW(pidl: *const c_void, pszPath: *mut u16) -> i32;
    }

    #[link(name = "ole32")]
    extern "system" {
        fn CoInitializeEx(pvReserved: *mut c_void, dwCoInit: u32) -> i32;
        fn CoTaskMemFree(pv: *mut c_void);
    }

    fn to_wide_z(s: &str) -> Vec<u16> {
        s.encode_utf16().chain(std::iter::once(0)).collect()
    }

    pub fn pick_directory(title: &str) -> Option<PathBuf> {
        let mut display_buf = vec![0u16; 260];
        let mut path_buf = vec![0u16; 4096];
        let title_w = to_wide_z(title);
        unsafe {
            let _ = CoInitializeEx(std::ptr::null_mut(), COINIT_APARTMENTTHREADED);
            let mut bi = BrowseInfoW {
                hwndOwner: std::ptr::null_mut(),
                pidlRoot: std::ptr::null(),
                pszDisplayName: display_buf.as_mut_ptr(),
                lpszTitle: title_w.as_ptr(),
                ulFlags: BIF_RETURNONLYFSDIRS | BIF_NEWDIALOGSTYLE,
                lpfn: std::ptr::null(),
                lParam: 0,
                iImage: 0,
            };
            let pidl = SHBrowseForFolderW(&mut bi);
            if pidl.is_null() {
                return None;
            }
            let ok = SHGetPathFromIDListW(pidl, path_buf.as_mut_ptr());
            CoTaskMemFree(pidl);
            if ok == 0 {
                return None;
            }
        }
        let end = path_buf
            .iter()
            .position(|&c| c == 0)
            .unwrap_or(path_buf.len());
        let chosen = String::from_utf16_lossy(&path_buf[..end]);
        if chosen.is_empty() {
            None
        } else {
            Some(PathBuf::from(chosen))
        }
    }

    pub fn run_dialog(
        open: bool,
        initial_dir: Option<&Path>,
        default_name: &str,
        def_ext: &str,
        filter_with_double_nul: &str,
        title: &str,
    ) -> Option<PathBuf> {
        let mut buf = vec![0u16; 4096];
        if !default_name.is_empty() {
            let encoded: Vec<u16> = default_name.encode_utf16().collect();
            let len = encoded.len().min(buf.len() - 1);
            buf[..len].copy_from_slice(&encoded[..len]);
        }

        let filter: Vec<u16> = filter_with_double_nul.encode_utf16().collect();
        let title_w = to_wide_z(title);
        let def_ext_w = to_wide_z(def_ext);
        let init_dir_w = initial_dir.map(|p| to_wide_z(&p.to_string_lossy()));

        let flags = if open {
            OFN_EXPLORER | OFN_NOCHANGEDIR | OFN_PATHMUSTEXIST | OFN_FILEMUSTEXIST
        } else {
            OFN_EXPLORER | OFN_NOCHANGEDIR | OFN_OVERWRITEPROMPT
        };

        let mut ofn = OpenFileNameW {
            lStructSize: size_of::<OpenFileNameW>() as u32,
            hwndOwner: std::ptr::null_mut(),
            hInstance: std::ptr::null_mut(),
            lpstrFilter: filter.as_ptr(),
            lpstrCustomFilter: std::ptr::null_mut(),
            nMaxCustFilter: 0,
            nFilterIndex: 1,
            lpstrFile: buf.as_mut_ptr(),
            nMaxFile: buf.len() as u32,
            lpstrFileTitle: std::ptr::null_mut(),
            nMaxFileTitle: 0,
            lpstrInitialDir: init_dir_w.as_ref().map_or(std::ptr::null(), |v| v.as_ptr()),
            lpstrTitle: title_w.as_ptr(),
            Flags: flags,
            nFileOffset: 0,
            nFileExtension: 0,
            lpstrDefExt: def_ext_w.as_ptr(),
            lCustData: 0,
            lpfnHook: std::ptr::null(),
            lpTemplateName: std::ptr::null(),
            pvReserved: std::ptr::null_mut(),
            dwReserved: 0,
            FlagsEx: 0,
        };

        let ok = unsafe {
            if open {
                GetOpenFileNameW(&mut ofn)
            } else {
                GetSaveFileNameW(&mut ofn)
            }
        };
        if ok == 0 {
            return None;
        }
        let end = buf.iter().position(|&c| c == 0).unwrap_or(buf.len());
        let chosen = String::from_utf16_lossy(&buf[..end]);
        if chosen.is_empty() {
            None
        } else {
            Some(PathBuf::from(chosen))
        }
    }
}

#[cfg(not(target_os = "windows"))]
mod unix {
    use super::*;

    pub fn pick_directory(title: &str) -> Option<PathBuf> {
        if let Ok(out) = Command::new("zenity")
            .args(["--file-selection", "--directory", "--title", title])
            .output()
        {
            if out.status.success() {
                let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if !s.is_empty() {
                    return Some(PathBuf::from(s));
                }
            }
            return None;
        }
        if let Ok(out) = Command::new("kdialog")
            .args(["--getexistingdirectory"])
            .output()
        {
            if out.status.success() {
                let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if !s.is_empty() {
                    return Some(PathBuf::from(s));
                }
            }
        }
        None
    }

    pub fn pick_open(initial_dir: Option<&Path>, title: &str, pattern: &str) -> Option<PathBuf> {
        let start = initial_dir.map(|p| format!("{}/", p.display())).unwrap_or_default();
        let mut cmd = Command::new("zenity");
        cmd.arg("--file-selection").arg("--title").arg(title);
        if !start.is_empty() {
            cmd.arg("--filename").arg(&start);
        }
        cmd.arg("--file-filter").arg(pattern);
        if let Ok(out) = cmd.output() {
            if out.status.success() {
                let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if !s.is_empty() {
                    return Some(PathBuf::from(s));
                }
            }
            return None;
        }
        if let Ok(out) = Command::new("kdialog")
            .args(["--getopenfilename", &start, pattern])
            .output()
        {
            if out.status.success() {
                let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if !s.is_empty() {
                    return Some(PathBuf::from(s));
                }
            }
        }
        None
    }

    pub fn pick_save(initial_dir: Option<&Path>, default_name: &str, title: &str) -> Option<PathBuf> {
        let initial = match initial_dir {
            Some(dir) => dir.join(default_name).to_string_lossy().into_owned(),
            None => default_name.to_string(),
        };
        if let Ok(out) = Command::new("zenity")
            .args([
                "--file-selection",
                "--save",
                "--confirm-overwrite",
                "--title",
                title,
                "--filename",
                &initial,
            ])
            .output()
        {
            if out.status.success() {
                let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if !s.is_empty() {
                    return Some(PathBuf::from(s));
                }
            }
            return None;
        }
        if let Ok(out) = Command::new("kdialog")
            .args(["--getsavefilename", &initial])
            .output()
        {
            if out.status.success() {
                let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if !s.is_empty() {
                    return Some(PathBuf::from(s));
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::{host_readable_path, mnt_path_to_windows, slugify_filename, windows_path_to_mnt};
    use std::path::PathBuf;

    #[test]
    fn slugifies_pipeline_names() {
        assert_eq!(slugify_filename("Enzyme Homolog MSA!"), "enzyme-homolog-msa");
        assert_eq!(slugify_filename("   "), "pipeline");
    }

    #[test]
    fn converts_mnt_path_to_windows_path() {
        assert_eq!(
            mnt_path_to_windows("/mnt/c/Users/Alice/LocalBiolab/runs"),
            Some("C:\\Users\\Alice\\LocalBiolab\\runs".to_string())
        );
        assert_eq!(mnt_path_to_windows("/mnt/d"), Some("D:\\".to_string()));
        assert_eq!(mnt_path_to_windows("/home/alice/runs"), None);
    }

    #[test]
    fn converts_windows_path_to_mnt_path() {
        assert_eq!(
            windows_path_to_mnt(r#""C:\Users\Alice\table.tsv""#),
            Some("/mnt/c/Users/Alice/table.tsv".to_string())
        );
        assert_eq!(
            windows_path_to_mnt("D:/data/seqs.fasta"),
            Some("/mnt/d/data/seqs.fasta".to_string())
        );
        assert_eq!(
            windows_path_to_mnt(
                r"\\wsl.localhost\Ubuntu\home\vekaspersen\Project_1\runs\x\trajectory_bundle.tar.gz"
            ),
            Some("/home/vekaspersen/Project_1/runs/x/trajectory_bundle.tar.gz".to_string())
        );
        assert_eq!(
            windows_path_to_mnt(r#""\\wsl$\Ubuntu\home\alice\seqs.fasta""#),
            Some("/home/alice/seqs.fasta".to_string())
        );
        assert_eq!(
            windows_path_to_mnt(r"\\wsl.localhost\Ubuntu"),
            Some("/".to_string())
        );
        assert_eq!(windows_path_to_mnt("/home/alice/data.tsv"), None);
        if !cfg!(target_os = "windows") {
            assert_eq!(
                host_readable_path(r"C:\Users\Alice\nonexistent_check.tsv"),
                PathBuf::from("/mnt/c/Users/Alice/nonexistent_check.tsv")
            );
        }
    }
}
