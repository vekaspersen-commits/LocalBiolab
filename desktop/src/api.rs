use std::ffi::OsString;
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::process::{Child, Command};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Duration;

use serde::de::DeserializeOwned;
use serde_json::{json, Value};

use crate::models::{
    AlignmentData, AppSettings, BootstrapResponse, CompileResponse, HostHardware,
    ParsePresetResponse, Preset, PresetEntry, PreviewStructureResponse, RunFilePreview,
    RunHistoryEntry, RunJobStatus, RunManifest, SerializePresetResponse, StructureData,
    ToolSummary, UpdateCheckResponse, ValidateResponse,
};

const BASE_URL: &str = "http://127.0.0.1:8765";

#[allow(dead_code)]
pub fn has_localbiolab_cli(dir: &Path) -> bool {
    dir.join("localbiolab").join("cli.py").is_file()
}

#[allow(dead_code)]
pub fn find_project_root() -> Option<PathBuf> {
    let mut seeds = Vec::new();
    if let Ok(cwd) = std::env::current_dir() {
        seeds.push(cwd);
    }
    if let Ok(exe) = std::env::current_exe() {
        seeds.push(exe);
    }
    seeds.push(PathBuf::from(env!("CARGO_MANIFEST_DIR")));

    for seed in seeds {
        for ancestor in seed.ancestors() {
            if has_localbiolab_cli(ancestor) {
                return Some(ancestor.to_path_buf());
            }
        }
    }
    None
}

#[allow(dead_code)]
pub fn windows_path_to_wsl(raw: &str) -> Option<String> {
    let mut s = raw.trim().trim_matches('"');
    if let Some(stripped) = s.strip_prefix(r"\\?\") {
        s = stripped;
    }
    if let Some(prefix) = s.get(..16) {
        if prefix.eq_ignore_ascii_case(r"\\wsl.localhost\") {
            let rest = &s[16..];
            return Some(match rest.split_once('\\') {
                Some((_distro, path)) => {
                    let converted = path.replace('\\', "/");
                    let trimmed = converted.trim_matches('/');
                    if trimmed.is_empty() {
                        "/".to_string()
                    } else {
                        format!("/{trimmed}")
                    }
                }
                None => "/".to_string(),
            });
        }
    }
    if let Some(prefix) = s.get(..7) {
        if prefix.eq_ignore_ascii_case(r"\\wsl$\") {
            let rest = &s[7..];
            return Some(match rest.split_once('\\') {
                Some((_distro, path)) => {
                    let converted = path.replace('\\', "/");
                    let trimmed = converted.trim_matches('/');
                    if trimmed.is_empty() {
                        "/".to_string()
                    } else {
                        format!("/{trimmed}")
                    }
                }
                None => "/".to_string(),
            });
        }
    }
    let bytes = s.as_bytes();
    if bytes.len() >= 2 && bytes[0].is_ascii_alphabetic() && bytes[1] == b':' {
        let drive = (bytes[0] as char).to_ascii_lowercase();
        let rest = s[2..].replace('\\', "/");
        let rest_trimmed = rest.trim_matches('/');
        if rest_trimmed.is_empty() {
            Some(format!("/mnt/{drive}"))
        } else {
            Some(format!("/mnt/{drive}/{rest_trimmed}"))
        }
    } else if s.starts_with('/') {
        Some(s.to_string())
    } else {
        None
    }
}

fn baked_wsl_project_root() -> String {
    let manifest_dir = env!("CARGO_MANIFEST_DIR").replace('\\', "/");
    match manifest_dir.rsplit_once('/') {
        Some((parent, _)) if !parent.is_empty() => parent.to_string(),
        _ => manifest_dir,
    }
}

#[allow(dead_code)]
fn resolve_wsl_project_root() -> String {
    if let Some(root) = find_project_root() {
        if let Some(wsl) = windows_path_to_wsl(&root.to_string_lossy()) {
            return wsl;
        }
    }
    baked_wsl_project_root()
}

fn api_is_listening() -> bool {
    TcpStream::connect("127.0.0.1:8765").is_ok()
}

#[allow(dead_code)]
fn build_pythonpath(root: &Path) -> OsString {
    match std::env::var_os("PYTHONPATH") {
        Some(existing) if !existing.is_empty() => {
            let mut combined = root.as_os_str().to_os_string();
            combined.push(if cfg!(windows) { ";" } else { ":" });
            combined.push(existing);
            combined
        }
        _ => root.as_os_str().to_os_string(),
    }
}

pub struct ApiSidecar {
    child: Option<Child>,
}

#[derive(Clone)]
pub struct SharedSidecar(Arc<Mutex<Option<ApiSidecar>>>);

impl SharedSidecar {
    pub fn new() -> Self {
        Self(Arc::new(Mutex::new(None)))
    }

    #[cfg(test)]
    pub fn noop() -> Self {
        Self(Arc::new(Mutex::new(Some(ApiSidecar::noop()))))
    }

    pub fn store(&self, sidecar: ApiSidecar) {
        if let Ok(mut guard) = self.0.lock() {
            *guard = Some(sidecar);
        }
    }
}

impl Drop for SharedSidecar {
    fn drop(&mut self) {
        if Arc::strong_count(&self.0) == 1 {
            if let Ok(mut guard) = self.0.lock() {
                if let Some(mut sc) = guard.take() {
                    sc.shutdown();
                }
            }
        }
    }
}

impl ApiSidecar {
    #[cfg(test)]
    pub fn noop() -> Self {
        Self { child: None }
    }

    pub fn ensure_running() -> Self {
        if api_is_listening() {
            return Self { child: None };
        }

        #[cfg(target_os = "windows")]
        let mut cmd = {
            use std::os::windows::process::CommandExt;
            const CREATE_NO_WINDOW: u32 = 0x0800_0000;
            let wsl_root = resolve_wsl_project_root();
            let quoted_root = wsl_root.replace('\'', "'\\''");
            let bash_cmd = format!(
                "cd '{quoted_root}' && PYTHONPATH='{quoted_root}' python3 -m localbiolab.cli serve --host 127.0.0.1 --port 8765"
            );
            let mut c = Command::new("wsl.exe");
            c.args(["--", "bash", "-lc", &bash_cmd]);
            c.creation_flags(CREATE_NO_WINDOW);
            c
        };

        #[cfg(not(target_os = "windows"))]
        let mut cmd = {
            let _ = resolve_wsl_project_root();
            let mut c = Command::new("python3");
            c.args(["-m", "localbiolab.cli", "serve", "--host", "127.0.0.1", "--port", "8765"]);
            if let Some(root) = find_project_root() {
                c.current_dir(&root);
                c.env("PYTHONPATH", build_pythonpath(&root));
            }
            c
        };

        let child = match cmd.spawn() {
            Ok(mut ch) => {
                for _ in 0..240 {
                    if api_is_listening() {
                        break;
                    }
                    if let Ok(Some(_)) = ch.try_wait() {
                        break;
                    }
                    thread::sleep(Duration::from_millis(25));
                }
                Some(ch)
            }
            Err(_) => None,
        };

        Self { child }
    }

    pub fn shutdown(&mut self) {
        if let Some(mut ch) = self.child.take() {
            let _ = ch.kill();
            let _ = ch.wait();
        }
    }
}

impl Drop for ApiSidecar {
    fn drop(&mut self) {
        self.shutdown();
    }
}

#[derive(Clone)]
pub struct ApiClient {
    short_agent: ureq::Agent,
    long_agent: ureq::Agent,
}

impl Default for ApiClient {
    fn default() -> Self {
        Self {
            short_agent: ureq::AgentBuilder::new()
                .timeout(Duration::from_secs(15))
                .build(),
            long_agent: ureq::AgentBuilder::new()
                .timeout(Duration::from_secs(600))
                .build(),
        }
    }
}

fn decode_response<T: DeserializeOwned>(res: Result<ureq::Response, ureq::Error>) -> Result<T, String> {
    match res {
        Ok(resp) => resp
            .into_json::<T>()
            .map_err(|e| format!("Failed parsing API response: {e}")),
        Err(ureq::Error::Status(code, resp)) => {
            let msg = resp
                .into_json::<Value>()
                .ok()
                .and_then(|v| v.get("error").and_then(|s| s.as_str()).map(str::to_string))
                .unwrap_or_else(|| format!("API request failed (HTTP {code})"));
            Err(msg)
        }
        Err(ureq::Error::Transport(err)) => Err(format!("Could not reach LocalBiolab Python API: {err}")),
    }
}

impl ApiClient {
    pub fn get_bootstrap(&self) -> Result<BootstrapResponse, String> {
        decode_response(self.short_agent.get(&format!("{BASE_URL}/api/bootstrap")).call())
    }

    pub fn get_hardware(&self) -> Result<HostHardware, String> {
        decode_response(self.short_agent.get(&format!("{BASE_URL}/api/hardware")).call())
    }

    pub fn check_updates(&self) -> Result<UpdateCheckResponse, String> {
        decode_response(self.short_agent.get(&format!("{BASE_URL}/api/updates")).call())
    }

    pub fn get_tools(&self) -> Result<Vec<ToolSummary>, String> {
        decode_response(self.short_agent.get(&format!("{BASE_URL}/api/tools")).call())
    }

    pub fn get_presets(&self) -> Result<Vec<PresetEntry>, String> {
        decode_response(self.short_agent.get(&format!("{BASE_URL}/api/presets")).call())
    }

    pub fn set_tool_mode(&self, tool_id: &str, mode: &str) -> Result<Value, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/tools/{tool_id}/mode"))
                .send_json(json!({ "mode": mode })),
        )
    }

    pub fn install_tool(&self, tool_id: &str) -> Result<Value, String> {
        decode_response(
            self.long_agent
                .post(&format!("{BASE_URL}/api/tools/{tool_id}/install"))
                .send_json(json!({})),
        )
    }

    pub fn uninstall_tool(&self, tool_id: &str) -> Result<Value, String> {
        decode_response(
            self.short_agent
                .delete(&format!("{BASE_URL}/api/tools/{tool_id}/env"))
                .call(),
        )
    }

    pub fn validate_preset(&self, preset: &Preset) -> Result<ValidateResponse, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/validate"))
                .send_json(json!({ "preset": preset })),
        )
    }

    pub fn compile_preset(&self, preset: &Preset) -> Result<CompileResponse, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/compile"))
                .send_json(json!({ "preset": preset })),
        )
    }

    pub fn parse_preset_yaml(&self, yaml: &str) -> Result<Preset, String> {
        let res: ParsePresetResponse = decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/presets/parse"))
                .send_json(json!({ "yaml": yaml })),
        )?;
        Ok(res.preset)
    }

    pub fn serialize_preset_yaml(&self, preset: &Preset) -> Result<String, String> {
        let res: SerializePresetResponse = decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/presets/serialize"))
                .send_json(json!({ "preset": preset })),
        )?;
        Ok(res.yaml)
    }

    #[allow(dead_code)]
    pub fn run_preset(&self, preset: &Preset, dry_run: bool) -> Result<RunManifest, String> {
        decode_response(
            self.long_agent
                .post(&format!("{BASE_URL}/api/run"))
                .send_json(json!({ "preset": preset, "dry_run": dry_run })),
        )
    }

    pub fn start_run_preset(&self, preset: &Preset, dry_run: bool) -> Result<RunJobStatus, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/runs/start"))
                .send_json(json!({ "preset": preset, "dry_run": dry_run })),
        )
    }

    pub fn get_run_status(&self, job_id: &str) -> Result<RunJobStatus, String> {
        decode_response(
            self.short_agent
                .get(&format!("{BASE_URL}/api/runs/{job_id}"))
                .call(),
        )
    }

    pub fn pause_run(&self, job_id: &str) -> Result<RunJobStatus, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/runs/{job_id}/pause"))
                .send_json(json!({})),
        )
    }

    pub fn resume_run(&self, job_id: &str, preset: &Preset) -> Result<RunJobStatus, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/runs/{job_id}/resume"))
                .send_json(json!({ "preset": preset })),
        )
    }

    pub fn cancel_run(&self, job_id: &str) -> Result<RunJobStatus, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/runs/{job_id}/cancel"))
                .send_json(json!({})),
        )
    }

    pub fn get_settings(&self) -> Result<AppSettings, String> {
        decode_response(
            self.short_agent
                .get(&format!("{BASE_URL}/api/settings"))
                .call(),
        )
    }

    pub fn set_runs_dir(&self, runs_dir: &str) -> Result<AppSettings, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/settings"))
                .send_json(json!({ "runs_dir": runs_dir })),
        )
    }

    pub fn set_execution_resources(
        &self,
        cores: Option<u32>,
        ram_gb: Option<f32>,
    ) -> Result<AppSettings, String> {
        decode_response(
            self.short_agent
                .post(&format!("{BASE_URL}/api/settings"))
                .send_json(json!({
                    "default_cpu_cores": cores,
                    "default_ram_gb": ram_gb,
                })),
        )
    }

    pub fn get_run_history(&self) -> Result<Vec<RunHistoryEntry>, String> {
        decode_response(
            self.short_agent
                .get(&format!("{BASE_URL}/api/runs/history"))
                .call(),
        )
    }

    pub fn get_run_file(
        &self,
        run_id: &str,
        rel_path: &str,
        max_bytes: usize,
    ) -> Result<RunFilePreview, String> {
        let url = format!(
            "{BASE_URL}/api/runs/file?run={}&path={}&max_bytes={max_bytes}",
            url_encode_component(run_id),
            url_encode_component(rel_path)
        );
        decode_response(self.long_agent.get(&url).call())
    }

    pub fn get_run_structure(
        &self,
        run_id: &str,
        rel_path: &str,
    ) -> Result<StructureData, String> {
        let url = format!(
            "{BASE_URL}/api/runs/structure?run={}&path={}",
            url_encode_component(run_id),
            url_encode_component(rel_path)
        );
        decode_response(self.long_agent.get(&url).call())
    }

    pub fn get_preview_structure(
        &self,
        pdb_id: Option<&str>,
        path: Option<&str>,
    ) -> Result<PreviewStructureResponse, String> {
        let url = if let Some(p) = path.filter(|s| !s.trim().is_empty()) {
            format!("{BASE_URL}/api/preview/structure?path={}", url_encode_component(p.trim()))
        } else if let Some(pid) = pdb_id.filter(|s| !s.trim().is_empty()) {
            format!("{BASE_URL}/api/preview/structure?pdb_id={}", url_encode_component(pid.trim()))
        } else {
            return Err("Provide a local structure path or 4-character PDB ID.".to_string());
        };
        decode_response(self.long_agent.get(&url).call())
    }

    pub fn get_run_alignment(
        &self,
        run_id: &str,
        rel_path: &str,
    ) -> Result<AlignmentData, String> {
        let url = format!(
            "{BASE_URL}/api/runs/alignment?run={}&path={}",
            url_encode_component(run_id),
            url_encode_component(rel_path)
        );
        decode_response(self.long_agent.get(&url).call())
    }

    pub fn get_run_image(
        &self,
        run_id: &str,
        rel_path: &str,
    ) -> Result<(usize, usize, Vec<u8>), String> {
        use std::io::Read;
        let url = format!(
            "{BASE_URL}/api/runs/image?run={}&path={}",
            url_encode_component(run_id),
            url_encode_component(rel_path)
        );
        let resp = self.long_agent.get(&url).call().map_err(|e| match e {
            ureq::Error::Status(code, r) => {
                let body = r.into_string().unwrap_or_default();
                if let Ok(val) = serde_json::from_str::<Value>(&body) {
                    if let Some(msg) = val.get("error").and_then(|v| v.as_str()) {
                        return msg.to_string();
                    }
                }
                format!("Backend returned HTTP {code}: {body}")
            }
            other => format!("Failed to reach LocalBiolab backend ({BASE_URL}): {other}"),
        })?;
        let mut raw = Vec::new();
        resp.into_reader()
            .take(64 * 1024 * 1024)
            .read_to_end(&mut raw)
            .map_err(|e| format!("Failed reading image bytes: {e}"))?;
        if raw.len() < 8 {
            return Err("Image payload too small".to_string());
        }
        let w = u32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]) as usize;
        let h = u32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]) as usize;
        let pixels = raw.split_off(8);
        if pixels.len() != w * h * 4 {
            return Err(format!(
                "Invalid RGBA buffer size: got {} bytes for {}x{}",
                pixels.len(),
                w,
                h
            ));
        }
        Ok((w, h, pixels))
    }
}

fn url_encode_component(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~' | b'/') {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_repo_root_with_localbiolab_cli() {
        let root = find_project_root().expect("expected repo root containing localbiolab/cli.py");
        assert!(has_localbiolab_cli(&root));
    }

    #[test]
    fn converts_windows_paths_to_wsl() {
        assert_eq!(
            windows_path_to_wsl(r"C:\Program Files\LocalBiolab").as_deref(),
            Some("/mnt/c/Program Files/LocalBiolab")
        );
        assert_eq!(
            windows_path_to_wsl(r"\\?\D:\Bio\App\").as_deref(),
            Some("/mnt/d/Bio/App")
        );
        assert_eq!(
            windows_path_to_wsl("/home/user/LocalBiolab").as_deref(),
            Some("/home/user/LocalBiolab")
        );
        assert_eq!(
            windows_path_to_wsl(r"\\wsl.localhost\Ubuntu\home\vekaspersen\Project_1").as_deref(),
            Some("/home/vekaspersen/Project_1")
        );
        assert_eq!(
            windows_path_to_wsl(r"\\wsl$\Ubuntu\home\user\app").as_deref(),
            Some("/home/user/app")
        );
    }
}
