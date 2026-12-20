use std::collections::BTreeSet;
use std::fs;
use std::io::{BufRead, BufReader, Read, Write};
use std::net::{SocketAddr, TcpStream};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::mpsc::Sender;
use std::thread;
use std::time::{Duration, Instant};

pub const DISTRO_NAME: &str = "LocalBiolab";
pub const API_ADDR: &str = "127.0.0.1:8765";
pub const UBUNTU_BASE_DIR: &str = "https://cdimage.ubuntu.com/ubuntu-base/releases/24.04/release/";
pub const UBUNTU_FALLBACK_FILE: &str = "ubuntu-base-24.04.5-base-amd64.tar.gz";
pub const PIXI_URL: &str =
    "https://github.com/prefix-dev/pixi/releases/latest/download/pixi-x86_64-unknown-linux-musl.tar.gz";

#[cfg(target_os = "windows")]
const CREATE_NO_WINDOW: u32 = 0x0800_0000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SetupState {
    WslUnavailable,
    DistroMissing,
    DistroNeedsBootstrap,
    Ready,
}

#[derive(Debug, Clone)]
pub enum SetupEvent {
    Step(String),
    Progress(f32),
    Log(String),
    Finished(Result<(), String>),
}

fn configure_hidden(cmd: &mut Command) {
    #[cfg(target_os = "windows")]
    {
        use std::os::windows::process::CommandExt;
        cmd.creation_flags(CREATE_NO_WINDOW);
    }
    let _ = cmd;
}

/// Convert a Windows path like `C:\Program Files\LocalBiolab` (or `\\?\C:\...`)
/// into `/mnt/c/Program Files/LocalBiolab`.
pub fn windows_path_to_wsl(raw: &str) -> Option<String> {
    let mut s = raw.trim().trim_matches('"');
    if let Some(stripped) = s.strip_prefix(r"\\?\") {
        s = stripped;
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

/// Decode `wsl.exe` stdout/stderr, which may be UTF-16LE (with or without BOM) or UTF-8.
pub fn decode_wsl_output(bytes: &[u8]) -> String {
    if bytes.is_empty() {
        return String::new();
    }
    let looks_utf16le = bytes.starts_with(&[0xFF, 0xFE])
        || (bytes.len() >= 4
            && bytes.len() % 2 == 0
            && bytes.iter().skip(1).step_by(2).filter(|&&b| b == 0).count() > bytes.len() / 4);

    let text = if looks_utf16le {
        let slice = if bytes.starts_with(&[0xFF, 0xFE]) {
            &bytes[2..]
        } else {
            bytes
        };
        let units: Vec<u16> = slice
            .chunks_exact(2)
            .map(|c| u16::from_le_bytes([c[0], c[1]]))
            .collect();
        String::from_utf16_lossy(&units)
    } else {
        String::from_utf8_lossy(bytes).into_owned()
    };

    text.replace(['\0', '\r'], "")
}

pub fn parse_distro_list(bytes: &[u8]) -> Vec<String> {
    decode_wsl_output(bytes)
        .lines()
        .map(|line| line.trim().trim_start_matches('*').trim().to_string())
        .filter(|line| !line.is_empty())
        .collect()
}

pub fn has_localbiolab_distro(bytes: &[u8]) -> bool {
    parse_distro_list(bytes)
        .iter()
        .any(|name| name.eq_ignore_ascii_case(DISTRO_NAME))
}

/// Pick the newest `ubuntu-base-24.04.<patch>-base-amd64.tar.gz` from Canonical's SHA256SUMS.
pub fn resolve_ubuntu_tarball_from_sha256sums(body: &str) -> Option<String> {
    let mut best: Option<(u32, String)> = None;
    for token in body.split_whitespace() {
        let cleaned = token.trim_start_matches('*');
        if cleaned.starts_with("ubuntu-base-24.04.") && cleaned.ends_with("-base-amd64.tar.gz") {
            let middle = cleaned
                .strip_prefix("ubuntu-base-24.04.")
                .and_then(|s| s.strip_suffix("-base-amd64.tar.gz"))
                .unwrap_or("");
            let patch = middle.parse::<u32>().unwrap_or(0);
            let replace = match &best {
                Some((best_patch, _)) => patch >= *best_patch,
                None => true,
            };
            if replace {
                best = Some((patch, cleaned.to_string()));
            }
        }
    }
    best.map(|(_, name)| name)
}

pub fn api_is_listening() -> bool {
    let Ok(addr) = API_ADDR.parse::<SocketAddr>() else {
        return false;
    };
    TcpStream::connect_timeout(&addr, Duration::from_millis(250)).is_ok()
}

pub fn api_is_healthy() -> bool {
    let Ok(addr) = API_ADDR.parse::<SocketAddr>() else {
        return false;
    };
    let Ok(mut stream) = TcpStream::connect_timeout(&addr, Duration::from_millis(200)) else {
        return false;
    };
    let _ = stream.set_read_timeout(Some(Duration::from_millis(250)));
    let _ = stream.set_write_timeout(Some(Duration::from_millis(250)));
    if stream
        .write_all(b"GET /api/health HTTP/1.1\r\nHost: 127.0.0.1\r\nConnection: close\r\n\r\n")
        .is_err()
    {
        return false;
    }
    let mut buf = [0u8; 256];
    match stream.read(&mut buf) {
        Ok(n) if n > 0 => String::from_utf8_lossy(&buf[..n]).contains("200 OK"),
        _ => false,
    }
}

pub fn wsl_is_available() -> bool {
    let mut status_cmd = Command::new("wsl.exe");
    status_cmd.arg("--status");
    configure_hidden(&mut status_cmd);
    if status_cmd.output().map(|o| o.status.success()).unwrap_or(false) {
        return true;
    }

    let mut ver_cmd = Command::new("wsl.exe");
    ver_cmd.arg("--version");
    configure_hidden(&mut ver_cmd);
    ver_cmd.output().map(|o| o.status.success()).unwrap_or(false)
}

pub fn detect_setup_state() -> SetupState {
    if !wsl_is_available() {
        return SetupState::WslUnavailable;
    }

    let mut list_cmd = Command::new("wsl.exe");
    list_cmd.args(["--list", "--quiet"]);
    configure_hidden(&mut list_cmd);
    let Ok(list_out) = list_cmd.output() else {
        return SetupState::WslUnavailable;
    };
    if !list_out.status.success() || !has_localbiolab_distro(&list_out.stdout) {
        return SetupState::DistroMissing;
    }

    let mut probe_cmd = Command::new("wsl.exe");
    probe_cmd.args([
        "-d",
        DISTRO_NAME,
        "-u",
        "root",
        "--",
        "bash",
        "-lc",
        "test -f /etc/localbiolab-ready && command -v pixi >/dev/null 2>&1 && python3 -c 'import yaml, jsonschema, requests' >/dev/null 2>&1",
    ]);
    configure_hidden(&mut probe_cmd);

    match probe_cmd.output() {
        Ok(out) if out.status.success() => SetupState::Ready,
        _ => SetupState::DistroNeedsBootstrap,
    }
}

pub fn request_enable_wsl_admin() -> Result<(), String> {
    let mut cmd = Command::new("powershell.exe");
    cmd.args([
        "-NoProfile",
        "-ExecutionPolicy",
        "Bypass",
        "-Command",
        "Start-Process wsl.exe -ArgumentList '--install --no-distribution' -Verb RunAs -Wait",
    ]);
    configure_hidden(&mut cmd);
    let out = cmd
        .output()
        .map_err(|e| format!("Failed to launch elevated WSL installer: {e}"))?;
    if out.status.success() {
        Ok(())
    } else {
        let detail = decode_wsl_output(&out.stderr);
        Err(format!(
            "WSL2 elevation did not complete cleanly ({}).",
            detail.trim()
        ))
    }
}

fn localbiolab_data_dir() -> PathBuf {
    if let Some(local_app_data) = std::env::var_os("LOCALAPPDATA") {
        PathBuf::from(local_app_data).join("LocalBiolab")
    } else if let Some(home) = std::env::var_os("USERPROFILE").or_else(|| std::env::var_os("HOME")) {
        PathBuf::from(home).join(".localbiolab")
    } else {
        std::env::temp_dir().join("LocalBiolab")
    }
}

fn default_runs_dir() -> PathBuf {
    if let Some(home) = std::env::var_os("USERPROFILE").or_else(|| std::env::var_os("HOME")) {
        PathBuf::from(home).join("LocalBiolab").join("runs")
    } else {
        localbiolab_data_dir().join("runs")
    }
}

pub fn build_http_agent(read_timeout_secs: u64) -> Result<ureq::Agent, String> {
    let builder = ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(15))
        .timeout_read(Duration::from_secs(read_timeout_secs));
    #[cfg(target_os = "windows")]
    let builder = {
        let connector = std::sync::Arc::new(
            native_tls::TlsConnector::new()
                .map_err(|e| format!("Failed initializing Windows TLS: {e}"))?,
        );
        builder.tls_connector(connector)
    };
    Ok(builder.build())
}

fn resolve_ubuntu_url() -> String {
    let sums_url = format!("{UBUNTU_BASE_DIR}SHA256SUMS");
    if let Ok(agent) = build_http_agent(20) {
        if let Ok(resp) = agent.get(&sums_url).call() {
            if let Ok(body) = resp.into_string() {
                if let Some(filename) = resolve_ubuntu_tarball_from_sha256sums(&body) {
                    return format!("{UBUNTU_BASE_DIR}{filename}");
                }
            }
        }
    }
    format!("{UBUNTU_BASE_DIR}{UBUNTU_FALLBACK_FILE}")
}

fn download_with_progress(
    url: &str,
    dest: &Path,
    tx: &Sender<SetupEvent>,
    p_start: f32,
    p_end: f32,
) -> Result<(), String> {
    let agent = build_http_agent(120)?;
    let resp = agent
        .get(url)
        .call()
        .map_err(|e| format!("Download failed ({url}): {e}"))?;

    let total_bytes: Option<u64> = resp
        .header("Content-Length")
        .and_then(|v| v.parse::<u64>().ok());

    if let Some(parent) = dest.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("Failed creating temp directory: {e}"))?;
    }
    let mut out = fs::File::create(dest).map_err(|e| format!("Failed creating {}: {e}", dest.display()))?;
    let mut reader = resp.into_reader();
    let mut buf = [0u8; 64 * 1024];
    let mut downloaded: u64 = 0;
    let mut last_report = Instant::now();

    loop {
        let n = reader
            .read(&mut buf)
            .map_err(|e| format!("Network read error: {e}"))?;
        if n == 0 {
            break;
        }
        out.write_all(&buf[..n])
            .map_err(|e| format!("Disk write error: {e}"))?;
        downloaded += n as u64;

        if last_report.elapsed() >= Duration::from_millis(120) {
            if let Some(total) = total_bytes {
                if total > 0 {
                    let frac = (downloaded as f32 / total as f32).clamp(0.0, 1.0);
                    let _ = tx.send(SetupEvent::Progress(p_start + frac * (p_end - p_start)));
                    let mb_done = downloaded as f64 / (1024.0 * 1024.0);
                    let mb_tot = total as f64 / (1024.0 * 1024.0);
                    let _ = tx.send(SetupEvent::Step(format!(
                        "Downloading Linux runtime ({mb_done:.1} / {mb_tot:.1} MB)..."
                    )));
                }
            } else {
                let mb_done = downloaded as f64 / (1024.0 * 1024.0);
                let _ = tx.send(SetupEvent::Step(format!(
                    "Downloading Linux runtime ({mb_done:.1} MB)..."
                )));
            }
            last_report = Instant::now();
        }
    }
    out.flush().map_err(|e| format!("Disk flush error: {e}"))?;
    let _ = tx.send(SetupEvent::Progress(p_end));
    Ok(())
}

pub fn provision_localbiolab_wsl(tx: &Sender<SetupEvent>) -> Result<(), String> {
    let data_dir = localbiolab_data_dir();
    let tmp_tar = data_dir.join("tmp").join("ubuntu-base.tar.gz");
    let wsl_dir = data_dir.join("wsl");

    let _ = tx.send(SetupEvent::Progress(0.03));
    let _ = tx.send(SetupEvent::Step("Checking existing WSL2 environment...".into()));

    if !wsl_is_available() {
        return Err("WSL2 is not enabled yet. Click 'Enable WSL2 (Admin)' first.".into());
    }

    let mut list_cmd = Command::new("wsl.exe");
    list_cmd.args(["--list", "--quiet"]);
    configure_hidden(&mut list_cmd);
    let list_out = list_cmd
        .output()
        .map_err(|e| format!("Unable to invoke wsl.exe: {e}"))?;

    // Windows WSL2 returns a non-zero status on `wsl --list --quiet` when no distros are installed yet.
    let distro_exists = list_out.status.success() && has_localbiolab_distro(&list_out.stdout);
    if !distro_exists {
        let url = resolve_ubuntu_url();
        let _ = tx.send(SetupEvent::Log(format!("Fetching Ubuntu 24.04 base from {url}")));
        let _ = tx.send(SetupEvent::Step("Downloading minimal Linux runtime...".into()));
        download_with_progress(&url, &tmp_tar, tx, 0.05, 0.42)?;

        let _ = tx.send(SetupEvent::Step("Importing LocalBiolab WSL2 environment...".into()));
        let _ = tx.send(SetupEvent::Progress(0.45));
        fs::create_dir_all(&wsl_dir)
            .map_err(|e| format!("Failed creating WSL data folder {}: {e}", wsl_dir.display()))?;

        let mut import_cmd = Command::new("wsl.exe");
        import_cmd.arg("--import").arg(DISTRO_NAME).arg(&wsl_dir).arg(&tmp_tar).args(["--version", "2"]);
        configure_hidden(&mut import_cmd);
        let import_out = import_cmd
            .output()
            .map_err(|e| format!("Failed running wsl --import: {e}"))?;

        let _ = fs::remove_file(&tmp_tar);
        if !import_out.status.success() {
            let err_msg = decode_wsl_output(&import_out.stderr);
            let out_msg = decode_wsl_output(&import_out.stdout);
            return Err(format!(
                "Failed importing LocalBiolab WSL2 distro: {} {}",
                out_msg.trim(),
                err_msg.trim()
            ));
        }
        let _ = tx.send(SetupEvent::Log("Imported dedicated LocalBiolab WSL2 distro.".into()));
    } else {
        let _ = tx.send(SetupEvent::Log("Dedicated LocalBiolab WSL2 distro already exists; repairing packages...".into()));
    }

    let _ = tx.send(SetupEvent::Progress(0.52));
    let _ = tx.send(SetupEvent::Step(
        "Installing Python 3, bioinformatics dependencies, and Pixi...".into(),
    ));

    let bootstrap_script = format!(
        r#"set -euo pipefail
export DEBIAN_FRONTEND=noninteractive
echo "[0/4] Checking WSL2 DNS and network connectivity..."
if ! getent ahosts archive.ubuntu.com >/dev/null 2>&1; then
  echo "WSL2 default DNS failed; applying fallback nameservers (1.1.1.1 / 8.8.8.8 / 9.9.9.9)..."
  cat >/etc/wsl.conf <<'EOF'
[network]
generateResolvConf = false
EOF
  rm -f /etc/resolv.conf
  printf "nameserver 1.1.1.1\nnameserver 8.8.8.8\nnameserver 9.9.9.9\n" >/etc/resolv.conf
  chmod 0644 /etc/resolv.conf
fi
if ! getent ahosts archive.ubuntu.com >/dev/null 2>&1; then
  echo "ERROR: WSL2 cannot resolve archive.ubuntu.com. Check your Windows VPN/firewall or run 'wsl --shutdown' in PowerShell and retry." >&2
  exit 1
fi
echo "[1/4] Updating Ubuntu package index..."
apt-get update -o Acquire::Retries=3 -o Acquire::ForceIPv4=true -qq || apt-get update -o Acquire::Retries=3 -qq
if ! apt-cache show python3 >/dev/null 2>&1; then
  echo "ERROR: Ubuntu package index is still empty after apt-get update. Check network/proxy/firewall access inside WSL2 and retry." >&2
  exit 1
fi
echo "[2/4] Installing Python 3 and core packages..."
apt-get install -y -o Acquire::Retries=3 -qq --no-install-recommends python3 python3-yaml python3-jsonschema python3-requests ca-certificates curl tar bzip2 gzip xz-utils unzip procps
echo "[3/4] Installing Pixi package manager to /usr/local/bin..."
mkdir -p /usr/local/bin
curl -fsSL '{PIXI_URL}' | tar -xz -C /usr/local/bin pixi
chmod 0755 /usr/local/bin/pixi
echo "[4/4] Configuring PATH and verifying environment..."
cat >/etc/profile.d/localbiolab.sh <<'EOF'
export PATH="/usr/local/bin:$HOME/.pixi/bin:$PATH"
export LANG=C.UTF-8
export LC_ALL=C.UTF-8
export PYTHONUTF8=1
EOF
chmod 0644 /etc/profile.d/localbiolab.sh
touch /root/.bashrc
grep -q 'localbiolab.sh' /root/.bashrc || echo 'source /etc/profile.d/localbiolab.sh' >> /root/.bashrc
export PATH="/usr/local/bin:$HOME/.pixi/bin:$PATH"
pixi --version
python3 -c "import yaml, jsonschema, requests; print('Python backend dependencies OK')"
touch /etc/localbiolab-ready
echo "LocalBiolab WSL2 setup complete."
"#
    );

    let mut boot_cmd = Command::new("wsl.exe");
    boot_cmd
        .args(["-d", DISTRO_NAME, "-u", "root", "--", "bash", "-lc", &bootstrap_script])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    configure_hidden(&mut boot_cmd);

    let mut child = boot_cmd
        .spawn()
        .map_err(|e| format!("Failed starting bootstrap inside WSL2: {e}"))?;

    let stderr_handle = child.stderr.take().map(|err_stream| {
        let tx_err = tx.clone();
        thread::spawn(move || {
            let reader = BufReader::new(err_stream);
            for line in reader.lines().map_while(Result::ok) {
                let trimmed = line.trim();
                if !trimmed.is_empty() {
                    let _ = tx_err.send(SetupEvent::Log(trimmed.to_string()));
                }
            }
        })
    });

    if let Some(out_stream) = child.stdout.take() {
        let reader = BufReader::new(out_stream);
        for line in reader.lines().map_while(Result::ok) {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if trimmed.starts_with("[0/4]") {
                let _ = tx.send(SetupEvent::Progress(0.54));
                let _ = tx.send(SetupEvent::Step("Checking WSL2 DNS and network...".into()));
            } else if trimmed.starts_with("[1/4]") {
                let _ = tx.send(SetupEvent::Progress(0.58));
                let _ = tx.send(SetupEvent::Step("Updating Ubuntu package index...".into()));
            } else if trimmed.starts_with("[2/4]") {
                let _ = tx.send(SetupEvent::Progress(0.68));
                let _ = tx.send(SetupEvent::Step("Installing Python 3 and core libraries...".into()));
            } else if trimmed.starts_with("[3/4]") {
                let _ = tx.send(SetupEvent::Progress(0.84));
                let _ = tx.send(SetupEvent::Step("Installing Pixi and adding to PATH...".into()));
            } else if trimmed.starts_with("[4/4]") {
                let _ = tx.send(SetupEvent::Progress(0.94));
                let _ = tx.send(SetupEvent::Step("Verifying Python & Pixi...".into()));
            }
            let _ = tx.send(SetupEvent::Log(trimmed.to_string()));
        }
    }

    if let Some(h) = stderr_handle {
        let _ = h.join();
    }

    let status = child
        .wait()
        .map_err(|e| format!("Failed waiting for WSL2 bootstrap: {e}"))?;
    if !status.success() {
        return Err(format!(
            "WSL2 package setup exited with code {}. See the log details below.",
            status.code().unwrap_or(-1)
        ));
    }

    let _ = tx.send(SetupEvent::Progress(1.0));
    let _ = tx.send(SetupEvent::Step("Ready! Starting LocalBiolab...".into()));
    Ok(())
}

fn read_log_tail(log_path: &Path, max_lines: usize) -> String {
    let Ok(content) = fs::read_to_string(log_path) else {
        return String::new();
    };
    let lines: Vec<&str> = content
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .collect();
    if lines.is_empty() {
        return String::new();
    }
    let start = lines.len().saturating_sub(max_lines);
    lines[start..].join("\n")
}

pub fn launch_backend_and_desktop(
    install_dir: &Path,
    forwarded_args: &[String],
    on_desktop_started: impl FnOnce(),
) -> Result<(), String> {
    let mut backend_child: Option<Child> = None;

    if !api_is_listening() {
        let raw_dir = install_dir.to_string_lossy();
        let wsl_root = windows_path_to_wsl(&raw_dir)
            .ok_or_else(|| format!("Cannot translate install path to WSL: {raw_dir}"))?;
        let quoted_root = wsl_root.replace('\'', "'\\''");

        let runs_dir = default_runs_dir();
        fs::create_dir_all(&runs_dir)
            .map_err(|e| format!("Failed creating runs directory {}: {e}", runs_dir.display()))?;
        let raw_runs = runs_dir.to_string_lossy();
        let wsl_runs = windows_path_to_wsl(&raw_runs)
            .ok_or_else(|| format!("Cannot translate runs path to WSL: {raw_runs}"))?;
        let quoted_runs = wsl_runs.replace('\'', "'\\''");

        let bash_cmd = format!(
            "export PATH=/usr/local/bin:\"$HOME/.pixi/bin:$PATH\" LANG=C.UTF-8 LC_ALL=C.UTF-8 PYTHONUTF8=1 && cd '{quoted_root}' && PYTHONPATH='{quoted_root}' python3 -m localbiolab.cli serve --host 127.0.0.1 --port 8765 --runs-dir '{quoted_runs}'"
        );

        let log_path = localbiolab_data_dir().join("backend.log");
        if let Some(parent) = log_path.parent() {
            let _ = fs::create_dir_all(parent);
        }

        let mut srv = Command::new("wsl.exe");
        srv.args(["-d", DISTRO_NAME, "-u", "root", "--", "bash", "-lc", &bash_cmd]);
        if let Ok(stdout_file) = fs::File::create(&log_path) {
            if let Ok(stderr_file) = stdout_file.try_clone() {
                srv.stdout(Stdio::from(stdout_file))
                    .stderr(Stdio::from(stderr_file));
            } else {
                srv.stdout(Stdio::from(stdout_file)).stderr(Stdio::null());
            }
        } else {
            srv.stdout(Stdio::null()).stderr(Stdio::null());
        }
        configure_hidden(&mut srv);

        let mut child = srv
            .spawn()
            .map_err(|e| format!("Failed starting LocalBiolab backend in WSL2: {e}"))?;

        let deadline = Instant::now() + Duration::from_secs(25);
        let mut ready = false;
        while Instant::now() < deadline {
            if api_is_healthy() {
                ready = true;
                break;
            }
            if let Ok(Some(exit)) = child.try_wait() {
                let tail = read_log_tail(&log_path, 15);
                let detail = if tail.is_empty() {
                    String::new()
                } else {
                    format!("\n\nBackend log ({}):\n{tail}", log_path.display())
                };
                return Err(format!(
                    "LocalBiolab Python backend exited early (status {}). Try running Setup / Repair.{detail}",
                    exit.code().unwrap_or(-1)
                ));
            }
            thread::sleep(Duration::from_millis(25));
        }
        if !ready {
            let _ = child.kill();
            let _ = child.wait();
            let tail = read_log_tail(&log_path, 15);
            let detail = if tail.is_empty() {
                String::new()
            } else {
                format!("\n\nBackend log ({}):\n{tail}", log_path.display())
            };
            return Err(format!(
                "Timed out waiting for LocalBiolab backend on 127.0.0.1:8765.{detail}"
            ));
        }
        backend_child = Some(child);
    }

    let desktop_exe = install_dir.join("localbiolab-desktop.exe");
    if !desktop_exe.is_file() {
        if let Some(mut ch) = backend_child {
            let _ = ch.kill();
            let _ = ch.wait();
        }
        return Err(format!(
            "Desktop binary not found at {}",
            desktop_exe.display()
        ));
    }

    let mut gui_cmd = Command::new(&desktop_exe);
    gui_cmd.current_dir(install_dir);
    if !forwarded_args.is_empty() {
        gui_cmd.args(forwarded_args);
    }

    let mut gui_child = gui_cmd
        .spawn()
        .map_err(|e| format!("Failed launching {}: {e}", desktop_exe.display()))?;

    on_desktop_started();

    let _ = gui_child.wait();

    if let Some(mut ch) = backend_child {
        let mut stop_cmd = Command::new("wsl.exe");
        stop_cmd.args([
            "-d",
            DISTRO_NAME,
            "-u",
            "root",
            "--",
            "pkill",
            "-f",
            "localbiolab.cli serve",
        ]);
        configure_hidden(&mut stop_cmd);
        let _ = stop_cmd.output();
        let _ = ch.kill();
        let _ = ch.wait();
    }

    Ok(())
}

#[derive(Debug, Clone)]
pub struct ToolCatalogItem {
    pub id: String,
    pub name: String,
    pub category: String,
    pub env_size_mb: f64,
    pub db_size_gb: f64,
}

fn parse_tool_manifest_item(text: &str) -> Option<ToolCatalogItem> {
    let mut id = String::new();
    let mut name = String::new();
    let mut category = String::new();
    let mut has_local = false;
    let mut in_backends = false;
    let mut in_local = false;
    let mut env_size_mb = 0.0_f64;
    let mut db_size_gb = 0.0_f64;

    for raw_line in text.lines() {
        let line = raw_line.trim_end();
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let indent = line.len().saturating_sub(line.trim_start().len());
        if indent == 0 {
            in_backends = trimmed == "backends:";
            in_local = false;
            if let Some(v) = trimmed.strip_prefix("id:") {
                id = v.trim().trim_matches('"').trim_matches('\'').to_string();
            } else if let Some(v) = trimmed.strip_prefix("name:") {
                name = v.trim().trim_matches('"').trim_matches('\'').to_string();
            } else if let Some(v) = trimmed.strip_prefix("category:") {
                category = v.trim().trim_matches('"').trim_matches('\'').to_string();
            }
        } else if in_backends {
            if indent == 2 {
                in_local = trimmed == "local:";
                if in_local {
                    has_local = true;
                }
            } else if in_local {
                if let Some(v) = trimmed.strip_prefix("env_size_mb:") {
                    if let Ok(n) = v.trim().parse::<f64>() {
                        env_size_mb = n;
                    }
                } else if let Some(v) = trimmed.strip_prefix("db_size_gb:") {
                    if let Ok(n) = v.trim().parse::<f64>() {
                        db_size_gb = n;
                    }
                }
            }
        }
    }

    if !has_local || id.is_empty() || name.is_empty() {
        return None;
    }
    Some(ToolCatalogItem {
        id,
        name,
        category: if category.is_empty() {
            "other".to_string()
        } else {
            category
        },
        env_size_mb,
        db_size_gb,
    })
}

pub fn scan_local_tools(install_dir: &Path) -> Vec<ToolCatalogItem> {
    let tools_dir = install_dir.join("tools");
    let mut items = Vec::new();
    let Ok(entries) = fs::read_dir(&tools_dir) else {
        return items;
    };
    for entry in entries.flatten() {
        let p = entry.path();
        if !p.is_dir() {
            continue;
        }
        let direct_manifest = p.join("tool.yaml");
        if direct_manifest.is_file() {
            if let Ok(txt) = fs::read_to_string(&direct_manifest) {
                if let Some(item) = parse_tool_manifest_item(&txt) {
                    items.push(item);
                }
            }
            continue;
        }
        if let Ok(sub_entries) = fs::read_dir(&p) {
            for sub in sub_entries.flatten() {
                let mp = sub.path().join("tool.yaml");
                if mp.is_file() {
                    if let Ok(txt) = fs::read_to_string(&mp) {
                        if let Some(item) = parse_tool_manifest_item(&txt) {
                            items.push(item);
                        }
                    }
                }
            }
        }
    }
    items.sort_by(|a, b| a.category.cmp(&b.category).then_with(|| a.name.cmp(&b.name)));
    items
}

pub fn read_preinstall_selection(install_dir: &Path, catalog: &[ToolCatalogItem]) -> BTreeSet<String> {
    let path = install_dir.join("preinstall_selection.txt");
    let Ok(content) = fs::read_to_string(&path) else {
        return BTreeSet::new();
    };
    let tokens: BTreeSet<String> = content
        .lines()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .collect();
    if tokens.is_empty() {
        return BTreeSet::new();
    }
    let want_all = tokens.contains("all");
    let mut out = BTreeSet::new();
    for item in catalog {
        if item.db_size_gb >= 10.0 {
            continue;
        }
        if want_all || tokens.contains(&item.category) || tokens.contains(&item.id) {
            out.insert(item.id.clone());
        }
    }
    out
}

pub fn has_preinstall_selection_file(install_dir: &Path) -> bool {
    install_dir.join("preinstall_selection.txt").is_file()
}

pub fn clear_preinstall_selection(install_dir: &Path) {
    let _ = fs::remove_file(install_dir.join("preinstall_selection.txt"));
}

pub fn install_selected_tools_in_wsl(
    install_dir: &Path,
    tool_ids: &[String],
    tx: &Sender<SetupEvent>,
) -> Result<(), String> {
    if tool_ids.is_empty() {
        return Ok(());
    }
    let raw_dir = install_dir.to_string_lossy();
    let wsl_root = windows_path_to_wsl(&raw_dir)
        .ok_or_else(|| format!("Cannot translate install path to WSL: {raw_dir}"))?;
    let quoted_root = wsl_root.replace('\'', "'\\''");
    let quoted_ids: Vec<String> = tool_ids
        .iter()
        .map(|id| format!("'{}'", id.replace('\'', "'\\''")))
        .collect();

    let bash_cmd = format!(
        "export PATH=/usr/local/bin:\"$HOME/.pixi/bin:$PATH\" LANG=C.UTF-8 LC_ALL=C.UTF-8 PYTHONUTF8=1 && cd '{quoted_root}' && PYTHONPATH='{quoted_root}' python3 -u -m localbiolab.cli install {}",
        quoted_ids.join(" ")
    );

    let _ = tx.send(SetupEvent::Step(format!(
        "Installing {} selected bioinformatics tool(s)...",
        tool_ids.len()
    )));
    let _ = tx.send(SetupEvent::Progress(0.02));

    let mut cmd = Command::new("wsl.exe");
    cmd.args(["-d", DISTRO_NAME, "-u", "root", "--", "bash", "-lc", &bash_cmd])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    configure_hidden(&mut cmd);

    let mut child = cmd
        .spawn()
        .map_err(|e| format!("Failed running batch tool installer in WSL2: {e}"))?;

    let stderr_handle = child.stderr.take().map(|err_stream| {
        let tx_err = tx.clone();
        thread::spawn(move || {
            let reader = BufReader::new(err_stream);
            for line in reader.lines().map_while(Result::ok) {
                let trimmed = line.trim();
                if !trimmed.is_empty() {
                    let _ = tx_err.send(SetupEvent::Log(trimmed.to_string()));
                }
            }
        })
    });

    let total_f = tool_ids.len().max(1) as f32;
    if let Some(out_stream) = child.stdout.take() {
        let reader = BufReader::new(out_stream);
        for line in reader.lines().map_while(Result::ok) {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some(rest) = trimmed.strip_prefix('[') {
                if let Some((frac_part, msg_part)) = rest.split_once(']') {
                    if let Some((cur_s, tot_s)) = frac_part.split_once('/') {
                        if let (Ok(cur), Ok(tot)) = (cur_s.parse::<usize>(), tot_s.parse::<usize>()) {
                            let denom = (tot.max(1) as f32).max(total_f);
                            let base = if msg_part.trim_start().starts_with("Installed")
                                || msg_part.trim_start().starts_with("Already installed")
                            {
                                (cur as f32) / denom
                            } else {
                                ((cur.saturating_sub(1)) as f32 + 0.25) / denom
                            };
                            let _ = tx.send(SetupEvent::Progress(base.clamp(0.02, 1.0)));
                        }
                    }
                    let _ = tx.send(SetupEvent::Step(trimmed.to_string()));
                }
            }
            let _ = tx.send(SetupEvent::Log(trimmed.to_string()));
        }
    }

    if let Some(h) = stderr_handle {
        let _ = h.join();
    }

    let status = child
        .wait()
        .map_err(|e| format!("Failed waiting for tool installation: {e}"))?;
    if !status.success() {
        return Err(format!(
            "Tool batch installation exited with code {}. See log details below.",
            status.code().unwrap_or(-1)
        ));
    }

    let _ = tx.send(SetupEvent::Progress(1.0));
    let _ = tx.send(SetupEvent::Step("Selected tools installed! Launching LocalBiolab...".into()));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converts_windows_paths_to_wsl() {
        assert_eq!(
            windows_path_to_wsl(r"C:\Program Files\LocalBiolab"),
            Some("/mnt/c/Program Files/LocalBiolab".to_string())
        );
        assert_eq!(
            windows_path_to_wsl(r"\\?\D:\Apps\LocalBiolab\"),
            Some("/mnt/d/Apps/LocalBiolab".to_string())
        );
        assert_eq!(windows_path_to_wsl("E:/"), Some("/mnt/e".to_string()));
        assert_eq!(windows_path_to_wsl("relative/path"), None);
    }

    #[test]
    fn decodes_utf16le_wsl_distro_list() {
        let text = "Ubuntu\r\n* LocalBiolab\r\n";
        let mut bytes = vec![0xFF, 0xFE];
        for unit in text.encode_utf16() {
            bytes.extend_from_slice(&unit.to_le_bytes());
        }
        assert_eq!(
            parse_distro_list(&bytes),
            vec!["Ubuntu".to_string(), "LocalBiolab".to_string()]
        );
        assert!(has_localbiolab_distro(&bytes));
    }

    #[test]
    fn decodes_utf16le_without_bom() {
        let text = "LocalBiolab\r\n";
        let mut bytes = Vec::new();
        for unit in text.encode_utf16() {
            bytes.extend_from_slice(&unit.to_le_bytes());
        }
        assert!(has_localbiolab_distro(&bytes));
    }

    #[test]
    fn resolves_latest_ubuntu_tarball_from_sha256sums() {
        let sums = "\
6bc2cde3930ad088b3bb46fa45279e96d25bc3810f209850ecbe4722711874f9 *ubuntu-base-24.04.3-base-amd64.tar.gz
c1e67ef7b17a6300e136118bd1dc04725009cb376c1aad10abcf8cd453628d58 *ubuntu-base-24.04.4-base-amd64.tar.gz
e77b6f10c2590cef872b33ee9f635a0e3fd1f57fb074c0e52b5c7f56147a0c86 *ubuntu-base-24.04.5-base-amd64.tar.gz
1111111111111111111111111111111111111111111111111111111111111111 *ubuntu-base-24.04.5-base-arm64.tar.gz
";
        assert_eq!(
            resolve_ubuntu_tarball_from_sha256sums(sums),
            Some("ubuntu-base-24.04.5-base-amd64.tar.gz".to_string())
        );
    }

    #[test]
    fn builds_http_agent_with_tls_backend() {
        assert!(build_http_agent(10).is_ok());
    }

    #[test]
    fn parses_tool_manifest_for_bulk_picker() {
        let yaml = "\
id: gromacs-md
name: GROMACS Production MD Simulation
category: structure
backends:
  local:
    requirements:
      env_size_mb: 650
      db_size_gb: 0
";
        let item = parse_tool_manifest_item(yaml).expect("should parse local tool");
        assert_eq!(item.id, "gromacs-md");
        assert_eq!(item.category, "structure");
        assert_eq!(item.env_size_mb, 650.0);
        assert_eq!(item.db_size_gb, 0.0);
    }
}
