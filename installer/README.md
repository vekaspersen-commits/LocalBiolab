# LocalBiolab Windows Installer (`installer/`)

Everything needed to package LocalBiolab into a standalone Windows setup wizard (`LocalBiolab-Setup-1.1.1.exe`) lives inside this folder—with zero modifications to the rest of the repository.

## What the `.exe` Wizard Does

1. **Standard Windows Install Wizard (NSIS Modern UI 2):**
   - Welcome, GNU GPL-3.0 License, Optional Components (Desktop shortcut, Start Menu shortcuts, optional right-click *"Open with LocalBiolab"* for `.yaml` files without changing your default `.yaml` editor), Install Folder, and Add/Remove Programs uninstaller.
   - Requests Windows Administrator rights (UAC) so it can install into `Program Files` and enable **WSL2** (`wsl.exe --install --no-distribution`) if the PC doesn't have it yet (prompting a reboot if Windows requires one, and automatically resuming on next login).
2. **Zero-Knowledge First-Time Setup (`LocalBiolab.exe`):**
   - On first launch, checks WSL2 and automatically downloads a minimal Ubuntu 24.04 runtime (~30 MB), imports a dedicated `LocalBiolab` WSL2 distro (no Linux username/password prompts), installs Python 3 + `pyyaml`/`jsonschema`/`requests` + **Pixi** on `PATH`.
   - On every normal launch, starts the LocalBiolab Python backend inside `LocalBiolab` WSL2 using the installed folder's `/mnt/<drive>/...` path and opens the native desktop GUI (`localbiolab-desktop.exe`).
   - Individual bioinformatics tools stay lightweight and install on demand inside the app with one-click install buttons.

## Building the Installer on Linux / WSL2

Prerequisites:
- `cargo-xwin` (for cross-compiling Windows `.exe` binaries)
- `nsis` (`makensis` for packaging `LocalBiolab-Setup-1.1.1.exe`)

If `nsis` is not installed yet:

```bash
sudo apt update && sudo apt install -y nsis
```

Then build the installer in one command:

```bash
chmod +x installer/build.sh
./installer/build.sh
```

Output file:
- `installer/dist/LocalBiolab-Setup-1.1.1.exe`

Pass `--rebuild-desktop` if you also want to recompile `desktop/target/x86_64-pc-windows-msvc/release/localbiolab-desktop.exe`.

## Sharing with Users (Direct Download or GitHub Releases)

You can upload `LocalBiolab-Setup-1.1.1.exe` directly to a GitHub Release or share the file via Google Drive / OneDrive / Discord / USB.

### Note to Include for First-Time Downloaders

Because the `.exe` is not paid-code-signed yet, Windows SmartScreen will show a blue prompt the first time someone runs it:
1. Click **More info**
2. Click **Run anyway**
3. Approve the Windows Administrator prompt if WSL2 needs to be enabled, restart if Windows asks, and LocalBiolab will finish setting up Python and Pixi automatically when it opens.
