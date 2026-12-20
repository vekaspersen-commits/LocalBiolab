# LocalBiolab License

Copyright (c) 2026 Victor Emil Kaspersen

**LocalBiolab** (the desktop GUI, Python workflow orchestrator, installer launcher, plugin manifests, and wrapper scripts authored in this repository) is licensed under the **GNU General Public License v3.0 (GPL-3.0-or-later)** — see the complete license text in [`LICENSE`](LICENSE).

## Commercial / Dual-Licensing

Under GNU GPL-3.0, anyone may freely use, study, modify, and redistribute LocalBiolab, provided any redistributed modifications remain open source under GPL-3.0. For organizations wishing to incorporate LocalBiolab into proprietary / closed-source products without GPL-3.0 share-alike obligations, alternative commercial licensing is available upon request from **Victor Emil Kaspersen** (`vekaspersen@gmail.com`).

## Third-Party Tools, Assets & Legal Compliance

- **Isolated Runtime Orchestration:** LocalBiolab does **not** bundle, statically link, or relicense external bioinformatics binaries or AI model weights. Users install upstream tools locally into isolated **Pixi / Micromamba** environments (`~/.local/share/localbiolab/envs/<tool-id>/`) or invoke public online APIs, and LocalBiolab executes them as separate processes via CLI/HTTP. Each upstream tool remains governed solely by its own license (including GPL-2.0/3.0, LGPL-2.1, Apache-2.0, BSD-3-Clause, MIT, or Non-Commercial Academic licenses such as Cyscore), as documented in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) and each plugin's `tool.yaml`.
- **Bundled Assets:** Redistributed frontend/typography assets (`3Dmol.js`, `IBM Plex Sans`, `JetBrains Mono`, Rust/Python dependencies) and public benchmark data (`GSE52778`) retain their respective permissive upstream licenses (`BSD-3-Clause`, `SIL OFL-1.1`, `MIT`, `Apache-2.0`, `CC-BY-4.0`) in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
- **User Responsibility Disclaimer:** License labels shown in LocalBiolab are provided as a best-effort convenience and are not legal advice. It is ultimately the user's responsibility to verify and comply with the upstream license terms of every third-party tool, AI model weight, database, and online API they use for their specific use case.
