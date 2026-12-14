# LocalBiolab License

**LocalBiolab** (the desktop GUI, Python workflow orchestrator, plugin manifests, and wrapper scripts authored in this repository) is licensed under the **MIT License** below.

## Third-Party Tools, Assets & Legal Compliance

- **Isolated Runtime Orchestration:** LocalBiolab does **not** bundle, statically link, or relicense external bioinformatics binaries or AI model weights. Users install upstream tools locally into isolated **Pixi / Micromamba** environments (`~/.local/share/localbiolab/envs/<tool-id>/`) or invoke public online APIs, and LocalBiolab executes them as separate processes via CLI/HTTP. Each upstream tool remains governed solely by its own license (including GPL-2.0/3.0, LGPL-2.1, Apache-2.0, BSD-3-Clause, MIT, or Non-Commercial Academic licenses such as Cyscore), as documented in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) and each plugin's `tool.yaml`.
- **Bundled Assets:** Redistributed frontend/typography assets (`3Dmol.js`, `IBM Plex Sans`, `JetBrains Mono`) and public benchmark data (`GSE52778`) retain their respective upstream licenses and copyright notices in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

---

## MIT License

Copyright (c) 2026 Victor Emil Kaspersen

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
