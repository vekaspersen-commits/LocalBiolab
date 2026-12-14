# How to Use LocalBiolab

LocalBiolab is a local-first desktop workbench for building, running, inspecting, and sharing reproducible bioinformatics pipelines—without terminal friction or shared-environment conflicts.

---

## 1. Installation & First-Run Setup

### Windows (`LocalBiolab-Setup-0.1.0.exe`)
1. Run `LocalBiolab-Setup-0.1.0.exe` and follow the wizard.
   - On the **Components** page, you can optionally check **Pre-install Tool Suites** (e.g. *All Local Tools*, *3D Structure & GROMACS MD*, *Docking & Cheminformatics*, *DNA, Cloning & SynBio*).
2. When **LocalBiolab** launches for the first time, it checks WSL2 and provisions an isolated `LocalBiolab` Linux environment with Python 3 and Pixi.
3. If you checked tool suites during setup (or click **Set Up / Pre-install Tools** in the launcher), you can review, select all, or uncheck individual tools before installing them in one batch. You can always skip and install tools later inside the app.
4. To re-open the setup & bulk pre-installer later on Windows, use **Start Menu -> LocalBiolab -> Setup or Repair Environment** (`LocalBiolab.exe --setup`).

### Linux (From Source)
```bash
python3 -m localbiolab.cli serve
# In another terminal (with Rust cargo installed):
cargo run --release --manifest-path desktop/Cargo.toml
```

---

## 2. Installing Bioinformatics Tools (Individual or Bulk)

Every local tool runs in its own isolated Pixi or Micromamba environment (`~/.local/share/localbiolab/envs/<tool-id>/`).

- **Bulk Install inside the App:** Click **Bulk Install...** at the top of the left **Tools** panel (or in the **Settings** tab). Use **Select All Missing** or toggle entire categories, then click **Install Selected** to install everything you need in one run.
- **Single Tool Install:** Click **Install local** on any tool card in the left **Tools** panel.
- **Command Line:**
  ```bash
  python3 -m localbiolab.cli install --all-local
  python3 -m localbiolab.cli install --category structure
  python3 -m localbiolab.cli install gromacs-ligand-prep gromacs-system-prep gromacs-md gromacs-stability
  ```
- **GPU Adaptation:** Tools with optional GPU support (such as `gromacs-md`) automatically inspect your hardware at install time:
  - **NVIDIA GPU detected (`nvidia-smi`):** installs CUDA-accelerated GROMACS (`nompi_cuda*`).
  - **AMD / Intel GPU or CPU-only:** installs standard `conda-forge` GROMACS with OpenCL + multi-threaded OpenMP CPU support (`compute_device: auto` falls back to CPU automatically if no GPU runtime is active).

---

## 3. Building & Running Pipelines on the Workbench

1. **Start from a Preset or Blank Canvas:** Pick one of the **9 curated presets** covering all **80 modular tools across 10 categories** in the top bar — including **2 Published Benchmarks** (*Trypsin–BPTI `2PTC` Interface & Affinity*, *Himes et al. 2014 Airway Dexamethasone RNA-Seq*), **1 Quick Start** (*AlphaFold vs Experimental Structure Repair, Relax & Homology QC*), and **6 Flagship Full-Stack Pipelines** (*Enzyme Engineering & Cloning*, *Drug Discovery Docking & GROMACS MD*, *De Novo Binder & Antibody Design*, *RNA-Seq QC, Salmon & Volcano Enrichment*, *Genomics Variants, Sequence QC & Phylogeny*, and *iGEM SynBio Construct Design, Cloning & Wet-Lab Stats*) — or drag tools from the left **Tools** panel onto the canvas.
2. **Edit & Arrange Faster on the Canvas:** Right-click any node to **Duplicate node** or toggle a pause point, right-click empty canvas to **Auto-layout pipeline** (or click **Tidy layout** / **Undo** / **Redo** in the bottom-right canvas toolbar). Keyboard shortcuts on the Workbench: `Ctrl+Z` (Undo), `Ctrl+Y` / `Ctrl+Shift+Z` (Redo), `Ctrl+D` (Duplicate selected node), `Ctrl+S` (Save pipeline), `Delete` / `Backspace` (Delete selected node).
3. **Wire Typed Ports:** Connect output pins to compatible input pins. LocalBiolab color-codes ports by biological data type (sequences, alignments, structures, ligands, MD bundles, tables, plots) and blocks mismatched connections before execution.
4. **Configure Parameters & Resources:** Click any node to edit its plain-English parameters, upload local files with **Browse...**, switch **Local** vs **Online** mode (on hybrid tools like `jackhmmer`), or adjust **CPU Cores**.
5. **Validate & Run (with Pause, Breakpoints & Live Edits):** Click **Validate** to verify the graph, or **Run** to execute steps in topological order.
   - **Breakpoints (`PAUSE`):** Right-click any node (or check *Pause pipeline after this step* in the inspector) to set a breakpoint before launching.
   - **Pause & Inspect Mid-Run:** Click **Pause** at any time to finish the active step and pause cleanly. While paused, click **Inspect Results** to check intermediate outputs generated so far, modify parameters/CPU cores on any queued downstream node, and click **Resume** (or **Stop** to cancel remaining steps cleanly).

---

## 4. Viewing & Exporting Results

Open the **Results** tab after a run finishes:
- **3D Structures & MD Trajectories:** Interactive `3Dmol.js` Obsidian Bio-Bench viewer with Cartoon/Surface/Stick styles, ligand pocket & H-bond overlays, snapshot export, and **Play / Pause + timeline scrubber + FPS speed controls** for multi-frame MD trajectories (`trajectory_movie.pdb`) and multi-pose docking results.
- **Alignments & Sequences:** Matrix, Wrapped, FASTA Cards, and Identity-to-Reference views with motif search and zoom.
- **Interactive Volcano Plot & Domain Tables:** Differential-expression tables (`de_results.tsv`) open an interactive **Volcano Plot** (`|log2FC|` and `FDR` cutoffs, gene hover inspection, and one-click significant-hit export) plus a sortable **Table** view. Domain-aware KPI pills, status badges, and quick filters are also automatically shown for Pathway Enrichment, Wet-Lab Group Stats / qPCR ($2^{-\Delta\Delta C_t}$), Enzyme Kinetics, Protein Topology, Salmon RNA-Seq Quantification, Antibody CDRs, Shannon Entropy, and DCA Contact Maps.
- **Zoomable Plots & Summary Reports:** Generated `.png` figures (volcano plots, clustered heatmaps, kinetics curves, group plots, topology hydropathy profiles, `stability_dashboard.png`) support **Fit | 100% | 150% | 200%** zoom with scrolling, and `.json` reports render formatted **Summary** metric cards with collapsible sections alongside **Raw text**.
- **Share & Reproduce:** Use **Settings -> Save As** to export a portable `.localbiolab.yaml` preset, or **Export Python Script** to generate a standalone runnable Python script.

---

## 5. Tips & Troubleshooting

- **WSL2 Memory Cap:** By default, WSL2 caps VM RAM at 50% of Windows host memory. For large MD boxes or structure prediction, increase memory in `C:\Users\<You>\.wslconfig`:
  ```ini
  [wsl2]
  memory=16GB
  ```
  Then restart WSL (`wsl --shutdown` in PowerShell).
- **Reloading New Tools:** After dropping a new tool folder into `tools/`, restart the LocalBiolab backend (`pkill -f "localbiolab.cli serve"` on Linux/WSL, or restart the app on Windows) so the registry rescans `tools/`.
