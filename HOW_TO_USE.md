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

- **Bulk Install inside the App:** Click **Bulk Install** at the top of the left **Tools** panel (or in the **Settings** tab). Use **Select All Missing** or toggle entire categories, then click **Install Selected** to install everything you need in one run.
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

1. **Start from a Flagship Preset or Blank Canvas:** Pick one of the **7 curated Flagship presets** in the top bar (covering **88 modular tools across 10 categories** cleanly without duplicate nodes)—*Enzyme Engineering & Cloning (`1LYZ`)*, *Structure-Based Drug Discovery & GROMACS MD*, *De Novo Enzyme Pocket Design (`RFdiffusion3` + `LigandMPNN` + `Boltz-2` + `CataPro`)*, *De Novo Nanobody Design (`RFantibody` + `AntiFold`)*, *Transcriptomics (`fastp` + `Salmon` -> Differential Expression & Pathways)*, *Microbial Genomics (Variant Calling & Operon Annotation)*, and *Synthetic Biology (mRNA/RBS Optimization, Cloning & Sanger QC)*—or drag tools from the left **Tools** panel onto the canvas. Standalone literature reproduction presets (`2PTC`, `GSE52778`) live in `benchmarks/`.
2. **Edit & Arrange Faster on the Canvas:** Right-click any node to **Duplicate node** or toggle a pause point, right-click empty canvas to **Auto-layout pipeline** (or click **Tidy layout** / **Undo** / **Redo** in the bottom-right canvas toolbar). Keyboard shortcuts on the Workbench: `Ctrl+Z` (Undo), `Ctrl+Y` / `Ctrl+Shift+Z` (Redo), `Ctrl+D` (Duplicate selected node), `Ctrl+S` (Save pipeline), `Delete` / `Backspace` (Delete selected node).
3. **Wire Typed Ports:** Drag from any port socket (unconnected ports appear as **hollow** rings; connected ports appear **solid filled**). While dragging over the canvas, compatible pins **glow** and **magnetically snap** when you bring the wire nearby, while incompatible pins dim and show a red error explanation if hovered (cycles are automatically blocked). Hover any existing Cubic Bézier wire to inspect its port mapping and click its `×` badge (or right-click anywhere on the wire) to disconnect.
4. **Configure Parameters & Resources:** Click any node to edit its plain-English parameters, upload local files with **Browse...** (`local-file-import` automatically adapts to `.fasta`, `.fastq`, `.pdb`, `.tsv`, `.tar.gz`, `.html`, etc., and translates both `C:\...` and `\\wsl.localhost\<distro>\...` / `\\wsl$\<distro>\...` paths), or switch **Local** vs **Online** mode (on hybrid tools like `jackhmmer`). Use the dropdown arrow on the right side of the **Run Pipeline** button in the top bar to set global **CPU Cores** and **RAM** limits across multi-threaded tools.
5. **Validate & Run (with Pause, Breakpoints & Live Edits):** Click **Validate** to verify the graph, or **Run Pipeline** to execute steps in topological order.
   - **Breakpoints (`PAUSE`):** Right-click any node (or check *Pause pipeline after this step* in the inspector) to set a breakpoint before launching.
   - **Pause & Inspect Mid-Run:** Click **Pause** at any time to finish the active step and pause cleanly. While paused, click **Inspect Results** to check intermediate outputs generated so far, modify parameters on any queued downstream node, and click **Resume** (or **Stop** to cancel remaining steps cleanly).

---

## 4. Viewing & Exporting Results

Open the **Results** tab after a run finishes:
- **3D Structures & MD Trajectories:** Interactive `3Dmol.js` Obsidian Bio-Bench viewer with Cartoon/Surface/Stick styles, ligand pocket & H-bond overlays, snapshot export, and **Play / Pause + timeline scrubber + FPS speed controls** for multi-frame MD trajectories (`trajectory_movie.pdb`) and multi-pose docking results.
- **Alignments, Sequences & Sequencing Formats:** Matrix, Wrapped, FASTA Cards, and Identity-to-Reference views with motif search and zoom; **GenBank (`.gbk`)** interactive **Circular & Linear Plasmid Map** + searchable feature grid; **SAM (`.sam`)** coverage/MAPQ profile & alignment table; **FASTQ (`.fastq`/`.fq`)** per-base Phred quality & read length QC; and embedded interactive **HTML reports** (`fastp_report.html`).
- **Interactive Scientific Plots & Domain Tables:** Differential-expression tables (`de_results.tsv`) open an interactive **Volcano Plot** (`|log2FC|` and `FDR` cutoffs, gene hover inspection, and one-click significant-hit export) plus a full-width sortable **Table** view; DCA tables open an interactive **L × L Contact Map** (`Residue Position × Residue Position` with TP/FP validation); Shannon conservation tables render region-colored **Shannon Entropy** plots; and FASTA inputs/outputs render `% Frequency` **Sequence Length Histograms**. Domain-aware KPI pills, status badges, and quick filters are also automatically shown for Pathway Enrichment, Wet-Lab Group Stats / qPCR ($2^{-\Delta\Delta C_t}$), Enzyme Kinetics & CataPro, Protein Topology, Salmon RNA-Seq Quantification, Antibody CDRs, Shannon Entropy, and DCA Contact Maps.
- **Publication-Grade Figures & Reproducible Scripts:** Generated `.png` figures (volcano plots, clustered heatmaps, DCA contact maps, entropy bar charts, kinetics curves, group plots, topology hydropathy profiles, `stability_dashboard.png`) render in **Fit | 100% | 150% | 200%** zoom alongside a **Python Script (.py)** tab (`reproduce_<stem>.py`), with **Save SVG...** and **Save Script (.py)...** export buttons so students can inspect or re-render publication figures themselves. `.json` reports render formatted **Summary** metric cards with key-value grids and array tables alongside **Raw text**.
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
