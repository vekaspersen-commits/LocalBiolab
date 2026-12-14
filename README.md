# LocalBiolab

**A local-first, beginner-friendly desktop GUI for building, running, inspecting, and sharing reproducible bioinformatics workflows — with zero CLI friction, sign-up walls, or arbitrary sequence limits.**

Built with a native GPU desktop interface (**Rust `eframe`/`egui` + `egui-snarl`**) over an isolated local **Python** orchestration engine using **Pixi / Micromamba** per-tool environments (native **Linux** and **Windows via WSL2**).

---

## Key Capabilities

- **80 Modular Tools Across 10 Categories:** Structure prediction & QC, GPU molecular docking & GROMACS MD, de novo pocket & antibody design (`RFdiffusionAA`, `LigandMPNN`, `ProteinMPNN`, `ThermoMPNN`, `RFantibody`, `AntiFold`, `Boltz`, `OpenFold3`), RNA-Seq quantification & differential expression, variant calling, evolution/phylogeny, DNA cloning & synthetic biology, and wet-lab kinetics/qPCR statistics.
- **Strictly Isolated Environments:** Every local tool runs in its own `Pixi` or `Micromamba` environment (`~/.local/share/localbiolab/envs/<tool-id>/`), avoiding Python/Conda dependency conflicts.
- **Hardware-Adaptive GPU & CPU Support:** Automatically detects host CPU cores and GPUs (`NVIDIA` CUDA vs. `AMD`/Intel OpenCL + multi-threaded OpenMP CPU fallback) and clamps user-configurable thread counts cleanly.
- **Typed Visual Pipeline Canvas:** Color-coded semantic port validation blocks mismatched wiring before execution; includes **Undo/Redo** (`Ctrl+Z` / `Ctrl+Y`), **Duplicate Node** (`Ctrl+D`), **Auto-Layout (`Tidy layout`)**, `.localbiolab.yaml` preset export, and standalone runnable Python script compilation.
- **Interactive Pause, Breakpoints & Live Downstream Editing:** Set per-node **Pause (`PAUSE`)** breakpoints or click **Pause** mid-run to finish the active step cleanly, click **Inspect Results** on intermediate outputs, modify unexecuted downstream parameters/cores, and **Resume** without restarting finished steps.
- **Rich Built-In Scientific Viewers:** Interactive `3Dmol.js` structure & multi-frame GROMACS/docking trajectory player, MSA sequence/conservation matrix & consensus logo, interactive **Volcano Plot** (`|log2FC|` & FDR sliders + gene hover), sortable domain tables, zoomable plots, and structured JSON summary cards.

---

## Published Benchmark Reproductions

LocalBiolab reproduces published results directly on public datasets (see [`BENCHMARKS.md`](BENCHMARKS.md) for complete tables and reproduction commands):

| Benchmark | Dataset / System | Literature Reference | Measured Result in LocalBiolab |
|---|---|---|---|
| **1. Complex Affinity & Interface QC** | Bovine $\beta$-trypsin + BPTI (`2PTC`) | Kastritis et al. 2011; Vangone & Bonvin 2015 (*eLife*) | PRODIGY $\Delta G = \mathbf{-12.3\text{ kcal/mol}}$ vs. published **$-12.27\text{ kcal/mol}$**; 281 residues cleaned, FreeSASA `11,690.07 Å²`, 0 clashes |
| **2. Airway Dexamethasone RNA-Seq** | 600 genes across 4 human donors (`GSE52778`) | Himes et al. 2014 (*PLoS ONE*) | **98.0%** direction agreement ($|\log_2\text{FC}_{\text{GEO}}| \ge 1$), Pearson **$r = 0.7216$**, PC1 (`52.63%`) separates donors, **10/10 landmark genes recovered** (*CRISPLD2*, *DUSP1*, *FKBP5*, *PER1*, *TSC22D3*, *ZBTB16*, *SPARCL1*, *KLF15*, *GLUL*, *SAMHD1*) + `GO:0071294` / `GO:0032873` enrichment |

---

## Curated Preset Workflows (9 Pipelines Covering 80 / 80 Tools)

Instead of dozens of tiny 3-node fragments, LocalBiolab ships with **9 curated presets**:

| Category | Preset | Steps | Highlights |
|---|---|---|---|
| **Benchmark** | [`benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml`](presets/benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml) | 9 | `2PTC` Trypsin-BPTI affinity (PRODIGY), FreeSASA, DSSP, Ramachandran & sequence QC |
| **Benchmark** | [`benchmark-airway-deseq2-volcano.localbiolab.yaml`](presets/benchmark-airway-deseq2-volcano.localbiolab.yaml) | 5 | Real NCBI GEO `GSE52778` Airway counts -> DE stats -> interactive Volcano + PCA Heatmap + GO Enrichment |
| **Quick Start** | [`quickstart-structure-repair-qc.localbiolab.yaml`](presets/quickstart-structure-repair-qc.localbiolab.yaml) | 11 | Fast onboarding: AlphaFold DB + RCSB fetch -> PDBFixer + OpenMM relax -> US-align, RMSD, Foldseek PDB100 & QC |
| **Flagship 1** | [`enzyme-engineering-end-to-end.localbiolab.yaml`](presets/enzyme-engineering-end-to-end.localbiolab.yaml) | 23 | Lysozyme (`1LYZ`): repair/relax -> P2Rank + AutoDock-GPU + PLIP -> `jackhmmer` + MAFFT + Entropy + mfDCA -> ThermoMPNN -> Codon Opt + Gibson Cloning + Virtual Gel |
| **Flagship 2** | [`fullstack-drug-discovery-docking-gromacs-md.localbiolab.yaml`](presets/fullstack-drug-discovery-docking-gromacs-md.localbiolab.yaml) | 15 | P2Rank + fpocket -> SMILES + ADMET -> AutoDock-GPU & Vina comparison -> PLIP + Cyscore -> ACPYPE GAFF2 + 4-stage GROMACS MD + Stability Dashboard |
| **Flagship 3** | [`fullstack-denovo-protein-antibody-design.localbiolab.yaml`](presets/fullstack-denovo-protein-antibody-design.localbiolab.yaml) | 12 | RFdiffusionAA + LigandMPNN + Boltz & ProteinMPNN + OpenFold3 + RFantibody nanobody + AntiFold + AbNumber IMGT + PRODIGY affinity |
| **Flagship 4** | [`fullstack-rnaseq-de-volcano-enrichment.localbiolab.yaml`](presets/fullstack-rnaseq-de-volcano-enrichment.localbiolab.yaml) | 9 | Raw FASTQ QC (`fastp`) + Salmon selective quantification (`rnaseq-quant`) + Differential Expression + Volcano, PCA Heatmap & Pathway Enrichment |
| **Flagship 5** | [`fullstack-genomics-variants-evolution-hmm.localbiolab.yaml`](presets/fullstack-genomics-variants-evolution-hmm.localbiolab.yaml) | 23 | NGS (`fastp` -> Minimap2 -> Samtools -> BCFtools -> Variant Effects) + Family QC (`CD-HIT` -> `MUSCLE` -> `HMMER` -> `IQ-TREE 2`) + DNA BLAST & Dotplot |
| **Flagship 6** | [`fullstack-igem-synbio-cloning-wetlab.localbiolab.yaml`](presets/fullstack-igem-synbio-cloning-wetlab.localbiolab.yaml) | 19 | Entrez -> Codon Opt -> OSTIR RBS + ViennaRNA + CRISPR + Gibson Assembly + Plasmid Map + Sanger Clone Verification + Enzyme Kinetics & qPCR $2^{-\Delta\Delta C_t}$ |

---

## Getting Started

### Windows Installer (`LocalBiolab-Setup-0.1.0.exe`)
Download `LocalBiolab-Setup-0.1.0.exe` from [GitHub Releases](https://github.com/vekaspersen-commits/LocalBiolab/releases) (or build from source on Linux with `./installer/build.sh --rebuild-desktop`). On first launch, `LocalBiolab.exe` checks WSL2, provisions an isolated Linux Pixi environment, and lets you select individual tools or entire categories to install in one batch.

### Linux (From Source)
```bash
# 1. Start the Python backend server
python3 -m localbiolab.cli serve

# 2. Launch the native desktop workbench (requires Rust cargo)
cargo run --release --manifest-path desktop/Cargo.toml
```

### CLI Usage
```bash
# List all 80 modular tools and install status
python3 -m localbiolab.cli tools

# Install a category or individual tools into isolated Pixi envs
python3 -m localbiolab.cli install --category structure
python3 -m localbiolab.cli install pdbfixer-prep openmm-relax prodigy-affinity

# Validate or execute a preset directly from CLI
python3 -m localbiolab.cli validate presets/benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml
python3 -m localbiolab.cli run --run-dir runs/my_run presets/benchmark-airway-deseq2-volcano.localbiolab.yaml
```

---

## Documentation & Extending LocalBiolab

- [`HOW_TO_USE.md`](HOW_TO_USE.md) — Step-by-step user guide (installation, canvas editing, breakpoints/pause/resume, viewers, troubleshooting).
- [`BENCHMARKS.md`](BENCHMARKS.md) — Full benchmark comparison against published datasets.
- [`ADDING_TOOLS.md`](ADDING_TOOLS.md) — Plugin guide for adding your own tools (every tool is a self-contained folder under `tools/<category>/<tool-id>/tool.yaml` requiring **zero edits** to core app code).
- [`CONTRIBUTING.md`](CONTRIBUTING.md) — Contribution guidelines and PR checklist.
- [`LICENSE`](LICENSE), [`LICENSE.md`](LICENSE.md) & [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) — **GNU GPL-3.0** license for LocalBiolab (commercial dual-licensing available on request), plus full upstream license attribution across all 80 wrapped tools, bundled fonts/assets (`3Dmol.js`, `IBM Plex Sans`, `JetBrains Mono`), and public benchmark data.
- [`CITATION.cff`](CITATION.cff) — Machine-readable citation metadata (click **Cite this repository** on GitHub).
