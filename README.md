# LocalBiolab

**A local-first, beginner-friendly desktop GUI for building, running, inspecting, and sharing reproducible bioinformatics workflows — with zero CLI friction, sign-up walls, or arbitrary sequence limits.**

Built with a native GPU desktop interface (**Rust `eframe`/`egui` + `egui-snarl`**) over an isolated local **Python** orchestration engine using **Pixi / Micromamba** per-tool environments (native **Linux** and **Windows via WSL2**).

> **Interactive Showcase & Results:** Explore the live workbench tour, 3D structures, and all 7 Flagship pipeline outputs on the **[LocalBiolab GitHub Pages Landing Page](https://vekaspersen-commits.github.io/LocalBiolab/)** (served from [`docs/`](docs/index.html)).

---

## Key Capabilities

- **90 Modular Tools Across 10 Categories:** Structure prediction & QC (`OpenFold3`, `Boltz-2`, `PROPKA3`, `TMbed`), GPU molecular docking & GROMACS MD, de novo pocket, enzyme active-site & antibody design (`RFdiffusion4` / `RFD4-Proteina`, `RFdiffusion3`, `RFdiffusionAA`, `Antibody HLT Prep`, `LigandMPNN`, `ProteinMPNN`, `ThermoMPNN`, `RFantibody`, `AntiFold`, `enzyme-active-site-qc`), enzyme kinetics (`CataPro`, Michaelis-Menten fitting), RNA-Seq quantification & differential expression, variant calling & `Prodigal` ORF prediction, evolution/phylogeny, DNA cloning, mutagenesis primers & mRNA/siRNA/RNAalifold engineering, and wet-lab qPCR statistics.
- **Strictly Isolated Environments:** Every local tool runs in its own `Pixi` or `Micromamba` environment (`~/.local/share/localbiolab/envs/<tool-id>/`), avoiding Python/Conda dependency conflicts.
- **Hardware-Adaptive GPU & CPU Support:** Automatically detects host CPU cores and GPUs (`NVIDIA` CUDA vs. `AMD`/Intel OpenCL + multi-threaded OpenMP CPU fallback). Configure global **CPU Cores** and **RAM** limits cleanly from the **Run Pipeline** dropdown menu.
- **Typed Visual Pipeline Canvas:** Larger hollow (unconnected) / filled (connected) chromatic sockets (`2.1x` hit-box), live drag compatibility glow & dimming, BFS cycle guard, single-input replacement, clean Blender-style Cubic Bézier wires with foreground magnetic-snap dragging, hovered wire port-to-port tooltip (right-click wire to disconnect), **Undo/Redo** (`Ctrl+Z` / `Ctrl+Y`), **Duplicate Node** (`Ctrl+D`), **Auto-Layout (`Tidy layout`)**, `.localbiolab.yaml` preset export, and standalone runnable Python script compilation.
- **Interactive Pause, Breakpoints & Live Downstream Editing:** Set per-node **Pause (`PAUSE`)** breakpoints or click **Pause** mid-run to finish the active step cleanly, click **Inspect Results** on intermediate outputs, modify unexecuted downstream parameters, and **Resume** without restarting finished steps.
- **Rich Built-In Scientific Viewers:** Interactive `3Dmol.js` structure & multi-frame GROMACS/docking trajectory player, MSA sequence/conservation matrix & identity view, **GenBank (`.gbk`) circular/linear plasmid map**, **SAM (`.sam`) coverage/MAPQ viewer**, **FASTQ (`.fastq`) per-base quality QC**, embedded **HTML report viewer** (`fastp_report.html`), adaptive **`local-file-import`** (auto-detecting FASTA/FASTQ/PDB/TSV/TAR.GZ/HTML + Windows drive & `\\wsl.localhost\` UNC paths), interactive **Volcano Plot** (`|log2FC|` & FDR sliders + gene hover), interactive **DCA Contact Map** & **Shannon Entropy** conservation plot, `% Frequency` sequence length histograms, full-width sortable domain tables, structured JSON summary cards, and **300-DPI PNG + editable SVG + standalone reproducible `reproduce_*.py` scripts** for every generated plot (`Figure` / `Python Script (.py)` tabs).

---

## Published Benchmark Reproductions

LocalBiolab reproduces published results directly on public datasets (see [`BENCHMARKS.md`](BENCHMARKS.md) for complete tables and reproduction commands):

| Benchmark | Dataset / System | Literature Reference | Measured Result in LocalBiolab |
|---|---|---|---|
| **1. Complex Affinity & Interface QC** | Bovine $\beta$-trypsin + BPTI (`2PTC`) | Kastritis et al. 2011; Vangone & Bonvin 2015 (*eLife*) | PRODIGY $\Delta G = \mathbf{-12.3\text{ kcal/mol}}$ vs. published **$-12.27\text{ kcal/mol}$**; 281 residues cleaned, FreeSASA `11,690.07 Å²`, 0 clashes |
| **2. Airway Dexamethasone RNA-Seq** | 600 genes across 4 human donors (`GSE52778`) | Himes et al. 2014 (*PLoS ONE*) | **98.0%** direction agreement ($|\log_2\text{FC}_{\text{GEO}}| \ge 1$), Pearson **$r = 0.7216$**, PC1 (`52.63%`) separates donors, **10/10 landmark genes recovered** (*CRISPLD2*, *DUSP1*, *FKBP5*, *PER1*, *TSC22D3*, *ZBTB16*, *SPARCL1*, *KLF15*, *GLUL*, *SAMHD1*) + `GO:0071294` / `GO:0032873` enrichment |

---

## Curated Flagship Presets (7 Focused End-to-End Pipelines)

LocalBiolab ships with **7 curated Flagship presets** in [`presets/`](presets/)—each a single connected, non-redundant workflow (plus **2 standalone literature benchmark pipelines** in [`benchmarks/`](benchmarks/)):

| Preset | File | Steps | End-to-End Capability |
|---|---|---|---|
| **Flagship 1** | [`flagship-1-enzyme-engineering.localbiolab.yaml`](presets/flagship-1-enzyme-engineering.localbiolab.yaml) | 19 | **Enzyme Engineering (`1LYZ`):** PDBFixer -> OpenMM relax -> PROPKA3 + (`jackhmmer` -> `CD-HIT` -> `MAFFT` -> `trimAl` -> Shannon Entropy + `plmc` plmDCA) -> ThermoMPNN -> DNA Chisel Codon Opt -> Q5 SDM Primers -> Primer3 PCR -> Gibson Cloning -> Plasmid Map & QC Gel |
| **Flagship 2** | [`flagship-2-drug-discovery-gromacs-md.localbiolab.yaml`](presets/flagship-2-drug-discovery-gromacs-md.localbiolab.yaml) | 13 | **Drug Discovery & MD (`1LYZ` + `NAG`):** PDBFixer + Ramachandran QC -> P2Rank pockets + SMILES/ADMET -> AutoDock Prep -> AutoDock Vina -> PLIP contacts + ACPYPE GAFF2 -> 4-stage GROMACS MD -> Stability & Contact Dashboard |
| **Flagship 3** | [`flagship-3-denovo-enzyme-design.localbiolab.yaml`](presets/flagship-3-denovo-enzyme-design.localbiolab.yaml) | 8 | **De Novo Enzyme Design (`7V11` / `OQO`):** RFdiffusion3 (RFD3) pocket -> LigandMPNN -> Boltz-2 complex co-fold -> Kabsch scRMSD + Active-Site Theozyme QC + CataPro ($k_{\text{cat}}, K_m$) |
| **Flagship 4** | [`flagship-4-denovo-nanobody-design.localbiolab.yaml`](presets/flagship-4-denovo-nanobody-design.localbiolab.yaml) | 9 | **De Novo Nanobody Design (PD-L1 `5O45`):** Antigen PDBFixer + `3EAK` Antibody HLT Prep -> RFantibody -> AntiFold CDR design -> AbNumber IMGT CDRs + PRODIGY $K_d$ + FreeSASA |
| **Flagship 5** | [`flagship-5-rnaseq-transcriptomics.localbiolab.yaml`](presets/flagship-5-rnaseq-transcriptomics.localbiolab.yaml) | 9 | **Transcriptomics:** `fastp` QC -> Salmon quantification merged into cohort counts -> Differential Expression -> Volcano/MA Plot + PCA Heatmap + GO Biological Process Enrichment |
| **Flagship 6** | [`flagship-6-microbial-genomics-variants.localbiolab.yaml`](presets/flagship-6-microbial-genomics-variants.localbiolab.yaml) | 10 | **Microbial Genomics:** `fastp` QC -> Minimap2 -> Samtools BAM -> BCFtools variants + Promoter/RBS/Terminator scan -> Coding variant effects + Prodigal ORFs -> Protein properties |
| **Flagship 7** | [`flagship-7-synbio-mrna-cloning.localbiolab.yaml`](presets/flagship-7-synbio-mrna-cloning.localbiolab.yaml) | 12 | **Synthetic Biology (`NM_000518.5`):** NCBI Entrez -> ORF translation -> mRNA stability & siRNA design + *E. coli* codon opt, OSTIR RBS & ViennaRNA 5'-UTR fold -> Gibson plasmid assembly -> Map & Sanger QC |

Two standalone published reproductions live in [`benchmarks/`](benchmarks/): [`benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml`](benchmarks/benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml) (7 steps) and [`benchmark-airway-deseq2-volcano.localbiolab.yaml`](benchmarks/benchmark-airway-deseq2-volcano.localbiolab.yaml) (5 steps).

---

## Getting Started

### Windows Installer (`LocalBiolab-Setup-1.1.0.exe`)
Download `LocalBiolab-Setup-1.1.0.exe` from [GitHub Releases](https://github.com/vekaspersen-commits/LocalBiolab/releases) (or build from source on Linux with `./installer/build.sh --rebuild-desktop`). On first launch, `LocalBiolab.exe` checks WSL2, provisions an isolated Linux Pixi environment, and lets you select individual tools or entire categories to install in one batch.

### Linux (From Source)
```bash
# 1. Start the Python backend server
python3 -m localbiolab.cli serve

# 2. Launch the native desktop workbench (requires Rust cargo)
cargo run --release --manifest-path desktop/Cargo.toml
```

### CLI Usage
```bash
# List all 90 modular tools and install status
python3 -m localbiolab.cli tools

# Install a category or individual tools into isolated Pixi envs
python3 -m localbiolab.cli install --category structure
python3 -m localbiolab.cli install pdbfixer-prep openmm-relax prodigy-affinity

# Validate or execute a preset directly from CLI
python3 -m localbiolab.cli validate presets/flagship-1-enzyme-engineering.localbiolab.yaml
python3 -m localbiolab.cli run --run-dir runs/my_run benchmarks/benchmark-airway-deseq2-volcano.localbiolab.yaml
```

---

## Current Limitations

- **Acyclic pipelines only (no loops, conditionals, or dynamic fan-out):** Pipelines are strictly DAGs — there are no iterative optimization loops, `if/else` branching, or Nextflow-style scatter/gather across hundreds of independent sample files in a single run.
- **Sequential node execution & no cross-run step cache (`-resume`):** Nodes execute one at a time in topological order, and each new run starts in a fresh run directory. *(You can pause mid-run to edit downstream nodes, or import saved intermediate files manually.)*
- **Curated parameters only (no raw CLI pass-through):** Nodes expose the plain-English parameters defined in `tool.yaml`. To use unexposed flags or custom shell steps, edit `tool.yaml` or export and modify the compiled Python script.
- **Inspection viewers, not full editors:** Built-in 3D structure, alignment, and GenBank/plasmid viewers are designed for inspecting and exporting results — not interactive editing suites like PyMOL/ChimeraX or SnapGene/Benchling.
- **Single-workstation desktop app (no HPC/SLURM or multi-user LIMS):** Designed for a local PC or workstation — no cluster job scheduling (SLURM/PBS/AWS Batch), shared team accounts, or terabyte-scale population WGS cohorts.
- **Linux & Windows (WSL2) only:** There is no native macOS (Apple Silicon / Metal) build yet.

---

## Documentation & Extending LocalBiolab

- [`HOW_TO_USE.md`](HOW_TO_USE.md) — Step-by-step user guide (installation, canvas editing, breakpoints/pause/resume, viewers, troubleshooting).
- [`BENCHMARKS.md`](BENCHMARKS.md) — Full benchmark comparison against published datasets.
- [`ADDING_TOOLS.md`](ADDING_TOOLS.md) — Plugin guide for adding your own tools (every tool is a self-contained folder under `tools/<category>/<tool-id>/tool.yaml` requiring **zero edits** to core app code).
- [`CONTRIBUTING.md`](CONTRIBUTING.md) — Contribution guidelines and PR checklist.
- [`docs/TOOL_RELIABILITY.md`](docs/TOOL_RELIABILITY.md) — Provenance & reliability guide classifying all 90 tools (80 upstream industry-standard, 10 exact/library-backed/plotting, 0 standalone screening heuristics + hybrid `protein-props`).
- [`LICENSE`](LICENSE), [`LICENSE.md`](LICENSE.md) & [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) — **GNU GPL-3.0** license for LocalBiolab (commercial dual-licensing available on request), plus full upstream license attribution across all 90 wrapped tools, bundled fonts/assets (`3Dmol.js`, `IBM Plex Sans`, `JetBrains Mono`), and public benchmark data. Upstream license labels are informational only; users are ultimately responsible for verifying that each external tool, model, and database they use is permitted for their intended use case.
- [`CITATION.cff`](CITATION.cff) — Machine-readable citation metadata (click **Cite this repository** on GitHub).
