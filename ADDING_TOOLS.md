# Adding Your Own Tools to LocalBiolab

LocalBiolab uses a **strict zero-core-coupling plugin contract**. Adding a new bioinformatics tool requires **zero edits** to Python core code or the Rust desktop GUI: you create a self-contained folder under `tools/<category>/<tool-id>/` with a `tool.yaml` manifest (plus any local helper script or online adapter), and LocalBiolab discovers it automatically on startup.

---

## 1. Folder Layout

```text
tools/
  <category>/
    <tool-id>/
      tool.yaml        # Required declarative manifest
      run_tool.py      # Optional local wrapper script (referenced via {tool_dir}/run_tool.py)
      adapter.py       # Optional online API adapter (for online/hybrid tools)
```

Valid `<category>` folders matching the Workbench sidebar:
`data-input`, `dna-cloning`, `sequence-qc`, `genomics-ngs`, `homology`, `alignment`, `analysis`, `structure`, `protein-design`, `docking`.

*(You can also create a new category folder; `category` in `tool.yaml` must match its parent folder name.)*

---

## 2. Example `tool.yaml` (Local Pixi/Micromamba Tool)

```yaml
schema_version: "1.0"
id: my-seq-tool                 # kebab-case, matches folder name
name: My Sequence Tool          # Human-readable title shown in GUI
version: "1.1.1"
category: sequence-qc           # Must match parent folder name
description:
  summary: One-sentence plain-English explanation of what this tool does.
  when_to_use: Plain-English guidance for students/biologists on when to pick this node.
  citation: "Author et al., Journal Year (ToolName)"
  docs_url: "https://example.org/docs"

ports:
  inputs:
    - name: input_seqs
      label: Input Sequences (FASTA)
      type: sequence.protein.fasta
      cardinality: multi        # "single" or "multi"
      required: true
  outputs:
    - name: cleaned_seqs
      label: Cleaned Sequences (FASTA)
      type: sequence.protein.fasta
      cardinality: multi
      required: true
      filename: cleaned.fasta
    - name: summary_report
      label: Run Summary (JSON)
      type: report.json
      cardinality: single
      required: true
      filename: summary.json

parameters:
  - name: min_length
    label: Minimum Length (aa)
    type: integer               # string | integer | number | boolean | enum
    default: 50
    min: 1
    max: 10000
    help: Sequences shorter than this residue count are removed.
  - name: mode
    label: Filter Mode
    type: enum
    default: "strict"
    options: ["strict", "lenient"]
    help: Plain-English description of each option.

backends:
  local:
    env:
      channels: ["conda-forge", "bioconda"]
      platforms: ["linux-64"]
      dependencies:
        python: "3.12.*"
        biopython: ">=1.84"
      # Optional: merged ONLY when host has an NVIDIA GPU (nvidia-smi present)
      # cuda_dependencies:
      #   some-pkg:
      #     version: ">=1.0"
      #     build: "*cuda*"
    command:
      - "python"
      - "{tool_dir}/run_tool.py"
      - "--input"
      - "{inputs.input_seqs}"
      - "--output"
      - "{outputs.cleaned_seqs}"
      - "--report"
      - "{outputs.summary_report}"
      - "--min-length={params.min_length}"
      - "--mode={params.mode}"
      - "--threads={resources.cpu_cores}"
    requirements:
      cpu_cores:
        min: 1
        recommended: 4
        supports_multithreading: true   # MUST bind {resources.cpu_cores} in command if true
      ram_gb:
        min: 0.5
        recommended: 2.0
      gpu:
        mode: none                      # "none" | "optional" | "required"
        vram_gb: 0
      env_size_mb: 250
      db_size_gb: 0

license: GPL-3.0-or-later
```

### Important Manifest Rules
- **Hyphenated CLI values:** Always use `--flag={params.x}` (single token with `=`) when a parameter can start with `-` (e.g. negative numbers or flags like `-automated1`) so `argparse` does not misread the value as a flag. Also use `--flag={inputs.optional_port}` when an input has `required: false` so an unconnected port passes an empty value safely.
- **YAML 1.1 Floats:** Write small numbers with a decimal point (`0.0000000001` or `1.0e-10` rather than `1e-10`) so PyYAML parses them as floats matching JSON Schema `type: number`.
- **CPU Threads:** If `supports_multithreading: true`, `command` **must** contain `{resources.cpu_cores}` (enforced by schema validation).
- **Hardware-Adaptive GPU:** For `gpu.mode: optional` tools that ship distinct CUDA vs CPU/OpenCL conda builds, put the CPU/OpenCL package in `dependencies` and put the CUDA-specific package/build in `cuda_dependencies` (instead of setting `cuda: true`). Users without an NVIDIA GPU will cleanly install the non-CUDA build.
- **Online Backends:** You can define `backends.online` with `provider`, `adapter: adapter.py`, `network_required: true`, `limits`, `privacy_note`, and `requirements`. `adapter.py` must define `run(inputs, outputs, params, context)` and write all declared output files.
- **Automatic Results Visualization:** Standard `.tsv`/`.csv`, `.png`, `.json`, `.fasta`, and `.pdb`/`.cif`/`.sdf`/`.mol2` outputs are automatically visualized in the desktop **Results** tab (including interactive Volcano Plots, domain-aware table KPI pills, zoomable PNGs, and formatted JSON summary cards) with zero GUI code changes.

---

## 3. Supported Semantic Port Types

Every port `type` must be one of the registered semantic types in `localbiolab/types.py`:

| Type ID | Meaning |
| :--- | :--- |
| `sequence.protein.fasta` | Protein amino-acid FASTA |
| `sequence.dna.fasta` | DNA nucleotide FASTA |
| `sequence.any.fasta` | Protein or DNA FASTA (input wildcard) |
| `sequence.genbank` | Annotated GenBank sequence |
| `sequence.any` | Any sequence format (input wildcard) |
| `reads.fastq` | Raw or trimmed sequencing reads |
| `reads.query.any` | Sequencing reads or DNA query FASTA |
| `reads.sam` | SAM read alignment |
| `reads.bam` | BAM binary read alignment |
| `reads.alignment.any` | SAM or BAM alignment (input wildcard) |
| `variants.vcf` | Called genomic variants (VCF/BCF) |
| `alignment.msa.fasta` | Multiple sequence alignment (FASTA) |
| `alignment.stockholm` | Stockholm alignment |
| `alignment.any` | Any alignment format (input wildcard) |
| `bio.any` | Any sequence or alignment (input wildcard) |
| `structure.pdb` | 3D atomic coordinates (PDB) |
| `structure.mmcif` | 3D atomic coordinates (mmCIF) |
| `structure.pdbqt` | AutoDock receptor PDBQT |
| `structure.any` | Any protein structure (input wildcard) |
| `ligand.sdf` | 3D small-molecule SDF |
| `ligand.mol2` | SYBYL MOL2 small molecule |
| `ligand.pdbqt` | AutoDock flexible ligand PDBQT |
| `ligand.any` | Any ligand format (input wildcard) |
| `docking.grid_fld` | AutoGrid4 affinity map descriptor |
| `md.ligand_bundle` | GROMACS ligand topology bundle (`.tar.gz`) |
| `md.system_bundle` | Solvated GROMACS MD system bundle (`.tar.gz`) |
| `md.trajectory_bundle` | GROMACS trajectory & energy bundle (`.tar.gz`) |
| `profile.hmm` | Hidden Markov Model profile |
| `table.tsv` / `table.csv` | Tabular results (rendered as sortable tables) |
| `table.any` | Accepts either `table.tsv` or `table.csv` (input wildcard) |
| `report.json` / `report.html` | Structured JSON summary cards or HTML report |
| `image.png` | Plot or figure rendered inline with zoom controls |

---

## 4. Testing & Contributing via GitHub

1. **Discover & validate your manifest:**
   ```bash
   python3 -m localbiolab.cli tools
   ```
2. **Install & smoke-test the isolated environment:**
   ```bash
   python3 -m localbiolab.cli install my-seq-tool
   ```
3. **Test a preset wiring your tool:**
   ```bash
   python3 -m localbiolab.cli validate path/to/my-test.localbiolab.yaml
   python3 -m localbiolab.cli run path/to/my-test.localbiolab.yaml --run-dir runs/my-test
   ```
4. **Pull Request Checklist for Contributors:**
   - Self-contained directory under `tools/<category>/<tool-id>/` with zero edits to `localbiolab/` or `desktop/` unless adding a genuinely new semantic port type.
   - Plain-English `summary`, `when_to_use`, and parameter `help` strings written for beginners.
   - Accurate `requirements` (`cpu_cores`, `ram_gb`, `gpu`, `env_size_mb`, `db_size_gb`) and upstream `license`.
   - Update catalog tests (`tests/test_registry_and_types.py`, `tests/test_expanded_tools.py`, `tests/test_server.py`) and add a focused unit test for your tool's wrapper script.
