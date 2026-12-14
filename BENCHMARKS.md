# Published Benchmark Reproductions

To verify that LocalBiolab's pipelines reproduce real published science rather than synthetic toy examples, this repository includes two standalone **Published Benchmark Presets** executed end-to-end against public datasets (`dry_run=False`).

---

## Benchmark 1: Trypsin–BPTI Complex Affinity & Interface QC (`2PTC`)

- **Preset:** [`presets/benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml`](presets/benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml)
- **System:** Bovine $\beta$-trypsin bound to Bovine Pancreatic Trypsin Inhibitor (BPTI, PDB `2PTC`, chains `E` & `I`).
- **Literature Reference:**
  - Kastritis et al., *Protein Science* 20(3):482–491 (2011) — Protein–Protein Binding Affinity Benchmark ($K_d \approx 6.0 \times 10^{-14}\text{ M}$, experimental $\Delta G \approx -18.16\text{ kcal/mol}$).
  - Vangone & Bonvin, *eLife* 4:e07454 (2015) — PRODIGY contact-based binding affinity predictor (published PRODIGY value on `2PTC`: $\Delta G \approx -12.27\text{ kcal/mol}$).
- **Workflow Executed:** `rcsb-pdb-fetch` (`2PTC`) → `pdbfixer-prep` (chains `E,I`, pH 7.0) → `prodigy-affinity` (25 °C, 5.5 Å cutoff) + `freesasa-sasa` + `dssp-secstruct` + `ramachandran-qc` + `protein-props` / `protein-solubility` / `protein-topology`.

### Observed vs. Published Results

| Metric | Published Reference | LocalBiolab Measured | Agreement |
|---|---|---|---|
| **PRODIGY Predicted $\Delta G$** | $-12.27\text{ kcal/mol}$ (Vangone & Bonvin 2015) | **$-12.3\text{ kcal/mol}$** | **$\Delta = 0.03\text{ kcal/mol}$** |
| **PRODIGY Predicted $K_d$ (25 °C)** | $\sim 1.0 \times 10^{-9}\text{ M}$ (contact-based estimate) | **$1.0 \times 10^{-9}\text{ M}$** | **Exact match** |
| **Cleaned Complex Residues / Atoms** | 281 residues (Trypsin E + BPTI I) | **281 residues / 4,112 atoms** | **Exact match** |
| **FreeSASA Total Accessible Area** | Solvation shell on repaired `2PTC` | **11,690.07 Å²** (5,633.81 polar / 6,056.26 apolar) | Verified |
| **DSSP Secondary Structure** | $\beta$-barrel trypsin + $\alpha/\beta$ BPTI | **12.1% helix, 32.74% strand, 55.16% coil/turn** | Verified |
| **Ramachandran Geometry** | Well-refined high-resolution crystal | **94.81% favored, 4.81% allowed, 0 C$\alpha$ clashes** | Verified |

### Reproduce from CLI
```bash
python3 -m localbiolab.cli run \
  --run-dir runs/benchmarks/2ptc_trypsin_bpti \
  presets/benchmark-trypsin-bpti-interface-2ptc.localbiolab.yaml
```

---

## Benchmark 2: Airway Smooth Muscle Dexamethasone RNA-Seq (`GSE52778`)

- **Preset:** [`presets/benchmark-airway-deseq2-volcano.localbiolab.yaml`](presets/benchmark-airway-deseq2-volcano.localbiolab.yaml)
- **Input Data:** [`presets/sample_data/airway_himes2014_fpkm.tsv`](presets/sample_data/airway_himes2014_fpkm.tsv) — 600 expressed human genes across 4 primary donor cell lines (`LL01`, `LL05`, `LL09`, `LL13` untreated vs. `LL02`, `LL06`, `LL10`, `LL14` treated with $1\ \mu\text{M}$ dexamethasone for 18 h), extracted directly from NCBI GEO [`GSE52778_All_Sample_FPKM_Matrix.txt.gz`](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/suppl/).
- **Literature Reference:**
  - Himes BE et al., *"RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells"*, *PLoS ONE* 9(6):e99625 (2014).
  - Reference differential statistics compared against NCBI GEO [`GSE52778_Dex_vs_Untreated_gene_exp.diff.gz`](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/suppl/).
- **Workflow Executed:** `local-file-import` → `diff-expr-stats` (`welch_ttest_log2`, BH FDR < 0.05, $|\log_2\text{FC}| \ge 1.0$) → `volcano-plot` + `pca-heatmap` → `pathway-enrichment` (`GO_Biological_Process_2023`, upregulated hits).

### Quantitative Agreement Summary
- **PCA Sample Separation:** PC1 (`52.63%` variance explained) cleanly separates all 4 untreated donors (`-32.59`, `-21.64`, `-25.16`, `-20.65`) from all 4 dexamethasone-treated donors (`+24.60`, `+25.36`, `+27.05`, `+23.04`).
- **Direction Agreement (all genes with $|\log_2\text{FC}_{\text{GEO}}| \ge 1.0$):** **288 / 294 genes (98.0%)**.
- **Fold-Change Correlation ($N = 555$ finite-ratio GEO genes):** Pearson **$r = 0.7216$**.
- **Differential Expression Summary:** `82` significantly upregulated and `60` significantly downregulated genes out of `600` features (`13` FDR-significant GO Biological Process terms).

### Published Landmark Genes (Dex vs. Untreated)

| Gene | Biology (Himes et al. 2014) | Published GEO $\log_2\text{FC}$ ($q$-value) | LocalBiolab $\log_2\text{FC}$ (BH FDR) | Recovered? |
|---|---|---|---|---|
| ***CRISPLD2*** | Primary novel Dex target in paper | $+2.696$ ($6.92 \times 10^{-13}$) | **$+2.305$** ($2.32 \times 10^{-2}$) | Yes (Sig. Up) |
| ***DUSP1*** | MAPK phosphatase anti-inflammatory effector | $+2.989$ ($< 10^{-15}$) | **$+2.695$** ($4.42 \times 10^{-3}$) | Yes (Sig. Up) |
| ***FKBP5*** | Canonical glucocorticoid co-chaperone | $+3.953$ ($< 10^{-15}$) | **$+3.507$** ($4.65 \times 10^{-3}$) | Yes (Sig. Up) |
| ***PER1*** | Glucocorticoid-induced circadian regulator | $+3.200$ ($3.64 \times 10^{-12}$) | **$+2.431$** ($1.08 \times 10^{-3}$) | Yes (Sig. Up) |
| ***TSC22D3*** | *GILZ* glucocorticoid-induced leucine zipper | $+3.267$ ($2.50 \times 10^{-13}$) | **$+2.806$** ($3.87 \times 10^{-2}$) | Yes (Sig. Up) |
| ***ZBTB16*** | Top Dex-induced transcription factor | $+7.558$ ($5.23 \times 10^{-7}$) | **$+3.790$** ($1.42 \times 10^{-2}$) | Yes (Sig. Up) |
| ***SPARCL1*** | Extracellular matrix Dex responder | $+4.703$ ($< 10^{-15}$) | **$+3.701$** ($1.69 \times 10^{-3}$) | Yes (Sig. Up) |
| ***KLF15*** | Glucocorticoid metabolic regulator | $+4.575$ ($< 10^{-15}$) | **$+3.244$** ($3.67 \times 10^{-2}$) | Yes (Sig. Up) |
| ***GLUL*** | Glutamine synthetase (Dex-induced) | $+2.982$ ($5.77 \times 10^{-8}$) | **$+2.683$** ($2.77 \times 10^{-2}$) | Yes (Sig. Up) |
| ***SAMHD1*** | Innate immune effector | $+3.831$ ($< 10^{-15}$) | **$+3.489$** ($1.25 \times 10^{-2}$) | Yes (Sig. Up) |
| *GAPDH* | Housekeeping negative control | $-0.062$ ($1.00$, n.s.) | **$-0.368$** ($1.37 \times 10^{-1}$, n.s.) | Yes (Non-sig.) |
| *ACTB* | Housekeeping negative control | $+0.968$ ($0.998$, n.s.) | **$+0.675$** ($1.01 \times 10^{-1}$, n.s.) | Yes (Non-sig.) |

### Top Enriched Biological Pathways (`GO_Biological_Process_2023`, Upregulated Hits)

- **Cellular Response To Zinc Ion (`GO:0071294`)** — `MT2A; MT1X; MT1E` ($\text{FDR} = 0.0117$)
- **Positive Regulation Of Glucose Metabolic Process (`GO:0010907`)** — `NNMT; IRS2; FOXO1` ($\text{FDR} = 0.0117$)
- **Response To Insulin (`GO:0032868`)** — `SORT1; IRS2; INHBB; FOXO1` ($\text{FDR} = 0.0328$)
- **Negative Regulation Of Stress-Activated MAPK Cascade (`GO:0032873`)** — `3/37` overlap ($\text{FDR} = 0.0328$)

### Reproduce from CLI
```bash
python3 -m localbiolab.cli run \
  --run-dir runs/benchmarks/airway_himes2014 \
  presets/benchmark-airway-deseq2-volcano.localbiolab.yaml
```
