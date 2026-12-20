# LocalBiolab Tool Provenance & Reliability Guide

This document classifies all **90** modular tools in LocalBiolab by provenance so users, students, and reviewers can tell at a glance which tools execute established upstream engines, which implement exact textbook math or scientific libraries, and which use lightweight screening heuristics.

> **Licensing note:** LocalBiolab's own desktop app, core orchestrator, and authored plotting/utility scripts are licensed under **GNU GPL-3.0-or-later** ([LICENSE](../LICENSE)). Upstream tools and libraries installed into isolated Pixi environments remain governed by their own licenses ([THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md)).

---

## Summary by Provenance Tier

| Tier | Count | Description |
|---|---:|---|
| **1. Upstream Industry-Standard Tools** | 80 | External CLI/Python/API bioinformatics engines installed in isolated Pixi envs (or called via official APIs) — including **23** upgraded tools (**10** earlier + **13** upgraded to open-source standards) plus new **`tmbed`**, and hybrid Biopython ProtParam inside `protein-props`. |
| **2. LocalBiolab Exact / Library-Backed Tools** | 10 *(9 in 89-tool baseline)* | Deterministic I/O, exact mathematical/geometric definitions, or plotting/reporting workflows: LocalBiolab's authored Tier 2 scripts are `GPL-3.0-or-later`, while underlying libraries retain their upstream licenses (`SciPy`/`scikit-learn`/`seaborn`/`RDKit`: `BSD-3-Clause`; `Biopython`: `LicenseRef-Biopython-License-Agreement`; `AbNumber`: `MIT` + `ANARCI`/`HMMER` `BSD-3-Clause`). *(Note: `ligand-admet` is `BSD-3-Clause` [`RDKit`] in the committed 89-tool baseline, giving 9 Tier 2 `GPL-3.0-or-later` tools + hybrid `protein-props` vs 10 + 1 in the Main WIP.)* |
| **3. Lightweight Heuristic Columns (Hybrid Only)** | 0 standalone *(1 hybrid)* | Zero standalone Tier 3 tools remain. Only the fast solubility, signal-peptide, and TM-helix columns inside hybrid `protein-props` remain heuristic — use **`tmbed`** (`Apache-2.0`; ProtT5-XL-U50 weights `MIT`) for ML transmembrane/signal-peptide prediction. |

---

## Tier 1: Upstream Industry-Standard Tools (80)

### Upgraded from LocalBiolab Implementations to Upstream Engines (23 total)

#### Batch 2 — Open-Source Industry-Standard Replacements (13 upgraded + 1 new)
1. **`seq-stats`** → **SeqKit (`seqkit stats -a -T`, MIT):** compiled FASTA/FASTQ length, N50, and GC statistics (Shen et al., *PLoS ONE* 2016 / *iMeta* 2024).
2. **`dna-revcomp`** → **SeqKit (`seqkit seq`, MIT):** IUPAC-compliant reverse complement, complement, and reverse DNA transforms.
3. **`dna-translate`** → **SeqKit (`seqkit translate`, MIT):** multi-table (1, 2, 11) 6-frame ORF and direct translation.
4. **`insilico-pcr`** → **pydna (`BSD-3-Clause`):** linear/circular PCR simulation and amplicon extraction (Pereira et al., *BMC Bioinformatics* 2015).
5. **`plasmid-assemble`** → **pydna (`BSD-3-Clause`) + DNA Cauldron (`MIT`; requires `fuzzywuzzy` `GPL-2.0-only`/`GPL-2.0-or-later` and `python-Levenshtein` `GPL-2.0-or-later`, effective `GPL-2.0-only` / `GPL-2.0-or-later`):** homologous Gibson/RE assembly via `pydna` and Type IIS Golden Gate (BsaI) simulation via Edinburgh Genome Foundry DNA Cauldron.
6. **`sanger-verify`** → **Tracy (`BSD-3-Clause`):** EMBL Sanger `.ab1` chromatogram basecalling, trimming, and alignment (Rausch et al., *BMC Genomics* 2020), with Biopython alignment for FASTA reads.
7. **`variant-effect-annotate`** → **BCFtools `bcftools csq` (`GPL-3.0-or-later`):** Bioconda GSL-linked build (`GPL-3.0-or-later`; upstream source without GSL is `MIT OR GPL-3.0-or-later`) for splice- and haplotype-aware VCF consequence calling over Ensembl-style GFF3 (Danecek & McCarthy, *Bioinformatics* 2017).
8. **`crispr-grna-finder`** → **Broad Institute Rule Set 3 (`rs3`, `Apache-2.0`):** ML on-target SpCas9 sgRNA scoring model (DeWeirdt et al., *Nat. Commun.* 2022), plus PAM/GC screening for SaCas9 and Cas12a.
9. **`motif-scan`** → **EMBL-EBI InterProScan 5 REST API (`Apache-2.0`, Online) + Local PROSITE Scanner:** dual-mode Pfam/PROSITE Patterns/PROSITE Profiles discovery via EBI REST API with instant offline custom-regex/PROSITE fallback.
10. **`mrna-stability-design`** → **Merck `mRNAid` (`MIT`) + ViennaRNA (`Custom (ViennaRNA)` — effective runtime `Custom (ViennaRNA)`):** open-source mRNA optimization (CAI, 5'-accessibility, MFE, uridine depletion). *(LinearDesign excluded because it is non-commercial only.)*
11. **`shannon-entropy`** → **Logomaker (`MIT`):** publication-grade vector sequence logo rendering (Tareen & Kinney, *Bioinformatics* 2020).
12. **`plasmid-map`** → **pyCirclize (`MIT`):** publication-grade circular plasmid maps with automatic feature tracks and restriction ticks.
13. **`ramachandran-qc`** → **CCTBX / MolProbity `ramalyze` (`BSD-3-Clause-LBNL`):** Top8000 residue-specific (General/Gly/Pro/Pre-Pro/Ile-Val) Ramachandran validation (Williams et al., *Protein Science* 2018); core `cctbx`/`ramalyze` is `BSD-3-Clause-LBNL`, while the `cctbx-base` conda package bundles `BSD-3-Clause-LBNL`, `BSD-3-Clause`, `BSL-1.0`, `MIT`, and `LGPL-2.0`/`2.1`/`3.0` components.
14. **New tool `tmbed`** → **TMbed (`Apache-2.0`; ProtT5-XL-U50 weights `MIT`):** ProtT5-XL-U50 ML transmembrane alpha-helix, beta-barrel, orientation, and signal-peptide predictor (Bernhofer & Rost, *BMC Bioinformatics* 2022).

#### Batch 1 — Previously Upgraded Tools (10 total)
15. **`primer-design`** → **Primer3 (`primer3-py`, `GPL-2.0-or-later`)**
16. **`mutagenesis-primer-design`** → **Primer3 (`primer3-py`, `GPL-2.0-or-later`)**
17. **`codon-optimize`** → **DNA Chisel (`dnachisel`, `MIT`)**
18. **`rna-duplex-hybrid`** → **IntaRNA (`intarna`, `MIT`; pulls ViennaRNA `Custom (ViennaRNA)` — effective runtime `Custom (ViennaRNA)`)**
19. **`promoter-terminator-scan`** → **Pyrodigal + TransTermHP (`GPL-3.0-or-later`) + ViennaRNA (`Custom (ViennaRNA)`)**
20. **`dca-coevolution`** → **EVcouplings `plmc` (`MIT`)**
21. **`restriction-digest`** → **Biopython `Bio.Restriction` (`LicenseRef-Biopython-License-Agreement`)**
22. **`pairwise-align`** → **Biopython `Bio.Align.PairwiseAligner` (`LicenseRef-Biopython-License-Agreement OR BSD-3-Clause`)**
23. **`seq-length-filter`** → **SeqKit (`MIT`)**
24. **`protein-props`** *(hybrid — exact ProtParam core upgraded)* → **Biopython `Bio.SeqUtils.ProtParam` (`ProteinAnalysis`)** computes exact ExPASy MW, pI, net charge at pH, GRAVY, aromaticity, and ε₂₈₀ (while its solubility/signal-peptide/TM-helix columns remain fast screening heuristics noted below).

### Other Pre-Existing Tier 1 Tools (56)
`abnumber-cdr`, `alphafold-db-fetch`, `antifold`, `autodock-gpu`, `autodock-prep`, `autodock-vina`, `bcftools-call`, `blast-dna`, `boltz-cofold`, `catapro-kinetics`, `cd-hit`, `cyscore`, `diff-expr-stats` (PyDESeq2), `dssp-secstruct`, `fastp-qc`, `foldseek-search`, `fpocket-detect`, `freesasa-sasa`, `gromacs-ligand-prep`, `gromacs-md`, `gromacs-stability`, `gromacs-system-prep`, `hmmer-profile`, `iqtree-phylo`, `jackhmmer`, `ligandmpnn`, `mafft-align`, `minimap2-align`, `mmseqs2-search`, `muscle-align`, `ncbi-entrez-fetch`, `openfold3`, `openmm-relax`, `ostir-rbs`, `p2rank-pockets`, `pathway-enrichment` (GSEApy), `pdbfixer-prep`, `plip-interactions`, `prodigal-orf-predict`, `prodigy-affinity`, `propka-pka`, `proteinmpnn`, `rcsb-pdb-fetch`, `rfantibody`, `rfdiffusion-aa`, `rfdiffusion3`, `rfdiffusion4`, `rna-alifold`, `rnaseq-quant` (Salmon), `samtools-bam`, `smiles-ligand` (OpenBabel), `thermompnn`, `trimal-trim`, `uniprot-fetch`, `usalign-align`, `viennarna-fold`.

*(Note: 24 Batch 1+2 entries above minus 0 overlap + 56 pre-existing = **80** unique Tier 1 tools; `80 + 10 = 90` total unique tools.)*

---

## Tier 2: LocalBiolab Exact / Library-Backed Tools (10)

| Tool ID | Method / Core Library | Validation & Notes |
|---|---|---|
| `local-file-import` | Python `pathlib` + format sniffers | Deterministic local file staging; unit-tested in `test_registry_and_types.py`. |
| `seq-reformat` | `Biopython` `SeqIO` / `AlignIO` | Standard format conversion (FASTA, FASTQ, GenBank, Stockholm, Clustal). |
| `antibody-hlt-prep` | `AbNumber` (ANARCI) + `Biopython` `PDBParser` | Formats chains/CDRs into RFantibody HLT PDB convention. |
| `structure-rmsd` | Exact Kabsch SVD superposition + TM-score (`NumPy`) | Exact mathematical alignment (Zhang & Skolnick 2004); tested in `test_90tool_expansion.py`. |
| `enzyme-active-site-qc` | Exact heavy-atom distances, H-bond geometry & clashes | Deterministic structural geometry checks; does not replace QM/MM calculations. |
| `ligand-admet` | `RDKit` descriptors (Lipinski, Veber, QED, PAINS) | Standard cheminformatics descriptors; does not replace experimental ADMET. |
| `volcano-plot` | Threshold filtering & plotting (`Pandas`, `Matplotlib`) | Pure visualization/reporting; tested in `test_publication_plots.py`. |
| `pca-heatmap` | `scikit-learn` PCA + `SciPy` hierarchical clustering | Standard statistical decomposition and clustering; tested in `test_90tool_expansion.py`. |
| `wetlab-group-stats` | `SciPy` stats + BH FDR + `seaborn` plotting | Standard t-test, Mann-Whitney U, ANOVA/Kruskal-Wallis, and Livak `2^(-ddCt)` qPCR math. |
| `enzyme-kinetics-assay` | `SciPy` `curve_fit` non-linear least squares | Standard Michaelis-Menten, Hill, and logistic curve fitting. |

---

## Tier 3: Remaining Lightweight Screening / Heuristic Columns (0 standalone, 1 hybrid)

| Tool ID | What Remains Heuristic | Known Limitations | Recommended Open-Source ML Alternative |
|---|---|---|---|
| `protein-props` *(solubility/topology columns only)* | Hydropathy/charge/motif heuristics alongside exact Biopython ProtParam | Solubility, signal-peptide, and TM-helix columns are lightweight sequence heuristics | **`tmbed`** (included, `Apache-2.0`) |
