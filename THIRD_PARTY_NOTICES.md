# Third-Party Licenses & Notices

This file documents third-party software, fonts, public benchmark data, and external bioinformatics tools used with **LocalBiolab**.

> **Licensing Note:** All LocalBiolab core code, the Rust desktop GUI, built-in utilities, and tool wrapper scripts are licensed under **GNU GPL-3.0-or-later** (see [`LICENSE`](LICENSE) and [`LICENSE.md`](LICENSE.md); commercial dual-licensing available on request). Upstream external bioinformatics tools, binaries, libraries, and datasets listed below retain their respective upstream licenses.

---

## 1. Bundled Assets Redistributed in This Repository & Installer

The following third-party assets are included inside `localbiolab/`, `desktop/`, or `presets/sample_data/` and retain their own upstream licenses:

1. **3Dmol.js** (`localbiolab/assets/3Dmol-min.js`)
   - **License:** BSD-3-Clause
   - **Upstream:** Rego N, Koes D. *3Dmol.js: molecular visualization with WebGL*, Bioinformatics 2015 (`https://3dmol.csb.pitt.edu/`).
   - **Copyright Notice:** Copyright (c) 2014–present, David Koes and Contributors. Redistribution and use in source and binary forms, with or without modification, are permitted under the 3-Clause BSD License.
2. **IBM Plex Sans** (`desktop/assets/fonts/IBMPlexSans-Regular.ttf`, `IBMPlexSans-SemiBold.ttf`)
   - **License:** SIL Open Font License 1.1 (`OFL-1.1`)
   - **Copyright Notice:** Copyright (c) 2017 IBM Corp. (`https://github.com/IBM/plex`). Reserved Font Name: "IBM Plex".
3. **JetBrains Mono** (`desktop/assets/fonts/JetBrainsMono-Regular.ttf`)
   - **License:** SIL Open Font License 1.1 (`OFL-1.1`)
   - **Copyright Notice:** Copyright (c) 2020 JetBrains s.r.o. (`https://www.jetbrains.com/lp/mono/`). Reserved Font Name: "JetBrains Mono".
4. **Rust Crates Compiled into `localbiolab-desktop.exe` / `LocalBiolab.exe`**
   - `eframe`, `egui-snarl`, `serde`, `serde_json`, `ureq`, `wry`, `raw-window-handle`, `gtk` (all permissive `MIT` / `Apache-2.0`).
5. **NCBI GEO `GSE52778` Airway Benchmark Subset** (`presets/sample_data/airway_himes2014_fpkm.tsv`)
   - **Source / License:** Extracted from NCBI GEO `GSE52778_All_Sample_FPKM_Matrix.txt.gz` accompanying Himes et al., *PLoS ONE* 9(6):e99625 (2014), distributed under `CC-BY-4.0`.

---

## 2. External Bioinformatics Tools (Not Bundled in Repo or Installer)

LocalBiolab **does not** bundle, statically link, or relicense external bioinformatics binaries or AI model weights. Instead, users install local tools on demand into isolated per-tool **Pixi / Micromamba** environments (`~/.local/share/localbiolab/envs/<tool-id>/`) or query public online APIs, and LocalBiolab invokes them as separate CLI/HTTP processes.

> **User Responsibility & No Legal Advice Disclaimer:** License identifiers displayed in LocalBiolab (`tool.yaml`, `THIRD_PARTY_NOTICES.md`, and UI badges) are provided on a best-effort informational basis and do not constitute legal advice. LocalBiolab does not grant rights to third-party tools, AI model weights, databases, or online APIs, whose upstream terms may change over time. It is ultimately the user's responsibility to review and verify that every tool, model, and database they select is permitted for their intended use case (academic, non-commercial, commercial, or clinical).

### Important Academic & Copyleft Tool Notices
- **Non-Commercial / Academic-Only Tool:** `cyscore` (`Non-Commercial Academic (Cao Lab)`) is restricted to non-commercial academic use under upstream terms. Commercial users should omit `cyscore` or obtain an upstream commercial license.
- **ViennaRNA-License Tools & Runtime Dependency:** `rna-alifold` and `viennarna-fold` wrap ViennaRNA (`ViennaRNA-License`: free for research, educational, and commercial use and modification, but may not be redistributed for a fee, and commercial product inclusion requires contacting the University of Vienna authors). `mrna-stability-design`, `promoter-terminator-scan`, and transitively `rna-duplex-hybrid` (via IntaRNA) also use ViennaRNA libraries inside their isolated Pixi environments.
- **Copyleft Tools (`GPL-2.0` / `GPL-3.0` / `LGPL-2.1` / `LGPL-3.0`):** 23 wrapped tools (`autodock-gpu`, `autodock-prep`, `bcftools-call`, `cd-hit`, `foldseek-search`, `gromacs-ligand-prep`, `gromacs-md`, `gromacs-stability`, `gromacs-system-prep`, `iqtree-phylo`, `muscle-align`, `mutagenesis-primer-design`, `openmm-relax`, `ostir-rbs`, `plip-interactions`, `primer-design`, `prodigal-orf-predict`, `promoter-terminator-scan`, `propka-pka`, `rnaseq-quant`, `smiles-ligand`, `trimal-trim`, `variant-effect-annotate`) carry GPL or LGPL upstream licenses (or dual-license options including GPL/LGPL) when installed into their isolated Pixi environments. Because LocalBiolab invokes them purely as standalone subprocesses over files and CLI flags, LocalBiolab's own launcher/GUI remains licensed under GNU GPL-3.0 (separate process aggregation) while each installed tool remains governed strictly by its own upstream license.
- **Model Weights & Public APIs:** Generative/structure/kinetics/topology tools (`rfdiffusion4`, `rfdiffusion3`, `rfdiffusion-aa`, `rfantibody`, `ligandmpnn`, `proteinmpnn`, `thermompnn`, `antifold`, `boltz-cofold`, `openfold3`, `catapro-kinetics`, `tmbed`) download their own model weights at setup/run time subject to upstream weight terms (e.g., Rosetta/Baker Lab/NVIDIA/Foundry/Boltz/OpenFold/CataPro/TMbed/ProtT5 terms), and online adapters respect EBI/NCBI/RCSB/AlphaFold DB rate limits and terms.

---

## 3. Complete Catalog of All 90 Modular Tool Plugins

| Category | Tool ID | Name | Upstream License | Upstream Reference / Citation | Docs / Source |
|---|---|---|---|---|---|
| `alignment` | `mafft-align` | MAFFT Multiple Sequence Align | `BSD-3-Clause` | Katoh & Standley, Molecular Biology and Evolution 2013 | [link](https://mafft.cbrc.jp/alignment/software/manual/manual.html) |
| `alignment` | `muscle-align` | MUSCLE v5 Multiple Sequence Align | `GPL-3.0-only` | Edgar, Nature Communications 2022 (MUSCLE v5) | [link](https://drive5.com/muscle5/manual/) |
| `alignment` | `rna-alifold` | RNAalifold Consensus RNA Structure | `ViennaRNA-License` | Bernhart et al., BMC Bioinformatics 2008 (RNAalifold) | [link](https://www.tbi.univie.ac.at/RNA/) |
| `alignment` | `trimal-trim` | trimAl Sequence Trimmer | `GPL-3.0-or-later` | Capella-Gutierrez et al., Bioinformatics 2009 | [link](https://vicfero.github.io/trimal/) |
| `analysis` | `dca-coevolution` | Direct Coupling Analysis (plmc plmDCA / mfDCA) | `MIT` | Hopf et al., Nature Biotechnology 2017 (EVcouplings / plmc); Morcos et al., PNAS 2011 (mfDCA); Dunn et al., Bioinformatics 2008 (APC) | [link](https://github.com/debbiemarkslab/plmc) |
| `analysis` | `catapro-kinetics` | CataPro Enzyme Kinetics Predictor | `MIT` | Wang et al., Nature Communications 2025 (CataPro: ProtT5 + MolT5) | [link](https://github.com/zchwang/CataPro) |
| `analysis` | `diff-expr-stats` | Differential Expression & Fold-Change Stats | `MIT` | Muzellec et al., Bioinformatics 2023 (PyDESeq2); Benjamini & Hochberg 1995 | [link](https://pydeseq2.readthedocs.io/) |
| `analysis` | `enzyme-kinetics-assay` | Enzyme Kinetics & Dose-Response Fitter | `GPL-3.0-or-later` | Virtanen et al., Nat. Methods 2020 (SciPy curve_fit); Michaelis & Menten 1913 | [link](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.curve_fit.html) |
| `analysis` | `iqtree-phylo` | IQ-TREE 2 Phylogenetic Tree | `GPL-2.0-or-later` | Minh et al., Mol. Biol. Evol. 2020 (IQ-TREE 2) | [link](http://www.iqtree.org/doc/) |
| `analysis` | `pathway-enrichment` | Pathway & GO Enrichment (GSEApy) | `MIT` | Fang et al., Bioinformatics 2023 (GSEApy); Xie et al., Curr. Protoc. 2021 (Enrichr) | [link](https://gseapy.readthedocs.io/) |
| `analysis` | `pca-heatmap` | PCA & Clustered Expression Heatmap | `GPL-3.0-or-later` | Pedregosa et al., JMLR 2011 (scikit-learn); Virtanen et al., Nat. Methods 2020 (SciPy) | [link](https://scikit-learn.org/stable/modules/decomposition.html#pca) |
| `analysis` | `protein-props` | Protein Sequence Profiler (Props, Solubility & Topology) | `GPL-3.0-or-later` | Cock et al., Bioinformatics 2009 (Biopython ProtParam); Kyte & Doolittle 1982; Gasteiger et al. 2005; von Heijne 1986 | [link](https://web.expasy.org/protparam/protparam-doc.html) |
| `analysis` | `shannon-entropy` | Shannon Conservation & Sequence Logo (Logomaker) | `MIT` | Tareen & Kinney, Bioinformatics 2020 (Logomaker); Shannon 1948; Schneider & Stephens, NAR 1990; Valdar 2002 | [link](https://logomaker.readthedocs.io/) |
| `analysis` | `tmbed` | TMbed Transmembrane & Signal Peptide Predictor | `Apache-2.0` | Bernhofer & Rost, BMC Bioinformatics 2022 (TMbed) | [link](https://github.com/BernhoferM/TMbed) |
| `analysis` | `volcano-plot` | Volcano & MA Plot Studio | `GPL-3.0-or-later` | Cui & Churchill, Genome Biology 2003 (Volcano Plot) | [link](https://matplotlib.org/) |
| `analysis` | `wetlab-group-stats` | Wet-Lab Group Stats & qPCR Plotter | `GPL-3.0-or-later` | Virtanen et al., Nat. Methods 2020 (SciPy); Livak & Schmittgen, Methods 2001 (2^-ddCt) | [link](https://seaborn.pydata.org/generated/seaborn.boxplot.html) |
| `data-input` | `alphafold-db-fetch` | AlphaFold DB Fetcher | `CC-BY-4.0` | Varadi et al., Nucleic Acids Research 2024 (AlphaFold Protein Structure Database) | [link](https://alphafold.ebi.ac.uk/api-docs) |
| `data-input` | `local-file-import` | Import Local File | `GPL-3.0-or-later` | LocalBiolab Core I/O Utility | [link](https://docs.python.org/3/library/pathlib.html) |
| `data-input` | `ncbi-entrez-fetch` | NCBI Entrez Fetcher | `CC0-1.0` | Sayers et al., Nucleic Acids Research 2024 (NCBI Entrez E-utilities) | [link](https://www.ncbi.nlm.nih.gov/books/NBK25499/) |
| `data-input` | `rcsb-pdb-fetch` | RCSB PDB Fetcher | `CC0-1.0` | Berman et al., Nucleic Acids Research 2000 (RCSB PDB) | [link](https://www.rcsb.org/docs/programmatic-access/file-download-services) |
| `data-input` | `smiles-ligand` | SMILES Ligand Input | `GPL-2.0-or-later` | O'Boyle et al., J. Cheminform. 2011 (OpenBabel); Weininger, J. Chem. Inf. Comput. Sci. 1988 (SMILES) | [link](https://openbabel.org/) |
| `data-input` | `uniprot-fetch` | UniProt Protein Fetcher | `CC-BY-4.0` | The UniProt Consortium, Nucleic Acids Research 2025 (UniProtKB); Varadi et al., NAR 2024 (AlphaFold DB) | [link](https://www.uniprot.org/help/api) |
| `dna-cloning` | `codon-optimize` | DNA Chisel Codon Optimizer & Restriction Scrubber | `MIT` | Zulkower & Rosser, Bioinformatics 2020 (DNA Chisel); Sharp & Li, NAR 1987 (CAI) | [link](https://edinburgh-genome-foundry.github.io/DnaChisel/) |
| `dna-cloning` | `crispr-grna-finder` | CRISPR Guide RNA (gRNA) Finder (Rule Set 3) | `Apache-2.0` | DeWeirdt et al., Nature Communications 2022 (Rule Set 3 / Broad Institute); Kleinstiver et al., Nature 2015 | [link](https://github.com/gpp-rnd/rs3) |
| `dna-cloning` | `dna-revcomp` | DNA Reverse Complement & GC Profile (SeqKit) | `MIT` | Shen et al., PLoS ONE 2016 / iMeta 2024 (SeqKit); IUPAC-IUBMB Nucleic Acid Notation Standard | [link](https://bioinf.shenwei.me/seqkit/) |
| `dna-cloning` | `dna-translate` | DNA to Protein ORF Translator (SeqKit) | `MIT` | Shen et al., PLoS ONE 2016 / iMeta 2024 (SeqKit); NCBI Genetic Code Tables (1, 2, 11) | [link](https://bioinf.shenwei.me/seqkit/) |
| `dna-cloning` | `insilico-pcr` | In-Silico PCR Amplicon Simulator (pydna) | `BSD-3-Clause` | Pereira et al., BMC Bioinformatics 2015 (pydna) | [link](https://pydna.readthedocs.io/) |
| `dna-cloning` | `mrna-stability-design` | mRNA Codon & Secondary Structure Optimizer (mRNAid) | `MIT` | Merck mRNAid (MIT); Lorenz et al., Algorithms Mol. Biol. 2011 (ViennaRNA); Kudla et al., Science 2009 | [link](https://github.com/Merck/mRNAid) |
| `dna-cloning` | `mutagenesis-primer-design` | Site-Directed Mutagenesis Primer Designer | `GPL-2.0-only` | Untergasser et al., NAR 2012 (Primer3 / primer3-py); NEB Q5 SDM Protocol | [link](https://nebasechanger.neb.com/) |
| `dna-cloning` | `ostir-rbs` | OSTIR Ribosome Binding Site Calculator | `GPL-3.0-only` | Roots et al., ACS Synth. Biol. 2021 (OSTIR) | [link](https://github.com/barricklab/ostir) |
| `dna-cloning` | `plasmid-assemble` | Plasmid Assembly (pydna & DNA Cauldron) | `BSD-3-Clause AND MIT` | Pereira et al., BMC Bioinformatics 2015 (pydna); Zulkower & Rosser / Edinburgh Genome Foundry (DNA Cauldron); Gibson et al., Nat. Methods 2009 | [link](https://edinburgh-genome-foundry.github.io/DnaCauldron/) |
| `dna-cloning` | `plasmid-map` | Circular Plasmid Map & Feature Annotator (pyCirclize) | `MIT` | Shimoyama, pyCirclize (Circular Visualization in Python) | [link](https://moshi4.github.io/pyCirclize/) |
| `dna-cloning` | `primer-design` | PCR Primer Designer (Primer3) | `GPL-2.0-only` | Untergasser et al., Nucleic Acids Research 2012 (Primer3); Koressaar & Remm 2007; libnano/primer3-py | [link](https://libnano.github.io/primer3-py/) |
| `dna-cloning` | `promoter-terminator-scan` | Bacterial Operon, RBS & Terminator Scanner (Pyrodigal + TransTermHP) | `GPL-3.0-or-later` | Larralde, JOSS 2022 (Pyrodigal); Hyatt et al., BMC Bioinformatics 2010 (Prodigal); Kingsford et al., Genome Biology 2007 (TransTermHP) | [link](https://pyrodigal.readthedocs.io/) |
| `dna-cloning` | `restriction-digest` | Restriction Enzyme Digest & Virtual Gel (REBASE / Biopython) | `BSD-3-Clause` | Roberts et al., NAR 2023 (REBASE); Cock et al., Bioinformatics 2009 (Biopython Bio.Restriction) | [link](https://biopython.org/docs/latest/api/Bio.Restriction.html) |
| `dna-cloning` | `rna-duplex-hybrid` | RNA Duplex & siRNA/ASO Designer (IntaRNA) | `MIT` | Mann et al., Nucleic Acids Research 2017 (IntaRNA 2.0); Reynolds et al., Nat. Biotechnol. 2004 | [link](https://github.com/BackofenLab/IntaRNA) |
| `dna-cloning` | `sanger-verify` | Sanger Sequencing Clone Verification (Tracy) | `BSD-3-Clause` | Rausch et al., BMC Genomics 2020 (Tracy); Cock et al., Bioinformatics 2009 (Biopython) | [link](https://github.com/gear-genomics/tracy) |
| `dna-cloning` | `viennarna-fold` | ViennaRNA Secondary Structure Fold | `ViennaRNA-License` | Lorenz et al., Algorithms Mol. Biol. 2011 (ViennaRNA) | [link](https://www.tbi.univie.ac.at/RNA/) |
| `docking` | `autodock-gpu` | AutoDock-GPU Docking | `LGPL-2.1-or-later OR GPL-2.0-or-later` | Santos-Martins et al., J. Chem. Theory Comput. 2021 (AutoDock-GPU) | [link](https://github.com/ccsb-scripps/AutoDock-GPU) |
| `docking` | `autodock-prep` | AutoDock Receptor & Ligand Prep | `GPL-2.0-or-later` | O'Boyle et al., J. Cheminform. 2011 (OpenBabel); Morris et al., J. Comput. Chem. 2009 (AutoGrid4) | [link](https://autodock.scripps.edu/) |
| `docking` | `autodock-vina` | AutoDock Vina CPU Docking | `Apache-2.0` | Eberhardt et al., J. Chem. Inf. Model. 2021 (AutoDock Vina 1.2) | [link](https://autodock-vina.readthedocs.io/) |
| `docking` | `cyscore` | Cyscore Binding Affinity | `Non-Commercial Academic (Cao Lab)` | Cao & Li, Bioinformatics 30(12):1674-1680, 2014 (Cyscore v2.0.3) | [link](http://clab.labshare.cn/software/cyscore.html) |
| `docking` | `fpocket-detect` | fpocket Binding Pocket Detection | `MIT` | Le Guilloux et al., BMC Bioinformatics 2009 (fpocket) | [link](https://github.com/Discngine/fpocket) |
| `docking` | `ligand-admet` | Ligand ADMET & Druglikeness Filter | `GPL-3.0-or-later` | Lipinski et al., Adv. Drug Deliv. Rev. 1997; Bickerton et al., Nat. Chem. 2012 (QED); RDKit | [link](https://www.rdkit.org/docs/source/rdkit.Chem.QED.html) |
| `docking` | `p2rank-pockets` | P2Rank ML Binding Pocket Prediction | `MIT` | Krivak & Hoksza, J. Cheminform. 2018 (P2Rank) | [link](https://github.com/rdk/p2rank) |
| `docking` | `plip-interactions` | PLIP Protein-Ligand Interactions | `GPL-2.0-only` | Adasme et al., Nucleic Acids Res. 2021 (PLIP) | [link](https://plip-tool.biotec.tu-dresden.de/) |
| `genomics-ngs` | `bcftools-call` | BCFtools Variant Calling | `MIT OR GPL-3.0-or-later` | Danecek et al., GigaScience 2021 (SAMtools/BCFtools) | [link](https://samtools.github.io/bcftools/) |
| `genomics-ngs` | `fastp-qc` | fastp FASTQ Read QC & Trimming | `MIT` | Chen et al., Bioinformatics 2018 (fastp) | [link](https://github.com/OpenGene/fastp) |
| `genomics-ngs` | `minimap2-align` | Minimap2 Read & Genome Alignment | `MIT` | Li, Bioinformatics 2018 (minimap2) | [link](https://lh3.github.io/minimap2/) |
| `genomics-ngs` | `prodigal-orf-predict` | Prodigal Prokaryotic Gene Predictor | `GPL-3.0-or-later` | Hyatt et al., BMC Bioinformatics 2010 (Prodigal) | [link](https://github.com/hyattpd/Prodigal) |
| `genomics-ngs` | `rnaseq-quant` | Salmon RNA-Seq Quantification | `GPL-3.0-or-later` | Patro et al., Nature Methods 2017 (Salmon) | [link](https://salmon.readthedocs.io/) |
| `genomics-ngs` | `samtools-bam` | Samtools Filter, Sort & BAM Stats | `MIT` | Danecek et al., GigaScience 2021 (SAMtools/BCFtools) | [link](https://www.htslib.org/) |
| `genomics-ngs` | `variant-effect-annotate` | Variant-to-Protein Effect Annotator (BCFtools csq) | `MIT OR GPL-3.0-or-later` | Danecek & McCarthy, Bioinformatics 2017 (BCFtools csq); Danecek et al., GigaScience 2021 | [link](https://samtools.github.io/bcftools/bcftools.html#csq) |
| `homology` | `blast-dna` | BLASTn / BLASTx DNA Identification | `Public-Domain` | Altschul et al., J. Mol. Biol. 1990; Camacho et al., BMC Bioinformatics 2009 (BLAST+) | [link](https://blast.ncbi.nlm.nih.gov/Blast.cgi) |
| `homology` | `hmmer-profile` | HMMER Profile Builder & Search | `BSD-3-Clause` | Eddy, PLoS Comput. Biol. 2011 (HMMER3 Accelerated Profile HMM Search) | [link](http://hmmer.org/documentation.html) |
| `homology` | `jackhmmer` | jackhmmer Homology Search | `BSD-3-Clause` | Potter et al., Nucleic Acids Research 2018 (HMMER web server) | [link](https://www.ebi.ac.uk/Tools/hmmer/api/v1/docs) |
| `homology` | `mmseqs2-search` | MMseqs2 Ultra-Fast Search & Clustering | `MIT` | Steinegger & Soding, Nature Biotechnology 2017 (MMseqs2) | [link](https://github.com/soedinglab/MMseqs2) |
| `homology` | `motif-scan` | InterProScan 5 & PROSITE Motif Scanner | `Apache-2.0` | Jones et al., Bioinformatics 2014 (InterProScan 5); Blum et al., NAR 2025 (InterPro); Sigrist et al., NAR 2013 (PROSITE) | [link](https://www.ebi.ac.uk/interpro/about/interproscan/) |
| `homology` | `pairwise-align` | Pairwise Sequence Aligner & Dotplot (Biopython) | `BSD-3-Clause` | Cock et al., Bioinformatics 2009 (Biopython PairwiseAligner); Needleman & Wunsch 1970; Smith & Waterman 1981; BLOSUM62 | [link](https://biopython.org/docs/latest/api/Bio.Align.html) |
| `protein-design` | `abnumber-cdr` | AbNumber Antibody CDR Annotation | `MIT` | Prihoda et al., mAbs 2022 (AbNumber); Dunbar & Deane, Bioinformatics 2016 (ANARCI) | [link](https://abnumber.readthedocs.io/) |
| `protein-design` | `antibody-hlt-prep` | Antibody HLT Framework Prep | `GPL-3.0-or-later` | Dunbar & Deane, Bioinformatics 2016 (ANARCI / Chothia HLT numbering) | [link](https://github.com/RosettaCommons/RFantibody) |
| `protein-design` | `antifold` | AntiFold Antibody Inverse Folding | `BSD-3-Clause` | Høie et al., Bioinformatics 2025 (AntiFold) | [link](https://github.com/oxpig/AntiFold) |
| `protein-design` | `enzyme-active-site-qc` | Enzyme Active-Site & Theozyme Geometry QC | `GPL-3.0-or-later` | Siegel et al., Science 2010 (Theozyme Geometry); Yeh et al., Nature 2023 (De Novo Enzyme QC) | [link](https://en.wikipedia.org/wiki/Theozyme) |
| `protein-design` | `ligandmpnn` | LigandMPNN Pocket & Enzyme Design | `MIT` | Dauparas et al., Nature Methods 2025 (LigandMPNN) | [link](https://github.com/dauparas/LigandMPNN) |
| `protein-design` | `proteinmpnn` | ProteinMPNN Inverse Folding | `MIT` | Dauparas et al., Science 2022 (ProteinMPNN) | [link](https://github.com/dauparas/ProteinMPNN) |
| `protein-design` | `rfantibody` | RFantibody De Novo Antibody Designer | `MIT` | Bennett et al., Nature 2025 / RosettaCommons (RFantibody) | [link](https://github.com/RosettaCommons/RFantibody) |
| `protein-design` | `rfdiffusion-aa` | RFdiffusion All-Atom Pocket Generator | `BSD-3-Clause` | Krishna et al., Science 2024 (RFdiffusionAA) | [link](https://github.com/baker-laboratory/rf_diffusion_all_atom) |
| `protein-design` | `rfdiffusion3` | RFdiffusion3 All-Atom Designer (RFD3) | `BSD-3-Clause` | Butcher et al., Baker Lab / RosettaCommons 2025 (RFdiffusion3 / Foundry) | [link](https://github.com/RosettaCommons/foundry) |
| `protein-design` | `rfdiffusion4` | RFdiffusion4 All-Atom Co-Designer (RFD4-Proteina) | `BSD-3-Clause` | Institute for Protein Design & NVIDIA, 2026 (RFD4-Proteina / RFdiffusion4) | [link](https://github.com/RosettaCommons/RFD4-Proteina) |
| `protein-design` | `thermompnn` | ThermoMPNN Stability (ddG) | `MIT` | Dieckhaus et al., PNAS 2024 (ThermoMPNN) | [link](https://github.com/Kuhlman-Lab/ThermoMPNN) |
| `sequence-qc` | `cd-hit` | CD-HIT Redundancy Clustering | `GPL-2.0-only` | Fu et al., Bioinformatics 2012 (CD-HIT) | [link](https://github.com/weizhongli/cdhit/wiki) |
| `sequence-qc` | `seq-length-filter` | Sequence Length Filter (SeqKit) | `MIT` | Shen et al., PLoS ONE 2016 / iMeta 2024 (SeqKit) | [link](https://bioinf.shenwei.me/seqkit/) |
| `sequence-qc` | `seq-reformat` | Sequence Reformatter | `GPL-3.0-or-later` | Cock et al., Bioinformatics 2009 (Biopython) | [link](https://biopython.org/wiki/SeqIO) |
| `sequence-qc` | `seq-stats` | Sequence & Alignment Statistics (SeqKit) | `MIT` | Shen et al., PLoS ONE 2016 / iMeta 2024 (SeqKit) | [link](https://bioinf.shenwei.me/seqkit/) |
| `structure` | `boltz-cofold` | Boltz-2 Protein & Ligand Co-Fold | `MIT` | Wohlwend et al., bioRxiv 2024 / 2025 (Boltz-1 / Boltz-2) | [link](https://github.com/jwohlwend/boltz) |
| `structure` | `dssp-secstruct` | DSSP Secondary Structure | `BSD-2-Clause` | Kabsch & Sander, Biopolymers 1983; Touw et al., Nucleic Acids Res. 2015 (DSSP) | [link](https://github.com/PDB-REDO/dssp) |
| `structure` | `foldseek-search` | Foldseek Fast Structure Search | `GPL-3.0-or-later` | van Kempen et al., Nature Biotechnology 2024 (Foldseek) | [link](https://github.com/steineggerlab/foldseek) |
| `structure` | `freesasa-sasa` | FreeSASA Solvent Accessibility | `MIT` | Mitternacht, F1000Research 2016 (FreeSASA) | [link](https://freesasa.github.io/) |
| `structure` | `gromacs-ligand-prep` | GROMACS Ligand Prep (ACPYPE / GAFF2) | `GPL-3.0-or-later` | Sousa da Silva & Vranken, BMC Res. Notes 2012 (ACPYPE); Wang et al., J. Comput. Chem. 2004 (GAFF) | [link](https://github.com/alanwilter/acpype) |
| `structure` | `gromacs-md` | GROMACS Production MD Simulation | `LGPL-2.1-or-later` | Abraham et al., SoftwareX 2015 (GROMACS) | [link](https://manual.gromacs.org/current/user-guide/mdrun-performance.html) |
| `structure` | `gromacs-stability` | GROMACS MD Stability, H-Bonds & Contacts | `LGPL-2.1-or-later` | Abraham et al., SoftwareX 2015 (GROMACS) | [link](https://manual.gromacs.org/current/user-guide/cmdline.html) |
| `structure` | `gromacs-system-prep` | GROMACS Enzyme-Ligand System Prep | `LGPL-2.1-or-later` | Abraham et al., SoftwareX 2015 (GROMACS) | [link](https://manual.gromacs.org/current/user-guide/index.html) |
| `structure` | `openfold3` | OpenFold3 Structure Prediction | `Apache-2.0` | Ahdritz et al., Nature Methods 2024 / OpenFold Consortium (OpenFold3) | [link](https://github.com/aqlaboratory/openfold-3) |
| `structure` | `openmm-relax` | OpenMM Energy Minimization & Relax | `MIT AND LGPL-3.0-or-later` | Eastman et al., PLOS Comput. Biol. 2017 (OpenMM) | [link](https://openmm.org/) |
| `structure` | `pdbfixer-prep` | PDBFixer Structure Repair | `MIT` | Eastman et al., PLOS Comput. Biol. 2017 (OpenMM / PDBFixer) | [link](https://github.com/openmm/pdbfixer) |
| `structure` | `prodigy-affinity` | PRODIGY Binding Affinity Prediction | `Apache-2.0` | Xue et al., Bioinformatics 2016 (PRODIGY) | [link](https://github.com/haddocking/prodigy) |
| `structure` | `propka-pka` | PROPKA3 Enzyme pKa & Protonation Predictor | `LGPL-2.1-only` | Olsson et al., J. Chem. Theory Comput. 2011 (PROPKA3) | [link](https://github.com/jensengroup/propka) |
| `structure` | `ramachandran-qc` | Ramachandran & Backbone Geometry QC (MolProbity / CCTBX) | `BSD-3-Clause-LBNL` | Williams et al., Protein Science 2018 (MolProbity); Lovell et al., Proteins 2003; Grosse-Kunstleve et al., J. Appl. Cryst. 2002 (CCTBX) | [link](https://github.com/cctbx/cctbx_project) |
| `structure` | `structure-rmsd` | 3D Structure RMSD & Design Self-Consistency | `GPL-3.0-or-later` | Kabsch, Acta Cryst. A 1976; Zhang & Skolnick 2004 (TM-score); Watson et al., Nature 2023 | [link](https://en.wikipedia.org/wiki/Root_mean_square_deviation_of_atomic_positions) |
| `structure` | `usalign-align` | US-align 3D Structure Alignment | `Custom Permissive (US-align Disclaimer)` | Zhang et al., Nature Methods 2022 (US-align) | [link](https://zhanggroup.org/US-align/) |
