<div align="center">

![HBB Beta-Thalassemia Genotype Classifier](assets/images/hero-banner.png)

# HBB Beta-Thalassemia Genotype Classifier

**Leak-Free 3-Class Genomic ML Pipeline (`Normal` / `Carrier` / `Affected`) on GRCh38 `HBB`**

[![CI](https://github.com/Naafiu28/FYDP-Project/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/Naafiu28/FYDP-Project/actions/workflows/ci.yml)
[![Release](assets/badges/release.svg)](https://github.com/Naafiu28/FYDP-Project/releases/latest)
[![License: MIT](assets/badges/license.svg)](LICENSE)
[![Python 3.11+](assets/badges/python.svg)](https://www.python.org/)
[![Assembly GRCh38](assets/badges/assembly.svg)](DATA_MANIFEST.md)
[![Dataset 900 rows](assets/badges/dataset.svg)](data/processed/hbb_three_class_genotypes.csv)
[![Test Macro-F1 0.690](assets/badges/macro-f1.svg)](results/comparison_allele_pair_k4_test.json)
[![Tests 10 passed](assets/badges/tests.svg)](tests/test_pipeline.py)

**[Live Demo (GitHub Pages) ↗](https://naafiu28.github.io/HBB_BetaxThalassemia_Genotype_Classifier_xFYDP_Project/)** • **[Pipeline](#-pipeline-architecture)** • **[Results](#-benchmark-results)** • **[Quick Start](#-quick-start)** • **[FASTA Predictor](#-predict-on-a-fasta-file)** • **[Docs (EN / BN)](#-documentation)** • **[Release v1.0.0](https://github.com/Naafiu28/FYDP-Project/releases/tag/v1.0.0)** • **[Contributing](CONTRIBUTING.md)** • **[Cite](CITATION.cff)**

</div>

---

A reproducible bioinformatics and machine-learning pipeline developed as a Final Year Design Project (**FYDP**) at **United International University (UIU)**. It constructs a balanced, **leak-free** 900-row dataset on the human beta-globin (**`HBB`**) locus (`GRCh38.p14`, `NC_000011.10:5225464-5227071`, 1,608 bp) from **NCBI RefSeq**, **ClinVar**, and **1000 Genomes**, compares six supervised classifiers across two sequence-only feature representations (`k-mer` and order-invariant `allele-pair`), and ships with a tested **FASTA CLI predictor** and bilingual documentation (**English & Bangla**).

> [!IMPORTANT]
> **Academic & Research Scope Only:** Output labels (`Normal`, `Carrier`, `Affected`) are **variant-informed simulated genotype proxies**, not confirmed clinical diagnoses. Do not use this repository or its models for medical screening or clinical decision-making.

---

## Pipeline Architecture

![End-to-End Bioinformatics and ML Pipeline](assets/images/pipeline-architecture.png)

### Key Dataset Facts (Verified by `src/07_inspect_dataset.py`)

| Property | Value |
| :--- | :--- |
| **Reference Locus** | `GRCh38.p14` • `NC_000011.10:5225464-5227071` (1,608 bp, plus strand) |
| **1000 Genomes Background** | 2,548 samples (71 variant sites) → 2,494 no-known-P/LP background samples |
| **ClinVar HBB Variants** | 1,745 examined → **279** unique beta-thalassemia P/LP (**271** REF-compatible), **836** benign |
| **Constructed Cohort** | **900 balanced rows** (300 `Normal` `0/0`, 300 `Carrier` `0/1`, 300 `Affected` `1/1` or `1/2`) |
| **Partition (Seed 42)** | **630 Train** / **135 Validation** / **135 Held-out Test** |
| **Leakage Audit** | **0** base samples across splits • **0** pathogenic variants across splits • **0** non-ACGT symbols |

---

## Benchmark Results

![Model Comparison and Confusion Matrices](assets/images/model-benchmark.png)

### Sequence-Only 6-Model Selection (Validation → Held-Out Test)

Every model pipeline keeps preprocessing (`StandardScaler`) inside the estimator, chooses the winning architecture on the **validation split only**, refits on Train + Validation (765 rows), and evaluates **once** on the held-out Test split (135 rows):

| Representation | Features | Validation Winner | Val Macro-F1 | Val Accuracy | Test Macro-F1 | Test Accuracy |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| **Allele-Pair Min/Max (`k=4`)** | **512** | **Extra Trees** | **0.8253** | **0.8296** | **0.6899** | **0.7037** |
| k-mer Average (`k=4`) | 256 | Random Forest | 0.7453 | 0.7556 | 0.6066 | 0.6296 |

> **Why `allele_pair` beats `kmer`:** Retaining `min(f₁, f₂)` and `max(f₁, f₂)` for every 4-mer preserves allele asymmetry between heterozygous (`Carrier`, `0/1`) and homozygous/compound-heterozygous (`Affected`, `1/1` or `1/2`) genotypes without depending on haplotype order.

---

## Quick Start

The repository already includes the processed 900-row dataset, feature matrices, metrics, and trained models (compatible with Python 3.14 / scikit-learn 1.10.0) so you can run experiments immediately **without** downloading bulk VCF/ClinVar files.

```bash
git clone https://github.com/Naafiu28/FYDP-Project.git
cd FYDP-Project
pip install -r requirements-ml.txt
```

### Run the Verification & Demo Pipeline

```bash
python src/07_inspect_dataset.py
python src/08_compare_models.py --features allele_pair --k 4
python src/09_predict_fasta.py sample.fasta --model models/best_allele_pair_k4.joblib
pytest tests -v
```

On Windows, you can also run [`run_quick_demo.bat`](run_quick_demo.bat) (uses included data) or [`run_full_pipeline.bat`](run_full_pipeline.bat) (re-downloads NCBI RefSeq, ClinVar, and 1000 Genomes from scratch; requires `requirements.txt` including `pysam` and `biopython`).

---

## Predict on a FASTA File

`src/09_predict_fasta.py` accepts any two-allele HBB FASTA file (like [`sample.fasta`](sample.fasta)), supports **both** `allele_pair` and `kmer` model bundles, validates DNA alphabet/length, supports `--allow-indels`, and outputs class probabilities:

```bash
# Default (best allele-pair Extra Trees model)
python src/09_predict_fasta.py sample.fasta

# Explicit k-mer baseline model
python src/09_predict_fasta.py sample.fasta --model models/best_kmer_k4.joblib

# Sequences containing insertions/deletions (length != 1,608 bp)
python src/09_predict_fasta.py your_sample.fasta --allow-indels
```

---

## Repository Structure

```text
FYDP-Project/
├── src/
│   ├── config.py                         # GRCh38 coordinates, URLs & shared FASTA helpers
│   ├── 01_download_reference.py          # Fetch 1,608 bp GRCh38 HBB reference FASTA
│   ├── 02_download_and_filter_clinvar.py # Filter ClinVar P/LP & benign HBB variants
│   ├── 03_subset_1000g.py                # Slice chr11 HBB region from 1000 Genomes VCF
│   ├── 04_build_balanced_dataset.py      # Build leak-free 300/300/300 genotype cohort
│   ├── 05_extract_features.py            # Extract 4-mer, allele-pair & dosage-flag CSVs
│   ├── 06_train_baseline.py              # Fixed RF & RBF-SVM baseline (matplotlib fallback)
│   ├── 07_inspect_dataset.py             # Sanity checks & zero-leakage split audit
│   ├── 08_compare_models.py              # 6-model validation selector & test evaluator
│   └── 09_predict_fasta.py               # Two-allele FASTA CLI predictor (kmer & allele_pair)
├── tests/
│   └── test_pipeline.py                  # Automated pytest suite (10 passing checks)
├── data/
│   ├── raw/                              # GRCh38 HBB reference FASTA & 1000G VCF slice
│   ├── interim/                          # Filtered ClinVar P/LP & benign variant CSVs
│   └── processed/                        # 900-row dataset, 4-mer, allele-pair & flags CSVs
├── models/                               # Trained joblib bundles (re-serialized cleanly)
├── results/                              # Validation CSVs, test metrics JSON & matrices
├── assets/
│   ├── badges/                           # Local SVG status badges
│   └── images/                           # Hero banner, pipeline diagram & benchmark chart
├── docs/                                 # Methodology (EN) + Bangla guides & viva Q&A
├── .github/                              # CI workflow, issue templates & PR checklist
├── DATA_MANIFEST.md                      # Exact provenance, counts & date log
├── README_BN.md / START_HERE_BN.md       # Bangla quick-start & full guide
├── requirements.txt / requirements-ml.txt
├── run_quick_demo.bat / run_full_pipeline.bat
├── sample.fasta                          # Two-allele HBB test input
├── CITATION.cff / CONTRIBUTING.md / CODE_OF_CONDUCT.md / SECURITY.md / LICENSE
```

---

## Documentation

| Language | Document | Contents |
| :--- | :--- | :--- |
| English | [`docs/METHODOLOGY_EN.md`](docs/METHODOLOGY_EN.md) | Report-ready methodology draft |
| English | [`DATA_MANIFEST.md`](DATA_MANIFEST.md) | Exact coordinates, source counts & provenance |
| বাংলা | [`START_HERE_BN.md`](START_HERE_BN.md) | Quick orientation for new teammates |
| বাংলা | [`README_BN.md`](README_BN.md) | Full Bangla setup & usage guide |
| বাংলা | [`docs/WORKFLOW_EXPLANATION_BN.md`](docs/WORKFLOW_EXPLANATION_BN.md) | Step-by-step pipeline explanation |
| বাংলা | [`docs/CODE_WALKTHROUGH_BN.md`](docs/CODE_WALKTHROUGH_BN.md) | Script-by-script code walkthrough |
| বাংলা | [`docs/COLUMN_DICTIONARY_BN.md`](docs/COLUMN_DICTIONARY_BN.md) | Dataset & feature column definitions |
| বাংলা | [`docs/FILE_FORMAT_GUIDE_BN.md`](docs/FILE_FORMAT_GUIDE_BN.md) | FASTA, VCF, CSV & joblib guide |
| বাংলা | [`docs/EXAMPLE_RESULTS_BN.md`](docs/EXAMPLE_RESULTS_BN.md) | Example outputs & interpretation |
| বাংলা | [`docs/RUN_AND_EXTEND_MODELS_BN.md`](docs/RUN_AND_EXTEND_MODELS_BN.md) | Extending with new models & `k` values |
| বাংলা | [`docs/ONE_MINUTE_PRESENTATION_BN.md`](docs/ONE_MINUTE_PRESENTATION_BN.md) | 1-minute presentation script |
| বাংলা | [`docs/VIVA_QA_BN.md`](docs/VIVA_QA_BN.md) | Viva / defense Q&A prep |

---

## Contributing & License

- Contributions and experiments are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md) and [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).
- Report bugs or leakage issues using [Issue templates](.github/ISSUE_TEMPLATE/) or [SECURITY.md](SECURITY.md).
- Released under the [MIT License](LICENSE).
