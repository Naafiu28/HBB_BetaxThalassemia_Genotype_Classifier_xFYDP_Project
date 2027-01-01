# Reading the HBB gene

Everyone has two copies of *HBB*, the gene for one half of haemoglobin. Beta-thalassemia depends on how many of them carry a change that breaks it: one and you are a carrier, usually healthy; two and you have the disease.

This reads both copies, writes every change the way a VCF writes it, and looks each one up in ClinVar.

**[Open the live page](https://naafiu28.github.io/HBB_BetaxThalassemia_Genotype_Classifier_xFYDP_Project/)** — paste a sequence and see what is in it. Nothing you paste leaves your device.

![Two copies of the gene, all 1,608 letters of each, with one change marked in red and the verdict beside it: Carrier](docs/page.webp)

```bash
git clone https://github.com/Naafiu28/HBB_BetaxThalassemia_Genotype_Classifier_xFYDP_Project hbb
cd hbb
python -m hbb sample.fasta
```

```
Normal: No change known to cause beta-thalassemia.
  allele1: nothing known to cause beta-thalassemia
  allele2: nothing known to cause beta-thalassemia
```

Python 3.11 or newer, and nothing to install. `--all` also lists the harmless changes and the ones ClinVar has no verdict on; `--json` prints the lot.

## This is not a guess

Version 1 counted how often each four-letter word appeared in the two copies, handed the counts to six classifiers, and reported a macro-F1 of 0.69 on the held-out rows. But a word count cannot see *where* a change is, and that is the whole question.

Macro-F1 on the same 135 held-out rows:

| | Macro-F1 |
| --- | ---: |
| **Reading the changes and looking them up** | **1.00** |
| SVM | 0.72 |
| Logistic regression | 0.69 |
| Extra trees | 0.69 |
| Random forest | 0.68 |
| Nearest neighbours | 0.25 |

Across all 900 rows the lookup gets 893 right. The seven it misses are all a long insertion or deletion sitting within a few letters of another change, where the two cannot be told apart from the sequence alone.

Run it again yourself: `pip install -r requirements.txt && python -m hbb compare`, which rewrites [`results/report.json`](results/report.json). Every number above and on the page comes from that file, and a test measures them again.

## The bug

A change has to be written the same way by both sides or the lookup finds nothing. An added letter in a row of the same letter can be written in several places, and everyone who writes a VCF agrees to slide it as far left as it will go:

```
reference   ATG TTTTTT ATT
sequence    ATG TTTTTTT ATT
```

The extra T can be called position 5,225,481 or 5,225,487. ClinVar has the first; a plain difference between the two sequences gives the last. Before this was fixed the reader got **370** of the 900 rows right. With every change slid left and written the agreed way it gets **893**.

[`hbb/variants.py`](hbb/variants.py) does that, and a test puts each of the 1,106 ClinVar variants into the reference one at a time and checks that reading the sequence back gives exactly that variant.

## What is where

| | |
| --- | --- |
| [`hbb/`](hbb) | The reader: the difference, the way changes are written, the ClinVar lookup, the genotype, the command line |
| [`web/`](web) | The page. `js/variants.js` and `js/call.js` do the same as the Python files of that name |
| [`pipeline/`](pipeline) | Builds the cohort again from NCBI RefSeq, ClinVar and 1000 Genomes |
| [`data/`](data) | The reference, the ClinVar tables, the 900-row cohort and its feature files |
| [`tests/`](tests) | Tests for the reader, for the page, and one that compares the two |
| [`docs/`](docs) | How it was built, in English and Bangla |

## Rebuilding the cohort

The 900 rows are already in `data/processed`. To build them again from the sources:

```bash
pip install -r requirements.txt
python -m pipeline.01_download_reference
python -m pipeline.02_download_and_filter_clinvar
python -m pipeline.03_subset_1000g
python -m pipeline.04_build_balanced_dataset
python -m pipeline.05_extract_features
python -m pipeline.07_inspect_dataset
```

Each row is two real 1000 Genomes background sequences with real ClinVar variants placed into them, 300 of each class, split 630 / 135 / 135 with no sample and no variant in more than one split.

## What this is not

It is not a diagnosis. It reports what ClinVar says about the changes in the text it is given. Beta-thalassemia is diagnosed by a doctor with a blood count, haemoglobin electrophoresis and, where needed, a sequencing report read by a clinical geneticist. The cohort is built, not collected: no patient was sequenced for this project.

It only knows what ClinVar knows — 271 changes in this gene that cause beta-thalassemia and 835 it calls harmless, of the entries that match this reference. A change with no entry is reported as having no verdict, which is not the same as harmless.

## Team

Final Year Design Project, United International University.

## Credits

Reference: GRCh38.p14, `NC_000011.10:5,225,464-5,227,071`, from NCBI RefSeq. Verdicts: [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/). Background sequences: [1000 Genomes](https://www.internationalgenome.org/). Typefaces: [Archivo](https://github.com/Omnibus-Type/Archivo) and [Red Hat Mono](https://github.com/RedHatOfficial/RedHatFont), both under the SIL Open Font License. [MIT licence](LICENSE).

বাংলায় পড়তে [README_BN.md](README_BN.md) দেখুন।
