# How it works

## The question

Beta-thalassemia is recessive. A person has two copies of *HBB*, and what matters is how many of them carry a change that stops the gene making beta-globin:

| Broken copies | | |
| --- | --- | --- |
| 0 | Normal | |
| 1 | Carrier | usually healthy, can pass it on |
| 2 | Affected | beta-thalassemia |

So the task is to count, not to guess.

## Reading a sequence

1. **Find the differences** against the GRCh38 reference for the gene ([`hbb/diff.py`](../hbb/diff.py)). Myers' algorithm walks through the number of differences, so it is quick when there are few. Letters lost and letters gained in the same place are read as one change, not as a deletion next to an insertion.

2. **Write each one the agreed way** ([`hbb/variants.py`](../hbb/variants.py)). Shared letters at either end are dropped, what is left slides as far left as the genome allows, and a VCF keeps one letter in front of anything added or lost. Two changes that land on top of each other are read again as one piece, straight off both sequences, and that piece is split again as far as it safely can be.

3. **Look each one up** in ClinVar ([`hbb/clinvar.py`](../hbb/clinvar.py)). Some ClinVar entries cover two or three neighbouring letters at once, so runs of changes that sit close together are also tried as one.

4. **Count the broken copies** ([`hbb/call.py`](../hbb/call.py)).

## Why not machine learning

Version 1 turned each copy into 256 numbers — how often each four-letter word appears — and gave those to six classifiers. The best reached a macro-F1 of 0.69 on the held-out rows.

A four-letter word count throws away position. `c.20A>T`, the change behind sickle cell, moves one letter; in a 1,608-letter sequence that shifts four of the 256 counts by less than a thousandth. Two people who differ by a single decisive letter look almost identical to the model, and two people who differ by several harmless letters look further apart than they are.

| | Macro-F1 on the 135 held-out rows |
| --- | ---: |
| Reading the changes and looking them up | 1.00 |
| SVM | 0.72 |
| Logistic regression | 0.69 |
| Extra trees | 0.69 |
| Random forest | 0.68 |
| Nearest neighbours | 0.25 |

[`hbb/compare.py`](../hbb/compare.py) runs both and writes [`results/report.json`](../results/report.json). The Extra Trees number, 0.6899, is the same one the old pipeline reported, so the comparison is against version 1 as it actually was.

## Where the 900 rows come from

[`pipeline/04_build_balanced_dataset.py`](../pipeline/04_build_balanced_dataset.py) takes 1000 Genomes samples with no known pathogenic HBB variant, rebuilds both of their haplotypes, and writes three rows for each: the sample as it is (Normal), the sample with one ClinVar beta-thalassemia variant added to one copy (Carrier), and with one on each copy (Affected). Samples and variants are split 70 / 15 / 15 before any row is built, so no sample and no variant appears in more than one split.

That makes the labels exact by construction, which is why 100% on the held-out rows is the right answer and not a surprise. The rows are a test of the reader, not a sample of any population.

## What it gets wrong

Seven of the 900. Each is a long insertion or deletion sitting within a few letters of another change. Where two changes interact, the difference between the reference and the sequence can be described in more than one way, and the one the reader picks is not always the one ClinVar uses. The page says so, and so does the readme.

## Sources

- The rules for writing a change follow the VCF specification and [Tan, Abecasis and Kang, *Unified representation of genetic variants*, Bioinformatics 2015](https://doi.org/10.1093/bioinformatics/btv112).
- ClinVar: Landrum MJ et al., *ClinVar: improving access to variant interpretations and supporting evidence*, Nucleic Acids Research 2018.
- 1000 Genomes Project Consortium, *A global reference for genetic variation*, Nature 2015.
