# আউটপুট কেমন আসে

## কমান্ড লাইন

```bash
python -m hbb sample.fasta
```

```
Normal: No change known to cause beta-thalassemia.
  allele1: nothing known to cause beta-thalassemia
  allele2: nothing known to cause beta-thalassemia
This is not a diagnosis. It reports what ClinVar says about the changes in the text you gave it.
```

এক কপিতে pathogenic variant থাকলে:

```
Carrier: One copy carries a change known to cause beta-thalassemia; the other looks healthy.
  copy 1: c.93-22_95del  5226796:CAGCCTAAGGGTGGGAAAATAGACCA>C  ClinVar 15442 ★★
  copy 2: nothing known to cause beta-thalassemia
```

তারা (★) হলো ClinVar-এর নিজের confidence — শূন্য থেকে চার।

## সব পরিবর্তন দেখতে

```bash
python -m hbb sample.fasta --all
```

ক্ষতিকর নয় এমন পরিবর্তন আর ClinVar-এ রায় নেই এমন পরিবর্তনও দেখাবে:

```
  allele1: nothing known to cause beta-thalassemia
    harmless: c.316-185C>T  5225911:G>A
    harmless: c.315+74T>G  5226503:A>C
    harmless: c.9T>C (p.His3=)  5227013:A>G
```

বেশিরভাগ মানুষের জিনেই এমন কয়েকটা ক্ষতিকর নয় এমন পরিবর্তন থাকে।

## JSON

```bash
python -m hbb sample.fasta --json
```

অন্য প্রোগ্রামে ব্যবহার করার জন্য। প্রতিটা allele-এর `changes`, `known` আর `no_verdict` আলাদা করে থাকে।

## তুলনা

```bash
python -m hbb compare
```

পড়ার পদ্ধতি আর পাঁচটা ML model একই cohort-এ চালিয়ে [`results/report.json`](../results/report.json) লেখে। ১৩৫টা held-out row-এ macro-F1: পড়ার পদ্ধতি ১.০০, SVM ০.৭২, logistic regression ০.৬৯, extra trees ০.৬৯, random forest ০.৬৮, nearest neighbours ০.২৫।
