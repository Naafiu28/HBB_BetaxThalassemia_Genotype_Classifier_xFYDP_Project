# এখান থেকে শুরু করো

## পাঁচ মিনিটে

```bash
python -m hbb sample.fasta
```

আর কিছু ইনস্টল করতে হবে না। Python 3.11 বা তার পরের ভার্সন থাকলেই চলবে।

পেজটা দেখতে:

```bash
python -m http.server
```

তারপর ব্রাউজারে http://localhost:8000/web/ খোলো।

## যে পাঁচটা জিনিস আগে বুঝবে

1. **Reference DNA** হলো GRCh38-এ chromosome 11-এর HBB অঞ্চল, ১,৬০৮ bp। এটা একটা baseline সিকোয়েন্স, কোনো রোগীর নয়।
2. **ClinVar** variant-এর ক্যাটালগ — কোন পরিবর্তন রোগ ঘটায় আর কোনটা ঘটায় না, তার রায়। ClinVar-এর এক একটা row একটা variant, রোগী নয়।
3. **1000 Genomes** থেকে মানুষের population background genotype নেওয়া হয়েছে।
4. এই background-এর এক allele-এ pathogenic variant বসিয়ে `Carrier`, দুই allele-এ বসিয়ে `Affected` বানানো হয়েছে। তাই cohort-টা **বানানো**, আসল রোগীর নয়।
5. উত্তরটা অনুমান নয়: দুই কপির পার্থক্য বের করে, নিয়মমতো লিখে, ClinVar-এ খুঁজে দেখা হয়। ১৩৫টা held-out row-এর ১৩৫টাই ঠিক হয়।

## কোন ফাইল কীসের জন্য

| পড়ার ক্রম | ফাইল | কী আছে |
| --- | --- | --- |
| ১ | [README_BN.md](README_BN.md) | পুরো প্রজেক্ট, সংখ্যা সহ |
| ২ | [docs/WORKFLOW_EXPLANATION_BN.md](docs/WORKFLOW_EXPLANATION_BN.md) | ধাপে ধাপে কী হয় |
| ৩ | [docs/CODE_WALKTHROUGH_BN.md](docs/CODE_WALKTHROUGH_BN.md) | কোন ফাইল কী করে |
| ৪ | [docs/FILE_FORMAT_GUIDE_BN.md](docs/FILE_FORMAT_GUIDE_BN.md) | FASTA, VCF, CSV কেমন দেখতে |
| ৫ | [docs/COLUMN_DICTIONARY_BN.md](docs/COLUMN_DICTIONARY_BN.md) | dataset-এর কলামগুলোর মানে |
| ৬ | [docs/EXAMPLE_RESULTS_BN.md](docs/EXAMPLE_RESULTS_BN.md) | আউটপুট কেমন আসে |
| ৭ | [docs/VIVA_QA_BN.md](docs/VIVA_QA_BN.md) | ভাইভার প্রশ্ন-উত্তর |
| ৮ | [docs/ONE_MINUTE_PRESENTATION_BN.md](docs/ONE_MINUTE_PRESENTATION_BN.md) | এক মিনিটে বলার স্ক্রিপ্ট |
| ৯ | [docs/METHOD.md](docs/METHOD.md) | ইংরেজিতে পুরো পদ্ধতি |

## টেস্ট চালানো

```bash
pip install pytest
pytest
```
