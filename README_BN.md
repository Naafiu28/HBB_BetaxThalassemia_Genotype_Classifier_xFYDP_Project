# HBB জিন পড়া

প্রত্যেক মানুষের *HBB* জিনের দুটো কপি থাকে। এই জিন থেকেই হিমোগ্লোবিনের বিটা-গ্লোবিন অংশ তৈরি হয়। বিটা-থ্যালাসেমিয়া নির্ভর করে এই দুই কপির কয়টায় জিন নষ্ট করে দেয় এমন পরিবর্তন আছে তার উপর:

| নষ্ট কপি | | |
| --- | --- | --- |
| ০টি | Normal | |
| ১টি | Carrier | সাধারণত সুস্থ, কিন্তু সন্তানে যেতে পারে |
| ২টি | Affected | বিটা-থ্যালাসেমিয়া |

এই প্রোগ্রাম দুই কপিই পড়ে, প্রতিটা পরিবর্তন VCF যেভাবে লেখে সেভাবে লেখে, আর ClinVar-এ খুঁজে দেখে।

**[লাইভ পেজ](https://naafiu28.github.io/HBB_BetaxThalassemia_Genotype_Classifier_xFYDP_Project/)** — সিকোয়েন্স পেস্ট করলেই ভেতরে কী আছে দেখা যায়। যা পেস্ট করবেন তা আপনার ডিভাইসেই থাকে, কোথাও যায় না।

## চালাবেন যেভাবে

```bash
git clone https://github.com/Naafiu28/HBB_BetaxThalassemia_Genotype_Classifier_xFYDP_Project hbb
cd hbb
python -m hbb sample.fasta
```

Python 3.11 বা তার পরের ভার্সন লাগবে, আর কিছু ইনস্টল করতে হবে না। `--all` দিলে ক্ষতিকর নয় এমন পরিবর্তন আর ClinVar-এ যেগুলোর কোনো রায় নেই সেগুলোও দেখাবে। `--json` দিলে পুরোটা JSON-এ আসবে।

## এটা অনুমান নয়

আগের ভার্সনে দুই কপিতে প্রতিটা চার-অক্ষরের শব্দ কতবার আছে তা গোনা হতো, সেই সংখ্যাগুলো ছয়টা classifier-কে দেওয়া হতো, আর held-out rows-এ macro-F1 ০.৬৯ পাওয়া যেত।

সমস্যা হলো, শব্দ গুনে বোঝা যায় না পরিবর্তনটা **কোথায়** — অথচ পুরো প্রশ্নটাই সেটা।

একই ১৩৫টি held-out row-এ macro-F1:

| | Macro-F1 |
| --- | ---: |
| **পরিবর্তন পড়ে ClinVar-এ খুঁজে দেখা** | **১.০০** |
| SVM | ০.৭২ |
| Logistic regression | ০.৬৯ |
| Extra trees | ০.৬৯ |
| Random forest | ০.৬৮ |
| Nearest neighbours | ০.২৫ |

৯০০ row-এর মধ্যে ৮৯৩টা ঠিক হয়। যে ৭টা ভুল হয় সেগুলোর প্রতিটায় একটা বড় insertion বা deletion আরেকটা পরিবর্তনের কয়েক অক্ষরের মধ্যে বসে আছে — শুধু সিকোয়েন্স দেখে ওদের আলাদা করা যায় না।

নিজে মেপে দেখতে: `pip install -r requirements.txt` তারপর `python -m hbb compare`। এতে [`results/report.json`](results/report.json) আবার লেখা হয়। উপরের আর পেজের সব সংখ্যা ওই ফাইল থেকেই আসে, আর একটা টেস্ট সেগুলো আবার মেপে দেখে।

## যে বাগটার জন্য কাজটা কঠিন মনে হচ্ছিল

দুই দিকে একই নিয়মে না লিখলে খোঁজাখুঁজিতে কিছুই মেলে না। একই অক্ষরের সারির মধ্যে একটা অক্ষর বাড়লে সেটা কয়েক জায়গায় লেখা যায়, আর VCF লেখার নিয়ম হলো যতটা বাঁয়ে সরানো যায় ততটা সরিয়ে লেখা:

```
reference   ATG TTTTTT ATT
sequence    ATG TTTTTTT ATT
```

বাড়তি T-টাকে 5,225,481 বলা যায়, আবার 5,225,487-ও বলা যায়। ClinVar-এ আছে প্রথমটা; দুই সিকোয়েন্সের সরাসরি পার্থক্য নিলে আসে শেষেরটা। এটা ঠিক করার আগে ৯০০ row-এর মধ্যে **৩৭০**টা ঠিক হতো। সব পরিবর্তন বাঁয়ে সরিয়ে নিয়মমতো লেখার পর হয় **৮৯৩**টা।

কাজটা করে [`hbb/variants.py`](hbb/variants.py)। একটা টেস্ট ClinVar-এর ১,১০৬টা variant একটা একটা করে reference-এ বসায়, তারপর সিকোয়েন্সটা আবার পড়ে দেখে ঠিক ওই variant-ই বেরোয় কি না।

## কোথায় কী আছে

| | |
| --- | --- |
| [`hbb/`](hbb) | পড়ার কোড: পার্থক্য বের করা, পরিবর্তন লেখার নিয়ম, ClinVar খোঁজা, genotype বলা, কমান্ড লাইন |
| [`web/`](web) | পেজ। `js/variants.js` আর `js/call.js` একই নামের Python ফাইলের মতোই কাজ করে |
| [`pipeline/`](pipeline) | NCBI RefSeq, ClinVar আর 1000 Genomes থেকে cohort আবার বানায় |
| [`data/`](data) | Reference, ClinVar টেবিল, ৯০০ row-এর cohort আর feature ফাইল |
| [`tests/`](tests) | পড়ার কোডের টেস্ট, পেজের টেস্ট, আর দুটোকে মিলিয়ে দেখার একটা টেস্ট |
| [`docs/`](docs) | কীভাবে বানানো হলো, ইংরেজি আর বাংলায় |

## Cohort আবার বানানো

৯০০টা row আগে থেকেই `data/processed`-এ আছে। সোর্স থেকে আবার বানাতে:

```bash
pip install -r requirements.txt
python -m pipeline.01_download_reference
python -m pipeline.02_download_and_filter_clinvar
python -m pipeline.03_subset_1000g
python -m pipeline.04_build_balanced_dataset
python -m pipeline.05_extract_features
python -m pipeline.07_inspect_dataset
```

প্রতিটা row হলো 1000 Genomes-এর দুটো আসল background সিকোয়েন্স, তাতে ClinVar-এর আসল variant বসানো। প্রতি class-এ ৩০০টা, ভাগ ৬৩০ / ১৩৫ / ১৩৫ — কোনো sample আর কোনো variant একের বেশি ভাগে পড়েনি।

## এটা যা নয়

এটা diagnosis নয়। যে লেখাটা দেওয়া হয় তার পরিবর্তনগুলো নিয়ে ClinVar কী বলে, শুধু সেটাই জানায়। বিটা-থ্যালাসেমিয়া ধরেন ডাক্তার — রক্তের CBC, হিমোগ্লোবিন ইলেকট্রোফোরেসিস, আর দরকার হলে clinical geneticist-এর পড়া sequencing রিপোর্ট দিয়ে। Cohort-টা বানানো, সংগ্রহ করা নয়: এই প্রজেক্টের জন্য কোনো রোগীর সিকোয়েন্স করা হয়নি।

ClinVar যা জানে এটা শুধু তা-ই জানে — এই reference-এর সঙ্গে মেলে এমন এন্ট্রির মধ্যে ২৭১টা পরিবর্তন বিটা-থ্যালাসেমিয়া ঘটায় আর ৮৩৫টাকে ClinVar ক্ষতিকর নয় বলে। যে পরিবর্তনের কোনো এন্ট্রি নেই, তার রায় নেই বলা হয় — সেটা ক্ষতিকর নয় বলা নয়।

## টিম

Final Year Design Project, United International University.

## কৃতজ্ঞতা

Reference: GRCh38.p14, `NC_000011.10:5,225,464-5,227,071`, NCBI RefSeq থেকে। রায়: [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/)। Background সিকোয়েন্স: [1000 Genomes](https://www.internationalgenome.org/)। টাইপফেস: Archivo আর Red Hat Mono, দুটোই SIL Open Font License-এ। [MIT licence](LICENSE)।
