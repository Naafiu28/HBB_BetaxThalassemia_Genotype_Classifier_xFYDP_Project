# কোন ফাইল কী করে

## পড়ার কোড (`hbb/`)

| ফাইল | কাজ |
| --- | --- |
| `diff.py` | দুটো সিকোয়েন্সের পার্থক্য বের করে (Myers-এর অ্যালগরিদম)। একই জায়গায় অক্ষর হারানো আর যোগ হওয়া একসঙ্গে ধরে |
| `variants.py` | পার্থক্যগুলো VCF-এর নিয়মে লেখে: দুই পাশের একই অক্ষর বাদ, তারপর যতটা পারা যায় বাঁয়ে সরানো |
| `clinvar.py` | ClinVar-এর টেবিল পড়ে আর পরিবর্তন খুঁজে দেখে। Reference-এর সঙ্গে যেগুলো মেলে না সেগুলো বাদ দেয় |
| `call.py` | নষ্ট কপি গুনে Normal / Carrier / Affected বলে |
| `fasta.py` | FASTA ফাইল পড়ে |
| `reference.py` | GRCh38-এর HBB অঞ্চলটা লোড করে আর দৈর্ঘ্য মিলিয়ে দেখে |
| `compare.py` | পড়ার পদ্ধতি আর পুরোনো ML model-গুলো একই cohort-এ মেপে তুলনা করে |
| `__main__.py` | কমান্ড লাইন |

## পেজ (`web/js/`)

`variants.js` আর `call.js` একই নামের Python ফাইলের হুবহু অনুবাদ। `tests/same.test.mjs` ৩০০টা row দুই দিকে চালিয়ে মিলিয়ে দেখে, তাই একটা বদলালে অন্যটাও বদলাতে হয়।

`app.js` পেজের কাজ করে: যা পেস্ট করা হয় তা পড়ে, জিনের সব অক্ষর এঁকে দেয়, পরিবর্তনগুলো রঙ করে।

## Cohort বানানোর কোড (`pipeline/`)

| ফাইল | কাজ |
| --- | --- |
| `01_download_reference.py` | NCBI থেকে ১,৬০৮ bp HBB reference নামায় |
| `02_download_and_filter_clinvar.py` | ClinVar থেকে HBB-র pathogenic আর benign variant আলাদা করে |
| `03_subset_1000g.py` | 1000 Genomes-এর chr11 VCF থেকে HBB অংশটুকু কাটে |
| `04_build_balanced_dataset.py` | ৩০০টা করে Normal / Carrier / Affected row বানায় |
| `05_extract_features.py` | 4-mer আর allele-pair feature ফাইল লেখে (তুলনার জন্য) |
| `07_inspect_dataset.py` | গুনতি আর leakage মিলিয়ে দেখে |

এই স্ক্রিপ্টগুলো চালাতে `pip install -r requirements.txt` লাগে। শুধু সিকোয়েন্স পড়তে কিছুই লাগে না।

## টেস্ট (`tests/`)

| ফাইল | কাজ |
| --- | --- |
| `test_hbb.py` | পড়ার কোড, কমান্ড লাইন, আর README-র সব সংখ্যা আবার মেপে দেখে |
| `same.test.mjs` | পেজ আর Python একই উত্তর দেয় কি না দেখে |
| `browser.py` | আসল ব্রাউজারে পেজটা ক্লিক করে দেখে, ডেস্কটপ আর ফোন দুই মাপে |
