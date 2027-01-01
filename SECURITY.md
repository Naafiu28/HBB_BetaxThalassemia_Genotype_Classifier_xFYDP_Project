# Security and privacy

Please don't open a public issue for a security problem. Use **Security > Advisories > Report a vulnerability** in this repository.

What is good to know:

- **Sequences are read on your own device.** The page loads its code and data from its own address and nothing else, and sends nothing anywhere. A browser test checks that on every change by failing if the page makes a request off its own origin.
- **No patient data is in this repository.** The 900 rows are 1000 Genomes public background sequences with ClinVar variants placed into them.
- **Nothing is unpickled.** Version 1 shipped `.joblib` model files, which run code when they are opened and only worked under one exact version of scikit-learn. They are gone; the reader needs no model at all.
- Please do not paste anyone's real clinical sequence into an issue.

Only the newest version gets fixes.
