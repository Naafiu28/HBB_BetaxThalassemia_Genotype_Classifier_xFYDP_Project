Reads the two copies of the HBB gene and says how many carry a change known to cause beta-thalassemia, by writing every change the way a VCF writes it and looking it up in ClinVar.

- Gets 135 of the 135 held-out rows right, where the best model of version 1 managed a macro-F1 of 0.69.
- Needs nothing but Python 3.11. The `.joblib` model files, which only opened under one exact version of scikit-learn, are gone.
- A page where you can paste a sequence and see every change in it, running on your own device.

Unzip it and run `python -m hbb sample.fasta`.
