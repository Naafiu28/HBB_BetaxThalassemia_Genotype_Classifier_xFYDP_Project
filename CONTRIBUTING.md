# Contributing to HBB Beta-Thalassemia FYDP

Contributions that improve bioinformatics validation, feature representations, model benchmarking, documentation (English or Bangla), or automated tests are welcome!

## Development Workflow

1. Fork this repository and create a feature branch:
   ```bash
   git checkout -b feat/your-change
   ```
2. Install dependencies:
   ```bash
   pip install -r requirements-ml.txt
   ```
3. Run the verification suite before opening a PR:
   ```bash
   python src/07_inspect_dataset.py
   pytest tests -v
   ```

## Research Integrity Rules

- **Never mix samples or pathogenic variants across train / validation / test splits.**
- **Always report validation-selected metrics cleanly** — never tune hyperparameters directly on the test set.
- **Label mutation-dosage flags (`features_combined_k4.csv`) as ablation only**, because they overlap with the proxy label construction rule.
- **Clearly state that labels are genotype proxies**, not clinical patient diagnoses.
