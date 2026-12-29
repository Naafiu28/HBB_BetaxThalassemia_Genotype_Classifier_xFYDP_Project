"""Predict the HBB genotype proxy class from a two-allele FASTA file."""

import argparse
import itertools
from pathlib import Path

import joblib
import pandas as pd

from config import HBB_END, HBB_START, MODELS_DIR


EXPECTED_LENGTH = HBB_END - HBB_START + 1  # 1,608 bp
LABEL_ORDER = ["Normal", "Carrier", "Affected"]
SUPPORTED_REPRESENTATIONS = {"kmer", "allele_pair"}


def read_fasta_records(path: Path, allow_length_mismatch: bool = False) -> list[tuple[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {path}")

    records: list[tuple[str, str]] = []
    header = None
    chunks: list[str] = []

    with path.open(encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].strip()
                chunks = []
                if not header:
                    raise ValueError(f"Empty FASTA header at line {line_number}")
            else:
                if header is None:
                    raise ValueError("FASTA sequence data must follow a >header line")
                chunks.append("".join(line.split()))

    if header is not None:
        records.append((header, "".join(chunks).upper()))
    if len(records) != 2:
        raise ValueError(f"Expected exactly 2 FASTA records (two alleles); found {len(records)}")

    for name, sequence in records:
        if not sequence:
            raise ValueError(f"FASTA record {name!r} has no sequence")
        invalid = set(sequence) - set("ACGTN")
        if invalid:
            raise ValueError(f"FASTA record {name!r} has invalid symbols: {sorted(invalid)}")
        if not allow_length_mismatch and len(sequence) != EXPECTED_LENGTH:
            raise ValueError(
                f"FASTA record {name!r} is {len(sequence)} bp; expected the "
                f"{EXPECTED_LENGTH} bp GRCh38 HBB interval (NC_000011.10:{HBB_START}-{HBB_END}). "
                "Use --allow-indels if your reconstructed allele contains insertions or deletions."
            )
    return records


def normalized_kmer_frequencies(sequence: str, k: int) -> dict[str, float]:
    windows = [
        sequence[index : index + k]
        for index in range(max(0, len(sequence) - k + 1))
        if set(sequence[index : index + k]) <= set("ACGT")
    ]
    denominator = len(windows) or 1
    counts = {"".join(parts): 0 for parts in itertools.product("ACGT", repeat=k)}
    for window in windows:
        counts[window] += 1
    return {kmer: count / denominator for kmer, count in counts.items()}


def build_feature_row(
    allele1: str,
    allele2: str,
    representation: str,
    k: int,
) -> dict[str, float]:
    freq1 = normalized_kmer_frequencies(allele1, k)
    freq2 = normalized_kmer_frequencies(allele2, k)
    if representation == "kmer":
        return {f"KMER_{name}": (freq1[name] + freq2[name]) / 2 for name in freq1}
    if representation == "allele_pair":
        features: dict[str, float] = {}
        for name in freq1:
            features[f"PAIR_MIN_{name}"] = min(freq1[name], freq2[name])
            features[f"PAIR_MAX_{name}"] = max(freq1[name], freq2[name])
        return features
    raise ValueError(
        f"Unsupported representation {representation!r}; expected one of {sorted(SUPPORTED_REPRESENTATIONS)}"
    )


def load_model_bundle(model_path: Path) -> dict:
    if not model_path.exists():
        raise FileNotFoundError(
            f"Model bundle not found: {model_path}. Run "
            "python src/08_compare_models.py --features allele_pair --k 4 first."
        )
    try:
        bundle = joblib.load(model_path)
    except Exception as exc:
        raise RuntimeError(
            f"Could not deserialize model bundle {model_path} (possibly saved with a different "
            "scikit-learn version). Retrain it in this environment with: "
            "python src/08_compare_models.py --features allele_pair --k 4"
        ) from exc

    required_keys = {"estimator", "feature_columns", "representation", "k"}
    if not isinstance(bundle, dict) or not required_keys <= bundle.keys():
        raise ValueError("Expected a model bundle dictionary created by src/08_compare_models.py")
    if bundle["representation"] not in SUPPORTED_REPRESENTATIONS:
        raise ValueError(
            f"Unsupported model representation {bundle['representation']!r}; "
            f"expected one of {sorted(SUPPORTED_REPRESENTATIONS)}"
        )
    return bundle


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Predict a project class from a two-allele HBB FASTA file."
    )
    parser.add_argument("fasta", type=Path, help="FASTA file containing exactly two HBB allele records")
    parser.add_argument(
        "--model",
        type=Path,
        default=MODELS_DIR / "best_allele_pair_k4.joblib",
        help="Model bundle created by src/08_compare_models.py (supports kmer and allele_pair)",
    )
    parser.add_argument(
        "--allow-indels",
        action="store_true",
        help="Allow allele lengths other than 1,608 bp (for sequences with indels).",
    )
    args = parser.parse_args()

    bundle = load_model_bundle(args.model)
    representation = str(bundle["representation"])
    k = int(bundle["k"])
    alleles = read_fasta_records(args.fasta, allow_length_mismatch=args.allow_indels)
    all_features = build_feature_row(alleles[0][1], alleles[1][1], representation, k)

    feature_columns = bundle["feature_columns"]
    missing = [column for column in feature_columns if column not in all_features]
    if missing:
        raise ValueError(f"Model expects unsupported feature columns, for example: {missing[:3]}")

    features_df = pd.DataFrame(
        [[all_features[name] for name in feature_columns]],
        columns=feature_columns,
    )
    estimator = bundle["estimator"]
    prediction = estimator.predict(features_df)[0]

    print(f"Model: {args.model.name} ({representation}, k={k})")
    print(f"Allele 1: {alleles[0][0]} ({len(alleles[0][1])} bp)")
    print(f"Allele 2: {alleles[1][0]} ({len(alleles[1][1])} bp)")
    print(f"Predicted project class: {prediction}")

    if hasattr(estimator, "predict_proba"):
        probabilities = estimator.predict_proba(features_df)[0]
        class_probs = dict(zip(estimator.classes_, probabilities))
        ordered = ", ".join(
            f"{label}: {class_probs[label]:.1%}"
            for label in LABEL_ORDER
            if label in class_probs
        )
        print(f"Class probabilities: {ordered}")

    print(
        "Note: Educational prediction for simulated genotype proxy classes only, "
        "not a clinical diagnosis."
    )


if __name__ == "__main__":
    main()
