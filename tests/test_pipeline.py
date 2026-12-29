"""Automated verification tests for the HBB Beta-Thalassemia ML pipeline."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

import config  # noqa: E402


def load_module(filename: str, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, SRC / filename)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


extract_mod = load_module("05_extract_features.py", "extract_features")
predict_mod = load_module("09_predict_fasta.py", "predict_fasta")


def test_config_coordinates():
    assert config.ASSEMBLY == "GRCh38"
    assert config.CHROMOSOME == "11"
    assert config.HBB_END - config.HBB_START + 1 == 1608


def test_reference_fasta_valid():
    ref_path = config.RAW_DIR / "hbb_reference_grch38_plus.fasta"
    header, seq = config.read_single_fasta(ref_path)
    assert header
    assert len(seq) == 1608
    assert "N" not in seq


def test_dataset_balanced_and_leak_free():
    df = pd.read_csv(config.PROCESSED_DIR / "hbb_three_class_genotypes.csv").fillna("")
    assert len(df) == 900
    assert df["sample_id"].nunique() == 900
    assert df["class_label"].value_counts().to_dict() == {
        "Normal": 300,
        "Carrier": 300,
        "Affected": 300,
    }
    assert df["split"].value_counts().to_dict() == {
        "train": 630,
        "validation": 135,
        "test": 135,
    }
    # No base sample crosses splits
    assert (df.groupby("base_sample_id")["split"].nunique() > 1).sum() == 0
    # No pathogenic variant crosses splits
    variant_splits: dict[str, set[str]] = {}
    for row in df.itertuples(index=False):
        for var in (row.pathogenic_variant_1, row.pathogenic_variant_2):
            if var:
                variant_splits.setdefault(var, set()).add(row.split)
    assert sum(len(splits) > 1 for splits in variant_splits.values()) == 0


def test_feature_tables_shapes_and_finite():
    kmer_df = pd.read_csv(config.PROCESSED_DIR / "features_kmer_k4.csv")
    pair_df = pd.read_csv(config.PROCESSED_DIR / "features_allele_pair_k4.csv")
    assert kmer_df.shape == (900, 260)  # 4 meta + 256 4-mers
    assert pair_df.shape == (900, 516)  # 4 meta + 512 min/max 4-mers
    assert not kmer_df.isna().any().any()
    assert not pair_df.isna().any().any()


def test_kmer_and_allele_pair_math():
    seq_a = "ACGTACGTACGT"
    seq_b = "TTTTTTTTTTTT"
    feats_kmer = predict_mod.build_feature_row(seq_a, seq_b, "kmer", k=4)
    feats_pair = predict_mod.build_feature_row(seq_a, seq_b, "allele_pair", k=4)
    assert len(feats_kmer) == 256
    assert len(feats_pair) == 512
    assert abs(sum(feats_kmer.values()) - 1.0) < 1e-9
    # Order invariance of min/max allele-pair representation
    feats_pair_rev = predict_mod.build_feature_row(seq_b, seq_a, "allele_pair", k=4)
    assert feats_pair == feats_pair_rev


def test_extract_vocabulary_size():
    assert len(extract_mod.all_kmers(4)) == 256
    assert extract_mod.safe_column_name("5226774:G>A") == "MF_5226774_G_A"


def test_sample_fasta_validation():
    records = predict_mod.read_fasta_records(ROOT / "sample.fasta")
    assert len(records) == 2
    assert len(records[0][1]) == 1608
    assert len(records[1][1]) == 1608


@pytest.mark.parametrize("model_name", ["best_kmer_k4.joblib", "best_allele_pair_k4.joblib"])
def test_predict_fasta_cli_end_to_end(model_name: str):
    result = subprocess.run(
        [
            sys.executable,
            str(SRC / "09_predict_fasta.py"),
            str(ROOT / "sample.fasta"),
            "--model",
            str(config.MODELS_DIR / model_name),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "Predicted project class:" in result.stdout
    assert "Class probabilities:" in result.stdout
    assert "not a clinical diagnosis" in result.stdout


def test_saved_comparison_metrics_consistent():
    for rep in ("kmer", "allele_pair"):
        metrics = json.loads(
            (config.RESULTS_DIR / f"comparison_{rep}_k4_test.json").read_text(encoding="utf-8")
        )
        assert metrics["label_order"] == ["Normal", "Carrier", "Affected"]
        assert metrics["split_rows"] == {"train": 630, "validation": 135, "test": 135}
        assert 0.0 <= metrics["test_report"]["macro avg"]["f1-score"] <= 1.0
        assert sum(sum(row) for row in metrics["test_confusion_matrix"]) == 135
