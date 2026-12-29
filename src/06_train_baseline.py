"""Train fixed-hyperparameter baseline Random Forest and RBF SVM classifiers."""

import argparse
import json

import joblib
import matplotlib.pyplot as plt
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import ConfusionMatrixDisplay, classification_report, confusion_matrix
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from config import MODELS_DIR, PROCESSED_DIR, RESULTS_DIR, ensure_directories


META_COLUMNS = {"sample_id", "base_sample_id", "split", "class_label"}
LABEL_ORDER = ["Normal", "Carrier", "Affected"]


def save_confusion_matrix(matrix, output_path) -> None:
    try:
        import seaborn as sns

        plt.figure(figsize=(6, 5))
        sns.heatmap(
            matrix,
            annot=True,
            fmt="d",
            cmap="Blues",
            xticklabels=LABEL_ORDER,
            yticklabels=LABEL_ORDER,
        )
        plt.xlabel("Predicted")
        plt.ylabel("Actual")
    except ImportError:
        fig, ax = plt.subplots(figsize=(6, 5))
        ConfusionMatrixDisplay(matrix, display_labels=LABEL_ORDER).plot(
            cmap="Blues", values_format="d", colorbar=False, ax=ax
        )
    plt.tight_layout()
    plt.savefig(output_path, dpi=180)
    plt.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k", type=int, default=4)
    parser.add_argument(
        "--features",
        choices=["kmer", "allele_pair", "combined"],
        default="kmer",
        help="Use kmer or allele_pair for sequence-only modeling; combined is an ablation only.",
    )
    args = parser.parse_args()
    ensure_directories()

    if args.features == "combined":
        print(
            "WARNING: 'combined' includes mutation-dosage flags derived from label "
            "construction. Report these results only as a leakage/ablation comparison."
        )

    filename = f"features_{args.features}_k{args.k}.csv"
    path = PROCESSED_DIR / filename
    if not path.exists():
        raise FileNotFoundError(
            f"Missing feature file: {path}. Run src/05_extract_features.py --k {args.k} first."
        )

    data = pd.read_csv(path)
    feature_columns = [column for column in data.columns if column not in META_COLUMNS]

    train = data[data["split"] == "train"]
    validation = data[data["split"] == "validation"]
    test = data[data["split"] == "test"]
    if train.empty or validation.empty or test.empty:
        raise RuntimeError("Train, validation and test splits must all be non-empty")

    x_train = train[feature_columns]
    y_train = train["class_label"]
    x_test = test[feature_columns]
    y_test = test["class_label"]

    models = {
        "random_forest": RandomForestClassifier(
            n_estimators=300,
            class_weight="balanced",
            random_state=42,
            n_jobs=-1,
        ),
        "svm_rbf": make_pipeline(
            StandardScaler(),
            SVC(C=2.0, kernel="rbf", class_weight="balanced"),
        ),
    }

    for model_name, model in models.items():
        model.fit(x_train, y_train)
        prediction = model.predict(x_test)
        report = classification_report(
            y_test,
            prediction,
            labels=LABEL_ORDER,
            output_dict=True,
            zero_division=0,
        )
        matrix = confusion_matrix(y_test, prediction, labels=LABEL_ORDER)

        result_stem = f"{model_name}_{args.features}_k{args.k}"
        (RESULTS_DIR / f"{result_stem}_metrics.json").write_text(
            json.dumps(report, indent=2),
            encoding="utf-8",
        )
        joblib.dump(model, MODELS_DIR / f"{result_stem}.joblib")
        save_confusion_matrix(matrix, RESULTS_DIR / f"{result_stem}_confusion_matrix.png")

        print(
            f"{model_name} ({args.features}, k={args.k}): "
            f"test accuracy={report['accuracy']:.4f}, "
            f"macro-F1={report['macro avg']['f1-score']:.4f}"
        )


if __name__ == "__main__":
    main()
