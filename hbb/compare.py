"""Is machine learning the right tool for this?

The question is how many of the two copies of HBB carry a change known to cause
beta-thalassemia. Reading the changes and looking them up answers it outright. This
measures that against the models the project used to rely on, which see only how often
each four-letter word appears, and so cannot see where a change is or what it does.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LABELS = ["Normal", "Carrier", "Affected"]


def confusion(truth: list[str], guess: list[str]) -> list[list[int]]:
    table = [[0] * len(LABELS) for _ in LABELS]
    for was, said in zip(truth, guess, strict=True):
        table[LABELS.index(was)][LABELS.index(said)] += 1
    return table


def macro_f1(table: list[list[int]]) -> float:
    scores = []
    for i in range(len(LABELS)):
        found, said, right = sum(table[i]), sum(row[i] for row in table), table[i][i]
        precision = right / said if said else 0.0
        recall = right / found if found else 0.0
        scores.append(2 * precision * recall / (precision + recall) if precision + recall else 0.0)
    return sum(scores) / len(scores)


def score(truth: list[str], guess: list[str]) -> dict:
    table = confusion(truth, guess)
    return {"rows": len(truth), "right": sum(table[i][i] for i in range(len(LABELS))),
            "accuracy": round(sum(table[i][i] for i in range(len(LABELS))) / len(truth), 4),
            "macro_f1": round(macro_f1(table), 4), "confusion": table}


def read_dataset(path: Path | None = None) -> list[dict]:
    import csv
    with open(path or ROOT / "data" / "processed" / "hbb_three_class_genotypes.csv", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def by_lookup(rows: list[dict]) -> list[str]:
    from hbb.call import call
    from hbb.clinvar import ClinVar
    from hbb.reference import load

    reference = load()
    clinvar = ClinVar.read(reference=reference)
    return [call(reference, clinvar, row["allele1_sequence"], row["allele2_sequence"]).label for row in rows]


def by_models(rows: list[dict], tell: Callable[[str], None] = print) -> dict:
    """The models the project used before, on the four-letter-word counts it used before."""
    import pandas as pd
    from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    features = pd.read_csv(ROOT / "data" / "processed" / "features_allele_pair_k4.csv")
    columns = [name for name in features.columns if name.startswith(("PAIR_MIN_", "PAIR_MAX_"))]
    order = {row["sample_id"]: i for i, row in enumerate(rows)}
    features = features.sort_values("sample_id", key=lambda column: column.map(order))
    x, y, split = features[columns].to_numpy(float), features["class_label"].to_numpy(), features["split"].to_numpy()
    train, check, test = (split == "train"), (split == "validation"), (split == "test")

    kinds = {"Logistic regression": lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000, class_weight="balanced", random_state=42)),
             "Nearest neighbours": lambda: make_pipeline(StandardScaler(), KNeighborsClassifier(n_neighbors=5)),
             "Random forest": lambda: RandomForestClassifier(300, class_weight="balanced", random_state=42, n_jobs=-1),
             "Extra trees": lambda: ExtraTreesClassifier(300, class_weight="balanced", random_state=42, n_jobs=-1),
             "SVM": lambda: make_pipeline(StandardScaler(), SVC(C=2.0, class_weight="balanced"))}
    found = {}
    for name, make in kinds.items():
        model = make().fit(x[train], y[train])
        chosen = score(list(y[check]), list(model.predict(x[check])))
        model = make().fit(x[train | check], y[train | check])
        found[name] = {"validation": chosen, "test": score(list(y[test]), list(model.predict(x[test])))}
        tell(f"{name}: validation macro-F1 {chosen['macro_f1']}, test {found[name]['test']['macro_f1']}")
    return found


def run(tell: Callable[[str], None] = print) -> dict:
    rows = read_dataset()
    truth = [row["class_label"] for row in rows]
    test = [i for i, row in enumerate(rows) if row["split"] == "test"]
    guess = by_lookup(rows)
    report = {"what": "The same 900 rows, read two ways. The lookup needs no training, so it is shown on every row and on the test rows alone.",
              "lookup": {"all_rows": score(truth, guess), "test_rows": score([truth[i] for i in test], [guess[i] for i in test])},
              "models": by_models(rows, tell)}
    tell(f"Lookup: {report['lookup']['all_rows']['right']} of {len(rows)} rows right, macro-F1 {report['lookup']['all_rows']['macro_f1']}")
    return report
