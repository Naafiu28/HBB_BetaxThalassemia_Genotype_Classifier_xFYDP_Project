"""What ClinVar says about the changes found in a sequence."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from hbb.variants import Variant

ROOT = Path(__file__).resolve().parent.parent
TABLES = {"pathogenic": ROOT / "data" / "interim" / "hbb_beta_thal_pathogenic_clinvar.csv",
          "benign": ROOT / "data" / "interim" / "hbb_benign_clinvar.csv"}


def fits(variant: Variant, reference) -> bool:
    """Does the reference really have those letters in that place?"""
    cut = variant.at - reference.start
    return cut >= 1 and reference.letters[cut:cut + len(variant.was)] == variant.was


@dataclass(frozen=True)
class Known:
    """One row of ClinVar."""

    variant: Variant
    verdict: str      # "pathogenic" (beta-thalassemia) or "benign"
    name: str         # such as NM_000518.5(HBB):c.20A>T (p.Glu7Val)
    variation_id: str
    review: str       # how well supported the verdict is, in ClinVar's words

    @property
    def short_name(self) -> str:
        """The part people say out loud, such as c.20A>T (p.Glu7Val)."""
        return self.name.split("):", 1)[1].strip() if "):" in self.name else self.name

    @property
    def stars(self) -> int:
        """ClinVar's confidence, 0 to 4 stars."""
        review = self.review.lower()
        if "practice guideline" in review:
            return 4
        if "reviewed by expert panel" in review:
            return 3
        if "criteria provided" in review and "multiple submitters" in review and "conflicting" not in review:
            return 2
        if "criteria provided" in review:
            return 1
        return 0


class ClinVar:
    """Every HBB variant ClinVar has a verdict on, to look up by change."""

    def __init__(self, rows: list[Known]) -> None:
        self.rows = rows
        self.by_variant = {row.variant: row for row in rows}

    @classmethod
    def read(cls, tables: dict[str, Path] | None = None, reference=None) -> ClinVar:
        """Every HBB verdict in the tables. With a reference, only the ones that fit it:
        a handful of ClinVar entries run past the end of the piece this project reads, or
        do not match it, and those can never be found in a sequence."""
        rows = []
        for verdict, path in (tables or TABLES).items():
            with open(path, encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle):
                    rows.append(Known(Variant(int(row["position"]), row["reference"].upper(), row["alternate"].upper()),
                                      verdict, row["name"], row["variation_id"], row["review_status"]))
        return cls(rows if reference is None else [one for one in rows if fits(one.variant, reference)])

    def get(self, variant: Variant) -> Known | None:
        return self.by_variant.get(variant)

    def look_up(self, reference, variants: list[Variant], join: int = 6) -> list[Known]:
        """What ClinVar says about these changes.

        Some of its entries cover two or three neighbouring letters at once, so runs of
        changes that sit close together are also tried as one.
        """
        found, used, i = [], set(), 0
        while i < len(variants):
            for size in (3, 2):
                run = variants[i:i + size]
                if len(run) == size and run[-1].at - run[0].at <= join:
                    known = self.get(reference.merged(run))
                    if known:
                        found.append(known)
                        used.update(range(i, i + size))
                        i += size
                        break
            else:
                known = self.get(variants[i])
                if known:
                    found.append(known)
                    used.add(i)
                i += 1
        return found

    @property
    def pathogenic(self) -> list[Known]:
        return [row for row in self.rows if row.verdict == "pathogenic"]
