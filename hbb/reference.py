"""The piece of the genome this project works on."""

from __future__ import annotations

from pathlib import Path

from hbb.fasta import read
from hbb.variants import Reference

ROOT = Path(__file__).resolve().parent.parent
# GRCh38.p14, chromosome 11, the HBB gene with a little either side. 1-based and inclusive.
START, END = 5_225_464, 5_227_071
LENGTH = END - START + 1
PATH = ROOT / "data" / "raw" / "hbb_reference_grch38_plus.fasta"


def load(path: Path | None = None) -> Reference:
    records = read((path or PATH).read_text(encoding="utf-8"))
    if len(records) != 1:
        raise ValueError(f"Expected one sequence in {path or PATH}")
    letters = records[0][1]
    if len(letters) != LENGTH:
        raise ValueError(f"The reference should be {LENGTH} letters long, but it is {len(letters)}")
    return Reference(letters, START)
