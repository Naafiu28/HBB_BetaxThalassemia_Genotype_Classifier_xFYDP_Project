"""Reading FASTA files, the usual way of writing DNA in a text file."""

from __future__ import annotations

from pathlib import Path

LETTERS = set("ACGTN")


def read(text: str) -> list[tuple[str, str]]:
    """Every record in a FASTA text, as (name, sequence)."""
    records: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            records.append((line[1:].strip() or f"sequence {len(records) + 1}", []))
        elif records:
            records[-1][1].append("".join(line.split()).upper())
        else:
            records.append(("sequence 1", ["".join(line.split()).upper()]))
    found = [(name, "".join(parts)) for name, parts in records]
    for name, sequence in found:
        if not sequence:
            raise ValueError(f"{name} has no letters")
        odd = sorted(set(sequence) - LETTERS)
        if odd:
            raise ValueError(f"{name} has letters that are not DNA: {', '.join(odd)}")
    return found


def read_file(path: Path) -> list[tuple[str, str]]:
    return read(path.read_text(encoding="utf-8-sig"))


def two_alleles(records: list[tuple[str, str]]) -> tuple[str, str]:
    """Both copies of the gene. One record means both copies are the same."""
    if len(records) == 1:
        return records[0][1], records[0][1]
    if len(records) == 2:
        return records[0][1], records[1][1]
    raise ValueError(f"Expected one or two sequences, the two copies of the gene; found {len(records)}")
