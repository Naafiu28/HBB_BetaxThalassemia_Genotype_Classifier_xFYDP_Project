"""python -m hbb SEQUENCES.fasta   reads two copies of HBB and says what they carry."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from hbb import fasta
from hbb.call import call
from hbb.clinvar import ClinVar
from hbb.reference import LENGTH, load

STARS = "\u2605"


def report(result, names: tuple[str, str], long: bool) -> str:
    lines = [f"{result.label}: {result.note}."]
    for name, allele in zip(names, result.alleles, strict=True):
        if allele.broken:
            for known in allele.broken:
                stars = STARS * known.stars
                lines.append(f"  {name}: {known.short_name}  {known.variant}  ClinVar {known.variation_id} {stars}")
        else:
            lines.append(f"  {name}: nothing known to cause beta-thalassemia")
        if long:
            for known in allele.known:
                if known.verdict == "benign":
                    lines.append(f"    harmless: {known.short_name}  {known.variant}")
            for change in allele.unknown:
                lines.append(f"    no verdict in ClinVar: {change}")
    lines.append("This is not a diagnosis. It reports what ClinVar says about the changes in the text you gave it.")
    return "\n".join(lines)


def as_json(result, names: tuple[str, str]) -> dict:
    return {"label": result.label, "note": result.note, "broken_copies": result.broken_copies,
            "alleles": [{"name": name,
                         "changes": [str(change) for change in allele.changes],
                         "known": [{"variant": str(known.variant), "name": known.name, "short_name": known.short_name,
                                    "verdict": known.verdict, "variation_id": known.variation_id, "stars": known.stars}
                                   for known in allele.known],
                         "no_verdict": [str(change) for change in allele.unknown]}
                        for name, allele in zip(names, result.alleles, strict=True)]}


def compare(arguments: list[str]) -> int:
    """Measures reading-and-looking-up against the models this project used to rely on."""
    from hbb.compare import ROOT, run
    parser = argparse.ArgumentParser(prog="python -m hbb compare", description=compare.__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "report.json")
    options = parser.parse_args(arguments)
    report = run()
    options.out.parent.mkdir(parents=True, exist_ok=True)
    options.out.write_text(json.dumps(report, indent=1), encoding="utf-8")
    print(f"Written to {options.out}")
    return 0


def main(arguments: list[str] | None = None) -> int:
    arguments = sys.argv[1:] if arguments is None else arguments
    if arguments and arguments[0] == "compare":
        return compare(arguments[1:])
    parser = argparse.ArgumentParser(prog="python -m hbb", description=__doc__, epilog="python -m hbb compare measures this against the models the project used before.")
    parser.add_argument("fasta", type=Path, nargs="?", help="a FASTA file with one or two HBB sequences; leave it out to read from the keyboard")
    parser.add_argument("--json", action="store_true", help="print the whole answer as JSON")
    parser.add_argument("--all", action="store_true", help="also list harmless changes and changes ClinVar has no verdict on")
    options = parser.parse_args(arguments)

    try:
        records = fasta.read_file(options.fasta) if options.fasta else fasta.read(sys.stdin.read())
        first, second = fasta.two_alleles(records)
    except (OSError, ValueError) as problem:
        parser.error(str(problem))

    reference = load()
    for name, sequence in ((records[0][0], first), (records[-1][0], second)):
        if abs(len(sequence) - LENGTH) > 300:
            parser.error(f"{name} is {len(sequence):,} letters; the HBB piece this reads is {LENGTH:,}. "
                         "Give the gene on its own, from chromosome 11 at 5,225,464 to 5,227,071 of GRCh38.")

    result = call(reference, ClinVar.read(reference=reference), first, second)
    names = (records[0][0], records[-1][0] if len(records) > 1 else records[0][0] + " (same copy again)")
    print(json.dumps(as_json(result, names), indent=2) if options.json else report(result, names, options.all))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
