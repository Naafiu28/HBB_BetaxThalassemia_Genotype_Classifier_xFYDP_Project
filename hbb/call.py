"""From two copies of the gene to a genotype.

Everyone has two copies of HBB, one from each parent. Beta-thalassemia depends on how
many of them carry a change that breaks the gene:

    none     Normal
    one      Carrier     usually healthy, can pass it on
    both     Affected    beta-thalassemia

So the question is not one for a guess. Read the changes off each copy, write them the
way ClinVar writes them, and look them up.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from hbb.clinvar import ClinVar, Known
from hbb.variants import Reference, Variant

LABELS = ["Normal", "Carrier", "Affected"]


@dataclass
class Allele:
    """One copy of the gene, and what was found in it."""

    changes: list[Variant] = field(default_factory=list)
    known: list[Known] = field(default_factory=list)

    @property
    def broken(self) -> list[Known]:
        return [one for one in self.known if one.verdict == "pathogenic"]

    @property
    def unknown(self) -> list[Variant]:
        """Changes ClinVar has no verdict on. A known entry can cover more than one."""
        spoken_for = set()
        for one in self.known:
            spoken_for.update(range(one.variant.at, one.variant.at + len(one.variant.was)))
        return [change for change in self.changes if change.at not in spoken_for]


@dataclass
class Call:
    """What was found in both copies, and what it means."""

    alleles: list[Allele]
    label: str
    note: str

    @property
    def broken_copies(self) -> int:
        return sum(1 for allele in self.alleles if allele.broken)

    @property
    def variants(self) -> list[Known]:
        return [one for allele in self.alleles for one in allele.broken]

    def summary(self) -> str:
        if not self.variants:
            return self.note
        names = ", ".join(sorted({one.short_name for one in self.variants}))
        return f"{self.note} ({names})"


def call(reference: Reference, clinvar: ClinVar, first: str, second: str) -> Call:
    """Reads both copies of the gene and says what they add up to."""
    alleles = []
    for sequence in (first, second):
        changes = reference.variants_of(sequence)
        alleles.append(Allele(changes, clinvar.look_up(reference, changes)))

    broken = sum(1 for allele in alleles if allele.broken)
    unknown = sum(len(allele.unknown) for allele in alleles)
    label = LABELS[broken]
    if broken == 0:
        note = "No change known to cause beta-thalassemia" + (f", but {unknown} change{'s' if unknown > 1 else ''} ClinVar has no verdict on" if unknown else "")
    elif broken == 1:
        note = "One copy carries a change known to cause beta-thalassemia; the other looks healthy"
    else:
        note = "Both copies carry a change known to cause beta-thalassemia"
    return Call(alleles, label, note)
