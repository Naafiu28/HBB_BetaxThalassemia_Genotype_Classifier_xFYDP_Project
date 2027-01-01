"""One way of writing a change, so that two people mean the same thing.

A letter added to a row of the same letter can be written in several places: AAAA becomes
AAAAA by adding an A after the first one or after the fourth. Everybody who writes a VCF
file agrees to slide such a change as far left as it will go and to keep no more letters
than needed. ClinVar is written that way, so a change read off a sequence has to be
written that way too before the two can be compared. Getting this wrong is the reason a
real variant can be missed.
"""

from __future__ import annotations

from dataclasses import dataclass

from hbb.diff import changes


def _shared_start(a: str, b: str) -> int:
    shared = 0
    while shared < min(len(a), len(b)) and a[shared] == b[shared]:
        shared += 1
    return shared


def _shared_end(a: str, b: str) -> int:
    return _shared_start(a[::-1], b[::-1])


@dataclass(frozen=True)
class Variant:
    """A change against the reference genome. "at" is 1-based, the way a VCF counts."""

    at: int
    was: str
    now: str

    def __str__(self) -> str:
        return f"{self.at}:{self.was}>{self.now}"

    @property
    def kind(self) -> str:
        if len(self.was) == len(self.now):
            return "swap" if len(self.was) == 1 else "swap of several letters"
        return "insertion" if len(self.now) > len(self.was) else "deletion"

    @property
    def size(self) -> int:
        """How many letters were added (above zero) or lost (below zero)."""
        return len(self.now) - len(self.was)


class Reference:
    """The piece of the genome this project works on, and where it begins."""

    def __init__(self, letters: str, start: int) -> None:
        self.letters, self.start = letters.upper(), start

    @property
    def end(self) -> int:
        return self.start + len(self.letters) - 1

    def at(self, position: int) -> str:
        """The letter at a 1-based position."""
        return self.letters[position - self.start]

    def normalised(self, at: int, was: str, now: str) -> Variant:
        """Writes one change the way a VCF file would."""
        was, now = was.upper(), now.upper()
        # Letters both sides share, at either end, say nothing
        while was and now and was[-1] == now[-1]:
            was, now = was[:-1], now[:-1]
        while was and now and was[0] == now[0]:
            at, was, now = at + 1, was[1:], now[1:]
        if was and now:
            return Variant(at, was, now)  # a swap: no room to slide

        # Added or lost letters slide as far left as the genome lets them
        letters = was or now
        while at > self.start + 1 and letters and self.at(at - 1) == letters[-1]:
            at, letters = at - 1, letters[-1] + letters[:-1]
        if was:
            was = letters
        else:
            now = letters
        # A VCF keeps one letter in front of what was added or lost
        anchor = self.at(at - 1)
        return Variant(at - 1, anchor + was, anchor + now)

    def variants_of(self, sequence: str, join_within: int = 12) -> list[Variant]:
        """Every change between this reference and a sequence, each written the agreed way.

        A shortest list of edits is not unique. In a row of the same letter, a lost letter
        and a gained one can end up a few places apart when they are really one swap, so
        changes closer together than "join_within" letters are read again as one piece,
        straight off both sequences. The piece is then split as far as it safely can be,
        which keeps two real changes that sit close together apart.
        """
        sequence = sequence.upper()
        pieces: list[list[int]] = []
        for change in changes(self.letters, sequence):
            here = [change.start, change.start + len(change.was), change.start_now, change.start_now + len(change.now)]
            if pieces and here[0] - pieces[-1][1] <= join_within:
                pieces[-1] = [pieces[-1][0], here[1], pieces[-1][2], here[3]]
            else:
                pieces.append(here)
        return [one for first, last, first_now, last_now in pieces
                for one in self._read(self.start + first, self.letters[first:last], sequence[first_now:last_now])]

    def _read(self, at: int, was: str, now: str) -> list[Variant]:
        """Splits one piece of the difference into as many changes as it safely holds."""
        if len(was) == len(now):
            # Nothing added or lost: each letter that differs is its own change
            return [self.normalised(at + i, a, b) for i, (a, b) in enumerate(zip(was, now, strict=True)) if a != b]
        # A letter swapped at either edge of the piece, with the rest lining up behind it,
        # is its own change too. What is left in the middle is what was added or lost.
        found = []
        while len(was) > 1 and len(now) > 1 and was[0] != now[0] and _shared_start(was[1:], now[1:]) >= 3:
            found.append(self.normalised(at, was[0], now[0]))
            at, was, now = at + 1, was[1:], now[1:]
        while len(was) > 1 and len(now) > 1 and was[-1] != now[-1] and _shared_end(was[:-1], now[:-1]) >= 3:
            found.append(self.normalised(at + len(was) - 1, was[-1], now[-1]))
            was, now = was[:-1], now[:-1]
        found.append(self.normalised(at, was, now))
        return sorted(found, key=lambda one: (one.at, one.was, one.now))

    def merged(self, variants: list[Variant]) -> Variant:
        """Several changes close together, written as one. ClinVar records some pairs of
        neighbouring swaps as a single entry, so both forms have to be tried."""
        first = min(one.at for one in variants)
        last = max(one.at + len(one.was) for one in variants)
        was = self.letters[first - self.start:last - self.start]
        now = was
        for one in sorted(variants, key=lambda one: one.at, reverse=True):
            cut = one.at - first
            now = now[:cut] + one.now + now[cut + len(one.was):]
        return self.normalised(first, was, now)

    def with_variants(self, variants: list[Variant]) -> str:
        """The sequence you get by making these changes. They must not overlap."""
        letters = self.letters
        for variant in sorted(variants, key=lambda one: one.at, reverse=True):
            cut = variant.at - self.start
            if letters[cut:cut + len(variant.was)] != variant.was:
                raise ValueError(f"{variant} does not match the reference, which has {letters[cut:cut + len(variant.was)]!r} there")
            letters = letters[:cut] + variant.now + letters[cut + len(variant.was):]
        return letters
