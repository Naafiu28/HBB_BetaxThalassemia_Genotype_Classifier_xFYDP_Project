"""Find the differences between two DNA sequences.

Myers' algorithm: it walks through the number of differences, so it is fast when there
are few, which is the case for two versions of the same 1,608 bp gene.
"""

from __future__ import annotations

from dataclasses import dataclass

MAX_DIFFERENCES = 400


@dataclass(frozen=True)
class Change:
    """One difference: at "start" in "before" (0-based), "was" becomes "now".

    "start_now" is where it sits in the second sequence, which is not the same place
    once an earlier change has added or taken away letters.
    """

    start: int
    start_now: int
    was: str
    now: str


def changes(before: str, now: str) -> list[Change]:
    """Every difference, left to right. An empty list means the two are the same.

    Letters lost and letters gained in the same place are one change, not two, so that a
    swapped letter comes out as a swap instead of a deletion next to an insertion.
    """
    found, i, j = [], 0, 0
    taken = added = ""
    for what, n in _steps(before, now):
        if what == "=":
            if taken or added:
                found.append(Change(i - len(taken), j - len(added), taken, added))
                taken = added = ""
            i, j = i + n, j + n
        elif what == "-":
            taken, i = taken + before[i:i + n], i + n
        else:
            added, j = added + now[j:j + n], j + n
    if taken or added:
        found.append(Change(i - len(taken), j - len(added), taken, added))
    return found


def _steps(before: str, now: str) -> list[tuple[str, int]]:
    """The shortest way from one sequence to the other, as "=" keep, "-" drop, "+" add."""
    if not before or not now:
        return [(what, n) for what, n in (("-", len(before)), ("+", len(now))) if n]
    return _walk_back(*_path(before, now), before, now)


def _path(before: str, now: str) -> tuple[list[dict[int, int]], int, int]:
    """Walks through the numbers of differences until both sequences meet."""
    n, m = len(before), len(now)
    if not n or not m:
        return [(n, m)]
    furthest = {1: 0}
    history: list[dict[int, int]] = []
    limit = min(MAX_DIFFERENCES, n + m)
    for d in range(limit + 1):
        history.append(dict(furthest))
        for k in range(-d, d + 1, 2):
            down = k == -d or (k != d and furthest.get(k - 1, -1) < furthest.get(k + 1, -1))
            x = furthest.get(k + 1, 0) if down else furthest.get(k - 1, 0) + 1
            y = x - k
            while x < n and y < m and before[x] == now[y]:
                x, y = x + 1, y + 1
            furthest[k] = x
            if x >= n and y >= m:
                return history, k, d
    raise ValueError(f"These two sequences differ in more than {MAX_DIFFERENCES} places; they are probably not the same gene")


def _walk_back(history: list[dict[int, int]], k: int, d: int, before: str, now: str) -> list[tuple[str, int]]:
    steps: list[tuple[str, int]] = []
    x = len(before)
    for step in range(d, 0, -1):
        was = history[step]
        down = k == -step or (k != step and was.get(k - 1, -1) < was.get(k + 1, -1))
        came_from = k + 1 if down else k - 1
        start_x = was.get(came_from, 0)
        middle_x = start_x if down else start_x + 1
        if x > middle_x:
            steps.append(("=", x - middle_x))
        steps.append(("+", 1) if down else ("-", 1))
        x, k = start_x, came_from
    if x:
        steps.append(("=", x))
    steps.reverse()
    return _join(steps)


def _join(steps: list[tuple[str, int]]) -> list[tuple[str, int]]:
    """Puts neighbouring steps of the same sort together."""
    out: list[tuple[str, int]] = []
    for what, n in steps:
        if out and out[-1][0] == what:
            out[-1] = (what, out[-1][1] + n)
        else:
            out.append((what, n))
    return out
