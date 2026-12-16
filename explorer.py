"""Filters over initial preview data and bounded, cancellable exploration."""
from dataclasses import dataclass
from random import SystemRandom
from typing import Optional

from cage import CENSUS, GROUPS


@dataclass(frozen=True)
class Filters:
    nodes: Optional[int] = None
    group: str = "Any"
    psi: float = 0.
    asphericity: float = 1.
    pairs: Optional[int] = None
    ipr: str = "Any"

    @classmethod
    def parse(cls, nodes, group, psi, asphericity, pairs, ipr):
        try:
            n = None if nodes.strip().lower() == "all" else int(nodes)
            k = None if not pairs.strip() else int(pairs)
            low = float(psi.strip().replace(",", ".") or 0)
            high = float(asphericity.strip().replace(",", ".") or 1)
        except ValueError:
            raise ValueError("Use numbers and a whole pair count.") from None
        if n is not None and n not in CENSUS:
            raise ValueError("Select a supported size.")
        if group != "Any" and group not in (GROUPS if n is None else CENSUS[n]):
            raise ValueError("Group unavailable at this size.")
        if not (0 <= low <= 1 and 0 <= high <= 1):
            raise ValueError("Use values from 0 to 1.")
        if k is not None and not 0 <= k <= 30:
            raise ValueError("Pairs must be between 0 and 30.")
        if k is not None and ipr != "Any" and (k == 0) != (ipr == "Yes"):
            raise ValueError("IPR requires zero pentagon pairs.")
        return cls(n, group, low, high, k, ipr)

    def matches(self, row):
        shape = row["initial"]
        pairs = row["pentagon_pairs"]
        return ((self.group == "Any" or self.group == row["point_group"])
                and (self.pairs is None or self.pairs == pairs)
                and (self.ipr == "Any" or (pairs == 0) == (self.ipr == "Yes"))
                and shape["mesh_sphericity"] >= self.psi
                and shape["asphericity"] <= self.asphericity)

    def previews(self, library):
        sizes = CENSUS if self.nodes is None else [self.nodes]
        return sorted(((n, i, row) for n in sizes for i, row in library.rows(n).items()
                       if self.matches(row)), key=lambda t: -t[2]["initial"]["mesh_sphericity"])

    def available(self, library):
        if self.nodes is None:
            return []
        return [g for g, total in CENSUS[self.nodes].items() if self.group in ("Any", g)
                and len(library.loaded(self.nodes, g)) < total]

    def explore(self, library, limit, stop):
        """Round-robin across groups. Advance once per new graph, including rejects.

        The caller stores a match before requesting the next item. No simulation
        runs here and rejected structures never become session previews.
        """
        streams = [library.unseen(self.nodes, g, stop=stop) for g in self.available(library)]
        # A short search should not always test the highest-order groups first.
        SystemRandom().shuffle(streams)
        for _ in range(limit):
            while streams and not stop.is_set():
                stream = streams.pop(0)
                try:
                    item = next(stream)
                except StopIteration:
                    continue
                streams.append(stream)
                yield item if item and self.matches(item[1]) else None
                break
            else:
                return
