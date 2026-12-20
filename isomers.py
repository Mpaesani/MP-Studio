"""On-demand fullerene generation. No LAMMPS or external generator required."""
from functools import lru_cache
import json
from pathlib import Path
from random import Random
from secrets import randbits
from tempfile import NamedTemporaryFile

import numpy as np

from cage import CATALOG, CENSUS, PREVIEWS, build, from_spiral
from properties import properties
from spiral import canonical, triangulate


@lru_cache(maxsize=24)
def candidate(n, variant):
    cage = build(n, variant)
    props = properties(cage)
    if props["point_group"] != PREVIEWS[n][variant]["point_group"]:
        raise ValueError("Symmetry mismatch. Check the catalogue files.")
    return cage, props


@lru_cache(maxsize=3)
def indexed(n, group):
    """Read only one compressed block. Columns are delta-coded modulo 256."""
    with np.load(Path(__file__).with_name("isomers.npz"), allow_pickle=False) as archive:
        block = archive[f"{n}_{group}"]
    if block.shape != (12, CENSUS[n][group]) or block.dtype != np.uint8:
        raise ValueError("Isomer index disagrees with the census")
    return block.cumsum(axis=1, dtype=np.uint8).T.copy()


def proposals(n, group, rng, stop=None):
    if group != "C1" or n <= 80:
        codes = indexed(n, group)
        # Sparse Fisher-Yates. Even a very large group needs just one draw
        # in the common case of an unseen first proposal.
        swaps = {}
        for end in reversed(range(len(codes))):
            if stop is not None and stop.is_set():
                return
            i = rng.randrange(end+1)
            k = swaps.get(i, i)
            swaps[i] = swaps.get(end, end)
            yield codes[k].tobytes(), "census"
        return
    # Rejection sampling for large C1 families. Favor a pentagon at each
    # end for faster closure, but also try unrestricted starts and ends.
    size = n//2 + 2
    for attempt in range(120000):
        if stop is not None and stop.is_set():
            return
        if attempt % 5:
            pent = [1, *sorted(rng.sample(range(2, size), 10)), size]
        else:
            pent = sorted(rng.sample(range(1, size+1), 12))
        sizes = [6] * size
        for p in pent:
            sizes[p-1] = 5
        if triangulate(sizes):
            yield canonical(n, tuple(pent)), "spiral search"


class Library:
    """One desktop session, with stable bundled IDs and appended local previews."""
    def __init__(self):
        self.extra = {}

    def get(self, n, variant):
        if variant in self.extra.get(n, {}):
            return self.extra[n][variant]
        return candidate(n, variant)

    def rows(self, n):
        return {**PREVIEWS[n], **{i: p for i, (_, p) in self.extra.get(n, {}).items()}}

    def loaded(self, n, group):
        return [i for i, row in self.rows(n).items() if row["point_group"] == group]

    def known(self, n, group):
        return {canonical(n, tuple(CATALOG[n][i-1] if i <= len(CATALOG[n])
                                    else self.extra[n][i][0].spiral)): i
                for i in self.loaded(n, group)}

    def remember(self, cage, props, output=None):
        if output is not None:
            n, group = cage.n, props["point_group"]
            folder = Path(output) / "isomers"
            folder.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(mode="w", dir=folder, prefix=f"MP{n}_{group}_{cage.variant}_",
                                    suffix=".json", delete=False) as f:
                json.dump(dict(n=n, variant=cage.variant, point_group=group,
                               possible_isomers=CENSUS[n][group], pentagon_indices=cage.spiral,
                               generation_seed=cage.generation_seed, source=cage.source), f, indent=2)
        self.extra.setdefault(cage.n, {})[cage.variant] = cage, props
        return cage, props

    def another(self, n, group, output=None, seed=None):
        """Generate one new preview in the requested full group, or change nothing."""
        if group not in CENSUS.get(n, {}):
            raise ValueError("Point group unavailable for this size")
        if len(self.loaded(n, group)) >= CENSUS[n][group]:
            raise ValueError(f"All {group} isomers are already loaded for MP{n}.")
        for item in self.unseen(n, group, seed):
            if item is not None:
                return self.remember(*item, output=output)
        raise ValueError("No new safe preview found in this search. The census counts graphs.")

    def unseen(self, n, group, seed=None, stop=None):
        """One result per distinct new candidate. None means it failed validation."""
        seen = set(self.known(n, group))
        seed = randbits(63) if seed is None else seed
        for code, source in proposals(n, group, Random(seed), stop):
            if code in seen:
                continue
            seen.add(code)
            try:
                cage = from_spiral(n, len(self.rows(n))+1, list(code), source, seed)
            except ValueError:
                # A topologically valid graph can fail the embedding safety check.
                yield None
                continue
            props = properties(cage)
            if props["point_group"] != group:
                if source == "census":
                    raise ValueError("Point group mismatch in isomer index")
                yield None
                continue
            if canonical(n, tuple(cage.spiral)) != code:
                raise ValueError("Noncanonical isomer code")
            yield cage, props

    def restore(self, path):
        """Rebuild only the topology. Never execute instructions or trust stored coordinates."""
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("Choose a saved MP Studio model or isomer JSON file")
        if data.get("source") == "remesh":
            from remesh import restore_remesh
            return restore_remesh(data)
        if "import_info" in data:
            from external import restore_external
            return restore_external(data)
        n = data.get("n")
        if type(n) is not int or n not in CATALOG:
            raise ValueError("Invalid MP size")
        seed = data.get("generation_seed")
        cage = from_spiral(n, len(self.rows(n))+1, data.get("pentagon_indices"),
                           generation_seed=seed if type(seed) is int else None)
        props = properties(cage)
        group = props["point_group"]
        if data.get("point_group", group) != group:
            raise ValueError("Saved point group disagrees with topology")
        previous = self.known(n, group).get(canonical(n, tuple(cage.spiral)))
        if previous is not None:
            return self.get(n, previous)
        return self.remember(cage, props)
