"""Legacy v0.3 sampler. Keep experimental output separate from stable IDs."""
import json
from pathlib import Path
from random import Random

import networkx as nx
import numpy as np
from spiral import triangulate


def sample(n):
    rng = Random(n + 317)
    nf = n // 2 + 2
    best = {}
    for trial in range(120000):
        if n == 60 and trial == 0:
            # Schwerdtfeger, Wirz & Avery (2015), Fig. 6 and p. 102.
            pent = [1, 7, 9, 11, 13, 15, 18, 20, 22, 24, 26, 32]
        else:
            pent = [1] + sorted(rng.sample(range(2, nf + 1), 11))
        sizes = [6] * nf
        for p in pent:
            sizes[p - 1] = 5
        tri = triangulate(sizes)
        if tri:
            dual = nx.Graph()
            for a, b, c in tri:
                dual.add_edges_from(((a, b), (b, c), (c, a)))
            # The hash is only a diversity filter. Different hashes imply distinct graphs.
            key = nx.weisfeiler_lehman_graph_hash(dual, iterations=6)
            if key not in best:
                adjacent = sum(sizes[a] == sizes[b] == 5 for a, b in dual.edges)
                ds = np.linalg.eigvalsh(np.diag(sizes) - nx.to_numpy_array(dual, range(nf)))
                best[key] = (adjacent + 3 * (ds[3] / ds[1] - 1), pent)
        if len(best) >= (45 if n <= 64 else 9 if n <= 120 else 5):
            break
        if best and (n <= 40 and trial >= 3500 or trial >= 35000):
            break
    if not best:
        raise RuntimeError(f"No closure for N={n}")
    return [p for _, p in sorted(best.values())[:4]]


if __name__ == "__main__":
    catalog = {}
    for n in [20, *range(24, 241, 2)]:
        catalog[n] = sample(n)
        print(n, len(catalog[n]), flush=True)
    Path(__file__).with_name("sampled_spirals.json").write_text(
        "{\n" + ",\n".join(f'  "{n}": {json.dumps(v)}' for n, v in catalog.items()) + "\n}\n"
    )
