"""Construct a fullerene as the dual of an oriented spherical triangulation."""
from functools import lru_cache


def triangulate(sizes):
    """Grow a triangular disk along a spiral. A saturated rim site closes an ear."""
    left = [s - 2 for s in sizes]
    rim = [0, 1, 2]
    triangles = [(0, 2, 1)]
    for v in range(3, len(sizes) - 1):
        a, b = rim[-1], rim[0]
        triangles.append((a, b, v))
        left[a] -= 1
        left[b] -= 1
        while len(rim) >= 3 and left[rim[0]] == 0:
            a = rim.pop(0)
            b = rim[0]
            triangles.append((v, a, b))
            left[v] -= 1
            left[b] -= 1
        while len(rim) >= 3 and left[rim[-1]] == 0:
            b = rim.pop()
            a = rim[-1]
            triangles.append((a, b, v))
            left[v] -= 1
            left[a] -= 1
        if len(rim) < 2 or min(left[v], left[rim[0]], left[rim[-1]]) <= 0:
            return None
        rim.append(v)
    if len(rim) != sizes[-1] or any(left[u] != 1 for u in rim):
        return None
    triangles.extend((a, b, len(sizes) - 1) for a, b in zip(rim, rim[1:] + rim[:1]))
    return triangles


@lru_cache(maxsize=4096)
def canonical(n, pent):
    """Least face spiral in either orientation, invariant under relabeling.

    Every directed start and both senses are forced by the rotation system.
    Any pentagon start precedes all hexagon starts, so try hexagons only
    when no pentagon start works. A closing code reconstructs a unique map.
    """
    sizes = [5 if i+1 in pent else 6 for i in range(n//2+2)]
    triangles = triangulate(sizes)
    if not triangles:
        raise ValueError("Face spiral does not close")
    turn = {(a, b): c for t in triangles for a, b, c in (t, t[1:]+t[:1], t[2:]+t[:2])}
    for degree in (5, 6):
        best = None
        for _ in range(2):
            for u, v in turn:
                if sizes[u] != degree:
                    continue
                rim = [u, v, turn[v, u]]
                used = set(rim)
                code = [i for i, x in enumerate(rim, 1) if sizes[x] == 5]
                while len(used) < len(sizes):
                    x = turn[rim[-1], rim[0]]
                    if x in used:
                        break
                    used.add(x)
                    if sizes[x] == 5:
                        code.append(len(used))
                        if best and code > best[:len(code)]:
                            break
                    while len(rim) > 2 and turn[rim[0], rim[1]] == x:
                        rim.pop(0)
                    while len(rim) > 2 and turn[rim[-2], rim[-1]] == x:
                        rim.pop()
                    rim.append(x)
                else:
                    if best is None or code < best:
                        best = code
            turn = {(b, a): c for (a, b), c in turn.items()}
        if best:
            return bytes(best)
    raise ValueError("Unable to recover the input spiral")
