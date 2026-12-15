"""Construct a fullerene as the dual of an oriented spherical triangulation."""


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
