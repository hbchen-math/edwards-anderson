"""Enumerate all pinned spin words on the 2-by-3 free rectangle."""
from itertools import product

import numpy as np
from scipy.optimize import linprog


def components(edges):
    unseen = set(range(6))
    result = []
    while unseen:
        region = {unseen.pop()}
        while True:
            adjacent = {v for edge in edges if region.intersection(edge) for v in edge}
            extra = adjacent.intersection(unseen)
            if not extra:
                break
            region.update(extra)
            unseen.difference_update(extra)
        result.append(region)
    return result


def main():
    edges = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
    words = np.array([(1,) + s for s in product((1, -1), repeat=5)])
    bonds = np.array([[w[i] * w[j] for i, j in edges] for w in words])
    total = feasible = 0
    for boundary in bonds:
        regions = components([e for e, b in zip(edges, boundary) if b == 1])
        index = {v: j for j, region in enumerate(regions) for v in region}
        contacts = {tuple(sorted((index[a], index[b]))) for a, b in edges
                    if index[a] != index[b]}
        regional = [i for i, w in enumerate(words)
                    if all(len({w[v] for v in region}) == 1 for region in regions)]
        dimension = np.linalg.matrix_rank(bonds[regional] - bonds[0], tol=1e-8)
        assert dimension == len(contacts)
    for old, final in product(range(len(words)), repeat=2):
        retained = [e for e, a, b in zip(edges, bonds[old], bonds[final])
                    if a == 1 or b == 1]
        rows = []
        for idx, scale1, scale2 in ((old, 1, 0), (0, .5, .5), (final, 0, 1)):
            for k in range(len(words)):
                if k != idx:
                    diff = bonds[k] - bonds[idx]
                    rows.append(np.r_[scale1 * diff, scale2 * diff])
        result = linprog(np.zeros(2 * len(edges)), A_ub=np.array(rows),
                         b_ub=-np.ones(len(rows)), bounds=(None, None), method="highs")
        assert result.status in (0, 2)
        assert result.success == (len(components(retained)) == 1)
        total += 1
        feasible += result.success
    print(f"{len(words)} contact-face dimensions checked")
    print(f"{total} ordered endpoint pairs with fixed all-plus midpoint checked")
    print(f"{feasible} admit strict midpoint and endpoint optima")


if __name__ == "__main__":
    main()
