"""Exact finite checks of eq:3mean and eq:3change. Run python3 cycle_check.py
with SymPy. Sites 0,1,2 and 3,4,5 form the two rows of a 2 x 3 x 1 box.
All missing neighbours give distinct sink edges. Repeat after wiring each site.
Testing all point masses f checks arbitrary weights by linearity.
"""
from collections import Counter
from itertools import product
from math import prod

from sympy import Matrix, Rational, ones, zeros

BOX = range(6)
CYCLES = ((0, 1, 4, 3), (1, 2, 5, 4), (0, 1, 2, 5, 4, 3))


def adjacent(u, v):
    a, b = divmod(u, 3)
    c, d = divmod(v, 3)
    return abs(a-c) + abs(b-d) == 1


def burn(graph):
    """Direct recurrence test on all stable configurations, with no tree input."""
    count, totals = 0, Counter()
    for heights in product(range(6), repeat=len(graph)):
        pile = dict(zip(graph, heights))
        remaining = set(graph)
        while remaining:
            ready = {v for v in remaining if pile[v] >= len(graph[v] & remaining)}
            if not ready:
                break
            remaining -= ready
        if not remaining:
            count += 1
            totals.update(pile)
    return count, totals


def edge_set(cycle):
    return frozenset(tuple(sorted((u, v))) for u, v in zip(cycle, cycle[1:] + cycle[:1]))


def trees(graph):
    """Independently count directed trees, weighting parallel sink choices."""
    count, parents, ancestors = 0, Counter(), Counter()
    neighbours = [(-1, *sorted(graph[v])) for v in graph]
    for choices in product(*neighbours):
        parent = dict(zip(graph, choices))
        paths = {}
        for u in graph:
            path = [u]
            while parent[path[-1]] != -1 and parent[path[-1]] not in path:
                path.append(parent[path[-1]])
            if parent[path[-1]] != -1:
                break  # directed loop
            paths[u] = path
        else:
            weight = prod(6-len(graph[v]) for v in graph if parent[v] == -1)
            count += weight
            for u, path in paths.items():
                if len(path) >= 2:
                    parents[u, path[1]] += weight
                for i, v in enumerate(path[2:], 2):
                    if v in graph[u]:
                        ancestors[edge_set(path[:i+1]), u, v] += weight
    return count, parents, ancestors


def check(wired=None):
    sites = [u for u in BOX if u != wired]
    graph = {v: {u for u in sites if adjacent(u, v)} for v in sites}
    count, totals = burn(graph)
    tree_count, parents, ancestors = trees(graph)
    lap = Matrix([[6 if v == u else -int(u in graph[v]) for u in sites] for v in sites])
    assert count == tree_count == lap.det()
    H = zeros(6)
    inverse = lap.inv()
    for i, u in enumerate(sites):
        for j, v in enumerate(sites):
            H[u, v] = inverse[i, j]
    baseline = Rational(5, 2)
    parent_part = Counter()
    cycle_part = Counter()
    for v in graph:
        for u in graph[v]:
            prob = H[u, u] - H[u, v]
            assert count * prob == parents[u, v]
            parent_part[v] += prob/2

    terms = {}
    for C in CYCLES:
        if wired in C:
            continue
        N = H.extract(C, C)
        n = len(C)
        incidence = zeros(n)
        for i in range(n):
            incidence[i, i] = 1
            incidence[(i+1) % n, i] = -1
        e = N.inv() * ones(n, 1)
        mu = e / sum(e)
        w = None
        for j in range(n):
            Q = incidence.copy()
            Q.col_del(j)
            M = Q.T * N * Q
            determinant = M.det()
            if w is None:
                w = determinant
            assert w == determinant
        # Each choice of the deleted incident edge contributes w mu(v) / 2.
        for i, v in enumerate(C):
            for u in (C[i-1], C[(i+1) % n]):
                assert count * w * mu[i] == ancestors.pop((edge_set(C), u, v))
            cycle_part[v] += w * mu[i]
        terms[C] = (w, mu, Q * M.inv() * Q.T)
    assert not ancestors
    for v in graph:
        assert count * (baseline + parent_part[v] + cycle_part[v]) == totals[v]
    if wired is None:
        print("Degree-six wired 2 x 3 x 1 box. Sites in row order 0 1 2 / 3 4 5.")
        print(f"{6**len(graph)} stable configurations, {count} recurrent, {tree_count} trees.")
        for C, (w, mu, _) in terms.items():
            print(f"Cycle {C}  w = {w}  w mu = {tuple(w * mu)}")
        print("site  base  parent  cycles  burning mean")
        for v in graph:
            print(v, baseline, parent_part[v], cycle_part[v], Rational(totals[v], count), sep="  ")
    return count, H, terms


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    _, H, terms = check()
    changes = 0
    for y in BOX:
        count, reduced, new_terms = check(y)
        b, h = H[y, y], H[:, y]
        assert reduced == H - h * h.T / b
        for C, (new_w, new_mu, _) in new_terms.items():
            w, mu, P = terms[C]
            g = h.extract(C, [0])
            change = w / b * (-g.dot(P * g) * mu + mu.dot(g) * P * g)
            assert new_w * new_mu - w * mu == change
            changes += len(C)
        print(f"Wired site {y}  recurrent = {count}  surviving cycles = {len(new_terms)}")
    print(f"All ordered parent and cycle terms, 36 site means and {changes} change coefficients passed.")


if __name__ == "__main__":
    main()
