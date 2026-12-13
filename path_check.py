"""Exhaustive finite checks of postmark path restrictions. Run python3 path_check.py.

Independently enumerate recurrent piles, add at x, and mark EACH resulting
wave. Construct the usual parallel burning tree and a second tree that lists
x, then the actual next wave in chronological order restricted to S, then
the remaining eligible vertices of S. In this second test the initial
root set is just {x}, with no height record or restriction on the mark.

For every simple path starting at x, check that the off-path images are
recurrent, distinct, and as numerous as the exact principal determinant.
All checks are finite. This code needs only the Python 3 standard library.
"""
from collections import Counter
from functools import lru_cache


def det(a):
    """Integer Bareiss elimination. The principal matrices are positive definite."""
    last = 1
    while len(a) > 1:
        pivot = a[0][0]
        a = [[(pivot * row[j] - row[0] * a[0][j]) // last
              for j in range(1, len(a))] for row in a[1:]]
        last = pivot
    return a[0][0] if a else 1


def bits(mask):
    while mask:
        vertex = mask & -mask
        yield vertex
        mask ^= vertex


def check(width, height, seed, verbose=False):
    # Base 8 gives each vertex a three-bit digit. Its top bit represents
    # membership in a set. Its lower two bits hold a stable height.
    n = width * height
    sites = [4 << (3*i) for i in range(n)]
    x, V = sites[seed], sum(sites)
    shift = {u: 3*i for i, u in enumerate(sites)}
    coords = {u: divmod(i, width) for i, u in enumerate(sites)}
    adj = {u: sum(v for v in sites
                  if sum(abs(a-b) for a, b in zip(coords[u], coords[v])) == 1)
           for u in sites}

    def minor(path):
        free = [v for v in sites if v not in path]
        return det([[4 if v == w else -int(bool(adj[v] & w)) for w in free]
                    for v in free])

    def paths(path):
        yield path
        for v in bits(adj[path[-1]]):
            if v not in path:
                yield from paths(path + (v,))

    # input_from[A] counts all internal grains after each site in A fires
    # once. A stable vertex can receive at most four, so no digit carries.
    input_from = {0: 0}
    for v in sites:
        input_from.update({A | v: grains + (adj[v] >> 2)
                           for A, grains in input_from.items()})
    sink = V - input_from[V]
    low = {A: (A >> 1) | (A >> 2) for A in input_from}

    def burn(pile, available, burnt=0):
        # pile has zero digits at any wired vertices. All physical sink
        # edges are enabled, and only the vertices in available may burn.
        base = pile + sink
        while True:
            more = (base + input_from[burnt]) & available & ~burnt
            if not more:
                return burnt
            burnt |= more

    def wave(pile):
        # Seed has height four, every other vertex is stable. Hold the seed
        # after it fires. Defer the other subtractions until the last round.
        A, rounds = x, [x]
        while True:
            level = pile - x + input_from[A]
            more = level & V & ~A
            if not more:
                return A, tuple(rounds), level - (A ^ x)
            rounds.append(more)
            A |= more

    def marks():
        # Only a maximal seed can start a wave. Increment just the low
        # two bits at each other site, iterating all 4**(n-1) assignments.
        free = low[V ^ x]
        digit = 0
        while True:
            pile = digit | low[x]
            if burn(pile, V) == V:
                current = wave(digit | x)
                while current:
                    S, rounds, after = current
                    following = wave(after) if after & x else None
                    ordered = tuple(v for layer in following[1] for v in bits(layer & S)
                                    if v != x) if following else ()
                    yield S, rounds, after, ordered, following is not None
                    current = following
            digit = (digit - free) & free
            if not digit:
                break

    @lru_cache(None)
    def encode(S, rho, rounds, ordered):
        # Caching depends only on the induced heights, marked layers and
        # actual next-wave order. The data being projected are never cached.
        need = {v: (adj[v] & S).bit_count() - ((rho >> shift[v]) & 3)
                for v in bits(S ^ x)}
        assert all(k > 0 for k in need.values())
        original = {x: (x,)}
        burnt = x
        for prev, layer in zip(rounds, rounds[1:]):
            for v in bits(layer):
                parents = tuple(bits(adj[v] & prev))
                offset = (adj[v] & burnt).bit_count() - need[v]
                assert 0 <= offset < len(parents)
                original[v] = original[parents[offset]] + (v,)
            burnt |= layer
        assert burnt == S

        adaptive = {x: (x,)}
        order = [x, *ordered]
        remaining = S ^ sum(order)
        while remaining:
            # Use the first eligible vertex in row-major order.
            v = next(v for v in bits(remaining)
                     if (adj[v] & (S ^ remaining)).bit_count() >= need[v])
            order.append(v)
            remaining ^= v
        for v in order[1:]:
            preceding = [u for u in adaptive if adj[v] & u]
            assert len(preceding) >= need[v]
            parent = preceding[need[v]-1]
            adaptive[v] = adaptive[parent] + (v,)
        return tuple((original[v], adaptive[v]) for v in bits(S))

    expected = {p: minor(p) for p in paths((x,))}
    # A separate set of packed restrictions for each path, and each tree.
    # Dense ordinals of these sets are unnecessary. Keep original site digits.
    seen = {p: (set(), set()) for p in expected}
    masks = {p: low[V ^ sum(p)] for p in expected}
    totals = Counter()
    for S, rounds, after, ordered, has_next in marks():
        totals['marks'] += 1
        totals['next'] += has_next
        totals['next_extra_S'] += bool(ordered)
        assert (after & V) in (0, x)
        assert (after >> shift[x]) & 7 == (adj[x] & S).bit_count()
        off_x = after & low[V ^ x]
        outside = burn(off_x, V ^ x)
        assert outside == V ^ S
        # This tests the two-phase burn with only x frozen. Freezing more
        # sites of S leaves phase one unchanged. Releasing the whole path
        # at once only speeds up phase two. Test each projected pile below.
        pairs = encode(S, after & low[S ^ x], rounds, ordered)
        for p, q in pairs:
            totals['pairs'] += 1
            totals['paths_changed'] += p != q
            for i, path in enumerate((p, q)):
                image = after & masks[path]
                seen[path][i].add(image)
    assert totals['marks'] == minor((x,))
    assert totals['pairs'] == sum(expected.values())
    for p, count in expected.items():
        a, b = seen[p]
        # Sum of image sizes equals total inputs, hence no duplicates.
        assert len(a) == len(b) == count and a == b
        wired = sum(p)
        assert all(burn(image, V, wired) == V for image in a)
    print(f"{height}x{width}, x={seed}, {len(expected)} simple paths, "
          + ", ".join(f"{key}={v}" for key, v in totals.items()), flush=True)
    if verbose:
        print("  path from x        original   adaptive   determinant")
        for p, count in sorted(expected.items(), key=lambda item: (len(item[0]), item[0])):
            label = "-".join(str(shift[v]//3) for v in p)
            print(f"  {label:17s} {len(seen[p][0]):9d} {len(seen[p][1]):10d} {count:13d}")
    encode.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the checks are enabled.")
    print("Sites are numbered from 0 in row-major order. All paths include x.")
    print("next_extra_S counts marks with another member of S firing after x in the next wave.")
    print("pairs counts (mark,z) for z in S. paths_changed counts different tree paths for those pairs.")
    for seed in range(9):
        check(3, 3, seed, verbose=(seed == 4))
    check(4, 3, 5)
    print("Passed for every path, including the singleton and paths with empty complement.")
