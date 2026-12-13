"""Check the separated four-dimensional centres construction with NumPy.

Run python3 many_check.py. Round zero fires the seed. Coordinates of the
array origin are (-m,-m,-m,-1). All timing checks use integer arithmetic.
"""
from itertools import product
import numpy as np

NEVER = np.iinfo(np.int16).max
E = np.eye(4, dtype=int)
INTERIOR = (slice(1, -1),) * 4


def directed_edges():
    """Pairs of in-box slices, destination first, for the eight directions."""
    for axis in range(4):
        lo = (slice(None),) * axis + (slice(None, -1),)
        hi = (slice(None),) * axis + (slice(1, None),)
        yield lo, hi
        yield hi, lo


def run(start, hold=None):
    """Parallel dynamics. In an isolated wave suppress the seed after round 0."""
    height = start.copy()
    first, second = (np.full(start.shape, NEVER, np.int16) for _ in range(2))
    for t in range(NEVER):
        fire = height >= 8
        if t and hold is not None:
            fire[hold] = False
        if not fire.any():
            return height, first, second
        assert not np.any(fire & (second != NEVER)), "third firing"
        second[fire & (first != NEVER)] = t
        first[fire & (first == NEVER)] = t
        height[fire] -= 8
        for v, w in directed_edges():
            height[v] += fire[w]
    raise OverflowError("increase the time dtype")


def defects(times, marked, seed):
    """Count same-wave neighbours strictly before t-1 and t separately."""
    early = np.zeros_like(marked)
    prior = np.zeros_like(marked)
    for v, w in directed_edges():
        early[v] += times[w] < times[v] - 1
        prior[v] += times[w] < times[v]
    threshold = 8 - marked
    failed = (times != NEVER) & ((early >= threshold) | (prior < threshold))
    failed[seed] = False
    return failed, early, prior


def check(m):
    length = 2*m + 1
    origin = np.array([m, m, m, 1])
    seed = tuple(origin)
    centres = [origin + p for p in product(range(10, m-3, 10), repeat=4)]
    pile = np.full((length,)*4, 7, dtype=np.int8)
    outside = np.ones(pile.shape, bool)
    for c in centres:
        pile[tuple(c)] = 3
        outside[tuple(c)] = False
        for e in E:
            pile[tuple(c+e)] = 4
            outside[tuple(c+e)] = False
        pile[tuple(c-E[0])] = 4

    marked = pile.copy()
    marked[seed] += 1
    final, first, second = run(marked)
    mid, wave1, extra = run(marked, seed)
    assert (extra == NEVER).all() and mid[seed] == 8
    serial, wave2, extra = run(mid, seed)
    assert (extra == NEVER).all() and serial.max() < 8 and serial[seed] == 7
    assert np.array_equal(final, serial)
    interior = np.zeros(pile.shape, bool)
    interior[INTERIOR] = True
    assert (wave1 != NEVER).all() and (first != NEVER).all()
    assert np.array_equal(wave2 != NEVER, interior)
    assert np.array_equal(second != NEVER, interior)
    assert np.array_equal(mid[INTERIOR], marked[INTERIOR])

    # Certify Dhar burning on the original pile by checking a complete order.
    rank = wave1.copy()
    rank[tuple(origin-E[3])] = -1
    unburnt = np.zeros_like(pile)
    for v, w in directed_edges():
        unburnt[v] += rank[w] >= rank[v]
    assert (pile >= unburnt).all()

    axes = np.ogrid[(slice(0, length),)*4]
    dist = sum(np.abs(a.astype(np.int16)-int(o)) for a, o in zip(axes, origin))
    assert np.all(~outside | (first == dist))
    assert np.all(~outside | (wave1 == dist))
    assert np.all(~(outside & interior) | (wave2 == dist))
    assert (second >= dist + 2).all() and second[seed] == 2

    b1, _, prior1 = defects(first, marked, seed)
    b2, early2, _ = defects(second, mid, seed)
    offsets = set()
    for c in centres:
        z, w, q = tuple(c), tuple(c-E[0]), tuple(c-E[1])
        s = int(dist[z])
        for i, j in product(range(4), repeat=2):
            assert second[tuple(c-E[i]-E[j])] <= s
        assert second[q] <= s+1
        assert all(first[tuple(c+e)] > s+1 for e in E)
        assert first[z] == s+2 and prior1[z] == 4 and b1[z]
        assert second[w] >= s+2 and early2[w] >= 4 and b2[w]
        for site, which in ((q, 'q'), (w, 'w')):
            neighbours = [tuple(np.array(site)+sign*e) for sign in (-1, 1) for e in E]
            inputs = (sum(first[y] <= s for y in neighbours),
                      sum(second[y] <= s for y in neighbours))
            if which == 'q':
                assert inputs[0] == 7 and inputs[1] >= 2
            else:
                assert inputs[0] <= 7 and inputs[1] <= 4
        offsets.add((int(first[z])-s, int(second[q])-s, int(second[w])-s))
    assert min(b1.sum(), b2.sum()) >= len(centres)
    print(f"{m:2d} {length:2d} {len(centres):7d} {b1.sum():5d} {b2.sum():5d} "
          f"{sorted(offsets)}", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable assertions")
    print(" m  L centres  |B1|  |B2| (T1(c)-s, T2(c-e2)-s, T2(w)-s)")
    for radius in (14, 24):
        check(radius)
    print("Burning, two waves, final piles, timings and both local tests passed.")
