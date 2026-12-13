"""Finite checks of the four-dimensional two-wave construction.

Run python3 advance_check.py with NumPy. Coordinates start at (-m,-m,-m,-1).
Both schedules use round zero for the addition. Each isolated wave restarts
its clock at zero. All comparisons below are sitewise integer comparisons.
"""
import numpy as np


def example(r):
    m = 3*r + 4
    pile = np.full((2*m + 1,)*4, 7, dtype=np.int16)
    # A has coordinate ranges [2,r+2], [1,r+1], [-r,r], [m-1-r,m-1+r].
    box = pile[m+2:m+r+3, m+1:m+r+2, m-r:m+r+1, m-r:m+r+1]
    box.fill(4)
    # In A coordinates the slice B intersect {z3 = 0} starts at c.
    face = box[:r, :r, r, :r+1]
    face.fill(5)
    face[0, 0, 0] = 4
    seed = (m, m, m, 1)
    pile[seed] += 1
    return pile, seed


def evolve(start, hold_seed=None):
    """Run unrestricted parallel rounds or just one wave with seed held."""
    heights = start.copy()
    first = np.full_like(heights, -1)
    count = np.zeros_like(heights)
    t = 0
    while True:
        fire = heights >= 8
        if hold_seed is not None and t > 0:
            fire[hold_seed] = False
        if not fire.any():
            return heights, count, first
        assert t < np.iinfo(first.dtype).max
        first[fire & (count == 0)] = t
        count += fire
        heights[fire] -= 8
        # Transfers use the same frozen firing mask for all eight directions.
        # Omitting out-of-cube destinations implements the wired sink.
        for axis in range(4):
            lo = (slice(None),)*axis + (slice(None, -1),)
            hi = (slice(None),)*axis + (slice(1, None),)
            heights[lo] += fire[hi]
            heights[hi] += fire[lo]
        t += 1


def check(r):
    pile, seed = example(r)
    m = seed[0]
    final, actual, first = evolve(pile)
    mid, wave1, isolated1 = evolve(pile, seed)
    assert mid[seed] >= 8
    serial_final, wave2, isolated2 = evolve(mid, seed)
    assert serial_final.max() < 8
    interior = (slice(1, -1),)*4
    expected = np.ones_like(pile)
    expected[interior] += 1
    np.testing.assert_array_equal(wave1, 1)
    np.testing.assert_array_equal(wave2, expected - 1)
    np.testing.assert_array_equal(actual, wave1 + wave2)
    np.testing.assert_array_equal(final, serial_final)
    np.testing.assert_array_equal(isolated1[interior], isolated2[interior])
    region = np.s_[m+2:m+r+2, m+1:m+r+1, m:m+r//2+1, m-r:m+1]
    z1, z2, z3, z4 = np.ogrid[2:r+2, 1:r+1, 0:r//2+1, m-1-r:m]
    distance = z1 + z2 + z3 + z4
    predicted_isolated = distance + 2*(r + 1 - z3)
    np.testing.assert_array_equal(isolated1[region], predicted_isolated)
    np.testing.assert_array_equal(isolated2[region], predicted_isolated)
    np.testing.assert_array_equal(first[region], distance + 2)
    lead = isolated1[region] - first[region]
    assert lead.shape == (r, r, r//2 + 1, r + 1)
    np.testing.assert_array_equal(lead, np.broadcast_to(2*(r - z3), lead.shape))
    assert lead.min() >= r
    v = (m+2, m+1, m, m)
    assert isolated1[v] - first[v] == 2*r
    print(f"{r:2} {2*m+1:3} {actual.sum():9} {lead.size:6} "
          f"{lead.min():4} {lead.max():4} {first[v]:5} {isolated1[v]:7}", flush=True)


if __name__ == "__main__":
    print(" r   L      work  sites  min  max  t(v)  iso(v)")
    for radius in (2, 3, 4, 6):
        check(radius)
    print("On B, both isolated times equal |z|_1 + 2(r+1-z3),")
    print("the actual first time equals |z|_1 + 2 and the lead equals 2(r-z3).")
    print("Two waves, odometers, final piles, interior clocks and exact formulas passed.")
