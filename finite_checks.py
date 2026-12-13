"""Finite wired sandpile checks. Run with Python 3, NumPy and SciPy.

This checks finite identities by enumeration, not asymptotic statements.
The clock records one zero followed by all nonempty parallel rounds.
"""
import numpy as np
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import spsolve


def model(side):
    coords = np.array(list(np.ndindex(side, side)))
    diff = np.abs(coords[:, None] - coords[None, :])
    adj = (diff.sum(-1) == 1).astype(np.int16)
    dist = diff.max(-1)
    lap = 4 * np.eye(len(coords), dtype=np.int16) - adj
    weights = 4 ** np.arange(len(coords))
    states = (np.arange(4 ** len(coords))[:, None] // weights % 4).astype(np.int16)
    unburned = np.ones_like(states)
    for _ in coords:
        unburned &= (states < unburned @ adj)
    states = states[~unburned.any(axis=1)]
    assert len(states) == round(np.linalg.det(lap))
    return states, lap, dist, weights


def enumerate_drives(side):
    states, lap, dist, weights = model(side)
    n, sites = states.shape
    codes = states @ weights
    green = np.linalg.inv(lap)
    pulses, end_ids = [], []
    totals = dict(waves=0, multiple=0, shifted=0, max_duration=0, max_work=0)
    for x in range(sites):
        initial = states.copy()
        initial[:, x] += 1
        eta = initial.copy()
        fired = np.zeros_like(eta)
        rounds = [np.zeros(n, dtype=int)]
        while True:
            a = (eta >= 4).astype(np.int16)
            if not a.any():
                break
            fired += a
            eta -= a @ lap
            rounds.append(a.sum(axis=1))
        end = np.searchsorted(codes, eta @ weights)
        assert np.array_equal(np.sort(end), np.arange(n))
        assert np.array_equal(states[end], eta)
        assert np.allclose(fired.mean(axis=0), green[x], rtol=0, atol=1e-12)
        D = (np.column_stack(rounds) > 0).sum(axis=1)
        W = fired.sum(axis=1)
        K = fired[:, x]
        assert np.all(fired <= K[:, None])
        wave_eta = initial.copy()
        all_waves = np.zeros_like(fired)
        small = np.zeros((n, side), dtype=np.int16)
        serial_time = np.zeros(n, dtype=np.int16)
        last_duration = np.zeros(n, dtype=np.int16)
        for _ in range(K.max()):
            step = np.zeros_like(eta)
            step[:, x] = wave_eta[:, x] >= 4
            wave = np.zeros_like(eta)
            duration = np.zeros(n, dtype=np.int16)
            while step.any():
                wave += step
                assert wave.max() <= 1
                duration += step.any(axis=1)
                wave_eta -= step @ lap
                step = (wave_eta >= 4).astype(np.int16)
                step[:, x] = 0
            all_waves += wave
            serial_time += duration
            last_duration = np.where(duration > 0, duration, last_duration)
            radius = (wave * dist[x]).max(axis=1)
            for r in range(1, side + 1):
                small[:, r-1] += (duration > 0) & (radius < r)
        assert np.array_equal(all_waves, fired)
        assert np.array_equal(wave_eta, eta)
        assert np.all(small <= np.arange(1, side + 1))
        assert np.all((last_duration <= D) & (D <= serial_time))
        totals["waves"] += int(K.sum())
        totals["multiple"] += int((K > 1).sum())
        totals["shifted"] += int((serial_time != D).sum())
        totals["max_duration"] = max(totals["max_duration"], int(D.max()))
        totals["max_work"] = max(totals["max_work"], int(W.max()))
        if side == 2:
            end_ids.extend(end.tolist())
            values = np.column_stack(rounds)
            pulses.extend(row[:d+1] for row, d in zip(values, D))
    print(f"L={side}  piles={n}  additions={n*sites}  {totals}")
    if side == 2:
        spectral_check(pulses, np.array(end_ids), n, sites)


def spectral_check(pulses, ends, n, sites):
    # Evaluate the tick covariance from its finite resolvent. Compare it
    # with a second computation through the pile-to-pile renewal kernel.
    starts = np.tile(np.arange(n), sites)
    H = np.array([len(p) for p in pulses])
    m = H.mean()
    offsets = np.cumsum(H) - H
    Y = np.concatenate(pulses).astype(float)
    g = Y - Y.mean()
    rows, cols, vals = [], [], []
    for idx, (k, h) in enumerate(zip(offsets, H)):
        for j in range(h - 1):
            rows.append(k + j)
            cols.append(k + j + 1)
            vals.append(1.)
        for x in range(sites):
            rows.append(k + h - 1)
            cols.append(offsets[x*n + ends[idx]])
            vals.append(1. / sites)
    Q = csr_matrix((vals, (rows, cols)), shape=(len(Y), len(Y)))
    assert np.allclose(Q.sum(0), 1) and np.allclose(Q.sum(1), 1)
    errors = []
    for w in (0.0071, 0.031, 0.22, 0.74, 1.52, 2.91):
        z = np.exp(-1j * w)
        F = spsolve(eye(len(Y), format="csr") - z * Q, g)
        f = (2 * np.vdot(g, F).real - g @ g) / len(Y)
        K = csr_matrix((z**H / sites, (starts, ends)), shape=(n, n))
        b = np.zeros(n, complex)
        c = np.zeros(n, complex)
        P = 0.
        for y, start, end in zip(pulses, starts, ends):
            p = y @ z**np.arange(len(y))
            P += abs(p)**2 / len(pulses)
            b[start] += p / sites
            c[end] += z**len(y) * p.conjugate() / sites
        cross = 2 * (c @ spsolve(eye(n, format="csr") - K, b)).real / n
        errors.append(abs(m*f - P - cross))
    print(f"L=2  ticks={len(Y)}  tested frequencies={len(errors)}  "
          f"maximum absolute error={max(errors):.3g}")
    assert max(errors) < 1e-8


if __name__ == "__main__":
    for side in (2, 3):
        enumerate_drives(side)
    print("Finite checks passed.")
