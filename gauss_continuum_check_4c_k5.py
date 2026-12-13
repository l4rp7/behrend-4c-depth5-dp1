#!/usr/bin/env python3
"""gauss_continuum_check_4c_k5.py — Independent distinct-discretization 2-point Gauss-Legendre
continuum operator cross-check comparing:
  1. [ER2026] slope-1 no-notch baseline
  2. [LaV2026] K=2 apex-notch cut family
  3. [Kaw2026] K=4 apex-notch cut family (continuum limit ~2.585685183)
  4. Present work K=5 jointly optimized cut family (continuum limit ~2.585685088)
  5. Present work K=5 with notch disabled (ablation)

Pure Python + NumPy (distinct discretization from DP1 secant lower bound).
"""

import json
import math
import sys
import time
from fractions import Fraction
import numpy as np


def step_gauss_vec(b, F, c, s, Q):
    h = 0.75 / Q
    q = Q // 3
    pref = np.empty(Q + 1)
    pref[0] = 0.0
    pref[1:] = np.cumsum(b * h)
    tot = pref[Q]
    pq = pref[q]

    def I(x):
        xc = np.clip(x, 0.0, 0.75)
        k = np.minimum((xc / h).astype(np.int64), Q - 1)
        return np.where(x <= 0.0, 0.0, np.where(x >= 0.75, tot, pref[k] + (xc - k * h) * b[k]))

    def R(x):
        return np.where(x <= 0.25, I(x), pq + F * (x - 0.25))

    g1 = 0.5 - 0.5 / math.sqrt(3.0)
    g2 = 0.5 + 0.5 / math.sqrt(3.0)
    out = np.empty(Q)
    jl = np.arange(q)
    acc = np.zeros(q)
    for g in (g1, g2):
        w = (jl + g) * h
        U = c + s * (w + 0.25)
        ph = np.maximum(0.0, U - 0.25)
        acc += 2.0 * (R(U) - R(ph))
    out[:q] = 0.5 * acc

    jh = np.arange(q, Q)
    acc = np.zeros(Q - q)
    for g in (g1, g2):
        w = (jh + g) * h
        C = np.maximum(0.0, c + s * (w - 0.25))
        acc += tot - I(C)
    out[q:] = 0.5 * acc
    return out


def notch_gauss_vec(b, c, kap, Q):
    b0 = c + kap * 0.25
    ta = max(0.0, b0 + kap * 0.125 - 0.25)
    h = 0.75 / Q
    q = Q // 3
    pref = np.empty(q + 1)
    pref[0] = 0.0
    pref[1:] = np.cumsum(b[:q] * h)

    def I_low(x):
        xc = np.clip(x, 0.0, 0.25)
        k = np.minimum((xc / h).astype(np.int64), q - 1)
        return np.where(x <= 0.0, 0.0, np.where(x >= 0.25, pref[q], pref[k] + (xc - k * h) * b[k]))

    M = max(2000, Q // 2)
    dom = 0.125 / M
    g1 = 0.5 - 0.5 / math.sqrt(3.0)
    g2 = 0.5 + 0.5 / math.sqrt(3.0)
    j = np.arange(M)
    acc = np.zeros(M)
    for g in (g1, g2):
        om = (j + g) * dom
        ph = np.maximum(0.0, b0 + kap * om - 0.25)
        ga = ((1.0 - 8.0 * om) * (b0 - kap * om) + 16.0 * om * ta) / (1.0 + 8.0 * om)
        hi = np.minimum(ga, 0.25)
        acc += np.where(hi > ph, I_low(hi) - I_low(ph), 0.0)
    return float(0.5 * np.sum(acc) * dom)


def iterate_tower(cuts, notch_on=True, Q=12000, iters=95):
    K = len(cuts) - 1
    h = 0.75 / Q
    hist_b = [np.ones(Q) for _ in range(K + 3)]
    hist_f = [0.75 for _ in range(K + 3)]
    lam = 0.56
    for _ in range(iters):
        b_next = step_gauss_vec(hist_b[-1], hist_f[-2], cuts[0][0], cuts[0][1], Q)
        S_prev = hist_b[-K]
        S_cur = S_prev
        for k in range(1, K + 1):
            S_prev = S_cur
            f_in = hist_f[-K - 2 + k]
            S_cur = step_gauss_vec(S_prev, f_in, cuts[k][0], cuts[k][1], Q)
        f_next = float(np.sum(S_cur)) * h + (notch_gauss_vec(S_prev, cuts[K][0], cuts[K][1], Q) if notch_on else 0.0)
        lam = f_next / hist_f[-1]
        hist_b = [row / lam for row in hist_b[1:]] + [b_next / lam]
        hist_f = [v / lam for v in hist_f[1:]] + [f_next / lam]
    C = 2.0 * math.sqrt(2.0 * math.log2(1.0 / lam))
    return lam, C


def main():
    t0 = time.time()
    Q = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
    assert Q % 3 == 0

    k5_cuts = [
        (float(Fraction("-119/500")), float(Fraction("5787/4000"))),
        (float(Fraction("-2383/10000")), float(Fraction("7237/5000"))),
        (float(Fraction("-299/1250")), float(Fraction("28999/20000"))),
        (float(Fraction("-949/4000")), float(Fraction("29039/20000"))),
        (float(Fraction("-1033/5000")), float(Fraction("27379/20000"))),
        (float(Fraction("-1/8")), float(Fraction("23311/20000"))),
    ]

    cases = [
        ("ER 2026 slope-1 (no notch)", [(-1 / 12, 1.0), (-1 / 12, 1.0)], False),
        ("LaVerdi 2026 K=2 cuts (apex)", [
            (-2383 / 10000, 181 / 125),
            (-413 / 2000, 343 / 250),
            (-1249 / 10000, 5827 / 5000),
        ], True),
        ("Kawane 2026 K=4 cuts (apex)", [
            (-2383 / 10000, 579 / 400),
            (-1199 / 5000, 14513 / 10000),
            (-2371 / 10000, 2903 / 2000),
            (-259 / 1250, 3427 / 2500),
            (-1249 / 10000, 11647 / 10000),
        ], True),
        ("Present K=5 rational cuts (apex)", k5_cuts, True),
        ("Present K=5 (no-notch ablation)", k5_cuts, False),
    ]

    print(f"=== DISTINCT-DISCRETIZATION GAUSS-LEGENDRE CONTINUUM CROSS-CHECK (Q={Q}) ===")
    results = {}
    for name, cuts, notch_on in cases:
        lam, C = iterate_tower(cuts, notch_on=notch_on, Q=Q)
        results[name] = (lam, C)
        print(f"  {name:36s}: lambda={lam:.12f} -> C={C:.12f}")

    # Confirm certified DP1 lambda = 0.560302979 strictly clears Kaw2026 K=4 continuum limit!
    lam_kaw_cont = results["Kawane 2026 K=4 cuts (apex)"][0]
    lam_k5_cont = results["Present K=5 rational cuts (apex)"][0]
    assert 0.560302979 > lam_kaw_cont, "Certified K=5 lambda did not clear Kawane K=4 continuum limit!"
    assert lam_k5_cont > 0.560302979, "Continuum K=5 lambda should lie above DP1 lower bound!"
    print(f"\n  Certified DP1 lambda (0.560302979) exceeds Kaw2026 K=4 continuum ({lam_kaw_cont:.12f}) by +{0.560302979 - lam_kaw_cont:.3e}")
    print(f"  DP1 discretization gap below K=5 continuum ({lam_k5_cont:.12f}): {lam_k5_cont - 0.560302979:.3e}")
    print(f"ALL CONTINUUM CROSS-CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
