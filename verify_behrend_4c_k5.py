#!/usr/bin/env python3
"""verify_behrend_4c_k5.py — Independent, zero-shared-code exact rational/integer verifier
for the Depth-5 (K=5) Variable-Slope Affine-Cut + Apex-Shifted Notch DP1 Behrend Tower
certificate (C_4c <= 2.5856851036).

Pure Python 3 standard library only on the certified decision path (zero floats).
Optional --mpmath flag adds a 100-digit outward-rounded mpmath.iv cross-check of C(lambda).

Mathematical verification performed from first principles:
  1. Schema validation & strict integer/rational parsing (no floats accepted).
  2. Cut admissibility for all K+1 cuts (c_k, s_k):
       s_k > 0,  U_k(0) = c_k + s_k/4 >= 0,  U_k(1/4) = c_k + s_k/2 <= 1/2,
     plus apex-notch condition (N0) on cut_K: 0 <= beta' = c_K + s_K/4 <= 1/4.
  3. Main-tower pointwise DP1 inequality (M):
       B^+(b, F_1; cut_0)(w) >= lambda * b(w)  for EVERY real w in [0, 3/4),
     certified by the exact Lipschitz secant lower bound on every cell j = 0..n-1:
       if m <= f'(x) <= M on [a,b], then f((1-u)a + u*b) >= (1-u)f(a) + u*f(b) - (M-m)(b-a)/4.
     Verified strictly at all 2*n = 240,000 cell endpoints with zero upward clamping.
  4. Depth-K side-tower free-set inequality (S_K):
       int_0^{3/4} S_K(w) dw + V_N(S_{K-1}; cut_K) >= lambda^{K+1} * F_1,
     using exact integer cell-operator composition and exact sub-cell quadratic notch
     integration V_N with outward-rounded integer square roots (ceil(sqrt(disc))).
  5. Certified constant upper bound:
       C(lambda) = 2 * sqrt(2 * log_2(1 / lambda)) < target
     via exact rational alternating/positive-term atanh series with geometric tail bound.
"""

from fractions import Fraction
import hashlib
import json
from math import isqrt, lcm
import sys
import time

sys.dont_write_bytecode = True


def parse_exact_fraction(raw, field_name):
    if not isinstance(raw, str):
        raise ValueError(f"{field_name} must be a rational string, got {type(raw).__name__}")
    raw = raw.strip()
    if "." in raw or "e" in raw or "E" in raw:
        raise ValueError(f"{field_name} must be an integer or p/q string, not decimal/float: {raw!r}")
    return Fraction(raw)


def exact_sqrt_ceil_fraction(x, scale_bits=52):
    """Return an exact Fraction >= sqrt(x) for exact Fraction x >= 0."""
    if x < 0:
        raise ValueError("sqrt of negative rational")
    if x == 0:
        return Fraction(0)
    num, den = x.numerator, x.denominator
    # sqrt(num/den) = sqrt(num * den * 4^scale_bits) / (den * 2^scale_bits)
    shift = 1 << scale_bits
    radicand = num * den * shift * shift
    root = isqrt(radicand)
    if root * root < radicand:
        root += 1
    return Fraction(root, den * shift)


def apply_affine_dp1_operator(left_vals, right_vals, free_val, cut, n):
    """Exact integer DP1 lower bound for B^+(b, free_val; c, s) on n uniform cells over [0, 3/4).

    Let h = 3/(4n), G = lcm(c.denominator, s.denominator).
    Scale spatial coordinate by Delta = 16*n*G so cell width is H = 12*G (exact int),
    1/4 = D4 = (n//3)*H, and c*Delta, s*H, s*D4 are all exact integers.

    Returns (out_L, out_R, denom) such that on every cell j and every u in [0, 1):
      B^+(b, free_val; c, s)(j*h + u*h) >= ((1 - u)*out_L[j] + u*out_R[j]) / denom.
    """
    c, s = cut
    G = lcm(c.denominator, s.denominator)
    q = n // 3
    H = 12 * G
    Delta = 16 * n * G
    D4 = q * H
    assert 4 * D4 == Delta and 3 * D4 == n * H

    c_int = int(c * Delta)
    sH_int = int(s * H)
    sD4_int = int(s * D4)
    assert c * Delta == c_int and s * H == sH_int and s * D4 == sD4_int

    # Build prefix sums of cell areas (times 2/h = 2*H/h): P[k] = sum_{i<k} (L[i] + R[i])
    prefix = [0] * (n + 1)
    cell_lo = [0] * n
    cell_hi = [0] * n
    acc = 0
    for i in range(n):
        li = left_vals[i]
        ri = right_vals[i]
        acc += li + ri
        prefix[i + 1] = acc
        if li <= ri:
            cell_lo[i], cell_hi[i] = li, ri
        else:
            cell_lo[i], cell_hi[i] = ri, li

    H2 = H * H
    total_scaled = H2 * prefix[n]
    quarter_scaled = H2 * prefix[q]

    def integral_b_scaled(X):
        if X <= 0:
            return 0
        if X >= 3 * D4:
            return total_scaled
        idx = X // H
        rem = X - idx * H
        return H2 * prefix[idx] + 2 * H * rem * left_vals[idx] + rem * rem * (right_vals[idx] - left_vals[idx])

    def integral_rho_scaled(X):
        if X <= D4:
            return integral_b_scaled(X)
        return quarter_scaled + 2 * H * free_val * (X - D4)

    def minmax_b(X0, X1):
        assert 0 <= X0 < X1 <= 3 * D4
        k0 = X0 // H
        k1 = (X1 - 1) // H
        lo = cell_lo[k0]
        hi = cell_hi[k0]
        for k in range(k0 + 1, k1 + 1):
            if cell_lo[k] < lo:
                lo = cell_lo[k]
            if cell_hi[k] > hi:
                hi = cell_hi[k]
        return lo, hi

    def minmax_rho(X0, X1):
        assert 0 <= X0 < X1 <= 2 * D4
        if X1 <= D4:
            return minmax_b(X0, X1)
        if X0 >= D4:
            return free_val, free_val
        lo, hi = minmax_b(X0, D4)
        return (lo if lo < free_val else free_val), (hi if hi > free_val else free_val)

    out_L = [0] * n
    out_R = [0] * n

    # Zone 1 (Low): j = 0..q-1, U(w) = c + s*(w + 1/4)
    # Exact Lipschitz secant penalty for f(w) = 2*(R(U(w)) - R(max(0, U(w)-1/4))) on [w_j, w_{j+1}]:
    #   f'(w) = 2*s*(rho(U(w)) - rho_+(U(w)-1/4)) in [2*s*(mnU - mxP), 2*s*(mxU - mnP)]
    #   (M - m)*(h/4) = (s*h/2) * ((mxU - mnU) + (mxP - mnP))
    # In scaled integer units (where 1 unit = 1 / denom with denom = (8/3)*n*H^2 = 2*H^2/h):
    #   penalty_scaled = (s*h/2) * (2*H^2/h) * ((mxU - mnU) + (mxP - mnP)) = sH_int * H * ((mxU - mnU) + (mxP - mnP)).
    for j in range(q):
        XUl = c_int + sD4_int + sH_int * j
        XUr = XUl + sH_int
        assert 0 <= XUl < XUr <= 2 * D4
        Xpl = XUl - D4 if XUl > D4 else 0
        Xpr = XUr - D4 if XUr > D4 else 0

        val_l = 2 * (integral_rho_scaled(XUl) - integral_rho_scaled(Xpl))
        val_r = 2 * (integral_rho_scaled(XUr) - integral_rho_scaled(Xpr))

        mnU, mxU = minmax_rho(XUl, XUr)
        if Xpr == 0:
            mnP, mxP = 0, 0
        elif Xpl > 0:
            mnP, mxP = minmax_rho(Xpl, Xpr)
        else:
            mnP = 0
            _, mxP = minmax_rho(0, Xpr)

        penalty = sH_int * H * ((mxU - mnU) + (mxP - mnP))
        oL = val_l - penalty
        oR = val_r - penalty
        if oL < 0 or oR < 0:
            raise ValueError(f"Negative DP1 low endpoint at cell {j}: L={oL}, R={oR}")
        out_L[j] = oL
        out_R[j] = oR

    # Zone 2 (High): j = q..n-1, C(w) = max(0, c + s*(w - 1/4))
    # f(w) = int_{C(w)}^{3/4} b(t) dt, f'(w) = -s * b(C(w)) * 1_{C(w)>0}
    # Penalty in scaled units = (s*h/4)*(mxC - mnC)*(2*H^2/h) = (sH_int * H / 2) * (mxC - mnC).
    half_sH_H = (sH_int * H) // 2
    assert 2 * half_sH_H == sH_int * H
    for j in range(q, n):
        XCl_raw = c_int - sD4_int + sH_int * j
        XCr_raw = XCl_raw + sH_int
        XCl = XCl_raw if XCl_raw > 0 else 0
        XCr = XCr_raw if XCr_raw > 0 else 0
        assert XCr <= 3 * D4

        val_l = total_scaled - integral_b_scaled(XCl)
        val_r = total_scaled - integral_b_scaled(XCr)

        if XCr == 0:
            mnC, mxC = 0, 0
        elif XCl > 0:
            mnC, mxC = minmax_b(XCl, XCr)
        else:
            mnC = 0
            _, mxC = minmax_b(0, XCr)

        penalty = half_sH_H * (mxC - mnC)
        oL = val_l - penalty
        oR = val_r - penalty
        if oL < 0 or oR < 0:
            raise ValueError(f"Negative DP1 high endpoint at cell {j}: L={oL}, R={oR}")
        out_L[j] = oL
        out_R[j] = oR

    denom = 32 * n * G * H
    assert 3 * denom == 8 * n * H2
    return out_L, out_R, denom


def exact_apex_notch_lower_bound(left_vals, right_vals, prev_denom, cut_K, n, M_sub):
    """Exact rational lower bound V_N on the apex-shifted perspective notch integral:
      int_0^{1/8} int_{phi(om)}^{min(g_a(om), 1/4)} S_{K-1}(t) dt d(om).

    Subdivides each cell j in [0, n/3) into M_sub equal sub-cells of width hs = 3/(4*n*M_sub).
    On sub-cell [t0, t1], S_{K-1}(t) >= min(b(t0), b(t1)) = b_sub / (M_sub * prev_denom),
    and the set of om in [0, 1/8) with phi(om) <= t0 and t1 <= g_a(om) is given exactly by:
      0 <= om <= min((t0 + 1/4 - b0)/kap, 1/8)  AND  Q(om) = a2*om^2 - a1*om + a0 >= 0,
    where a2 = 8*kap > 0, a1 = 8*b0 + kap - 16*ta + 8*t1, a0 = b0 - t1.
    """
    c, kap = cut_K
    b0 = c + kap / 4
    ta = max(Fraction(0), b0 + kap / 8 - Fraction(1, 4))
    q = n // 3
    hs = Fraction(3, 4 * n * M_sub)
    a2 = 8 * kap
    two_a2 = 2 * a2
    quant = 1 << 80
    total_weighted = 0

    for j in range(q):
        lj = left_vals[j]
        rj = right_vals[j]
        for s_idx in range(M_sub):
            # Linear interpolation endpoints scaled by M_sub
            v0 = (M_sub - s_idx) * lj + s_idx * rj
            v1 = (M_sub - s_idx - 1) * lj + (s_idx + 1) * rj
            b_min_scaled = v0 if v0 <= v1 else v1

            idx = j * M_sub + s_idx
            t0 = idx * hs
            t1 = t0 + hs
            om_lim = min((t0 + Fraction(1, 4) - b0) / kap, Fraction(1, 8))
            if om_lim <= 0:
                continue

            a1 = 8 * b0 + kap - 16 * ta + 8 * t1
            a0 = b0 - t1
            disc = a1 * a1 - 4 * a2 * a0
            if disc <= 0:
                meas = om_lim
            else:
                # Outward root enclosure [r_lo, r_hi] >= exact roots -> inner complement is a certified lower bound!
                s_hi = exact_sqrt_ceil_fraction(disc, scale_bits=52)
                r_lo = (a1 - s_hi) / two_a2
                r_hi = (a1 + s_hi) / two_a2
                part1 = min(r_lo, om_lim)
                if part1 < 0:
                    part1 = Fraction(0)
                part2 = om_lim - (r_hi if r_hi > 0 else Fraction(0))
                if part2 < 0:
                    part2 = Fraction(0)
                meas = part1 + part2

            # Floor quantization preserves strict lower bound!
            meas_floor = (meas.numerator * quant) // meas.denominator
            total_weighted += b_min_scaled * meas_floor

    return hs * Fraction(total_weighted, M_sub * prev_denom * quant)


def exact_ln_interval(x, terms=55):
    """Exact rational enclosure [lo, hi] for ln(x) where x > 1 via ln(x) = 2*atanh((x-1)/(x+1))."""
    assert x > 1
    z = (x - 1) / (x + 1)
    z2 = z * z
    pw = z
    s_lo = Fraction(0)
    for k in range(terms):
        s_lo += pw / (2 * k + 1)
        pw *= z2
    rem = pw / ((2 * terms + 1) * (1 - z2))
    return 2 * s_lo, 2 * (s_lo + rem)


def exact_behrend_constant_enclosure(lam, dec_digits=16):
    """Certified exact rational enclosure [C_lo, C_hi] for C(lam) = 2*sqrt(2*log2(1/lam))
    and [c_lo, c_hi] for natural-log constant c(lam) = 2*sqrt(2*ln(1/lam))."""
    ln2_lo, ln2_hi = exact_ln_interval(Fraction(2, 1))
    ln_inv_lo, ln_inv_hi = exact_ln_interval(1 / lam)
    C2_lo = 8 * ln_inv_lo / ln2_hi
    C2_hi = 8 * ln_inv_hi / ln2_lo
    c2_lo = 8 * ln_inv_lo
    c2_hi = 8 * ln_inv_hi

    S = 10 ** dec_digits
    def floor_sqrt_scaled(q_frac):
        val = (q_frac * S * S)
        return Fraction(isqrt(val.numerator // val.denominator), S)

    def ceil_sqrt_scaled(q_frac):
        val = (q_frac * S * S)
        # ceil(sqrt(a/b)) = floor(sqrt((a//b))) + 1 if not exact square
        q_int = val.numerator // val.denominator
        r = isqrt(q_int)
        if r * r * val.denominator < val.numerator:
            r += 1
        return Fraction(r, S)

    return (
        floor_sqrt_scaled(C2_lo),
        ceil_sqrt_scaled(C2_hi),
        C2_hi,
        floor_sqrt_scaled(c2_lo),
        ceil_sqrt_scaled(c2_hi),
    )


def verify_certificate_dict(data, target_str):
    """Full zero-float exact verification of a DP1 certificate dictionary."""
    try:
        if data.get("format") != "r4-behrend-dp1-v1":
            return False, f"SCHEMA bad format: {data.get('format')!r}"
        n = data["n"]
        K = data["K"]
        notch = data["notch"]
        M_sub = data.get("notch_sub", 4)
        F1 = data["F1"]
        A = data["A"]
        D = data["D"]
        cuts_raw = data["cuts"]

        if not (isinstance(n, int) and not isinstance(n, bool) and n > 0 and n % 3 == 0):
            return False, f"SCHEMA invalid n={n!r}"
        if not (isinstance(K, int) and not isinstance(K, bool) and K >= 1):
            return False, f"SCHEMA invalid K={K!r}"
        if not (isinstance(M_sub, int) and not isinstance(M_sub, bool) and M_sub >= 1):
            return False, f"SCHEMA invalid notch_sub={M_sub!r}"
        if not (isinstance(F1, int) and not isinstance(F1, bool) and F1 > 0):
            return False, f"SCHEMA invalid F1={F1!r}"
        if notch not in ("apex", "none"):
            return False, f"SCHEMA invalid notch={notch!r}"
        if not (isinstance(A, list) and isinstance(D, list) and len(A) == n and len(D) == n):
            return False, "SCHEMA A/D length mismatch"
        if not all(isinstance(v, int) and not isinstance(v, bool) and v > 0 for v in A):
            return False, "SCHEMA A contains non-positive or non-integer entry"
        if not all(isinstance(v, int) and not isinstance(v, bool) and v > 0 for v in D):
            return False, "SCHEMA D contains non-positive or non-integer entry"
        if not (isinstance(cuts_raw, list) and len(cuts_raw) == K + 1):
            return False, f"SCHEMA cuts length must be K+1={K+1}"

        lam = parse_exact_fraction(data["lambda"], "lambda")
        if not (0 < lam < 1):
            return False, f"SCHEMA lambda={lam} not in (0, 1)"
        cuts = []
        for idx, pair in enumerate(cuts_raw):
            if not (isinstance(pair, list) and len(pair) == 2):
                return False, f"SCHEMA cut[{idx}] not a pair"
            cuts.append((parse_exact_fraction(pair[0], f"cut[{idx}].c"), parse_exact_fraction(pair[1], f"cut[{idx}].s")))

        target = Fraction(str(target_str))
        if target <= 0:
            return False, "SCHEMA non-positive target"
    except Exception as exc:
        return False, f"SCHEMA exception: {exc!r}"

    # Check cut admissibility side conditions
    for idx, (c, s) in enumerate(cuts):
        if s <= 0:
            return False, f"ADMISSIBILITY cut[{idx}] slope s={s} <= 0"
        if c + s / 4 < 0:
            return False, f"ADMISSIBILITY cut[{idx}] U(0)={c + s/4} < 0"
        if c + s / 2 > Fraction(1, 2):
            return False, f"ADMISSIBILITY cut[{idx}] U(1/4)={c + s/2} > 1/2"
    if notch == "apex":
        cK, sK = cuts[-1]
        beta_p = cK + sK / 4
        if not (0 <= beta_p <= Fraction(1, 4)):
            return False, f"ADMISSIBILITY (N0) violated: beta'={beta_p} not in [0, 1/4]"

    # (M) Main-tower pointwise check across all 2*n endpoints
    try:
        mL, mR, denom0 = apply_affine_dp1_operator(A, D, F1, cuts[0], n)
    except ValueError as exc:
        return False, f"(M) negative endpoint: {exc}"

    p_lam, q_lam = lam.numerator, lam.denominator
    worst_num = None
    worst_den = None
    worst_tag = None
    for j in range(n):
        for tag, lhs_val, rhs_val in (("L", mL[j], A[j]), ("R", mR[j], D[j])):
            lhs = lhs_val * q_lam
            rhs = p_lam * rhs_val * denom0
            if lhs < rhs:
                return False, f"(M) FAIL at {j}{tag}: ratio={lhs / rhs:.12f}"
            if worst_num is None or lhs * worst_den < worst_num * rhs:
                worst_num, worst_den, worst_tag = lhs, rhs, f"{j}{tag}"

    # (S_K) Depth-K side-tower free-set inequality
    curL, curR, curDen = A, D, 1
    prevL, prevR, prevDen = A, D, 1
    p_pow, q_pow = 1, 1
    for step in range(1, K + 1):
        prevL, prevR, prevDen = curL, curR, curDen
        inL = [v * q_pow for v in curL]
        inR = [v * q_pow for v in curR]
        inF = p_pow * F1 * curDen
        try:
            nxtL, nxtR, stepDen = apply_affine_dp1_operator(inL, inR, inF, cuts[step], n)
        except ValueError as exc:
            return False, f"(S_{K}) negative endpoint at step {step}: {exc}"
        curL, curR, curDen = nxtL, nxtR, curDen * q_pow * stepDen
        p_pow *= p_lam
        q_pow *= q_lam

    h = Fraction(3, 4 * n)
    main_vol = (h / 2) * Fraction(sum(curL) + sum(curR), curDen)
    notch_vol = Fraction(0)
    if notch == "apex":
        notch_vol = exact_apex_notch_lower_bound(prevL, prevR, prevDen, cuts[-1], n, M_sub)

    rhs_SK = (lam ** (K + 1)) * F1
    total_vol = main_vol + notch_vol
    if total_vol < rhs_SK:
        return False, f"(S_{K}) FAIL: ratio={float(total_vol / rhs_SK):.12f}"

    # (C) Certified upper bound on Behrend constant
    C_lo, C_hi, C2_hi, c_lo, c_hi = exact_behrend_constant_enclosure(lam, dec_digits=16)
    if not (C2_hi < target * target):
        return False, f"(C) FAIL: certified C_hi={float(C_hi):.15f} is not < target={target_str}"

    summary = (
        f"PASS DP1 K={K} n={n} M_sub={M_sub} lambda={lam} "
        f"(M)_min={worst_num / worst_den:.10f}@{worst_tag} ({2*n}/{2*n} endpoints) "
        f"(S_{K})_ratio={float(total_vol / rhs_SK):.10f} "
        f"notch_share={float(notch_vol / total_vol):.6f} "
        f"C in [{float(C_lo):.14f}, {float(C_hi):.14f}] < {target_str} "
        f"(nat-log c in [{float(c_lo):.14f}, {float(c_hi):.14f}])"
    )
    return True, summary


def main():
    t0 = time.time()
    args = sys.argv[1:]
    use_mpmath = "--mpmath" in args
    pos_args = [a for a in args if a != "--mpmath"]
    if len(pos_args) != 2:
        print("Usage: verify_behrend_4c_k5.py <cert.json> <target_C> [--mpmath]")
        sys.exit(2)

    cert_path, target_str = pos_args
    with open(cert_path, "rb") as fb:
        raw_bytes = fb.read()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    data = json.loads(raw_bytes.decode("utf-8"))

    ok, msg = verify_certificate_dict(data, target_str)
    print(f"SHA256({cert_path}) = {sha}")
    print(msg)

    if ok and use_mpmath:
        import mpmath as mp
        mp.mp.dps = 100
        mp.iv.dps = 100
        lam = Fraction(data["lambda"])
        lam_iv = mp.iv.mpf(lam.numerator) / mp.iv.mpf(lam.denominator)
        ln_inv = -mp.iv.log(lam_iv)
        ln2 = mp.iv.log(2)
        C_iv = 2 * mp.iv.sqrt(2 * ln_inv / ln2)
        c_iv = 2 * mp.iv.sqrt(2 * ln_inv)
        target_fr = Fraction(target_str)
        target_iv = mp.iv.mpf(target_fr.numerator) / mp.iv.mpf(target_fr.denominator)
        assert C_iv.b < target_iv.a, "mpmath.iv upper bound failed target check!"
        print(f"mpmath.iv (100 dps) C(lam) in [{mp.nstr(C_iv.a, 30)}, {mp.nstr(C_iv.b, 30)}]")
        print(f"mpmath.iv (100 dps) c(lam) in [{mp.nstr(c_iv.a, 30)}, {mp.nstr(c_iv.b, 30)}]")

    print(f"wall_time = {time.time() - t0:.2f}s")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
