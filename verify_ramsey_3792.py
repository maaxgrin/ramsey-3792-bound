#!/usr/bin/env python3
"""Interval verifier for the Ramsey upper-bound certificate.

Usage:
    python verify_ramsey_3792.py [ramsey_3792_certificate.json]

Requires mpmath. The verifier uses interval arithmetic at 80 decimal digits
and checks the hypotheses of Theorem 13 of Gupta--Ndiaye--Norin--Wei, with the
admissible pairs supplied by their Lemma 14.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Sequence

import mpmath as mp

mp.mp.dps = 80
mp.iv.dps = 80
iv = mp.iv

PAD = mp.mpf("1e-55")


def lower(z) -> mp.mpf:
    return mp.mpf(z.a) - PAD


def upper(z) -> mp.mpf:
    return mp.mpf(z.b) + PAD


def point(x: mp.mpf | str | int) -> object:
    return iv.mpf(str(x))


def poly_eval_iv(coeffs: Sequence[object], x: object) -> object:
    """Horner evaluation; coeffs are in ascending power order."""
    acc = iv.mpf(0)
    for a in reversed(coeffs):
        acc = acc * x + a
    return acc


def poly_derivative(coeffs: Sequence[object]) -> list[object]:
    return [iv.mpf(i) * coeffs[i] for i in range(1, len(coeffs))]


def poly_add(*terms: tuple[int, Sequence[object]] | Sequence[object]) -> list[object]:
    arrays: list[tuple[object, Sequence[object]]] = []
    for term in terms:
        if isinstance(term, tuple):
            factor, arr = term
            arrays.append((iv.mpf(factor), arr))
        else:
            arrays.append((iv.mpf(1), term))
    n = max(len(arr) for _, arr in arrays)
    out = [iv.mpf(0) for _ in range(n)]
    for factor, arr in arrays:
        for i, value in enumerate(arr):
            out[i] += factor * value
    return out


def read_certificate(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as fh:
        cert = json.load(fh)
    required = {"delta", "step", "coefficients"}
    missing = required.difference(cert)
    if missing:
        raise ValueError(f"missing certificate fields: {sorted(missing)}")
    if len(cert["coefficients"]) != 14:
        raise ValueError("this certificate must have exactly 14 coefficients")
    return cert


def main() -> None:
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name(
        "ramsey_3792_certificate.json"
    )
    cert = read_certificate(cert_path)

    delta = mp.mpf(cert["delta"])
    step = mp.mpf(cert["step"])
    max_depth = int(cert.get("max_depth", 0))
    coeff_text = [str(x) for x in cert["coefficients"]]
    one_iv = iv.mpf(1)
    e_iv = iv.exp(one_iv)
    alpha_iv = iv.mpf(137) / (iv.mpf(1000) * e_iv)
    alpha_lo, alpha_hi = lower(alpha_iv), upper(alpha_iv)
    rho_iv = iv.exp(-alpha_iv)
    rho_lo, rho_hi = lower(rho_iv), upper(rho_iv)

    # Coefficients are stored in ascending powers of lambda.
    p_coeff = [iv.mpf(0)] + [iv.mpf(x) for x in coeff_text]
    p1_coeff = poly_derivative(p_coeff)
    p2_coeff = poly_derivative(p1_coeff)
    q2_coeff = poly_add(p2_coeff, (-2, p1_coeff), p_coeff)

    def point_F_Fp(x: mp.mpf) -> tuple[object, object]:
        xx = point(x)
        p = poly_eval_iv(p_coeff, xx)
        dp = poly_eval_iv(p1_coeff, xx)
        h = (one_iv + xx) * iv.log(one_iv + xx) - xx * iv.log(xx)
        f = h + p * iv.exp(-xx)
        fp = iv.log((one_iv + xx) / xx) + (dp - p) * iv.exp(-xx)
        return f, fp

    def centered_F_Fp_bounds(lo: mp.mpf, hi: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
        """Mean-value enclosures for F and F' on [lo,hi]."""
        center = (lo + hi) / 2
        radius = (hi - lo) / 2
        f_center, fp_center = point_F_Fp(center)

        lam = iv.mpf([lo, hi])
        q2 = poly_eval_iv(q2_coeff, lam)
        h2 = -one_iv / (lam * (one_iv + lam))
        f2 = h2 + iv.exp(-lam) * q2
        f2_lo, f2_hi = lower(f2), upper(f2)
        max_f2 = max(abs(f2_lo), abs(f2_hi))

        fp_lo = lower(fp_center) - radius * max_f2 - PAD
        fp_hi = upper(fp_center) + radius * max_f2 + PAD
        max_fp = max(abs(fp_lo), abs(fp_hi))

        f_lo = lower(f_center) - radius * max_fp - PAD
        f_hi = upper(f_center) + radius * max_fp + PAD
        return f_lo, f_hi, fp_lo, fp_hi

    def log_x_bounds(lo: mp.mpf, hi: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
        f_lo, _f_hi, fp_lo, fp_hi = centered_F_Fp_bounds(lo, hi)
        if fp_lo <= 0:
            raise AssertionError(f"F' not positive on [{lo},{hi}]")

        mlo_iv = point(lo) * iv.exp(-point(lo))
        mhi_iv = point(hi) * iv.exp(-point(hi))
        m_lo = lower(mlo_iv)
        m_hi = upper(mhi_iv)

        # ell(m,v) decreases in m and increases in v.
        def ell(m: mp.mpf, v: mp.mpf) -> object:
            mm, vv = point(m), point(v)
            return iv.log(one_iv - mm) + iv.log(one_iv - iv.exp(-vv)) / (one_iv - mm)

        lx_lo = lower(ell(m_hi, fp_lo))
        lx_hi = upper(ell(m_lo, fp_hi))
        return f_lo, fp_lo, lx_lo, lx_hi, m_lo, m_hi

    def log_y_lower_and_y_upper(lx_lo: mp.mpf, lx_hi: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        x_lo = lower(iv.exp(point(lx_lo)))
        x_hi = upper(iv.exp(point(lx_hi)))
        if not (0 < x_lo <= x_hi < 1):
            raise AssertionError(f"X enclosure invalid: [{x_lo},{x_hi}]")

        logy_lowers: list[mp.mpf] = []
        y_uppers: list[mp.mpf] = []
        half = mp.mpf("0.5")

        if x_hi > half:
            x_for_min = x_hi
            ly = iv.log(one_iv - point(rho_hi) * point(x_for_min))
            logy_lowers.append(lower(ly))
            x_for_max = max(x_lo, half)
            y = one_iv - point(rho_lo) * point(x_for_max)
            y_uppers.append(upper(y))

        if x_lo <= half:
            x_for_min = min(x_hi, half)
            ly = point(alpha_lo) + iv.log(one_iv - point(x_for_min))
            logy_lowers.append(lower(ly))
            x_for_max = x_lo
            y = iv.exp(point(alpha_hi)) * (one_iv - point(x_for_max))
            y_uppers.append(upper(y))

        if not logy_lowers or not y_uppers:
            raise AssertionError("no Y branch available")
        return min(logy_lowers), max(y_uppers)

    # Analytic part on (0, delta].
    c0_iv = iv.mpf(0)
    c1_iv = iv.mpf(0)
    delta_iv = point(delta)
    for j, a_text in enumerate(coeff_text, start=1):
        aa = abs(mp.mpf(a_text))
        aa_iv = point(aa)
        c0_iv += aa_iv * delta_iv ** (j - 1)
        if j == 1:
            c1_iv += aa_iv
        else:
            c1_iv += aa_iv * delta_iv ** (j - 1) * (iv.mpf(j) - delta_iv)
    c0 = upper(c0_iv)
    c1 = upper(c1_iv)

    exp_c1 = upper(iv.exp(point(c1)))
    q_cap = exp_c1 * delta + PAD
    if not q_cap < 1:
        raise AssertionError("small-lambda q bound is not below 1")

    d_bound_iv = one_iv / (one_iv - delta_iv) + iv.exp(point(c1)) / (
        (one_iv - point(q_cap)) * (one_iv - delta_iv)
    )
    d_bound = upper(d_bound_iv)
    if not d_bound * delta < lower(iv.log(iv.mpf(2))):
        raise AssertionError("small-lambda proof does not force X>1/2")

    y0_lo = lower(one_iv - point(rho_hi))
    log_y0_lo = lower(iv.log(point(y0_lo)))
    tail_slack_coefficient = lower(
        -iv.log(delta_iv) / 2
        + one_iv
        - point(c0)
        - point(d_bound) / 2
        + point(log_y0_lo) / 2
        - delta_iv / 2
    )
    tail_f_coefficient = lower(-iv.log(delta_iv) + one_iv - point(c0))
    tail_fp_bound = lower(-iv.log(delta_iv) - point(c1))

    if tail_slack_coefficient <= 0:
        raise AssertionError("analytic tail main inequality failed")
    if tail_f_coefficient <= 0:
        raise AssertionError("analytic tail F positivity failed")
    if tail_fp_bound <= 0:
        raise AssertionError("analytic tail F' positivity failed")

    # Interval part on [delta, 1].
    quotient = (mp.mpf(1) - delta) / step
    n_cells = int(mp.nint(quotient))
    partition_error = abs(mp.mpf(n_cells) * step - (mp.mpf(1) - delta))
    if partition_error > mp.mpf("1e-65"):
        raise AssertionError(f"delta and step do not partition [delta,1]: {partition_error}")

    worst_slack = mp.inf
    worst_interval = (delta, delta)
    min_f = mp.inf
    min_fp = mp.inf
    max_y = mp.mpf(0)
    leaf_cells = 0
    split_cells = 0

    def verify_cell(lo: mp.mpf, hi: mp.mpf, depth: int) -> None:
        nonlocal worst_slack, worst_interval, min_f, min_fp, max_y, leaf_cells, split_cells
        f_lo, fp_lo, lx_lo, lx_hi, _m_lo, _m_hi = log_x_bounds(lo, hi)
        ly_lo, y_hi = log_y_lower_and_y_upper(lx_lo, lx_hi)

        lm_term = lower(point(hi) * (iv.log(point(hi)) - point(hi)))
        ly_term = lower(point(hi) * point(ly_lo))
        slack_lo = lower(point(f_lo) + (point(lx_lo) + point(lm_term) + point(ly_term)) / 2)

        if not y_hi < 1:
            raise AssertionError(f"Y is not below 1 on [{lo},{hi}]")
        if f_lo <= 0 or fp_lo <= 0:
            raise AssertionError(f"F or F' positivity failed on [{lo},{hi}]")

        if slack_lo <= 0:
            if depth >= max_depth:
                raise AssertionError(f"main inequality failed on [{lo},{hi}]: {slack_lo}")
            split_cells += 1
            mid = (lo + hi) / 2
            verify_cell(lo, mid, depth + 1)
            verify_cell(mid, hi, depth + 1)
            return

        leaf_cells += 1
        if slack_lo < worst_slack:
            worst_slack = slack_lo
            worst_interval = (lo, hi)
        min_f = min(min_f, f_lo)
        min_fp = min(min_fp, fp_lo)
        max_y = max(max_y, y_hi)

    for i in range(n_cells):
        lo = delta + i * step
        hi = delta + (i + 1) * step
        verify_cell(lo, hi, 0)

    if min_f <= 0 or min_fp <= 0:
        raise AssertionError("F or F' positivity failed on [delta,1]")

    f1, _fp1 = point_F_Fp(mp.mpf(1))
    base_iv = iv.exp(f1)
    base_lo, base_hi = lower(base_iv), upper(base_iv)
    if not base_hi < mp.mpf("3.792"):
        raise AssertionError(f"certified base is not below 3.792: {base_hi}")

    print("PASS")
    print(f"coarse cells                  = {n_cells}")
    print(f"split coarse cells            = {split_cells}")
    print(f"verified leaf cells           = {leaf_cells}")
    print(f"analytic-tail slack factor    > {mp.nstr(tail_slack_coefficient, 25)}")
    print(f"analytic-tail F factor        > {mp.nstr(tail_f_coefficient, 25)}")
    print(f"analytic-tail F' lower bound  > {mp.nstr(tail_fp_bound, 25)}")
    print(f"minimum interval slack        > {mp.nstr(worst_slack, 25)}")
    print(f"worst interval                = [{worst_interval[0]}, {worst_interval[1]}]")
    print(f"minimum F on [delta,1]        > {mp.nstr(min_f, 25)}")
    print(f"minimum F' on [delta,1]       > {mp.nstr(min_fp, 25)}")
    print(f"maximum Y on [delta,1]        < {mp.nstr(max_y, 25)}")
    print(f"exp(F(1))                     in [{mp.nstr(base_lo, 30)}, {mp.nstr(base_hi, 30)}]")
    print("conclusion: limsup R(k,k)^(1/k) < 3.792")


if __name__ == "__main__":
    main()
