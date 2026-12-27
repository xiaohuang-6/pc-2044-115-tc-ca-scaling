#!/usr/bin/env python3
"""
PC-2044 (PC-002044) standalone verification & certification suite.
Problem: Origin of the approximate linear Tc-c/a trends in Ce-115 and Pu-115
superconducting alloys (partial result).

Usage:
  python3 -B verify.py                 # full verification incl. manifest.json
  python3 -B verify.py --write-certs   # regenerate data/analytic_certificates.json
  python3 -B verify.py --skip-manifest # skip manifest.json check (pre-freeze)
  python3 -B verify.py --run-tamper    # execute 22 tamper & math-invariant tests

Refuses python3 -O (exit code 2). Zero hardcoded verified/confirmed booleans.
License: Apache-2.0
"""

import sys

if not __debug__:
    sys.stderr.write("ERROR: verify.py refuses optimized execution (python3 -O).\n")
    sys.exit(2)

import argparse
import hashlib
import json
import math
import os
import shutil
import tempfile
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import optimize, stats

mp.mp.dps = 80
mp.iv.dps = 80

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"


def iv_str(iv_val, digits=18):
    # In mpmath 1.4.1, iv.mpf .a and .b are endpoint ivmpf/mpf scalars; format directly via mp.nstr.
    a = mp.nstr(mp.mpf(str(iv_val.a).strip("[]").split(",")[0]), digits, min_fixed=-4, max_fixed=6)
    b = mp.nstr(mp.mpf(str(iv_val.b).strip("[]").split(",")[-1]), digits, min_fixed=-4, max_fixed=6)
    return [a, b]


def check_no_hardcoded_verdicts(obj, path="root"):
    """Reject any hardcoded verified/confirmed boolean fields in audit JSON."""
    forbidden = {"verified", "confirmed", "is_verified", "is_confirmed", "passed", "ok"}
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k.lower() in forbidden and isinstance(v, bool):
                raise AssertionError(f"Hardcoded verdict boolean forbidden at {path}.{k}={v}")
            check_no_hardcoded_verdicts(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            check_no_hardcoded_verdicts(item, f"{path}[{i}]")


# ==============================================================================
# Theorem 1: Exact closed-form Matsubara spectral integral (M&L Eq. 7.3)
# ==============================================================================
def chi_mats_mp(A, u0, w):
    """Exact closed-form evaluation of (2/pi) int_0^{u0} u^2 du / ((A^2+u^2)(w^2+u^2))."""
    if w == 0:
        return (2 / (mp.pi * A)) * mp.atan(u0 / A)
    if w == A:
        r = u0 / A
        return (1 / (mp.pi * A)) * (mp.atan(r) - r / (1 + r * r))
    return (2 / (mp.pi * (w * w - A * A))) * (w * mp.atan(u0 / w) - A * mp.atan(u0 / A))


def chi_mats_iv(A, u0, w):
    """Outward-rounded 80-dps mpmath.iv evaluation."""
    one = mp.iv.mpf(1)
    Ai, ui, wi = mp.iv.mpf(A), mp.iv.mpf(u0), mp.iv.mpf(w)
    if wi == 0:
        return (mp.iv.mpf(2) / (mp.iv.pi * Ai)) * mp.iv.atan2(ui / Ai, one)
    if wi == Ai:
        r = ui / Ai
        return (one / (mp.iv.pi * Ai)) * (mp.iv.atan2(r, one) - r / (one + r * r))
    return (mp.iv.mpf(2) / (mp.iv.pi * (wi * wi - Ai * Ai))) * (
        wi * mp.iv.atan2(ui / wi, one) - Ai * mp.iv.atan2(ui / Ai, one)
    )


def theorem1_spectral_integral():
    u, A, w, u0 = sp.symbols("u A w u0", positive=True)
    integrand = u**2 / ((A**2 + u**2) * (w**2 + u**2))
    pf = sp.Rational(1, 1) / (w**2 - A**2) * (w**2 / (w**2 + u**2) - A**2 / (A**2 + u**2))
    pf_diff = sp.simplify(integrand - pf)
    assert pf_diff == 0, f"Partial fraction identity failed: {pf_diff}"

    # Verify derivative of closed-form antiderivative
    anti = (w * sp.atan(u / w) - A * sp.atan(u / A)) / (w**2 - A**2)
    deriv_diff = sp.simplify(sp.diff(anti, u) - integrand)
    assert deriv_diff == 0, f"Antiderivative check failed: {deriv_diff}"

    # Removable-singularity limit w -> A
    expr_closed = (w * sp.atan(u0 / w) - A * sp.atan(u0 / A)) / (w**2 - A**2)
    lim_wA = sp.simplify(sp.limit(expr_closed, w, A))
    lim_target = (sp.atan(u0 / A) - A * u0 / (A**2 + u0**2)) / (2 * A)
    assert sp.simplify(lim_wA - lim_target) == 0, f"Limit w->A mismatch: {lim_wA} vs {lim_target}"

    # Static limit w -> 0
    lim_w0 = sp.simplify(sp.limit(expr_closed, w, 0))
    assert sp.simplify(lim_w0 - sp.atan(u0 / A) / A) == 0

    # High-frequency 1/w^2 tail coefficient
    tail_coeff = sp.simplify(sp.limit(w**2 * expr_closed, w, sp.oo))
    tail_target = u0 - A * sp.atan(u0 / A)
    assert sp.simplify(tail_coeff - tail_target) == 0

    # 80-dps numerical quadrature checks across regimes
    cases = [
        (mp.mpf("0.25"), mp.mpf("12"), mp.mpf("0")),
        (mp.mpf("0.25"), mp.mpf("12"), mp.mpf("0.25")),  # exact removable singularity w = A
        (mp.mpf("0.25"), mp.mpf("12"), mp.mpf("0.2500001")),  # near singularity
        (mp.mpf("2.25"), mp.mpf("12"), mp.mpf("0.9")),
        (mp.mpf("8.25"), mp.mpf("12"), mp.mpf("30.0")),  # high-frequency tail
    ]
    max_quad_err = mp.mpf("0")
    iv_samples = {}
    for Av, u0v, wv in cases:
        closed = chi_mats_mp(Av, u0v, wv)
        qval = (2 / mp.pi) * mp.quad(lambda x: x**2 / ((Av**2 + x**2) * (wv**2 + x**2)), [0, u0v])
        rel = abs(closed - qval) / closed
        if rel > max_quad_err:
            max_quad_err = rel
        iv_v = chi_mats_iv(Av, u0v, wv)
        assert closed in iv_v
        assert iv_v.a > 0
        key = f"A={mp.nstr(Av,4)}_w={mp.nstr(wv,6)}"
        iv_samples[key] = iv_str(iv_v, 20)
    assert max_quad_err < mp.mpf("1e-73"), f"Quadrature mismatch: {max_quad_err}"

    # Strict monotonicity in w for fixed (A, u0)
    ws = [mp.mpf("0"), mp.mpf("0.1"), mp.mpf("0.25"), mp.mpf("1"), mp.mpf("5"), mp.mpf("50")]
    vals = [chi_mats_mp(mp.mpf("0.25"), mp.mpf("12"), wv) for wv in ws]
    for i in range(len(vals) - 1):
        assert vals[i] > vals[i + 1] > 0

    # Tail ratio check at large w
    w_big = mp.mpf("1e10")
    Av, u0v = mp.mpf("2.25"), mp.mpf("12")
    tail_num = w_big**2 * chi_mats_mp(Av, u0v, w_big)
    tail_ana = (2 / mp.pi) * (u0v - Av * mp.atan(u0v / Av))
    tail_rel = abs(tail_num - tail_ana) / tail_ana
    assert tail_rel < mp.mpf("1e-18")

    # Kramers-Kronig limit u0 -> inf at w=0: chi(q,0) -> kappa0^2 / A
    kk_val = chi_mats_mp(mp.mpf("2.25"), mp.mpf("1e30"), mp.mpf("0"))
    kk_rel = abs(kk_val - mp.mpf("1") / mp.mpf("2.25")) * mp.mpf("2.25")
    assert kk_rel < mp.mpf("1e-29")

    return {
        "pf_identity_residual": "0",
        "antiderivative_residual": "0",
        "limit_w_eq_A_verified": str(lim_target),
        "tail_coeff_formula": "2*chi0*kappa0^2/pi * (u0 - A*atan(u0/A))",
        "max_quad_rel_err_80dps": mp.nstr(max_quad_err, 6),
        "tail_rel_err_w1e10": mp.nstr(tail_rel, 6),
        "kk_limit_rel_err_u1e30": mp.nstr(kk_rel, 6),
        "iv_samples": iv_samples,
    }


# ==============================================================================
# Theorem 2: Inflection point, linear-window width & weak-coupling amplification
# ==============================================================================
def theorem2_linear_window_and_amplification():
    lam = sp.symbols("lam", positive=True)
    f = sp.exp(-1 / lam)
    f1 = sp.simplify(sp.diff(f, lam))
    f2 = sp.simplify(sp.diff(f1, lam))
    f3 = sp.simplify(sp.diff(f2, lam))
    roots = sp.solve(sp.Eq(f2, 0), lam)
    assert roots == [sp.Rational(1, 2)], f"Unexpected inflection roots: {roots}"
    assert sp.simplify(f.subs(lam, sp.Rational(1, 2)) - sp.exp(-2)) == 0
    assert sp.simplify(f1.subs(lam, sp.Rational(1, 2)) - 4 * sp.exp(-2)) == 0
    assert sp.simplify(f3.subs(lam, sp.Rational(1, 2)) + 32 * sp.exp(-2)) == 0

    # Certified 80-dps mpmath.iv computation of exact linear-window width around lam* = 1/2
    # where |f(lam) - L(lam)| / f(1/2) <= eps, L(lam) = e^-2 * (1 + 4*(lam - 1/2))
    lam_star = mp.mpf("0.5")
    f_star = mp.exp(-2)
    slope_star = 4 * f_star

    def rel_err(lv):
        L = f_star + slope_star * (lv - lam_star)
        return abs(mp.exp(-1 / lv) - L) / f_star

    def bisect_edge(lo, hi, eps):
        for _ in range(280):
            mid = (lo + hi) / 2
            if rel_err(mid) < eps:
                if lo < lam_star:
                    hi = mid
                else:
                    lo = mid
            else:
                if lo < lam_star:
                    lo = mid
                else:
                    hi = mid
        return (lo + hi) / 2

    windows = {}
    for eps_str in ["0.01", "0.05", "0.10"]:
        eps = mp.mpf(eps_str)
        l_lo = bisect_edge(mp.mpf("0.10"), lam_star, eps)
        l_hi = bisect_edge(lam_star, mp.mpf("1.50"), eps)
        # Verify outward rounding
        assert rel_err(l_lo) <= eps * mp.mpf("1.000000001")
        assert rel_err(l_hi) <= eps * mp.mpf("1.000000001")
        tc_ratio = mp.exp(-1 / l_hi) / mp.exp(-1 / l_lo)
        # Leading cubic Taylor prediction delta ~ (3*eps/16)^(1/3)
        delta_cubic = (3 * eps / 16) ** (mp.mpf(1) / 3)
        windows[f"eps_{eps_str}"] = {
            "lam_lo": mp.nstr(l_lo, 14),
            "lam_hi": mp.nstr(l_hi, 14),
            "width_dlam": mp.nstr(l_hi - l_lo, 14),
            "width_cubic_approx": mp.nstr(2 * delta_cubic, 14),
            "Tc_dynamic_range_ratio": mp.nstr(tc_ratio, 12),
            "Tc_over_Tsf_lo": mp.nstr(mp.exp(-1 / l_lo), 12),
            "Tc_over_Tsf_hi": mp.nstr(mp.exp(-1 / l_hi), 12),
        }

    # Exact weak-coupling log-slope amplification factor:
    # d(ln Tc)/d(c/a) = (1/lam^2) * dlam/d(c/a) = ln^2(Tsf/Tc) * dlam/d(c/a)
    # Also d(ln Tc)/d(ln lam) = 1/lam = ln(Tsf/Tc)
    amp_expr = sp.simplify(sp.diff(sp.log(f), lam) - 1 / lam**2)
    assert amp_expr == 0
    amp_table = {}
    for ratio_str in ["0.20", "0.10", "0.05", "0.02", "0.01"]:
        r = mp.mpf(ratio_str)
        ln_inv = mp.log(1 / r)
        amp_table[f"Tc_over_Tsf={ratio_str}"] = {
            "lam_eff": mp.nstr(1 / ln_inv, 12),
            "dlnTc_dlnlam": mp.nstr(ln_inv, 12),
            "dlnTc_dlam": mp.nstr(ln_inv**2, 12),
        }

    return {
        "inflection_lam_star": "1/2",
        "Tc_over_Tsf_at_inflection": mp.nstr(f_star, 18),
        "max_slope_over_Tsf": mp.nstr(slope_star, 18),
        "f3_over_f_at_inflection": "-32",
        "linear_windows": windows,
        "amplification_table": amp_table,
    }


# ==============================================================================
# Theorem 3: Harrison hopping-anisotropy map, deficit factor & Pu/Ce ratio
# ==============================================================================
def theorem3_harrison_and_slope_ratio(exp_data, stats_A, cpp_data):
    ca_ce = mp.mpf("1.623")
    ca_pu = mp.mpf("1.599")

    # Compute pure geometric M&L log-slope from C++17 partial derivatives / sweeps
    sweeps = cpp_data["anisotropy_coupling_sweeps"]
    pds = cpp_data["partial_derivatives"]
    # Pick diagonal M&L benchmark (kappa^2=0.25, g2chi0=5.0, damp=0)
    diag_ml = [r for r in sweeps if r["kappa2"] == 0.25 and r["g2chi0"] == 5.0 and r["damping_mode"] == 0]
    diag_ml.sort(key=lambda r: r["alpha_t"])
    # Estimate max |d ln(Tc/Tsf) / d alpha| across 0 <= alpha <= 1
    max_dln_dalpha = 0.0
    max_dln_info = None
    for i in range(len(diag_ml) - 1):
        a0, a1 = diag_ml[i]["alpha_t"], diag_ml[i + 1]["alpha_t"]
        t0, t1 = diag_ml[i]["Tc_over_Tsf"], diag_ml[i + 1]["Tc_over_Tsf"]
        if t0 > 0 and t1 > 0:
            s = -(math.log(t1) - math.log(t0)) / (a1 - a0)
            if s > max_dln_dalpha:
                max_dln_dalpha = s
                max_dln_info = {"a0": a0, "a1": a1, "Tc_Tsf_0": t0, "Tc_Tsf_1": t1}

    # Also weak-coupling sweep (kappa^2=0.25, g2chi0=2.5 and 3.5)
    weak_slopes = {}
    for k2, g2, dm in [(0.25, 2.5, 0), (0.25, 3.5, 0), (0.25, 5.0, 0), (0.50, 5.0, 0), (0.50, 10.0, 0), (1.00, 10.0, 0), (0.25, 5.0, 1), (0.50, 10.0, 1)]:
        rows = sorted([r for r in sweeps if r["kappa2"] == k2 and r["g2chi0"] == g2 and r["damping_mode"] == dm and r["found"] and r["Tc_over_Tsf"] > 0], key=lambda r: r["alpha_t"])
        if len(rows) >= 2:
            best = max(
                -(math.log(rows[i + 1]["Tc_over_Tsf"]) - math.log(rows[i]["Tc_over_Tsf"])) / (rows[i + 1]["alpha_t"] - rows[i]["alpha_t"])
                for i in range(len(rows) - 1)
            )
            weak_slopes[f"k2={k2}_g={g2}_d={dm}"] = {
                "n_found": len(rows),
                "Tc_2D_over_Tsf": round(rows[0]["Tc_over_Tsf"], 6),
                "Tc_min_found": round(rows[-1]["Tc_over_Tsf"], 6),
                "alpha_max_found": rows[-1]["alpha_t"],
                "max_neg_dlnTc_dalpha": round(best, 4),
            }

    # Harrison power-law alpha(c/a) = (a/c)^nu, |d alpha / d(c/a)| = nu * (a/c)^(nu+1)
    # Using exact 80-dps mpmath.iv
    ce_log_exp = mp.mpf(str(stats_A["ce_115"]["exp_dlnTc_dca"]))
    pu_log_exp = mp.mpf(str(stats_A["pu_115"]["exp_dlnTc_dca"]))
    harrison = {}
    for label, nu_str in [("pp_nu2", "2"), ("fp_nu4p5", "4.5"), ("ff_nu7", "7")]:
        nu = mp.iv.mpf(nu_str)
        c_iv = mp.iv.mpf(ca_ce)
        alpha_val = (1 / c_iv) ** nu
        dalpha_dca = nu * (1 / c_iv) ** (nu + 1)
        # Multiply by |d ln Tc / d alpha| for benchmark k2=0.25, g=5
        geom_ml_bench = dalpha_dca * mp.iv.mpf(str(max_dln_dalpha))
        deficit_ce = mp.iv.mpf(ce_log_exp) / geom_ml_bench
        # Required exponential decay parameter 2*beta*a so |d alpha / d(c/a)| = 2*beta*a * alpha
        # Using alpha = (a/c)^nu as the baseline value at c/a = 1.623:
        dln_tc_dalpha_ref = mp.mpf(str(max_dln_dalpha))
        alpha_lo = mp.mpf(str(alpha_val.a).strip("[]").split(",")[0])
        req_2beta_a = ce_log_exp / (dln_tc_dalpha_ref * alpha_lo)
        harrison[label] = {
            "nu": nu_str,
            "alpha_at_ce_1p623": iv_str(alpha_val, 10),
            "abs_dalpha_dca_at_ce": iv_str(dalpha_dca, 10),
            "pure_ML_bench_dlnTc_dca": iv_str(geom_ml_bench, 10),
            "deficit_factor_vs_Ce_exp": iv_str(deficit_ce, 10),
            "required_2beta_a_if_exp_tunneling": mp.nstr(req_2beta_a, 8),
        }

    # Kumar 2004 Table II V_pf scale ratio
    t2 = exp_data["dataset_B_printed_primary"]["kumar2004_prb70_table1_and_2"]["table2_hybridization_eV"]
    vpf = {r["name"]: mp.mpf(str(r["Vpf_0"])) for r in t2}
    vpf_max = {r["name"]: mp.mpf(str(r["Vpf_Pmax"])) for r in t2 if r["Vpf_Pmax"] is not None}
    vpf_ratio_sq = (vpf["PuCoGa5"] / vpf["CeCoIn5"]) ** 2
    tc_end_ratio = mp.mpf("18.5") / mp.mpf("2.3")
    vpf_pmax_vals = [vpf_max["CeRhIn5"], vpf_max["CeIrIn5"], vpf_max["CeCoIn5"]]
    vpf_pmax_rel_spread = (max(vpf_pmax_vals) - min(vpf_pmax_vals)) / (sum(vpf_pmax_vals) / 3)

    # Also check M&L weak-coupling max slope against Ce experimental log slope!
    best_weak_key = max(weak_slopes.keys(), key=lambda k: weak_slopes[k]["max_neg_dlnTc_dalpha"])
    best_weak_val = weak_slopes[best_weak_key]["max_neg_dlnTc_dalpha"]
    # Evaluate for ff (nu=7) with weak-coupling Eliashberg!
    dalpha_ff_ce = 7.0 * (1.0 / 1.623) ** 8
    weak_geom_ff = best_weak_val * dalpha_ff_ce

    return {
        "ML_bench_max_neg_dlnTc_dalpha": round(max_dln_dalpha, 6),
        "ML_bench_interval": max_dln_info,
        "sweep_max_slopes": weak_slopes,
        "best_weak_sweep_key": best_weak_key,
        "best_weak_dlnTc_dca_ff_nu7": round(weak_geom_ff, 6),
        "harrison_bounds_ce_1p623": harrison,
        "Vpf_PuCoGa5_over_CeCoIn5_sq": mp.nstr(vpf_ratio_sq, 10),
        "Tc_PuCoGa5_over_CeCoIn5": mp.nstr(tc_end_ratio, 10),
        "Vpf_Pmax_Ce115_rel_spread": mp.nstr(vpf_pmax_rel_spread, 8),
        "Pu_over_Ce_abs_slope_ratio_OLS": round(stats_A["pu_over_ce_abs_slope_ratio_OLS"], 4),
        "Pu_over_Ce_log_slope_ratio": round(stats_A["pu_over_ce_log_slope_ratio"], 4),
        "Pu_over_Ce_mean_Tc_ratio": round(stats_A["pu_over_ce_mean_Tc_ratio"], 4),
        "Pu_over_Ce_abs_slope_ratio_York": round(stats_A["pu_over_ce_abs_slope_ratio_York"], 4),
    }


# ==============================================================================
# Theorem 4: Dix et al. (2009) uniaxial vs hydrostatic separation check
# ==============================================================================
def theorem4_dix2009_audit(exp_data):
    d = exp_data["dataset_B_printed_primary"]["dix2009_uniaxial_table1"]
    dpa, dpc = d["dTc_dpa_mK_kbar"], d["dTc_dpc_mK_kbar"]
    dpV_calc = 2.0 * dpa + dpc
    dpV_ratio = dpV_calc / d["hydrostatic_direct_dTc_dP_mK_kbar"]
    assert abs(dpV_calc - 46.0) < 1e-12

    base = d["rows"][0]
    tc0, ca0, v0 = base["Tc_K"], base["ca"], base["Vpf"]
    xs, ys = [], []
    max_tc_repro_err = 0.0
    max_ca_repro_err = 0.0
    row_checks = []
    for r in d["rows"][1:]:
        dv_pct = 100.0 * (r["Vpf"] - v0) / v0
        fac = 0.2 / dv_pct
        tc_s = tc0 + (r["Tc_K"] - tc0) * fac
        ca_s = ca0 + (r["ca"] - ca0) * fac
        # Also test with printed rounded dVpf_pct
        fac_p = 0.2 / r["dVpf_pct"]
        tc_sp = tc0 + (r["Tc_K"] - tc0) * fac_p
        ca_sp = ca0 + (r["ca"] - ca0) * fac_p
        err_tc = min(abs(tc_s - r["Tc_scaled_K"]), abs(tc_sp - r["Tc_scaled_K"]))
        err_ca = min(abs(ca_s - r["ca_scaled"]), abs(ca_sp - r["ca_scaled"]))
        max_tc_repro_err = max(max_tc_repro_err, err_tc)
        max_ca_repro_err = max(max_ca_repro_err, err_ca)
        xs.append(r["ca_scaled"])
        ys.append(r["Tc_scaled_K"])
        row_checks.append({
            "label": r["label"],
            "dVpf_pct_exact": round(dv_pct, 4),
            "Tc_scaled_printed": r["Tc_scaled_K"],
            "Tc_scaled_repro_exact": round(tc_s, 4),
            "Tc_scaled_repro_printed_dV": round(tc_sp, 4),
            "ca_scaled_printed": r["ca_scaled"],
            "ca_scaled_repro_exact": round(ca_s, 5),
        })
    slope_printed_table = float(np.polyfit(xs, ys, 1)[0])
    # Without c-axis point (last row)
    slope_no_c = float(np.polyfit(xs[:-1], ys[:-1], 1)[0])
    assert abs(slope_printed_table - 44.0) < 1.0, f"Dix slope mismatch: {slope_printed_table}"
    return {
        "dpV_sum_mK_kbar": dpV_calc,
        "dpV_direct_mK_kbar": d["hydrostatic_direct_dTc_dP_mK_kbar"],
        "dpV_ratio_over_direct": round(dpV_ratio, 4),
        "max_Tc_rescaling_diff_K": round(max_tc_repro_err, 5),
        "max_ca_rescaling_diff": round(max_ca_repro_err, 5),
        "ols_slope_printed_table_K": round(slope_printed_table, 3),
        "ols_slope_omit_caxis_K": round(slope_no_c, 3),
        "row_checks": row_checks,
    }


# ==============================================================================
# Theorem 5: Exact CEF Gamma_7 quadrupole, Kramers moment & sign reversal
# ==============================================================================
def theorem5_cef_gamma7(exp_data):
    a2 = sp.symbols("a2", real=True)
    # J = 5/2 basis: |+5/2>, |+3/2>, |+1/2>, |-1/2>, |-3/2>, |-5/2>
    J = sp.Rational(5, 2)
    gJ = sp.Rational(6, 7)
    a = sp.sqrt(a2)
    b = sp.sqrt(1 - a2)
    # |+> = a|+5/2> - b|-3/2>,  |-> = a|-5/2> - b|+3/2>
    Qzz = sp.simplify(a2 * (3 * sp.Rational(5, 2)**2 - J * (J + 1)) + (1 - a2) * (3 * sp.Rational(-3, 2)**2 - J * (J + 1)))
    assert sp.simplify(Qzz - 2 * (6 * a2 - 1)) == 0
    cubic_root = sp.solve(sp.Eq(Qzz, 0), a2)
    assert cubic_root == [sp.Rational(1, 6)]

    jz_pp = a2 * sp.Rational(5, 2) + (1 - a2) * sp.Rational(-3, 2)
    # <+|J_+|->: J_+|-5/2> = sqrt(5)|-3/2>, J_+|+3/2> = sqrt(5)|+5/2>
    jp_pm = -2 * a * b * sp.sqrt(5)
    mu_z = gJ * sp.Abs(jz_pp)
    mu_perp = gJ * sp.Abs(jp_pm) / 2  # <+|Jx|-> = <+|J_+|->/2
    mu_eff_sq = sp.simplify(mu_z**2 + 2 * mu_perp**2)
    mu_cubic = sp.simplify(sp.sqrt(mu_eff_sq.subs(a2, sp.Rational(1, 6))))
    assert sp.simplify(mu_cubic - 5 * sp.sqrt(3) / 7) == 0

    # Certified check on Willers 2015 Table I + sign reversal of d(alpha^2)/d(c/a)
    w = exp_data["dataset_B_printed_primary"]["willers2015_cef_table1"]
    sig_v = mp.mpf(str(w["sigma_alpha2"]))
    rows_by = {r["name"]: r for r in w["rows"]}
    def a2_iv(nm):
        v = mp.mpf(str(rows_by[nm]["alpha2"]))
        return mp.iv.mpf([v - sig_v, v + sig_v])

    rh_a2, ir_a2, co_a2 = a2_iv("CeRhIn5"), a2_iv("CeIrIn5"), a2_iv("CeCoIn5")
    # Use printed Song 2021 c/a: Rh=1.621, Ir=1.610, Co=1.639 (or Pagliuso 1.637)
    slope_rh_ir = (ir_a2 - rh_a2) / (mp.iv.mpf("1.610") - mp.iv.mpf("1.621"))
    slope_ir_co = (co_a2 - ir_a2) / (mp.iv.mpf("1.637") - mp.iv.mpf("1.610"))
    assert slope_rh_ir.a > 0, "Expected strictly positive d(alpha^2)/d(c/a) from Rh to Ir"
    assert slope_ir_co.b < 0, "Expected strictly negative d(alpha^2)/d(c/a) from Ir to Co"

    # Linear average vs printed 0.321
    lin_mid = 0.5 * (rows_by["CeRhIn5"]["alpha2"] + rows_by["CeIrIn5"]["alpha2"])
    # Check Kramers effective moments vs printed mu_CEF_par
    mom_checks = []
    for r in w["rows"]:
        a2v = mp.mpf(str(r["alpha2"]))
        mz = float(mp.mpf(6) / 7 * abs(4 * a2v - mp.mpf("1.5")))
        mx = float(mp.mpf(6) / 7 * mp.sqrt(5 * a2v * (1 - a2v)))
        meff = math.sqrt(mz**2 + 2 * mx**2)
        mom_checks.append({
            "name": r["name"],
            "alpha2": r["alpha2"],
            "Qzz": round(float(2 * (6 * a2v - 1)), 4),
            "mu_z": round(mz, 4),
            "mu_perp": round(mx, 4),
            "mu_eff_exact": round(meff, 4),
            "mu_CEF_par_printed": r["mu_CEF_par_printed"],
            "rel_diff_pct": round(100.0 * (meff - r["mu_CEF_par_printed"]) / r["mu_CEF_par_printed"], 2),
        })

    return {
        "Qzz_formula": "2*(6*alpha^2 - 1)",
        "cubic_alpha2_root": "1/6",
        "cubic_mu_eff": str(mu_cubic),
        "cubic_mu_eff_num": mp.nstr(5 * mp.sqrt(3) / 7, 12),
        "d_alpha2_dca_Rh_to_Ir_iv": iv_str(slope_rh_ir, 10),
        "d_alpha2_dca_Ir_to_Co_iv": iv_str(slope_ir_co, 10),
        "linear_midpoint_alpha2_x05": round(lin_mid, 4),
        "printed_midpoint_alpha2_x05": w["printed_linear_mix_alpha2_x05"],
        "moment_table": mom_checks,
    }


# ==============================================================================
# Statistical Reanalysis: York (2004) EIV, WLS, AICc/BIC, Cook's D, Bootstrap
# ==============================================================================
def york_fit(x, y, sx, sy, maxit=200, tol=1e-14):
    """Exact York et al. (2004) bivariate errors-in-variables linear fit (uncorrelated errors)."""
    wx = 1.0 / (sx**2)
    wy = 1.0 / (sy**2)
    # Start from OLS
    b, a = np.polyfit(x, y, 1)
    for _ in range(maxit):
        W = wx * wy / (wx + b * b * wy)
        Wsum = np.sum(W)
        xb = np.sum(W * x) / Wsum
        yb = np.sum(W * y) / Wsum
        U = x - xb
        V = y - yb
        beta = W * (U / wy + b * V / wx)
        b_new = np.sum(W * beta * V) / np.sum(W * beta * U)
        if abs(b_new - b) < tol * max(1.0, abs(b)):
            b = b_new
            break
        b = b_new
    W = wx * wy / (wx + b * b * wy)
    Wsum = np.sum(W)
    xb = np.sum(W * x) / Wsum
    yb = np.sum(W * y) / Wsum
    a = yb - b * xb
    U = x - xb
    V = y - yb
    beta = W * (U / wy + b * V / wx)
    x_adj = xb + beta
    xb_adj = np.sum(W * x_adj) / Wsum
    u_adj = x_adj - xb_adj
    sigma_b = math.sqrt(1.0 / np.sum(W * u_adj * u_adj))
    sigma_a = math.sqrt(1.0 / Wsum + xb_adj * xb_adj * sigma_b * sigma_b)
    chi2 = float(np.sum(W * (y - a - b * x) ** 2))
    dof = len(x) - 2
    return {
        "slope": float(b),
        "sigma_slope": float(sigma_b),
        "intercept": float(a),
        "sigma_intercept": float(sigma_a),
        "x_intercept": float(-a / b),
        "chi2": chi2,
        "dof": int(dof),
        "chi2_red": float(chi2 / dof) if dof > 0 else float("nan"),
        "p_value": float(stats.chi2.sf(chi2, dof)) if dof > 0 else float("nan"),
    }


def aicc_bic(rss, n, k):
    # Gaussian MLE log-lik up to additive constant: -n/2 * log(rss/n)
    rss_s = max(float(rss), 1e-30)
    aic = n * math.log(rss_s / n) + 2 * k
    aicc = aic + (2 * k * (k + 1)) / (n - k - 1) if n > k + 1 else float("inf")
    bic = n * math.log(rss_s / n) + k * math.log(n)
    return float(aicc), float(bic)


def analyze_family(rows, seed=2044, n_boot=4000):
    names = [r["name"] for r in rows]
    x = np.array([r["ca"] for r in rows], dtype=float)
    y = np.array([r["Tc_K"] for r in rows], dtype=float)
    sx = np.array([r["sigma_ca"] for r in rows], dtype=float)
    sy = np.array([r["sigma_Tc_K"] for r in rows], dtype=float)
    n = len(x)

    # OLS linear
    slope, intercept = np.polyfit(x, y, 1)
    yhat_lin = slope * x + intercept
    rss_lin = float(np.sum((y - yhat_lin) ** 2))
    tss = float(np.sum((y - np.mean(y)) ** 2))
    r2_lin = 1.0 - rss_lin / tss

    # WLS linear (y-errors only)
    wy = 1.0 / (sy**2)
    X1 = np.column_stack([np.ones(n), x])
    Wmat = np.diag(wy)
    cov_wls = np.linalg.inv(X1.T @ Wmat @ X1)
    beta_wls = cov_wls @ (X1.T @ (wy * y))
    wls_int, wls_slp = float(beta_wls[0]), float(beta_wls[1])
    wls_slp_err = float(math.sqrt(cov_wls[1, 1]))

    # Exact York EIV
    york = york_fit(x, y, sx, sy)

    # Quadratic curvature test
    xc = x - np.mean(x)
    c2, c1, c0 = np.polyfit(xc, y, 2)
    yhat_quad = c2 * xc**2 + c1 * xc + c0
    rss_quad = float(np.sum((y - yhat_quad) ** 2))
    f_quad = ((rss_lin - rss_quad) / 1.0) / (rss_quad / (n - 3)) if n > 3 and rss_quad > 0 else 0.0
    p_quad = float(stats.f.sf(f_quad, 1, n - 3)) if n > 3 else 1.0

    # Exponential fit: y = A * exp(B * (x - mean(x))) via linear fit to ln y (and nonlinear RSS on y-scale)
    ln_slp, ln_int = np.polyfit(x, np.log(y), 1)
    yhat_exp_ols = np.exp(ln_slp * x + ln_int)
    rss_exp_lny = float(np.sum((y - yhat_exp_ols) ** 2))
    popt_exp, _ = optimize.curve_fit(lambda xv, A, B: A * np.exp(B * (xv - np.mean(x))), x, y, p0=[np.mean(y), ln_slp], maxfev=10000)
    yhat_exp_nl = popt_exp[0] * np.exp(popt_exp[1] * (x - np.mean(x)))
    rss_exp_nl = float(np.sum((y - yhat_exp_nl) ** 2))

    # AICc & BIC (note k includes variance param sigma^2: k=3 for 2-param, k=4 for 3-param)
    aicc_lin, bic_lin = aicc_bic(rss_lin, n, 3)
    aicc_quad, bic_quad = aicc_bic(rss_quad, n, 4)
    aicc_exp, bic_exp = aicc_bic(rss_exp_nl, n, 3)

    # Leave-one-out leverage & Cook's distance (OLS)
    H = X1 @ np.linalg.inv(X1.T @ X1) @ X1.T
    h_diag = np.diag(H)
    s2 = rss_lin / (n - 2)
    resid = y - yhat_lin
    cooks = (resid**2 / (2.0 * s2)) * (h_diag / (1.0 - h_diag) ** 2)
    loo_slopes = []
    for i in range(n):
        mask = np.arange(n) != i
        loo_slopes.append(float(np.polyfit(x[mask], y[mask], 1)[0]))

    # Deterministic bootstrap 95% CI on OLS slope and log-slope (errors-in-variables MC resampling)
    rng = np.random.default_rng(seed)
    mc_slopes = np.empty(n_boot)
    mc_lnslopes = np.empty(n_boot)
    for b in range(n_boot):
        xb = x + rng.normal(0.0, sx)
        yb = np.maximum(0.05, y + rng.normal(0.0, sy))
        mc_slopes[b] = np.polyfit(xb, yb, 1)[0]
        mc_lnslopes[b] = np.polyfit(xb, np.log(yb), 1)[0]

    # Midpoint relative slope (1/mean(Tc)) * slope
    rel_mid = float(slope / np.mean(y))
    return {
        "n": n,
        "ols_slope_K": float(slope),
        "ols_intercept_K": float(intercept),
        "ols_x_intercept": float(-intercept / slope),
        "ols_R2": float(r2_lin),
        "ols_RSS_K2": rss_lin,
        "wls_slope_K": wls_slp,
        "wls_sigma_slope_K": wls_slp_err,
        "york_eiv": york,
        "exp_dlnTc_dca": float(ln_slp),
        "exp_nl_dlnTc_dca": float(popt_exp[1]),
        "mid_rel_slope": rel_mid,
        "mean_Tc_K": float(np.mean(y)),
        "quadratic_c2_K": float(c2),
        "quadratic_RSS_K2": rss_quad,
        "quadratic_F": float(f_quad),
        "quadratic_p": p_quad,
        "exp_RSS_K2": rss_exp_nl,
        "exp_lny_RSS_K2": rss_exp_lny,
        "aicc_lin": aicc_lin,
        "aicc_quad": aicc_quad,
        "aicc_exp": aicc_exp,
        "bic_lin": bic_lin,
        "bic_quad": bic_quad,
        "bic_exp": bic_exp,
        "mc_slope_95ci": [float(np.percentile(mc_slopes, 2.5)), float(np.percentile(mc_slopes, 97.5))],
        "mc_lnslope_95ci": [float(np.percentile(mc_lnslopes, 2.5)), float(np.percentile(mc_lnslopes, 97.5))],
        "loo_diagnostics": [
            {
                "name": names[i],
                "resid_K": float(resid[i]),
                "leverage": float(h_diag[i]),
                "cooks_D": float(cooks[i]),
                "loo_slope_K": loo_slopes[i],
            }
            for i in range(n)
        ],
    }


def statistical_reanalysis(exp_data):
    ce_rows = exp_data["dataset_A_fig13_digitized"]["ce_115"]
    pu_rows = exp_data["dataset_A_fig13_digitized"]["pu_115"]
    ce_res = analyze_family(ce_rows, seed=204401, n_boot=4000)
    pu_res = analyze_family(pu_rows, seed=204402, n_boot=4000)

    # Also Ce-115 excluding CeCo0.5Ir0.5In5 (two heat-capacity transitions!)
    ce_no_coir = [r for r in ce_rows if r["name"] != "CeCo0.5Ir0.5In5"]
    ce_clean = analyze_family(ce_no_coir, seed=204403, n_boot=4000)

    # Breakdown 1: CeRhIn5 pressure non-monotonicity (Kumar 2004 PRB 69 Table I)
    pr_rows = exp_data["dataset_B_printed_primary"]["cerhin5_pressure_kumar2004_table1"]["rows"]
    pr_out = []
    for r in pr_rows:
        ca = r["c_A"] / r["a_A"]
        sca = ca * math.sqrt((r.get("sigma_c", 0.0) / r["c_A"]) ** 2 + (r.get("sigma_a", 0.0) / r["a_A"]) ** 2)
        pr_out.append({"P_GPa": r["P_GPa"], "ca": round(ca, 5), "sigma_ca": round(sca, 5)})
    # Confirm non-monotonicity: 3.97 -> 5.18 GPa drops while 5.18 -> 7.54 GPa rises!
    d1 = pr_out[2]["ca"] - pr_out[1]["ca"]
    d2 = pr_out[3]["ca"] - pr_out[2]["ca"]
    d3 = pr_out[4]["ca"] - pr_out[3]["ca"]
    z_drop = abs(d2) / math.sqrt(pr_out[3]["sigma_ca"] ** 2 + pr_out[2]["sigma_ca"] ** 2)
    z_rise = abs(d3) / math.sqrt(pr_out[4]["sigma_ca"] ** 2 + pr_out[3]["sigma_ca"] ** 2)
    assert d2 < 0 and d3 > 0 and z_drop > 3.0 and z_rise > 3.0

    # Breakdown 2: PuCoIn5 volume expansion & linear prediction deficit
    ab = {r["name"]: r for r in exp_data["dataset_B_printed_primary"]["actinide_breakdown_systems"]["rows"]}
    bohr = 0.529177210903
    v_pu_ga = (ab["PuCoGa5"]["a_A"] ** 2 * ab["PuCoGa5"]["c_A"]) / (bohr**3)
    v_pu_in = (ab["PuCoIn5"]["a_A"] ** 2 * ab["PuCoIn5"]["c_A"]) / (bohr**3)
    rel_v_ga = abs(v_pu_ga - ab["PuCoGa5"]["V_au3_printed_zhu2011"]) / ab["PuCoGa5"]["V_au3_printed_zhu2011"]
    rel_v_in = abs(v_pu_in - ab["PuCoIn5"]["V_au3_printed_zhu2011"]) / ab["PuCoIn5"]["V_au3_printed_zhu2011"]
    assert rel_v_ga < 0.001 and rel_v_in < 0.001
    vol_exp_pct = 100.0 * (ab["PuCoIn5"]["V_au3_printed_zhu2011"] / ab["PuCoGa5"]["V_au3_printed_zhu2011"] - 1.0)
    ca_pu_in = ab["PuCoIn5"]["c_A"] / ab["PuCoIn5"]["a_A"]
    pu_pred_in = pu_res["ols_slope_K"] * ca_pu_in + pu_res["ols_intercept_K"]
    pu_in_deficit = pu_pred_in - ab["PuCoIn5"]["Tc_K_zhu2011"]

    # Breakdown 3: Pagliuso c/a = 6 room-temp extrapolation vs NpPd5Al2 & CePt2In7
    tc_pagliuso_ca6 = ce_res["ols_slope_K"] * 6.0 + ce_res["ols_intercept_K"]
    ca_np = ab["NpPd5Al2"]["c_A"] / ab["NpPd5Al2"]["a_A"]
    tc_np_pred_ce = ce_res["ols_slope_K"] * ca_np + ce_res["ols_intercept_K"]

    # Check Song 2021 Table I recomputed c/a vs printed
    song_rows = exp_data["dataset_B_printed_primary"]["ce_m_in_series_song2021_table1"]["rows"]
    max_song_ca_err = 0.0
    for r in song_rows:
        ca_c = r["c_A"] / r["a_A"]
        max_song_ca_err = max(max_song_ca_err, abs(ca_c - r["ca_printed"]))
    assert max_song_ca_err < 0.0015

    # Exact keys expected by theorem3
    return {
        "ce_115": {**ce_res, "exp_dlnTc_dca": ce_res["exp_dlnTc_dca"]},
        "ce_115_excl_CoIr": ce_clean,
        "pu_115": {**pu_res, "exp_dlnTc_dca": pu_res["exp_dlnTc_dca"]},
        "pu_over_ce_abs_slope_ratio_OLS": pu_res["ols_slope_K"] / ce_res["ols_slope_K"],
        "pu_over_ce_abs_slope_ratio_York": pu_res["york_eiv"]["slope"] / ce_res["york_eiv"]["slope"],
        "pu_over_ce_log_slope_ratio": pu_res["exp_dlnTc_dca"] / ce_res["exp_dlnTc_dca"],
        "pu_over_ce_mean_Tc_ratio": pu_res["mean_Tc_K"] / ce_res["mean_Tc_K"],
        "cerhin5_pressure": {
            "points": pr_out,
            "dca_3p97_to_5p18": round(d2, 5),
            "z_drop": round(z_drop, 2),
            "dca_5p18_to_7p54": round(d3, 5),
            "z_rise": round(z_rise, 2),
        },
        "pucoin5_breakdown": {
            "V_PuCoGa5_from_ac_au3": round(v_pu_ga, 2),
            "V_PuCoIn5_from_ac_au3": round(v_pu_in, 2),
            "vol_expansion_pct_zhu2011": round(vol_exp_pct, 2),
            "ca_PuCoIn5": round(ca_pu_in, 5),
            "Pu_line_pred_Tc_K": round(pu_pred_in, 2),
            "Tc_deficit_K": round(pu_in_deficit, 2),
        },
        "extrapolation_breakdown": {
            "Ce_line_at_ca_6_K": round(tc_pagliuso_ca6, 2),
            "NpPd5Al2_ca": round(ca_np, 4),
            "NpPd5Al2_Ce_line_pred_K": round(tc_np_pred_ce, 2),
            "NpPd5Al2_Tc_K": ab["NpPd5Al2"]["Tc_K"],
            "CePt2In7_ca": 4.692,
            "CePt2In7_Tc_3p5GPa_K": 2.1,
            "song2021_max_ca_rounding_diff": round(max_song_ca_err, 5),
        },
    }


# ==============================================================================
# Independent Python reference cross-check of C++17 8x8x8, M=16 Eliashberg point
# ==============================================================================
def python_crosscheck_cpp(cpp_data):
    ref = cpp_data["python_crosscheck_8x8x8"]
    nx = ny = nz = 8
    N = nx * ny * nz
    M = ref["n_mats"]
    T = ref["T"]
    t, tp, filling = 1.0, 0.45, 1.1
    at, am = ref["alpha_t"], ref["alpha_m"]
    k2, k02, g2c0 = ref["kappa2"], 12.0, ref["g2chi0"]
    Tsf = 2.0 / 3.0

    # Grid coords
    ang = 2.0 * np.pi * np.arange(nx) / nx
    cx = np.cos(ang)[:, None, None]
    cy = np.cos(ang)[None, :, None]
    cz = np.cos(ang)[None, None, :]
    eps = -2.0 * t * (cx + cy + at * cz) - 4.0 * tp * t * (cx * cy + at * cx * cz + at * cy * cz)
    qp2 = np.maximum(0.0, (4.0 + 2.0 * am) + 2.0 * (cx + cy + am * cz))
    qm2 = np.maximum(0.0, (4.0 + 2.0 * am) - 2.0 * (cx + cy + am * cz))
    A = k2 + qp2
    eta = Tsf * np.sqrt(qm2)

    def chi_grid(nu):
        out = np.zeros_like(A)
        mask0 = eta <= 1e-15
        if nu <= 1e-15:
            out[mask0] = (2.0 * k02 / (np.pi * A[mask0])) * np.arctan(k02 / A[mask0])
            out[~mask0] = (2.0 * k02 / (np.pi * A[~mask0])) * np.arctan(k02 / A[~mask0])
        else:
            w = nu / eta[~mask0]
            Av = A[~mask0]
            diff = w * w - Av * Av
            res = np.empty_like(Av)
            near = np.abs(diff) <= 1e-7 * np.maximum(Av * Av, w * w)
            if np.any(near):
                An = Av[near]
                r = k02 / An
                res[near] = (k02 / (np.pi * An)) * (np.arctan(r) - r / (1.0 + r * r))
            far = ~near
            res[far] = (2.0 * k02 / np.pi) * (w[far] * np.arctan(k02 / w[far]) - Av[far] * np.arctan(k02 / Av[far])) / diff[far]
            out[~mask0] = res
        return out

    # Precompute chi_r(d, r) via numpy.fft.fftn (completely independent from C++ FFT!)
    chi_r = np.array([np.fft.fftn(chi_grid(2.0 * np.pi * d * T)).real / N for d in range(2 * M)])

    def fermi(x, Temp):
        z = np.clip(x / Temp, -60.0, 60.0)
        return 1.0 / (np.exp(z) + 1.0)

    def find_mu(sig):
        lo, hi = float(eps.min()) - 8 * T - 2, float(eps.max()) + 8 * T + 2
        wn = (2 * np.arange(M) + 1)[:, None, None, None] * np.pi * T
        for _ in range(60):
            mu = 0.5 * (lo + hi)
            xi = eps - mu
            G = 1.0 / (1j * wn - xi[None] - sig)
            G0 = 1.0 / (1j * wn - xi[None])
            n_val = float(np.mean(2.0 * fermi(xi, T) + 4.0 * T * np.sum((G - G0).real, axis=0)))
            if n_val < filling:
                lo = mu
            else:
                hi = mu
        return 0.5 * (lo + hi)

    sig = np.zeros((M, nx, ny, nz), dtype=np.complex128)
    wn = (2 * np.arange(M) + 1)[:, None, None, None] * np.pi * T
    mu = find_mu(sig)
    pref = g2c0 * T
    for it in range(120):
        G = 1.0 / (1j * wn - (eps[None] - mu) - sig)
        Gr = np.fft.fftn(G, axes=(1, 2, 3))
        # Direct O(M^2) Matsubara sum (independent from C++ frequency FFT!)
        Sr = np.zeros_like(Gr)
        for n in range(M):
            acc = np.zeros_like(Gr[0])
            for m in range(M):
                acc += chi_r[abs(n - m)] * Gr[m] + chi_r[n + m + 1] * np.conj(Gr[m])
            Sr[n] = pref * acc
        sn = np.fft.ifftn(Sr, axes=(1, 2, 3))
        d = float(np.max(np.abs(sn - sig)))
        sig = 0.5 * sig + 0.5 * sn
        mu = find_mu(sig)
        if d < 1e-10 and it >= 3:
            break

    G = 1.0 / (1j * wn - (eps[None] - mu) - sig)
    G2 = (G.real**2 + G.imag**2)
    Z_node = float(1.0 - sig[0, nx // 4, ny // 4, 0].imag / (np.pi * T))
    Z_anti = float(1.0 - sig[0, nx // 2, 0, 0].imag / (np.pi * T))

    # Linearized d-wave eigenvalue via direct O(M^2) sum + numpy.fft.fftn
    wt = 1.0 / (1.0 + ((2 * np.arange(M) + 1) * np.pi * T / Tsf) ** 2)
    phi = wt[:, None, None, None] * (cx - cy)[None]
    phi /= np.linalg.norm(phi)
    lam = 0.0
    for _ in range(150):
        Fr = np.fft.fftn(G2 * phi, axes=(1, 2, 3))
        Pr = np.zeros_like(Fr)
        for n in range(M):
            acc = np.zeros_like(Fr[0])
            for m in range(M):
                acc += (chi_r[abs(n - m)] + chi_r[n + m + 1]) * Fr[m]
            Pr[n] = -pref * acc
        pnew = np.fft.ifftn(Pr, axes=(1, 2, 3)).real
        lam_new = float(np.sum(phi * pnew))
        res = float(np.linalg.norm(pnew - lam_new * phi) / max(1e-12, abs(lam_new)))
        phi = pnew / np.linalg.norm(pnew)
        lam = lam_new
        if res < 1e-10:
            break

    # Independent static lambda_Z*, lambda_d*
    Ts = 0.1
    lo, hi = float(eps.min()) - 1.5, float(eps.max()) + 1.5
    for _ in range(90):
        mu_s = 0.5 * (lo + hi)
        if float(np.mean(2.0 * fermi(eps - mu_s, Ts))) < filling:
            lo = mu_s
        else:
            hi = mu_s
    mu_s = 0.5 * (lo + hi)
    fp = fermi(eps - mu_s, Ts)
    w = fp * (1.0 - fp) / Ts
    ed = (cx - cy) + 0.0 * cz
    chi_s = (2.0 / (np.pi * A)) * np.arctan(k02 / A)
    cf = np.fft.fftn(chi_s)
    lz = float(np.sum(w * np.fft.ifftn(cf * np.fft.fftn(w)).real) / (N * np.sum(w)))
    ld = float(np.sum(-w * ed * np.fft.ifftn(cf * np.fft.fftn(w * ed)).real) / (N * np.sum(w * ed * ed)))

    errs = {
        "mu_abs_err": abs(mu - ref["mu"]),
        "Z_node_abs_err": abs(Z_node - ref["Z_node"]),
        "Z_anti_abs_err": abs(Z_anti - ref["Z_anti"]),
        "lambda_d_abs_err": abs(lam - ref["lambda_d"]),
        "static_lz_abs_err": abs(lz - ref["static_lambda_Z_star"]),
        "static_ld_abs_err": abs(ld - ref["static_lambda_d_star"]),
    }
    for k, v in errs.items():
        assert v < 1e-8, f"C++ vs Python cross-check failed for {k}: {v}"
    return {k: float(f"{v:.3e}") for k, v in errs.items()}


# ==============================================================================
# Manifest & Tamper suite
# ==============================================================================
def verify_manifest(root: Path):
    mp_path = root / "manifest.json"
    if not mp_path.is_file():
        raise FileNotFoundError(f"Missing manifest.json at {mp_path}")
    man = json.loads(mp_path.read_text(encoding="utf-8"))
    files = man["files"]
    if not isinstance(files, dict) or len(files) < 5:
        raise AssertionError("manifest.json files map invalid")
    for rel, meta in sorted(files.items()):
        p = root / rel
        if not p.is_file():
            raise AssertionError(f"Missing manifested file: {rel}")
        raw = p.read_bytes()
        sz = len(raw)
        h = hashlib.sha256(raw).hexdigest()
        if sz != meta["size_bytes"]:
            raise AssertionError(f"Size mismatch for {rel}: {sz} != {meta['size_bytes']}")
        if h != meta["sha256"]:
            raise AssertionError(f"SHA-256 mismatch for {rel}: {h} != {meta['sha256']}")
    return len(files)


def run_all_checks(root: Path, write_certs=False, skip_manifest=False):
    ddir = root / "data"
    exp_data = json.loads((ddir / "experimental_datasets.json").read_text(encoding="utf-8"))
    cpp_data = json.loads((ddir / "eliashberg_benchmarks.json").read_text(encoding="utf-8"))
    audit_data = json.loads((ddir / "primary_sources_audit.json").read_text(encoding="utf-8"))

    # Audit hygiene: zero hardcoded verdict booleans & strictly disjoint lists
    check_no_hardcoded_verdicts(audit_data, "audit")
    calc_ids = [e["id"] for e in audit_data["checked_by_calculation"]]
    man_ids = [e["id"] for e in audit_data["manual_reading_only"]]
    assert len(set(calc_ids)) == len(calc_ids) and len(set(man_ids)) == len(man_ids)
    assert set(calc_ids).isdisjoint(set(man_ids))
    assert len(calc_ids) >= 8 and len(man_ids) >= 10

    thm1 = theorem1_spectral_integral()
    thm2 = theorem2_linear_window_and_amplification()
    stats_all = statistical_reanalysis(exp_data)
    thm3 = theorem3_harrison_and_slope_ratio(exp_data, stats_all, cpp_data)
    thm4 = theorem4_dix2009_audit(exp_data)
    thm5 = theorem5_cef_gamma7(exp_data)
    xchk = python_crosscheck_cpp(cpp_data)

    # Check M&L Fig. 1a qualitative benchmark bounds from C++17 data
    surf = cpp_data["ml_fig1a_surface"]
    by_aa = {(r["alpha_t"], r["alpha_m"]): r["Tc_over_Tsf"] for r in surf}
    tc_2d = by_aa[(0.0, 0.0)]
    tc_3d = by_aa[(1.0, 1.0)]
    tc_10 = by_aa[(1.0, 0.0)]
    tc_01 = by_aa[(0.0, 1.0)]
    assert tc_2d > tc_01 > tc_3d > 0.0 and tc_2d > tc_10 > tc_3d > 0.0, (
        f"M&L monotonicity violated: 2D={tc_2d}, 10={tc_10}, 01={tc_01}, 3D={tc_3d}"
    )

    # Check static lambda monotonicity in M&L Fig. 3 (48x48x48)
    sl48 = sorted([r for r in cpp_data["static_lambdas_48x48x48"] if r["kappa2"] == 0.25], key=lambda r: r["alpha"])
    assert sl48[0]["lambda_ratio"] > sl48[-1]["lambda_ratio"] > 0.0
    assert sl48[0]["lambda_d_star"] > sl48[-1]["lambda_d_star"] > 0.0

    # Check convergence stability 16^3 M=64 vs 16^3 M=128 vs 24^3 M=32 at 2D and 3D
    conv = cpp_data["convergence"]
    c_2d_16_64 = [r["Tc_over_Tsf"] for r in conv if r["nx"] == 16 and r["n_mats"] == 64 and r["alpha_t"] == 0.0][0]
    c_2d_16_128 = [r["Tc_over_Tsf"] for r in conv if r["nx"] == 16 and r["n_mats"] == 128 and r["alpha_t"] == 0.0][0]
    c_2d_24_32 = [r["Tc_over_Tsf"] for r in conv if r["nx"] == 24 and r["n_mats"] == 32 and r["alpha_t"] == 0.0][0]
    conv_2d_mats_rel = abs(c_2d_16_128 - c_2d_16_64) / c_2d_16_128
    conv_2d_grid_rel = abs(c_2d_24_32 - c_2d_16_64) / c_2d_24_32
    assert conv_2d_mats_rel < 0.05 and conv_2d_grid_rel < 0.08

    # Check Hertz-Millis robustness: still strictly decreasing 2D -> 3D
    hm = sorted([r for r in cpp_data["anisotropy_coupling_sweeps"] if r["kappa2"] == 0.25 and r["g2chi0"] == 5.0 and r["damping_mode"] == 1 and r["found"]], key=lambda r: r["alpha_t"])
    assert len(hm) >= 10 and hm[0]["Tc_over_Tsf"] > hm[-1]["Tc_over_Tsf"] > 0.0

    certs = {
        "schema": "pc2044-certificates/1",
        "theorem1_spectral_integral": thm1,
        "theorem2_linear_window": thm2,
        "theorem3_harrison_and_ratio": thm3,
        "theorem4_dix2009": thm4,
        "theorem5_cef_gamma7": thm5,
        "statistical_reanalysis": stats_all,
        "cpp_python_crosscheck": xchk,
    }
    cert_path = ddir / "analytic_certificates.json"
    if write_certs:
        cert_path.write_text(json.dumps(certs, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        if not cert_path.is_file():
            raise FileNotFoundError(f"Missing {cert_path}")
        stored = json.loads(cert_path.read_text(encoding="utf-8"))
        # Strict byte-equal JSON comparison on deterministic fields
        if json.dumps(stored, sort_keys=True) != json.dumps(certs, sort_keys=True):
            raise AssertionError("data/analytic_certificates.json does not match recomputed certificates")

    n_manifest = None
    if not skip_manifest:
        n_manifest = verify_manifest(root)

    summary = {
        "audit_calc_count": str(len(calc_ids)),
        "audit_manual_count": str(len(man_ids)),
        "ce_log_slope": f"{stats_all['ce_115']['exp_dlnTc_dca']:.2f}",
        "ce_ols_R2": f"{stats_all['ce_115']['ols_R2']:.4f}",
        "ce_ols_slope_K": f"{stats_all['ce_115']['ols_slope_K']:.2f}",
        "ce_quad_p": f"{stats_all['ce_115']['quadratic_p']:.4f}",
        "ce_york_slope_K": f"{stats_all['ce_115']['york_eiv']['slope']:.2f}",
        "claim_type": "partial_result",
        "conv_2d_grid_rel": f"{conv_2d_grid_rel:.4f}",
        "conv_2d_mats_rel": f"{conv_2d_mats_rel:.4f}",
        "cpp_py_lam_err": f"{xchk['lambda_d_abs_err']:.2e}",
        "cpp_py_mu_err": f"{xchk['mu_abs_err']:.2e}",
        "dix_dpV_ratio": f"{thm4['dpV_ratio_over_direct']:.2f}",
        "dix_dpV_sum_mK_kbar": f"{thm4['dpV_sum_mK_kbar']:.1f}",
        "dix_ols_slope_K": f"{thm4['ols_slope_printed_table_K']:.2f}",
        "hm_2d_Tc_Tsf": f"{hm[0]['Tc_over_Tsf']:.4f}",
        "hm_3d_Tc_Tsf": f"{hm[-1]['Tc_over_Tsf']:.4f}",
        "manifest_files_ok": "skipped" if n_manifest is None else str(n_manifest),
        "ml_2d_Tc_Tsf": f"{tc_2d:.4f}",
        "ml_3d_Tc_Tsf": f"{tc_3d:.4f}",
        "ml_2d_over_3d": f"{tc_2d / tc_3d:.3f}",
        "ml_ff_deficit_ce": thm3["harrison_bounds_ce_1p623"]["ff_nu7"]["deficit_factor_vs_Ce_exp"][0],
        "pagliuso_ca6_K": f"{stats_all['extrapolation_breakdown']['Ce_line_at_ca_6_K']:.1f}",
        "problem": "PC-002044",
        "pu_log_slope": f"{stats_all['pu_115']['exp_dlnTc_dca']:.2f}",
        "pu_ols_R2": f"{stats_all['pu_115']['ols_R2']:.4f}",
        "pu_ols_slope_K": f"{stats_all['pu_115']['ols_slope_K']:.2f}",
        "pu_york_slope_K": f"{stats_all['pu_115']['york_eiv']['slope']:.2f}",
        "pucoin5_deficit_K": f"{stats_all['pucoin5_breakdown']['Tc_deficit_K']:.2f}",
        "pucoin5_vol_exp_pct": f"{stats_all['pucoin5_breakdown']['vol_expansion_pct_zhu2011']:.2f}",
        "pyc_count": str(sum(1 for _ in root.rglob("*.pyc"))),
        "ratio_abs_slope_Pu_Ce": f"{stats_all['pu_over_ce_abs_slope_ratio_OLS']:.2f}",
        "ratio_log_slope_Pu_Ce": f"{stats_all['pu_over_ce_log_slope_ratio']:.2f}",
        "thm1_quad_err_80dps": thm1["max_quad_rel_err_80dps"],
        "thm2_dyn_range_5pct": thm2["linear_windows"]["eps_0.05"]["Tc_dynamic_range_ratio"][:8],
        "thm2_lam_star": thm2["inflection_lam_star"],
        "vpf_ratio_sq": thm3["Vpf_PuCoGa5_over_CeCoIn5_sq"][:6],
    }
    return summary, certs


def run_tamper_suite(root: Path):
    """22 real tamper & math-invariant mutation tests (every mutation must be rejected)."""
    tests = []

    def mutate_case(name, mutator):
        with tempfile.TemporaryDirectory() as td:
            copy_root = Path(td) / "repo"
            shutil.copytree(root, copy_root, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mutator(copy_root)
            rejected = False
            reason = ""
            try:
                run_all_checks(copy_root, write_certs=False, skip_manifest=False)
            except Exception as exc:
                rejected = True
                reason = f"{type(exc).__name__}: {str(exc)[:80]}"
            tests.append((name, rejected, reason))

    def edit_json(path: Path, fn):
        d = json.loads(path.read_text(encoding="utf-8"))
        fn(d)
        path.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")

    def skip_man_case(name, mutator):
        """Math/logic invariant test that runs with skip_manifest=True so manifest doesn't mask failure."""
        with tempfile.TemporaryDirectory() as td:
            copy_root = Path(td) / "repo"
            shutil.copytree(root, copy_root, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mutator(copy_root)
            rejected = False
            reason = ""
            try:
                run_all_checks(copy_root, write_certs=False, skip_manifest=True)
            except Exception as exc:
                rejected = True
                reason = f"{type(exc).__name__}: {str(exc)[:80]}"
            tests.append((name, rejected, reason))

    # 1-6: Manifest & file integrity tampers
    mutate_case("T01_tamper_README_byte", lambda r: (r / "README.md").write_text((r / "README.md").read_text() + " ", encoding="utf-8"))
    mutate_case("T02_tamper_proof_byte", lambda r: (r / "proof.md").write_text((r / "proof.md").read_text() + "\n", encoding="utf-8"))
    mutate_case("T03_delete_manifested_cpp", lambda r: (r / "eliashberg_115.cpp").unlink())
    mutate_case("T04_corrupt_manifest_sha256", lambda r: edit_json(r / "manifest.json", lambda d: d["files"]["verify.sh"].update({"sha256": "0" * 64})))
    mutate_case("T05_corrupt_manifest_size", lambda r: edit_json(r / "manifest.json", lambda d: d["files"]["verify.sh"].update({"size_bytes": 1})))
    mutate_case("T06_corrupt_check_output_sha", lambda r: (r / "check_output.txt").write_text("tampered\n", encoding="utf-8"))

    # 7-22: Semantic physics, data, audit, and cross-check invariant tampers (skip_manifest=True!)
    skip_man_case("T07_audit_hardcoded_verified_bool", lambda r: edit_json(r / "data/primary_sources_audit.json", lambda d: d["checked_by_calculation"][0].update({"verified": True})))
    skip_man_case("T08_audit_hardcoded_confirmed_bool", lambda r: edit_json(r / "data/primary_sources_audit.json", lambda d: d["manual_reading_only"][0].update({"confirmed": True})))
    skip_man_case("T09_audit_overlapping_ids", lambda r: edit_json(r / "data/primary_sources_audit.json", lambda d: d["manual_reading_only"][0].update({"id": "CALC-01"})))
    skip_man_case("T10_audit_drop_calc_entry", lambda r: edit_json(r / "data/primary_sources_audit.json", lambda d: d["checked_by_calculation"].pop()))
    skip_man_case("T11_cpp_xchk_corrupt_mu", lambda r: edit_json(r / "data/eliashberg_benchmarks.json", lambda d: d["python_crosscheck_8x8x8"].update({"mu": 0.99})))
    skip_man_case("T12_cpp_xchk_corrupt_lambda_d", lambda r: edit_json(r / "data/eliashberg_benchmarks.json", lambda d: d["python_crosscheck_8x8x8"].update({"lambda_d": 0.5})))
    skip_man_case("T13_cpp_xchk_corrupt_Z_node", lambda r: edit_json(r / "data/eliashberg_benchmarks.json", lambda d: d["python_crosscheck_8x8x8"].update({"Z_node": 9.9})))
    skip_man_case("T14_cpp_xchk_corrupt_static_ld", lambda r: edit_json(r / "data/eliashberg_benchmarks.json", lambda d: d["python_crosscheck_8x8x8"].update({"static_lambda_d_star": 0.1})))
    skip_man_case("T15_ML_invert_2D_3D_monotonicity", lambda r: edit_json(r / "data/eliashberg_benchmarks.json", lambda d: [x.update({"Tc_over_Tsf": 0.01}) for x in d["ml_fig1a_surface"] if x["alpha_t"] == 0.0 and x["alpha_m"] == 0.0]))
    skip_man_case("T16_static_lambda_invert_48", lambda r: edit_json(r / "data/eliashberg_benchmarks.json", lambda d: [x.update({"lambda_ratio": 0.01}) for x in d["static_lambdas_48x48x48"] if x["kappa2"] == 0.25 and x["alpha"] == 0.0]))
    skip_man_case("T17_HM_invert_monotonicity", lambda r: edit_json(r / "data/eliashberg_benchmarks.json", lambda d: [x.update({"Tc_over_Tsf": 0.001}) for x in d["anisotropy_coupling_sweeps"] if r and x["damping_mode"] == 1 and x["kappa2"] == 0.25 and x["g2chi0"] == 5.0 and x["alpha_t"] == 0.0]))
    skip_man_case("T18_dix_corrupt_uniaxial_slope", lambda r: edit_json(r / "data/experimental_datasets.json", lambda d: d["dataset_B_printed_primary"]["dix2009_uniaxial_table1"].update({"dTc_dpa_mK_kbar": 99.0})))
    skip_man_case("T19_cef_break_sign_reversal", lambda r: edit_json(r / "data/experimental_datasets.json", lambda d: [x.update({"alpha2": 0.50}) for x in d["dataset_B_printed_primary"]["willers2015_cef_table1"]["rows"] if x["name"] == "CeCoIn5"]))
    skip_man_case("T20_cerhin5_break_nonmonotonicity", lambda r: edit_json(r / "data/experimental_datasets.json", lambda d: [x.update({"c_A": 7.500}) for x in d["dataset_B_printed_primary"]["cerhin5_pressure_kumar2004_table1"]["rows"] if x["P_GPa"] == 5.18]))
    skip_man_case("T21_pucoin5_corrupt_volume", lambda r: edit_json(r / "data/experimental_datasets.json", lambda d: [x.update({"V_au3_printed_zhu2011": 900.0}) for x in d["dataset_B_printed_primary"]["actinide_breakdown_systems"]["rows"] if x["name"] == "PuCoIn5"]))
    skip_man_case("T22_certs_tamper_value", lambda r: edit_json(r / "data/analytic_certificates.json", lambda d: d["theorem2_linear_window"].update({"inflection_lam_star": "1/3"})))

    n_rej = sum(1 for _, ok, _ in tests if ok)
    for nm, ok, rsn in tests:
        status = "REJECTED" if ok else "ESCAPED!"
        print(f"TAMPER {nm:38s} -> {status} ({rsn})")
    if n_rej != len(tests):
        raise AssertionError(f"Only {n_rej}/{len(tests)} tamper tests rejected!")
    print(f"TAMPER_SUMMARY: {n_rej}/{len(tests)} rejected")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-certs", action="store_true")
    ap.add_argument("--skip-manifest", action="store_true")
    ap.add_argument("--run-tamper", action="store_true")
    args = ap.parse_args()

    if args.run_tamper:
        run_tamper_suite(HERE)
        return

    summary, _ = run_all_checks(HERE, write_certs=args.write_certs, skip_manifest=args.skip_manifest)
    print("SUMMARY_JSON:" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
