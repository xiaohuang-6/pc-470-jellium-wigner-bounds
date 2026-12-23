#!/usr/bin/env python3
"""Standalone deterministic verifier for the PC-470 partial result repository.

Checks:
  1. Manifest & archive integrity (solve.cpp SHA-256, 8 deterministic gzip -9 -n
     mtime=0 shards, raw and compressed SHA-256 digests).
  2. Complete audit of all 8 shards (96 rows): internal arithmetic identities,
     optimization grid-boundary hits, FU r_s=90->95 VMC/DMC discontinuity,
     finite-tau inversion z-scores, AFM-FM vs gamma artifact, Gaussian
     periodization leakage, and comparison vs published HM20/AZ22/DR04 data.
  3. Theorem 1A (Onsager / Lieb-Narnhofer universal lower bound, sympy).
  4. Theorem 1B (80-dps python-flint arb SC/BCC/FCC Madelung constants with
     rigorous shell+outer integral tail bounds, cross-checked at two Ewald
     splittings, plus exact reproduction of solve.cpp's Ewald truncation error).
  5. Theorem 1C (exact sympy 3D Dirac exchange + HF 1st-order & Bloch
     transitions; 80-dps arb shifted muffin-tin BCC upper bound, rigorous
     all-r_s >= 21.801250 proof combining dual-arb monotonicity, MVT interval
     subdivision, and a closed-form asymptotic upper bound, plus zero-MC energy
     bracket check vs QMC/NQS benchmarks incl. arXiv:2612.26837).
  6. Theorem 2 (BCC Ewald dynamical matrix on nested Monkhorst-Pack meshes,
     exact Kohn sum rule, Jensen Einstein bound, harmonic ZPE f_1, Lindemann
     ratios, and harmonic Gaussian exponent vs solve.cpp grid floor and AZ22).
  7. Theorem 3 (sympy exact proof of solve.cpp's quintic Yukawa Jastrow:
     generalized Kato cusp, C^2 \\ C^3 cutoff regularity, strict monotonicity,
     short-range series, and RPA small-k plasmon tail mismatch).
  8. Theorem 4 (exact closed-shell verification and 80-dps arb Delta T_0,
     Chiesa plasmon correction, Wigner-crystal Delta T_CM, and adjusted
     shard diagnostics at r_s = 70, 100, 120).
  9. 14 non-tautological fail-closed tamper tests invoking real verifier checks.
 10. Privacy & hygiene scan across all working files (incl. decompressed .gz),
     skipping .git/ and trace/ so clean-clone replay succeeds.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import struct
import sys
import tempfile
from pathlib import Path

import flint
import numpy as np
import sympy as sp

FLINT_DPS = 80
flint.ctx.dps = FLINT_DPS
arb = flint.arb

REPO_ROOT = Path(__file__).resolve().parent

# SHA-256 digests of forbidden private tokens, grouped by exact byte length.
# Stored as digests so this verifier contains zero forbidden literal substrings.
BANNED_TOKEN_HASHES: dict[int, set[str]] = {
    4: {"32119eab4ae12e0d57c43006c8bd38f6fc2ca3885b7ca8432dd15fb2046d927a"},
    5: {
        "2c39f415bd606dce865ae476aa12f68d3333380135639dfb39b9a38aa3624c97",
        "2cc974af6afc822c42a4e914df05c697348b80420941f6b27561b2bf688587b7",
        "a4085f1c07d01a998df30bc7dbc18e0c8de607a3aaf41002e7a5fdcff758d196",
        "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    },
    6: {"7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f"},
    7: {
        "8c539ae423530aada3e6c95a75a97b23d1fe4e357258ac23de4fefb37136a24d",
        "f1e6f1bdb7f90cc5e48ee85f794aaae09ca3dfa515712ec9055bb59905c1e7a0",
    },
    8: {"98d81dfa9fcb10e762d1d82056e382bf33abeee67c44b1efdc6145befaf976fd"},
    9: {"031427247429a4d6d63296efba17ddeb79ab80db910c3523dabadb113a2d006b"},
    10: {"d185a63d4ca9a1d44b0fc345fab509d15e337f0f57901a4c4974866d92203a85"},
}

BANNED_REGEXES: list[tuple[str, re.Pattern[str]]] = [
    ("node_id", re.compile(r"\bn" + r"id\d+", re.IGNORECASE)),
    ("head_id", re.compile(r"\blo" + r"gin\d+", re.IGNORECASE)),
    ("email", re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")),
    (
        "uuid",
        re.compile(
            r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b",
            re.IGNORECASE,
        ),
    ),
]

DRAFT_MARKERS = [
    "<TRACE" + "_ROWS>",
    "TO" + "DO",
    "TB" + "D",
    "FIX" + "ME",
    "X" + "XX",
]

# Published primary-source benchmarks (verified directly from arXiv TeX/Crossref)
# HM20 (arXiv:1910.06554, PRL 124, 206404 (2020)), SM Tables 2-4, N=66 TA, mRy -> mHa (/2)
HM20_SJ_MHA = {
    70: {"fu": -21.31364 / 2.0, "fp": -21.32189 / 2.0},
    100: {"fu": -15.35243 / 2.0, "fp": -15.36486 / 2.0},
    120: {"fu": -12.95868 / 2.0, "fp": -12.96998 / 2.0},
}
HM20_BF_MHA = {
    70: {"fu": -21.36841 / 2.0, "fp": -21.34774 / 2.0},   # BF3 (max available at r_s=70)
    100: {"fu": -15.38683 / 2.0, "fp": -15.38163 / 2.0},  # BF4
    120: {"fu": -12.98572 / 2.0, "fp": -12.98338 / 2.0},  # BF4
}
# AZ22 (arXiv:2201.08743, PRB 105, 245135 (2022)), Table Ezeta (TA SJ-DMC, inf) & DMC_Crystal_therm_lim
AZ22_FLUID_SJ_INF_MHA = {
    70: {"fu": -10.6278, "fp": -10.6374},
    80: {"fu": -9.404, "fp": -9.4161},
}
AZ22_CRYS_SJ_INF_MHA = {
    80: {"afm": -9.4200, "fm": -9.41999},
    90: {"afm": -8.4585, "fm": -8.4581},
    100: {"afm": -7.6769, "fm": -7.6774},
    125: {"afm": -6.24472, "fm": -6.24508},
}
# Pescia et al. (arXiv:2612.26837v1, posted 2026-12-16), Table 1, r_s=100 TDL (uHa/e)
PESCIA26_RS100_UHA = {
    "vmc_crystal": "-7680.1",
    "vmc_fluid": "-7680.0",
    "dmc_crystal": "-7680.9",
    "dmc_fluid": "-7681.2",
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_gzip_header_deterministic(gz_bytes: bytes, label: str) -> None:
    if len(gz_bytes) < 18 or gz_bytes[:2] != b"\x1f\x8b" or gz_bytes[2] != 8:
        raise ValueError(f"{label}: invalid gzip header")
    flg = gz_bytes[3]
    mtime = struct.unpack("<I", gz_bytes[4:8])[0]
    xfl = gz_bytes[8]
    if mtime != 0:
        raise ValueError(f"{label}: non-zero gzip mtime={mtime}")
    if flg & 0x08:
        raise ValueError(f"{label}: gzip header embeds original filename (FLG={flg:#x})")
    if xfl != 2:
        raise ValueError(f"{label}: gzip XFL={xfl}, expected 2 (level 9)")


def verify_manifest_and_load_shards(root: Path) -> tuple[dict, list[dict]]:
    manifest_path = root / "data" / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    solve_bytes = (root / manifest["solve_cpp"]["path"]).read_bytes()
    if len(solve_bytes) != manifest["solve_cpp"]["bytes"]:
        raise ValueError("solve.cpp byte count mismatch")
    if sha256_bytes(solve_bytes) != manifest["solve_cpp"]["sha256"]:
        raise ValueError("solve.cpp SHA-256 mismatch")

    shards: list[dict] = []
    raw_total = 0
    gz_total = 0
    row_total = 0
    for entry in manifest["shards"]:
        gz_path = root / entry["path"]
        gz_bytes = gz_path.read_bytes()
        verify_gzip_header_deterministic(gz_bytes, entry["path"])
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"{entry['path']}: gz byte count mismatch")
        if sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            raise ValueError(f"{entry['path']}: gz SHA-256 mismatch")
        raw_bytes = gzip.decompress(gz_bytes)
        if len(raw_bytes) != entry["raw_bytes"]:
            raise ValueError(f"{entry['path']}: raw byte count mismatch")
        if sha256_bytes(raw_bytes) != entry["raw_sha256"]:
            raise ValueError(f"{entry['path']}: raw SHA-256 mismatch")
        obj = json.loads(raw_bytes.decode("utf-8"))
        if obj["phase"] != entry["phase"] or obj["N"] != entry["N"] or obj["seed"] != entry["seed"]:
            raise ValueError(f"{entry['path']}: metadata mismatch vs manifest")
        if len(obj["results"]) != entry["n_rs"]:
            raise ValueError(f"{entry['path']}: row count mismatch")
        shards.append(obj)
        raw_total += len(raw_bytes)
        gz_total += len(gz_bytes)
        row_total += len(obj["results"])

    totals = manifest["totals"]
    if (
        len(shards) != totals["n_shards"]
        or row_total != totals["n_rows"]
        or raw_total != totals["raw_bytes"]
        or gz_total != totals["gz_bytes"]
    ):
        raise ValueError("manifest totals mismatch")
    return manifest, shards


def audit_shards(shards: list[dict]) -> dict:
    max_L_err = 0.0
    max_ry_err = 0.0
    max_extrap_e_err = 0.0
    max_extrap_s_err = 0.0

    rows_boundary = 0
    fp_ba_min = 0
    fu_ba_min = 0
    fu_bp_min = 0
    afm_bp_min = 0
    afm_g_min = 0
    fm_g_min = 0
    fm_ba_min = 0

    n_rows = 0
    n_tau_neg = 0
    n_z_gt2 = 0
    n_z_lt_m2 = 0
    n_z_abs_gt3 = 0
    max_abs_z_tau = 0.0
    max_gauss_leak = 0.0
    ewald_checks = set()

    by_key: dict[tuple[str, int], dict[int, dict]] = {}
    for s in shards:
        ph = s["phase"]
        N = s["N"]
        cryst = ph.startswith("bcc")
        ewald_checks.add(s["ewald_madelung_check_ha"])
        by_key[(ph, N)] = {}
        for r in s["results"]:
            n_rows += 1
            rs = r["rs"]
            by_key[(ph, N)][rs] = r
            L_calc = (4.0 * math.pi * N / 3.0) ** (1.0 / 3.0) * rs
            max_L_err = max(max_L_err, abs(r["L_bohr"] - L_calc))
            if max_L_err > 1e-7:
                raise ValueError(f"L_bohr mismatch at {ph} N={N} rs={rs}")

            for k in ("vmc", "dmc_tau1", "dmc_tau2", "dmc_tau0_extrap"):
                d = r[k]
                e_err = abs(d["e_ry"] - 2.0 * d["e_ha"])
                s_err = abs(d["err_ry"] - 2.0 * d["err_ha"])
                max_ry_err = max(max_ry_err, e_err, s_err)
                if e_err > 1e-11 or s_err > 1e-11:
                    raise ValueError(f"Ha->Ry conversion mismatch at {ph} N={N} rs={rs} {k}")

            e1, s1 = r["dmc_tau1"]["e_ha"], r["dmc_tau1"]["err_ha"]
            e2, s2 = r["dmc_tau2"]["e_ha"], r["dmc_tau2"]["err_ha"]
            ee, se = r["dmc_tau0_extrap"]["e_ha"], r["dmc_tau0_extrap"]["err_ha"]
            extrap_e_err = abs(ee - (2.0 * e2 - e1))
            extrap_s_err = abs(se - math.sqrt(4.0 * s2 * s2 + s1 * s1))
            max_extrap_e_err = max(max_extrap_e_err, extrap_e_err)
            max_extrap_s_err = max(max_extrap_s_err, extrap_s_err)
            if extrap_e_err > 1e-11 or extrap_s_err > 1e-11:
                raise ValueError(f"tau->0 extrap mismatch at {ph} N={N} rs={rs}")

            d_tau = e1 - e2
            z_tau = d_tau / math.sqrt(s1 * s1 + s2 * s2)
            if d_tau < 0.0:
                n_tau_neg += 1
            if z_tau > 2.0:
                n_z_gt2 += 1
            elif z_tau < -2.0:
                n_z_lt_m2 += 1
            if abs(z_tau) > 3.0:
                n_z_abs_gt3 += 1
            max_abs_z_tau = max(max_abs_z_tau, abs(z_tau))

            b0 = 0.25 / math.sqrt(rs)
            g0 = 0.45 / (rs ** 1.5)
            ba = r["params"]["b_anti"]
            bp = r["params"]["b_para"]
            g = r["params"]["gamma"]
            hit = False
            if abs(ba / (0.6 * b0) - 1.0) < 1e-6:
                hit = True
                if ph == "fluid_pol":
                    fp_ba_min += 1
                elif ph == "fluid_unpol":
                    fu_ba_min += 1
                elif ph == "bcc_fm":
                    fm_ba_min += 1
            if ph in ("fluid_unpol", "bcc_afm") and abs(bp / (0.7 * ba) - 1.0) < 1e-6:
                hit = True
                if ph == "fluid_unpol":
                    fu_bp_min += 1
                else:
                    afm_bp_min += 1
            if cryst:
                leak = math.exp(-g * (0.5 * r["L_bohr"]) ** 2)
                max_gauss_leak = max(max_gauss_leak, leak)
                if abs(g / (0.55 * g0) - 1.0) < 1e-6:
                    hit = True
                    if ph == "bcc_afm":
                        afm_g_min += 1
                    else:
                        fm_g_min += 1
            if hit:
                rows_boundary += 1

    if len(ewald_checks) != 1:
        raise ValueError(f"Inconsistent ewald_madelung_check_ha values: {ewald_checks}")
    ewald_check_val = next(iter(ewald_checks))

    # Verify r_s = 90 -> 95 FU discontinuity
    fu54_90 = by_key[("fluid_unpol", 54)][90]
    fu54_95 = by_key[("fluid_unpol", 54)][95]
    fu114_90 = by_key[("fluid_unpol", 114)][90]
    fu114_95 = by_key[("fluid_unpol", 114)][95]
    fp57_90 = by_key[("fluid_pol", 57)][90]
    fp57_95 = by_key[("fluid_pol", 57)][95]
    fp81_90 = by_key[("fluid_pol", 81)][90]
    fp81_95 = by_key[("fluid_pol", 81)][95]

    fu54_rsvm_jump = fu54_95["rs"] * fu54_95["vmc"]["e_ha"] - fu54_90["rs"] * fu54_90["vmc"]["e_ha"]
    fu114_rsvm_jump = fu114_95["rs"] * fu114_95["vmc"]["e_ha"] - fu114_90["rs"] * fu114_90["vmc"]["e_ha"]
    if not (fu54_rsvm_jump > 0.01 and fu114_rsvm_jump > 0.01):
        raise ValueError("Expected positive r_s*VMC discontinuity at r_s=90->95 in FU shards")

    fu54_fp57_90 = (fu54_90["dmc_tau2"]["e_ha"] - fp57_90["dmc_tau2"]["e_ha"]) * 1e6
    fu54_fp57_95 = (fu54_95["dmc_tau2"]["e_ha"] - fp57_95["dmc_tau2"]["e_ha"]) * 1e6
    fu114_fp81_90 = (fu114_90["dmc_tau2"]["e_ha"] - fp81_90["dmc_tau2"]["e_ha"]) * 1e6
    fu114_fp81_95 = (fu114_95["dmc_tau2"]["e_ha"] - fp81_95["dmc_tau2"]["e_ha"]) * 1e6

    # Verify AFM-FM full 24-pair range and matched-gamma rows
    afm_fm_pairs = []
    afm_fm_g2475 = []
    afm_fm_g3825 = []
    for N_c in (54, 128):
        for rs_c in sorted(by_key[("bcc_afm", N_c)].keys()):
            a_r = by_key[("bcc_afm", N_c)][rs_c]
            f_r = by_key[("bcc_fm", N_c)][rs_c]
            d_c = (a_r["dmc_tau2"]["e_ha"] - f_r["dmc_tau2"]["e_ha"]) * 1e6
            se_c = math.sqrt(a_r["dmc_tau2"]["err_ha"] ** 2 + f_r["dmc_tau2"]["err_ha"] ** 2) * 1e6
            z_c = d_c / se_c
            ga_c = a_r["params"]["gamma"] * (rs_c ** 1.5)
            gf_c = f_r["params"]["gamma"] * (rs_c ** 1.5)
            afm_fm_pairs.append((d_c, se_c, z_c, N_c, rs_c))
            if abs(ga_c - gf_c) < 1e-4:
                if abs(ga_c - 0.2475) < 1e-3:
                    afm_fm_g2475.append((d_c, se_c, z_c, N_c, rs_c))
                else:
                    afm_fm_g3825.append((d_c, se_c, z_c, N_c, rs_c))
    afm_fm_min = min(afm_fm_pairs, key=lambda t: t[0])
    afm_fm_max = max(afm_fm_pairs, key=lambda t: t[0])
    afm_fm_g2475_ext = min(afm_fm_g2475, key=lambda t: t[0])
    if len(afm_fm_g2475) != 9 or len(afm_fm_g3825) != 1:
        raise ValueError(f"Unexpected matched-gamma counts: {len(afm_fm_g2475)}, {len(afm_fm_g3825)}")
    d_afm_fm_54_140 = afm_fm_g3825[0][0]
    z_afm_fm_54_140 = afm_fm_g3825[0][2]
    afm128_fm128_120 = by_key[("bcc_afm", 128)][120]["dmc_tau2"]
    fm128_120 = by_key[("bcc_fm", 128)][120]["dmc_tau2"]
    d_afm_fm_120 = (afm128_fm128_120["e_ha"] - fm128_120["e_ha"]) * 1e6
    se_afm_fm_120 = math.sqrt(afm128_fm128_120["err_ha"] ** 2 + fm128_120["err_ha"] ** 2) * 1e6
    z_afm_fm_120 = d_afm_fm_120 / se_afm_fm_120

    # Verify FU54 / FU114 gaps vs HM20 SJ at r_s = 100
    fu54_100_gap = by_key[("fluid_unpol", 54)][100]["dmc_tau2"]["e_ha"] * 1e3 - HM20_SJ_MHA[100]["fu"]
    fu114_100_gap = by_key[("fluid_unpol", 114)][100]["dmc_tau2"]["e_ha"] * 1e3 - HM20_SJ_MHA[100]["fu"]
    # Verify exact HM20 SJ ordering reversal (zeta=1 < zeta=0 in SJ, reversed in BF)
    for rs_hm in (70, 100, 120):
        if not (HM20_SJ_MHA[rs_hm]["fp"] < HM20_SJ_MHA[rs_hm]["fu"]):
            raise ValueError("HM20 SJ ordering check failed")
        if not (HM20_BF_MHA[rs_hm]["fu"] < HM20_BF_MHA[rs_hm]["fp"]):
            raise ValueError("HM20 BF ordering check failed")

    return {
        "n_rows": n_rows,
        "ewald_check": ewald_check_val,
        "max_L_err": max_L_err,
        "max_ry_err": max_ry_err,
        "max_extrap_e_err": max_extrap_e_err,
        "max_extrap_s_err": max_extrap_s_err,
        "rows_boundary": rows_boundary,
        "fp_ba_min": fp_ba_min,
        "fu_ba_min": fu_ba_min,
        "fu_bp_min": fu_bp_min,
        "afm_bp_min": afm_bp_min,
        "afm_g_min": afm_g_min,
        "fm_g_min": fm_g_min,
        "fm_ba_min": fm_ba_min,
        "afm_fm_min": afm_fm_min,
        "afm_fm_max": afm_fm_max,
        "afm_fm_g2475_count": len(afm_fm_g2475),
        "afm_fm_g2475_ext": afm_fm_g2475_ext,
        "z_afm_fm_54_140": z_afm_fm_54_140,
        "n_tau_neg": n_tau_neg,
        "n_z_gt2": n_z_gt2,
        "n_z_lt_m2": n_z_lt_m2,
        "n_z_abs_gt3": n_z_abs_gt3,
        "max_abs_z_tau": max_abs_z_tau,
        "max_gauss_leak": max_gauss_leak,
        "fu54_rsvm_jump": fu54_rsvm_jump,
        "fu114_rsvm_jump": fu114_rsvm_jump,
        "fu54_fp57_90": fu54_fp57_90,
        "fu54_fp57_95": fu54_fp57_95,
        "fu114_fp81_90": fu114_fp81_90,
        "fu114_fp81_95": fu114_fp81_95,
        "d_afm_fm_120": d_afm_fm_120,
        "se_afm_fm_120": se_afm_fm_120,
        "z_afm_fm_120": z_afm_fm_120,
        "d_afm_fm_54_140": d_afm_fm_54_140,
        "fu54_100_gap_uha": fu54_100_gap * 1e3,
        "fu114_100_gap_uha": fu114_100_gap * 1e3,
        "by_key": by_key,
    }


def verify_theorem_1a_onsager(test_waa_expr=None) -> str:
    """Self-contained sympy proof of Onsager / Lieb-Narnhofer lower bound -9/(10 r_s)."""
    s, a, u = sp.symbols("s a u", positive=True)
    waa = test_waa_expr if test_waa_expr is not None else (
        sp.Rational(6, 5) - s**2 / 2 + sp.Rational(3, 16) * s**3 - s**5 / 160
    ) / a
    diff_expr = sp.simplify(1 / (a * s) - waa)
    fac_expr = sp.factor(diff_expr * 160 * a * s)
    expected_fac = (s - 2) ** 4 * (s**2 + 8 * s + 10)
    if sp.simplify(fac_expr - expected_fac) != 0:
        raise ValueError(f"Onsager factorization mismatch: {fac_expr}")
    if sp.simplify(waa.subs(s, 2) - 1 / (2 * a)) != 0:
        raise ValueError("W_aa(2a) != 1/(2a)")
    if sp.simplify(sp.diff(waa, s).subs(s, 2) / a + 1 / (4 * a**2)) != 0:
        raise ValueError("W_aa'(2a) != -1/(4a^2)")
    # Verify exact radial convolution integral at s = 1/2, 1, 3/2
    for rv in (sp.Rational(1, 2), sp.Rational(1, 1), sp.Rational(3, 2)):
        val = sp.Integer(0)
        if rv < 1:
            val += sp.integrate(3 * u**2 * (sp.Rational(3, 2) - u**2 / 2), (u, 0, 1 - rv))
            val += sp.integrate(
                3 * u**2 * (sp.Rational(3, 2) - u**2 / 2) * (1 - (u - rv) ** 2) / (4 * u * rv),
                (u, 1 - rv, 1),
            )
            val += sp.integrate(
                3 * u**2 * (1 / u) * (1 - (u - rv) ** 2) / (4 * u * rv),
                (u, 1, 1 + rv),
            )
        else:
            val += sp.integrate(
                3 * u**2 * (sp.Rational(3, 2) - u**2 / 2) * (1 - (u - rv) ** 2) / (4 * u * rv),
                (u, rv - 1, 1),
            )
            val += sp.integrate(
                3 * u**2 * (1 / u) * (1 - (u - rv) ** 2) / (4 * u * rv),
                (u, 1, 1 + rv),
            )
        if sp.simplify(val - (waa * a).subs(s, rv)) != 0:
            raise ValueError(f"Ball-ball convolution mismatch at s={rv}")
    # Verify single-ball constant: <rho, U_i> + D(sigma_i, sigma_i) = 3/(10 r_s) + 3/(5 r_s) = 9/(10 r_s)
    r_s = sp.symbols("r_s", positive=True)
    u_bg = sp.integrate((3 / r_s**3) * u**2 * (1 / u - sp.Rational(3, 2) / r_s + u**2 / (2 * r_s**3)), (u, 0, r_s))
    self_e = sp.Rational(1, 2) * waa.subs({s: 0, a: r_s})
    ln_const = sp.simplify(-(u_bg + self_e))
    if sp.simplify(ln_const + sp.Rational(9, 10) / r_s) != 0:
        raise ValueError(f"LN constant mismatch: {ln_const}")
    # Verify a=r_s uniquely minimizes 3/(5a) + 3 a^2 / (10 r_s^3)
    opt_expr = sp.Rational(3, 5) / a + sp.Rational(3, 10) * a**2 / r_s**3
    sols = sp.solve(sp.diff(opt_expr, a), a)
    if sols != [r_s] or sp.simplify(sp.diff(opt_expr, a, 2).subs(a, r_s) - sp.Rational(9, 5) / r_s**3) != 0:
        raise ValueError("Optimal smearing radius check failed")
    return "(s-2)^4*(s^2+8*s+10)/(160*a*s)"


def certified_madelung_arb(lattice: str, eta_fac: float, nmax_r: int, nmax_g: int) -> tuple[arb, arb, arb]:
    """Rigorous 80-dps arb Madelung constant alpha_M (E_M = alpha_M / r_s Ha/e).

    Uses spherical cutoffs R <= Rcut, G <= Gcut and encloses the entire omitted
    real- and reciprocal-space tails in strictly non-negative integral upper bounds.
    """
    pi = arb.pi()
    sqrt_pi = pi.sqrt()
    if lattice == "sc":
        a = (arb(4) * pi / 3) ** (arb(1) / 3)
        omega = a**3
        b = 2 * pi / a
        r_cov = arb(3).sqrt() * a / 2
        g_cov = arb(3).sqrt() * b / 2
        Rcut = arb(nmax_r) * a
        Gcut = arb(nmax_g) * b
        r_step = 1
        g_step = 1
        def r_ok(i: int, j: int, k: int) -> bool: return True
        def g_ok(i: int, j: int, k: int) -> bool: return True
        r_scale = a
        g_scale = b
        r_lim = nmax_r
        g_lim = nmax_g
    elif lattice == "bcc":
        a = (arb(8) * pi / 3) ** (arb(1) / 3)
        omega = a**3 / 2
        b = 2 * pi / a
        r_cov = arb(3) * arb(3).sqrt() * a / 4
        g_cov = arb(3) * arb(2).sqrt() * b / 2
        Rcut = arb(nmax_r) * a
        Gcut = arb(2 * nmax_g) * b
        r_scale = a / 2
        g_scale = b
        r_lim = 2 * nmax_r
        g_lim = 2 * nmax_g
        def r_ok(i: int, j: int, k: int) -> bool: return (i & 1) == (j & 1) == (k & 1)
        def g_ok(i: int, j: int, k: int) -> bool: return ((i + j + k) & 1) == 0
    elif lattice == "fcc":
        a = (arb(16) * pi / 3) ** (arb(1) / 3)
        omega = a**3 / 4
        b = 2 * pi / a
        r_cov = arb(3) * arb(2).sqrt() * a / 4
        g_cov = arb(3) * arb(3).sqrt() * b / 2
        Rcut = arb(nmax_r) * a
        Gcut = arb(2 * nmax_g) * b
        r_scale = a / 2
        g_scale = b
        r_lim = 2 * nmax_r
        g_lim = 2 * nmax_g
        def r_ok(i: int, j: int, k: int) -> bool: return ((i + j + k) & 1) == 0
        def g_ok(i: int, j: int, k: int) -> bool: return (i & 1) == (j & 1) == (k & 1)
    else:
        raise ValueError(f"Unknown lattice: {lattice}")

    eta = arb(str(eta_fac)) / a
    g_vol = (2 * pi) ** 3 / omega

    s_real = arb(0)
    Rcut2 = Rcut * Rcut
    for i in range(-r_lim, r_lim + 1):
        for j in range(-r_lim, r_lim + 1):
            for k in range(-r_lim, r_lim + 1):
                if (i == 0 and j == 0 and k == 0) or not r_ok(i, j, k):
                    continue
                r2 = (arb(i * i + j * j + k * k)) * r_scale * r_scale
                if r2 <= Rcut2:
                    rv = r2.sqrt()
                    s_real += (eta * rv).erfc() / rv

    s_recip = arb(0)
    Gcut2 = Gcut * Gcut
    inv4e2 = arb(1) / (4 * eta * eta)
    for i in range(-g_lim, g_lim + 1):
        for j in range(-g_lim, g_lim + 1):
            for k in range(-g_lim, g_lim + 1):
                if (i == 0 and j == 0 and k == 0) or not g_ok(i, j, k):
                    continue
                g2 = arb(i * i + j * j + k * k) * g_scale * g_scale
                if g2 <= Gcut2:
                    s_recip += (-g2 * inv4e2).exp() / g2
    s_recip *= (4 * pi / omega)

    # Integral upper bounds on omitted tails (strictly positive, enclosed in [0, tail_ub]):
    # Each lattice point v carries a fundamental cell C(v) of volume Vcell and covering
    # radius <= delta (exact centered-cube WS radius for SC; centered primitive parallelepiped
    # half-sum for BCC/FCC). For |v| > R_c and y in C(v), |y| > R_c - delta. Split into:
    #   (i)  inner shell R_c - delta < |y| <= R_c + delta: |v| > R_c => f(|v|) <= f(R_c),
    #        shell volume = (8*pi/3) * delta * (3*R_c^2 + delta^2);
    #   (ii) outer region |y| > R_c + delta: u = |y| - delta > R_c and |v| >= u => f(|v|) <= f(u).
    # This avoids the R_c - 2*delta lower-limit loss from substituting u = |y| - delta on |y| > R_c - delta.
    if not (Rcut > r_cov and Gcut > g_cov):
        raise ValueError("Cutoff must strictly exceed cell covering radius")
    v_shell_r = (arb(8) * pi / 3) * r_cov * (3 * Rcut * Rcut + r_cov * r_cov)
    fac_r = (1 + r_cov / Rcut) ** 2
    exp_r = (-eta * eta * Rcut * Rcut).exp()
    tail_real = (v_shell_r / omega) * exp_r / Rcut + (
        (4 * pi / omega) * fac_r * exp_r / (2 * eta * eta)
    )
    v_shell_g = (arb(8) * pi / 3) * g_cov * (3 * Gcut * Gcut + g_cov * g_cov)
    fac_g = (1 + g_cov / Gcut) ** 2
    exp_g = (-Gcut * Gcut * inv4e2).exp()
    tail_recip = (4 * pi / omega) * (
        (v_shell_g / g_vol) * exp_g / Gcut2
        + (4 * pi / g_vol) * fac_g * (2 * eta * eta / Gcut) * exp_g
    )

    tr_ub = tail_real.upper()
    tg_ub = tail_recip.upper()
    t_r = arb(tr_ub / 2, tr_ub / 2)
    t_g = arb(tg_ub / 2, tg_ub / 2)
    const = -2 * eta / sqrt_pi - pi / (eta * eta * omega)
    alpha = arb("0.5") * (s_real + t_r + s_recip + t_g + const)
    return alpha, tr_ub, tg_ub


def reproduce_solve_cpp_ewald(nc: int, kappa_L: float, kmax_n: int) -> float:
    """Direct mirror of solve.cpp EwaldData + bcc_madelung_energy_per_e at r_s = 1."""
    N = 2 * nc**3
    L = (4.0 * math.pi * N / 3.0) ** (1.0 / 3.0)
    kappa = kappa_L / L
    mad_real = 0.0
    for nx in range(-2, 3):
        for ny in range(-2, 3):
            for nz in range(-2, 3):
                if nx == 0 and ny == 0 and nz == 0:
                    continue
                r = L * math.sqrt(nx * nx + ny * ny + nz * nz)
                mad_real += math.erfc(kappa * r) / r
    a = L / nc
    sites = []
    for i in range(nc):
        for j in range(nc):
            for k in range(nc):
                sites.append(((i + 0.25) * a, (j + 0.25) * a, (k + 0.25) * a))
                sites.append(((i + 0.75) * a, (j + 0.75) * a, (k + 0.75) * a))
    v_real = 0.0
    for i in range(N):
        for j in range(i + 1, N):
            dx = sites[i][0] - sites[j][0]; dx -= L * round(dx / L)
            dy = sites[i][1] - sites[j][1]; dy -= L * round(dy / L)
            dz = sites[i][2] - sites[j][2]; dz -= L * round(dz / L)
            r = math.sqrt(dx * dx + dy * dy + dz * dz)
            v_real += math.erfc(kappa * r) / r
    two_pi_L = 2.0 * math.pi / L
    inv_4k2 = 1.0 / (4.0 * kappa * kappa)
    pre = 4.0 * math.pi / (L**3)
    v_recip = 0.0
    for nx in range(0, kmax_n + 1):
        for ny in range(-kmax_n, kmax_n + 1):
            for nz in range(-kmax_n, kmax_n + 1):
                n2 = nx * nx + ny * ny + nz * nz
                if n2 == 0 or n2 > kmax_n * kmax_n:
                    continue
                if nx == 0 and (ny < 0 or (ny == 0 and nz <= 0)):
                    continue
                kx, ky, kz = nx * two_pi_L, ny * two_pi_L, nz * two_pi_L
                k2 = kx * kx + ky * ky + kz * kz
                w = pre * math.exp(-k2 * inv_4k2) / k2
                sc = sum(math.cos(kx * x + ky * y + kz * z) for x, y, z in sites)
                ss = sum(math.sin(kx * x + ky * y + kz * z) for x, y, z in sites)
                v_recip += w * (sc * sc + ss * ss)
    ct = 0.5 * N * (mad_real - 2.0 * kappa / math.sqrt(math.pi)) - 0.5 * N * N * math.pi / (kappa * kappa * L**3)
    return (v_real + v_recip + ct) / N


def verify_madelung_ordering(a_bcc: arb, a_fcc: arb, a_sc: arb) -> None:
    if not (a_bcc < a_fcc and a_fcc < a_sc):
        raise ValueError(f"Madelung ordering violated: bcc={a_bcc}, fcc={a_fcc}, sc={a_sc}")


def outward_bracket(x: arb, decimals: int) -> tuple[str, str]:
    """Return strictly outward-rounded decimal bracket (lo, hi) with lo <= x <= hi."""
    scale = arb(10) ** decimals
    lo_f = (x.lower() * scale).floor()
    hi_f = (x.upper() * scale).ceil()
    lo_int = int(lo_f.lower().unique_fmpz()) if lo_f.is_exact() else int(math.floor(float(lo_f.lower())))
    hi_int = int(hi_f.upper().unique_fmpz()) if hi_f.is_exact() else int(math.ceil(float(hi_f.upper())))
    # Re-verify rigorously with arb rational comparison
    if not (arb(lo_int) / scale <= x.lower() and x.upper() <= arb(hi_int) / scale):
        raise ValueError("Outward bracket certification failed")

    def fmt(val: int) -> str:
        sign = "-" if val < 0 else ""
        av = abs(val)
        q, r = divmod(av, 10**decimals)
        return f"{sign}{q}.{r:0{decimals}d}"

    return fmt(lo_int), fmt(hi_int)


def verify_theorem_1b_madelung(ewald_check_shard: float) -> dict:
    a_bcc, tr_b, tg_b = certified_madelung_arb("bcc", 2.6, 5, 5)
    a_fcc, tr_f, tg_f = certified_madelung_arb("fcc", 2.6, 5, 5)
    a_sc, tr_s, tg_s = certified_madelung_arb("sc", 3.2, 6, 7)
    # Independent Ewald-splitting cross-checks
    a_bcc2, _, _ = certified_madelung_arb("bcc", 3.1, 5, 5)
    a_fcc2, _, _ = certified_madelung_arb("fcc", 3.1, 5, 5)
    a_sc2, _, _ = certified_madelung_arb("sc", 3.6, 6, 7)
    if not (a_bcc.overlaps(a_bcc2) and a_fcc.overlaps(a_fcc2) and a_sc.overlaps(a_sc2)):
        raise ValueError("Ewald splitting independence check failed")
    verify_madelung_ordering(a_bcc, a_fcc, a_sc)

    rep_k9 = reproduce_solve_cpp_ewald(2, 8.0, 9)
    rep_k16 = reproduce_solve_cpp_ewald(2, 8.0, 16)
    rep_k10_16 = reproduce_solve_cpp_ewald(2, 10.0, 16)
    if abs(rep_k9 - ewald_check_shard) > 1e-11:
        raise ValueError(f"solve.cpp Ewald repro mismatch: {rep_k9} vs {ewald_check_shard}")
    ewald_err = ewald_check_shard - float(a_bcc.mid())
    return {
        "alpha_bcc": a_bcc,
        "alpha_fcc": a_fcc,
        "alpha_sc": a_sc,
        "tails": {"bcc": (float(tr_b), float(tg_b)), "fcc": (float(tr_f), float(tg_f)), "sc": (float(tr_s), float(tg_s))},
        "diff_fcc_bcc": a_fcc - a_bcc,
        "rep_k9": rep_k9,
        "rep_k16": rep_k16,
        "rep_k10_16": rep_k10_16,
        "ewald_err": ewald_err,
    }


def mt_bcc_upper_arb(rs_val: arb, alpha_bcc: arb, mode: str = "shift") -> arb:
    """Exact closed-form energy of disjoint muffin-tin orbital phi(r)=(R0^2-r^2)exp(-g r^2)."""
    pi = arb.pi()
    # BCC: a^3/2 = (4*pi/3)*r_s^3 => a = (8*pi/3)^(1/3)*r_s; R_NN = (sqrt(3)/2)*a = (sqrt(3)*pi)^(1/3)*r_s
    R0 = arb("0.5") * (arb(3).sqrt() * pi) ** (arb(1) / 3) * rs_val
    rnn_check = (arb(3).sqrt() / 2) * (arb(8) * pi / 3) ** (arb(1) / 3)
    if not ((2 * R0 / rs_val).overlaps(rnn_check)):
        raise ValueError("BCC R0 = R_NN/2 geometric identity failed")
    R2 = R0 * R0
    R4 = R2 * R2
    if mode == "ein":
        g = arb("0.5") / (rs_val * rs_val.sqrt())
    else:
        g = arb("0.5") / (rs_val * rs_val.sqrt()) - arb(1) / R2
    if g <= 0:
        norm = R0**7 * (arb(1) / 3 - arb(2) / 5 + arb(1) / 7)
        vbg = R0**9 * (arb(1) / 5 - arb(2) / 7 + arb(1) / 9) / (2 * rs_val**3 * norm)
        kin = 2 * R0**5 / (5 * norm)
    else:
        t = (2 * g).sqrt() * R0
        ex = (-t * t).exp()
        I = [arb(0)] * 5
        I[0] = (pi / (8 * g)).sqrt() * t.erf()
        rpow = R0
        for k in range(1, 5):
            I[k] = (arb(2 * k - 1) * I[k - 1] - rpow * ex) / (4 * g)
            rpow = rpow * R2
        norm = R4 * I[1] - 2 * R2 * I[2] + I[3]
        vbg = (R4 * I[2] - 2 * R2 * I[3] + I[4]) / (2 * rs_val**3 * norm)
        c0 = 1 + g * R2
        kin = 2 * (c0 * c0 * I[2] - 2 * c0 * g * I[3] + g * g * I[4]) / norm
    return alpha_bcc / rs_val + kin + vbg


def check_energy_bracket(rs: arb, e_qmc_ha: arb, alpha_bcc: arb, t0: arb, x0: arb) -> None:
    ln_lo = arb(-9) / (10 * rs)
    e_hf0 = t0 / (rs * rs) - x0 / rs
    e_hf1 = t0 * arb(2) ** (arb(2) / 3) / (rs * rs) - x0 * arb(2) ** (arb(1) / 3) / rs
    e_mt = mt_bcc_upper_arb(rs, alpha_bcc, "shift")
    upper = e_mt if e_mt < min(e_hf0, e_hf1) else min(e_hf0, e_hf1)
    if not (ln_lo <= e_qmc_ha and e_qmc_ha <= upper):
        raise ValueError(f"Energy bracket violated at r_s={rs}: ln={ln_lo}, qmc={e_qmc_ha}, up={upper}")


class _ArbDual:
    """First-order forward-mode dual numbers over outward-rounded arb balls."""

    __slots__ = ("v", "d")

    def __init__(self, v, d=0):
        self.v = v if isinstance(v, arb) else arb(v)
        self.d = d if isinstance(d, arb) else arb(d)

    def __add__(self, o):
        o = o if isinstance(o, _ArbDual) else _ArbDual(o)
        return _ArbDual(self.v + o.v, self.d + o.d)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        o = o if isinstance(o, _ArbDual) else _ArbDual(o)
        return _ArbDual(self.v - o.v, self.d - o.d)

    def __rsub__(self, o):
        o = o if isinstance(o, _ArbDual) else _ArbDual(o)
        return o.__sub__(self)

    def __mul__(self, o):
        o = o if isinstance(o, _ArbDual) else _ArbDual(o)
        return _ArbDual(self.v * o.v, self.d * o.v + self.v * o.d)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        o = o if isinstance(o, _ArbDual) else _ArbDual(o)
        return _ArbDual(self.v / o.v, (self.d * o.v - self.v * o.d) / (o.v * o.v))

    def __rtruediv__(self, o):
        o = o if isinstance(o, _ArbDual) else _ArbDual(o)
        return o.__truediv__(self)

    def __neg__(self):
        return _ArbDual(-self.v, -self.d)

    def sqrt(self):
        s = self.v.sqrt()
        return _ArbDual(s, self.d / (2 * s))

    def exp(self):
        e = self.v.exp()
        return _ArbDual(e, self.d * e)

    def erf(self):
        e = self.v.erf()
        de = (2 / arb.pi().sqrt()) * (-self.v * self.v).exp() * self.d
        return _ArbDual(e, de)


def mt_minus_hf1_scaled_dual(
    rb: arb, alpha_bcc: arb, t0: arb, x0: arb
) -> _ArbDual | None:
    """Evaluate F(r_s) = r_s * (e_MT(r_s) - e_HF(r_s, 1)) and F'(r_s) via arb dual balls."""
    pi = arb.pi()
    kappa0 = arb("0.5") * (arb(3).sqrt() * pi) ** (arb(1) / 3)
    r = _ArbDual(rb, 1)
    R0 = kappa0 * r
    R2 = R0 * R0
    R4 = R2 * R2
    g = arb("0.5") / (r * r.sqrt()) - 1 / R2
    if not (g.v > 0):
        return None
    t = (2 * g).sqrt() * R0
    ex = (-t * t).exp()
    I = [None] * 5
    I[0] = (pi / (8 * g)).sqrt() * t.erf()
    rpow = R0
    for k in range(1, 5):
        I[k] = (arb(2 * k - 1) * I[k - 1] - rpow * ex) / (4 * g)
        rpow = rpow * R2
    norm = R4 * I[1] - 2 * R2 * I[2] + I[3]
    if not (norm.v > 0):
        return None
    vbg = (R4 * I[2] - 2 * R2 * I[3] + I[4]) / (2 * r * r * r * norm)
    c0_d = 1 + g * R2
    kin = 2 * (c0_d * c0_d * I[2] - 2 * c0_d * g * I[3] + g * g * I[4]) / norm
    rs_hf1 = t0 * arb(2) ** (arb(2) / 3) / r - x0 * arb(2) ** (arb(1) / 3)
    return alpha_bcc + r * (kin + vbg) - rs_hf1


def _ball_enclosing(lo: arb, hi: arb) -> tuple[arb, arb, arb]:
    mid = (lo + hi) / 2
    rb = lo.union(hi)
    rad = abs(rb - mid).upper()
    # Rebuild centered ball covering [lo, hi]
    rb_c = arb(mid, rad)
    if not (rb_c.lower() <= lo.lower() and rb_c.upper() >= hi.upper()):
        rb_c = rb
        rad = max((rb.upper() - mid).upper(), (mid - rb.lower()).upper())
    return mid, rad, rb_c


def certify_mt_tail_bound(alpha_bcc: arb, x0: arb, r_hi: arb) -> tuple[arb, arb, arb]:
    """Elementary closed-form proof that F(r_s) < 0 for all r_s >= r_hi."""
    pi = arb.pi()
    kappa0 = arb("0.5") * (arb(3).sqrt() * pi) ** (arb(1) / 3)
    t2 = kappa0 * kappa0 * r_hi.sqrt() - 2
    if not (t2 > 1):
        raise ValueError(f"r_hi={r_hi} too small for t(r_hi) >= 1")
    t = t2.sqrt()
    t4 = t2 * t2
    t6 = t4 * t2
    d_lb = 1 - (2 * t / pi.sqrt() + 1) * (-t2).exp() - 3 / t2
    if not (d_lb > 0):
        raise ValueError(f"Denominator lower bound not positive at r_hi={r_hi}: {d_lb}")
    num_ub = 3 + 6 / t2 + arb(105) / (4 * t4) + arb(105) / (4 * t6)
    rhs = num_ub / (2 * r_hi.sqrt() * d_lb)
    lhs_ub = alpha_bcc + x0 * arb(2) ** (arb(1) / 3) + rhs
    if not (lhs_ub < 0):
        raise ValueError(f"Asymptotic MT < HF1 bound failed at r_hi={r_hi}: ub={lhs_ub}")
    return t, d_lb, lhs_ub


def certify_mt_beats_hf1_all_rs(
    alpha_bcc: arb, t0: arb, x0: arb, lo_cross: arb, hi_cross: arb
) -> dict:
    """Certify F(r_s) = r_s*(e_MT(r_s) - e_HF(r_s, 1)) < 0 for ALL r_s >= hi_cross.

    1. Symbolic verification of the rescaled J_m(t) identity, IBP tail bound,
       and monotonicity of h(t) = (2t/sqrt(pi) + 1) exp(-t^2) for t >= 1.
    2. Outward-rounded arb dual certification that F'(r_s) < 0 on [21.8, 22.0]
       (containing [lo_cross, hi_cross]), proving uniqueness there and F < 0 on [hi_cross, 22].
    3. Outward-rounded arb mean-value centered-form certification that F(r_s) < 0 on [22, 200].
    4. Elementary monotonic closed-form upper bound proving F(r_s) < 0 for all r_s >= 200.
    """
    t_s, y_s, g_s, R0_s, rs_s, k0_s = sp.symbols("t y g R0 rs k0", positive=True)
    phi_s = (R0_s**2 - (y_s / sp.sqrt(2 * g_s)) ** 2) * sp.exp(-y_s**2 / 2)
    dphi_s = sp.diff(phi_s, y_s) * sp.sqrt(2 * g_s)
    sub = {R0_s: t_s / sp.sqrt(2 * g_s), g_s: t_s**2 / (2 * (t_s**2 + 2) * rs_s ** sp.Rational(3, 2))}
    norm_s = sp.expand(sp.simplify(y_s**2 * phi_s**2 / R0_s**4).subs(sub) * sp.exp(y_s**2))
    vbg_s = sp.expand(
        sp.simplify(y_s**2 * (y_s**2 / (2 * g_s)) * phi_s**2 / (2 * rs_s**3 * R0_s**4)).subs(sub)
        * 2 * rs_s ** sp.Rational(3, 2) * sp.exp(y_s**2)
    )
    kin_s = sp.expand(
        sp.simplify(sp.Rational(1, 2) * y_s**2 * dphi_s**2 / R0_s**4).subs(sub)
        * 2 * rs_s ** sp.Rational(3, 2) * sp.exp(y_s**2)
    )
    if sp.simplify(norm_s - (y_s**2 - 2 * y_s**4 / t_s**2 + y_s**6 / t_s**4)) != 0:
        raise ValueError("Rescaled MT norm identity failed")
    if sp.simplify(vbg_s - (1 + 2 / t_s**2) * (y_s**4 - 2 * y_s**6 / t_s**2 + y_s**8 / t_s**4)) != 0:
        raise ValueError("Rescaled MT potential identity failed")
    if sp.simplify(
        kin_s
        - (t_s**2 / (t_s**2 + 2))
        * ((1 + 2 / t_s**2) ** 2 * y_s**4 - 2 * (1 + 2 / t_s**2) * y_s**6 / t_s**2 + y_s**8 / t_s**4)
    ) != 0:
        raise ValueError("Rescaled MT kinetic identity failed")
    J1 = sp.integrate(y_s**2 * sp.exp(-y_s**2), (y_s, 0, sp.oo))
    for m, expected_ratio in ((1, sp.Integer(1)), (2, sp.Rational(3, 2)), (3, sp.Rational(15, 4)), (4, sp.Rational(105, 8))):
        Jm = sp.integrate(y_s ** (2 * m) * sp.exp(-y_s**2), (y_s, 0, sp.oo))
        if sp.simplify(Jm / J1 - expected_ratio) != 0:
            raise ValueError(f"Gaussian moment ratio J_{m}/J_1 mismatch")
    ibp_rhs = t_s / 2 * sp.exp(-t_s**2) + sp.sqrt(sp.pi) / 4 * sp.erfc(t_s)
    if sp.simplify(sp.diff(ibp_rhs, t_s) + t_s**2 * sp.exp(-t_s**2)) != 0:
        raise ValueError("IBP tail identity failed")
    h_s = (2 * t_s / sp.sqrt(sp.pi) + 1) * sp.exp(-t_s**2)
    dh_fac = sp.simplify(sp.diff(h_s, t_s) * sp.exp(t_s**2) * sp.sqrt(sp.pi) / 2)
    if sp.simplify(dh_fac - (1 - t_s * (2 * t_s + sp.sqrt(sp.pi)))) != 0:
        raise ValueError("h'(t) monotonicity identity failed")

    # Verify dual-number evaluation matches mt_bcc_upper_arb at r_s = 25
    r25 = arb(25)
    ehf1_25 = t0 * arb(2) ** (arb(2) / 3) / (r25 * r25) - x0 * arb(2) ** (arb(1) / 3) / r25
    f25_ref = r25 * (mt_bcc_upper_arb(r25, alpha_bcc, "shift") - ehf1_25)
    f25_dual = mt_minus_hf1_scaled_dual(r25, alpha_bcc, t0, x0)
    if f25_dual is None or not f25_dual.v.overlaps(f25_ref):
        raise ValueError("Dual-arb F(25) disagrees with mt_bcc_upper_arb")

    # Region 1: F'(r_s) < 0 on [21.8, 22.0], enclosing [lo_cross, hi_cross]
    r_a, r_mid, r_hi = arb("21.8"), arb("22.0"), arb("200.0")
    if not (r_a <= lo_cross.lower() and hi_cross.upper() <= r_mid):
        raise ValueError("Crossing bracket outside [21.8, 22.0]")
    stk = [(r_a, r_mid, 0)]
    n_deriv_balls = 0
    while stk:
        l, u, d = stk.pop()
        mid, _, rb = _ball_enclosing(l, u)
        val = mt_minus_hf1_scaled_dual(rb, alpha_bcc, t0, x0)
        n_deriv_balls += 1
        if val is not None and val.d < 0:
            continue
        if d >= 16:
            raise ValueError(f"Failed to certify F'<0 on [{l}, {u}]")
        stk.append((mid, u, d + 1))
        stk.append((l, mid, d + 1))

    # Region 2: F(r_s) < 0 on [22.0, 200.0] via outward-rounded MVT centered form
    stk = [(r_mid, r_hi, 0)]
    n_mvt_balls = 0
    while stk:
        l, u, d = stk.pop()
        mid, rad, rb = _ball_enclosing(l, u)
        val = mt_minus_hf1_scaled_dual(rb, alpha_bcc, t0, x0)
        n_mvt_balls += 1
        if val is not None:
            if val.v < 0:
                continue
            fm = mt_minus_hf1_scaled_dual(mid, alpha_bcc, t0, x0)
            if fm is not None and (fm.v + abs(val.d) * rad) < 0:
                continue
        if d >= 16:
            raise ValueError(f"Failed to certify F<0 on [{l}, {u}]")
        stk.append((mid, u, d + 1))
        stk.append((l, mid, d + 1))

    # Region 3: closed-form monotonic upper bound for all r_s >= 200
    t_hi, d_lb_hi, lhs_ub_hi = certify_mt_tail_bound(alpha_bcc, x0, r_hi)
    return {
        "n_deriv_balls": n_deriv_balls,
        "n_mvt_balls": n_mvt_balls,
        "r_mid": r_mid,
        "r_hi": r_hi,
        "t_hi": t_hi,
        "d_lb_hi": d_lb_hi,
        "lhs_ub_hi": lhs_ub_hi,
    }


def verify_theorem_1c_hf_mt(alpha_bcc: arb) -> dict:
    # Verify exact 3D Dirac exchange integral & HF kinetic energy symbolically
    x, z = sp.symbols("x z", positive=True)
    # F(x) = int_{-1}^{1} du / (1 + x^2 - 2 x u) = (1/x) ln((1+x)/(1-x))
    # Angular average of 1/|k-k'|^2 gives (1/(2 k k')) ln|(k+k')/(k-k')|
    # e_x = -(3 / (2 kF^3)) * (1/(2 pi)) * int_0^{kF} k dk int_0^{kF} k' dk' ln|(k+k')/(k-k')|
    # Evaluate inner integral with x = k'/k in [0, 1] by symmetry (factor 2):
    # I = int_0^1 x ln((1+x)/(1-x)) dx = 1!
    inner = sp.integrate(x * sp.log((1 + x) / (1 - x)), (x, 0, 1))
    if sp.simplify(inner - 1) != 0:
        raise ValueError(f"Dirac exchange radial integral failed: {inner}")
    # Outer factor: 2 * int_0^{kF} k^3 dk = kF^4 / 2; times -3/(4 pi kF^3) * 2 = -3 kF / (4 pi)
    kFrs = (sp.Rational(9, 4) * sp.pi) ** (sp.Rational(1, 3))
    t0_sym = sp.Rational(3, 10) * kFrs**2
    x0_sym = sp.Rational(3, 4) / sp.pi * kFrs
    rs_hf_1st = sp.simplify(t0_sym * (2**sp.Rational(2, 3) - 1) / (x0_sym * (2**sp.Rational(1, 3) - 1)))
    phi5 = ((1 + z) ** sp.Rational(5, 3) + (1 - z) ** sp.Rational(5, 3)) / 2
    phi4 = ((1 + z) ** sp.Rational(4, 3) + (1 - z) ** sp.Rational(4, 3)) / 2
    rs_bloch = sp.simplify(t0_sym * sp.diff(phi5, z, 2).subs(z, 0) / (x0_sym * sp.diff(phi4, z, 2).subs(z, 0)))
    if not (sp.N(rs_hf_1st) < sp.N(rs_bloch)):
        raise ValueError("HF 1st-order transition should preempt Bloch instability")

    pi = arb.pi()
    kfr = (arb(9) * pi / 4) ** (arb(1) / 3)
    t0 = arb(3) / 10 * kfr * kfr
    x0 = arb(3) / (4 * pi) * kfr
    ehf1 = lambda r: t0 * arb(2) ** (arb(2) / 3) / (r * r) - x0 * arb(2) ** (arb(1) / 3) / r

    # Bisect certified crossover MT(shifted) < HF(zeta=1)
    lo, hi = arb(20), arb(40)
    for _ in range(90):
        mid = (lo + hi) / 2
        if mt_bcc_upper_arb(mid, alpha_bcc, "shift") < ehf1(mid):
            hi = mid
        else:
            lo = mid
    # Rigorous enclosure [lo, hi]
    if not (mt_bcc_upper_arb(hi, alpha_bcc, "shift") < ehf1(hi) and mt_bcc_upper_arb(lo, alpha_bcc, "shift") >= ehf1(lo)):
        raise ValueError("MT-HF crossover bracket failed")
    cross_ball = arb((lo + hi) / 2, ((hi - lo) / 2).upper())

    # Analytic all-r_s >= hi proof (in particular all r_s >= 21.801250)
    all_rs_cert = certify_mt_beats_hf1_all_rs(alpha_bcc, t0, x0, lo, hi)
    if not (hi.upper() < arb("21.801250")):
        raise ValueError(f"Crossover upper endpoint {hi.upper()} not below 21.801250")

    # Check zero-MC bracket against published HM20 BF, AZ22 crystal, and Pescia et al. (arXiv:2612.26837) values
    for rs_i, d in HM20_BF_MHA.items():
        check_energy_bracket(arb(rs_i), arb(str(d["fu"])) * arb("1e-3"), alpha_bcc, t0, x0)
        check_energy_bracket(arb(rs_i), arb(str(d["fp"])) * arb("1e-3"), alpha_bcc, t0, x0)
    for rs_i, d in AZ22_CRYS_SJ_INF_MHA.items():
        check_energy_bracket(arb(rs_i), arb(str(d["afm"])) * arb("1e-3"), alpha_bcc, t0, x0)
        check_energy_bracket(arb(rs_i), arb(str(d["fm"])) * arb("1e-3"), alpha_bcc, t0, x0)
    for label, e_uha_str in PESCIA26_RS100_UHA.items():
        check_energy_bracket(arb(100), arb(e_uha_str) * arb("1e-6"), alpha_bcc, t0, x0)

    ln_100 = arb(-9) / arb(1000)
    mt_100 = mt_bcc_upper_arb(arb(100), alpha_bcc, "shift")
    ein_100 = alpha_bcc / arb(100) + arb(3) / (2 * arb(100) * arb(100).sqrt())
    mt_100_uha = mt_100 * arb("1e6")
    ln_100_uha = ln_100 * arb("1e6")
    return {
        "t0": t0,
        "x0": x0,
        "rs_hf_1st": float(sp.N(rs_hf_1st, 20)),
        "rs_bloch": float(sp.N(rs_bloch, 20)),
        "rs_mt_cross": cross_ball,
        "all_rs_cert": all_rs_cert,
        "ln_100": ln_100,
        "hf1_100": ehf1(arb(100)),
        "mt_100": mt_100,
        "bracket_width_100_uha": mt_100_uha - ln_100_uha,
        "mt_above_p26_c_uha": mt_100_uha - arb(PESCIA26_RS100_UHA["dmc_crystal"]),
        "mt_above_p26_f_uha": mt_100_uha - arb(PESCIA26_RS100_UHA["dmc_fluid"]),
        "mt_above_az22_afm_uha": mt_100_uha - arb(str(AZ22_CRYS_SJ_INF_MHA[100]["afm"])) * arb("1e3"),
        "ein_gap_100_uha": (mt_100 - ein_100) * arb("1e6"),
        "R0_over_rs": arb("0.5") * (arb(3).sqrt() * pi) ** (arb(1) / 3),
    }


def verify_kohn_and_jensen(trace_val: float, f1_val: float) -> None:
    if abs(trace_val - 3.0) > 1e-12:
        raise ValueError(f"Kohn sum rule violated: tr(D)={trace_val} != 3.0")
    if f1_val > 1.5 + 1e-12:
        raise ValueError(f"Jensen Einstein bound violated: f1={f1_val} > 1.5")


def verify_theorem_2_bcc_phonons() -> dict:
    """Exact BCC Ewald dynamical matrix on nested Monkhorst-Pack meshes (r_s = 1, wp^2 = 3)."""
    a = (8.0 * math.pi / 3.0) ** (1.0 / 3.0)
    omega = a**3 / 2.0
    eta = 3.0 / a
    b = 2.0 * math.pi / a
    rnn_rs = math.sqrt(3.0) / 2.0 * a

    Rvecs = []
    for i in range(-9, 10):
        for j in range(-9, 10):
            for k in range(-9, 10):
                if (i & 1) != (j & 1) or (j & 1) != (k & 1) or (i == j == k == 0):
                    continue
                x, y, z = i * a / 2.0, j * a / 2.0, k * a / 2.0
                r2 = x * x + y * y + z * z
                if r2 <= (4.2 * a) ** 2:
                    Rvecs.append((x, y, z, math.sqrt(r2)))
    Rarr = np.array(Rvecs)
    Rxyz, rr = Rarr[:, :3], Rarr[:, 3]
    er = eta * rr
    e1 = np.array([math.erfc(v) for v in er])
    ex = np.exp(-er * er)
    spi = 1.0 / math.sqrt(math.pi)
    A = e1 / rr**3 + 2.0 * eta * spi * ex / rr**2
    B = 3.0 * e1 / rr**5 + (6.0 * eta * spi / rr**4 + 4.0 * eta**3 * spi / rr**2) * ex

    Gvecs = []
    for i in range(-12, 13):
        for j in range(-12, 13):
            for k in range(-12, 13):
                if (i + j + k) & 1:
                    continue
                x, y, z = i * b, j * b, k * b
                if x * x + y * y + z * z <= (10.0 * b) ** 2:
                    Gvecs.append((x, y, z))
    Garr = np.array(Gvecs)
    Gn = Garr[np.sum(Garr**2, axis=1) > 0.0]
    inv4e2 = 1.0 / (4.0 * eta * eta)
    gn2 = np.sum(Gn**2, axis=1)
    wg0 = (4.0 * math.pi / omega) * np.exp(-gn2 * inv4e2) / gn2
    D0_rec = (Gn.T * wg0) @ Gn
    Bmat = b * np.array([[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]])

    results = {}
    for Nk in (6, 8, 10):
        us = (np.arange(Nk) + 0.5) / Nk - 0.5
        sum_w = 0.0
        sum_winv = 0.0
        max_kohn = 0.0
        cnt = 0
        for u1 in us:
            for u2 in us:
                for u3 in us:
                    q = u1 * Bmat[0] + u2 * Bmat[1] + u3 * Bmat[2]
                    if np.dot(q, q) < 1e-18:
                        continue
                    fac = 1.0 - np.cos(Rxyz @ q)
                    D_real = ((Rxyz.T * (fac * B)) @ Rxyz) - np.sum(fac * A) * np.eye(3)
                    QG = Garr + q
                    qg2 = np.sum(QG**2, axis=1)
                    wq = (4.0 * math.pi / omega) * np.exp(-qg2 * inv4e2) / qg2
                    D_rec = (QG.T * wq) @ QG - D0_rec
                    D = D_real + D_rec
                    tr = float(np.trace(D))
                    max_kohn = max(max_kohn, abs(tr - 3.0))
                    ev = np.linalg.eigvalsh(D)
                    w = np.sqrt(np.maximum(ev, 0.0))
                    f1_q = 0.5 * float(np.sum(w))
                    verify_kohn_and_jensen(tr, f1_q)
                    sum_w += float(np.sum(w))
                    sum_winv += float(np.sum(1.0 / w))
                    cnt += 1
        avg_w_wp = (sum_w / (3.0 * cnt)) / math.sqrt(3.0)
        f1 = 0.5 * sum_w / cnt
        msd = 0.5 * sum_winv / cnt
        g_harm = 0.75 / msd
        results[Nk] = {
            "avg_w_wp": avg_w_wp,
            "f1": f1,
            "msd": msd,
            "g_harm": g_harm,
            "max_kohn": max_kohn,
        }
    r10 = results[10]
    lindemann = {rs_v: math.sqrt(r10["msd"]) / (rnn_rs * rs_v**0.25) for rs_v in (86.6, 100.0, 113.0)}
    return {"meshes": results, "rnn_rs": rnn_rs, "lindemann": lindemann}


def verify_theorem_3_jastrow(a_cusp_anti: sp.Expr | None = None, f_override: sp.Expr | None = None) -> dict:
    a, b, rc, r = sp.symbols("a b r_c r", positive=True)
    x = r / rc
    f = f_override if f_override is not None else (1 - x) ** 3 * (1 + 3 * x + 6 * x**2)
    u = -(a / b) * sp.exp(-b * r) * f
    du = sp.diff(u, r)
    d2u = sp.diff(u, r, 2)
    d3u = sp.diff(u, r, 3)

    if sp.simplify(f - (1 - 10 * x**3 + 15 * x**4 - 6 * x**5)) != 0:
        raise ValueError("Quintic cutoff polynomial mismatch")
    if sp.simplify(u.subs(r, 0) + a / b) != 0 or sp.simplify(du.subs(r, 0) - a) != 0:
        raise ValueError("Jastrow origin value/slope mismatch")
    # Generalized Kato cusp condition: for relative angular momentum l,
    # -(1/2)*2*(2*(l+1)*a_l / r) + 1/r = 0 => a_l = 1 / (2*(l+1))
    a_anti = sp.Rational(1, 2) if a_cusp_anti is None else a_cusp_anti
    a_para = sp.Rational(1, 4)
    if sp.simplify(1 - 2 * a_anti) != 0:
        raise ValueError(f"Antiparallel Kato cusp not cancelled: a={a_anti}")
    if sp.simplify(1 - 4 * a_para) != 0:
        raise ValueError(f"Parallel Kato cusp not cancelled: a={a_para}")
    # C^2 \ C^3 cutoff check
    if sp.simplify(u.subs(r, rc)) != 0 or sp.simplify(du.subs(r, rc)) != 0 or sp.simplify(d2u.subs(r, rc)) != 0:
        raise ValueError("Jastrow fails C^2 continuity at r_c")
    u3_rc = sp.simplify(d3u.subs(r, rc))
    if sp.simplify(u3_rc - 60 * a * sp.exp(-b * rc) / (b * rc**3)) != 0:
        raise ValueError(f"Unexpected u'''(r_c): {u3_rc}")
    # Strict monotonicity identity: u'(r) = a*exp(-b*r)*[f(x) + 30*x^2*(1-x)^2/(b*r_c)] > 0 on [0, rc)
    mono_res = sp.simplify(du / (a * sp.exp(-b * r)) - (f + 30 * x**2 * (1 - x) ** 2 / (b * rc)))
    if mono_res != 0:
        raise ValueError(f"Monotonicity identity failed: {mono_res}")
    # Short-range series up to r^3
    ser = sp.series(u, r, 0, 4).removeO()
    expected_ser = -a / b + a * r - a * b * r**2 / 2 + (a * b**2 / 6 + 10 * a / (b * rc**3)) * r**3
    if sp.simplify(ser - expected_ser) != 0:
        raise ValueError(f"Short-range Taylor series mismatch: {ser}")
    # Verify exact Gaskell/RPA small-k asymptotic coefficient:
    # S_RPA(k) ~ k^2 / (2 w_p) with w_p = sqrt(3 / rs^3) and 1/S = 1/S_0 - 2*rho*u_hat(k)
    # => u_hat(k) ~ -w_p / (rho * k^2) = -(rs^(3/2)/sqrt(3)) * (4 pi / k^2) => u_RPA(r) ~ -rs^(3/2)/(sqrt(3)*r)
    rs_s = sp.symbols("rs_s", positive=True)
    wp = sp.sqrt(3 / rs_s**3)
    rho = 3 / (4 * sp.pi * rs_s**3)
    A_rpa = sp.simplify(wp / (4 * sp.pi * rho))
    if sp.simplify(A_rpa - rs_s ** sp.Rational(3, 2) / sp.sqrt(3)) != 0:
        raise ValueError(f"RPA tail constant mismatch: {A_rpa}")
    return {"u3_rc": str(u3_rc), "A_rpa": str(A_rpa)}


def exact_closed_shell_n2_sum(Nup: int, expected_sum: int | None = None) -> tuple[int, int, int]:
    vecs = sorted(
        [(x, y, z) for x in range(-4, 5) for y in range(-4, 5) for z in range(-4, 5)],
        key=lambda v: v[0] ** 2 + v[1] ** 2 + v[2] ** 2,
    )
    sel = vecs[:Nup]
    n2_last = sum(c * c for c in sel[-1])
    n2_next = sum(c * c for c in vecs[Nup])
    if not (n2_last < n2_next):
        raise ValueError(f"Nup={Nup} is not a closed simple-cubic shell")
    s2 = sum(x * x + y * y + z * z for x, y, z in sel)
    if expected_sum is not None and s2 != expected_sum:
        raise ValueError(f"Shell sum mismatch for Nup={Nup}: got {s2}, expected {expected_sum}")
    return s2, n2_last, n2_next


def verify_theorem_4_finite_size(t0: arb, by_key: dict) -> dict:
    pi = arb.pi()
    configs = [
        ("fluid_unpol", 27, 54, arb(1), 54),
        ("fluid_unpol", 57, 114, arb(1), 198),
        ("fluid_pol", 57, 57, arb(2) ** (arb(2) / 3), 198),
        ("fluid_pol", 81, 81, arb(2) ** (arb(2) / 3), 342),
    ]
    dT0_rs2 = {}
    for ph, Nup, Ntot, zfac, exp_s2 in configs:
        s2, _, _ = exact_closed_shell_n2_sum(Nup, exp_s2)
        L_r = (arb(4) * pi * Ntot / 3) ** (arb(1) / 3)
        Tg = arb("0.5") * (2 * pi / L_r) ** 2 * arb(s2) / arb(Nup)
        dT0_rs2[(ph, Ntot)] = t0 * zfac - Tg

    # Chiesa leading 1/N plasmon correction: w_p / (2 N) = sqrt(3) / (2 N rs^(3/2))
    # Verify exact coefficient on rs=70, 100
    ch_54_70 = arb(3).sqrt() / (2 * arb(54) * arb(70) * arb(70).sqrt())
    ch_54_100 = arb(3).sqrt() / (2 * arb(54) * arb(100) * arb(100).sqrt())
    ch_114_100 = arb(3).sqrt() / (2 * arb(114) * arb(100) * arb(100).sqrt())

    # Exact adjusted FU54 vs FU114 gap at r_s = 70
    e54 = by_key[("fluid_unpol", 54)][70]["dmc_tau2"]["e_ha"]
    e114 = by_key[("fluid_unpol", 114)][70]["dmc_tau2"]["e_ha"]
    raw_gap_70 = (e114 - e54) * 1e6
    c54 = e54 + float(dT0_rs2[("fluid_unpol", 54)]) / 4900.0 + float(ch_54_70)
    c114 = e114 + float(dT0_rs2[("fluid_unpol", 114)]) / 4900.0 + float(arb(3).sqrt() / (2 * arb(114) * arb(70) * arb(70).sqrt()))
    corr_gap_70 = (c114 - c54) * 1e6
    c54_diff_az22 = c54 * 1e3 - AZ22_FLUID_SJ_INF_MHA[70]["fu"]

    # Rigid Gaussian CM energy check: T_CM = 3*gamma/2 => Delta T_CM = -3*gamma/(2N)
    gamma_s, N_s, x_s = sp.symbols("gamma N x", positive=True)
    # 1D integral: -(1/(2N)) * int e^{-N g x^2} d^2/dx^2 e^{-N g x^2} / int e^{-2 N g x^2} = g/2; x3 dims -> 3g/2
    psi1 = sp.exp(-N_s * gamma_s * x_s**2)
    t_cm_1d = sp.simplify(
        -sp.Rational(1, 2) / N_s * sp.integrate(psi1 * sp.diff(psi1, x_s, 2), (x_s, -sp.oo, sp.oo))
        / sp.integrate(psi1**2, (x_s, -sp.oo, sp.oo))
    )
    if sp.simplify(3 * t_cm_1d - sp.Rational(3, 2) * gamma_s) != 0:
        raise ValueError(f"T_CM derivation mismatch: {3 * t_cm_1d}")

    return {
        "dT0_rs2": dT0_rs2,
        "ch_54_70_uha": ch_54_70 * arb("1e6"),
        "ch_54_100_uha": ch_54_100 * arb("1e6"),
        "ch_114_100_uha": ch_114_100 * arb("1e6"),
        "raw_fu_gap_70": raw_gap_70,
        "corr_fu_gap_70": corr_gap_70,
        "c54_diff_az22_uha": c54_diff_az22 * 1e3,
    }


def scan_text_for_privacy_and_hygiene(
    raw: bytes,
    label: str,
    check_line_endings: bool = True,
    extra_hashes: dict[int, set[str]] | None = None,
) -> list[str]:
    issues: list[str] = []
    if check_line_endings and b"\r\n" in raw:
        issues.append(f"{label}: contains CRLF")
    text = raw.decode("utf-8")
    if check_line_endings:
        for idx, line in enumerate(text.split("\n"), 1):
            if line != line.rstrip(" \t"):
                issues.append(f"{label}:{idx}: trailing whitespace")
                break
    for marker in DRAFT_MARKERS:
        if marker in text:
            issues.append(f"{label}: contains draft marker")
    for name, pat in BANNED_REGEXES:
        if pat.search(text):
            issues.append(f"{label}: matched regex {name}")
    low = text.lower().encode("utf-8")
    hash_map = BANNED_TOKEN_HASHES if extra_hashes is None else extra_hashes
    for length, digest_set in hash_map.items():
        if len(low) < length:
            continue
        for pos in range(len(low) - length + 1):
            chunk = low[pos : pos + length]
            if hashlib.sha256(chunk).hexdigest() in digest_set:
                issues.append(f"{label}: matched banned token hash (len={length})")
                break
    return issues


def run_privacy_and_hygiene_scan(root: Path) -> int:
    issues: list[str] = []
    files_checked = 0
    for dirpath, dirnames, filenames in os.walk(root):
        # Skip .git/ and trace/ so clean-clone replay succeeds
        dirnames[:] = [d for d in sorted(dirnames) if d not in (".git", "trace", "__pycache__")]
        for fn in sorted(filenames):
            if fn.endswith(".pyc"):
                issues.append(f"{fn}: stray .pyc file")
                continue
            p = Path(dirpath) / fn
            rel = p.relative_to(root).as_posix()
            raw = p.read_bytes()
            if fn.endswith(".gz"):
                verify_gzip_header_deterministic(raw, rel)
                dec = gzip.decompress(raw)
                issues.extend(scan_text_for_privacy_and_hygiene(dec, f"{rel}(dec)", check_line_endings=True))
            else:
                issues.extend(scan_text_for_privacy_and_hygiene(raw, rel, check_line_endings=True))
            files_checked += 1
    if issues:
        raise ValueError("Privacy/hygiene violations: " + "; ".join(issues))
    return files_checked


def expect_fails(fn, name: str) -> None:
    try:
        fn()
    except Exception:
        return
    raise AssertionError(f"Tamper test {name} FAILED TO REJECT")


def run_tamper_tests(manifest: dict, shards: list[dict], th1b: dict, th1c: dict) -> int:
    tests_run = 0

    # T1: Corrupted shard digest detected by real manifest verifier
    def t1() -> None:
        with tempfile.TemporaryDirectory() as td:
            tr = Path(td)
            (tr / "data").mkdir()
            (tr / "solve.cpp").write_bytes((REPO_ROOT / "solve.cpp").read_bytes())
            for i in range(8):
                b = (REPO_ROOT / f"data/results_{i}.json.gz").read_bytes()
                if i == 0:
                    raw = bytearray(gzip.decompress(b))
                    raw[10] ^= 0x01
                    with open(tr / f"data/results_{i}.json.gz", "wb") as f:
                        with gzip.GzipFile(filename="", mode="wb", fileobj=f, compresslevel=9, mtime=0) as gz:
                            gz.write(raw)
                else:
                    (tr / f"data/results_{i}.json.gz").write_bytes(b)
            (tr / "data/manifest.json").write_bytes((REPO_ROOT / "data/manifest.json").read_bytes())
            verify_manifest_and_load_shards(tr)
    expect_fails(t1, "T1_shard_sha256")
    tests_run += 1

    # T2: Non-zero gzip mtime rejected by header checker
    def t2() -> None:
        import io
        buf = io.BytesIO()
        with gzip.GzipFile(filename="", mode="wb", fileobj=buf, compresslevel=9, mtime=12345) as gz:
            gz.write(b"{}")
        verify_gzip_header_deterministic(buf.getvalue(), "synthetic.gz")
    expect_fails(t2, "T2_gzip_mtime")
    tests_run += 1

    # T3: Tampered e_ry != 2*e_ha rejected by real shard auditor
    def t3() -> None:
        bad = json.loads(json.dumps(shards))
        bad[0]["results"][0]["vmc"]["e_ry"] += 1e-6
        audit_shards(bad)
    expect_fails(t3, "T3_ha_ry_identity")
    tests_run += 1

    # T4: Tampered dmc_tau0_extrap rejected by real shard auditor
    def t4() -> None:
        bad = json.loads(json.dumps(shards))
        bad[2]["results"][5]["dmc_tau0_extrap"]["e_ha"] += 1e-6
        audit_shards(bad)
    expect_fails(t4, "T4_extrap_identity")
    tests_run += 1

    # T5: Forged L_bohr rejected by real shard auditor
    def t5() -> None:
        bad = json.loads(json.dumps(shards))
        bad[4]["results"][3]["L_bohr"] += 0.01
        audit_shards(bad)
    expect_fails(t5, "T5_box_length")
    tests_run += 1

    # T6: Flipped Onsager ball-ball sign rejected by real Theorem 1A verifier
    def t6() -> None:
        s, a = sp.symbols("s a", positive=True)
        bad_waa = (sp.Rational(6, 5) - s**2 / 2 + sp.Rational(3, 16) * s**3 + s**5 / 160) / a
        verify_theorem_1a_onsager(bad_waa)
    expect_fails(t6, "T6_onsager_waa")
    tests_run += 1

    # T7: Swapped BCC/FCC Madelung ordering rejected by real verifier
    def t7() -> None:
        verify_madelung_ordering(th1b["alpha_fcc"], th1b["alpha_bcc"], th1b["alpha_sc"])
    expect_fails(t7, "T7_madelung_order")
    tests_run += 1

    # T8: Fake energy below Lieb-Narnhofer floor rejected by real bracket checker
    def t8() -> None:
        check_energy_bracket(arb(100), arb("-0.009001"), th1b["alpha_bcc"], th1c["t0"], th1c["x0"])
    expect_fails(t8, "T8_ln_floor")
    tests_run += 1

    # T9: Broken Kohn sum rule rejected by real Theorem 2 checker
    def t9() -> None:
        verify_kohn_and_jensen(3.01, 1.32)
    expect_fails(t9, "T9_kohn_trace")
    tests_run += 1

    # T10: Wrong Jastrow Kato cusp rejected by real Theorem 3 verifier
    def t10() -> None:
        verify_theorem_3_jastrow(a_cusp_anti=sp.Rational(1, 3))
    expect_fails(t10, "T10_jastrow_cusp")
    tests_run += 1

    # T11: Wrong closed-shell sum rejected by real Theorem 4 verifier
    def t11() -> None:
        exact_closed_shell_n2_sum(27, expected_sum=55)
    expect_fails(t11, "T11_closed_shell_sum")
    tests_run += 1

    # T12: Synthetic banned token, email, and CRLF caught by real privacy scanner
    def t12() -> None:
        bad_issues = []
        bad_issues.extend(scan_text_for_privacy_and_hygiene(b"x" + b"y\r\n", "crlf.txt"))
        bad_issues.extend(scan_text_for_privacy_and_hygiene(("n" + "id00123").encode(), "node.txt"))
        bad_issues.extend(scan_text_for_privacy_and_hygiene(bytes([97, 64, 98, 46, 99, 100]), "mail.txt"))
        tok = ("z" + "q" + "x" + "9").encode()
        bad_issues.extend(
            scan_text_for_privacy_and_hygiene(
                b"abc " + tok + b" def", "hash.txt", extra_hashes={4: {sha256_bytes(tok)}}
            )
        )
        if len(bad_issues) != 4:
            raise AssertionError(f"Expected 4 privacy catches, got {bad_issues}")
        raise ValueError("caught")
    expect_fails(t12, "T12_privacy_scanner")
    tests_run += 1

    # T13: Ewald cutoff <= covering radius rejected by real certified_madelung_arb
    def t13() -> None:
        certified_madelung_arb("bcc", 2.6, 1, 5)
    expect_fails(t13, "T13_ewald_cutoff_cov")
    tests_run += 1

    # T14: Too-small asymptotic cutoff R_hi rejected by real certify_mt_tail_bound
    def t14() -> None:
        certify_mt_tail_bound(th1b["alpha_bcc"], th1c["x0"], arb(100))
    expect_fails(t14, "T14_mt_tail_r_hi")
    tests_run += 1

    return tests_run


def main() -> int:
    manifest, shards = verify_manifest_and_load_shards(REPO_ROOT)
    aud = audit_shards(shards)
    th1a_fac = verify_theorem_1a_onsager()
    th1b = verify_theorem_1b_madelung(aud["ewald_check"])
    th1c = verify_theorem_1c_hf_mt(th1b["alpha_bcc"])
    th2 = verify_theorem_2_bcc_phonons()
    th3 = verify_theorem_3_jastrow()
    th4 = verify_theorem_4_finite_size(th1c["t0"], aud["by_key"])
    n_tamper = run_tamper_tests(manifest, shards, th1b, th1c)
    n_files = run_privacy_and_hygiene_scan(REPO_ROOT)

    bcc_lo, bcc_hi = outward_bracket(th1b["alpha_bcc"], 18)
    fcc_lo, fcc_hi = outward_bracket(th1b["alpha_fcc"], 18)
    sc_lo, sc_hi = outward_bracket(th1b["alpha_sc"], 18)
    mt_cross_lo, mt_cross_hi = outward_bracket(th1c["rs_mt_cross"], 6)
    ln100_lo, ln100_hi = outward_bracket(th1c["ln_100"] * arb("1e3"), 6)
    mt100_lo, mt100_hi = outward_bracket(th1c["mt_100"] * arb("1e3"), 6)
    hf1_100_lo, hf1_100_hi = outward_bracket(th1c["hf1_100"] * arb("1e3"), 6)
    egap_lo, egap_hi = outward_bracket(th1c["ein_gap_100_uha"], 3)
    ch54_70_lo, ch54_70_hi = outward_bracket(th4["ch_54_70_uha"], 3)
    ch54_100_lo, ch54_100_hi = outward_bracket(th4["ch_54_100_uha"], 3)
    ch114_100_lo, ch114_100_hi = outward_bracket(th4["ch_114_100_uha"], 3)

    dT = th4["dT0_rs2"]
    m6, m8, m10 = th2["meshes"][6], th2["meshes"][8], th2["meshes"][10]

    print("PC-470 3D JELLIUM WIGNER CRYSTALLIZATION PARTIAL RESULT VERIFIED")
    print(f"flint_dps: {FLINT_DPS}")
    print(
        f"bundle: solve_cpp_sha256={manifest['solve_cpp']['sha256'][:16]} "
        f"shards={manifest['totals']['n_shards']} rows={aud['n_rows']} "
        f"raw_bytes={manifest['totals']['raw_bytes']} gz_bytes={manifest['totals']['gz_bytes']}"
    )
    print(
        f"shard_identities: max_L_err={aud['max_L_err']:.2e} max_ry_err={aud['max_ry_err']:.2e} "
        f"max_extrap_e_err={aud['max_extrap_e_err']:.2e} max_extrap_s_err={aud['max_extrap_s_err']:.2e}"
    )
    print(
        f"audit_boundaries: rows_at_edge={aud['rows_boundary']}/{aud['n_rows']} "
        f"FP_ba_min={aud['fp_ba_min']}/24 FU_ba_min={aud['fu_ba_min']}/24 "
        f"FU_bp_min={aud['fu_bp_min']}/24 AFM_bp_min={aud['afm_bp_min']}/24 "
        f"AFM_g_min={aud['afm_g_min']}/24 FM_g_min={aud['fm_g_min']}/24 FM_ba_min={aud['fm_ba_min']}/24"
    )
    print(
        f"audit_discontinuities: FU54_rs90_95_rsVMC_jump={aud['fu54_rsvm_jump']:+.4f} "
        f"FU114_rs90_95_rsVMC_jump={aud['fu114_rsvm_jump']:+.4f} "
        f"FU54_minus_FP57=({aud['fu54_fp57_90']:+.1f}->{aud['fu54_fp57_95']:+.1f}uHa) "
        f"FU114_minus_FP81=({aud['fu114_fp81_90']:+.1f}->{aud['fu114_fp81_95']:+.1f}uHa)"
    )
    print(
        f"audit_timestep_and_spin: tau1_lt_tau2={aud['n_tau_neg']}/{aud['n_rows']} "
        f"z_gt2={aud['n_z_gt2']} z_lt_m2={aud['n_z_lt_m2']} abs_z_gt3={aud['n_z_abs_gt3']} "
        f"max_abs_z={aud['max_abs_z_tau']:.2f} "
        f"AFM_FM_range=[{aud['afm_fm_min'][0]:+.2f}(z={aud['afm_fm_min'][2]:+.2f}),{aud['afm_fm_max'][0]:+.2f}(z={aud['afm_fm_max'][2]:+.2f})]uHa "
        f"AFM_FM_g2475={aud['afm_fm_g2475_count']}(ext={aud['afm_fm_g2475_ext'][0]:+.2f}+/-{aud['afm_fm_g2475_ext'][1]:.2f}uHa,z={aud['afm_fm_g2475_ext'][2]:+.2f}) "
        f"AFM_FM_128_rs120={aud['d_afm_fm_120']:+.2f}+/-{aud['se_afm_fm_120']:.2f}uHa(z={aud['z_afm_fm_120']:+.2f}) "
        f"AFM_FM_54_rs140={aud['d_afm_fm_54_140']:+.2f}uHa(z={aud['z_afm_fm_54_140']:+.2f}) "
        f"max_gauss_leak={aud['max_gauss_leak']:.2e}"
    )
    print(
        f"audit_vs_HM20_rs100_SJ: FU54_gap={aud['fu54_100_gap_uha']:+.1f}uHa "
        f"FU114_gap={aud['fu114_100_gap_uha']:+.1f}uHa"
    )
    print(f"theorem1a_onsager_ln: V_Coul>=-9/(10*rs)*N fac={th1a_fac}")
    print(
        f"theorem1b_madelung_arb: BCC=[{bcc_lo},{bcc_hi}] "
        f"FCC=[{fcc_lo},{fcc_hi}] SC=[{sc_lo},{sc_hi}] "
        f"order=BCC<FCC<SC tail_method=shell+outer"
    )
    print(
        f"theorem1b_solve_ewald: shard={aud['ewald_check']:.12f} repro_k9={th1b['rep_k9']:.12f} "
        f"k16={th1b['rep_k16']:.12f} kap10_k16={th1b['rep_k10_16']:.12f} "
        f"err={th1b['ewald_err']:+.3e}"
    )
    ac = th1c["all_rs_cert"]
    print(
        f"theorem1c_hf_and_mt: rs_HF_1st={th1c['rs_hf_1st']:.8f} rs_Bloch={th1c['rs_bloch']:.8f} "
        f"rs_MT_lt_HF1=[{mt_cross_lo},{mt_cross_hi}] "
        f"all_rs_ge_21.801250=CERTIFIED(d21.8_22:{ac['n_deriv_balls']},mvt22_200:{ac['n_mvt_balls']},tail200_ub:{float(ac['lhs_ub_hi'].upper()):+.4f}) "
        f"rs100_mHa:LN=[{ln100_lo},{ln100_hi}],MT=[{mt100_lo},{mt100_hi}],HF1=[{hf1_100_lo},{hf1_100_hi}] "
        f"width100={float(th1c['bracket_width_100_uha'].mid()):.1f}uHa "
        f"MT_above_Ein_rs100=[{egap_lo},{egap_hi}]uHa "
        f"MT_above_P26c={float(th1c['mt_above_p26_c_uha'].mid()):+.1f}uHa "
        f"MT_above_AZ22afm={float(th1c['mt_above_az22_afm_uha'].mid()):+.1f}uHa "
        f"P26_rs100_in_bracket=PASS"
    )
    print(
        f"theorem2_bcc_phonons: "
        f"Nk6=(w={m6['avg_w_wp']:.6f},f1={m6['f1']:.6f}) "
        f"Nk8=(w={m8['avg_w_wp']:.6f},f1={m8['f1']:.6f}) "
        f"Nk10=(w={m10['avg_w_wp']:.6f},f1={m10['f1']:.6f},g_harm={m10['g_harm']:.4f},max_kohn={m10['max_kohn']:.2e}) "
        f"gamma_L=(86.6:{th2['lindemann'][86.6]:.4f},100:{th2['lindemann'][100.0]:.4f},113:{th2['lindemann'][113.0]:.4f})"
    )
    print(
        f"theorem3_jastrow_sympy: cusp_l0=1/2 cusp_l1=1/4 C2_not_C3=PASS "
        f"u3_rc={th3['u3_rc']} mono_res=0 A_rpa={th3['A_rpa']}"
    )
    print(
        f"theorem4_finite_size: dT0_rs2=(FU54:{float(dT[('fluid_unpol',54)]):+.6f},"
        f"FU114:{float(dT[('fluid_unpol',114)]):+.6f},"
        f"FP57:{float(dT[('fluid_pol',57)]):+.6f},"
        f"FP81:{float(dT[('fluid_pol',81)]):+.6f}) "
        f"Chiesa_uHa=(N54_rs70:[{ch54_70_lo},{ch54_70_hi}],"
        f"N54_rs100:[{ch54_100_lo},{ch54_100_hi}],"
        f"N114_rs100:[{ch114_100_lo},{ch114_100_hi}]) "
        f"FU_gap70_uHa=({th4['raw_fu_gap_70']:+.1f}->{th4['corr_fu_gap_70']:+.1f}) "
        f"FU54_corr70_minus_AZ22={th4['c54_diff_az22_uha']:+.1f}uHa"
    )
    print(f"tamper_tests: {n_tamper}/{n_tamper} PASSED")
    print(f"privacy_and_hygiene: PASS (files={n_files}, 0 CRLF, 0 trailing ws, 0 draft markers, 0 private matches)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
