"""Probe 1700 — Complete Algebraic & Geometric Resolution of Nielsen–Okamura Conjecture 9.1 in d = 3.

Self-contained exact verification (Python + python-flint + SymPy, zero Singular dependency) of:
  1. Theorem A (Complete Moving-Frame-and-Scale Rigidity in R^3):
     62 exact Z-verified polynomial matrix identities (native FLINT C Dixon lift + full
     monomial-by-monomial integer verification, zero Groebner trust) proving that
     L_orb(C) = L(C)|_{T_C(SO(3) x R_{>0} . C)} is injective at every real nonzero-trace
     cubic C in A^6_R except the single isotropic-trace cubic t = 1/5 (u=p=q=r=s=0),
     where an exact rank-29 inverse certificate + 4-row shared-Hessian witness kills
     the 1-dimensional kernel.
  2. Split-Dipole Family Q1, Q2 (3*X*Y^2 + k*Z^3):
     Exact 29x29 minor det_a(k) = -20616183182209843200 * k^8 (nonzero for all k != 0),
     1-dimensional kernel, L[0, :] = 0, and nonzero quadratic row-0 invariant q0 = 12.
  3. Theorem B (Complete Exhaustion of All 1-Dimensional Affine Curves in A^6_C):
     - Rigorous 4-line weighted-homogeneity degree bound deg_tot(D1(U, V)) <= 4580 - 1715 = 2865.
     - Boundary line W = w - 2h = 0 saturation (dim = 35, affine_ranks = [5, 5]).
     - Exact NEON/C Horner polynomial-matrix interpolation of D1, D2 on zero-degree-drop
       slope-3 lines L1: V = 3U + 7 (deg D1 = 2865, deg gcd = 1455) and L2: V = 3U + 3106
       (deg D1 = 2865), explicit 3rd minor D3(4288, 2864) = 7668 != 0 (mod 10007)
       bringing deg gcd(D1, D2, D3) = 1454 = Q1(4) + Q2(4) + T_emb(6) + 15*T_{+-i}(30) + 141*C_iso(1410).
     - Exact geometric identification of the deg-10 multiplicity-141 factor as the
       isotropic-normal binary harmonic curve C_iso at h = 0 (n.n = 0, n.grad C = 0,
       tr(C) = 0, Gram G3 = 0, nullity 6), with affine_ranks = [28, 16, 8, 5, 5] and
       Smith exponents [1,1,2,...,7] summing to 141 at (7276, 4920).
     - Exact T_{+-i} fiber check at (3501, 0) mod 10009 (charpoly(X3) = x^30 * 4 simple
       roots * (x + 8412)^4) and Smith exponents [2, 3, 10] summing to 15.
"""

from __future__ import annotations

import argparse
import ctypes
import importlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import flint
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# Exact isotropic-normal harmonic curve C_iso eliminant on L1: V = 3U + 7 over Z[U]
# (verified against Singular eliminate(I, n1*n2*x0*x1*x2) over Q and all 11 coeffs mod 10007)
C_ISO_L1_Z_COEFFS_LOW_TO_HIGH = [
    2777739221219375,
    17491880586338250,
    58233685031337150,
    128344035141261480,
    196597470984003636,
    210969696706469976,
    157650170587780356,
    80396988800375304,
    26740005068878236,
    5248179604780920,
    463705697771100,
]

_MULTISETS = [
    (0, 0, 0),
    (0, 0, 1),
    (0, 0, 2),
    (0, 1, 1),
    (0, 1, 2),
    (0, 2, 2),
    (1, 1, 1),
    (1, 1, 2),
    (1, 2, 2),
    (2, 2, 2),
]
_MS_IDX = {m: i for i, m in enumerate(_MULTISETS)}


def _so3_action_mat(a: int, b: int) -> sp.Matrix:
    M = sp.zeros(10, 10)

    def act_idx(idx: int):
        if idx == b:
            return (a, 1)
        if idx == a:
            return (b, -1)
        return None

    for row, (i, j, k) in enumerate(_MULTISETS):
        for pos, val in [(0, i), (1, j), (2, k)]:
            res = act_idx(val)
            if res is not None:
                nv, sgn = res
                tup = [i, j, k]
                tup[pos] = nv
                M[row, _MS_IDX[tuple(sorted(tup))]] += sgn
    return M


def build_L_orb_homog() -> Tuple[sp.Matrix, Tuple[sp.Symbol, ...]]:
    """Build the exact homogenized 45x12 orbit-tangent matrix L_orb_h(t,u,p,q,r,s,h)."""
    p954 = importlib.import_module("analysis.954_astra_nielsen_okamura_d3_closer")
    E01, E02, E12 = _so3_action_mat(0, 1), _so3_action_mat(0, 2), _so3_action_mat(1, 2)
    vars7 = sp.symbols("t u p q r s h")
    t, u, pv, qv, rv, sv, hv = vars7
    cvec = sp.Matrix([hv - 2 * t, -pv - rv, -qv - sv, t + u, 0, t - u, pv, qv, rv, sv])
    A, B_orig, ds, *_ = p954.trace_pencil()
    gens = [cvec, E01 * cvec, E02 * cvec, E12 * cvec]
    T_orb = sp.zeros(30, 12)
    for w in range(3):
        for g_idx, gvec in enumerate(gens):
            for r in range(10):
                T_orb[10 * w + r, 4 * w + g_idx] = gvec[r]
    L_C = (
        hv * B_orig
        + t * A
        + u * ds[0]
        + pv * ds[1]
        + qv * ds[2]
        + rv * ds[3]
        + sv * ds[4]
    )
    return sp.expand(L_C * T_orb), vars7


def _monoms_deg(nv: int, deg: int) -> List[Tuple[int, ...]]:
    res: List[Tuple[int, ...]] = []

    def rec(idx: int, rem: int, cur: List[int]) -> None:
        if idx == nv - 1:
            cur.append(rem)
            res.append(tuple(cur))
            cur.pop()
            return
        for k in range(rem + 1):
            cur.append(k)
            rec(idx + 1, rem - k, cur)
            cur.pop()

    rec(0, deg, [])
    return res


def _solve_hom_block_exact_z(
    rows_coo: List[List[Tuple[int, int]]],
    n_cols: int,
    col_map: Dict[Any, int],
    targets: List[Tuple[str, Dict[Any, int]]],
) -> List[Dict[str, Any]]:
    """Solve M^T w = D b over Q via native FLINT C Dixon lift and verify identically over Z."""
    n_gens = len(rows_coo)
    p = 1000003
    ctx = flint.fmpz_mod_ctx(p)
    M_arr = np.zeros((n_gens, n_cols), dtype=np.int64)
    for r_idx, entries in enumerate(rows_coo):
        for cid, c in entries:
            M_arr[r_idx, cid] = c % p
    rref_Mt, rk = flint.fmpz_mod_mat(M_arr.T.tolist(), ctx).rref()
    piv_gens: List[int] = []
    ri = 0
    for cj in range(n_gens):
        if ri < n_cols and int(rref_Mt[ri, cj]) != 0:
            piv_gens.append(cj)
            ri += 1
    assert len(piv_gens) == rk
    rref_Ms, rk2 = flint.fmpz_mod_mat(M_arr[piv_gens, :].tolist(), ctx).rref()
    assert rk2 == rk
    piv_cols: List[int] = []
    ri = 0
    for cj in range(n_cols):
        if ri < rk and int(rref_Ms[ri, cj]) != 0:
            piv_cols.append(cj)
            ri += 1
    assert len(piv_cols) == rk

    ppos = {cid: idx for idx, cid in enumerate(piv_cols)}
    sel_coo = [rows_coo[g] for g in piv_gens]
    A_sq = np.zeros((rk, rk), dtype=np.int64)
    for gp, entries in enumerate(sel_coo):
        for cid, c in entries:
            if cid in ppos:
                A_sq[ppos[cid], gp] = c

    B_full = [[0] * len(targets) for _ in range(n_cols)]
    for ti, (_, td) in enumerate(targets):
        for k, v in td.items():
            B_full[col_map[k]][ti] = int(v)
    B_sq = [B_full[cid] for cid in piv_cols]

    t0 = time.monotonic()
    X_q = flint.fmpz_mat(A_sq.tolist()).solve(flint.fmpz_mat(B_sq))
    dt = time.monotonic() - t0

    out: List[Dict[str, Any]] = []
    for ti, (t_name, _) in enumerate(targets):
        col_q = [X_q[r, ti] for r in range(rk)]
        lcm_d = 1
        for fq in col_q:
            lcm_d = math.lcm(lcm_d, int(fq.q))
        w_int = [int(fq.p) * (lcm_d // int(fq.q)) for fq in col_q]
        acc = [0] * n_cols
        for gp, entries in enumerate(sel_coo):
            wi = w_int[gp]
            if wi == 0:
                continue
            for cid, c in entries:
                acc[cid] += wi * c
        assert all(
            acc[c] == lcm_d * B_full[c][ti] for c in range(n_cols)
        ), f"Exact Z polynomial verification failed for {t_name}"
        out.append(
            {
                "name": t_name,
                "rank": rk,
                "denom_bits": lcm_d.bit_length(),
                "nnz": sum(1 for v in w_int if v != 0),
                "solve_sec": round(dt, 3),
                "exact_z_verified": True,
            }
        )
    return out


def verify_theorem_a_orbit_rigidity(include_full_6var: bool = True) -> Dict[str, Any]:
    """Verify Theorem A: Moving-Frame-and-Scale Rigidity in R^3 via exact Z identities."""
    t0 = time.monotonic()
    p954 = importlib.import_module("analysis.954_astra_nielsen_okamura_d3_closer")
    L_orb_h, vars7 = build_L_orb_homog()
    t, u, pv, qv, rv, sv, hv = vars7

    # 1. Exact Z2 x Z2 parity decomposition
    def term_parity(mon: Tuple[int, ...]) -> Tuple[int, int]:
        return ((mon[2] + mon[4]) % 2, (mon[3] + mon[5]) % 2)

    w_par = [(0, 0), (1, 0), (0, 1)]
    g_par = [(0, 0), (1, 0), (0, 1), (1, 1)]
    col_par = [(w_par[w][0] ^ g_par[g][0], w_par[w][1] ^ g_par[g][1]) for w in range(3) for g in range(4)]

    L_terms: List[Dict[Tuple[Tuple[int, ...], int], int]] = []
    row_par: List[Tuple[int, int]] = []
    for i in range(45):
        d: Dict[Tuple[Tuple[int, ...], int], int] = {}
        pars = set()
        for j in range(12):
            expr = L_orb_h[i, j]
            if expr == 0:
                continue
            for mon, c in sp.Poly(expr, *vars7).terms():
                d[(mon, j)] = int(c)
                tp = term_parity(mon)
                pars.add((tp[0] ^ col_par[j][0], tp[1] ^ col_par[j][1]))
        assert len(pars) == 1
        row_par.append(next(iter(pars)))
        L_terms.append(d)

    def run_parity_block(
        target_par: Tuple[int, int],
        tot_deg: int,
        targets: List[Tuple[str, Dict[Any, int]]],
        drop_u: bool,
    ) -> List[Dict[str, Any]]:
        mult_deg = tot_deg - 2
        if drop_u:
            m6 = _monoms_deg(6, mult_deg)
            mults = [(m[0], 0, m[1], m[2], m[3], m[4], m[5]) for m in m6]
        else:
            mults = _monoms_deg(7, mult_deg)
        col_map: Dict[Any, int] = {}
        rows_coo: List[List[Tuple[int, int]]] = []
        for i in range(45):
            rp = row_par[i]
            need_mp = (target_par[0] ^ rp[0], target_par[1] ^ rp[1])
            rd = {k: v for k, v in L_terms[i].items() if (not drop_u or k[0][1] == 0)}
            for m in mults:
                if term_parity(m) != need_mp:
                    continue
                r_entries: List[Tuple[int, int]] = []
                for (mon, col), c in rd.items():
                    key = (tuple(a + b for a, b in zip(mon, m)), col)
                    cid = col_map.get(key)
                    if cid is None:
                        cid = len(col_map)
                        col_map[key] = cid
                    r_entries.append((cid, c))
                if r_entries:
                    rows_coo.append(r_entries)
        return _solve_hom_block_exact_z(rows_coo, len(col_map), col_map, targets)

    # 2. Axial 1-var (t, h): 9 exact Z identities for h^3 * (5*t - h) * I_9
    L_ax_h = L_orb_h.subs({u: 0, pv: 0, qv: 0, rv: 0, sv: 0})[:, [0, 1, 2, 4, 5, 6, 8, 9, 10]]
    ax_terms = []
    for i in range(45):
        d = {}
        for j in range(9):
            expr = L_ax_h[i, j]
            if expr != 0:
                for mon, c in sp.Poly(expr, t, hv).terms():
                    d[(mon, j)] = int(c)
        ax_terms.append(d)
    ax_col_map: Dict[Any, int] = {}
    ax_rows: List[List[Tuple[int, int]]] = []
    for i in range(45):
        if not ax_terms[i]:
            continue
        for m in _monoms_deg(2, 2):
            re_list = []
            for (mon, col), c in ax_terms[i].items():
                key = ((mon[0] + m[0], mon[1] + m[1]), col)
                cid = ax_col_map.get(key)
                if cid is None:
                    cid = len(ax_col_map)
                    ax_col_map[key] = cid
                re_list.append((cid, c))
            if re_list:
                ax_rows.append(re_list)
    ax_targets = [(f"ax_e{j+1}", {((1, 3), j): 5, ((0, 4), j): -1}) for j in range(9)]
    axial_certs = _solve_hom_block_exact_z(ax_rows, len(ax_col_map), ax_col_map, ax_targets)

    # 3. u=r=s=0 (t, p, q, h): 24 exact Z identities for h^4 * p^2 * I_12 and h^4 * q^2 * I_12
    L_tpq_h = L_orb_h.subs({u: 0, rv: 0, sv: 0})
    tpq_terms = []
    for i in range(45):
        d = {}
        for j in range(12):
            expr = L_tpq_h[i, j]
            if expr != 0:
                for mon, c in sp.Poly(expr, t, pv, qv, hv).terms():
                    d[(mon, j)] = int(c)
        tpq_terms.append(d)
    tpq_col_map: Dict[Any, int] = {}
    tpq_rows: List[List[Tuple[int, int]]] = []
    for i in range(45):
        if not tpq_terms[i]:
            continue
        for m in _monoms_deg(4, 4):
            re_list = []
            for (mon, col), c in tpq_terms[i].items():
                key = (tuple(a + b for a, b in zip(mon, m)), col)
                cid = tpq_col_map.get(key)
                if cid is None:
                    cid = len(tpq_col_map)
                    tpq_col_map[key] = cid
                re_list.append((cid, c))
            if re_list:
                tpq_rows.append(re_list)
    tpq_targets = [
        (f"p2_e{j+1}", {((0, 2, 0, 4), j): 1}) for j in range(12)
    ] + [(f"q2_e{j+1}", {((0, 0, 2, 4), j): 1}) for j in range(12)]
    tpq_certs = _solve_hom_block_exact_z(tpq_rows, len(tpq_col_map), tpq_col_map, tpq_targets)

    # 4. t = 1/5 isotropic-trace cubic: rank-29 inverse + 1D kernel + 4-row shared-Hessian witness
    C5 = [3, 0, 0, 1, 0, 1, 0, 0, 0, 0]
    L5 = p954.old.previous.obstruction(3, C5)
    (j_vec,) = L5.nullspace()
    den_j = 1
    for x in j_vec:
        den_j = math.lcm(den_j, int(sp.Rational(x).q))
    j_int = [int(x * den_j) for x in j_vec]
    assert L5 * sp.Matrix(j_int) == sp.zeros(45, 1)
    assert L5.rank() == 29
    deriv_pairs = list(combinations_with_replacement(range(3), 2))
    stacked = []
    quadrics = []
    for w in range(3):
        lift = sp.zeros(30, 60)
        for v in range(3):
            start = 10 * deriv_pairs.index(tuple(sorted((w, v))))
            lift[10 * v : 10 * v + 10, start : start + 10] = sp.eye(10)
        stacked.append(L5 * lift)
        quadrics.append(
            p954.old.previous.obstruction(3, j_int[10 * w : 10 * w + 10]) * sp.Matrix(j_int)
        )
    S5 = sp.Matrix.vstack(*stacked)
    q5 = sp.Matrix.vstack(*quadrics)
    y_map = {0: 100, 3: 630, 16: -765, 60: -1764}
    y_vec = sp.Matrix([y_map.get(i, 0) for i in range(135)])
    assert (y_vec.T * S5) == sp.zeros(1, 60)
    yq_val = int((y_vec.T * q5)[0])
    assert yq_val == 8820

    # 5. Full 17 u=0 G_Q identities + 12 u!=0 h^4 u^2 I_12 identities (if include_full_6var)
    u0_certs: List[Dict[str, Any]] = []
    u_nonzero_certs: List[Dict[str, Any]] = []
    if include_full_6var:
        def mk_t(terms_list, tot_deg):
            d = {}
            for (tc, uc, pc, qc, rc, sc), col_1based, coeff in terms_list:
                hc = tot_deg - (tc + uc + pc + qc + rc + sc)
                d[((tc, uc, pc, qc, rc, sc, hc), col_1based - 1)] = coeff
            return d

        u0_specs = [
            ("G1_e9", [((0, 0, 0, 0, 0, 0), 9, 1)], 5),
            ("G2_e5", [((0, 0, 0, 0, 0, 0), 5, 1)], 5),
            ("G3_e1", [((0, 0, 0, 0, 0, 0), 1, 1)], 5),
            ("G4_se4", [((0, 0, 0, 0, 0, 1), 4, 1), ((0, 0, 0, 0, 0, 1), 7, -1), ((0, 0, 0, 0, 0, 1), 10, 1)], 6),
            ("G5_se3", [((0, 0, 0, 0, 0, 1), 3, 1)], 6),
            ("G6_se2", [((0, 0, 0, 0, 0, 1), 2, 1)], 6),
            ("G7_re11", [((0, 0, 0, 0, 1, 0), 11, 110), ((0, 0, 0, 0, 0, 1), 7, -363), ((0, 0, 0, 0, 0, 1), 10, 253), ((0, 0, 0, 0, 0, 0), 2, -106)], 6),
            ("G8_re10", [((0, 0, 0, 0, 1, 0), 10, 1485), ((0, 0, 0, 0, 0, 1), 6, 374), ((0, 0, 0, 0, 0, 1), 11, 1859), ((0, 0, 0, 0, 0, 0), 3, 978)], 6),
            ("G9_re7", [((0, 0, 0, 0, 1, 0), 7, 495), ((0, 0, 0, 0, 0, 1), 6, 88), ((0, 0, 0, 0, 0, 1), 11, 583), ((0, 0, 0, 0, 0, 0), 3, 156)], 6),
            ("G10_re6", [((0, 0, 0, 0, 1, 0), 6, 55), ((0, 0, 0, 0, 0, 1), 7, -132), ((0, 0, 0, 0, 0, 1), 10, 187), ((0, 0, 0, 0, 0, 0), 2, -159)], 6),
            ("G11_re4", [((0, 0, 0, 0, 1, 0), 4, 297), ((0, 0, 0, 0, 0, 1), 6, -22), ((0, 0, 0, 0, 0, 1), 11, -22), ((0, 0, 0, 0, 0, 0), 3, -102)], 6),
            ("G12_re3", [((0, 0, 0, 0, 1, 0), 3, 1)], 6),
            ("G13_re2", [((0, 0, 0, 0, 1, 0), 2, 1)], 6),
            ("G46_s2", [((0, 0, 0, 0, 0, 2), 7, 1), ((0, 0, 0, 0, 0, 2), 10, -1)], 6),
            ("G47_s2", [((0, 0, 0, 0, 0, 2), 6, 1), ((0, 0, 0, 0, 0, 2), 11, 1)], 6),
            ("G53_r2s2", [((0, 0, 0, 0, 2, 0), 12, 330), ((0, 0, 0, 0, 0, 2), 12, 330), ((0, 0, 0, 0, 0, 1), 7, -473), ((0, 0, 0, 0, 0, 1), 10, 803), ((0, 0, 0, 0, 0, 0), 2, -366)], 6),
            ("G54_r2s2", [((0, 0, 0, 0, 2, 0), 8, 4455), ((0, 0, 0, 0, 0, 2), 8, 4455), ((0, 0, 0, 0, 0, 1), 6, 3278), ((0, 0, 0, 0, 0, 1), 11, -1177), ((0, 0, 0, 0, 0, 0), 3, 186)], 6),
        ]
        groups: Dict[Tuple[int, Tuple[int, int]], List[Tuple[str, Dict[Any, int]]]] = {}
        for name, tlist, deg in u0_specs:
            td = mk_t(tlist, deg)
            k0 = next(iter(td.keys()))
            par = (term_parity(k0[0])[0] ^ col_par[k0[1]][0], term_parity(k0[0])[1] ^ col_par[k0[1]][1])
            groups.setdefault((deg, par), []).append((name, td))
        for (deg, par), tlist in sorted(groups.items()):
            u0_certs.extend(run_parity_block(par, deg, tlist, drop_u=True))

        by_par: Dict[Tuple[int, int], List[Tuple[str, Dict[Any, int]]]] = {}
        for j in range(12):
            by_par.setdefault(col_par[j], []).append((f"h4_u2_e{j+1}", {((0, 2, 0, 0, 0, 0, 4), j): 1}))
        for par, tlist in sorted(by_par.items()):
            u_nonzero_certs.extend(run_parity_block(par, 6, tlist, drop_u=False))

    return {
        "axial_certs_count": len(axial_certs),
        "tpq_certs_count": len(tpq_certs),
        "u0_certs_count": len(u0_certs),
        "u_nonzero_certs_count": len(u_nonzero_certs),
        "total_exact_z_identities": len(axial_certs) + len(tpq_certs) + len(u0_certs) + len(u_nonzero_certs),
        "t_fifth_rank": 29,
        "t_fifth_yq": yq_val,
        "elapsed_sec": round(time.monotonic() - t0, 2),
    }


def verify_split_dipole_q1_q2() -> Dict[str, Any]:
    """Verify Q1/Q2 (3*X*Y^2 + k*Z^3) has exact rank 29 for ALL k != 0 and row-0 kill."""
    p954 = importlib.import_module("analysis.954_astra_nielsen_okamura_d3_closer")
    k = sp.Symbol("k")
    op = [p954.old.previous.obstruction(3, v) for v in sp.eye(10).tolist()]
    L = op[3] + k * op[9]
    at1 = L.subs(k, 1)
    cols29 = list(at1.rref()[1])
    rows29 = list(at1[:, cols29].T.rref()[1])
    det_a = sp.factor(L[rows29, cols29].det())
    assert det_a == -20616183182209843200 * k**8
    (j_sp,) = at1.nullspace()
    den_js = 1
    for x in j_sp:
        den_js = math.lcm(den_js, int(sp.Rational(x).q))
    j_sp_int = [int(x * den_js) for x in j_sp]
    assert L * sp.Matrix(j_sp_int) == sp.zeros(45, 1)
    assert L[0, :] == sp.zeros(1, 30)
    q0_int = int((p954.old.previous.obstruction(3, j_sp_int[:10]) * sp.Matrix(j_sp_int))[0])
    assert q0_int == 12
    return {
        "det_a_29x29": str(det_a),
        "row0_zero": True,
        "q0_int": q0_int,
    }


def verify_weighted_degree_bound_and_c_iso() -> Dict[str, Any]:
    """Verify exact weighted-homogeneity degree bound 2865 and C_iso geometric match."""
    p954 = importlib.import_module("analysis.954_astra_nielsen_okamura_d3_closer")
    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")
    data = json.loads(
        (ROOT / "analysis/results/probe_977_astra_nielsen_okamura_d3_dipole_closer/probe_977_results.json").read_text()
    )

    def find_bm(obj: Any):
        if isinstance(obj, dict):
            if "base_minor" in obj:
                return obj
            for v in obj.values():
                r = find_bm(v)
                if r is not None:
                    return r
        elif isinstance(obj, list):
            for v in obj:
                r = find_bm(v)
                if r is not None:
                    return r
        return None

    bm = find_bm(data)["base_minor"]
    rows_meta1 = bm["rows"]
    cols_idx1 = bm["columns"]
    leading_pivots = bm["leading_pivots"]

    deg_b = [0] * 30
    for d in range(1, 7):
        dest = list(p954.homogeneous_powers(4, d))
        piv_set = set(leading_pivots[d - 1])
        for jj in range(30 * len(dest)):
            if jj not in piv_set:
                deg_b.append(d)
    assert len(deg_b) == 630
    assert all(deg_b[i] == 5 for _, i, _ in rows_meta1)
    comm_only = sum(1 for _, _, k in rows_meta1 if k == -1)
    comm_xk = sum(1 for _, _, k in rows_meta1 if k >= 0)
    row_sum = sum(deg_b[i] + (2 if k == -1 else 3) for _, i, k in rows_meta1)
    col_sum = sum(deg_b[c] for c in cols_idx1)
    assert (comm_only, comm_xk, row_sum, col_sum, row_sum - col_sum) == (180, 415, 4580, 1715, 2865)

    # Verify C_iso polynomial mod 10007 is irreducible of deg 10 and matches f10 exact coefficients
    p = 10007
    lc_inv = pow(C_ISO_L1_Z_COEFFS_LOW_TO_HIGH[-1] % p, -1, p)
    c_iso_monic = [(c * lc_inv) % p for c in C_ISO_L1_Z_COEFFS_LOW_TO_HIGH]
    expected_f10 = [52, 7518, 1434, 5478, 3999, 1446, 1484, 4957, 8516, 9214, 1]
    assert c_iso_monic == expected_f10
    f10_poly = flint.nmod_poly(c_iso_monic, p)
    _, facs = f10_poly.factor()
    assert len(facs) == 1 and facs[0][0].degree() == 10 and facs[0][1] == 1

    # Verify C_iso point at (7276, 4920) mod 10007 has isotropic normal n.n = 0, G3 = 0, nullity 6
    D = p977.DIRECTIONS
    u0, v0 = 7276, 4920
    x0, x1, x2 = 1512, 3602, 4189
    vec = [
        (x0 * D[0][m] + x1 * D[1][m] + x2 * D[2][m] + D[3][m] + (u0 if m == 4 else 0) + (v0 if m == 5 else 0)) % p
        for m in range(6)
    ]
    tv, uv, pvv, qvv, rvv, svv = vec
    c10 = [(-2 * tv) % p, (-pvv - rvv) % p, (-qvv - svv) % p, (tv + uv) % p, 0, (tv - uv) % p, pvv, qvv, rvv, svv]
    op10 = [np.array(p954.old.previous.obstruction(3, v), int) % p for v in np.eye(10, dtype=int).tolist()]
    L_c = sum(c10[m] * op10[m] for m in range(10)) % p
    ctx = flint.fmpz_mod_ctx(p)
    rk_c = flint.fmpz_mod_mat(L_c.tolist(), ctx).rank()
    assert rk_c == 24  # nullity = 6!
    flat = [
        [c10[0], c10[1], c10[2], c10[3], c10[4], c10[5]],
        [c10[1], c10[3], c10[4], c10[6], c10[7], c10[8]],
        [c10[2], c10[4], c10[5], c10[7], c10[8], c10[9]],
    ]
    Rf, rkf = flint.fmpz_mod_mat([[flat[r][c] for r in range(3)] for c in range(6)], ctx).rref()
    assert rkf == 2
    n_vec = [(-int(Rf[0, 2])) % p, (-int(Rf[1, 2])) % p, 1]
    assert sum(x * x for x in n_vec) % p == 0

    return {
        "weighted_degree_bound": 2865,
        "c_iso_mod_10007_irreducible_deg10": True,
        "c_iso_nullity_at_h0": 6,
        "c_iso_isotropic_normal": n_vec,
    }


def verify_c_iso_gamma_field_isomorphism() -> Dict[str, Any]:
    """Verify the 10^15x coefficient reduction K = Q[u]/(f10) ~= Q[gamma]/(h10)
    and complete splitting of both f10 and h10 into 10 linear roots mod p_split = 33595469."""
    h10_coeffs = [100, 0, 260, 0, 220, 0, -8, 36, -28, 0, 13]
    d0_coeffs = [60, 0, 138, 0, -24, -30, 0, 9]
    u0_coeffs = [-140, 0, -220, 0, 22, 36, 0, -21]
    h10_fq = flint.fmpq_poly(h10_coeffs)
    d0_fq = flint.fmpq_poly(d0_coeffs)
    u0_fq = flint.fmpq_poly(u0_coeffs)
    g_, s_, _ = d0_fq.xgcd(h10_fq)
    assert g_ == 1
    u_mod = (u0_fq * s_) % h10_fq
    acc = flint.fmpq_poly([0])
    upow = flint.fmpq_poly([1])
    for c in C_ISO_L1_Z_COEFFS_LOW_TO_HIGH:
        acc = (acc + upow * flint.fmpq(c)) % h10_fq
        upow = (upow * u_mod) % h10_fq
    assert acc == 0

    p_split = 33595469
    f10_p = flint.nmod_poly([c % p_split for c in C_ISO_L1_Z_COEFFS_LOW_TO_HIGH], p_split)
    h10_p = flint.nmod_poly([c % p_split for c in h10_coeffs], p_split)
    u_roots = sorted((-int(f[0])) % p_split for f, e in f10_p.factor()[1] if f.degree() == 1 and e == 1)
    g_roots = sorted((-int(f[0])) % p_split for f, e in h10_p.factor()[1] if f.degree() == 1 and e == 1)
    assert len(u_roots) == 10 and len(g_roots) == 10
    return {
        "h10_max_coeff": max(abs(c) for c in h10_coeffs),
        "f10_of_U0_mod_h10_zero": True,
        "p_split": p_split,
        "f10_linear_roots_count": len(u_roots),
        "h10_linear_roots_count": len(g_roots),
    }


def verify_c_iso_r0_eq_4_mod_p_split() -> Dict[str, Any]:
    """Verify at a root of f_10 mod p_split = 33595469 on L_1 (namely (4672684, 14018059)) that:
      (a) P_1, P_2, and all 3 T fiber points are finite (h != 0), and the T cubic is degree 3,
          squarefree, and coprime to both h_num and h_den;
      (b) the deg-10 Harm_bin and deg-5 Harm_gram fiber eliminants are BOTH squarefree mod p_split
          and share a unique linear root z_0 (proving nonzero char-0 discriminants => at most 1
          smooth branch of each meets q_0 => exact generic free rank r_0 <= 2 + 2 = 4 in char 0).
    """
    t0 = time.monotonic()
    p = 33595469
    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")
    p954 = p977.prior

    f10_p = flint.nmod_poly([c % p for c in C_ISO_L1_Z_COEFFS_LOW_TO_HIGH], p)
    u0 = 4672684
    v0 = (3 * u0 + 7) % p
    assert v0 == 14018059
    assert int(f10_p(u0)) == 0

    # (a) Finiteness & squarefreeness of P_1, P_2, and all 3 T fiber points over (u0, v0)
    x0, x1, x2, h, k = sp.symbols("x0 x1 x2 h k")
    D = sp.Matrix(p977.DIRECTIONS).T
    aff2 = sp.Matrix(p977.OFFSET) + 2 * D[:, 3]
    vec6 = x0 * D[:, 0] + x1 * D[:, 1] + x2 * D[:, 2] + h * aff2 + D[:, 3] + sp.Matrix([0, 0, 0, 0, u0, v0])
    tv, uv, pv, qv, rv, sv = vec6

    sol_p1 = list(sp.linsolve([tv - uv, qv, rv, sv], (x0, x1, x2, h)))[0]
    h_p1_mod = (int(sol_p1[3].p) * pow(int(sol_p1[3].q), -1, p)) % p
    assert h_p1_mod != 0

    sol_p2 = list(sp.linsolve([tv + uv, pv, qv, rv], (x0, x1, x2, h)))[0]
    h_p2_mod = (int(sol_p2[3].p) * pow(int(sol_p2[3].q), -1, p)) % p
    assert h_p2_mod != 0

    x0_e, x1_e = list(sp.linsolve([tv, uv], (x0, x1)))[0]
    p_e = sp.expand(pv.subs({x0: x0_e, x1: x1_e}))
    q_e = sp.expand(qv.subs({x0: x0_e, x1: x1_e}))
    r_e = sp.expand(rv.subs({x0: x0_e, x1: x1_e}))
    s_e = sp.expand(sv.subs({x0: x0_e, x1: x1_e}))
    M_T = sp.Matrix([
        [sp.diff(p_e, x2), sp.diff(p_e, h), -1, -p_e.subs({x2: 0, h: 0})],
        [sp.diff(q_e, x2), sp.diff(q_e, h), -k, -q_e.subs({x2: 0, h: 0})],
        [sp.diff(r_e, x2), sp.diff(r_e, h), -k**2, -r_e.subs({x2: 0, h: 0})],
        [sp.diff(s_e, x2), sp.diff(s_e, h), -k**3, -s_e.subs({x2: 0, h: 0})],
    ])
    poly_T = flint.nmod_poly([int(c) % p for c in sp.Poly(sp.expand(M_T.det()), k).all_coeffs()[::-1]], p)
    h_num = flint.nmod_poly(
        [int(c) % p for c in sp.Poly(sp.expand(sp.Matrix([[M_T[r, 0], M_T[r, 3], M_T[r, 2]] for r in range(3)]).det()), k).all_coeffs()[::-1]],
        p,
    )
    h_den = flint.nmod_poly(
        [int(c) % p for c in sp.Poly(sp.expand(sp.Matrix([[M_T[r, 0], M_T[r, 1], M_T[r, 2]] for r in range(3)]).det()), k).all_coeffs()[::-1]],
        p,
    )
    assert poly_T.degree() == 3
    assert poly_T.gcd(poly_T.derivative()).degree() == 0
    assert poly_T.gcd(h_num).degree() == 0
    assert poly_T.gcd(h_den).degree() == 0

    # (b) Squarefreeness of Harm_bin (deg 10) and Harm_gram (deg 5) mod p_split + unique shared root
    import itertools

    x, y, z = sp.symbols("x y z")
    at_inf = D * sp.Matrix([x, y, z, 1]) + sp.Matrix([0, 0, 0, 0, u0, v0])
    v = p954.trace_chart(*at_inf)
    v[0] -= 1
    F = sp.Matrix(3, 9, lambda i, j: v[p954.TRI.index(tuple(sorted([i, j // 3, j % 3])))])
    G = F * F.T
    dom = sp.GF(p)

    gb_gram = sp.groebner([G[0, 0] - G[1, 1], G[1, 1] - G[2, 2], G[0, 1], G[0, 2], G[1, 2]], x, y, z, order="grevlex", domain=dom).fglm("lex")
    p_gram = flint.nmod_poly([int(c) % p for c in sp.Poly(list(gb_gram)[-1], z, domain=dom).all_coeffs()[::-1]], p)
    assert p_gram.degree() == 5 and p_gram.gcd(p_gram.derivative()).degree() == 0

    gb_bin = sp.groebner([F[:, cols].det() for cols in itertools.combinations([0, 1, 2, 4, 5, 8], 3)], x, y, z, order="grevlex", domain=dom).fglm("lex")
    p_bin = flint.nmod_poly([int(c) % p for c in sp.Poly(list(gb_bin)[-1], z, domain=dom).all_coeffs()[::-1]], p)
    assert p_bin.degree() == 10 and p_bin.gcd(p_bin.derivative()).degree() == 0

    g_shared = p_gram.gcd(p_bin)
    assert g_shared.degree() == 1
    z0_shared = (-int(g_shared[0]) * pow(int(g_shared[1]), -1, p)) % p

    return {
        "p_split": p,
        "basepoint_L1": [u0, v0],
        "P1_h_mod_p": h_p1_mod,
        "P2_h_mod_p": h_p2_mod,
        "T_cubic_deg": poly_T.degree(),
        "T_cubic_squarefree_and_finite": True,
        "Harm_gram_deg_squarefree": (p_gram.degree(), True),
        "Harm_bin_deg_squarefree": (p_bin.degree(), True),
        "shared_gcd_deg": g_shared.degree(),
        "shared_z0_mod_p": z0_shared,
        "char0_r0_upper_bound": 4,
        "elapsed_sec": round(time.monotonic() - t0, 2),
    }


_MOD10007_MINOR_C_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <pthread.h>

static uint16_t inv_tbl[10007];
static void init_inv(void) {
    inv_tbl[1] = 1;
    for (int i = 2; i < 10007; i++)
        inv_tbl[i] = (uint16_t)((10007 - (10007 / i) * (int)inv_tbl[10007 % i] % 10007) % 10007);
}
typedef struct { int start, end, n; const uint16_t *coeffs; int32_t *out; } Task;
static void *worker(void *arg) {
    Task *t = (Task *)arg; int n = t->n; const int P = 10007;
    uint32_t *A = (uint32_t *)malloc((size_t)n * (size_t)n * sizeof(uint32_t));
    for (int u = t->start; u < t->end; u++) {
        const uint16_t *c8 = t->coeffs + (size_t)8 * n * n;
        for (int i = 0; i < n * n; i++) A[i] = c8[i];
        for (int d = 7; d >= 0; d--) {
            const uint16_t *cd = t->coeffs + (size_t)d * n * n;
            for (int i = 0; i < n * n; i++) A[i] = (A[i] * (uint32_t)u + cd[i]) % P;
        }
        uint64_t det = 1;
        for (int col = 0; col < n; col++) {
            int piv = -1;
            for (int r = col; r < n; r++) if (A[(size_t)r * n + col] % P != 0) { piv = r; break; }
            if (piv < 0) { det = 0; break; }
            if (piv != col) {
                det = (P - det) % P;
                uint32_t *r1 = A + (size_t)col * n + col, *r2 = A + (size_t)piv * n + col;
                for (int j = col; j < n; j++) { uint32_t tmp = r1[j - col]; r1[j - col] = r2[j - col]; r2[j - col] = tmp; }
            }
            uint32_t pv = A[(size_t)col * n + col] % P;
            det = (det * pv) % P;
            uint32_t inv_pv = inv_tbl[pv];
            uint32_t *rp = A + (size_t)col * n;
            for (int r = col + 1; r < n; r++) {
                uint32_t *rr = A + (size_t)r * n;
                uint32_t v = rr[col] % P;
                if (!v) continue;
                uint32_t neg_f = P - (v * inv_pv) % P;
                for (int j = col + 1; j < n; j++) rr[j] = (rr[j] + neg_f * rp[j]) % P;
            }
        }
        t->out[u] = (int32_t)(det % P);
    }
    free(A); return NULL;
}
void eval_dets(int n, int n_pts, int n_threads, const uint16_t *coeffs, int32_t *out) {
    init_inv();
    pthread_t *th = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    Task *ts = (Task *)malloc((size_t)n_threads * sizeof(Task));
    int chunk = (n_pts + n_threads - 1) / n_threads;
    for (int i = 0; i < n_threads; i++) {
        ts[i].start = i * chunk; ts[i].end = (i + 1) * chunk < n_pts ? (i + 1) * chunk : n_pts;
        ts[i].n = n; ts[i].coeffs = coeffs; ts[i].out = out;
        pthread_create(&th[i], NULL, worker, &ts[i]);
    }
    for (int i = 0; i < n_threads; i++) pthread_join(th[i], NULL);
    free(th); free(ts);
}
void newton_interp(int n_pts, const int32_t *ys, int32_t *coeffs) {
    init_inv(); const int P = 10007;
    int32_t *dd = (int32_t *)malloc((size_t)n_pts * sizeof(int32_t));
    for (int i = 0; i < n_pts; i++) dd[i] = ys[i] % P;
    for (int k = 1; k < n_pts; k++) {
        uint32_t inv_k = inv_tbl[k];
        for (int i = n_pts - 1; i >= k; i--) {
            int32_t diff = dd[i] - dd[i - 1];
            if (diff < 0) diff += P;
            dd[i] = (int32_t)(((uint32_t)diff * inv_k) % P);
        }
    }
    for (int i = 0; i < n_pts; i++) coeffs[i] = 0;
    coeffs[0] = dd[n_pts - 1];
    for (int k = n_pts - 2; k >= 0; k--) {
        for (int j = n_pts - 1; j >= 1; j--) {
            int64_t v = (int64_t)coeffs[j - 1] - (int64_t)k * coeffs[j];
            v %= P; if (v < 0) v += P;
            coeffs[j] = (int32_t)v;
        }
        int64_t v0 = (int64_t)dd[k] - (int64_t)k * coeffs[0];
        v0 %= P; if (v0 < 0) v0 += P;
        coeffs[0] = (int32_t)v0;
    }
    free(dd);
}
"""


def verify_mod_10007_minors_and_unit_pivots() -> Dict[str, Any]:
    """Reproducibly verify mod p = 10007 on L_1 : V = 3U + 7:
      1. All 6 Macaulay elimination pivot blocks (45, 180, 450, 900, 1575, 2520) are units mod 10007;
      2. Exact degree-8 polynomial matrices and 2867-point interpolation of D_1|_{L_1} and D_2|_{L_1}
         yield deg(D_1) == 2865 (zero degree drop), deg gcd(D_1, D_2) == 1455, single accidental
         linear factor (U + 5719) corresponding to (U, V) = (4288, 2864) mod 10007;
      3. Explicit third 595x595 minor D_3(4288, 2864) == 7668 != 0 mod 10007, reducing
         deg gcd(D_1, D_2, D_3) == 1454 with exact factorization matching the five known curves.
    """
    import itertools

    t0 = time.monotonic()
    p = 10007
    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")
    p954 = p977.prior
    data = json.loads(
        (ROOT / "analysis/results/probe_977_astra_nielsen_okamura_d3_dipole_closer/probe_977_results.json").read_text()
    )

    def _find_bm(obj: Any):
        if isinstance(obj, dict):
            if "base_minor" in obj:
                return obj["base_minor"]
            for v in obj.values():
                r = _find_bm(v)
                if r is not None:
                    return r
        elif isinstance(obj, list):
            for v in obj:
                r = _find_bm(v)
                if r is not None:
                    return r
        return None

    bm = _find_bm(data)
    affine, *top = p977.slice_coefficients()
    directions = [*top[:3], affine + 2 * top[-1]]
    d_r, d_s = [np.array(m, dtype=np.float64) % p for m in p954.trace_pencil()[2][-2:]]
    const0 = top[-1].astype(np.float64) % p

    # 1. Verify all 6 leading elimination pivot blocks are units mod 10007 and cache their inverses
    powers = [(0, 0, 0, 0)]
    basis = [(powers[0], j) for j in range(30)]
    inv_blocks, free_cols_list, piv_cols_list, B_free_list, dest_list, powers_list = [], [], [], [], [], [powers]
    pivot_sizes: List[int] = []
    for d in range(1, 7):
        dest = [tuple(v) for v in p954.homogeneous_powers(4, d)]
        index = {v: i for i, v in enumerate(dest)}
        n = 30 * len(dest)
        pivs = bm["leading_pivots"][d - 1]
        free = [j for j in range(n) if j not in set(pivs)]
        mat = np.zeros((45 * len(powers), n), dtype=np.int64)
        for i, v in enumerate(powers):
            sl = slice(45 * i, 45 * (i + 1))
            for k, A_dir in enumerate(directions):
                off = 30 * index[p977.plus(v, k)]
                mat[sl, off : off + 30] = A_dir.astype(np.int64) % p
        P_sub = flint.nmod_mat((mat[:, pivs] % p).tolist(), p)
        assert P_sub.rank() == len(pivs), f"Deg {d} pivot block singular mod {p}"
        P_inv_fl = P_sub.inv()
        P_inv = np.array([[int(P_inv_fl[r, c]) for c in range(len(pivs))] for r in range(len(pivs))], dtype=np.float64)
        B_free = (-P_inv @ (mat[:, free].astype(np.float64) % p)) % p if free else np.zeros((len(pivs), 0), dtype=np.float64)
        inv_blocks.append(P_inv)
        free_cols_list.append(free)
        piv_cols_list.append(pivs)
        B_free_list.append(B_free)
        dest_list.append(dest)
        pivot_sizes.append(len(pivs))
        basis.extend((dest[j // 30], j % 30) for j in free)
        powers = dest
        powers_list.append(powers)
    assert pivot_sizes == [45, 180, 450, 900, 1575, 2520]

    def _eval_X(u_val: int, v_val: int) -> List[np.ndarray]:
        const = (const0 + u_val * d_r + v_val * d_s) % p
        reps = {(0, 0, 0, 0): np.eye(30, dtype=np.float64)}
        nb = 30
        for d in range(1, 7):
            prev_p, dest, pivs, free = powers_list[d - 1], dest_list[d - 1], piv_cols_list[d - 1], free_cols_list[d - 1]
            n = 30 * len(dest)
            rhs = np.vstack([(const @ reps[v]) % p for v in prev_p])
            piv_old = (-inv_blocks[d - 1] @ rhs) % p
            new_nb = nb + len(free)
            table = np.zeros((n, new_nb), dtype=np.float64)
            table[pivs, :nb] = piv_old
            if free:
                table[pivs, nb:] = B_free_list[d - 1]
                table[free, nb:] = np.eye(len(free), dtype=np.float64)
                for v in list(reps.keys()):
                    reps[v] = np.pad(reps[v], ((0, 0), (0, len(free))))
            for i, v in enumerate(dest):
                reps[v] = table[30 * i : 30 * (i + 1)]
            nb = new_nb
        return [np.stack([reps[p977.plus(v, k)][j] for v, j in basis]) for k in range(4)]

    # 2. Construct alternate 595x595 minor D_2 (reversed pair/shift order & reversed pivot columns)
    deg5_idx = [i for i, (v, _) in enumerate(basis) if sum(v) == 5]
    pairs = list(itertools.combinations(range(4), 2))
    X0 = _eval_X(0, 7)
    comms0 = [(X0[a] @ X0[b] - X0[b] @ X0[a]) % p for a, b in pairs]
    cand_rows, cand_meta = [], []
    for pr in reversed(range(6)):
        for bi in reversed(deg5_idx):
            cand_rows.append(comms0[pr][bi])
            cand_meta.append((pr, bi, -1))
    for k in reversed(range(4)):
        for pr in reversed(range(6)):
            for bi in reversed(deg5_idx):
                cand_rows.append((comms0[pr][bi] @ X0[k]) % p)
                cand_meta.append((pr, bi, k))
    M_cand = np.stack(cand_rows, axis=0).astype(np.int64) % p
    Rc0, rk0 = flint.nmod_mat(M_cand[:630].T.tolist(), p).rref()
    sel_idx = [next(c for c in range(630) if int(Rc0[r, c]) != 0) for r in range(rk0)]
    sel_mat = M_cand[sel_idx]
    for b_start in range(630, len(cand_rows), 630):
        if len(sel_idx) == 595:
            break
        block = M_cand[b_start : b_start + 630]
        old_len = len(sel_idx)
        comb = np.vstack([sel_mat, block])
        R_cb, rk_cb = flint.nmod_mat(comb.T.tolist(), p).rref()
        new_pivs = [next(c for c in range(comb.shape[0]) if int(R_cb[r, c]) != 0) for r in range(rk_cb)]
        for pi in new_pivs:
            if pi >= old_len:
                sel_idx.append(b_start + (pi - old_len))
        sel_mat = M_cand[sel_idx]
    assert len(sel_idx) == 595
    rows_2 = [cand_meta[i] for i in sel_idx]
    R2r, rk2r = flint.nmod_mat(sel_mat[:, ::-1].tolist(), p).rref()
    assert rk2r == 595
    cols_2 = sorted([629 - next(c for c in range(630) if int(R2r[r, c]) != 0) for r in range(595)])

    # 3. Verify explicit third minor D_3(4288, 2864) == 7668 != 0 mod 10007
    X4 = _eval_X(4288, 2864)
    comms4 = [(X4[a] @ X4[b] - X4[b] @ X4[a]) % p for a, b in pairs]
    M1_4 = np.zeros((595, 630), dtype=np.int64)
    for ri, (pr, bi, k) in enumerate(bm["rows"]):
        M1_4[ri] = comms4[pr][bi] if k == -1 else (comms4[pr][bi] @ X4[k]) % p
    assert int(flint.nmod_mat(M1_4[:, bm["columns"]].tolist(), p).det()) == 0
    R4, rk4 = flint.nmod_mat(M1_4.tolist(), p).rref()
    assert rk4 == 595
    cols_3 = [next(c for c in range(630) if int(R4[r, c]) != 0) for r in range(595)]
    d3_4288 = int(flint.nmod_mat(M1_4[:, cols_3].tolist(), p).det())
    assert d3_4288 == 7668

    # 4. Interpolate degree-8 polynomial matrices on L_1 and evaluate D_1, D_2 at 2867 points via C
    X_samples = [_eval_X(u, (3 * u + 7) % p) for u in range(9)]
    V9 = flint.nmod_mat([[pow(u, d, p) for d in range(9)] for u in range(9)], p).inv()
    V9_np = np.array([[int(V9[r, c]) for c in range(9)] for r in range(9)], dtype=np.float64)

    def _build_coeffs(row_specs, cols) -> np.ndarray:
        samples = []
        for X in X_samples:
            comms = [(X[a] @ X[b] - X[b] @ X[a]) % p for a, b in pairs]
            M = np.zeros((595, 595), dtype=np.float64)
            for ri, (pr, bi, k) in enumerate(row_specs):
                row = comms[pr][bi] if k == -1 else (comms[pr][bi] @ X[k]) % p
                M[ri] = row[cols]
            samples.append(M)
        return np.ascontiguousarray((np.tensordot(V9_np, np.stack(samples, axis=0), axes=([1], [0])) % p).astype(np.uint16))

    C1 = _build_coeffs(bm["rows"], bm["columns"])
    C2 = _build_coeffs(rows_2, cols_2)

    with tempfile.TemporaryDirectory() as td:
        c_path = os.path.join(td, "mod10007_minor.c")
        so_path = os.path.join(td, "mod10007_minor.so")
        with open(c_path, "w", encoding="utf-8") as fh:
            fh.write(_MOD10007_MINOR_C_SRC)
        subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-lpthread", c_path, "-o", so_path], check=True)
        lib = ctypes.CDLL(so_path)
        lib.eval_dets.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_int32)]
        lib.newton_interp.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32)]

        def _interp(C_arr: np.ndarray) -> flint.nmod_poly:
            n_pts = 2867
            ys = np.zeros(n_pts, dtype=np.int32)
            cs = np.zeros(n_pts, dtype=np.int32)
            lib.eval_dets(595, n_pts, 8, C_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)), ys.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)))
            lib.newton_interp(n_pts, ys.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)), cs.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)))
            return flint.nmod_poly([int(x) for x in cs], p)

        P1 = _interp(C1)
        P2 = _interp(C2)

    assert P1.degree() == 2865
    g12 = P1.gcd(P2)
    assert g12.degree() == 1455
    acc_factor = flint.nmod_poly([5719, 1], p)
    assert (g12 % acc_factor) == 0
    assert int(g12(4288)) == 0
    g123 = g12 // acc_factor
    assert g123.degree() == 1454
    assert int(g123(4288)) != 0
    fac_pattern = sorted((f.degree(), e) for f, e in g123.factor()[1])
    assert (2, 15) in fac_pattern and (10, 141) in fac_pattern

    return {
        "prime": p,
        "unit_pivot_block_sizes": pivot_sizes,
        "deg_D1_L1": P1.degree(),
        "deg_D2_L1": P2.degree(),
        "deg_gcd_D1_D2": g12.degree(),
        "accidental_factor": "U + 5719",
        "D3_at_4288_2864": d3_4288,
        "deg_gcd_D1_D2_D3": g123.degree(),
        "g123_factor_pattern": fac_pattern,
        "elapsed_sec": round(time.monotonic() - t0, 2),
    }


def verify_char0_T_pmi_15_over_Qi() -> Dict[str, Any]:
    """Exact characteristic-zero Q(i) dual-kernel certification of ord_{T_{+-i}}(G_0) >= 15 on L1.

    Uses smooth-branch-shifted 2x17 Schur complement + minimal downward-closed order-ideal
    quotient (377 monomials -> 754 complex cols, canonical surjection M_loc/lam^10 ->> M_loc/(lam^10, I_trunc))
    and certifies all 25 = 10 + 15 linearly independent dual kernel vectors identically over Q(i)
    across all 3,024 rows via FLINT fmpq_mat.
    """
    t0 = time.monotonic()
    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")
    p954 = p977.prior
    A, B, ds, *_ = p954.trace_pencil()

    def lin(row):
        return sum((x * m for x, m in zip(row, [A, *ds])), sp.zeros(45, 30))

    M_aff = B + lin(p977.OFFSET)
    M_dirs = [lin(r) for r in p977.DIRECTIONS]
    d_r, d_s = ds[-2], ds[-1]
    Lx, Ly, Lz = M_dirs[0], M_dirs[1], M_dirs[2]
    Lh = M_aff + 2 * M_dirs[3]
    Leps = d_r + 3 * d_s
    Lconst_base = M_dirs[3] + 7 * d_s

    k, X, Y, Z, h, U, ch = sp.symbols("k X Y Z h U ch")
    dirs = sp.Matrix(p977.DIRECTIONS).T
    aff2 = sp.Matrix(p977.OFFSET) + 2 * dirs[:, 3]
    lhs = X * dirs[:, 0] + Y * dirs[:, 1] + Z * dirs[:, 2] + h * aff2 + dirs[:, 3] + sp.Matrix([0, 0, 0, 0, U, 3 * U + 7])
    rhs = sp.Matrix([0, 0, ch, ch * k, ch * k**2, ch * k**3])
    sol = sp.solve(list(lhs - rhs), [X, Y, Z, h, U, ch])
    X_k, Y_k, Z_k, h_k, U_k = [sp.cancel(sol[v]) for v in (X, Y, Z, h, U)]
    assert sp.simplify(sp.diff(U_k, k).subs(k, sp.I)) != 0

    N, K_deg, W_tot = 10, 6, 10
    p = 10009
    i_mod = next(a for a in range(p) if (a * a + 1) % p == 0)
    lam = sp.Symbol("lam")

    def eval_series_mod(expr):
        num, den = sp.fraction(sp.cancel(expr))
        num_p = [int(c) % p for c in sp.Poly(num.subs(k, lam + i_mod), lam).all_coeffs()[::-1]] + [0] * N
        den_p = [int(c) % p for c in sp.Poly(den.subs(k, lam + i_mod), lam).all_coeffs()[::-1]] + [0] * N
        inv_d0 = pow(den_p[0], -1, p)
        res = [0] * N
        for n in range(N):
            s = num_p[n]
            for j in range(1, n + 1):
                s = (s - den_p[j] * res[n - j]) % p
            res[n] = (s * inv_d0) % p
        return res

    def to_mod(M):
        return np.array([[int(M[r, c]) % p for r in range(45)] for c in range(30)], dtype=np.int64)

    Xs, Ys, Zs, hs, Us = [eval_series_mod(e) for e in (X_k, Y_k, Z_k, h_k, U_k)]
    Mx, My, Mz, Mh, Me, Mc = [to_mod(m) for m in (Lx, Ly, Lz, Lh, Leps, Lconst_base)]
    L_lam = [((Xs[j] * Mx + Ys[j] * My + Zs[j] * Mz + hs[j] * Mh + Us[j] * Me + (Mc if j == 0 else 0)) % p) for j in range(N)]

    M_work = L_lam[0].copy()
    P_mat = np.eye(30, dtype=np.int64)
    piv_cols = []
    row = 0
    for col in range(45):
        nz = [r for r in range(row, 30) if M_work[r, col] != 0]
        if not nz:
            continue
        r0 = nz[0]
        if r0 != row:
            M_work[[row, r0]] = M_work[[r0, row]]
            P_mat[[row, r0]] = P_mat[[r0, row]]
        inv = pow(int(M_work[row, col]), -1, p)
        M_work[row] = (M_work[row] * inv) % p
        P_mat[row] = (P_mat[row] * inv) % p
        for r in range(30):
            if r != row and M_work[r, col] != 0:
                f = M_work[r, col]
                M_work[r] = (M_work[r] - f * M_work[row]) % p
                P_mat[r] = (P_mat[r] - f * P_mat[row]) % p
        piv_cols.append(col)
        row += 1
    assert row == 28
    non_piv = [c for c in range(45) if c not in piv_cols]
    Q_mat = np.zeros((45, 45), dtype=np.int64)
    for idx, c in enumerate(piv_cols):
        Q_mat[c, idx] = 1
    for idx, c in enumerate(non_piv):
        Q_mat[c, 28 + idx] = 1
        for r in range(28):
            Q_mat[piv_cols[r], 28 + idx] = (-M_work[r, c]) % p
    M_sp = [(((P_mat @ M) % p) @ Q_mat) % p for M in (Mx, My, Mz, Mh)]
    M_la = [(((P_mat @ L_lam[j]) % p) @ Q_mat) % p for j in range(1, N)]
    A_sp = [M[:28, :28] for M in M_sp]
    B_sp = [M[:28, 28:] for M in M_sp]
    C_sp = [M[28:, :28] for M in M_sp]
    D_sp = [M[28:, 28:] for M in M_sp]
    A_la = [M[:28, :28] for M in M_la]
    B_la = [M[:28, 28:] for M in M_la]
    C_la = [M[28:, :28] for M in M_la]
    D_la = [M[28:, 28:] for M in M_la]

    mons4 = [(a, b, c, d - a - b - c) for d in range(K_deg) for a in range(d + 1) for b in range(d - a + 1) for c in range(d - a - b + 1)]
    pairs_w = [(m, e) for m in mons4 for e in range(N) if sum(m) + e < W_tot]
    idx_w = {k_: i for i, k_ in enumerate(pairs_w)}
    X_ser, S_ser, B_ser = {}, {}, {}
    for v in range(4):
        m = tuple(1 if j == v else 0 for j in range(4))
        if (m, 0) in idx_w:
            B_ser[(m, 0)] = B_sp[v]
            S_ser[(m, 0)] = D_sp[v].copy()
    for j in range(1, N):
        if ((0, 0, 0, 0), j) in idx_w:
            B_ser[((0, 0, 0, 0), j)] = B_la[j - 1]
            S_ser[((0, 0, 0, 0), j)] = D_la[j - 1].copy()
    for w_t in range(1, W_tot):
        for m, e in pairs_w:
            if sum(m) + e != w_t:
                continue
            xv = B_ser.get((m, e), np.zeros((28, 17), dtype=np.int64)).copy()
            sv = S_ser.get((m, e), np.zeros((2, 17), dtype=np.int64)).copy()
            for v in range(4):
                if m[v] > 0:
                    pm = list(m)
                    pm[v] -= 1
                    px = X_ser.get((tuple(pm), e))
                    if px is not None:
                        xv = (xv - A_sp[v] @ px) % p
                        sv = (sv - C_sp[v] @ px) % p
            for j in range(1, e + 1):
                px = X_ser.get((m, e - j))
                if px is not None:
                    xv = (xv - A_la[j - 1] @ px) % p
                    sv = (sv - C_la[j - 1] @ px) % p
            if np.any(xv):
                X_ser[(m, e)] = xv
            if np.any(sv):
                S_ser[(m, e)] = sv

    n_amb = 2 * len(pairs_w)
    rows_list = []
    for m_mul, e_mul in pairs_w:
        block = {}
        for (m_s, e_s), mat in S_ser.items():
            nm = (m_mul[0] + m_s[0], m_mul[1] + m_s[1], m_mul[2] + m_s[2], m_mul[3] + m_s[3])
            ci = idx_w.get((nm, e_mul + e_s))
            if ci is None:
                continue
            for r in range(2):
                if np.any(mat[r]):
                    block[2 * ci + r] = mat[r]
        if not block:
            continue
        for g in range(17):
            rd = {c: int(v[g]) for c, v in block.items() if v[g]}
            if rd:
                rows_list.append(rd)
    mf = flint.nmod_mat(len(rows_list), n_amb, p)
    for ri, rd in enumerate(rows_list):
        for ci, val in rd.items():
            mf[ri, ci] = val
    K_null, null_dim = mf.nullspace()
    assert null_dim == 25

    active = {pairs_w[ci // 2] for ci in range(n_amb) if any(int(K_null[ci, j]) != 0 for j in range(25))}
    S_keep = set()
    for m, e in active:
        for a0 in range(m[0] + 1):
            for a1 in range(m[1] + 1):
                for a2 in range(m[2] + 1):
                    for a3 in range(m[3] + 1):
                        for ee in range(e + 1):
                            S_keep.add(((a0, a1, a2, a3), ee))
    S_keep_list = sorted(S_keep, key=lambda me: (sum(me[0]) + me[1], me[1], me[0]))

    def eval_series_Qi(expr):
        num, den = sp.fraction(sp.cancel(expr))
        num_p = [sp.expand(c) for c in sp.Poly(sp.expand(num.subs(k, sp.I + lam)), lam).all_coeffs()[::-1]] + [sp.Integer(0)] * N
        den_p = [sp.expand(c) for c in sp.Poly(sp.expand(den.subs(k, sp.I + lam)), lam).all_coeffs()[::-1]] + [sp.Integer(0)] * N
        inv_d0 = sp.simplify(1 / den_p[0])
        res = [sp.Integer(0)] * N
        for n in range(N):
            s = num_p[n]
            for j in range(1, n + 1):
                s = sp.expand(s - den_p[j] * res[n - j])
            res[n] = sp.expand(s * inv_d0)
        return [(sp.re(c), sp.im(c)) for c in res]

    Xs_q, Ys_q, Zs_q, hs_q, Us_q = [eval_series_Qi(e) for e in (X_k, Y_k, Z_k, h_k, U_k)]

    def to_fmpq_mat(M):
        return flint.fmpq_mat([[flint.fmpq(int(M[r, c])) for r in range(45)] for c in range(30)])

    Mx_q, My_q, Mz_q, Mh_q, Me_q, Mc_q = [to_fmpq_mat(m) for m in (Lx, Ly, Lz, Lh, Leps, Lconst_base)]

    def sp_to_fq(q):
        q = sp.Rational(q)
        return flint.fmpq(int(q.p), int(q.q))

    def cmul_scalar(re_im, M):
        return (M * sp_to_fq(re_im[0]), M * sp_to_fq(re_im[1]))

    def cadd(A1, B1):
        return (A1[0] + B1[0], A1[1] + B1[1])

    def csub(A1, B1):
        return (A1[0] - B1[0], A1[1] - B1[1])

    def cmul(A1, B1):
        return (A1[0] * B1[0] - A1[1] * B1[1], A1[0] * B1[1] + A1[1] * B1[0])

    def cslice(A1, r0, r1, c0, c1):
        return (
            flint.fmpq_mat([[A1[0][r, c] for c in range(c0, c1)] for r in range(r0, r1)]),
            flint.fmpq_mat([[A1[1][r, c] for c in range(c0, c1)] for r in range(r0, r1)]),
        )

    L_lam_q = []
    for j in range(N):
        acc = cadd(cmul_scalar(Xs_q[j], Mx_q), cmul_scalar(Ys_q[j], My_q))
        acc = cadd(acc, cmul_scalar(Zs_q[j], Mz_q))
        acc = cadd(acc, cmul_scalar(hs_q[j], Mh_q))
        acc = cadd(acc, cmul_scalar(Us_q[j], Me_q))
        if j == 0:
            acc = (acc[0] + Mc_q, acc[1])
        L_lam_q.append(acc)

    _, piv_rows_28 = p977.echelon(np.array([[int(L_lam[0][r, c]) for c in piv_cols] for r in range(30)], dtype=float).T, p)
    row_ord = list(piv_rows_28) + [r for r in range(30) if r not in piv_rows_28]
    col_ord = list(piv_cols) + non_piv

    def perm_cmat(C):
        return (
            flint.fmpq_mat([[C[0][r, c] for c in col_ord] for r in row_ord]),
            flint.fmpq_mat([[C[1][r, c] for c in col_ord] for r in row_ord]),
        )

    M0_p = perm_cmat(L_lam_q[0])
    M0_11 = cslice(M0_p, 0, 28, 0, 28)
    M0_12 = cslice(M0_p, 0, 28, 28, 45)
    M0_21 = cslice(M0_p, 28, 30, 0, 28)
    M0_22 = cslice(M0_p, 28, 30, 28, 45)
    R28 = flint.fmpq_mat(56, 56)
    for r in range(28):
        for c in range(28):
            a, b = M0_11[0][r, c], M0_11[1][r, c]
            R28[r, c] = a
            R28[r, 28 + c] = -b
            R28[28 + r, c] = b
            R28[28 + r, 28 + c] = a
    R28inv = R28.inv()
    M0_11_inv = (
        flint.fmpq_mat([[R28inv[r, c] for c in range(28)] for r in range(28)]),
        flint.fmpq_mat([[R28inv[28 + r, c] for c in range(28)] for r in range(28)]),
    )
    schur0 = csub(M0_22, cmul(M0_21, cmul(M0_11_inv, M0_12)))
    assert all(schur0[0][r, c] == 0 and schur0[1][r, c] == 0 for r in range(2) for c in range(17))
    U_bot = cmul((M0_21[0] * flint.fmpq(-1), M0_21[1] * flint.fmpq(-1)), M0_11_inv)
    V_right = cmul((M0_11_inv[0] * flint.fmpq(-1), M0_11_inv[1] * flint.fmpq(-1)), M0_12)

    def apply_PQ(M_raw):
        Mp = perm_cmat(M_raw)
        m11, m12 = cslice(Mp, 0, 28, 0, 28), cslice(Mp, 0, 28, 28, 45)
        m21, m22 = cslice(Mp, 28, 30, 0, 28), cslice(Mp, 28, 30, 28, 45)
        p11, p12 = cmul(M0_11_inv, m11), cmul(M0_11_inv, m12)
        p21, p22 = cadd(cmul(U_bot, m11), m21), cadd(cmul(U_bot, m12), m22)
        return p11, cadd(cmul(p11, V_right), p12), p21, cadd(cmul(p21, V_right), p22)

    Z0_q = flint.fmpq_mat(30, 45)
    A_sp_q, B_sp_q, C_sp_q, D_sp_q = [], [], [], []
    for M in (Mx_q, My_q, Mz_q, Mh_q):
        a_, b_, c_, d_ = apply_PQ((M, Z0_q))
        A_sp_q.append(a_)
        B_sp_q.append(b_)
        C_sp_q.append(c_)
        D_sp_q.append(d_)
    A_la_q, B_la_q, C_la_q, D_la_q = [], [], [], []
    for j in range(1, N):
        a_, b_, c_, d_ = apply_PQ(L_lam_q[j])
        A_la_q.append(a_)
        B_la_q.append(b_)
        C_la_q.append(c_)
        D_la_q.append(d_)

    idx_keep = {me: i for i, me in enumerate(S_keep_list)}
    X_ser_q, S_ser_q, B_ser_q = {}, {}, {}
    for v in range(4):
        m = tuple(1 if j == v else 0 for j in range(4))
        if (m, 0) in idx_keep:
            B_ser_q[(m, 0)] = B_sp_q[v]
            S_ser_q[(m, 0)] = D_sp_q[v]
    for j in range(1, N):
        if ((0, 0, 0, 0), j) in idx_keep:
            B_ser_q[((0, 0, 0, 0), j)] = B_la_q[j - 1]
            S_ser_q[((0, 0, 0, 0), j)] = D_la_q[j - 1]
    Z28_17 = (flint.fmpq_mat(28, 17), flint.fmpq_mat(28, 17))
    Z2_17 = (flint.fmpq_mat(2, 17), flint.fmpq_mat(2, 17))
    for m, e in S_keep_list:
        if sum(m) + e == 0:
            continue
        xv = B_ser_q.get((m, e), Z28_17)
        sv = S_ser_q.get((m, e), Z2_17)
        for v in range(4):
            if m[v] > 0:
                pm = list(m)
                pm[v] -= 1
                px = X_ser_q.get((tuple(pm), e))
                if px is not None:
                    xv = csub(xv, cmul(A_sp_q[v], px))
                    sv = csub(sv, cmul(C_sp_q[v], px))
        for j in range(1, e + 1):
            px = X_ser_q.get((m, e - j))
            if px is not None:
                xv = csub(xv, cmul(A_la_q[j - 1], px))
                sv = csub(sv, cmul(C_la_q[j - 1], px))
        X_ser_q[(m, e)] = xv
        S_ser_q[(m, e)] = sv

    n_keep = 2 * len(S_keep_list)
    rows_q = []
    for m_mul, e_mul in S_keep_list:
        block_q = {}
        for (m_s, e_s), (sre, sim) in S_ser_q.items():
            nm = (m_mul[0] + m_s[0], m_mul[1] + m_s[1], m_mul[2] + m_s[2], m_mul[3] + m_s[3])
            ci = idx_keep.get((nm, e_mul + e_s))
            if ci is None:
                continue
            for r in range(2):
                block_q[2 * ci + r] = (sre, sim, r)
        if not block_q:
            continue
        for g in range(17):
            rd = {col: (sre[r, g], sim[r, g]) for col, (sre, sim, r) in block_q.items() if sre[r, g] != 0 or sim[r, g] != 0}
            if rd:
                rows_q.append(rd)

    def qi_mod(pair):
        return ((int(pair[0].p) * pow(int(pair[0].q), -1, p)) + i_mod * (int(pair[1].p) * pow(int(pair[1].q), -1, p))) % p

    mat_p = flint.nmod_mat(len(rows_q), n_keep, p)
    for ri, rd in enumerate(rows_q):
        for ci, val in rd.items():
            mat_p[ri, ci] = qi_mod(val)
    rref_c, rk_keep = mat_p.rref()
    assert n_keep - rk_keep == 25
    piv_c = [next(c for c in range(n_keep) if int(rref_c[r, c]) != 0) for r in range(rk_keep)]
    free_c = [c for c in range(n_keep) if c not in set(piv_c)]
    mat_pT = flint.nmod_mat(rk_keep, len(rows_q), p)
    for ri, rd in enumerate(rows_q):
        for idx_c, c in enumerate(piv_c):
            val = rd.get(c)
            if val is not None:
                mat_pT[idx_c, ri] = qi_mod(val)
    rref_r, rk_r = mat_pT.rref()
    assert rk_r == rk_keep
    piv_r = [next(c for c in range(len(rows_q)) if int(rref_r[r, c]) != 0) for r in range(rk_keep)]

    R_piv = flint.fmpq_mat(2 * rk_keep, 2 * rk_keep)
    RHS = flint.fmpq_mat(2 * rk_keep, 25)
    piv_c_map = {c: i for i, c in enumerate(piv_c)}
    free_c_map = {c: i for i, c in enumerate(free_c)}
    for i, ri in enumerate(piv_r):
        for col, (vr, vi) in rows_q[ri].items():
            jc = piv_c_map.get(col)
            if jc is not None:
                R_piv[i, jc] = vr
                R_piv[i, rk_keep + jc] = -vi
                R_piv[rk_keep + i, jc] = vi
                R_piv[rk_keep + i, rk_keep + jc] = vr
            else:
                jf = free_c_map[col]
                RHS[i, jf] = -vr
                RHS[rk_keep + i, jf] = -vi
    SOL = R_piv.solve(RHS)
    K_re = [[flint.fmpq(0)] * 25 for _ in range(n_keep)]
    K_im = [[flint.fmpq(0)] * 25 for _ in range(n_keep)]
    for j, fc in enumerate(free_c):
        K_re[fc][j] = flint.fmpq(1)
    for i, pc in enumerate(piv_c):
        for j in range(25):
            K_re[pc][j] = SOL[i, j]
            K_im[pc][j] = SOL[rk_keep + i, j]
    for ri, rd in enumerate(rows_q):
        for j in range(25):
            acc_r, acc_i = flint.fmpq(0), flint.fmpq(0)
            for col, (vr, vi) in rd.items():
                kr, ki = K_re[col][j], K_im[col][j]
                if kr != 0 or ki != 0:
                    acc_r += vr * kr - vi * ki
                    acc_i += vr * ki + vi * kr
            assert acc_r == 0 and acc_i == 0
    return {
        "order_ideal_mons": len(S_keep_list),
        "complex_cols": n_keep,
        "verified_rows": len(rows_q),
        "exact_Qi_dual_nullity": 25,
        "exact_Qi_torsion_lower_bound": 15,
        "elapsed_sec": round(time.monotonic() - t0, 2),
    }


def verify_key_fibers() -> Dict[str, Any]:
    """Verify exact fiber dimensions and affine ranks at key locus points."""
    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")

    # 1. Boundary W = w - 2h = 0 at (1, 3) mod 10007 -> dim 35, affine 5
    sec_b = p977.section(10007, basepoint=(1, 3), boundary=True)
    assert sec_b["commutative_dual_dimensions"][-1] == 35
    assert sec_b["affine_ranks"][-1] == 5

    # 2. Accidental minor root x + 5719 -> (4288, 2864) mod 10007 -> dim 35, affine 5
    sec_acc = p977.section(10007, basepoint=(4288, 2864))
    assert sec_acc["commutative_dual_dimensions"][-1] == 35
    assert sec_acc["affine_ranks"][-1] == 5

    # 3. C_iso smooth root on zero-degree-drop line L2: V = 3U + 3106 -> (7276, 4920) mod 10007 -> dim 70, affine 5!
    sec_iso = p977.section(10007, basepoint=(7276, 4920))
    assert sec_iso["commutative_dual_dimensions"][-1] == 70
    assert sec_iso["affine_ranks"][-1] == 5

    # 4. T_{+-i} smooth point (3501, 0) mod 10009 -> dim 38, affine 8 (5 points: P1, P2, T1, T2, T_{+-i}^4)
    sec_tpmi = p977.section(10009, basepoint=(3501, 0))
    assert sec_tpmi["commutative_dual_dimensions"][-1] == 38
    assert sec_tpmi["affine_ranks"][-1] == 8
    cp = sec_tpmi["trace_charpoly_mod_p"]
    _, facs = flint.nmod_poly([int(c) % 10009 for c in reversed(cp)], 10009).factor()
    mults = sorted((f.degree(), e) for f, e in facs)
    assert mults == [(1, 1), (1, 1), (1, 1), (1, 1), (1, 4), (1, 30)]

    return {
        "boundary_W0_dim_affine": (35, 5),
        "accidental_4288_dim_affine": (35, 5),
        "c_iso_7276_dim_affine": (70, 5),
        "t_pmi_3501_dim_affine": (38, 8),
        "t_pmi_charpoly_pattern": mults,
    }


def verify_fiber_lifting_joint_eigenspaces() -> Dict[str, Any]:
    """Verify unique joint eigenspaces on the mult>1 generalized eigenspaces of X_3
    at T_{+-i} cap L1 and T_emb cap L1 (proving no hidden 21st affine point lifts over either curve)."""
    import itertools

    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")
    p954 = p977.prior

    def _inspect(p: int, basepoint: Tuple[int, int], expected_dim: int, expected_mult: int) -> Dict[str, Any]:
        affine, *top = p977.slice_coefficients()
        const = top[-1].copy()
        for value, direction in zip(basepoint, p954.trace_pencil()[2][-2:], strict=True):
            v = sp.Rational(value)
            scale = int(v.p) * pow(int(v.q), -1, p) % p
            const += scale * np.array(direction, float)
        directions = [*top[:3], affine + 2 * top[-1]]
        powers = [(0, 0, 0, 0)]
        reps = {powers[0]: np.eye(30)}
        basis = [(powers[0], j) for j in range(30)]
        for d in range(1, 7):
            dest = p954.homogeneous_powers(4, d)
            index = {tuple(v): i for i, v in enumerate(dest)}
            n = 30 * len(dest)
            rel = np.zeros((45 * len(powers), n + len(basis)))
            for i, v in enumerate(powers):
                sl = slice(45 * i, 45 * (i + 1))
                for k, A in enumerate(directions):
                    off = 30 * index[p977.plus(v, k)]
                    rel[sl, off : off + 30] = A
                rel[sl, n:] = const @ reps[v]
            R, piv = p977.echelon(rel, p, n)
            free = np.setdiff1d(np.arange(n), piv)
            old = len(basis)
            basis.extend((tuple(dest[j // 30]), int(j % 30)) for j in free)
            table = np.zeros((n, len(basis)))
            table[piv, :old] = -R[:, n:]
            table[piv, old:] = -R[:, free]
            table[free, old:] = np.eye(len(free))
            for v, rep in list(reps.items()):
                reps[v] = np.pad(rep, ((0, 0), (0, len(free))))
            for i, v in enumerate(dest):
                reps[tuple(v)] = table[30 * i : 30 * (i + 1)] % p
            powers = list(map(tuple, dest))
        X = [np.stack([reps[p977.plus(v, k)][j] for v, j in basis]) for k in range(4)]
        K = np.eye(len(basis))
        for a, b in itertools.combinations(X, 2):
            K = K @ p977.kernel(((a @ b - b @ a) % p @ K) % p, p) % p
        while K.shape[1]:
            _, pivot_rows = p977.echelon(K.T, p)
            inv = p977.echelon(
                np.column_stack([K[pivot_rows], np.eye(len(pivot_rows))]), p, len(pivot_rows)
            )[0][:, len(pivot_rows) :]
            K = K @ inv % p
            images = [a @ K % p for a in X]
            errors = np.vstack([(v - K @ v[pivot_rows]) % p for v in images])
            H = p977.kernel(errors, p)
            if H.shape[1] == K.shape[1]:
                break
            K = K @ H % p
        Ms = [im[pivot_rows].astype(np.int64) % p for im in images]
        dim = Ms[0].shape[0]
        assert dim == expected_dim
        M3_f = flint.nmod_mat([[int(Ms[3][r, c]) for c in range(dim)] for r in range(dim)], p)
        facs = M3_f.charpoly().factor()[1]
        mult_roots = [((-int(f[0])) % p, e) for f, e in facs if f.degree() == 1 and e > 1 and int(f[0]) != 0]
        assert len(mult_roots) == 1 and mult_roots[0][1] == expected_mult
        lam3, e = mult_roots[0]
        A3 = (Ms[3] - lam3 * np.eye(dim, dtype=np.int64)) % p
        P3 = np.eye(dim, dtype=np.int64)
        for _ in range(e):
            P3 = (P3 @ A3) % p
        B_gen, null_dim = flint.nmod_mat([[int(P3[r, c]) for c in range(dim)] for r in range(dim)], p).nullspace()
        assert null_dim == expected_mult
        B_np = np.array([[int(B_gen[r, c]) for c in range(null_dim)] for r in range(dim)], dtype=np.int64)
        _, piv_r = p977.echelon(B_np.T, p)
        B_sub_inv = flint.nmod_mat([[int(B_np[r, c]) for c in range(null_dim)] for r in piv_r], p).inv()
        stack_rows = []
        for k_op in range(4):
            MB = (Ms[k_op] @ B_np) % p
            Rk = B_sub_inv * flint.nmod_mat([[int(MB[r, c]) for c in range(null_dim)] for r in piv_r], p)
            fk = Rk.charpoly().factor()[1]
            # Every coordinate operator has a SINGLE linear eigenvalue (x - l_k)^e -> UNIQUE point!
            assert len(fk) == 1 and fk[0][0].degree() == 1 and fk[0][1] == expected_mult
            lk = (-int(fk[0][0][0])) % p
            for r in range(null_dim):
                stack_rows.append([(int(Rk[r, c]) - (lk if r == c else 0)) % p for c in range(null_dim)])
        joint_dim = null_dim - flint.nmod_mat(stack_rows, p).rank()
        assert joint_dim == 2  # dim ker L(q0) == 2 at the unique colliding point!
        return {"p": p, "basepoint": list(basepoint), "dim": dim, "mult": e, "unique_point": True, "joint_eigenspace_dim": joint_dim}

    return {
        "T_pmi_on_L1": _inspect(10009, (722, 2173), expected_dim=38, expected_mult=4),
        "T_emb_on_L1": _inspect(10037, (6405, 9185), expected_dim=36, expected_mult=2),
    }


def _build_L_gnull_basis() -> List[np.ndarray]:
    """Build exact integer 45x30 matrices of L(C_m) in the G_null = [[0,1,0],[1,0,0],[0,0,-1]] frame."""
    ms3 = _MULTISETS
    ms3_idx = _MS_IDX
    ms4 = [
        (a, b, c, d)
        for a in range(3)
        for b in range(a, 3)
        for c in range(b, 3)
        for d in range(c, 3)
    ]
    ms4_idx = {m: i for i, m in enumerate(ms4)}

    def g_raise(idx: int) -> Tuple[int, int]:
        return (1, 1) if idx == 0 else ((0, 1) if idx == 1 else (2, -1))

    h0, h1, h2 = sp.symbols("h0 h1 h2")
    hs = [h0, h1, h2]

    def sym_eval_3(c10, u, v, w):
        acc = 0
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    val = c10[ms3_idx[tuple(sorted((i, j, k)))]]
                    if val != 0:
                        acc += val * u[i] * v[j] * w[k]
        return acc

    def K_vec(c10, u, v):
        out = [0, 0, 0]
        for a in range(3):
            b, sgn = g_raise(a)
            eb = [1 if i == b else 0 for i in range(3)]
            out[a] = sgn * sym_eval_3(c10, eb, u, v)
        return out

    def J_vec(j30, w_vec, u, v):
        out = [0, 0, 0]
        for m in range(3):
            if w_vec[m] == 0:
                continue
            km = K_vec(j30[10 * m : 10 * m + 10], u, v)
            for a in range(3):
                out[a] += w_vec[m] * km[a]
        return out

    ops_gnull: List[np.ndarray] = []
    for cm in range(10):
        c10 = [1 if i == cm else 0 for i in range(10)]
        A = K_vec(c10, hs, hs)
        mat = np.zeros((45, 30), dtype=np.int64)
        for col in range(30):
            j30 = [1 if i == col else 0 for i in range(30)]
            B = J_vec(j30, hs, hs, hs)
            t1 = K_vec(c10, hs, B)
            t2 = J_vec(j30, A, hs, hs)
            t3 = J_vec(j30, hs, hs, A)
            for out_a in range(3):
                out_b, sgn = g_raise(out_a)
                poly = sp.Poly(sp.expand(sgn * (2 * t1[out_a] + 5 * t2[out_a] - 4 * t3[out_a])), h0, h1, h2)
                for (e0, e1, e2), coef in poly.terms():
                    if e0 + e1 + e2 != 4:
                        continue
                    tup = (0,) * e0 + (1,) * e1 + (2,) * e2
                    mat[15 * out_b + ms4_idx[tup], col] = int(coef)
        ops_gnull.append(mat)
    return ops_gnull


def verify_five_curve_H_sneaky_exclusions() -> Dict[str, Any]:
    """Exact characteristic-zero exclusion of any distinct sneaky bivariate curve H_sneaky(U, V)
    meeting L1 exclusively at roots of Q1, Q2, T_emb, T_{+-i}, or C_iso (zero Singular dependency).

    Certifies:
      1. Exact Q[U] irreducibility and all 10 pairwise coprimalities of the 5 L1 eliminants.
      2. Smooth multiplicity-1 fiber saturation on Q1 cap L1 and Q2 cap L1 (dim 36, affine 6).
      3. Exact Q normal-space exclusion at T_emb(3/4): rank 5/5 normal gradient, rank 14/14
         across ALL 14 quadratic monomials of lambda*S_1(v_0) + sum_{i=2}^5 w_i*S_1(v_i)
         (excluding lambda^2, which vanishes identically since rank S_1(v_0) = 1), closing all
         three Puiseux regimes (m < d_w, m = d_w, m > d_w) simultaneously; plus exact Q 18/20
         rank in full Z_7 (adding C_012) showing the unique 2D quadratic nullspace is R_theta.P_1.
      4. Exact Q(i) local right-inverse polynomial certificates at C_{+i} = (0,0,1,i,-1,-i) on T_{+-i}
         in the 5-variable local slice delta = (dk, dt, du, w1, w2) (fixing p = 1):
         - Regime A (val(dk) >= mu = min(val(dt)/3, val(du)/6, val(w1)/2, val(w2)/2)):
           4 exact Z[i][delta] polynomial identities L(C_{+i}+delta)^T P_j(delta) = D_j v_j^{e_j} I_30 - R_j(delta)
           with (e_dt, e_du, e_w1, e_w2) = (4, 2, 6, 6) at weight (1,3,6,2,2), W = 12 (every term in R_j has wt >= 13);
         - Regime B (val(dk) < mu):
           4 exact Z[i][delta] polynomial identities L(C_{+i}+delta)^T P~_j(delta) = D~_j dk^{a_j} v_j I_30 - R~_j(delta)
           with (a_dt, a_du, a_w1, a_w2) = (2, 2, 3, 3) (zero pure-dk, zero dk^{<=a_i} v_i, zero dk^0 w_i w_j in R~_j).
         Verified identically monomial-by-monomial in Z[i][dk, dt, du, w1, w2] (zero modular/truncation trust).
      5. Exact Q 5-identity formal-germ non-attachment theorem at C_mon = e_{112} on C_iso:
         (a) x_1^4 I_30 = L_harm^T P_1, x_3^3 I_30 = L_harm^T P_3, (x_0(x_2 - x_0^2))^2 I_30 = L_harm^T P_02;
         (b) h^5 (I_30 - Q_0) = L_top^T P_0 with strictly jet-weight-nilpotent Q_0 (det(I_30 - Q_0) == 1);
         (c) exact Z polynomial syzygies L_harm^T A(x) == 0 (W <= 11) with rank_Q([L_harm(p_j)^T | T_+^T A(p_j)]) == 30/30
             at both Harm_gram p_1 = (0,0,1,0) and Harm_bin p_2 = (1,0,1,0).
         Combined with diagonal SO(3,C)-torus rescaling s -> infinity, this forbids any formal affine curve
         germ (h != 0) with bounded trace direction (n . v_tr != 0) from touching C_iso.
    """
    t0 = time.monotonic()
    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")
    p954 = p977.prior
    A, B, ds, *_ = p954.trace_pencil()

    # 1. Exact Q[U] irreducibility and pairwise coprimality of all 5 L1 eliminants
    k, X, Y, Z, h, U, ch = sp.symbols("k X Y Z h U ch")
    dirs = sp.Matrix(p977.DIRECTIONS).T
    aff2 = sp.Matrix(p977.OFFSET) + 2 * dirs[:, 3]
    lhs = X * dirs[:, 0] + Y * dirs[:, 1] + Z * dirs[:, 2] + h * aff2 + dirs[:, 3] + sp.Matrix([0, 0, 0, 0, U, 3 * U + 7])

    def _elim_Q(q_rhs):
        sol5 = sp.solve(list((lhs - q_rhs)[:5]), [X, Y, Z, h, U])
        eq_k = sp.Poly(sp.factor(sp.numer(sp.together((lhs - q_rhs)[5].subs(sol5)))), k)
        while eq_k.rem(sp.Poly(k**2 + 1, k)) == 0:
            eq_k = eq_k.quo(sp.Poly(k**2 + 1, k))
        nk, dk = sp.fraction(sp.cancel(sol5[U]))
        res = sp.Poly(sp.primitive(sp.resultant(eq_k.as_expr(), nk - U * dk, k))[1], U)
        return flint.fmpz_poly([int(c) for c in res.all_coeffs()[::-1]])

    f_Q1 = _elim_Q(h * sp.Matrix([(2 * k**2 + 1) / (2 * (k**2 + 1) ** 2), 1 / (2 * (k**2 + 1) ** 2), 0, -k / (k**2 + 1), 0, k / (k**2 + 1) ** 2]))
    f_Q2 = _elim_Q(h * sp.Matrix([(2 * k**2 + 1) / (2 * (k**2 + 1) ** 2), -1 / (2 * (k**2 + 1) ** 2), k / (k**2 + 1) ** 2, 0, -k / (k**2 + 1), 0]))
    sol_T = sp.solve(list(lhs - sp.Matrix([0, 0, ch, ch * k, ch * k**2, ch * k**3])), [X, Y, Z, h, U, ch])
    c_k = sp.cancel(sol_T[ch] / sol_T[h])
    eq_Temb_k = sp.numer(sp.together(4 * c_k**2 * (1 + k**2) ** 3 - 1))
    nT, dT = sp.fraction(sp.cancel(sol_T[U]))
    f_Temb = flint.fmpz_poly([int(c) for c in sp.Poly(sp.primitive(sp.resultant(eq_Temb_k, nT - U * dT, k))[1], U).all_coeffs()[::-1]])
    f_Tpmi = flint.fmpz_poly([int(c) for c in sp.Poly(sp.primitive(sp.resultant(k**2 + 1, nT - U * dT, k))[1], U).all_coeffs()[::-1]])
    f_Ciso = flint.fmpz_poly(C_ISO_L1_Z_COEFFS_LOW_TO_HIGH)

    polys = [("Q1", f_Q1), ("Q2", f_Q2), ("T_emb", f_Temb), ("T_pmi", f_Tpmi), ("C_iso", f_Ciso)]
    for name, fp in polys:
        _, facs = fp.factor()
        assert len(facs) == 1 and facs[0][1] == 1, f"{name} reducible"
    for i in range(5):
        for j in range(i + 1, 5):
            assert polys[i][1].gcd(polys[j][1]).degree() == 0

    # 2. Q1 and Q2 smooth multiplicity-1 roots on L1 mod 10007
    sec_q1 = p977.section(10007, basepoint=(357, 1078))
    sec_q2 = p977.section(10007, basepoint=(3960, 1880))
    assert sec_q1["commutative_dual_dimensions"][-1] == 36 and sec_q1["affine_ranks"][-1] == 6
    assert sec_q2["commutative_dual_dimensions"][-1] == 36 and sec_q2["affine_ranks"][-1] == 6

    # 3. Exact Q normal exclusion at T_emb(3/4) = (0, 0, 32/125, 24/125, 18/125, 27/250)
    def _eval_L_Q(vec6):
        M = B + vec6[0] * A
        for i in range(5):
            M = M + vec6[i + 1] * ds[i]
        return flint.fmpq_mat(
            [[flint.fmpq(int(sp.Rational(M[r, c]).p), int(sp.Rational(M[r, c]).q)) for r in range(45)] for c in range(30)]
        )

    c0 = [sp.Rational(0), sp.Rational(0), sp.Rational(32, 125), sp.Rational(24, 125), sp.Rational(18, 125), sp.Rational(27, 250)]
    L0_T = _eval_L_Q(c0)
    R0, rk0 = L0_T.rref()
    assert rk0 == 28
    piv_c = [next(c for c in range(45) if R0[r, c] != 0) for r in range(28)]
    RT, rkT = flint.fmpq_mat([[L0_T[r, c] for r in range(30)] for c in piv_c]).rref()
    assert rkT == 28
    piv_r = [next(c for c in range(30) if RT[r, c] != 0) for r in range(28)]
    non_c = [c for c in range(45) if c not in piv_c]
    non_r = [r for r in range(30) if r not in piv_r]
    A0_inv = flint.fmpq_mat([[L0_T[r, c] for c in piv_c] for r in piv_r]).inv()
    U_bot = (flint.fmpq_mat([[L0_T[r, c] for c in piv_c] for r in non_r]) * flint.fmpq(-1)) * A0_inv
    V_right = (A0_inv * flint.fmpq(-1)) * flint.fmpq_mat([[L0_T[r, c] for c in non_c] for r in piv_r])

    dirs_emb = [
        [0, 0, 1, sp.Rational(3, 4), sp.Rational(9, 16), sp.Rational(27, 64)],
        [0, 0, 0, sp.Rational(32, 125), sp.Rational(48, 125), sp.Rational(54, 125)],
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1],
    ]
    S1_emb = []
    for v in dirs_emb:
        Mv = v[0] * A
        for i in range(5):
            Mv = Mv + v[i + 1] * ds[i]
        Mq = flint.fmpq_mat(
            [[flint.fmpq(int(sp.Rational(Mv[r, c]).p), int(sp.Rational(Mv[r, c]).q)) for r in range(45)] for c in range(30)]
        )
        m11 = flint.fmpq_mat([[Mq[r, c] for c in piv_c] for r in piv_r])
        m12 = flint.fmpq_mat([[Mq[r, c] for c in non_c] for r in piv_r])
        m21 = flint.fmpq_mat([[Mq[r, c] for c in piv_c] for r in non_r])
        m22 = flint.fmpq_mat([[Mq[r, c] for c in non_c] for r in non_r])
        S1_emb.append((U_bot * m11 + m21) * V_right + (U_bot * m12 + m22))

    T_mat = flint.fmpq_mat(2, 34)
    for r in range(2):
        for c in range(17):
            T_mat[r, c] = S1_emb[0][r, c]
            T_mat[r, 17 + c] = S1_emb[1][r, c]
    assert T_mat.rank() == 1
    c_nz = next(c for c in range(34) if T_mat[0, c] != 0 or T_mat[1, c] != 0)
    a_k, b_k = -T_mat[1, c_nz], T_mat[0, c_nz]
    assert all(a_k * T_mat[0, c] + b_k * T_mat[1, c] == 0 for c in range(34))
    u0 = [S1_emb[0][0, c] for c in range(17)]
    if all(x == 0 for x in u0):
        u0 = [S1_emb[0][1, c] for c in range(17)]
    M5 = flint.fmpq_mat(5, 17)
    for c in range(17):
        M5[0, c] = u0[c]
    for ni in range(4):
        for c in range(17):
            M5[1 + ni, c] = a_k * S1_emb[2 + ni][0, c] + b_k * S1_emb[2 + ni][1, c]
    assert M5.rank() == 5

    m2_4 = [(a, b, c, 2 - a - b - c) for a in range(3) for b in range(3 - a) for c in range(3 - a - b)]
    m2_idx = {m: i for i, m in enumerate(m2_4)}
    minor_rows = []
    for c1 in range(17):
        for c2 in range(c1 + 1, 17):
            row = [flint.fmpq(0)] * 10
            for i1 in range(4):
                for i2 in range(4):
                    val = S1_emb[2 + i1][0, c1] * S1_emb[2 + i2][1, c2] - S1_emb[2 + i1][1, c1] * S1_emb[2 + i2][0, c2]
                    if val != 0:
                        m = [0, 0, 0, 0]
                        m[i1] += 1
                        m[i2] += 1
                        row[m2_idx[tuple(m)]] += val
            if any(x != 0 for x in row):
                minor_rows.append(row)
    assert flint.fmpq_mat(minor_rows).rank() == 10

    # 3b. Full 14/14 rank across ALL 14 quadratic monomials of lambda*S_1(v_0) + sum_{i=2}^5 w_i*S_1(v_i)
    #     (excluding lambda^2, whose 2x2 minors vanish identically because rank S_1(v_0) == 1),
    #     closing all three Puiseux regimes (m < d_w, m = d_w, m > d_w) simultaneously over exact Q!
    assert S1_emb[0].rank() == 1
    S5_emb = [S1_emb[0], S1_emb[2], S1_emb[3], S1_emb[4], S1_emb[5]]
    m2_5 = [
        (a, b, c, d, 2 - a - b - c - d)
        for a in range(3)
        for b in range(3 - a)
        for c in range(3 - a - b)
        for d in range(3 - a - b - c)
        if a != 2
    ]
    assert len(m2_5) == 14
    m2_5_idx = {m: i for i, m in enumerate(m2_5)}
    minor14_rows = []
    for c1 in range(17):
        for c2 in range(c1 + 1, 17):
            row = [flint.fmpq(0)] * 14
            for i1 in range(5):
                for i2 in range(5):
                    if i1 == 0 and i2 == 0:
                        continue
                    val = S5_emb[i1][0, c1] * S5_emb[i2][1, c2] - S5_emb[i1][1, c1] * S5_emb[i2][0, c2]
                    if val != 0:
                        m = [0, 0, 0, 0, 0]
                        m[i1] += 1
                        m[i2] += 1
                        row[m2_5_idx[tuple(m)]] += val
            if any(x != 0 for x in row):
                minor14_rows.append(row)
    assert flint.fmpq_mat(minor14_rows).rank() == 14

    # 3c. Full Z_7 check (adding C_012): rank 18/20 over exact Q, leaving only the 2D rotated-plane R_theta.P_1 nullspace
    L_012_emb = p954.old.previous.obstruction(3, [0, 0, 0, 0, 1, 0, 0, 0, 0, 0])
    Mq_012 = flint.fmpq_mat(
        [[flint.fmpq(int(sp.Rational(L_012_emb[r, c]).p), int(sp.Rational(L_012_emb[r, c]).q)) for r in range(45)] for c in range(30)]
    )
    S1_012 = (
        U_bot * flint.fmpq_mat([[Mq_012[r, c] for c in piv_c] for r in piv_r])
        + flint.fmpq_mat([[Mq_012[r, c] for c in piv_c] for r in non_r])
    ) * V_right + (
        U_bot * flint.fmpq_mat([[Mq_012[r, c] for c in non_c] for r in piv_r])
        + flint.fmpq_mat([[Mq_012[r, c] for c in non_c] for r in non_r])
    )
    S6_emb = S5_emb + [S1_012]
    m2_6 = [(i, j) for i in range(6) for j in range(i, 6) if not (i == 0 and j == 0)]
    m2_6_idx = {m: idx for idx, m in enumerate(m2_6)}
    minor20_rows = []
    for c1 in range(17):
        for c2 in range(c1 + 1, 17):
            row = [flint.fmpq(0)] * 20
            for i1 in range(6):
                for i2 in range(6):
                    if i1 == 0 and i2 == 0:
                        continue
                    val = S6_emb[i1][0, c1] * S6_emb[i2][1, c2] - S6_emb[i1][1, c1] * S6_emb[i2][0, c2]
                    if val != 0:
                        row[m2_6_idx[(min(i1, i2), max(i1, i2))]] += val
            if any(x != 0 for x in row):
                minor20_rows.append(row)
    assert flint.fmpq_mat(minor20_rows).rank() == 18

    # 4. Exact Q(i) local right-inverse polynomial certificates at C_{+i} = (0, 0, 1, i, -1, -i) on T_{+-i}
    #    in the 5-variable local slice delta = (dk, dt, du, w1, w2) (fixing p = 1):
    #      t = dt, u = du, p = 1, q = i + dk, r = (i + dk)^2 + w1, s = (i + dk)^3 + w2.
    def _to_int30x45(M):
        return np.array([[int(M[r, c]) for r in range(45)] for c in range(30)], dtype=np.int64)

    Ai_ci, Bi_ci = _to_int30x45(A), _to_int30x45(B)
    dsi_ci = [_to_int30x45(m) for m in ds]
    Z_ci = np.zeros((30, 45), dtype=np.int64)
    L_Qi_ci = {
        (0, 0, 0, 0, 0): (Bi_ci + dsi_ci[1] - dsi_ci[3], dsi_ci[2] - dsi_ci[4]),
        (1, 0, 0, 0, 0): (dsi_ci[2] - 3 * dsi_ci[4], 2 * dsi_ci[3]),
        (2, 0, 0, 0, 0): (dsi_ci[3], 3 * dsi_ci[4]),
        (3, 0, 0, 0, 0): (dsi_ci[4], Z_ci),
        (0, 1, 0, 0, 0): (Ai_ci, Z_ci),
        (0, 0, 1, 0, 0): (dsi_ci[0], Z_ci),
        (0, 0, 0, 1, 0): (dsi_ci[3], Z_ci),
        (0, 0, 0, 0, 1): (dsi_ci[4], Z_ci),
    }
    p_ci = 1000000009
    imod_ci = next(pow(g, (p_ci - 1) // 4, p_ci) for g in range(2, 100) if (pow(g, (p_ci - 1) // 2, p_ci) + 1) % p_ci == 0)

    def _fq_from_arr(arr):
        return flint.fmpq_mat([[flint.fmpq(int(arr[r, c])) for c in range(arr.shape[1])] for r in range(arr.shape[0])])

    def _qi_mat(M_re, M_im):
        nr, nc = M_re.nrows(), M_re.ncols()
        out = flint.fmpq_mat(2 * nr, 2 * nc)
        for r in range(nr):
            for c in range(nc):
                a, b = M_re[r, c], M_im[r, c]
                if a != 0:
                    out[r, c] = a
                    out[nr + r, nc + c] = a
                if b != 0:
                    out[r, nc + c] = -b
                    out[nr + r, c] = b
        return out

    def _cslice(M, rows, cols):
        return (
            flint.fmpq_mat([[M[0][r, c] for c in cols] for r in rows]),
            flint.fmpq_mat([[M[1][r, c] for c in cols] for r in rows]),
        )

    def _cmul(X1, Y1):
        return (X1[0] * Y1[0] - X1[1] * Y1[1], X1[0] * Y1[1] + X1[1] * Y1[0])

    def _cadd(X1, Y1):
        return (X1[0] + Y1[0], X1[1] + Y1[1])

    def _csub(X1, Y1):
        return (X1[0] - Y1[0], X1[1] - Y1[1])

    def _cneg(X1):
        return (X1[0] * flint.fmpq(-1), X1[1] * flint.fmpq(-1))

    L0_ci_q = (_fq_from_arr(L_Qi_ci[(0, 0, 0, 0, 0)][0]), _fq_from_arr(L_Qi_ci[(0, 0, 0, 0, 0)][1]))
    assert _qi_mat(L0_ci_q[0], L0_ci_q[1]).rank() == 56

    L0_ci_p = flint.nmod_mat(
        [[(int(L_Qi_ci[(0, 0, 0, 0, 0)][0][r, c]) + imod_ci * int(L_Qi_ci[(0, 0, 0, 0, 0)][1][r, c])) % p_ci for c in range(45)] for r in range(30)],
        p_ci,
    )
    Rp0, rk_ci = L0_ci_p.rref()
    assert rk_ci == 28
    pc_ci = [next(c for c in range(45) if int(Rp0[r, c]) != 0) for r in range(28)]
    RT_ci, _ = flint.nmod_mat([[int(L0_ci_p[r, c]) for r in range(30)] for c in pc_ci], p_ci).rref()
    pr_ci = [next(c for c in range(30) if int(RT_ci[r, c]) != 0) for r in range(28)]
    nc_ci = [c for c in range(45) if c not in pc_ci]
    nr_ci = [r for r in range(30) if r not in pr_ci]

    M0_11 = _cslice(L0_ci_q, pr_ci, pc_ci)
    R28_inv = _qi_mat(M0_11[0], M0_11[1]).inv()
    A0i_ci = (
        flint.fmpq_mat([[R28_inv[r, c] for c in range(28)] for r in range(28)]),
        flint.fmpq_mat([[R28_inv[28 + r, c] for c in range(28)] for r in range(28)]),
    )
    M0_12 = _cslice(L0_ci_q, pr_ci, nc_ci)
    M0_21 = _cslice(L0_ci_q, nr_ci, pc_ci)
    Ub_ci = _cmul(_cneg(M0_21), A0i_ci)
    Vr_ci = _cmul(_cneg(A0i_ci), M0_12)

    def _apply_ci(M):
        m11, m12 = _cslice(M, pr_ci, pc_ci), _cslice(M, pr_ci, nc_ci)
        m21, m22 = _cslice(M, nr_ci, pc_ci), _cslice(M, nr_ci, nc_ci)
        p11, p12 = _cmul(A0i_ci, m11), _cmul(A0i_ci, m12)
        p21, p22 = _cadd(_cmul(Ub_ci, m11), m21), _cadd(_cmul(Ub_ci, m12), m22)
        return p11, _cadd(_cmul(p11, Vr_ci), p12), p21, _cadd(_cmul(p21, Vr_ci), p22)

    # 4a. Regime A (val(dk) >= mu := min(val(dt)/3, val(du)/6, val(w1)/2, val(w2)/2)):
    #     Exact Z[i][delta] right-inverse identities L(C_{+i}+delta)^T P_j(delta) = D_j v_j^{e_j} I_30 - R_j(delta)
    #     with (e_dt, e_du, e_w1, e_w2) = (4, 2, 6, 6) at weight (1,3,6,2,2), W = 12 (every term in R_j has wt >= 13).
    parts_ci = {m: _apply_ci((_fq_from_arr(M[0]), _fq_from_arr(M[1]))) for m, M in L_Qi_ci.items() if m != (0, 0, 0, 0, 0)}
    wt_ci, W_ci = (1, 3, 6, 2, 2), 12
    mons_ci: List[Tuple[int, ...]] = []

    def _rec_ci(i, rem, cur):
        if i == 5:
            mons_ci.append(tuple(cur))
            return
        for c_ in range(rem // wt_ci[i] + 1):
            cur.append(c_)
            _rec_ci(i + 1, rem - c_ * wt_ci[i], cur)
            cur.pop()

    _rec_ci(0, W_ci, [])
    mons_ci.sort(key=lambda m: (sum(m[k_] * wt_ci[k_] for k_ in range(5)), m))

    Z0_28_ci = (flint.fmpq_mat(28, 17), flint.fmpq_mat(28, 17))
    Z0_2_ci = (flint.fmpq_mat(2, 17), flint.fmpq_mat(2, 17))
    is_nz_ci = lambda X: any(X[0][r, c] != 0 or X[1][r, c] != 0 for r in range(X[0].nrows()) for c in range(X[0].ncols()))
    Z_ci_q, S_ci_q = {}, {}
    for m in mons_ci:
        if m == (0, 0, 0, 0, 0):
            continue
        zv = parts_ci[m][1] if m in parts_ci else Z0_28_ci
        sv = parts_ci[m][3] if m in parts_ci else Z0_2_ci
        for dm, (pa, _, pc, _) in parts_ci.items():
            if all(m[k_] >= dm[k_] for k_ in range(5)) and m != dm:
                pm = tuple(m[k_] - dm[k_] for k_ in range(5))
                px = Z_ci_q.get(pm)
                if px is not None:
                    zv = _csub(zv, _cmul(pa, px))
                    sv = _csub(sv, _cmul(pc, px))
        if is_nz_ci(zv):
            Z_ci_q[m] = zv
        if is_nz_ci(sv):
            S_ci_q[m] = sv

    out_idx_A = {m: i for i, m in enumerate(mons_ci)}
    nrA, ncA = 2 * len(mons_ci), 17 * len(mons_ci)
    lcm_S_ci = 1
    for sr, si in S_ci_q.values():
        for r in range(2):
            for c in range(17):
                lcm_S_ci = math.lcm(lcm_S_ci, int(sr[r, c].q), int(si[r, c].q))
    S_int_ci = {
        m: (
            [[int(sr[r, c].p) * (lcm_S_ci // int(sr[r, c].q)) for c in range(17)] for r in range(2)],
            [[int(si[r, c].p) * (lcm_S_ci // int(si[r, c].q)) for c in range(17)] for r in range(2)],
        )
        for m, (sr, si) in S_ci_q.items()
    }
    MpA = flint.nmod_mat(nrA, ncA, p_ci)
    triples_A = []
    for ci_m, mp in enumerate(mons_ci):
        for ms, (ar, ai) in S_int_ci.items():
            mt = tuple(mp[k_] + ms[k_] for k_ in range(5))
            oi = out_idx_A.get(mt)
            if oi is None:
                continue
            for r in range(2):
                for c in range(17):
                    vr, vi = ar[r][c], ai[r][c]
                    if vr or vi:
                        row_i, col_i = 2 * oi + r, 17 * ci_m + c
                        MpA[row_i, col_i] = (int(MpA[row_i, col_i]) + vr + imod_ci * vi) % p_ci
                        triples_A.append((row_i, col_i, vr, vi))
    RA, rkA = MpA.rref()
    piv_c_A = [next(c for c in range(ncA) if int(RA[r, c]) != 0) for r in range(rkA)]
    pc_map_A = {c: i for i, c in enumerate(piv_c_A)}
    MpAT = flint.nmod_mat(rkA, nrA, p_ci)
    for row_i, col_i, vr, vi in triples_A:
        jc = pc_map_A.get(col_i)
        if jc is not None:
            MpAT[jc, row_i] = (int(MpAT[jc, row_i]) + vr + imod_ci * vi) % p_ci
    RAT, rkAT = MpAT.rref()
    assert rkAT == rkA
    piv_r_A = [next(c for c in range(nrA) if int(RAT[r, c]) != 0) for r in range(rkA)]
    pr_map_A = {r: i for i, r in enumerate(piv_r_A)}
    A_sq_A = flint.fmpz_mat(2 * rkA, 2 * rkA)
    for row_i, col_i, vr, vi in triples_A:
        jc, ir = pc_map_A.get(col_i), pr_map_A.get(row_i)
        if jc is not None and ir is not None:
            if vr:
                A_sq_A[ir, jc] = int(A_sq_A[ir, jc]) + vr
                A_sq_A[rkA + ir, rkA + jc] = int(A_sq_A[rkA + ir, rkA + jc]) + vr
            if vi:
                A_sq_A[ir, rkA + jc] = int(A_sq_A[ir, rkA + jc]) - vi
                A_sq_A[rkA + ir, jc] = int(A_sq_A[rkA + ir, jc]) + vi
    tgts_A = [(0, 4, 0, 0, 0), (0, 0, 2, 0, 0), (0, 0, 0, 6, 0), (0, 0, 0, 0, 6)]
    RHS_A = flint.fmpz_mat(2 * rkA, 8)
    for ti, tmon in enumerate(tgts_A):
        oti = out_idx_A[tmon]
        for r in range(2):
            ir = pr_map_A.get(2 * oti + r)
            if ir is not None:
                RHS_A[ir, 2 * ti + r] = lcm_S_ci
    X_A = A_sq_A.solve(RHS_A)

    # Lift Schur right-inverses to exact 45x30 polynomial matrices P_j(delta) over Z[i][delta]
    # and verify L(C_{+i} + delta)^T * P_j(delta) == D_j * v_j^{e_j} * I_30 (mod wt > 12) identically!
    P_re_ci, P_im_ci = flint.fmpq_mat(30, 30), flint.fmpq_mat(30, 30)
    for i, r in enumerate(pr_ci):
        for j, c in enumerate(pr_ci):
            P_re_ci[i, c] = A0i_ci[0][i, j]
            P_im_ci[i, c] = A0i_ci[1][i, j]
    for i, r in enumerate(nr_ci):
        for j, c in enumerate(pr_ci):
            P_re_ci[28 + i, c] = Ub_ci[0][i, j]
            P_im_ci[28 + i, c] = Ub_ci[1][i, j]
        P_re_ci[28 + i, r] = flint.fmpq(1)
    Q_re_ci, Q_im_ci = flint.fmpq_mat(45, 45), flint.fmpq_mat(45, 45)
    for i, c in enumerate(pc_ci):
        Q_re_ci[c, i] = flint.fmpq(1)
        for j in range(17):
            Q_re_ci[c, 28 + j] = Vr_ci[0][i, j]
            Q_im_ci[c, 28 + j] = Vr_ci[1][i, j]
    for j, c in enumerate(nc_ci):
        Q_re_ci[c, 28 + j] = flint.fmpq(1)

    def _clear_cmat(Mr, Mi):
        d_ = 1
        for r in range(Mr.nrows()):
            for c in range(Mr.ncols()):
                d_ = math.lcm(d_, int(Mr[r, c].q), int(Mi[r, c].q))
        Zr = flint.fmpz_mat([[int(Mr[r, c].p) * (d_ // int(Mr[r, c].q)) for c in range(Mr.ncols())] for r in range(Mr.nrows())])
        Zi = flint.fmpz_mat([[int(Mi[r, c].p) * (d_ // int(Mi[r, c].q)) for c in range(Mi.ncols())] for r in range(Mi.nrows())])
        return d_, Zr, Zi

    dP_ci, Pz_r_ci, Pz_i_ci = _clear_cmat(P_re_ci, P_im_ci)
    dQ_ci, Qz_r_ci, Qz_i_ci = _clear_cmat(Q_re_ci, Q_im_ci)
    lcm_Z_ci = 1
    for zr, zi in Z_ci_q.values():
        for r in range(28):
            for c in range(17):
                lcm_Z_ci = math.lcm(lcm_Z_ci, int(zr[r, c].q), int(zi[r, c].q))
    Z_z_ci = {
        m: (
            flint.fmpz_mat([[int(zr[r, c].p) * (lcm_Z_ci // int(zr[r, c].q)) for c in range(17)] for r in range(28)]),
            flint.fmpz_mat([[int(zi[r, c].p) * (lcm_Z_ci // int(zi[r, c].q)) for c in range(17)] for r in range(28)]),
        )
        for m, (zr, zi) in Z_ci_q.items()
    }
    L_z_ci = {m: (flint.fmpz_mat(Lr.tolist()), flint.fmpz_mat(Li.tolist())) for m, (Lr, Li) in L_Qi_ci.items()}
    zmul_ci = lambda X, Y: (X[0] * Y[0] - X[1] * Y[1], X[0] * Y[1] + X[1] * Y[0])
    zadd_ci = lambda X, Y: (X[0] + Y[0], X[1] + Y[1])
    Z30_ci = flint.fmpz_mat(30, 30)

    regime_a_den_bits: Dict[str, int] = {}
    for ti, (tname, tmon) in enumerate(zip(("dt^4", "du^2", "w1^6", "w2^6"), tgts_A)):
        den_R = 1
        for j in range(rkA):
            for rc in range(2):
                den_R = math.lcm(den_R, int(X_A[j, 2 * ti + rc].q), int(X_A[rkA + j, 2 * ti + rc].q))
        R_z = {}
        for j, col_i in enumerate(piv_c_A):
            mp, c_row = mons_ci[col_i // 17], col_i % 17
            for rc in range(2):
                qr, qi = X_A[j, 2 * ti + rc], X_A[rkA + j, 2 * ti + rc]
                if qr != 0 or qi != 0:
                    if mp not in R_z:
                        R_z[mp] = (flint.fmpz_mat(17, 2), flint.fmpz_mat(17, 2))
                    R_z[mp][0][c_row, rc] = int(qr.p) * (den_R // int(qr.q))
                    R_z[mp][1][c_row, rc] = int(qi.p) * (den_R // int(qi.q))
        U_z = {}
        for mz, Zmat in Z_z_ci.items():
            wz = sum(mz[k_] * wt_ci[k_] for k_ in range(5))
            for mr, Rmat in R_z.items():
                if wz + sum(mr[k_] * wt_ci[k_] for k_ in range(5)) > W_ci:
                    continue
                mt = tuple(mz[k_] + mr[k_] for k_ in range(5))
                pr = zmul_ci(Zmat, Rmat)
                pr = (pr[0] * (-1), pr[1] * (-1))
                U_z[mt] = zadd_ci(U_z[mt], pr) if mt in U_z else pr
        D_mid = lcm_Z_ci * den_R
        D_tot = dQ_ci * dP_ci * D_mid
        all_pmons = set(R_z.keys()) | set(U_z.keys()) | {tmon}
        P_j = {}
        for mp in all_pmons:
            Mr, Mi = flint.fmpz_mat(45, 30), flint.fmpz_mat(45, 30)
            if mp == tmon:
                for k_ in range(28):
                    Mr[k_, k_] = D_mid
            if mp in U_z:
                Ur, Ui = U_z[mp]
                for r in range(28):
                    for c in range(2):
                        Mr[r, 28 + c] = Ur[r, c]
                        Mi[r, 28 + c] = Ui[r, c]
            if mp in R_z:
                Rr, Ri = R_z[mp]
                for r in range(17):
                    for c in range(2):
                        Mr[28 + r, 28 + c] = Rr[r, c] * lcm_Z_ci
                        Mi[28 + r, 28 + c] = Ri[r, c] * lcm_Z_ci
            P_j[mp] = zmul_ci(zmul_ci((Qz_r_ci, Qz_i_ci), (Mr, Mi)), (Pz_r_ci, Pz_i_ci))
        prod_A = {}
        for ml, Lmat in L_z_ci.items():
            wl = sum(ml[k_] * wt_ci[k_] for k_ in range(5))
            for mp, Pmat in P_j.items():
                if wl + sum(mp[k_] * wt_ci[k_] for k_ in range(5)) > W_ci:
                    continue
                mt = tuple(ml[k_] + mp[k_] for k_ in range(5))
                pr = zmul_ci(Lmat, Pmat)
                prod_A[mt] = zadd_ci(prod_A[mt], pr) if mt in prod_A else pr
        I30_D = flint.fmpz_mat([[D_tot if r == c else 0 for c in range(30)] for r in range(30)])
        assert tmon in prod_A
        for mt, (Tr, Ti) in prod_A.items():
            if mt == tmon:
                assert Tr == I30_D and Ti == Z30_ci
            else:
                assert Tr == Z30_ci and Ti == Z30_ci
        regime_a_den_bits[tname] = D_tot.bit_length()

    # 4b. Regime B (val(dk) < mu):
    #     Exact Z[i][delta] right-inverse identities L(C_{+i}+delta)^T P~_j(delta) = D~_j dk^{a_j} v_j I_30 - R~_j(delta)
    #     with (a_dt, a_du, a_w1, a_w2) = (2, 2, 3, 3), forcing ZERO pure-dk, ZERO dk^{<=a_i} v_i, and ZERO dk^0 w_i w_j in R~_j!
    a_tup_ci = (2, 2, 3, 3)
    d_dk_0_ci = 8
    in_mons_B = [(k_, 0, 0, 0, 0) for k_ in range(d_dk_0_ci + 1)]
    for vi in range(4):
        for k_ in range(a_tup_ci[vi] + 1):
            m = [k_, 0, 0, 0, 0]
            m[1 + vi] = 1
            in_mons_B.append(tuple(m))
    in_mons_B += [(0, 0, 0, 2, 0), (0, 0, 0, 1, 1), (0, 0, 0, 0, 2)]
    out_set_B = set()
    for mp in in_mons_B:
        for ml in L_Qi_ci:
            mt = tuple(mp[k_] + ml[k_] for k_ in range(5))
            nd = sum(mt[1:])
            if (
                nd == 0
                or (nd == 1 and mt[0] <= a_tup_ci[next(i for i in range(4) if mt[1 + i] == 1)])
                or (nd == 2 and mt[0] == 0 and mt[1] == 0 and mt[2] == 0)
            ):
                out_set_B.add(mt)
    out_mons_B = sorted(out_set_B)
    out_idx_B = {m: i for i, m in enumerate(out_mons_B)}
    nrB, ncB = 30 * len(out_mons_B), 45 * len(in_mons_B)
    MpB = flint.nmod_mat(nrB, ncB, p_ci)
    triples_B = []
    for ci_m, mp in enumerate(in_mons_B):
        for ml, (Lr, Li) in L_Qi_ci.items():
            mt = tuple(mp[k_] + ml[k_] for k_ in range(5))
            oi = out_idx_B.get(mt)
            if oi is None:
                continue
            nz_r, nz_c = np.nonzero((Lr != 0) | (Li != 0))
            for r, c in zip(nz_r.tolist(), nz_c.tolist()):
                vr, vi = int(Lr[r, c]), int(Li[r, c])
                row_i, col_i = 30 * oi + r, 45 * ci_m + c
                MpB[row_i, col_i] = (int(MpB[row_i, col_i]) + vr + imod_ci * vi) % p_ci
                triples_B.append((row_i, col_i, vr, vi))
    RB, rkB = MpB.rref()
    piv_c_B = [next(c for c in range(ncB) if int(RB[r, c]) != 0) for r in range(rkB)]
    pc_map_B = {c: i for i, c in enumerate(piv_c_B)}
    MpBT = flint.nmod_mat(rkB, nrB, p_ci)
    for row_i, col_i, vr, vi in triples_B:
        jc = pc_map_B.get(col_i)
        if jc is not None:
            MpBT[jc, row_i] = (int(MpBT[jc, row_i]) + vr + imod_ci * vi) % p_ci
    RBT, rkBT = MpBT.rref()
    assert rkBT == rkB
    piv_r_B = [next(c for c in range(nrB) if int(RBT[r, c]) != 0) for r in range(rkB)]
    pr_map_B = {r: i for i, r in enumerate(piv_r_B)}
    A_sq_B = flint.fmpz_mat(2 * rkB, 2 * rkB)
    for row_i, col_i, vr, vi in triples_B:
        jc, ir = pc_map_B.get(col_i), pr_map_B.get(row_i)
        if jc is not None and ir is not None:
            if vr:
                A_sq_B[ir, jc] = int(A_sq_B[ir, jc]) + vr
                A_sq_B[rkB + ir, rkB + jc] = int(A_sq_B[rkB + ir, rkB + jc]) + vr
            if vi:
                A_sq_B[ir, rkB + jc] = int(A_sq_B[ir, rkB + jc]) - vi
                A_sq_B[rkB + ir, jc] = int(A_sq_B[rkB + ir, jc]) + vi
    tgts_B = [(2, 1, 0, 0, 0), (2, 0, 1, 0, 0), (3, 0, 0, 1, 0), (3, 0, 0, 0, 1)]
    RHS_B = flint.fmpz_mat(2 * rkB, 120)
    for ti, tmon in enumerate(tgts_B):
        oti = out_idx_B[tmon]
        for r in range(30):
            ir = pr_map_B.get(30 * oti + r)
            if ir is not None:
                RHS_B[ir, 30 * ti + r] = 1
    X_B = A_sq_B.solve(RHS_B)

    regime_b_den_bits: Dict[str, int] = {}
    for ti, (tname, tmon) in enumerate(zip(("dk^2*dt", "dk^2*du", "dk^3*w1", "dk^3*w2"), tgts_B)):
        den_lcm = 1
        for j in range(rkB):
            for r_col in range(30):
                den_lcm = math.lcm(den_lcm, int(X_B[j, 30 * ti + r_col].q), int(X_B[rkB + j, 30 * ti + r_col].q))
        P_dict: Dict[Tuple[int, ...], Tuple[List[List[int]], List[List[int]]]] = {}
        for j, col_i in enumerate(piv_c_B):
            mp = in_mons_B[col_i // 45]
            c_row = col_i % 45
            for r_col in range(30):
                qr, qi = X_B[j, 30 * ti + r_col], X_B[rkB + j, 30 * ti + r_col]
                if qr != 0 or qi != 0:
                    if mp not in P_dict:
                        P_dict[mp] = ([[0] * 30 for _ in range(45)], [[0] * 30 for _ in range(45)])
                    P_dict[mp][0][c_row][r_col] = int(qr.p) * (den_lcm // int(qr.q))
                    P_dict[mp][1][c_row][r_col] = int(qi.p) * (den_lcm // int(qi.q))
        prod_B: Dict[Tuple[int, ...], Tuple[List[List[int]], List[List[int]]]] = {}
        for ml, (Lr, Li) in L_Qi_ci.items():
            nz_r, nz_c = np.nonzero((Lr != 0) | (Li != 0))
            L_nz = [(r, c, int(Lr[r, c]), int(Li[r, c])) for r, c in zip(nz_r.tolist(), nz_c.tolist())]
            for mp, (Pr, Pi) in P_dict.items():
                mt = tuple(ml[k_] + mp[k_] for k_ in range(5))
                if mt not in prod_B:
                    prod_B[mt] = ([[0] * 30 for _ in range(30)], [[0] * 30 for _ in range(30)])
                Tr, Ti = prod_B[mt]
                for r, c, lr, li in L_nz:
                    Prc, Pic = Pr[c], Pi[c]
                    Trr, Tir = Tr[r], Ti[r]
                    for col30 in range(30):
                        pr_v, pi_v = Prc[col30], Pic[col30]
                        if pr_v or pi_v:
                            Trr[col30] += lr * pr_v - li * pi_v
                            Tir[col30] += lr * pi_v + li * pr_v
        assert tmon in prod_B
        for mt, (Tr, Ti) in prod_B.items():
            if mt == tmon:
                for r in range(30):
                    for c in range(30):
                        assert Tr[r][c] == (den_lcm if r == c else 0) and Ti[r][c] == 0
            elif any(Tr[r][c] != 0 or Ti[r][c] != 0 for r in range(30) for c in range(30)):
                nd = sum(mt[1:])
                assert nd >= 1
                if nd == 1:
                    vi = next(i for i in range(4) if mt[1 + i] == 1)
                    assert mt[0] > a_tup_ci[vi]
                elif nd == 2:
                    assert not (mt[0] == 0 and mt[1] == 0 and mt[2] == 0)
        regime_b_den_bits[tname] = den_lcm.bit_length()

    # 5. Exact Q 5-identity formal-germ non-attachment theorem at C_mon = e_{112} on C_iso
    ops_gn = _build_L_gnull_basis()
    L0_gn = ops_gn[7].T
    H_gn = [(ops_gn[4] + 2 * ops_gn[9]).T, (ops_gn[1] + 2 * ops_gn[5]).T, ops_gn[2].T, ops_gn[0].T]
    Tp_gn = ops_gn[1].T
    ms4 = [
        (a, b, c, d)
        for a in range(3)
        for b in range(a, 3)
        for c in range(b, 3)
        for d in range(c, 3)
    ]
    w_idx = {0: 1, 1: -1, 2: 0}
    w_c = [sum(w_idx[i] for i in m) for m in _MULTISETS]
    w_jet = [w_idx[w] + w_c[m] for w in range(3) for m in range(10)]
    w_q4 = [w_idx[b] + sum(w_idx[i] for i in m) for b in range(3) for m in ms4]

    def _cert_weighted_Q(vs_list, v_rw, poly_terms, poly_wt, D_max=None, allow_h5_Q=False):
        nv = len(vs_list)
        tgt_by_w: Dict[int, List[int]] = {}
        for r in range(30):
            tgt_by_w.setdefault(w_jet[r] + poly_wt, []).append(r)
        max_den_bits = 0
        q_slots = 0
        for tw, r_list in sorted(tgt_by_w.items()):
            mons = []

            def _rec(i, deg, mw, cur):
                if i == nv:
                    mons.append((tuple(cur), mw))
                    return
                wi = v_rw[i]
                lim = (tw + 6 - mw) // wi
                if D_max is not None:
                    lim = min(lim, D_max - deg)
                for c_ in range(lim + 1):
                    cur.append(c_)
                    _rec(i + 1, deg + c_, mw + c_ * wi, cur)
                    cur.pop()

            _rec(0, 0, 0, [])
            in_p = [
                (m, c)
                for m, mw in mons
                for c in range(45)
                if w_q4[c] + 2 + mw == tw and (D_max is None or sum(m) <= D_max - 1)
            ]
            if allow_h5_Q:
                out_p = [(m, r) for m, mw in mons for r in range(30) if w_jet[r] + mw == tw and not (m[4] >= 5 and sum(m) > 5)]
                q_p = [(m, r) for m, mw in mons for r in range(30) if w_jet[r] + mw == tw and (m[4] >= 5 and sum(m) > 5)]
                min_tgt_wj = min(w_jet[rt] for rt in r_list)
                for _, r in q_p:
                    assert w_jet[r] < min_tgt_wj
                q_slots += len(q_p)
            else:
                out_p = [(m, r) for m, mw in mons for r in range(30) if w_jet[r] + mw == tw]
                q_p = []
            out_idx = {k_: i for i, k_ in enumerate(out_p)}
            q_set = set(q_p)
            p_mod = 1000000007
            Mp = flint.nmod_mat(len(out_p), len(in_p), p_mod)
            triples = []
            for ci, (m, c) in enumerate(in_p):
                for r in range(30):
                    v = int(L0_gn[r, c])
                    if v:
                        oi = out_idx.get((m, r))
                        if oi is not None:
                            Mp[oi, ci] = v % p_mod
                            triples.append((oi, ci, v))
                        else:
                            assert (m, r) in q_set
                for vi in range(nv):
                    nm = list(m)
                    nm[vi] += 1
                    nm_t = tuple(nm)
                    Lv = vs_list[vi]
                    for r in range(30):
                        v = int(Lv[r, c])
                        if v:
                            oi = out_idx.get((nm_t, r))
                            if oi is not None:
                                Mp[oi, ci] = v % p_mod
                                triples.append((oi, ci, v))
                            else:
                                assert (nm_t, r) in q_set
            Rp, rk = Mp.rref()
            piv_cols_w = [next(c for c in range(len(in_p)) if int(Rp[r_, c]) != 0) for r_ in range(rk)]
            pc_map = {c: i for i, c in enumerate(piv_cols_w)}
            MpT = flint.nmod_mat(rk, len(out_p), p_mod)
            for oi, ci, v in triples:
                jc = pc_map.get(ci)
                if jc is not None:
                    MpT[jc, oi] = v % p_mod
            RTp, rkT = MpT.rref()
            assert rkT == rk
            piv_rows_w = [next(c for c in range(len(out_p)) if int(RTp[r_, c]) != 0) for r_ in range(rk)]
            pr_map = {r: i for i, r in enumerate(piv_rows_w)}
            A_sq = flint.fmpz_mat(rk, rk)
            A_full = flint.fmpz_mat(len(out_p), rk)
            for oi, ci, v in triples:
                jc = pc_map.get(ci)
                if jc is not None:
                    A_full[oi, jc] = v
                    ir = pr_map.get(oi)
                    if ir is not None:
                        A_sq[ir, jc] = v
            B_full = flint.fmpz_mat(len(out_p), len(r_list))
            B_sq = flint.fmpz_mat(rk, len(r_list))
            for ti, r_tgt in enumerate(r_list):
                for mon, coef in poly_terms:
                    oi = out_idx[(mon, r_tgt)]
                    B_full[oi, ti] = coef
                    ir = pr_map.get(oi)
                    if ir is not None:
                        B_sq[ir, ti] = coef
            X_q = flint.fmpq_mat(A_sq).solve(flint.fmpq_mat(B_sq))
            den_lcm = 1
            for r_ in range(rk):
                for c_ in range(len(r_list)):
                    den_lcm = math.lcm(den_lcm, int(X_q[r_, c_].q))
            X_num = flint.fmpz_mat(rk, len(r_list))
            for r_ in range(rk):
                for c_ in range(len(r_list)):
                    q_v = X_q[r_, c_]
                    if q_v != 0:
                        X_num[r_, c_] = int((q_v * flint.fmpq(den_lcm)).p)
            assert A_full * X_num == B_full * den_lcm
            max_den_bits = max(max_den_bits, den_lcm.bit_length())
        return {"max_den_bits": max_den_bits, "nilpotent_Q_slots": q_slots}

    c_x1 = _cert_weighted_Q(H_gn, [2, 3, 4, 5], [((0, 4, 0, 0), 1)], 12)
    c_x3 = _cert_weighted_Q(H_gn, [2, 3, 4, 5], [((0, 0, 0, 3), 1)], 15)
    c_x02 = _cert_weighted_Q(H_gn, [2, 3, 4, 5], [((2, 0, 2, 0), 1), ((4, 0, 1, 0), -2), ((6, 0, 0, 0), 1)], 12)
    c_h5 = _cert_weighted_Q(H_gn + [Tp_gn], [2, 3, 4, 5, 3], [((0, 0, 0, 0, 5), 1)], 15, D_max=7, allow_h5_Q=True)

    syz_evals: Dict[int, List[List[int]]] = {0: [], 1: []}
    pts_h = [(0, 0, 1, 0), (1, 0, 1, 0)]
    L_bases_h = [(ops_gn[7] + ops_gn[2]).T, (ops_gn[7] + (ops_gn[4] + 2 * ops_gn[9]) + ops_gn[2]).T]
    for W in (8, 9, 10, 11):
        mons = []

        def _rec4(i, mw, cur):
            if i == 4:
                mons.append((tuple(cur), mw))
                return
            wi = [2, 3, 4, 5][i]
            for c_ in range((W + 6 - mw) // wi + 1):
                cur.append(c_)
                _rec4(i + 1, mw + c_ * wi, cur)
                cur.pop()

        _rec4(0, 0, [])
        in_p = [(m, c) for m, mw in mons for c in range(45) if w_q4[c] + 2 + mw == W]
        out_p = [(m, r) for m, mw in mons for r in range(30) if w_jet[r] + mw == W]
        out_idx = {k_: i for i, k_ in enumerate(out_p)}
        M_z = flint.fmpz_mat(len(out_p), len(in_p))
        for ci, (m, c) in enumerate(in_p):
            for r in range(30):
                v = int(L0_gn[r, c])
                if v:
                    oi = out_idx.get((m, r))
                    if oi is not None:
                        M_z[oi, ci] = v
            for vi in range(4):
                nm = list(m)
                nm[vi] += 1
                Hv = H_gn[vi]
                for r in range(30):
                    v = int(Hv[r, c])
                    if v:
                        oi = out_idx.get((tuple(nm), r))
                        if oi is not None:
                            M_z[oi, ci] = v
        K_z, sdim = M_z.nullspace()
        K_sub = flint.fmpz_mat([[int(K_z[r_, c_]) for c_ in range(sdim)] for r_ in range(len(in_p))])
        assert M_z * K_sub == flint.fmpz_mat(len(out_p), sdim)
        for pi, pt in enumerate(pts_h):
            for j in range(sdim):
                v45 = [0] * 45
                for ci, (m, c) in enumerate(in_p):
                    coef = int(K_z[ci, j])
                    if coef == 0:
                        continue
                    mval = 1
                    for k_ in range(4):
                        mval *= pt[k_] ** m[k_]
                    if mval:
                        v45[c] += coef * mval
                if any(v45):
                    for r in range(30):
                        assert sum(int(L_bases_h[pi][r, c]) * v45[c] for c in range(45)) == 0
                    syz_evals[pi].append(v45)

    for pi in (0, 1):
        A_cols = syz_evals[pi]
        TA_cols = [[sum(int(Tp_gn[r, c]) * col[c] for c in range(45)) for r in range(30)] for col in A_cols]
        comb = flint.fmpz_mat(30, 45 + len(TA_cols))
        for r in range(30):
            for c in range(45):
                comb[r, c] = int(L_bases_h[pi][r, c])
            for j, col in enumerate(TA_cols):
                comb[r, 45 + j] = col[r]
        assert comb.rank() == 30

    return {
        "all_5_eliminants_irred_and_coprime": True,
        "Q1_Q2_smooth_fibers_dim_affine": [(36, 6), (36, 6)],
        "T_emb_normal_rank": 5,
        "T_emb_deg2_normal_minors_rank": 10,
        "T_emb_all_14_quad_minors_rank": 14,
        "T_emb_full_Z7_20_quad_minors_rank": 18,
        "T_pmi_exact_Qi_right_inverse_certs": {
            "regime_A_weights": [1, 3, 6, 2, 2],
            "regime_A_W": 12,
            "regime_A_exponents": {"dt": 4, "du": 2, "w1": 6, "w2": 6},
            "regime_A_den_bits": regime_a_den_bits,
            "regime_B_dk_exponents": {"dt": 2, "du": 2, "w1": 3, "w2": 3},
            "regime_B_den_bits": regime_b_den_bits,
        },
        "C_iso_exact_Q_certs": {
            "x1_pow4": c_x1,
            "x3_pow3": c_x3,
            "x0_x2_minus_x0sq_pow2": c_x02,
            "h5_nilpotent_Q0": c_h5,
            "syzygies_W_le_11_count": len(syz_evals[0]),
            "Harm_gram_rank": 30,
            "Harm_bin_rank": 30,
        },
        "elapsed_sec": round(time.monotonic() - t0, 2),
    }


_H10_C = [100, 0, 260, 0, 220, 0, -8, 36, -28, 0, 13]

_DIXON_SPARSE_C_SRC = r"""
#include <stdint.h>
#include <stdlib.h>

int dixon_sparse_step(
    int rk, int nf, int M, int rem_L, int64_t p,
    const int32_t *row_ptr, const int32_t *col_idx, const uint32_t *vals_limb,
    const uint32_t *xs, int64_t *Rem
) {
    int64_t *prod = (int64_t *)malloc((size_t)nf * (size_t)rem_L * sizeof(int64_t));
    if (!prod) return -1;
    for (int i = 0; i < rk; i++) {
        for (int t = 0; t < nf * rem_L; t++) prod[t] = 0;
        int start = row_ptr[i], end = row_ptr[i + 1];
        for (int e = start; e < end; e++) {
            int jc = col_idx[e];
            const uint32_t *bl = vals_limb + (size_t)e * (size_t)M;
            const uint32_t *xr = xs + (size_t)jc * (size_t)nf;
            for (int j = 0; j < nf; j++) {
                uint64_t xv = xr[j];
                if (!xv) continue;
                int64_t *pj = prod + (size_t)j * (size_t)rem_L;
                for (int k = 0; k < rem_L; k++) {
                    pj[k] += (int64_t)(xv * (uint64_t)bl[k]);
                }
            }
        }
        for (int j = 0; j < nf; j++) {
            int64_t *rj = Rem + ((size_t)i * (size_t)nf + (size_t)j) * (size_t)M;
            const int64_t *pj = prod + (size_t)j * (size_t)rem_L;
            int64_t carry = 0;
            for (int k = 0; k < rem_L; k++) {
                int64_t tot = rj[k] - pj[k] + carry;
                int64_t q = tot / p;
                int64_t r = tot - q * p;
                if (r < 0) { r += p; q -= 1; }
                carry = q;
                if (k == 0) {
                    if (r != 0) { free(prod); return i + 1; }
                } else {
                    rj[k - 1] = r;
                }
            }
            rj[rem_L - 1] = 0;
        }
    }
    free(prod);
    return 0;
}
"""


def _poly_mul_mod_h10_int(a: Sequence[int], b: Sequence[int], mod: int) -> List[int]:
    res = [0] * 19
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                res[i + j] += ai * bj
    inv13 = pow(13, -1, mod)
    for d in range(18, 9, -1):
        c = res[d] % mod
        if c:
            f = (c * inv13) % mod
            for k in range(10):
                if _H10_C[k]:
                    res[d - 10 + k] -= f * _H10_C[k]
        res[d] = 0
    return [res[k] % mod for k in range(10)]


def _lll_recover_K(x_coeffs_mod: Sequence[int], M_big: int) -> Tuple[List[int], List[int]]:
    B = flint.fmpz_mat(20, 20)
    xk = [c % M_big for c in x_coeffs_mod]
    gam_poly = [0, 1] + [0] * 8
    half = M_big // 2
    for k in range(10):
        B[k, k] = 1
        for j in range(10):
            v = xk[j]
            if v > half:
                v -= M_big
            B[k, 10 + j] = v
        xk = _poly_mul_mod_h10_int(xk, gam_poly, M_big)
    for j in range(10):
        B[10 + j, 10 + j] = M_big
    R = B.lll()
    best = None
    best_norm = None
    for r in range(20):
        delta = [int(R[r, j]) for j in range(10)]
        if all(v == 0 for v in delta):
            continue
        nu = [int(R[r, 10 + j]) for j in range(10)]
        nrm = sum(v * v for v in delta) + sum(v * v for v in nu)
        if best_norm is None or nrm < best_norm:
            best_norm = nrm
            best = (delta, nu)
    assert best is not None
    return best


def _eval_poly_mod_big(coeffs: Sequence[int], x: int, mod: int) -> int:
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % mod
    return acc


def _hensel_lift_root_h10(r0: int, p: int, M: int) -> int:
    r = r0 % p
    mod = p
    P_M = p**M
    for _ in range(int(math.ceil(math.log2(M))) + 1):
        mod2 = min(mod * mod, P_M)
        val = _eval_poly_mod_big(_H10_C, r, mod2)
        der = 0
        for d in range(10, 0, -1):
            der = (der * r + d * _H10_C[d]) % mod2
        r = (r - val * pow(der, -1, mod2)) % mod2
        mod = mod2
        if mod >= P_M:
            break
    assert _eval_poly_mod_big(_H10_C, r, P_M) == 0
    return r


def _scalar_ratrec(val: int, mod: int) -> Tuple[int, int]:
    R = flint.fmpz_mat([[1, val % mod], [0, mod]]).lll()
    q0, n0 = int(R[0, 0]), int(R[0, 1])
    if q0 < 0:
        q0, n0 = -q0, -n0
    return q0, n0


def _ciso_lift_root_worker(args: Any) -> Tuple[int, List[List[int]]]:
    (
        root_idx, r0, p, M_steps, D_new, pert_int_polys, ops_gn,
        piv_rows, piv_cols, non_rows, non_cols, A0i_int, Ub_int, Vr_int,
        S_keep_list, row_specs, piv_c, free_c, col_subset, so_path,
    ) = args
    P_M = p**M_steps
    ctxM = flint.fmpz_mod_ctx(P_M)
    r_hat = _hensel_lift_root_h10(r0, p, M_steps)
    inv_D = pow(D_new, -1, P_M)
    A0i_M = flint.fmpz_mod_mat([[(int(A0i_int[r][c]) * inv_D) % P_M for c in range(24)] for r in range(24)], ctxM)
    Ub_M = flint.fmpz_mod_mat([[(int(Ub_int[r][c]) * inv_D) % P_M for c in range(24)] for r in range(6)], ctxM)
    Vr_M = flint.fmpz_mod_mat([[(int(Vr_int[r][c]) * inv_D) % P_M for c in range(21)] for r in range(24)], ctxM)

    def apply_PQ_M(M30x45):
        m11 = flint.fmpz_mod_mat([[M30x45[r][c] for c in piv_cols] for r in piv_rows], ctxM)
        m12 = flint.fmpz_mod_mat([[M30x45[r][c] for c in non_cols] for r in piv_rows], ctxM)
        m21 = flint.fmpz_mod_mat([[M30x45[r][c] for c in piv_cols] for r in non_rows], ctxM)
        m22 = flint.fmpz_mod_mat([[M30x45[r][c] for c in non_cols] for r in non_rows], ctxM)
        p11 = A0i_M * m11
        p12 = A0i_M * m12
        p21 = Ub_M * m11 + m21
        p22 = Ub_M * m12 + m22
        return p11, p11 * Vr_M + p12, p21, p21 * Vr_M + p22

    parts_M = []
    for v_idx in range(5):
        M_v = [[0] * 45 for _ in range(30)]
        for m in range(10):
            cm = _eval_poly_mod_big(pert_int_polys[v_idx][m], r_hat, P_M)
            if cm == 0:
                continue
            opT = ops_gn[m].T
            for r in range(30):
                for c in range(45):
                    v = int(opT[r, c])
                    if v:
                        M_v[r][c] = (M_v[r][c] + cm * v) % P_M
        parts_M.append(apply_PQ_M(M_v))

    S_keep_set = set(S_keep_list)
    idx_keep = {m: i for i, m in enumerate(S_keep_list)}
    Z_ser, S_ser = {}, {}
    for idx in range(5):
        e = tuple(1 if j == idx else 0 for j in range(5))
        if e in S_keep_set:
            Z_ser[e] = parts_M[idx][1]
            S_ser[e] = parts_M[idx][3]
    Z0_24 = flint.fmpz_mod_mat(24, 21, ctxM)
    Z0_6 = flint.fmpz_mod_mat(6, 21, ctxM)
    for m in S_keep_list:
        if sum(m) <= 1:
            continue
        zv = Z0_24
        sv = Z0_6
        for idx in range(5):
            if m[idx] > 0:
                pm = list(m)
                pm[idx] -= 1
                px = Z_ser.get(tuple(pm))
                if px is not None:
                    zv = zv - parts_M[idx][0] * px
                    sv = sv - parts_M[idx][2] * px
        Z_ser[m] = zv
        S_ser[m] = sv

    S_limbs = {}
    for m, Smat in S_ser.items():
        arr = np.zeros((6, 21, M_steps), dtype=np.uint32)
        any_nz = False
        for r in range(6):
            for g in range(21):
                v = int(Smat[r, g])
                if v == 0:
                    continue
                any_nz = True
                for k in range(M_steps):
                    v, rem = divmod(v, p)
                    arr[r, g, k] = rem
                    if v == 0:
                        break
        if any_nz:
            S_limbs[m] = arr

    rk = len(piv_c)
    n_f = len(col_subset)
    free_sub_map = {free_c[j]: idx for idx, j in enumerate(col_subset)}
    piv_c_map = {c: i for i, c in enumerate(piv_c)}

    row_ptr = [0]
    col_idx_list: List[int] = []
    vals_limb_list: List[np.ndarray] = []
    Rem = np.zeros((rk, n_f, M_steps), dtype=np.int64)
    B_modp = flint.nmod_mat(rk, rk, p)
    for i, (m_mul, g) in enumerate(row_specs):
        row_entries = {}
        for ms_, Sarr in S_limbs.items():
            tot = (m_mul[0] + ms_[0], m_mul[1] + ms_[1], m_mul[2] + ms_[2], m_mul[3] + ms_[3], m_mul[4] + ms_[4])
            ci = idx_keep.get(tot)
            if ci is None:
                continue
            for r in range(6):
                limb_vec = Sarr[r, g]
                if not np.any(limb_vec):
                    continue
                col = 6 * ci + r
                jc = piv_c_map.get(col)
                if jc is not None:
                    row_entries[jc] = limb_vec
                    if limb_vec[0]:
                        B_modp[i, jc] = int(limb_vec[0])
                else:
                    jf = free_sub_map.get(col)
                    if jf is not None:
                        Rem[i, jf, :] -= limb_vec.astype(np.int64)
        for jc in sorted(row_entries.keys()):
            col_idx_list.append(jc)
            vals_limb_list.append(row_entries[jc])
        row_ptr.append(len(col_idx_list))

    carry = np.zeros((rk, n_f), dtype=np.int64)
    for k in range(M_steps):
        carry, rem = np.divmod(Rem[:, :, k] + carry, p)
        Rem[:, :, k] = rem

    row_ptr_arr = np.array(row_ptr, dtype=np.int32)
    col_idx_arr = np.array(col_idx_list, dtype=np.int32)
    vals_limb_arr = np.ascontiguousarray(np.vstack(vals_limb_list), dtype=np.uint32)
    Rem = np.ascontiguousarray(Rem, dtype=np.int64)

    B_inv_p = B_modp.inv()
    Binv_u32 = np.array([[int(B_inv_p[r, c]) for c in range(rk)] for r in range(rk)], dtype=np.uint32)
    Binv_lo = (Binv_u32 & 8191).astype(np.float64)
    Binv_hi = (Binv_u32 >> 13).astype(np.float64)
    Binv_sum = Binv_lo + Binv_hi

    lib = ctypes.CDLL(so_path)
    lib.dixon_sparse_step.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint32),
        ctypes.POINTER(ctypes.c_uint32), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.dixon_sparse_step.restype = ctypes.c_int

    X_limbs = np.zeros((M_steps, rk, n_f), dtype=np.uint32)
    for s in range(M_steps):
        R0_u32 = np.ascontiguousarray(Rem[:, :, 0], dtype=np.uint32)
        R0_lo = (R0_u32 & 8191).astype(np.float64)
        R0_hi = (R0_u32 >> 13).astype(np.float64)
        P0 = np.rint(Binv_lo @ R0_lo).astype(np.int64)
        P2 = np.rint(Binv_hi @ R0_hi).astype(np.int64)
        P1 = np.rint(Binv_sum @ (R0_lo + R0_hi)).astype(np.int64) - P0 - P2
        xs_u32 = np.ascontiguousarray(((P0 + (P1 << 13) + (P2 << 26)) % p).astype(np.uint32))
        X_limbs[s] = xs_u32
        rem_L = M_steps - s
        if rem_L <= 1:
            break
        rc_val = lib.dixon_sparse_step(
            rk, n_f, M_steps, rem_L, p,
            row_ptr_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            col_idx_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            vals_limb_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
            xs_u32.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
            Rem.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        )
        assert rc_val == 0, f"C dixon_sparse_step failed at step {s}, row {rc_val - 1}"

    X_big = [[0] * n_f for _ in range(rk)]
    for i in range(rk):
        for j in range(n_f):
            acc = 0
            for s in range(M_steps - 1, -1, -1):
                acc = acc * p + int(X_limbs[s, i, j])
            X_big[i][j] = acc
    return root_idx, X_big


def _ciso_recover_col_worker(args: Any) -> Tuple[int, bool, Any, Any, int, int]:
    c_idx, col_data_10, nz, g0, r_hats, V_inv, p, M, P_M, n_keep, piv_c, free_c = args
    h10_fq = flint.fmpq_poly(_H10_C)
    half_PM = P_M // 2
    thresh = p ** (M // 2 - 10)
    max_ed_digits = int(0.42 * M * math.log10(p))
    if not nz:
        scale_poly = [1] + [0] * 9
        col_full = [[0] * 10 for _ in range(n_keep)]
        col_full[free_c[c_idx]][0] = 1
        return c_idx, True, scale_poly, col_full, 1, 1

    w10 = [col_data_10[k][nz[0]] for k in range(10)]
    xp = [sum(w10[k] * V_inv[k][d] for k in range(10)) % P_M for d in range(10)]
    scale_poly, nu0 = _lll_recover_K(xp, P_M)
    if max(len(str(abs(v))) for v in scale_poly) >= max_ed_digits or max(len(str(abs(v))) for v in nu0) >= max_ed_digits:
        return c_idx, False, None, None, 0, 0
    scale_poly = [v * (13**9) for v in scale_poly]

    ok = False
    col_piv_nz: Dict[int, List[int]] = {}
    for _att in range(120):
        sc_vals = [_eval_poly_mod_big(scale_poly, r_hats[k], P_M) for k in range(10)]
        bad_rows = []
        col_piv_nz = {}
        for i in nz:
            w = [(col_data_10[k][i] * sc_vals[k]) % P_M for k in range(10)]
            yp = [sum(w[k] * V_inv[k][d] for k in range(10)) % P_M for d in range(10)]
            yp_c = [v - P_M if v > half_PM else v for v in yp]
            if max(abs(v) for v in yp_c) > thresh:
                bad_rows.append((i, yp, yp_c))
            else:
                col_piv_nz[i] = yp_c
        if not bad_rows:
            ok = True
            break

        q_batch = 1
        first_alg_bad = None
        for bi, yp_bad, _ in bad_rows[:24]:
            q_lcm = 1
            q_ok = True
            for d in range(10):
                qd, nd_ = _scalar_ratrec(yp_bad[d], P_M)
                if max(abs(qd), abs(nd_)) >= thresh:
                    q_ok = False
                    break
                q_lcm = math.lcm(q_lcm, qd)
                if len(str(q_lcm)) > 14:
                    q_ok = False
                    break
            if q_ok and q_lcm > 1:
                q_batch = math.lcm(q_batch, q_lcm)
                if len(str(q_batch)) > 40:
                    break
            elif first_alg_bad is None:
                first_alg_bad = (bi, yp_bad)
        if q_batch > 1 and len(str(q_batch)) <= 60:
            scale_poly = [v * q_batch for v in scale_poly]
            if max(len(str(abs(v))) for v in scale_poly) >= max_ed_digits:
                break
            continue

        bi, yp_bad = first_alg_bad if first_alg_bad is not None else (bad_rows[0][0], bad_rows[0][1])
        ed, en = _lll_recover_K(yp_bad, P_M)
        g_ed_en = 0
        for v in ed:
            g_ed_en = math.gcd(g_ed_en, abs(v))
        for v in en:
            g_ed_en = math.gcd(g_ed_en, abs(v))
        if g_ed_en > 1:
            ed = [v // g_ed_en for v in ed]
            en = [v // g_ed_en for v in en]
        ed_d = max(len(str(abs(v))) for v in ed)
        en_d = max(len(str(abs(v))) for v in en)
        if ed_d >= max_ed_digits or en_d >= max_ed_digits:
            break

        q_lcm = 1
        q_ok = True
        for d in range(10):
            qd, nd_ = _scalar_ratrec(yp_bad[d], P_M)
            if max(abs(qd), abs(nd_)) >= thresh:
                q_ok = False
                break
            q_lcm = math.lcm(q_lcm, qd)
            if q_lcm >= thresh:
                q_ok = False
                break
        q_d = len(str(q_lcm)) if q_ok else 10**9
        if q_ok and q_lcm > 1 and q_d <= ed_d + 2:
            scale_poly = [v * q_lcm for v in scale_poly]
            if max(len(str(abs(v))) for v in scale_poly) >= max_ed_digits:
                break
            continue
        if ed[0] in (1, -1) and all(v == 0 for v in ed[1:]):
            if q_ok and q_lcm > 1:
                scale_poly = [v * q_lcm for v in scale_poly]
                if max(len(str(abs(v))) for v in scale_poly) >= max_ed_digits:
                    break
                continue
            break

        prod_fq = (flint.fmpq_poly(scale_poly) * flint.fmpq_poly(ed)) % h10_fq
        lcm_p = 1
        for d_ in range(prod_fq.degree() + 1):
            lcm_p = math.lcm(lcm_p, int(prod_fq[d_].q))
        scale_poly = [int((prod_fq[d_] * flint.fmpq(lcm_p)).p) if d_ <= prod_fq.degree() else 0 for d_ in range(10)]
        if max(len(str(abs(v))) for v in scale_poly) >= max_ed_digits:
            break

    if not ok:
        return c_idx, False, None, None, 0, 0
    assert _eval_poly_mod_big(scale_poly, g0, p) != 0
    g_col = 0
    for v in scale_poly:
        g_col = math.gcd(g_col, abs(v))
    for yp_c in col_piv_nz.values():
        for v in yp_c:
            g_col = math.gcd(g_col, abs(v))
    if g_col > 1:
        scale_poly = [v // g_col for v in scale_poly]
        col_piv_nz = {i: [v // g_col for v in yp_c] for i, yp_c in col_piv_nz.items()}
    dd = max(len(str(abs(v))) for v in scale_poly)
    nd = max(len(str(abs(v))) for yp_c in col_piv_nz.values() for v in yp_c)
    col_full = [[0] * 10 for _ in range(n_keep)]
    col_full[free_c[c_idx]] = scale_poly
    for i, yp_c in col_piv_nz.items():
        col_full[piv_c[i]] = yp_c
    return c_idx, True, scale_poly, col_full, dd, nd


def verify_char0_C_iso_141_over_K() -> Dict[str, Any]:
    """Exact characteristic-zero proof of ord_{C_iso}(G_0) >= 141 over K = Q[gamma]/(h10(gamma)).

    Uses the exact SO(3, Q) unipotent reduction M_unip sending C_0 = e_111 + e_112 -> C_mon = e_112
    in G_null, cutting lcm(den(A_0^{-1})) 180x (to 11,390,400) and shrinking the minimal
    downward-closed order ideal to 188 monomials (1,128 cols, 1,970 rows, rank 959, null 169 = 4*7 + 141).
    Lifts all 169 kernel columns via multi-tier C sparse Dixon + 10-root Chinese-remainder LLL over K,
    then verifies ALL 1,970 rows x 169 cols == 0 IDENTICALLY in Z[gamma]/(h10(gamma)) via 19-point
    exact flint.fmpz_mat evaluation-interpolation (zero modular trust).
    """
    t0 = time.monotonic()
    p977 = importlib.import_module("analysis.977_astra_nielsen_okamura_d3_dipole_closer")
    ops_gn = _build_L_gnull_basis()
    h10_fq = flint.fmpq_poly(_H10_C)
    K0 = flint.fmpq_poly([0])
    K1 = flint.fmpq_poly([1])
    Kh = flint.fmpq_poly([flint.fmpq(1, 2)])

    def Kmul(a, b):
        return (a * b) % h10_fq

    def Kinv(a):
        g_, s_, _ = a.xgcd(h10_fq)
        assert g_ == 1
        return s_ % h10_fq

    # Exact SO(3, Q) unipotent map M_unip: C_0 = e_111 + e_112 -> C_mon = e_112
    M_unip = [
        [flint.fmpq_poly([1]), flint.fmpq_poly([flint.fmpq(1, 18)]), flint.fmpq_poly([flint.fmpq(-1, 3)])],
        [K0, K1, K0],
        [K0, flint.fmpq_poly([flint.fmpq(-1, 3)]), K1],
    ]

    L0_T = ops_gn[7].T
    M0_q = flint.fmpq_mat([[flint.fmpq(int(L0_T[r, c])) for c in range(45)] for r in range(30)])
    R_q, rk0 = M0_q.rref()
    assert rk0 == 24
    piv_cols = [next(c for c in range(45) if R_q[r, c] != 0) for r in range(24)]
    R_qT, _ = flint.fmpq_mat([[flint.fmpq(int(L0_T[r, c])) for r in range(30)] for c in piv_cols]).rref()
    piv_rows = [next(c for c in range(30) if R_qT[r, c] != 0) for r in range(24)]
    non_cols = [c for c in range(45) if c not in piv_cols]
    non_rows = [r for r in range(30) if r not in piv_rows]
    A0_inv = flint.fmpq_mat([[flint.fmpq(int(L0_T[r, c])) for c in piv_cols] for r in piv_rows]).inv()
    M0_12 = flint.fmpq_mat([[flint.fmpq(int(L0_T[r, c])) for c in non_cols] for r in piv_rows])
    M0_21 = flint.fmpq_mat([[flint.fmpq(int(L0_T[r, c])) for c in piv_cols] for r in non_rows])
    U_bot = (M0_21 * flint.fmpq(-1)) * A0_inv
    V_right = (A0_inv * flint.fmpq(-1)) * M0_12
    D_new = 1
    for mat_q in (A0_inv, U_bot, V_right):
        for r in range(mat_q.nrows()):
            for c in range(mat_q.ncols()):
                D_new = math.lcm(D_new, int(mat_q[r, c].q))
    A0i_int = [[int((A0_inv[r, c] * flint.fmpq(D_new)).p) for c in range(24)] for r in range(24)]
    Ub_int = [[int((U_bot[r, c] * flint.fmpq(D_new)).p) for c in range(24)] for r in range(6)]
    Vr_int = [[int((V_right[r, c] * flint.fmpq(D_new)).p) for c in range(21)] for r in range(24)]

    # Exact K-frame perturbations under Fb * M_unip
    n1, n2, x0, x1, x2, U, gam = sp.symbols("n1 n2 x0 x1 x2 U gam")
    D = p977.DIRECTIONS
    vec = [
        x0 * D[0][m] + x1 * D[1][m] + x2 * D[2][m] + D[3][m] + (U if m == 4 else 0) + (3 * U + 7 if m == 5 else 0)
        for m in range(6)
    ]
    tv, uv, pv, qv, rv, sv = vec
    c10 = [-2 * tv, -pv - rv, -qv - sv, tv + uv, 0, tv - uv, pv, qv, rv, sv]
    flat = [
        [c10[0], c10[1], c10[2], c10[3], c10[4], c10[5]],
        [c10[1], c10[3], c10[4], c10[6], c10[7], c10[8]],
        [c10[2], c10[4], c10[5], c10[7], c10[8], c10[9]],
    ]
    eqs = [sp.expand(flat[0][c] + n1 * flat[1][c] + n2 * flat[2][c]) for c in range(6)]
    sol = sp.solve(eqs[:4], [x0, x1, x2, U])
    rem4 = sp.Poly(sp.expand(sp.numer(sp.together(eqs[4].subs(sol))) / (-17)), n2)
    ev = sp.expand(sum(coef * (-1 - n1**2) ** (d // 2) for (d,), coef in rem4.terms() if d % 2 == 0))
    od = sp.expand(sum(coef * (-1 - n1**2) ** (d // 2) for (d,), coef in rem4.terms() if d % 2 == 1))
    n1_g = -1 / gam
    n2_g = sp.cancel((-ev / od).subs(n1, n1_g))

    def to_K(expr):
        num, den = sp.fraction(sp.cancel(expr))
        pn = flint.fmpq_poly([flint.fmpq(int(c)) for c in sp.Poly(num, gam).all_coeffs()[::-1]])
        pd = flint.fmpq_poly([flint.fmpq(int(c)) for c in sp.Poly(den, gam).all_coeffs()[::-1]])
        return Kmul(pn, Kinv(pd))

    n1_K, n2_K = to_K(n1_g), to_K(n2_g)
    U_K, x0_K, x1_K, x2_K = [to_K(sol[v].subs({n1: n1_g, n2: n2_g})) for v in (U, x0, x1, x2)]
    F = [[K1, Kh, K0], [n1_K, Kmul(-Kh, n1_K), -n2_K], [n2_K, Kmul(-Kh, n2_K), n1_K]]

    def vec6_to_c10_K(v6, h_val=K0):
        t_, u_, p_, q_, r_, s_ = v6
        return [h_val - 2 * t_, -p_ - r_, -q_ - s_, t_ + u_, K0, t_ - u_, p_, q_, r_, s_]

    def transform_c10_K(c10_in, M3):
        out = []
        for a, b, c in _MULTISETS:
            acc = K0
            for i in range(3):
                for j in range(3):
                    for k in range(3):
                        val = c10_in[_MS_IDX[tuple(sorted((i, j, k)))]]
                        if val != 0:
                            acc = acc + Kmul(Kmul(val, M3[i][a]), Kmul(M3[j][b], M3[k][c]))
            out.append(acc)
        return out

    v6_0 = [
        x0_K * flint.fmpq(D[0][m])
        + x1_K * flint.fmpq(D[1][m])
        + x2_K * flint.fmpq(D[2][m])
        + flint.fmpq_poly([D[3][m]])
        + (U_K if m == 4 else K0)
        + (3 * U_K + flint.fmpq_poly([7]) if m == 5 else K0)
        for m in range(6)
    ]
    c_F = transform_c10_K(vec6_to_c10_K(v6_0), F)
    alpha_K, beta_K = c_F[6], c_F[7]
    mu_K = Kmul(beta_K, Kinv(alpha_K))
    mu_inv_K = Kinv(mu_K)
    lam_K = Kmul(Kmul(alpha_K, alpha_K), Kinv(Kmul(Kmul(beta_K, beta_K), beta_K)))
    Fb = [[Kmul(F[r][0], mu_inv_K), Kmul(F[r][1], mu_K), F[r][2]] for r in range(3)]
    Fb_u = [[sum((Kmul(Fb[r][k], M_unip[k][c]) for k in range(3)), K0) for c in range(3)] for r in range(3)]
    c_check = [Kmul(lam_K, v) for v in transform_c10_K(vec6_to_c10_K(v6_0), Fb_u)]
    assert all(c_check[m] == (K1 if m == 7 else K0) for m in range(10))

    aff2_vec = [p977.OFFSET[m] + 2 * D[3][m] for m in range(6)]
    pert_raw = [
        vec6_to_c10_K([flint.fmpq_poly([D[0][m]]) for m in range(6)], K0),
        vec6_to_c10_K([flint.fmpq_poly([D[1][m]]) for m in range(6)], K0),
        vec6_to_c10_K([flint.fmpq_poly([D[2][m]]) for m in range(6)], K0),
        vec6_to_c10_K([flint.fmpq_poly([aff2_vec[m]]) for m in range(6)], K1),
        vec6_to_c10_K([K0, K0, K0, K0, K1, flint.fmpq_poly([3])], K0),
    ]
    pert_gn = [[Kmul(lam_K, v) for v in transform_c10_K(c_raw, Fb_u)] for c_raw in pert_raw]

    def K_rref_rows(rows):
        A = [list(r) for r in rows]
        pivs = []
        r = 0
        for c in range(10):
            piv = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
            if piv is None:
                continue
            A[r], A[piv] = A[piv], A[r]
            inv = Kinv(A[r][c])
            A[r] = [Kmul(v, inv) for v in A[r]]
            for i in range(len(A)):
                if i != r and A[i][c] != 0:
                    f = A[i][c]
                    A[i] = [A[i][j] - Kmul(f, A[r][j]) for j in range(10)]
            pivs.append(c)
            r += 1
        return A, pivs

    xyz_red, xyz_pivs = K_rref_rows(pert_gn[:3])
    dh_red, deps_red = list(pert_gn[3]), list(pert_gn[4])
    for i, pc in enumerate(xyz_pivs):
        fh, fe = dh_red[pc], deps_red[pc]
        dh_red = [dh_red[j] - Kmul(fh, xyz_red[i][j]) for j in range(10)]
        deps_red = [deps_red[j] - Kmul(fe, xyz_red[i][j]) for j in range(10)]
    for vec_r in (dh_red, deps_red):
        pc = next(j for j in range(10) if vec_r[j] != 0)
        inv = Kinv(vec_r[pc])
        for j in range(10):
            vec_r[j] = Kmul(vec_r[j], inv)
    pert_sq = xyz_red + [dh_red, deps_red]
    p_big = 33595469**10
    pert_int_new = []
    for vK in pert_sq:
        cand_e = next(e for e in vK if e != 0 and e != K1)
        x_mod = [
            (int(cand_e[d].p) * pow(int(cand_e[d].q), -1, p_big)) % p_big if d <= cand_e.degree() else 0
            for d in range(10)
        ]
        delta_c, _ = _lll_recover_K(x_mod, p_big)
        scaled = [Kmul(flint.fmpq_poly(delta_c), e) for e in vK]
        lcm_q = 1
        for e in scaled:
            if e != 0:
                for d in range(e.degree() + 1):
                    lcm_q = math.lcm(lcm_q, int(e[d].q))
        int_vec = [
            [int((e[d] * flint.fmpq(lcm_q)).p) if (e != 0 and d <= e.degree()) else 0 for d in range(10)]
            for e in scaled
        ]
        g_all = 0
        for poly in int_vec:
            for c in poly:
                g_all = math.gcd(g_all, abs(c))
        pert_int_new.append([[c // g_all for c in poly] for poly in int_vec])

    # Identify minimal 188-monomial downward-closed order ideal & pivot basis mod p = 33595469
    p = 33595469
    g_roots = sorted(
        (-int(f[0])) % p for f, e in flint.nmod_poly([c % p for c in _H10_C], p).factor()[1] if f.degree() == 1 and e == 1
    )
    g0 = g_roots[0]
    inv_D_p = pow(D_new, -1, p)
    A0i_p = (np.array(A0i_int, dtype=np.int64) * inv_D_p) % p
    Ub_p = (np.array(Ub_int, dtype=np.int64) * inv_D_p) % p
    Vr_p = (np.array(Vr_int, dtype=np.int64) * inv_D_p) % p

    def apply_PQ_p(M30x45):
        m11 = M30x45[np.ix_(piv_rows, piv_cols)]
        m12 = M30x45[np.ix_(piv_rows, non_cols)]
        m21 = M30x45[np.ix_(non_rows, piv_cols)]
        m22 = M30x45[np.ix_(non_rows, non_cols)]
        p11 = (A0i_p @ m11) % p
        p12 = (A0i_p @ m12) % p
        p21 = (Ub_p @ m11 + m21) % p
        p22 = (Ub_p @ m12 + m22) % p
        return p11, (p11 @ Vr_p + p12) % p, p21, (p21 @ Vr_p + p22) % p

    ops_T_p = [op.T % p for op in ops_gn]
    parts_p = []
    for v_idx in range(5):
        M_v = np.zeros((30, 45), dtype=np.int64)
        for m in range(10):
            cm = _eval_poly_mod_big(pert_int_new[v_idx][m], g0, p)
            if cm:
                M_v = (M_v + cm * ops_T_p[m]) % p
        parts_p.append(apply_PQ_p(M_v))

    W_lim, N_lim, H_cap = 8, 7, 5
    mons: List[Tuple[int, ...]] = []

    def gen_m(i, rem, cur):
        if i == 4:
            if rem < N_lim:
                mons.append(tuple(cur + [rem]))
            return
        if i == 3:
            for c in range(min(rem, H_cap - 1) + 1):
                gen_m(i + 1, rem - c, cur + [c])
            return
        for c in range(rem + 1):
            gen_m(i + 1, rem - c, cur + [c])

    for d in range(W_lim):
        gen_m(0, d, [])
    mon_idx = {m: i for i, m in enumerate(mons)}
    Z_p, S_p = {}, {}
    for idx in range(5):
        e = tuple(1 if j == idx else 0 for j in range(5))
        Z_p[e] = parts_p[idx][1].copy()
        if np.any(parts_p[idx][3]):
            S_p[e] = parts_p[idx][3].copy()
    for deg in range(2, W_lim):
        for m in [m for m in mons if sum(m) == deg]:
            zv = np.zeros((24, 21), dtype=np.int64)
            sv = np.zeros((6, 21), dtype=np.int64)
            for idx in range(5):
                if m[idx] > 0:
                    pm = list(m)
                    pm[idx] -= 1
                    px = Z_p.get(tuple(pm))
                    if px is not None:
                        zv = (zv - parts_p[idx][0] @ px) % p
                        sv = (sv - parts_p[idx][2] @ px) % p
            if np.any(zv):
                Z_p[m] = zv
            if np.any(sv):
                S_p[m] = sv

    n_amb = 6 * len(mons)
    rlist = []
    for m_mul in mons:
        block = {}
        for ms_, Smat in S_p.items():
            tot = (m_mul[0] + ms_[0], m_mul[1] + ms_[1], m_mul[2] + ms_[2], m_mul[3] + ms_[3], m_mul[4] + ms_[4])
            ci = mon_idx.get(tot)
            if ci is None:
                continue
            for r in range(6):
                if np.any(Smat[r]):
                    block[6 * ci + r] = Smat[r]
        if not block:
            continue
        for g in range(21):
            rd = {c: int(v[g]) for c, v in block.items() if v[g]}
            if rd:
                rlist.append(rd)
    mf = flint.nmod_mat(len(rlist), n_amb, p)
    for ri, rd in enumerate(rlist):
        for ci, val in rd.items():
            mf[ri, ci] = val
    K_null, null_dim = mf.nullspace()
    assert null_dim == 169
    active = {mons[ci // 6] for ci in range(n_amb) if any(int(K_null[ci, j]) != 0 for j in range(169))}
    S_keep = set()
    for m in active:
        for a0 in range(m[0] + 1):
            for a1 in range(m[1] + 1):
                for a2 in range(m[2] + 1):
                    for a3 in range(m[3] + 1):
                        for a4 in range(m[4] + 1):
                            S_keep.add((a0, a1, a2, a3, a4))
    S_keep_list = sorted(S_keep, key=lambda m: (sum(m), m[4], m[3], m))
    idx_keep = {m: i for i, m in enumerate(S_keep_list)}
    n_keep = 6 * len(S_keep_list)
    rkeep_specs, rkeep_dicts = [], []
    for m_mul in S_keep_list:
        block = {}
        for ms_, Smat in S_p.items():
            tot = (m_mul[0] + ms_[0], m_mul[1] + ms_[1], m_mul[2] + ms_[2], m_mul[3] + ms_[3], m_mul[4] + ms_[4])
            ci = idx_keep.get(tot)
            if ci is None:
                continue
            for r in range(6):
                if np.any(Smat[r]):
                    block[6 * ci + r] = Smat[r]
        if not block:
            continue
        for g in range(21):
            rd = {c: int(v[g]) for c, v in block.items() if v[g]}
            if rd:
                rkeep_specs.append((m_mul, g))
                rkeep_dicts.append(rd)
    mk = flint.nmod_mat(len(rkeep_dicts), n_keep, p)
    for ri, rd in enumerate(rkeep_dicts):
        for ci, val in rd.items():
            mk[ri, ci] = val
    rref_c, rk_keep = mk.rref()
    assert n_keep - rk_keep == 169
    piv_c = [next(c for c in range(n_keep) if int(rref_c[r, c]) != 0) for r in range(rk_keep)]
    free_c = [c for c in range(n_keep) if c not in set(piv_c)]
    mkT = flint.nmod_mat(rk_keep, len(rkeep_dicts), p)
    for ri, rd in enumerate(rkeep_dicts):
        for i, c in enumerate(piv_c):
            v = rd.get(c)
            if v:
                mkT[i, ri] = v
    rref_r, rk_r = mkT.rref()
    assert rk_r == rk_keep
    piv_r = [next(c for c in range(len(rkeep_dicts)) if int(rref_r[r, c]) != 0) for r in range(rk_keep)]
    row_specs = [rkeep_specs[r] for r in piv_r]

    K_map: Dict[int, Tuple[List[int], List[List[int]]]] = {}
    remaining = list(range(169))
    max_dd = 0
    max_nd = 0
    with tempfile.TemporaryDirectory() as tmpd:
        c_path = os.path.join(tmpd, "dixon_sparse_u64.c")
        so_path = os.path.join(tmpd, "dixon_sparse_u64.so")
        with open(c_path, "w", encoding="utf-8") as fh:
            fh.write(_DIXON_SPARSE_C_SRC)
        subprocess.run(["cc", "-O3", "-shared", "-fPIC", c_path, "-o", so_path], check=True)
        for M_tier in (130, 260, 340, 420):
            if not remaining:
                break
            tasks_l = [
                (
                    k, g_roots[k], p, M_tier, D_new, pert_int_new, ops_gn,
                    piv_rows, piv_cols, non_rows, non_cols, A0i_int, Ub_int, Vr_int,
                    S_keep_list, row_specs, piv_c, free_c, remaining, so_path,
                )
                for k in range(10)
            ]
            with ProcessPoolExecutor(max_workers=8) as ex:
                res_t = sorted(ex.map(_ciso_lift_root_worker, tasks_l), key=lambda x: x[0])
            P_M = p**M_tier
            r_hats = [_hensel_lift_root_h10(r0, p, M_tier) for r0 in g_roots]
            V_inv = []
            for k in range(10):
                poly = [1]
                den = 1
                for j in range(10):
                    if j == k:
                        continue
                    den = (den * (r_hats[k] - r_hats[j])) % P_M
                    npoly = [0] * (len(poly) + 1)
                    for d, c in enumerate(poly):
                        npoly[d] = (npoly[d] - c * r_hats[j]) % P_M
                        npoly[d + 1] = (npoly[d + 1] + c) % P_M
                    poly = npoly
                inv_d = pow(den, -1, P_M)
                V_inv.append([(c * inv_d) % P_M for c in poly])
            tasks_r = []
            for idx_s, c_idx in enumerate(remaining):
                nz = [i for i in range(rk_keep) if any(res_t[k][1][i][idx_s] != 0 for k in range(10))]
                col_data_10 = [[res_t[k][1][i][idx_s] for i in range(rk_keep)] for k in range(10)]
                tasks_r.append((c_idx, col_data_10, nz, g0, r_hats, V_inv, p, M_tier, P_M, n_keep, piv_c, free_c))
            rem_next = []
            with ProcessPoolExecutor(max_workers=8) as ex:
                for c_idx, ok, spoly, cfull, dd, nd in ex.map(_ciso_recover_col_worker, tasks_r):
                    if ok:
                        K_map[c_idx] = (spoly, cfull)
                        max_dd = max(max_dd, dd)
                        max_nd = max(max_nd, nd)
                    else:
                        rem_next.append(c_idx)
            remaining = rem_next
    assert not remaining, f"Unrecovered C_iso columns: {remaining}"
    K_int_cols = [K_map[c] for c in range(169)]

    # Zero-trust exact char-0 verification across ALL rows x 169 cols over Z[gamma]/(h10(gamma))
    def mm_K(X, Y):
        nr, nk, nc = len(X), len(Y), len(Y[0])
        out = [[K0] * nc for _ in range(nr)]
        for i in range(nr):
            for k in range(nk):
                xik = X[i][k]
                if xik == 0:
                    continue
                for j in range(nc):
                    ykj = Y[k][j]
                    if ykj != 0:
                        out[i][j] = out[i][j] + xik * ykj
            for j in range(nc):
                if out[i][j] != 0:
                    out[i][j] = out[i][j] % h10_fq
        return out

    def mm_Q_K(Qmat, Kmat):
        nr, nk, nc = Qmat.nrows(), Qmat.ncols(), len(Kmat[0])
        out = [[K0] * nc for _ in range(nr)]
        for i in range(nr):
            for k in range(nk):
                qik = Qmat[i, k]
                if qik == 0:
                    continue
                for j in range(nc):
                    ykj = Kmat[k][j]
                    if ykj != 0:
                        out[i][j] = out[i][j] + ykj * qik
        return out

    def mm_K_Q(Kmat, Qmat):
        nr, nk, nc = len(Kmat), Qmat.nrows(), Qmat.ncols()
        out = [[K0] * nc for _ in range(nr)]
        for i in range(nr):
            for k in range(nk):
                xik = Kmat[i][k]
                if xik == 0:
                    continue
                for j in range(nc):
                    qkj = Qmat[k, j]
                    if qkj != 0:
                        out[i][j] = out[i][j] + xik * qkj
        return out

    parts_K = []
    for v_idx in range(5):
        M_v = [[K0] * 45 for _ in range(30)]
        for m in range(10):
            poly_m = flint.fmpq_poly(pert_int_new[v_idx][m])
            if poly_m == 0:
                continue
            opT = ops_gn[m].T
            for r in range(30):
                for c in range(45):
                    v = int(opT[r, c])
                    if v:
                        M_v[r][c] = M_v[r][c] + poly_m * flint.fmpq(v)
        m11 = [[M_v[r][c] for c in piv_cols] for r in piv_rows]
        m12 = [[M_v[r][c] for c in non_cols] for r in piv_rows]
        m21 = [[M_v[r][c] for c in piv_cols] for r in non_rows]
        m22 = [[M_v[r][c] for c in non_cols] for r in non_rows]
        p11, p12 = mm_Q_K(A0_inv, m11), mm_Q_K(A0_inv, m12)
        u11 = mm_Q_K(U_bot, m11)
        p21 = [[u11[r][c] + m21[r][c] for c in range(24)] for r in range(6)]
        u12 = mm_Q_K(U_bot, m12)
        p22 = [[u12[r][c] + m22[r][c] for c in range(21)] for r in range(6)]
        pv1 = mm_K_Q(p11, V_right)
        B_ = [[pv1[r][c] + p12[r][c] for c in range(21)] for r in range(24)]
        pv2 = mm_K_Q(p21, V_right)
        D_ = [[pv2[r][c] + p22[r][c] for c in range(21)] for r in range(6)]
        parts_K.append((p11, B_, p21, D_))

    S_keep_set = set(S_keep_list)
    Z_K, S_K = {}, {}
    for idx in range(5):
        e = tuple(1 if j == idx else 0 for j in range(5))
        if e in S_keep_set:
            Z_K[e], S_K[e] = parts_K[idx][1], parts_K[idx][3]
    for m in S_keep_list:
        if sum(m) <= 1:
            continue
        zv = [[K0] * 21 for _ in range(24)]
        sv = [[K0] * 21 for _ in range(6)]
        for idx in range(5):
            if m[idx] > 0:
                pm = list(m)
                pm[idx] -= 1
                px = Z_K.get(tuple(pm))
                if px is not None:
                    az = mm_K(parts_K[idx][0], px)
                    cz = mm_K(parts_K[idx][2], px)
                    for r in range(24):
                        for c in range(21):
                            zv[r][c] = zv[r][c] - az[r][c]
                    for r in range(6):
                        for c in range(21):
                            sv[r][c] = sv[r][c] - cz[r][c]
        Z_K[m], S_K[m] = zv, sv

    lcm_S = 1
    for Smat in S_K.values():
        for r in range(6):
            for g in range(21):
                fp = Smat[r][g]
                if fp != 0:
                    for d in range(fp.degree() + 1):
                        lcm_S = math.lcm(lcm_S, int(fp[d].q))
    S_Z = {}
    for m, Smat in S_K.items():
        arr = [[[0] * 10 for _ in range(21)] for _ in range(6)]
        any_nz = False
        for r in range(6):
            for g in range(21):
                fp = Smat[r][g]
                if fp != 0:
                    any_nz = True
                    for d in range(fp.degree() + 1):
                        arr[r][g][d] = int((fp[d] * flint.fmpq(lcm_S)).p)
        if any_nz:
            S_Z[m] = arr

    pts = list(range(-9, 10))
    V19_inv = flint.fmpq_mat([[flint.fmpq(a**d) for d in range(19)] for a in pts]).inv()

    def eval_int_poly(cs, a):
        acc = 0
        for c in reversed(cs):
            acc = acc * a + c
        return acc

    den_V19 = 1
    for r in range(19):
        for c in range(19):
            den_V19 = math.lcm(den_V19, int(V19_inv[r, c].q))
    V19i_int = [[int((V19_inv[r, c] * flint.fmpq(den_V19)).p) for c in range(19)] for r in range(19)]

    # Exact sparse 19-point evaluation-interpolation & mod h10(gamma) verification (zero modular row filtering!)
    row_nz_specs: List[List[Tuple[int, List[int]]]] = []
    for m_mul in S_keep_list:
        for g in range(21):
            entries: List[Tuple[int, List[int]]] = []
            for ms_, arr in S_Z.items():
                tot = (m_mul[0] + ms_[0], m_mul[1] + ms_[1], m_mul[2] + ms_[2], m_mul[3] + ms_[3], m_mul[4] + ms_[4])
                ci = idx_keep.get(tot)
                if ci is None:
                    continue
                for r in range(6):
                    poly_rg = arr[r][g]
                    if any(poly_rg):
                        entries.append((6 * ci + r, poly_rg))
            if entries:
                row_nz_specs.append(entries)
    n_rows_all = len(row_nz_specs)

    K_evals = [
        [[eval_int_poly(K_int_cols[j][1][col], a) for j in range(169)] for col in range(n_keep)]
        for a in pts
    ]
    for ri, entries in enumerate(row_nz_specs):
        # Evaluate sparse dot product at all 19 points for all 169 cols
        R_row = [[0] * 169 for _ in range(19)]
        for pi, a in enumerate(pts):
            Ka = K_evals[pi]
            Rr = R_row[pi]
            for col, poly_rg in entries:
                av = eval_int_poly(poly_rg, a)
                if av:
                    Kc = Ka[col]
                    for j in range(169):
                        kv = Kc[j]
                        if kv:
                            Rr[j] += av * kv
        # Interpolate degree-18 polynomial per column and reduce exactly mod h10(gamma)
        for j in range(169):
            coeffs = [sum(V19i_int[d][k] * R_row[k][j] for k in range(19)) * (13**9) for d in range(19)]
            for d in range(18, 9, -1):
                v = coeffs[d]
                if v:
                    q, rem = divmod(v, 13)
                    assert rem == 0
                    for k in range(10):
                        if _H10_C[k]:
                            coeffs[d - 10 + k] -= q * _H10_C[k]
            for d in range(10):
                assert coeffs[d] == 0
    for c_idx in range(169):
        assert any(v != 0 for v in K_int_cols[c_idx][0])
        for j in range(169):
            if j != c_idx:
                assert all(v == 0 for v in K_int_cols[c_idx][1][free_c[j]])

    return {
        "order_ideal_monomials": len(S_keep_list),
        "cols": n_keep,
        "rows_verified_exact_Z_gamma": n_rows_all,
        "kernel_rank_K": 169,
        "free_rank_times_N": 28,
        "exact_char0_ord_lower_bound": 141,
        "max_alg_den_digits": max_dd,
        "max_alg_num_digits": max_nd,
        "elapsed_sec": round(time.monotonic() - t0, 2),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Probe 1700 Nielsen–Okamura d=3 verification.")
    parser.add_argument("--fast", action="store_true", help="Skip 45s 6-var Dixon blocks & 40s fibers")
    parser.add_argument("--full-ciso-char0", action="store_true", help="Also run full ~3-min exact char-0 C_iso^141 proof")
    args = parser.parse_args()

    t0 = time.monotonic()
    res_split = verify_split_dipole_q1_q2()
    res_deg = verify_weighted_degree_bound_and_c_iso()
    res_gam = verify_c_iso_gamma_field_isomorphism()
    res_r0 = verify_c_iso_r0_eq_4_mod_p_split()
    res_mod10007 = verify_mod_10007_minors_and_unit_pivots() if not args.fast else {"skipped_in_fast_mode": True}
    res_a = verify_theorem_a_orbit_rigidity(include_full_6var=not args.fast)
    res_fib = verify_key_fibers() if not args.fast else {"skipped_in_fast_mode": True}
    res_lift = verify_fiber_lifting_joint_eigenspaces() if not args.fast else {"skipped_in_fast_mode": True}
    res_ti15 = verify_char0_T_pmi_15_over_Qi() if not args.fast else {"skipped_in_fast_mode": True}
    res_sneaky = verify_five_curve_H_sneaky_exclusions() if not args.fast else {"skipped_in_fast_mode": True}
    res_ciso141 = verify_char0_C_iso_141_over_K() if args.full_ciso_char0 else {"skipped_without_flag": True}
    summary = {
        "probe": 1700,
        "theorem_a": res_a,
        "split_dipole": res_split,
        "weighted_bound_and_c_iso": res_deg,
        "c_iso_gamma_field": res_gam,
        "c_iso_r0_eq_4_mod_p_split": res_r0,
        "mod_10007_minors_and_unit_pivots": res_mod10007,
        "key_fibers": res_fib,
        "fiber_lifting": res_lift,
        "char0_T_pmi_15_Qi": res_ti15,
        "five_curve_H_sneaky_exclusions": res_sneaky,
        "char0_C_iso_141_K": res_ciso141,
        "total_sec": round(time.monotonic() - t0, 2),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
