"""Exact Macaulay row certificates for the ternary midpoint quartic. Offline replay."""

from __future__ import annotations
import importlib
import itertools
import json
import os
import subprocess
import tempfile
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.utilities.iterables import multiset_permutations

old = importlib.import_module("analysis.953_astra_nielsen_okamura_all_dims")
ROOT = old.ROOT
OUT = ROOT / "analysis/results/probe_954_astra_nielsen_okamura_d3_closer"
RAW = OUT / "probe_954_results.json"
LEAN = ROOT / "lean/AstraNielsenOkamuraD3Closer954.lean"
NOTE = "atlas/notebooks/cluster_76_nielsen_okamura_d3_closer.md"
DOS = "insights/PROBE_954_NIELSEN_OKAMURA_D3_CLOSER_2026_12_11.md"
TRI = old.triples
QUART = list(itertools.combinations_with_replacement(range(3), 4))
A, B, C, D = VARIABLES = sp.symbols("a b c d")
NAMES = [
    "simpleB",
    "simpleD",
    "odd",
    "axial",
    "threefold",
    "splitB",
    "splitC",
    "squares",
]


def null_symbol(values):
    """Lower output and raise the contracted slot with g^ij = [i+j=2]."""

    def idx(*word):
        return TRI.index(tuple(sorted(word)))

    matrix = sp.zeros(45, 30)
    for i in range(3):
        for row, quartic in enumerate(QUART):
            for a, b, c, d in multiset_permutations(quartic):
                for j in range(3):
                    for direction, col, value in (
                        (a, idx(2 - j, b, c), 2 * values[idx(i, d, j)]),
                        (2 - j, idx(i, c, d), 5 * values[idx(j, a, b)]),
                        (a, idx(i, b, 2 - j), -4 * values[idx(j, c, d)]),
                    ):
                        matrix[i * 15 + row, direction * 10 + col] += value
    return matrix


@lru_cache(None)
def monomials(weight):
    """Monomials of weights 2,3,4,5, packed in four base-32 digits."""
    return tuple(
        i + 32 * j + 1024 * k + 32768 * ((weight - 2 * i - 3 * j - 4 * k) // 5)
        for i in range(weight // 2 + 1)
        for j in range((weight - 2 * i) // 3 + 1)
        for k in range((weight - 2 * i - 3 * j) // 4 + 1)
        if (weight - 2 * i - 3 * j - 4 * k) % 5 == 0
    )


def encode(matrix):
    return [
        [
            (j, sum(e * 32**i for i, e in enumerate(m)), int(c))
            for j in range(30)
            for m, c in sp.Poly(matrix[r, j], *VARIABLES).terms()
            if c
        ]
        for r in range(45)
    ]


def certificate(mode):
    """Find triangular consequences with nonvanishing leading multipliers.

    A sparse echelon basis retains the original polynomial-row multipliers.
    Each elimination ignores only jet coordinates proved zero earlier.
    """
    univariate = mode in ("axial", "splitC")
    ordinary = mode in ("threefold", "splitB")
    values = [0, 1, 0, 0, A, B, -2 * A, -2 * B, C, D]
    if mode == "threefold":
        values = [1, 0, 0, 0, B, 0, A - 2 * B, 0, 0, 1]
    if mode == "odd":
        values = [0, 1, 0, 0, A, 0, -2 * A, 0, A * A + C, 0]
    if mode == "splitB":
        matrix = old.previous.obstruction(3, [1 - B, A, 0, B, 0, 0, -A, 0, 0, 1])
    elif mode == "splitC":
        matrix = old.previous.obstruction(3, [1 - A, 0, 0, A, 0, 0, 0, 0, 0, 1])
    elif mode == "axial":
        matrix = old.previous.obstruction(
            3, [{(0, 0, 2): 1, (1, 1, 2): 1, (2, 2, 2): A}.get(k, 0) for k in TRI]
        )
    else:
        matrix = null_symbol(values)
    table = encode(matrix)
    rshift = [1 + r // 15 + sum(QUART[r % 15]) for r in range(45)]
    cshift = [j // 10 + sum(TRI[j % 10]) for j in range(30)]
    alive = set(range(30))
    cert = []
    for degree in range(21):
        multiples = [
            (r, u)
            for r in range(45)
            for u in (
                range(degree)
                if univariate
                else [i + 32 * j for i in range(degree) for j in range(degree - i)]
                if ordinary
                else monomials(degree - rshift[r])
            )
        ]
        if not multiples:
            continue
        keys = sorted(
            {(j, m + u) for r, u in multiples for j, m, v in table[r] if j in alive}
        )
        indices = {k: i for i, k in enumerate(keys)}
        rows = [
            {indices[j, m + u]: v for j, m, v in table[r] if j in alive}
            for r, u in multiples
        ]
        targets = []
        for j in sorted(alive):
            if ordinary:
                targets.extend((j, [(k, 1)]) for k in range(degree + 1))
            elif univariate:
                for k in range(degree // 2 + 1):
                    targets.append(
                        (
                            j,
                            [
                                (i, int(v))
                                for (i,), v in sp.Poly(
                                    (A * (A - (1 if mode == "splitC" else 3))) ** k, A
                                ).terms()
                            ],
                        )
                    )
            else:
                for u in monomials(degree - cshift[j]):
                    if (
                        (mode == "simpleB" and u % 32 == 0 and u < 1024)
                        or (mode == "simpleD" and u % 32768 == 0)
                        or (mode == "odd" and u < 32768 and (u // 32) % 32 == 0)
                    ):
                        targets.append((j, [(u, 1)]))
        targets = [(j, t) for j, t in targets if all((j, m) in indices for m, v in t)]
        if not targets:
            continue
        # A transposed augmented system solves all candidate RHSs together.
        n = len(rows)
        data = {i: {} for i in range(len(keys))}
        for k, row in enumerate(rows):
            for i, v in row.items():
                data[i][k] = sp.ZZ(v)
        for k, (j, t) in enumerate(targets):
            for m, v in t:
                data[indices[j, m]][n + k] = sp.ZZ(v)
        from sympy.polys.matrices import DomainMatrix

        mat = DomainMatrix(data, (len(keys), n + len(targets)), sp.ZZ)
        # Only reduce the coefficient columns; appended RHS pivots can mix
        # inconsistent RHSs. Consistent columns vanish in every residual row.
        echelon, den, piv = mat.rref_den()
        rr = echelon.to_sparse().rep
        for k, (j, t) in enumerate(targets):
            if j not in alive or any(
                rr.get(i, {}).get(n + k, 0) for i, p in enumerate(piv) if p >= n
            ):
                continue
            weights = [
                (*multiples[p], int(rr[i][n + k]))
                for i, p in enumerate(piv)
                if p < n and rr.get(i, {}).get(n + k, 0)
            ]
            from math import gcd

            common = gcd(int(den), *(v for r, u, v in weights))
            weights = [(r, u, v // common) for r, u, v in weights]
            target = [(m, v * int(den) // common) for m, v in t]
            # Independent integer replay, before dropping the next column.
            accum = {}
            for r, u, w in weights:
                for col, m, v in table[r]:
                    if col in alive:
                        accum[col, m + u] = accum.get((col, m + u), 0) + w * v
            assert {key: v for key, v in accum.items() if v} == {
                (j, m): v for m, v in target
            }
            cert.append(dict(col=j, degree=degree, target=target, rows=weights))
            alive.remove(j)
        if not alive:
            return cert
    raise ArithmeticError((mode, alive))


def trace_chart(t, u, p, q, r, s):
    """Unit trace along x; transverse x-slice diagonal with entries t±u."""
    return [1 - 2 * t, -p - r, -q - s, t + u, 0, t - u, p, q, r, s]


@lru_cache(None)
def trace_pencil():
    origin = sp.Matrix(trace_chart(0, 0, 0, 0, 0, 0))
    directions = [sp.Matrix(trace_chart(*v)) - origin for v in sp.eye(6).tolist()]
    L = lambda v: old.previous.obstruction(3, list(v))
    lead, *others = map(L, directions)
    rows = list(lead.T.rref()[1])
    assert len(rows) == 30
    left = lead[rows, :].inv()
    rest = sorted(set(range(45)) - set(rows))
    return lead, L(origin), others, rows, rest, left


def fiber(base):
    """Minimal polynomial on the largest invariant subspace in ker E."""
    lead, constant, others, rows, rest, left = trace_pencil()
    M = constant + sum(
        (v * z for v, z in zip(base, others, strict=True)), sp.zeros(45, 30)
    )
    T = -left * M[rows, :]
    E = M[rest, :] + lead[rest, :] * T
    K = sp.eye(30)
    ranks = []
    while K.cols:
        vectors = (E * K).nullspace()
        ranks.append(30 - len(vectors))
        if len(vectors) == K.cols:
            break
        if not vectors:
            K = sp.zeros(30, 0)
            break
        K = K * sp.Matrix.hstack(*vectors)
        # Next equations require ET^k on the surviving subspace.
        E = E * T
    t = sp.Symbol("t")
    if not K.cols:
        return dict(
            base=list(map(str, base)), ranks=ranks, minimal="1", characteristic="1"
        )
    piv = list(K.T.rref()[1])
    restricted = K[piv, :].inv() * (T * K)[piv, :]
    assert T * K == K * restricted
    powers = [sp.eye(K.cols)]
    for k in range(1, K.cols + 1):
        powers.append(restricted * powers[-1])
        rel = sp.Matrix.hstack(*(m.reshape(K.cols**2, 1) for m in powers)).nullspace()
        if rel:
            break
    coeff = rel[0] / rel[0][-1]
    return dict(
        base=list(map(str, base)),
        ranks=ranks,
        minimal=str(sp.factor(sum(v * t**i for i, v in enumerate(coeff)))),
        characteristic=str(sp.factor(restricted.charpoly(t).as_expr())),
    )


def modular_profile():
    """Batched exact elimination for pencils. A 30-row observability minor
    excludes an entire algebraic-closure fiber, including all p values of t.
    """
    from collections import Counter
    import time, platform

    lead, const, dirs, rows, rest, left = trace_pencil()

    def reduce(M, p):
        return np.array(
            [int(x.p) * pow(int(x.q), -1, p) % p for x in M], dtype=np.int64
        ).reshape(M.shape)

    result = {}
    for p in [101, 1009]:
        rng = np.random.default_rng(954)
        u = rng.integers(0, p, (512, 5), dtype=np.int64)

        def batch(params):
            M = (
                reduce(const, p)
                + np.einsum(
                    "bi,ijk->bjk", params, np.stack([reduce(x, p) for x in dirs])
                )
            ) % p
            T = (-reduce(left, p) @ M[:, rows]) % p
            E = (M[:, rest] + reduce(lead[rest, :], p) @ T) % p
            O = np.concatenate([E, (E @ T) % p, ((E @ T) % p @ T) % p], axis=1)
            count = np.zeros(len(O), dtype=int)
            ix = np.arange(len(O))
            inv = np.array([0] + [pow(k, -1, p) for k in range(1, p)], dtype=np.int64)
            for col in range(30):
                eligible = (O[:, :, col] != 0) & (np.arange(45) >= count[:, None])
                found = eligible.any(axis=1)
                pivot = np.where(found, eligible.argmax(axis=1), count)
                O[ix, count], O[ix, pivot] = O[ix, pivot].copy(), O[ix, count].copy()
                v = O[ix, count].copy()
                scale = inv[v[:, col]]
                fac = (O[:, :, col] * scale[:, None]) % p
                fac *= np.arange(45) > count[:, None]
                O = (O - fac[:, :, None] * v[:, None, :]) % p
                count += found
            return count

        batch(u[:8])
        start = time.monotonic()
        ranks = np.concatenate([batch(block) for block in np.array_split(u, 16)])
        structured = np.array(
            list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64
        )
        grid_ranks = np.concatenate(
            [batch(block) for block in np.array_split(structured, 9)]
        )
        result[str(p)] = dict(
            structured_samples=len(structured),
            structured_unresolved=structured[grid_ranks < 30].tolist(),
            base_samples=len(u),
            seed=954,
            rank_histogram={str(k): v for k, v in Counter(map(int, ranks)).items()},
            unresolved_bases=u[ranks < 30].tolist(),
            seconds=time.monotonic() - start,
            hardware=platform.machine(),
            arithmetic="int64 residues; 32 pencils per batch",
        )
    return result


def continuation():
    """80-digit Gauss–Newton in a fixed nonzero minor chart near the trace orbit."""
    import mpmath as mp

    lead, M, dirs, _, _, _ = trace_pencil()
    full = [lead, *dirs]
    t0 = sp.Rational(1, 5)
    ref = M + t0 * lead
    rows = list(ref.T.rref()[1])
    cols = list(ref.rref()[1])
    (f,) = set(range(30)) - set(cols)

    def mm(m):
        return mp.matrix(
            [[mp.mpf(int(x.p)) / int(x.q) for x in m.row(i)] for i in range(m.rows)]
        )

    with mp.workdps(80):
        directions = list(map(mm, full))
        const = mm(M)
        x = mp.matrix(
            [
                mp.mpf("0.204"),
                mp.mpf("0.006"),
                -mp.mpf("0.004"),
                mp.mpf("0.003"),
                mp.mpf("0.005"),
                -mp.mpf("0.002"),
            ]
        )
        records = []
        start = list(map(str, x))
        for _ in range(12):
            a = const + sum(
                (v * d for v, d in zip(x, directions, strict=True)), mp.zeros(45, 30)
            )
            inv = mp.inverse(mp.matrix([[a[i, j] for j in cols] for i in rows]))
            j = mp.matrix(30, 1)
            j[f] = 1
            y = inv * mp.matrix([-a[i, f] for i in rows])
            for i, val in zip(cols, y, strict=True):
                j[i] = val
            residual = a * j
            records.append(mp.nstr(mp.norm(residual), 12))
            if mp.norm(residual) < mp.mpf("1e-67"):
                break
            jac = mp.matrix(45, 6)
            for k, d in enumerate(directions):
                v = d * j
                dy = inv * mp.matrix([-v[i] for i in rows])
                dj = mp.zeros(30, 1)
                for i, val in zip(cols, dy, strict=True):
                    dj[i] = val
                jac[:, k] = v + a * dj
            x += mp.lu_solve(jac.T * jac, -jac.T * residual)
        assert mp.norm(x - mp.matrix([mp.mpf(1) / 5, 0, 0, 0, 0, 0])) < mp.mpf("1e-65")
    cok = sp.Matrix.hstack(*ref.T.nullspace()).T
    differential = cok * sp.Matrix.hstack(*(d * ref.nullspace()[0] for d in full))
    piv = list(differential.T.rref()[1])
    return dict(
        dps=80,
        start=start,
        residual_norms=records,
        target="trace cubic",
        normal_rank=len(piv),
        transverse_minor=str(differential[piv, :].det()),
    )


def cube_boundary():
    """Transverse rows of S vanish. A quartic square and pure powers
    successively remove the eight free coordinates of a pure cube.
    """
    from sympy.polys.matrices import DomainMatrix

    field = [1] + [0] * 9
    symbol = old.previous.obstruction(3, field)
    kernels = symbol.nullspace()
    free = [next(i for i, v in enumerate(j) if v) for j in kernels]
    assert all(j == sp.eye(30)[:, i] for j, i in zip(kernels, free, strict=True))
    variables = sp.symbols("z:8")
    jet = sp.Matrix.hstack(*kernels) * sp.Matrix(variables)
    projected = {}
    for w in range(3):
        rhs = old.previous.obstruction(3, list(jet[10 * w : 10 * w + 10])) * jet
        for i in range(45):
            if symbol[i, :].is_zero_matrix and rhs[i] != 0:
                projected[45 * w + i] = rhs[i].expand()
    killed = {}
    stages = []
    for target, new in [((variables[6] ** 2 + variables[7] ** 2) ** 2, [6, 7])] + [
        (variables[i] ** k, [i])
        for i, k in [(4, 3), (3, 3), (5, 3), (2, 2), (0, 2), (1, 2)]
    ]:
        degree = sp.Poly(target, *variables).total_degree()
        active = [x for x in variables if x not in killed]
        cols = []
        rhs = []
        labels = []

        def code(exps):
            return sum(int(e) * 8**i for i, e in enumerate(exps))

        def terms(expr):
            return {code(e): int(v) for e, v in sp.Poly(expr, *variables).terms() if v}

        for word in itertools.combinations_with_replacement(active, degree - 2):
            multiplier = sp.prod(word)
            for row, expr in projected.items():
                coeff = terms(expr.subs(killed) * multiplier)
                if coeff:
                    cols.append(coeff)
                    labels.append((row, next(iter(terms(multiplier)))))
        target_coeff = terms(target)
        keys = sorted(set(target_coeff).union(*cols))
        idx = {k: i for i, k in enumerate(keys)}
        for col in [*cols, target_coeff]:
            rhs.append({idx[k]: sp.ZZ(v) for k, v in col.items()})
        mat = DomainMatrix(
            {i: r for i, r in enumerate(rhs)}, (len(rhs), len(keys)), sp.ZZ
        ).transpose()
        rr, den, piv = mat.rref_den()
        assert len(cols) not in piv
        e = rr.to_Matrix()
        weights = [(*labels[j], int(e[i, -1])) for i, j in enumerate(piv) if e[i, -1]]
        stages.append(
            dict(
                kill=new,
                target=sorted((k, v * int(den)) for k, v in target_coeff.items()),
                rows=weights,
            )
        )
        killed.update({variables[i]: 0 for i in new})
    return dict(
        free=free,
        rank=30 - len(free),
        quadrics={str(k): str(v) for k, v in projected.items()},
        stages=stages,
    )


def separated_search(starts=96):
    from scipy.optimize import least_squares

    eye = np.eye(3)
    traceless = np.array(
        [np.diag([1, -1, 0]) / np.sqrt(2), np.diag([1, 1, -2]) / np.sqrt(6)]
        + [
            (np.outer(eye[i], eye[j]) + np.outer(eye[j], eye[i])) / np.sqrt(2)
            for i, j in [(0, 1), (0, 2), (1, 2)]
        ]
    )
    index = [TRI.index(tuple(sorted(t))) for t in itertools.product(range(3), repeat=3)]
    basis = np.array(
        [
            np.asarray(old.previous.obstruction(3, c), dtype=float)
            for c in np.eye(10, dtype=int).tolist()
        ]
    )

    def matrix(c):
        return np.einsum("a,aij->ij", c, basis)

    def metrics(c):
        t = c[index].reshape(3, 3, 3)
        t = t / np.linalg.norm(t)
        tr = np.einsum("ijj->i", t)
        norm = np.linalg.norm(tr)
        axis = tr / max(norm, 1e-100)
        plane = eye - np.outer(axis, axis)
        w = np.einsum("i,jk->ijk", axis, plane)
        w = w + w.transpose(1, 2, 0) + w.transpose(2, 0, 1)
        comm = (
            (t[:, None] @ traceless - traceless @ t[:, None])
            .transpose(0, 2, 3, 1)
            .reshape(-1, 5)
        )
        return [
            float(np.linalg.svd(t.reshape(3, 9), compute_uv=False)[-1]),
            float(norm),
            float(np.linalg.svd(comm, compute_uv=False)[-1]),
            float(np.linalg.norm(t - w * np.sum(w * t) / max(np.sum(w * w), 1e-100))),
        ]

    def fun(x):
        return np.r_[matrix(x[:10]) @ x[10:], x[:10] @ x[:10] - 1, x[10:] @ x[10:] - 1]

    def jac(x):
        c, j = x[:10], x[10:]
        return np.block(
            [
                [(basis @ j).T, matrix(c)],
                [2 * c[None, :], np.zeros((1, 30))],
                [np.zeros((1, 10)), 2 * j[None, :]],
            ]
        )

    rng = np.random.default_rng(954)
    records = []
    lower = [0.15, 0.3, 0.15, 0.25]
    while len(records) < starts:
        c = rng.normal(size=10)
        c /= np.linalg.norm(c)
        margin = metrics(c)
        if any(x < minimum for x, minimum in zip(margin, lower, strict=True)):
            continue
        j = np.linalg.svd(matrix(c), full_matrices=False)[2][-1]
        fit = least_squares(fun, np.r_[c, j], jac=jac, method="lm", max_nfev=200)
        ep = fit.x[:10] / np.linalg.norm(fit.x[:10])
        flat = ep[index].reshape(3, 3, 3)[:, [0, 0, 0, 1, 1, 2], [0, 1, 2, 1, 2, 2]]
        records.append(
            dict(
                start=c.tolist(),
                initial_margins=margin,
                c=ep.tolist(),
                sigma_min=float(np.linalg.svd(matrix(ep), compute_uv=False)[-1]),
                support_min=float(np.linalg.svd(flat, compute_uv=False)[-1]),
            )
        )
    return dict(
        seed=954,
        thresholds=lower,
        diagnostics=old.search_diagnostics(records),
        endpoints=records,
    )


def grid_lifts(profiles):
    candidates = set.intersection(
        *[set(map(tuple, r["structured_unresolved"])) for r in profiles.values()]
    )
    results = []
    t = sp.Symbol("t")
    for base in sorted(candidates):
        record = fiber(base)
        polynomial = sp.Poly(sp.sympify(record["minimal"]), t)
        roots = sp.roots(polynomial.as_expr(), t)
        assert sum(roots.values()) == polynomial.degree()
        record["points"] = []
        for root in roots:
            field = trace_chart(root, *base)
            slices = [
                sp.Matrix(3, 3, lambda j, k: field[TRI.index(tuple(sorted((i, j, k))))])
                for i in range(3)
            ]
            support = sp.Matrix.hstack(*(z.reshape(9, 1) for z in slices)).rank()
            X = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"x{min(i, j)}{max(i, j)}"))
            comm = sp.Matrix.vstack(
                *[(X * z - z * X).reshape(9, 1) for z in slices]
            ).jacobian(sorted(X.free_symbols, key=str))
            codim = comm.rank()
            kernel = old.previous.obstruction(3, field).nullspace()
            point = dict(
                t=str(root),
                support=support,
                commutant_dimension=6 - codim,
                nullity=len(kernel),
            )
            if support == 3 and codim == 5:
                assert base == (0, 0, 0, 0, 0) and root in [
                    sp.Rational(1, 2),
                    sp.Rational(1, 5),
                ]
                point["square_witness"] = old.square_witness(field, kernel)
                assert point["square_witness"]
            record["points"].append(point)
        results.append(record)
    return results


def isolation(t):
    lead, constant, others, _, _, _ = trace_pencil()
    directions = [lead, *others]
    scale = int(t.q)
    value = (constant + t * lead) * scale
    (omit,) = set(range(30)) - set(value.rref()[1])
    cols = [i for i in range(30) if i != omit]

    def integral(z):
        return z * sp.ilcm(*[v.q for v in z])

    j = integral(value.nullspace()[0])
    symbol = value[:, cols].row_join(sp.Matrix.hstack(*(u * j for u in directions)))
    # Chart parameters increment the integer-scaled field.
    ker = symbol.nullspace()
    piv = list(symbol.rref()[1])
    rows = list(symbol.T.rref()[1])
    det = symbol[rows, piv].to_DM().det()
    record = dict(
        t=str(t),
        scale=scale,
        free_coordinate=omit,
        jet=list(map(int, j)),
        pivot_rows=rows,
        pivot_cols=piv,
        determinant=str(det),
        rank=len(rows),
    )
    if ker:
        z = integral(ker[0])
        dj = sp.zeros(30, 1)
        for i, v in zip(cols, z[:29], strict=True):
            dj[i] = v
        quadratic = (
            sum(
                (v * u for v, u in zip(z[29:], directions, strict=True)),
                sp.zeros(45, 30),
            )
            * dj
        )
        y = next(integral(y) for y in symbol.T.nullspace() if (y.T * quadratic)[0])
        record.update(
            tangent=list(map(int, z)),
            left=list(map(int, y)),
            quadratic_pairing=int((y.T * quadratic)[0]),
        )
    return record


def homogeneous_powers(n, degree):
    if n == 1:
        return [(degree,)]
    return [
        (i, *v)
        for i in range(degree + 1)
        for v in homogeneous_powers(n - 1, degree - i)
    ]


def macaulay_matrix(coefficients, degree):
    """Rows are monomial multiples; columns are degree-d monomials times jet slots."""
    n = len(coefficients)
    src = homogeneous_powers(n, degree - 1)
    dest = homogeneous_powers(n, degree)
    idx = {v: i for i, v in enumerate(dest)}
    matrix = np.zeros((45 * len(src), 30 * len(dest)), dtype=np.float64)
    for k, coefficient in enumerate(coefficients):
        block = np.asarray(coefficient, dtype=np.float64)
        for i, power in enumerate(src):
            v = list(power)
            v[k] += 1
            j = idx[tuple(v)]
            matrix[45 * i : 45 * i + 45, 30 * j : 30 * j + 30] = block
    return matrix


def determinant_mod_101(matrix):
    """Panel-pivoted Schur complements. Products of at most 64 integer
    residues stay below 2^53, so binary64 GEMM is exact at each boundary."""
    p = 101
    M = matrix % p
    det = 1
    while len(M):
        width = min(64, len(M))
        order = np.arange(len(M))
        panel = M[:, :width].copy()
        for k in range(width):
            nz = np.flatnonzero(panel[k:, k])
            if not len(nz):
                return 0
            i = k + int(nz[0])
            if i != k:
                panel[[i, k]] = panel[[k, i]]
                order[[i, k]] = order[[k, i]]
                det = -det
            pivot = int(panel[k, k])
            det = (det * pivot) % p
            factors = (panel[k + 1 :, k : k + 1] * pow(pivot, -1, p)) % p
            panel[k + 1 :, k + 1 :] = (
                panel[k + 1 :, k + 1 :] - factors * panel[k, k + 1 :]
            ) % p
        if width == len(M):
            break
        M = M[order]
        # Use the same ordered pivot rows for inversion. Small panel Gauss–Jordan
        # never needs another swap, since the leading principal minors are units.
        G = np.column_stack([M[:width, :width], np.eye(width)])
        for k in range(width):
            row = (G[k] * pow(int(G[k, k]), -1, p)) % p
            G = (G - G[:, k : k + 1] * row) % p
            G[k] = row
        factor = (M[width:, :width] @ G[:, width:]) % p
        M = (M[width:, width:] - factor @ M[:width, width:]) % p
    return int(det % p)


def dimension_bound():
    import time, platform

    A, B, ds, *_ = trace_pencil()
    directions = [[1, 0, 0, 0, 0, 0], [-1, 3, 2, -3, 0, 3], [0, 1, -1, -3, 3, -3]]
    top = [
        sum((v * d for v, d in zip(row, [A, *ds], strict=True)), sp.zeros(45, 30))
        for row in directions
    ]
    translated = B + ds[2] + 2 * ds[3] + 3 * ds[4]
    result = dict(
        directions=directions,
        complement=["q", "r", "s"],
        base=[1, 2, 3],
        modulus=101,
        hardware=platform.machine(),
    )
    for name, matrices, deg in [
        ("finite", top, 4),
        ("hypersurface", [translated, *top], 6),
    ]:
        start = time.monotonic()
        M = macaulay_matrix(matrices, deg)
        assembled = time.monotonic()
        det = determinant_mod_101(M)
        assert det != 0
        result[name] = dict(
            shape=list(M.shape),
            degree=deg,
            determinant_mod_101=det,
            setup_seconds=assembled - start,
            elimination_seconds=time.monotonic() - assembled,
        )
    return result


def audit(artifact):
    from crystal_brain.formal import lean_english_roundtrip as english

    rows = []
    for name in [*NAMES, "cube", "isolation", "conic", "dimension"]:
        theorem = "Astra954." + name + "Checked"
        ast = english.declaration(LEAN.read_text(), theorem)
        reading = english.render(ast, True)
        assert english.parse_english(reading) == ast and english.check_compiled(
            artifact, theorem, reading
        )
        rows.append(
            dict(
                module=LEAN.name,
                theorem=theorem,
                english=reading,
                parsed_lean=english.render(ast, False),
                kernel_equal=True,
            )
        )
    return rows


def formal():
    os.environ["ELAN_TOOLCHAIN"] = "leanprover/lean4:v4.36.0"
    os.environ["LEAN_NUM_THREADS"] = "1"
    version = subprocess.check_output(["lean", "--version"], text=True).strip()
    assert "version 4.36.0" in version
    with tempfile.TemporaryDirectory() as tmp:
        artifact = Path(tmp) / (LEAN.stem + ".olean")
        subprocess.run(
            [
                "lean",
                "-j",
                "1",
                "-DwarningAsError=true",
                "-o",
                str(artifact),
                LEAN.name,
            ],
            cwd=LEAN.parent,
            check=True,
        )
        subprocess.run(
            ["leanchecker", "--fresh", LEAN.stem],
            cwd=LEAN.parent,
            env={**os.environ, "LEAN_PATH": tmp},
            check=True,
        )
        rows = audit(artifact)
    return dict(
        version=version,
        source_sha256=sha256(LEAN.read_bytes()).hexdigest(),
        warning_as_error=True,
        leanchecker_fresh=True,
    ), rows


def cards(results):
    from crystal_brain.formal.discovery_atlas import validate

    card = dict(
        id="probe-954-real-harmonic-ternary-rank-drop",
        title="The two harmonic ternary rank-drop orbits",
        date="2026-12-11",
        cluster="76 · Ternary midpoint rigidity",
        probe_id=954,
        tier="B",
        status="PROVED_LEAN",
        manuscript_readiness="ATLAS_ONLY",
        plain_english_summary="Only the binary harmonic cubic and XYZ lose rank among real nonzero harmonic ternary cubics, up to rotation and scale. Both force the first derivative to vanish. The axial family and nonaxial threefold-symmetric family are also rigid at the shared-Hessian test.",
        significance_assessment="An exact classification on the entire real harmonic locus extends the earlier isotropic-Gram calculation. The finite algebraic and Hessian certificates are kernel-checked. The null-cone covering and real orbit arguments are written proofs. The general nonharmonic chart and the dimension-three conjecture remain open.",
        tier_reason="A weighted polynomial-module elimination, singular boundary certificates, and exact local obstructions.",
        upgrade_wedge="Factor the three-base resultant, remove extraneous components and test real joint eigenjets on the remaining surface.",
        proof_boundary=dict(
            lean_certified=[
                "Marked-chart coefficient identities and triangular kernel eliminations, axial and threefold pencil eliminations, four representative rank and shared-Hessian square witnesses, pure-cube real-radical identities, split-cubic rank classification, local incidence rank and curvature witnesses, and projective slice exclusion certificates modulo 101."
            ],
            exact_python_or_interval=[
                "The conic covering, real orbit descent and isolation argument are written in the notebook. Rational minimal polynomials and modular rank certificates decide 243 entire rational-base pencils. Two integer Macaulay determinants give a global dimension bound of two in the nonharmonic trace chart."
            ],
            numerical_only=[
                "Separated unit-sphere incidence searches and 80-digit continuation to the trace orbit."
            ],
            still_open=[
                "Global component decomposition and real shared-Hessian feasibility in the remaining nonharmonic indecomposable chart. No integration theorem or counterexample in dimension three."
            ],
        ),
        links=dict(
            lean=str(LEAN.relative_to(ROOT)),
            script=str(Path(__file__).resolve().relative_to(ROOT)),
            tests="tests/test_954_nielsen_okamura_d3_closer.py",
            notebook=NOTE,
            dossier=DOS,
        ),
        kernel_checked_english=[
            dict(r, source=str(RAW.relative_to(ROOT)), array="audit")
            for r in results["audit"]
        ],
    )
    validate(card)
    return [card]


def rank_one_obstruction(field):
    """Squared distance from the quadratic column to the shared-Hessian image.
    On corank one this single scalar tests every nonzero first jet."""
    L = old.previous.obstruction(3, field)
    (j,) = L.nullspace()
    pairs = list(itertools.combinations_with_replacement(range(3), 2))
    blocks = []
    rhs = []
    for w in range(3):
        embed = sp.zeros(30, 60)
        for v in range(3):
            pos = pairs.index(tuple(sorted((w, v)))) * 10
            embed[10 * v : 10 * v + 10, pos : pos + 10] = sp.eye(10)
        blocks.append(L * embed)
        rhs.append(old.previous.obstruction(3, list(j[w * 10 : w * 10 + 10])) * j)
    S = sp.Matrix.vstack(*blocks)
    q = sp.Matrix.vstack(*rhs)
    piv = list(S.to_DM().rref()[1])
    U = S[:, piv]
    G = U.T * U
    rhs = U.T * q
    h = G.inv(method="DM") * rhs
    residual = q - U * h
    assert U.T * residual == sp.zeros(len(piv), 1)
    return dict(
        hessian_rank=len(piv),
        squared_distance=str(residual.dot(residual)),
        jet=list(map(str, j)),
    )


def representatives():
    reps = json.loads(old.RAW.read_text())["representatives"]
    out = {}
    for name in ["binary_harmonic", "xyz", "axial", "trace"]:
        field = list(map(sp.Rational, reps[name]["cubic"]))
        record = old.previous.ternary_prolongation(field)
        kernel = [sp.Matrix(list(map(sp.Rational, row))) for row in record["jet_basis"]]
        record["square_witness"] = old.square_witness(field, kernel)
        assert record["square_witness"]
        if len(kernel) == 1:
            record["rank_one_obstruction"] = rank_one_obstruction(field)
        out[name] = dict(field=list(map(str, field)), **record)
    return out


def research_results():
    profile = modular_profile()
    return dict(
        dimension_bound=dimension_bound(),
        certificates={n: certificate(n) for n in NAMES if n != "squares"},
        pure_cube=cube_boundary(),
        representatives=representatives(),
        modular=profile,
        integer_grid=grid_lifts(profile),
        isolation=[isolation(sp.Rational(1, d)) for d in [2, 5]],
        search=separated_search(),
        continuation=continuation(),
        generic_control=fiber([1, 2, 3, 4, 5]),
        pencil_pivot_rows=trace_pencil()[3],
    )


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run-cpu", action="store_true")
    args = parser.parse_args()
    if args.dry_run_cpu:
        assert fiber([0] * 5)["minimal"] == "t*(2*t - 1)*(5*t - 1)/10"
        assert len(certificate("odd")) == 30
        return
    results = research_results()
    results["formal"], results["audit"] = formal()
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.write_text(json.dumps(results, indent=2) + "\n")
    (OUT / "atlas_cards.json").write_text(json.dumps(cards(results), indent=2) + "\n")


if __name__ == "__main__":
    main()
