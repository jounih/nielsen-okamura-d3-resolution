"""Offline exact symbol calculations and reproducible ternary incidence search."""

import importlib
import json
import os
import subprocess
import tempfile
from hashlib import sha256
from pathlib import Path
from itertools import combinations_with_replacement
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis/results/probe_953_astra_nielsen_okamura_all_dims"
RAW = OUT / "probe_953_results.json"
LEAN = ROOT / "lean/AstraNielsenOkamuraAllDims953.lean"
previous = importlib.import_module(
    "analysis.951_astra_nielsen_okamura_rigidity_conjecture"
)
triples = list(combinations_with_replacement(range(3), 3))


def search(starts=512):
    # Unit incidence minimization: min over unit j of |L(c)j| is sigma_min.
    basis = np.array(
        [
            np.asarray(previous.obstruction(3, v), dtype=float)
            for v in np.eye(10, dtype=int).tolist()
        ]
    )
    rng = np.random.default_rng(953)
    records = []

    def symbol(c):
        return np.einsum("a,aij->ij", c, basis)

    def residual(x):
        c, j = x[:10], x[10:]
        return np.r_[symbol(c) @ j, c @ c - 1, j @ j - 1]

    def jac(x):
        c, j = x[:10], x[10:]
        return np.block(
            [
                [(basis @ j).T, symbol(c)],
                [2 * c[None, :], np.zeros((1, 30))],
                [np.zeros((1, 10)), 2 * j[None, :]],
            ]
        )

    for _ in range(starts):
        c = rng.normal(size=10)
        c /= np.linalg.norm(c)
        j = np.linalg.svd(symbol(c), full_matrices=False)[2][-1]
        fit = least_squares(residual, np.r_[c, j], jac=jac, method="lm", max_nfev=150)
        c = fit.x[:10] / np.linalg.norm(fit.x[:10])
        s = np.linalg.svd(symbol(c), compute_uv=False)
        flatten = np.array(
            [
                [
                    c[triples.index(tuple(sorted((i, *p))))]
                    for p in combinations_with_replacement(range(3), 2)
                ]
                for i in range(3)
            ]
        )
        records.append(
            dict(
                c=c.tolist(),
                sigma_min=float(s[-1]),
                support_min=float(np.linalg.svd(flatten, compute_uv=False)[-1]),
                evaluations=fit.nfev,
            )
        )
    return records


def search_diagnostics(endpoints):
    """Necessary rotation-invariant diagnostics, with tolerances kept explicit."""
    from collections import Counter
    from itertools import product

    counts = Counter()
    index = [triples.index(tuple(sorted(k))) for k in product(range(3), repeat=3)]
    for e in endpoints:
        if e["sigma_min"] >= 1e-8:
            counts["above_sigma_cutoff"] += 1
            continue
        if e["support_min"] <= 1e-5:
            counts["near_deficient_support"] += 1
            continue
        t = np.asarray(e["c"])[index].reshape(3, 3, 3)
        trace = np.einsum("ijj->i", t)
        scale = np.linalg.norm(trace)
        if scale < 1e-7:
            gram = np.einsum("ijk,ljk->il", t, t)
            iso = np.linalg.norm(
                gram - np.eye(3) * np.trace(gram) / 3
            ) / np.linalg.norm(gram)
            counts["near_harmonic_isotropic" if iso < 1e-5 else "unassigned"] += 1
            continue
        axis = trace / scale
        plane = np.linalg.svd(axis[None, :])[2][1:]
        eigen, axes = np.linalg.eigh(
            np.einsum("ijk,k,ai,bj->ab", t, axis, plane, plane)
        )
        frame = np.vstack([axes.T @ plane, axis])
        f = np.einsum("ijk,ai,bj,ck->abc", t, frame, frame, frame) / scale
        axial = np.zeros_like(f)
        for i in (0, 1):
            axial[i, i, 2] = axial[i, 2, i] = axial[2, i, i] = 0.5
        if np.linalg.norm(f - axial) < 1e-5:
            counts["near_axial"] += 1
            continue
        # Candidate shape (u.X)^3 + (v.X)Y², u and v perpendicular in XZ.
        # Recover v from its two coefficients and fit the orthogonal cube.
        v = f[[0, 2], 1, 1]
        vnorm = np.linalg.norm(v)
        if vnorm:
            u = np.array([v[1], 0, -v[0]]) / vnorm
            fit = np.einsum("i,j,k->ijk", u, u, u) * np.einsum("ijk,i,j,k", f, u, u, u)
            for i, val in zip((0, 2), v):
                fit[1, 1, i] += val
                fit[1, i, 1] += val
                fit[i, 1, 1] += val
            if np.linalg.norm(fit - f) / np.linalg.norm(f) < 1e-5:
                counts["near_mixed_plus_cube"] += 1
                continue
        counts["unassigned"] += 1
    return dict(counts)


def minor_polynomial(a, b, rows, cols, t):
    """Degree <= n by multilinearity. Exact interpolation at n+1 integers."""
    u, v = a[rows, cols], b[rows, cols]
    n = len(cols)
    diffs = [sp.Integer((u + i * v).to_DM().det()) for i in range(n + 1)]
    polynomial = 0
    falling = 1
    for k in range(n + 1):
        polynomial += diffs[0] * falling / sp.factorial(k)
        diffs = [y - x for x, y in zip(diffs, diffs[1:])]
        falling *= t - k
    return sp.Poly(polynomial, t).as_expr().factor()


def hesse():
    t = sp.Symbol("t")
    a = previous.obstruction(3, [int(len(set(k)) == 1) for k in triples])
    b = previous.obstruction(3, [int(len(set(k)) == 3) for k in triples])
    minors = []
    gcd = None
    for value in (0, 1):
        rows = list((a + value * b).T.to_DM().rref()[1])
        if len(rows) != 30:
            continue
        p = minor_polynomial(a, b, rows, list(range(30)), t)
        minors.append(dict(rows=rows, polynomial=str(p)))
        gcd = p if gcd is None else sp.gcd(gcd, p)
    return dict(minors=minors, gcd=str(sp.factor(sp.Poly(gcd, t).monic().as_expr())))


def harmonic():
    c = [int(k == (0, 0, 0)) - int(k == (0, 1, 1)) for k in triples]
    m = previous.obstruction(3, c)
    kernel = m.nullspace()
    for j in kernel:
        lifts = []
        for w in range(3):
            q = previous.obstruction(3, j[w * 10 : w * 10 + 10]) * j
            solutions = sp.linsolve((m, -q))
            if solutions:
                v = sp.Matrix(next(iter(solutions)))
                lifts.append(v.subs({x: 0 for x in v.free_symbols}))
        if len(lifts) == 3:
            break
    else:
        raise AssertionError("no independent lift")
    # A vector in ker(M) can be added to any lift. Find a fixed pair
    # of components that disagrees in every choice.
    for a, b in combinations_with_replacement(range(3), 2):
        for k in range(10):
            p, q = b * 10 + k, a * 10 + k
            if lifts[a][p] != lifts[b][q] and all(v[p] == v[q] == 0 for v in kernel):
                return dict(
                    c=c,
                    jet=list(map(str, j)),
                    kernel=[list(map(str, v)) for v in kernel],
                    lifts=[list(map(str, v)) for v in lifts],
                    conflict=[a, b, k, str(lifts[a][p]), str(lifts[b][q])],
                )
    raise AssertionError("missing fixed conflict")


def support_blocks():
    blocks = {}
    for d in range(1, 5):
        cub = list(combinations_with_replacement(range(d), 3))
        quart = list(combinations_with_replacement(range(d), 4))
        cols = [
            a * len(cub) + i
            for a in range(d)
            for i, h in enumerate(cub)
            if len(set((a, *h))) == d
        ]
        rows = [
            a * len(quart) + i
            for a in range(d)
            for i, h in enumerate(quart)
            if len(set((a, *h))) == d
        ]
        for active in range(1, d + 1):
            m = previous.obstruction(
                d, [int(len(set(h)) == 1 and h[0] < active) for h in cub]
            )
            block = m[rows, cols]
            pivots = list(block.T.to_DM().rref()[1])
            blocks[f"{d}_{active}"] = dict(
                matrix=block.tolist(), rank=len(pivots), rows=pivots, cols=len(cols)
            )
    return blocks


def moving_binary_block():
    c, d = sp.symbols("c d")
    cubic = [1, 0, c, d]
    quart = list(combinations_with_replacement(range(3), 4))
    cols = [i for i in range(30) if (i // 10 == 2) + triples[i % 10].count(2) == 1]
    rows = [i for i in range(45) if (i // 15 == 2) + quart[i % 15].count(2) == 1]
    block = previous.obstruction(3, [0 if 2 in k else cubic[sum(k)] for k in triples])[
        rows, cols
    ]
    tangent = sp.zeros(10, 8)
    for i, k in enumerate(cols):
        axis, idx = divmod(k, 10)
        triple = triples[idx]
        if axis == 2:
            tangent[i, 4 + sum(triple)] = 1
        else:
            power = sum(v for v in triple if v != 2)
            tangent[i, 2 * axis] = cubic[power]
            tangent[i, 2 * axis + 1] = cubic[power + 1]
    matrix = block * tangent
    return dict(
        rows=rows,
        cols=cols,
        matrix=[[str(sp.expand(x)) for x in matrix.row(i)] for i in range(13)],
        minor=str(sp.factor(matrix[[1, 4, 9], [1, 2, 5]].det())),
        harmonic_generator=[str(v) for v in matrix.subs({c: -1, d: 0}).nullspace()[0]],
    )


def origin_control(field, coords, h):
    jet = previous.midpoint_jet(field, coords, [0] * 3, h)
    return dict(
        coefficients={str(i): list(map(str, v)) for i, v in enumerate(jet, 2)},
        radii=["1/200", "1/400"],
        shots=[
            previous.shooting(field, coords, [0] * 3, h, sp.Rational(1, n), 40)
            for n in (200, 400)
        ],
    )


def shooting_controls():
    coords = sp.symbols("x y z")
    witness = harmonic()
    c = sp.Matrix(witness["c"])
    j = sp.Matrix(list(map(sp.Integer, witness["jet"]))).reshape(3, 10)
    field = c + j.T * sp.Matrix(coords)
    center = [sp.Rational(1, 10), 0, 0]
    h = [1, 2, 1]
    jet = previous.midpoint_jet(list(field), coords, center, h)
    return dict(
        origin=origin_control(list(field), coords, h),
        direction=h,
        center=list(map(str, center)),
        coefficients={str(i): list(map(str, v)) for i, v in enumerate(jet, 2)},
        affine=[
            previous.shooting(list(field), coords, center, h, sp.Rational(1, n), 30)
            for n in (200, 400)
        ],
        radii=["1/200", "1/400"],
        constant=previous.shooting(list(c), coords, center, h, sp.Rational(1, 200), 30),
    )


def pencil_inverse():
    """Left inverse up to 1+2t, with integral rows after clearing denominators."""
    a = previous.obstruction(3, [int(len(set(h)) == 1) for h in triples])
    b = previous.obstruction(3, [int(len(set(h)) == 3) for h in triples])
    z = sp.zeros(30, 45)
    m = sp.Matrix.vstack(a.T.row_join(z), b.T.row_join(a.T), z.row_join(b.T))
    rhs = sp.Matrix.vstack(sp.eye(30), 2 * sp.eye(30), sp.zeros(30))
    echelon, pivots = m.row_join(rhs).to_DM().rref()
    assert max(pivots) < 90
    x = sp.zeros(90, 30)
    echelon = echelon.to_Matrix()
    for i, k in enumerate(pivots):
        x[k, :] = echelon[i, 90:]
    assert m * x == rhs
    scales = [sp.ilcm(*[q.q for q in x.col(i)]) for i in range(30)]
    p = sp.diag(*scales) * x.T
    return a, b, p[:, :45], p[:, 45:], scales


def square_witness(c, kernel):
    """Polynomial identity y*S=0 and y*q(z)=sum z_i² in exact rationals."""
    m = previous.obstruction(3, c)
    deriv_pairs = list(combinations_with_replacement(range(3), 2))
    param_pairs = list(combinations_with_replacement(range(len(kernel)), 2))
    stacked = []
    quadrics = []
    for w in range(3):
        lift = sp.zeros(30, 60)
        for v in range(3):
            start = 10 * deriv_pairs.index(tuple(sorted((w, v))))
            lift[10 * v : 10 * v + 10, start : start + 10] = sp.eye(10)
        stacked.append(m * lift)
        operators = [previous.obstruction(3, j[10 * w : 10 * w + 10]) for j in kernel]
        columns = [
            operators[i] * kernel[j]
            + (operators[j] * kernel[i] if i != j else sp.zeros(45, 1))
            for i, j in param_pairs
        ]
        quadrics.append(sp.Matrix.hstack(*columns))
    shared = sp.Matrix.vstack(*stacked)
    quadratic = sp.Matrix.vstack(*quadrics)
    coef = shared.row_join(quadratic).T
    target = sp.Matrix([0] * 60 + [int(i == j) for i, j in param_pairs])
    ech, piv = coef.row_join(target).to_DM().rref()
    if coef.cols in piv:
        return None
    y = sp.zeros(coef.cols, 1)
    ech = ech.to_Matrix()
    for i, k in enumerate(piv):
        y[k] = ech[i, -1]
    assert coef * y == target
    return {str(i): str(x) for i, x in enumerate(y) if x}


def representatives():
    x, y, z = sp.symbols("x y z")
    forms = {
        "cube": x**3,
        "binary_mixed": 3 * x * y**2,
        "binary_diagonal": x**3 + y**3,
        "binary_generic": x**3 + 6 * x**2 * y + 9 * x * y**2 + 4 * y**3,
        "binary_extra": 2 * x**3 + 3 * x**2 * y - y**3,
        "binary_harmonic": x**3 - 3 * x * y**2,
        "mixed_plus_cube": 3 * x * y**2 + z**3,
        "xyz": 6 * x * y * z,
        "axial": 3 * z * (x * x + y * y),
        "axial_saddle": 3 * z * (x * x - y * y),
        "trace": 3 * z * (x * x + y * y + z * z),
        "fermat": x**3 + y**3 + z**3,
        "oblique_reducible": (x + 2 * y + z)
        * (x * x + 2 * x * z + 2 * y * y + 3 * z * z),
        "real_node": y * y * z - x * x * (x + z),
        "ordinary_cusp": y * y * z - x**3,
        "oblique_cusp": y * y * z - (x + y) ** 3,
        "harmonic_full": x**3 - 3 * x * y * y + 6 * x * y * z + z * (3 * x * x - z * z),
        "hesse_exception": x**3 + y**3 + z**3 - 3 * x * y * z,
    }
    result = {}
    for key, form in forms.items():
        poly = sp.Poly(form, x, y, z)
        c = [
            poly.coeff_monomial(tuple(h.count(i) for i in range(3)))
            / sp.multinomial_coefficients(3, 3)[tuple(h.count(i) for i in range(3))]
            for h in triples
        ]
        m = previous.obstruction(3, c)
        cols = list(m.to_DM().rref()[1])
        rows = list(m.T.to_DM().rref()[1])
        result[key] = dict(
            form=str(form),
            cubic=list(map(str, c)),
            pivot_columns=cols,
            pivot_rows=rows,
            det=str(m[rows, cols].to_DM().det()),
            **previous.ternary_prolongation(c),
        )
        if 0 < result[key]["kernel_dimension"] <= 3:
            basis = [
                sp.Matrix(list(map(sp.Rational, v))) for v in result[key]["jet_basis"]
            ]
            result[key]["shared_sum_of_squares_row"] = square_witness(c, basis)
            assert result[key]["shared_sum_of_squares_row"] is not None
    return result


def mixed_pencil():
    a = previous.obstruction(3, [int(k == (0, 1, 1)) for k in triples])
    b = previous.obstruction(3, [int(k == (2, 2, 2)) for k in triples])
    rows = list((a + b).T.to_DM().rref()[1])
    cols = list((a + b).to_DM().rref()[1])
    (j,) = (a + b).nullspace()
    assert a * j == b * j == sp.zeros(45, 1)
    return dict(
        rows=rows,
        cols=cols,
        kernel=list(map(str, j)),
        minor=str(minor_polynomial(a, b, rows, cols, sp.Symbol("t"))),
        projected_square=str((previous.obstruction(3, j[:10]) * j)[0]),
    )


NOTEBOOK = "atlas/notebooks/cluster_75_nielsen_okamura_all_dims.md"
DOSSIER = "insights/PROBE_953_NIELSEN_OKAMURA_ALL_DIMS_2026_12_11.md"
TEST = "tests/test_953_nielsen_okamura_all_dims.py"
NAMES = [
    "product",
    "null",
    "diagonal",
    "projection",
    "mixedKernel",
    "mixedSquare",
    "support",
    "lift",
    "conflict",
    "hesse",
    "hesseExceptional",
    "hesseNull",
    "peel",
    "coefficients",
    "chart",
    "harmonicGram",
    "generator",
    "normal",
    "normalDet",
    "representatives",
    "radical",
    "blockCoefficients",
    "witnessCoefficients",
]


def formal():
    from crystal_brain.formal import lean_english_roundtrip as english

    os.environ["ELAN_TOOLCHAIN"] = "leanprover/lean4:v4.36.0"
    version = subprocess.check_output(["lean", "--version"], text=True).strip()
    assert "version 4.36.0" in version
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(
            [
                "lean",
                "-DwarningAsError=true",
                "-o",
                str(Path(tmp) / (LEAN.stem + ".olean")),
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
        rows = []
        source = LEAN.read_text()
        artifact = Path(tmp) / (LEAN.stem + ".olean")
        for name in NAMES:
            theorem = "Astra953." + name + "Checked"
            ast = english.declaration(source, theorem)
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
    return dict(
        version=version,
        source_sha256=sha256(LEAN.read_bytes()).hexdigest(),
        warning_as_error=True,
        leanchecker_fresh=True,
    ), rows


def atlas_cards(results):
    from crystal_brain.formal.discovery_atlas import validate

    card = dict(
        id="probe-953-orthogonal-splitting",
        title="Orthogonal cube summands in the Euclidean midpoint quartic",
        cluster="75 · Higher-dimensional midpoint rigidity",
        date="2026-12-11",
        probe_id=953,
        tier="B",
        status="PROVED_LEAN",
        manuscript_readiness="ATLAS_ONLY",
        plain_english_summary="A smooth field consisting of one binary cubic and orthogonal cube summands is rigid in every dimension. The Hesse pencil has one finite exceptional parameter, where a null-direction square eliminates the only first derivative.",
        significance_assessment="Partial rigidity for the supplied conjecture. The finite linear systems and the algebraic projection are kernel-checked. The smooth-field corollaries use the written reduction. The general ternary classification and priority are unverified.",
        tier_reason="Exact support blocks, a polynomial left inverse, a checked kernel obstruction and a mixed-partial incompatibility witness.",
        upgrade_wedge="Decide real shared-Hessian feasibility on the full-support orthogonally indecomposable ternary locus.",
        proof_boundary=dict(
            lean_certified=[
                "Contracted null row and left projection, ten finite support blocks, the radical contraction and one-normal binary block, graded descent, twelve ternary kernel and shared-Hessian sum-of-squares certificates, mixed pencil rows, two independent lifts' conflict and integer Hesse certificates."
            ],
            exact_python_or_interval=[
                "Ternary ranks, nullspaces and shared-Hessian Groebner bases at the recorded representatives. Orthogonal splitting and the smooth constant-rank argument are derived in the notebook."
            ],
            numerical_only=[
                "512 seeded incidence searches and 65-digit finite geodesic shooting."
            ],
            still_open=[
                "All full-support indecomposable real ternary cubics outside the proved strata, unrestricted higher dimensions and an end-to-end formal analytic theorem."
            ],
        ),
        links=dict(
            lean=str(LEAN.relative_to(ROOT)),
            notebook=NOTEBOOK,
            dossier=DOSSIER,
            script=str(Path(__file__).resolve().relative_to(ROOT)),
            tests=TEST,
        ),
        kernel_checked_english=[
            dict(r, source=str(RAW.relative_to(ROOT)), array="audit")
            for r in results["audit"]
        ],
    )
    validate(card)
    return [card]


def remaining_chart(seconds=30, fixed=None, shared=True):
    """Real polynomial feasibility in the normalized critical-axis chart."""
    import time
    import z3

    b, c, p, q, r, s = z3.Reals("b c p q r s")
    jet = list(z3.RealVector("j", 30))
    pairs = list(combinations_with_replacement(range(3), 2))
    hess = [list(z3.RealVector(f"h{i}{j}", 10)) for i, j in pairs]
    slices = [
        [v for j in range(3) for v in hess[pairs.index(tuple(sorted((i, j))))]]
        for i in range(3)
    ]
    unit_symbols = [
        previous.obstruction(3, list(col)) for col in sp.eye(10).columnspace()
    ]
    entries = []
    for mat in unit_symbols:
        entries.append([(i, j, int(val)) for (i, j), val in mat.todok().items()])

    def symbol(field, derivative):
        rows = [[] for _ in range(45)]
        for weight, terms in zip(field, entries, strict=True):
            if isinstance(weight, int) and weight == 0:
                continue
            for i, j, mult in terms:
                rows[i].append(mult * weight * derivative[j])
        return [z3.Sum(row) for row in rows]

    solver = z3.SolverFor("QF_NRA")
    solver.set(timeout=seconds * 1000, random_seed=953)
    field = [1, 0, 0, b, 0, c, p, q, r, s]
    solver.add(
        b >= -1,
        b <= c,
        2 * c <= 1,
        b * b + c * c > 0,
        b * b + q * q + r * r > 0,
        c * c + q * q + r * r > 0,
    )
    solver.add(z3.Sum([j * j for j in jet]) == 1)
    solver.add(*[v == 0 for v in symbol(field, jet)])
    if shared:
        for i, h in enumerate(slices):
            solver.add(
                *[
                    v + w == 0
                    for v, w in zip(
                        symbol(field, h),
                        symbol(jet[10 * i : 10 * i + 10], jet),
                        strict=True,
                    )
                ]
            )
    if fixed is not None:
        solver.add(
            *[
                a == z3.RealVal(str(v))
                for a, v in zip((b, c, p, q, r, s), fixed, strict=True)
            ]
        )
    start = time.monotonic()
    status = solver.check()
    result = dict(
        status=str(status),
        seconds=time.monotonic() - start,
        timeout_seconds=seconds,
        version=z3.get_version_string(),
        common_hessian=shared,
    )
    if status == z3.unknown:
        result["reason"] = solver.reason_unknown()
    elif status == z3.sat:
        model = solver.model()
        result["cubic"] = [model.eval(a).sexpr() for a in (b, c, p, q, r, s)]
        result["jet"] = [model.eval(j).sexpr() for j in jet]
        if shared:
            result["hessian"] = [
                [model.eval(v, model_completion=True).sexpr() for v in hs]
                for hs in hess
            ]
    return result


def chart_results():
    trace = ["1/3", "1/3", 0, 0, 0, 0]
    return dict(
        trace_quartic=remaining_chart(5, trace, False),
        trace_shared=remaining_chart(5, trace),
        unrestricted_shared=remaining_chart(),
    )


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run-cpu", action="store_true")
    args = parser.parse_args()
    if args.dry_run_cpu:
        assert harmonic()["conflict"][-2:] == ["12", "-21"]
        assert len(search(1)) == 1
        return
    a, b, p, q, sc = pencil_inverse()
    search_rows = search()
    checks, audit = formal()
    results = dict(
        support=support_blocks(),
        moving_binary=moving_binary_block(),
        harmonic=harmonic(),
        mixed=mixed_pencil(),
        hesse=hesse(),
        hesse_left_inverse=dict(scales=sc, P=p.tolist(), Q=q.tolist()),
        representatives=representatives(),
        critical_chart=chart_results(),
        shooting=shooting_controls(),
        search=dict(
            seed=953,
            starts=len(search_rows),
            threshold=1e-8,
            below_threshold=sum(r["sigma_min"] < 1e-8 for r in search_rows),
            diagnostics=search_diagnostics(search_rows),
            endpoints=search_rows,
        ),
        formal=checks,
        audit=audit,
    )
    RAW.write_text(json.dumps(results, indent=2, default=str) + "\n")
    (OUT / "atlas_cards.json").write_text(
        json.dumps(atlas_cards(results), indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
