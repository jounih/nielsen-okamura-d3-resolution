"""Local exact and numerical experiments for Probe 951."""

from itertools import combinations_with_replacement, combinations
from pathlib import Path
import json
import sympy as sp
from sympy.utilities.iterables import multiset_permutations

OUT = (
    Path(__file__).resolve().parent
    / "results/probe_951_astra_nielsen_okamura_rigidity_conjecture"
)


def obstruction(dim, values):
    """Rows (output, quartic multiset), columns (direction, cubic multiset)."""
    cubics = list(combinations_with_replacement(range(dim), 3))
    quartics = list(combinations_with_replacement(range(dim), 4))

    def key(*indices):
        return tuple(sorted(indices))

    field = dict(zip(cubics, values, strict=True))
    matrix = sp.zeros(dim * len(quartics), dim * len(cubics))
    for i in range(dim):
        for q, terms in enumerate(quartics):
            row = i * len(quartics) + q
            for a, b, c, d in multiset_permutations(terms):
                for j in range(dim):
                    for direction, triple, value in (
                        (a, key(j, b, c), 2 * field[key(i, d, j)]),
                        (j, key(i, c, d), 5 * field[key(j, a, b)]),
                        (a, key(i, b, j), -4 * field[key(j, c, d)]),
                    ):
                        matrix[row, direction * len(cubics) + cubics.index(triple)] += (
                            value
                        )
    return matrix


def rank_results():
    from math import comb
    import random

    b, c = sp.symbols("b c")
    chart = obstruction(2, [1 - c, b, c, -b])
    minors = [
        chart[list(rows), :].det(method="domain-ge")
        for rows in combinations(range(10), 8)
    ]
    basis = sp.groebner(minors, b, c, domain=sp.QQ)
    strata = {}
    for name, cubic in {
        "cube": [1, 0, 0, 0],
        "mixed": [0, 0, 1, 0],
        "harmonic": [1, 0, -1, 0],
    }.items():
        m = obstruction(2, cubic)
        strata[name] = {
            "cubic": cubic,
            "rank": m.rank(),
            "kernel": [[str(i) for i in v] for v in m.nullspace()],
        }
    rng = random.Random(951)
    higher = []
    for dim in [2, 3, 4]:
        triples = list(combinations_with_replacement(range(dim), 3))
        for name in [
            "seeded",
            "cube",
            "mixed",
            "diagonal",
            "unit_diagonal",
            "plane_harmonic",
            "trace_free",
        ]:
            cubic = [rng.randrange(-4, 5) for k in triples]
            if name == "trace_free":
                for i in range(dim):
                    cubic[triples.index((i, i, i))] = -sum(
                        cubic[triples.index(tuple(sorted((i, j, j))))]
                        for j in range(dim)
                        if i != j
                    )
            elif name != "seeded":
                maps = {
                    "cube": {(0, 0, 0): 1},
                    "mixed": {(0, 1, 1): 1},
                    "unit_diagonal": {(i, i, i): 1 for i in range(dim)},
                    "diagonal": {(i, i, i): i + 1 for i in range(dim)},
                    "plane_harmonic": {(0, 0, 0): 1, (0, 1, 1): -1},
                }
                cubic = [maps[name].get(k, 0) for k in triples]
            m = obstruction(dim, cubic).to_DM()
            rank = m.rank()
            higher.append(
                dict(
                    dim=dim,
                    kind=name,
                    cubic=cubic,
                    rank=rank,
                    columns=dim * comb(dim + 2, 3),
                )
            )
    return {
        "chart_basis": list(map(str, basis)),
        "maximal_minors": len(minors),
        "binary_strata": strata,
        "specializations": higher,
    }


def midpoint_jet(field, coords, center, direction, degree=6):
    """Exact Taylor coefficients at the midpoint via the Dirichlet Green operator."""
    from itertools import product

    t = sp.Symbol("t")
    dim = len(coords)
    triples = list(combinations_with_replacement(range(dim), 3))

    def integrate_dirichlet(f):
        primitive = sp.Poly(f, t).integrate().integrate().as_expr()
        left, right = primitive.subs(t, -1), primitive.subs(t, 1)
        return sp.expand(primitive - ((1 - t) * left + (1 + t) * right) / 2)

    answer = []
    for sign in (1, -1):
        y = {1: sp.Matrix(direction) * t}
        # Taylor-expand each field component first, including factorials.
        jets = {}
        for k, val in zip(triples, field, strict=True):
            delta = sp.symbols(f"u:{dim}")
            poly = sp.Poly(
                sp.sympify(val).subs(
                    dict(zip(coords, [a + u for a, u in zip(center, delta)])),
                    simultaneous=True,
                ),
                *delta,
            )
            jets[k] = [
                (tuple(i for i, n in enumerate(exp) for _ in range(n)), v)
                for exp, v in poly.terms()
                if sum(exp) <= degree - 2
            ]
        for n in range(2, degree + 1):
            force = [0] * dim
            for i, j, k in product(range(dim), repeat=3):
                for indices, val in jets[tuple(sorted((i, j, k)))]:
                    for orders in compositions(n, len(indices) + 2):
                        term = val * y[orders[-2]][j].diff(t) * y[orders[-1]][k].diff(t)
                        for axis, order in zip(indices, orders):
                            term *= y[order][axis]
                        force[i] -= sign * term
            y[n] = sp.Matrix([integrate_dirichlet(f) for f in force])
        answer.append([y[n].subs(t, 0) for n in range(2, degree + 1)])
    return [a + b for a, b in zip(*answer)]


def compositions(total, count):
    if count == 1:
        if total >= 1:
            yield (total,)
        return
    for i in range(1, total - count + 2):
        for tail in compositions(total - i, count - 1):
            yield (i, *tail)


def shooting(field, coords, center, direction, radius, order=34):
    """Arbitrary-precision velocity shooting. Independent time-Taylor IVP for polynomial fields."""
    import mpmath as mp

    mp.mp.dps = 65

    def number(x):
        return mp.mpf(str(x.p)) / int(x.q) if isinstance(x, sp.Rational) else mp.mpf(x)

    h = mp.matrix([number(radius) * number(x) for x in direction])
    center = mp.matrix([number(x) for x in center])
    left, right = center - h, center + h
    dim = len(coords)
    triples = list(combinations_with_replacement(range(dim), 3))
    pairs = list(combinations_with_replacement(range(dim), 2))
    terms = [
        [
            (triples.index(tuple(sorted((i, j, k)))), n, 1 if j == k else 2)
            for n, (j, k) in enumerate(pairs)
        ]
        for i in range(dim)
    ]
    affine = []
    nonlinear = []
    prefixes = set()
    for expr in field:
        poly = sp.Poly(expr, *coords)
        extra = []
        for powers, coefficient in poly.terms():
            if sum(powers) > 1:
                axes = tuple(i for i, power in enumerate(powers) for _ in range(power))
                prefixes.update(axes[:n] for n in range(2, len(axes) + 1))
                extra.append((axes, number(coefficient)))
        nonlinear.append(extra)
        affine.append([number(poly.coeff_monomial(key)) for key in [1, *coords]])

    def solve(sign):
        def ivp(v, at):
            xs = [[left[i], v[i]] for i in range(dim)]
            products = [[] for _ in pairs]
            coeffs = [[] for _ in affine]
            monomials = {(i,): col for i, col in enumerate(xs)}
            for key in sorted(prefixes, key=len):
                monomials[key] = []
            for n in range(order - 1):
                for key in monomials:
                    if len(key) > 1:
                        monomials[key].append(
                            mp.fsum(
                                monomials[key[:-1]][a] * xs[key[-1]][n - a]
                                for a in range(n + 1)
                            )
                        )
                for k, (i, j) in enumerate(pairs):
                    products[k].append(
                        mp.fsum(
                            (a + 1) * (n - a + 1) * xs[i][a + 1] * xs[j][n - a + 1]
                            for a in range(n + 1)
                        )
                    )
                for r, co in enumerate(affine):
                    coeffs[r].append(
                        (co[0] if n == 0 else 0)
                        + sum(co[j + 1] * xs[j][n] for j in range(dim))
                        + sum(
                            weight * monomials[key][n] for key, weight in nonlinear[r]
                        )
                    )
                for i in range(dim):
                    acc = mp.fsum(
                        mult * coeffs[r][a] * products[k][n - a]
                        for r, k, mult in terms[i]
                        for a in range(n + 1)
                        if coeffs[r][a]
                    )
                    xs[i].append(-sign * acc / ((n + 2) * (n + 1)))
            return mp.matrix([mp.polyval(col[::-1], at) for col in xs])

        velocity = mp.findroot(
            lambda *v: ivp(v, 1) - right, tuple(2 * h), tol=mp.mpf("1e-55")
        )
        return ivp(velocity, mp.mpf(".5")), max(
            abs(z) for z in ivp(velocity, 1) - right
        )

    plus, ep = solve(1)
    minus, em = solve(-1)
    return {
        "defect": [mp.nstr(x, 48) for x in plus + minus - 2 * center],
        "endpoint_residual": mp.nstr(max(ep, em), 6),
        "order": order,
        "digits": mp.mp.dps,
    }


def jet_results():
    x, y = coords = sp.symbols("x y")
    cases = {
        "generic_affine": [1 + x, y, 1 - x, 2 + y],
        "generic_constant": [2, 1, -1, 2],
        "harmonic_constant": [1, 0, -1, 0],
        "cube_constant": [1, 0, 0, 0],
        "mixed_constant": [0, 0, 1, 0],
        "cube_escape": [1, 0, 0, y],
        "mixed_escape": [-2 * x, -y, 1 - 4 * x, 8 * y],
    }
    results = {}
    for name, field in cases.items():
        center = (0, sp.Rational(1, 9)) if name == "cube_escape" else (0, 0)
        direction = (1, 2)
        coeff = midpoint_jet(field, coords, center, direction)
        k = [sp.sympify(v).subs(dict(zip(coords, center))) for v in field]
        dk = sp.Matrix([sp.diff(v, z) for z in coords for v in field])
        raw = obstruction(2, k) * dk
        expected = sp.Matrix(
            [sum(raw[5 * i + j] * 2**j for j in range(5)) / 12 for i in range(2)]
        )
        assert coeff[2] == expected
        results[name] = {
            "field": list(map(str, field)),
            "center": list(map(str, center)),
            "direction": direction,
            "dual_coefficients_2_to_6": [list(map(str, v)) for v in coeff],
            "shooting": {
                str(r): shooting(field, coords, center, direction, r)
                for r in (sp.Rational(1, 100), sp.Rational(1, 200))
            },
        }
    fine = shooting(
        cases["mixed_escape"], coords, (0, 0), (1, 2), sp.Rational(1, 100), 48
    )
    results["mixed_escape"]["degree_refinement_48"] = fine
    for name, dim in [
        ("ternary_diagonal", 3),
        ("quaternary_diagonal", 4),
        ("ternary_xyz", 3),
    ]:
        variables = sp.symbols(f"x:{dim}")
        triples = list(combinations_with_replacement(range(dim), 3))
        field = [
            int(k == (0, 1, 2)) if name == "ternary_xyz" else int(len(set(k)) == 1)
            for k in triples
        ]
        results[name] = {
            "field": field,
            "center": [0] * dim,
            "direction": list(range(1, dim + 1)),
            "shooting": {
                "1/200": shooting(
                    field,
                    variables,
                    [0] * dim,
                    list(range(1, dim + 1)),
                    sp.Rational(1, 200),
                )
            },
        }
    return results


def spd_benchmark():
    """Single BLAS thread, identical operands, warm complete calls, SVD oracle."""
    import platform
    from time import perf_counter_ns
    import numpy as np
    import scipy.linalg as la
    import torch
    from threadpoolctl import threadpool_limits, threadpool_info

    rng = np.random.default_rng(951)

    def timed(fn):
        fn()
        samples = []
        for _ in range(5):
            begin = perf_counter_ns()
            fn()
            samples.append((perf_counter_ns() - begin) * 1e-6)
        return float(np.median(samples))

    def sym(a):
        return (a + a.T) * 0.5

    def relative(x, y):
        return float(la.norm(x - y) / la.norm(y))

    def eigen(a, b):
        w, u = la.eigh(a)
        root = (u * np.sqrt(w)) @ u.T
        inv = (u / np.sqrt(w)) @ u.T
        s, v = la.eigh(sym(inv @ b @ inv))
        return sym((root @ v * np.sqrt(s)) @ (root @ v).T)

    def spectral_plan(a, b):
        chol_a = la.cholesky(a, lower=True)
        t = la.solve_triangular(chol_a, b, lower=True)
        s, v = la.eigh(sym(la.solve_triangular(chol_a, t.T, lower=True)))
        return chol_a @ v, s

    def dual_spectrum(v, s, k, power=0.5):
        lo = np.ones_like(s)
        hi = s
        for _ in range(k):
            avg = ((lo**power + hi**power) * 0.5) ** (1 / power)
            hi = lo * hi / avg
            lo = avg
        return sym((v * lo) @ v.T)

    def oracle(a, b):
        chol_a = la.cholesky(a, lower=True)
        u, s, _ = la.svd(
            la.solve_triangular(chol_a, la.cholesky(b, lower=True), lower=True),
            full_matrices=False,
        )
        return sym((chol_a @ u * s) @ (chol_a @ u).T)

    def step(a, b):
        # Add the precision matrices using Cholesky solves.
        chol_a = la.cholesky(a, lower=True)
        u = la.cholesky(b, lower=True)
        ident = np.eye(len(a))
        prec = la.cho_solve((chol_a, True), ident) + la.cho_solve((u, True), ident)
        return (a + b) * 0.5, 2 * sym(la.cho_solve(la.cho_factor(prec), ident))

    rows = []
    with threadpool_limits(limits=1):
        backend = threadpool_info()
        for d in [32, 64, 128, 256]:
            for cond in [100, 10000, 1000000]:

                def random_spd():
                    q, _ = la.qr(rng.standard_normal((d, d)))
                    return sym((q * np.geomspace(1, cond, d)) @ q.T)

                a, b = random_spd(), random_spd()
                ref = oracle(a, b)
                v, s = spectral_plan(a, b)

                def ah(k):
                    high, low = a, b
                    for _ in range(k):
                        high, low = step(high, low)
                    return high

                eig_ref = eigen(a, b)
                high, low = a, b
                eigen_errors = [relative(high, eig_ref)]
                errors = [relative(a, ref)]
                for k in range(1, 23):
                    high, low = step(high, low)
                    eigen_errors.append(relative(high, eig_ref))
                    errors.append(relative(high, ref))
                    if errors[-1] <= 1e-12:
                        break
                half_errors = [relative(dual_spectrum(v, s, k), ref) for k in range(23)]
                hit = next((i for i, e in enumerate(half_errors) if e <= 1e-12), None)
                chosen = hit if hit is not None else 22
                row = dict(
                    d=d,
                    condition=cond,
                    ah_errors=errors,
                    ah_iterations=k if errors[-1] <= 1e-12 else None,
                    ah_steps_timed=k,
                    ah_ms=timed(lambda: ah(k)),
                    ah_step_ms=timed(lambda: step(a, b)),
                    eigen_ms=timed(lambda: eigen(a, b)),
                    eigen_error=relative(eigen(a, b), ref),
                    half_iterations=hit,
                    half_steps_timed=chosen,
                    half_errors=half_errors,
                    half_plan_ms=timed(lambda: spectral_plan(a, b)),
                    half_ms=timed(lambda: dual_spectrum(*spectral_plan(a, b), chosen)),
                    reference_ms=timed(lambda: oracle(a, b)),
                )
                row["ah_errors_vs_eigen_through_svd_stop"] = eigen_errors
                row["relative_eigen_to_svd"] = relative(eig_ref, ref)
                row["float32_rounding_floor"] = relative(
                    ref.astype(np.float32).astype(np.float64), ref
                )

                def quarter(k):
                    return dual_spectrum(v, s, k, 0.25)

                quarter_errors = [relative(quarter(k), ref) for k in range(23)]
                qhit = next(
                    (i for i, e in enumerate(quarter_errors) if e <= 1e-12), None
                )
                qsteps = qhit if qhit is not None else 22
                row.update(
                    quarter_errors=quarter_errors,
                    quarter_iterations=qhit,
                    quarter_steps_timed=qsteps,
                    quarter_ms=timed(
                        lambda: dual_spectrum(*spectral_plan(a, b), qsteps, 0.25)
                    ),
                )
                if torch.backends.mps.is_available():
                    begin = perf_counter_ns()
                    ma = torch.as_tensor(a, dtype=torch.float32, device="mps")
                    mb = torch.as_tensor(b, dtype=torch.float32, device="mps")
                    torch.mps.synchronize()
                    row["mps_transfer_in_ms"] = (perf_counter_ns() - begin) * 1e-6

                    def device_run():
                        high, low = ma, mb
                        for _ in range(k):
                            high, low = (
                                (high + low) * 0.5,
                                2
                                * torch.linalg.inv(
                                    torch.linalg.inv(high) + torch.linalg.inv(low)
                                ),
                            )
                        torch.mps.synchronize()
                        return high

                    try:
                        measured = device_run().cpu().numpy().astype(np.float64)
                        row["mps_ah_float32_ms"] = timed(device_run)
                        row["mps_ah_float32_error"] = relative(measured, ref)
                        row["mps_ah_steps"] = k
                    except (RuntimeError, ValueError) as exc:
                        row["mps_ah_failure"] = str(exc).splitlines()[0]
                rows.append(row)
    mps = {"available": torch.backends.mps.is_available()}
    if mps["available"]:
        try:
            torch.ones(1, dtype=torch.float64, device="mps")
        except (TypeError, RuntimeError) as e:
            mps["float64_error"] = str(e)
        try:
            torch.linalg.eigh(torch.eye(2, device="mps"))
        except (RuntimeError, NotImplementedError) as exc:
            mps["eigh_error"] = str(exc).partition(". If")[0]
        # Quantize only the answer to measure the best achievable entrywise
        # float32 rounding error on this actual test case.
        mps["d256_cond1e6_float32_rounding_floor"] = relative(
            ref.astype(np.float32).astype(np.float64), ref
        )
    import subprocess

    processor = (
        subprocess.check_output(
            ["sysctl", "-n", "machdep.cpu.brand_string"], text=True
        ).strip()
        if platform.system() == "Darwin"
        else platform.processor()
    )
    return {
        "processor": processor,
        "machine": platform.machine(),
        "platform": platform.platform(),
        "dtype": "float64",
        "timing": "5 warm complete calls, median milliseconds; VECLIB_MAXIMUM_THREADS=1 in recorded run; CPU operands resident; MPS synchronized with input transfer separate",
        "blas": backend,
        "mps": mps,
        "cases": rows,
    }


def universal_jets(tree_children=None):
    """Coefficients in the free algebra of symmetric connection derivatives.

    K[D1,...](U,V) denotes D^m K[D1,...](U,V) at the center.
    Endpoint fixing is done before reading the constant term.
    """
    from itertools import product
    from math import factorial

    t = sp.Symbol("t")
    terms = {1: {"h": sp.Poly(t, t, domain=sp.QQ)}}
    dual = {}
    for n in range(2, 7):
        force = {}
        for m in range(n - 1):
            for orders in compositions(n, m + 2):
                for factors in product(*(terms[j].items() for j in orders)):
                    keys, weights = zip(*factors)
                    tree = (
                        "K["
                        + ",".join(sorted(keys[:m]))
                        + "]("
                        + ",".join(sorted(keys[m:]))
                        + ")"
                    )
                    if tree_children is not None:
                        tree_children[tree] = (sorted(keys[:m]), sorted(keys[m:]))
                    scalar = (
                        -weights[-1].diff()
                        * weights[-2].diff()
                        * sp.prod(weights[:m])
                        / factorial(m)
                    )
                    force[tree] = force.get(tree, 0) + scalar
        terms[n] = {}
        for tree, f in force.items():
            q = sp.Poly(f, t, domain=sp.QQ).integrate().integrate()
            fixed = q.as_expr() - ((1 - t) * q.eval(-1) + (1 + t) * q.eval(1)) / 2
            terms[n][tree] = sp.Poly(fixed, t, domain=sp.QQ)
        dual[n] = {
            k: str(2 * w.eval(0))
            for k, w in sorted(terms[n].items())
            if k.count("K") % 2 == 0 and w.eval(0) != 0
        }
    return dual


def ternary_prolongation(cubic):
    """Eliminate one shared Hessian from all differentiated quartic equations."""
    matrix = obstruction(3, cubic)
    kernel = matrix.nullspace()
    if not kernel:
        return {"kernel_dimension": 0}
    z = sp.symbols(f"z:{len(kernel)}")
    jet = sp.Matrix.hstack(*kernel) * sp.Matrix(z)
    pairs = list(combinations_with_replacement(range(3), 2))
    systems = []
    residuals = []
    for i in range(3):
        lift = sp.zeros(30, 60)
        for j in range(3):
            start = 10 * pairs.index(tuple(sorted((i, j))))
            lift[10 * j : 10 * j + 10, start : start + 10] = sp.eye(10)
        systems.append(matrix * lift)
        residuals.append(obstruction(3, list(jet[10 * i : 10 * i + 10])) * jet)
    left = sp.Matrix.hstack(*sp.Matrix.vstack(*systems).T.nullspace()).T
    residual = left * sp.Matrix.vstack(*residuals)
    quadrics = set(map(sp.expand, residual)) - {0}
    basis = sp.groebner(sorted(quadrics, key=str), *z, domain=sp.QQ)
    return {
        "kernel_dimension": len(kernel),
        "jet_basis": [list(map(str, v)) for v in kernel],
        "hessian_compatibility_basis": list(map(str, basis)),
        "zero_dimensional": basis.is_zero_dimensional,
    }


def ternary_results():
    b, c = sp.symbols("b c")
    cubics = list(combinations_with_replacement(range(3), 3))
    quartics = list(combinations_with_replacement(range(3), 4))

    def plane(values):
        return [0 if 2 in k else values[sum(k)] for k in cubics]

    matrix = obstruction(3, plane([1 - c, b, c, -b]))
    blocks = {}
    for count in range(5):
        cols = [
            i for i in range(30) if cubics[i % 10].count(2) + (i // 10 == 2) == count
        ]
        rows = [
            i for i in range(45) if quartics[i % 15].count(2) + (i // 15 == 2) == count
        ]
        assert matrix[[r for r in range(45) if r not in rows], cols].is_zero_matrix
        block = matrix[rows, cols]
        blocks[count] = {
            "shape": block.shape,
            "maximal_minor_basis": list(map(str, maximal_minor_basis(block, (b, c)))),
        }
    cases = {
        "cube": plane([1, 0, 0, 0]),
        "mixed": plane([0, 0, 1, 0]),
        "plane_extra": plane([1, sp.Rational(1, 2), 0, -sp.Rational(1, 2)]),
        "harmonic": plane([1, 0, -1, 0]),
        "ordinary_plane": plane([1, 2, 3, 4]),
        "xyz": [int(k == (0, 1, 2)) for k in cubics],
        "axial": [int(k in ((0, 0, 2), (1, 1, 2))) for k in cubics],
        "mixed_plus_cube": [int(k in ((0, 1, 1), (2, 2, 2))) for k in cubics],
    }
    return {
        "plane_blocks": blocks,
        "prolongations": {
            name: dict(cubic=list(map(str, k)), **ternary_prolongation(k))
            for name, k in cases.items()
        },
    }


def reflection_plane_family():
    """Cubics z(3x²+3by²+cz²). Reflection parity splits the symbol."""
    b, c = sp.symbols("b c")
    triples = list(combinations_with_replacement(range(3), 3))
    quartics = list(combinations_with_replacement(range(3), 4))

    def components(b, c):
        coeff = {(0, 0, 2): 1, (1, 1, 2): b, (2, 2, 2): c}
        return [coeff.get(k, 0) for k in triples]

    m = obstruction(3, components(b, c))
    blocks = {}
    for px in (0, 1):
        for py in (0, 1):

            def selected(slots):
                return [
                    i
                    for i in range(3 * len(slots))
                    if all(
                        (i // len(slots), *slots[i % len(slots)]).count(j) % 2 == p
                        for j, p in enumerate((px, py))
                    )
                ]

            cols, rows = selected(triples), selected(quartics)
            assert m[[i for i in range(45) if i not in rows], cols].is_zero_matrix
            block = m[rows, cols]
            basis = maximal_minor_basis(block, (b, c))
            blocks[f"{px}{py}"] = {"shape": block.shape, "basis": list(map(str, basis))}
    return {"blocks": blocks, "trace_cubic": ternary_prolongation(components(1, 3))}


def maximal_minor_basis(matrix, variables):
    basis = []
    for part in combinations(range(matrix.rows), matrix.cols):
        det = matrix[list(part), :].det(method="domain-ge")
        if det != 0:
            basis.append(det)
        if len(basis) >= 8:
            basis = list(sp.groebner(basis, *variables, domain=sp.QQ))
            if basis == [1]:
                break
    return list(sp.groebner(basis, *variables, domain=sp.QQ))


def point_sixth(cubic, jet):
    """Binary point jets: exact affine system in the 12 Hessian and 16 third entries."""
    import numpy as np
    from functools import lru_cache
    from itertools import product

    tree_children = {}
    weights = universal_jets(tree_children)[6]
    # Seven distinct projective directions determine a homogeneous sextic.
    directions = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2), (2, 1)]
    h = np.array(directions, dtype=object).T[:, None, :]
    # Batch 0 evaluates the affine term. The next 28 batches add one jet coordinate.
    size = 29
    offsets = {2: 1, 3: 13}

    def batches(m, spatial, i, j, k):
        idx = i + j + k
        vals = np.zeros((size, 1), dtype=object)
        if m < 2:
            vals[:] = cubic[idx] if m == 0 else jet[4 * spatial[0] + idx]
        else:
            vals[offsets[m] + 4 * sum(spatial) + idx] = 1
        return vals

    @lru_cache(None)
    def evaluate(tree):
        if tree == "h":
            return h
        args, velocities = tree_children[tree]
        children = list(map(evaluate, args + velocities))
        out = np.zeros((2, size, len(directions)), dtype=object)
        for slots in product((0, 1), repeat=len(children)):
            tensor_product = 1
            for value, axis in zip(children, slots):
                tensor_product = tensor_product * value[axis]
            for i in (0, 1):
                out[i] += (
                    batches(len(args), slots[:-2], i, *slots[-2:]) * tensor_product
                )
        return out

    # The even sixth-order trees have either four K factors and one derivative
    # or two factors and three derivatives in total. The 28 unknowns enter linearly.
    summed = sum(sp.Rational(w) * evaluate(k) for k, w in weights.items())
    values = sp.Matrix(summed.transpose(0, 2, 1).reshape(14, size).tolist())
    affine = values[:, 0]
    matrix = values[:, 1:] - affine * sp.ones(1, size - 1)
    solution = sp.linsolve((matrix, -affine))
    example = None
    if solution:
        row = next(iter(solution))
        free = set().union(*(v.free_symbols for v in row))
        example = [str(v.subs(dict.fromkeys(free, 0))) for v in row]
    return {
        "cubic": cubic,
        "jet": jet,
        "directions": directions,
        "affine": list(map(str, affine)),
        "linear_matrix": [[str(v) for v in row] for row in matrix.tolist()],
        "rank": matrix.rank(),
        "augmented_rank": matrix.row_join(affine).rank(),
        "example_higher_jet": example,
    }


def point_sixth_cases():
    return {
        name: point_sixth(k, j)
        for name, k, j in [
            ("cube", [1, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 1]),
            ("mixed", [0, 0, 1, 0], [-2, 0, -4, 0, 0, -1, 0, 8]),
        ]
    }


def corrected_mixed_check(point):
    from math import factorial

    x, y = sp.symbols("x y")
    vals = list(map(sp.Rational, point["example_higher_jet"]))
    field = [-2 * x, -y, 1 - 4 * x, 8 * y]
    for order, offset in [(2, 0), (3, 12)]:
        for count in range(order + 1):
            monomial = (
                x ** (order - count)
                * y**count
                / (factorial(order - count) * factorial(count))
            )
            for i in range(4):
                field[i] += vals[offset + 4 * count + i] * monomial
    coeff = midpoint_jet(field, (x, y), (0, 0), (1, 2))
    assert all(v.is_zero_matrix for v in coeff)
    return {
        "field": list(map(str, field)),
        "coefficients": [list(map(str, v)) for v in coeff],
        "shooting": {
            str(r): shooting(field, (x, y), (0, 0), (1, 2), r, order=42)
            for r in (sp.Rational(1, 200), sp.Rational(1, 400))
        },
    }


def nonlinear_scalar_control():
    """Independent 1D affine coordinate maps geodesics to straight lines."""
    import mpmath as mp

    x = sp.Symbol("x")
    field = 1 + x + 2 * x**2 - 3 * x**3
    coeff = midpoint_jet([field], (x,), (0,), (1,))
    integral = sp.integrate(field, x)
    mids = []
    for sign in (1, -1):
        coord = sp.integrate(sp.series(sp.exp(sign * integral), x, 0, 7).removeO(), x)
        target = (coord + coord.subs(x, -x)) / 2
        mid = 0
        for n in (2, 4, 6):
            mid += sp.expand(target - coord.subs(x, mid)).coeff(x, n) * x**n
        mids.append(mid)
    independent = [sp.expand(sum(mids)).coeff(x, n) for n in range(2, 7)]
    assert [v[0] for v in coeff] == independent
    mp.mp.dps = 65
    h = mp.mpf(".01")

    def primitive(z, sign):
        return mp.quad(
            lambda u: mp.exp(sign * (u + u**2 / 2 + 2 * u**3 / 3 - 3 * u**4 / 4)),
            [0, z],
        )

    def mid(sign):
        target = (primitive(h, sign) + primitive(-h, sign)) / 2
        return mp.findroot(lambda z: primitive(z, sign) - target, 0)

    return {
        "field": str(field),
        "exact_coefficients": list(map(str, independent)),
        "radius": "1/100",
        "quadrature_defect": mp.nstr(mid(1) + mid(-1), 50),
    }


ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "lean/AstraNielsenOkamuraRigidity951.lean"
RAW = OUT / "probe_951_results.json"
NOTE = ROOT / "atlas/notebooks/cluster_73_nielsen_okamura_rigidity_conjecture.md"
DOSSIER = ROOT / "insights/PROBE_951_NIELSEN_OKAMURA_RIGIDITY_CONJECTURE_2026_12_11.md"
TEST = ROOT / "tests/test_951_nielsen_okamura_rigidity_conjecture.py"
THEOREMS = [
    "binaryChecked",
    "greenChecked",
    "chartChecked",
    "pureChecked",
    "mixedChecked",
    "traceFreeChecked",
    "cubeJetChecked",
    "doubleRootJetChecked",
    "diagonalChecked",
    "sixthRankChecked",
    "matrixChecked",
    "geometricChecked",
    "commutingChecked",
    "rationalProduct",
]


def formal_checks():
    import os
    import subprocess
    import tempfile
    from hashlib import sha256
    from crystal_brain.formal.astra_discovery_factory import audit_english_statements

    env = {**os.environ, "ELAN_TOOLCHAIN": "leanprover/lean4:v4.36.0"}
    version = subprocess.check_output(["lean", "--version"], env=env, text=True).strip()
    if "version 4.36.0" not in version:
        raise RuntimeError(version)
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(
            [
                "lean",
                "-DwarningAsError=true",
                "-o",
                str(Path(tmp) / (LEAN.stem + ".olean")),
                LEAN.name,
            ],
            check=True,
            cwd=LEAN.parent,
            env=env,
        )
        subprocess.run(
            ["leanchecker", "--fresh", LEAN.stem],
            check=True,
            cwd=LEAN.parent,
            env={**env, "LEAN_PATH": tmp},
        )
    rows = audit_english_statements(LEAN, ["Astra951." + name for name in THEOREMS])
    return {
        "toolchain": version,
        "source_sha256": sha256(LEAN.read_bytes()).hexdigest(),
        "warning_as_error": True,
        "leanchecker_fresh": True,
    }, rows


def cards(results):
    from crystal_brain.formal.discovery_atlas import validate

    links = {
        k: str(v.relative_to(ROOT))
        for k, v in {
            "lean": LEAN,
            "notebook": NOTE,
            "dossier": DOSSIER,
            "script": Path(__file__).resolve(),
            "tests": TEST,
        }.items()
    }
    entries = []
    for slug, title, summary, significance, reason, wedge, boundary in [
        (
            "planar",
            "Planar quartic jet rigidity for dual Euclidean connections",
            "The quartic equation and its first derivative force a smooth binary cubic field to be constant.",
            "A dimension-specific proof of the supplied conjecture. Its publication and novelty status were not independently checked offline. Lean covers the coordinate jet theorem; the analytic reduction is written out in the notebook.",
            "Exact free-tree expansion, maximal-minor ideal, characteristic-zero algebra certificate and independent shooting.",
            "Resolve the remaining full-support ternary cubic strata and formalize the smooth midpoint-to-jet reduction.",
            dict(
                lean_certified=[
                    "Normalized binary tensor contractions, quartic coefficient elimination, differentiated exceptional rows, 30 rational Green weights, two invertible sixth-order submatrices and four diagonal support systems."
                ],
                exact_python_or_interval=[
                    "Binary maximal-minor ideal, ternary reflection and plane families, sixth-order tensors."
                ],
                numerical_only=[
                    "Finite arbitrary-precision endpoint shooting tests and step refinement."
                ],
                still_open=[
                    "Full ternary and higher-dimensional rigidity, arbitrary sixth-order point jets and end-to-end formal calculus."
                ],
            ),
        ),
        (
            "spd",
            "Arithmetic–harmonic geometric-mean invariance and accuracy",
            "The arithmetic–harmonic iteration preserved the geometric mean algebraically and reached the target on every tested CPU pair.",
            "Reproduction of a classical matrix identity and local numerical benchmark. No language-model fusion experiment was performed.",
            "Cleared Riccati identities and synchronized comparisons on identical matrices.",
            "Evaluate a preconditioned implementation on actual covector donor matrices.",
            dict(
                lean_certified=[
                    "Scalar product invariant and cleared 2 by 2 Riccati and explicit geometric mean identities."
                ],
                exact_python_or_interval=[],
                numerical_only=[
                    "Warm timings and relative Frobenius errors on 12 synthetic pairs."
                ],
                still_open=["Downstream effect on Finding-29 donor fusion."],
            ),
        ),
    ]:
        selected = THEOREMS[:10] if slug == "planar" else THEOREMS[10:]
        card = {
            "id": "probe-951-" + slug,
            "title": title,
            "cluster": "73 · Dual-connection midpoint rigidity",
            "date": "2026-12-11",
            "probe_id": 951,
            "tier": "A" if slug == "planar" else "B",
            "status": "PROVED_LEAN",
            "manuscript_readiness": "ATLAS_ONLY",
            "plain_english_summary": summary,
            "significance_assessment": significance,
            "tier_reason": reason,
            "upgrade_wedge": wedge,
            "proof_boundary": boundary,
            "links": links,
            "kernel_checked_english": [
                dict(row, source=str(RAW.relative_to(ROOT)), array="audit")
                for row in results["audit"]
                if row["theorem"].split(".")[-1] in selected
            ],
        }
        validate(card)
        entries.append(card)
    return entries


def save(results):
    OUT.mkdir(parents=True, exist_ok=True)
    entries = cards(results)
    for path, data in [(RAW, results), (OUT / "atlas_cards.json", entries)]:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run-cpu", action="store_true")
    if parser.parse_args().dry_run_cpu:
        assert obstruction(2, [1, 0, 0, 2]).rank() == 8
        assert len(universal_jets()[6]) == 27
        print("Exact binary symbol and sixth-order recurrence passed.")
    else:
        result = {
            "ranks": rank_results(),
            "universal_jets": universal_jets(),
            "shooting": jet_results(),
            "nonlinear_control": nonlinear_scalar_control(),
            "ternary": ternary_results(),
            "reflection_family": reflection_plane_family(),
            "spd": spd_benchmark(),
        }
        result["point_sixth"] = point_sixth_cases()
        result["corrected_mixed"] = corrected_mixed_check(
            result["point_sixth"]["mixed"]
        )
        result["formal"], result["audit"] = formal_checks()
        save(result)
