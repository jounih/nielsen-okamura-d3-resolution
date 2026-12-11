"""Replay the certificates, check published rows and rebuild the typeset paper."""

import csv
import hashlib
import importlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import tarfile

HERE = Path(__file__).resolve().parent
ROOT = HERE
REV = "693ebb39b341af2f41a4f44284f8ae1cd1f3a978"
CLUSTERS = [(951, 73), (953, 75), (954, 76), (977, 99)]
DIGESTS = {
    977: "ad5637bd139e994cecb78be62cf414d85a736ce08d86bd8ac8e7acd7680d2aa6",
    951: "e1c4f5d0c110eec93dc5d9f630665f514e735b33802a0a046ebc94375b80cc1f",
    953: "39405f680637410b2a4fbeed6e498f45c99c94df5620e8f65cdfce0ba3cf84de",
    954: "fc9a362c2abf8d474ed280946620fa8eba9a6112a9a3f620f5d878515e4f9423",
}


def record(n):
    from observations import read
    return read(n, f"probe_{n}_results")

def committed(path):
    return path.read_bytes()

def statement_rows(n):
    with (HERE / "lean_statements.tsv").open() as stream:
        return [row for row in csv.DictReader(stream, delimiter="\t")
                if row["theorem"].startswith(f"Astra{n}.")]


def formal(n, expected):
    rows = statement_rows(n)
    (path,) = (ROOT / "lean").glob(f"*{n}.lean")
    source = committed(path)
    if re.search(rb"\b(sorry|admit|axiom|native_decide)\b|@\[extern", source):
        raise ValueError("Disallowed source construct")
    if not set(re.findall(rb"^import (.+)$", source, re.M)) <= {
        b"Init",
        b"Std",
        b"Std.Data.TreeMap",
    }:
        raise ValueError("Unexpected Mathlib import")
    names = {r["theorem"] for r in rows}
    if len(names) != expected or len(rows) != expected:
        raise ValueError("Wrong audit inventory")
    with tempfile.TemporaryDirectory() as scratch:
        tmp = Path(scratch)
        env = dict(
            os.environ, ELAN_TOOLCHAIN="leanprover/lean4:v4.36.0", LEAN_PATH=scratch
        )
        version = subprocess.check_output(["lean", "--version"], env=env, text=True)
        if "version 4.36.0," not in version:
            raise ValueError(version)
        shutil.copyfile(path, tmp / path.name)

        def run(*args):
            subprocess.run(args, cwd=tmp, env=env, check=True)

        run(
            "lean",
            "-j",
            "1",
            "-DwarningAsError=true",
            "-o",
            path.stem + ".olean",
            path.name,
        )
        run("leanchecker", "--fresh", path.stem)
        lines = [f"import {path.stem}", f"open Astra{n}"]
        for row in rows:
            lines.append(f"example : {row['proposition']} := {row['theorem']}")
        (tmp / "Audit.lean").write_text("\n".join(lines) + "\n")
        run("lean", "-DwarningAsError=true", "Audit.lean")
    print(
        f"{n}: fresh kernel replay and {expected} proposition types passed", flush=True
    )


def compare(actual, expected, label):
    if actual != expected:
        raise ValueError(f"Mismatch in {label}: {actual} != {expected}")


def harmonic_elimination(probe, certificates):
    """Multiply the published weighted identities without searching for multipliers."""
    from collections import defaultdict

    a, b, c, d = probe.VARIABLES
    marked = [0, 1, 0, 0, a, b, -2 * a, -2 * b, c, d]
    chart = probe.encode(probe.null_symbol(marked))
    odd_chart = probe.encode(
        probe.null_symbol([0, 1, 0, 0, a, 0, -2 * a, 0, a * a + c, 0])
    )
    for name, rows, allowed in (
        ("simpleB", chart, {1}),
        ("simpleD", chart, {3}),
        ("odd", odd_chart, {0, 2}),
    ):
        alive = set(range(30))
        for step in certificates[name]:
            col = step["col"]
            ((monomial, coefficient),) = step["target"]
            exponents = [(monomial // (32**i)) % 32 for i in range(4)]
            if not coefficient or any(
                power and i not in allowed for i, power in enumerate(exponents)
            ):
                raise ValueError(f"Invalid multiplier for {name} column {col}")
            polynomial = defaultdict(int)
            for row, shift, factor in step["rows"]:
                for j, power, value in rows[row]:
                    if j in alive:
                        polynomial[j, shift + power] += factor * value
            compare(
                {k: v for k, v in polynomial.items() if v},
                {(col, monomial): coefficient},
                f"{name} row identity for {col}",
            )
            alive.remove(col)
        compare(alive, set(), name + " eliminated columns")


def mathematics():
    import sympy as sp

    sys.path.insert(0, str(ROOT))
    raw = {n: record(n) for n in DIGESTS}
    probes = {}
    tests = []
    for n, cluster in CLUSTERS:
        (code,) = (ROOT / "analysis").glob(f"{n}_*nielsen*.py")
        (lean_file,) = (ROOT / "lean").glob(f"*{n}.lean")
        compare(hashlib.sha256(committed(lean_file)).hexdigest(),
                raw[n]["formal"]["source_sha256"], f"Lean source {n}")
        compare(statement_rows(n),
                [dict(theorem=r["theorem"], proposition=r["parsed_lean"])
                 for r in raw[n]["audit"]], f"archived proposition inventory {n}")
        probes[n] = importlib.import_module("analysis." + code.stem)

    compare(
        probes[951].rank_results(),
        raw[951]["ranks"],
        "all planar minors and rank controls",
    )
    text = (HERE / "main.tex").read_text()
    (table,) = re.findall(
        r"\\begin\{tabular\}.*?\\midrule(.*?)\\bottomrule", text, re.S
    )
    rows = [row.strip().split(" & ") for row in table.split(r"\\") if row.strip()]
    expected = []
    blocks = probes[953].support_blocks()
    for m in range(1, 5):
        counts = range(1, m + 1)
        for a in counts:
            block = raw[953]["support"][f"{m}_{a}"]
            matrix = sp.Matrix(blocks[f"{m}_{a}"]["matrix"])
            compare(matrix, sp.Matrix(block["matrix"]), f"support matrix {m},{a}")
            rank = matrix.rank()
            compare(rank, block["rank"], f"block {m},{a}")
            compare(rank, matrix.cols, "full column rank")
        expected.append(
            [str(m), ", ".join(map(str, counts)), str(matrix.cols), str(rank)]
        )
    compare(rows, expected, "typeset support table")
    # Bind the printed sparse row formulas to the freshly constructed witnesses.
    compact = re.sub(r"\s+", "", text)

    def printed(fragment):
        if re.sub(r"\s+", "", fragment) not in compact:
            raise ValueError("Manuscript lacks verified expression: " + fragment)

    def tuple_text(values):
        return "(" + ",".join(map(str, values)) + ")"

    moving = probes[953].moving_binary_block()
    compare(
        moving["matrix"], raw[953]["moving_binary"]["matrix"], "moving binary matrix"
    )
    compare(moving["minor"], raw[953]["moving_binary"]["minor"], "moving binary minor")
    printed(r"-16c(c+1)(30c^2-39c+14)")
    conflict = raw[953]["harmonic"]["conflict"]
    printed(f"H_{{01,001}}={conflict[-2]}")
    printed(f"H_{{10,001}}={conflict[-1]}")
    for key in ("cube", "mixed"):
        (vector,) = raw[951]["ranks"]["binary_strata"][key]["kernel"]
        printed("J=t" + tuple_text(vector))
    harmonic_elimination(probes[954], raw[954]["certificates"])
    for key in ("simpleB", "simpleD", "odd"):
        steps = raw[954]["certificates"][key]
        compare(
            sorted(step["col"] for step in steps),
            list(range(30)),
            key + " eliminations",
        )
    weights = [
        max(step["degree"] for step in raw[954]["certificates"][key])
        for key in ("simpleB", "simpleD")
    ]
    printed(f"weights at most {weights[0]} and {weights[1]}")
    for name in ("binary_harmonic", "xyz"):
        row = raw[954]["representatives"][name]
        c = list(map(sp.Rational, row["field"]))
        jet = probes[951].obstruction(3, c).nullspace()
        compare([[str(z) for z in v] for v in jet], row["jet_basis"], name)
        compare(
            probes[953].square_witness(c, jet), row["square_witness"], name + " squares"
        )
        witness = row["square_witness"]
        printed(tuple_text(witness.keys()))
        printed(tuple_text(witness.values()))
        rebuilt = probes[951].ternary_prolongation(c)
        compare(
            rebuilt["hessian_compatibility_basis"],
            row["hessian_compatibility_basis"],
            name + " compatibility ideal",
        )
    bound = probes[954].dimension_bound()
    for part in ("finite", "hypersurface"):
        for key in ("degree", "shape", "determinant_mod_101"):
            compare(
                bound[part][key],
                raw[954]["dimension_bound"][part][key],
                part + " " + key,
            )
    printed(
        f"order {bound['finite']['shape'][0]}, with determinant "
        f"{bound['finite']['determinant_mod_101']} modulo {bound['modulus']}"
    )
    printed(
        f"order {bound['hypersurface']['shape'][0]} is "
        f"{bound['hypersurface']['determinant_mod_101']} modulo {bound['modulus']}"
    )
    # Bind the projective count to the same rational section used in the proof.
    section = raw[977]["sections"]["origin"]
    intersections = probes[977].exact_intersections()
    compare(intersections, section["exact"], "dipole section eliminants")
    for chart in intersections.values():
        for point_set in chart.values():
            poly = sp.Poly(sp.sympify(point_set["primitive_polynomial"]))
            compare(poly.is_irreducible, True, "section eliminant irreducibility")
    affine = intersections["affine"]
    harmonic = intersections["infinity"]
    affine_degree = sum(group["degree"] for group in affine.values())
    harmonic_degree = sum(group["degree"] for group in harmonic.values())
    panel = next(row for row in section["modular"] if row["prime"] == 101)
    slots = panel["levels"][-1][-1]
    minor = panel["base_minor"]
    order = len(minor["columns"])
    length = slots - order
    compare(affine_degree + 2 * harmonic_degree, length, "surface degree count")
    printed(f"{slots}-{order}={length}")
    printed("2" + r"\cdot" + str(harmonic_degree))
    printed(f"order {order} in these relations has determinant "
            f"{minor['determinant_at_origin_mod_101']} modulo 101")
    printed(affine["cone"]["primitive_polynomial"].replace("**", "^").replace("*", ""))
    with (ROOT / "lean/AstraNielsenOkamuraDipole977.lean").open() as source:
        for squares in re.findall(r"^  squares := #\[([0-9, ]+)\]", source.read(), re.M):
            coefficients = list(map(int, squares.split(",")))
            printed("+".join(f"{a}v_{j}^2" for j, a in enumerate(coefficients, 1)) + "=0")
    (row,) = [
        c for c in raw[951]["spd"]["cases"] if (c["d"], c["condition"]) == (256, 10**6)
    ]
    numbers = [f"{row[k]:.3f}" for k in ("ah_ms", "eigen_ms", "reference_ms")]
    notebook = HERE / "benchmark.txt"
    (benchline,) = [
        line
        for line in notebook.read_text().splitlines()
        if line.startswith("| 256 | 1000000 |")
    ]
    cells = [v.strip() for v in benchline.strip("|").split("|")]
    compare(
        [cells[3], cells[4], cells[6]],
        numbers,
        "archived medians vs committed notebook",
    )
    compare(cells[2], str(row["ah_iterations"]), "stopping index")
    compare(cells[5], f"{row['eigen_error']:.2e}", "relative eigen discrepancy")
    printed(f"the iteration takes {row['ah_iterations']} steps")
    for k in ("reference_ms", "eigen_ms", "ah_ms"):
        printed(f"{row[k]:.2f} ms")
    mantissa, exponent = cells[5].split("e")
    printed(mantissa + r"\times10^{" + str(int(exponent)) + "}")
    print(
        "Rank table, square witnesses, dimension controls and recorded benchmark passed.",
        flush=True,
    )


def typeset():
    from generate_figures import render, NAMES

    with tempfile.TemporaryDirectory() as scratch:
        tmp = Path(scratch)
        render(tmp)
        for name in NAMES:
            compare(
                (HERE / name).read_bytes() == (tmp / name).read_bytes(),
                True,
                name + " figure replay",
            )
        for name in ("main.tex", "references.bib"):
            shutil.copy(HERE / name, tmp / name)
        for args in (
            ["pdflatex", "-halt-on-error", "-interaction=batchmode", "main.tex"],
            ["bibtex", "main"],
            ["pdflatex", "-halt-on-error", "-interaction=batchmode", "main.tex"],
            ["pdflatex", "-halt-on-error", "-interaction=batchmode", "main.tex"],
        ):
            subprocess.run(args, cwd=tmp, check=True, stdout=subprocess.DEVNULL)
        log = (tmp / "main.log").read_text()
        if re.search(r"undefined|^!|Rerun to get|multiply defined", log, re.M | re.I):
            raise ValueError("Unresolved LaTeX diagnostics")
        diagnostics = log + "\n" + (tmp / "main.blg").read_text()
        warnings = [line for line in diagnostics.splitlines()
                    if re.search(r"\bwarnings?\b", line, re.I)
                    and not line.startswith("Package: ")
                    and not re.fullmatch(r"warning\$ -- \d+", line)]
        if warnings:
            raise ValueError("\n".join(warnings))
        if any(float(x) > 2 for x in re.findall(r"Overfull \\hbox \(([0-9.]+)pt", log)):
            raise ValueError("Overfull hbox exceeds 2pt")
        info = subprocess.check_output(["pdfinfo", str(tmp / "main.pdf")], text=True)
        pages = int(re.search(r"Pages:\s+(\d+)", info)[1])
        if not 10 <= pages <= 12:
            raise ValueError(f"Unexpected length {pages}")
        shutil.copyfile(tmp / "main.pdf", HERE / "main.pdf")
        print(
            f"Rebuilt {pages} pages with checked references, figures and layout.",
            flush=True,
        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=["all", "math", "lean", "pdf"], default="all")
    part = parser.parse_args().part
    if part in ("all", "math"):
        mathematics()
    if part in ("all", "lean"):
        for number, count in [(951, 14), (953, 23), (954, 12), (977, 6)]:
            formal(number, count)
    if part in ("all", "pdf"):
        typeset()
