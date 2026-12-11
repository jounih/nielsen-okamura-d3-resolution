"""Render three vector figures from hash-checked probe outputs."""

import matplotlib

matplotlib.use("pdf")
import matplotlib.pyplot as plt
from verify_paper import HERE, record
from fractions import Fraction

NAMES = (
    "fig1_d2_quartic_rank_and_hessian_kill.pdf",
    "fig2_d3_harmonic_cubic_landscape_and_shared_hessian.pdf",
    "fig3_spd256_geometric_mean_benchmark.pdf",
)
INK, TEAL, RUST = "#243747", "#11685f", "#984b25"


def panel(ax, x, y, title, body):
    ax.text(x, y, title, ha="center", va="center", color=TEAL, weight="bold")
    ax.text(x, y - 0.21, body, ha="center", va="center", color=INK, linespacing=1.5)


def render(out=HERE):
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 11, "pdf.fonttype": 42}
    )
    d, e, f = (record(n) for n in (951, 953, 954))
    strata = d["ranks"]["binary_strata"]
    fig, ax = plt.subplots(figsize=(7, 2.15), layout="constrained")
    ax.set(xlim=(-0.3, 1.33), ylim=(-0.6, 0.68), xlabel=r"$c$", ylabel=r"$b$")
    ax.axhline(0, color="#bac6c9", lw=1)
    for name, slot in (("cube", 7), ("mixed", 0)):
        representative = strata[name]
        c = representative["cubic"][2]
        # Evaluate the surviving row on the stored unit kernel vector.
        amplitude = Fraction(representative["kernel"][0][slot])
        coefficient = 3 * amplitude**2
        denominator = (
            f"/{coefficient.denominator}" if coefficient.denominator != 1 else ""
        )
        eq = rf"${coefficient.numerator}t^2{denominator}=0$"
        ax.plot(c, 0, "o", color=RUST)
        ax.text(
            c,
            0.1,
            f"{name.capitalize()} · rank {strata[name]['rank']}",
            ha="center",
            color=RUST,
        )
        ax.text(c, -0.21, eq, ha="center")
    ax.text(0.5, 0.45, "Full column rank elsewhere", ha="center", color=TEAL)
    ax.set_xticks([0, 1])
    ax.set_yticks([0])
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / NAMES[0], metadata={"CreationDate": None})
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 2.05), layout="constrained")
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    ax.text(
        0.5,
        0.92,
        r"Marked harmonic chart:  $b=d=0,\quad a(c-a^2)=0$",
        ha="center",
        color=INK,
    )
    for x, label, branch, key in (
        (0.25, r"$c=a^2$", r"$x^3-3xy^2$", "binary_harmonic"),
        (0.75, r"$a=0$", r"$xyz$", "xyz"),
    ):
        ax.annotate(
            "",
            xy=(x, 0.65),
            xytext=(0.5, 0.84),
            arrowprops={"arrowstyle": "->", "color": "#819396"},
        )
        k = f["representatives"][key]["kernel_dimension"]
        panel(ax, x, 0.6, label, f"{branch}   ·   kernel dimension {k}")
    conflict = e["harmonic"]["conflict"][-2:]
    ax.text(
        0.25,
        0.13,
        f"One jet forces {conflict[0]} and {conflict[1]}".replace("-", "−"),
        ha="center",
        color=RUST,
    )
    ax.text(0.75, 0.13, r"$z_0^2=z_0 z_1=z_1^2=0$", ha="center", color=RUST)
    fig.savefig(out / NAMES[1], metadata={"CreationDate": None})
    plt.close(fig)

    (case,) = [
        r for r in d["spd"]["cases"] if r["d"] == 256 and r["condition"] == 10**6
    ]
    fig, ax = plt.subplots(figsize=(7, 2.1), layout="constrained")
    for i, (label, key) in enumerate(
        [
            ("Cholesky–SVD", "reference_ms"),
            ("Direct eigen", "eigen_ms"),
            ("Arithmetic–harmonic", "ah_ms"),
        ]
    ):
        value = case[key]
        ax.barh(label, value, height=0.48, color=[TEAL, "#6a8291", "#a6b4bd"][i])
        ax.text(value + 0.4, i, f"{value:.2f}", va="center", color=INK)
    ax.invert_yaxis()
    ax.set_xlim(0, 26)
    ax.set_xlabel("Median time per complete call (ms)")
    ax.spines[["right", "top", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.savefig(out / NAMES[2], metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    render()
