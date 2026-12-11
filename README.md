# Euclidean Dual Midpoints: Planar Rigidity and Exceptional Ternary Cubics

Jouni Helminen · Independent Researcher · v1.0.0

For a Euclidean dual pair, complementarity of its two geodesic midpoints imposes a vector quartic equation on the first derivative of its cubic tensor. Jones proved the planar conjecture in Lean. We give a second proof for smooth fields by differentiating the quartic once in space. At each of the two exceptional binary normal forms, one row loses every second derivative and forces the remaining first derivative to vanish. In three dimensions we classify the entire nonzero harmonic rank-drop locus up to orthogonal equivalence and scale. Its two orbits have representatives <i>x</i><sup>3</sup> − 3<i>x</i><i>y</i><sup>2</sup> and <i>x</i><i>y</i><i>z</i>. Neither permits a nonzero ambient derivative compatible with a symmetric Hessian. Orthogonal splitting gives a rigidity theorem in arbitrary dimension with moving axes and a moving binary plane. In a six-coordinate chart for ternary cubics of nonzero trace, the two-dimensional rank-drop components are two planes and the cone over the twisted cubic. At every real point on them the common Hessian forces the derivative to vanish. The remaining possible shapes have dimension at most one. Four Lean modules certify 55 algebraic declarations.

## Manuscript

Read [the paper](main.pdf). Build from [the source](main.tex) with `latexmk -pdf main.tex` using TeX Live.

## Verification

Replays the midpoint rank, Hessian and section calculations and checks 55 declarations against the bundled proposition inventory. The [mathematical notebooks](notebooks/) accompany the construction programs in [analysis/](analysis/). Install Python 3.10+, NumPy, SciPy, SymPy and Matplotlib, Lean 4.36.0 (with leanchecker), TeX Live and Poppler. From the release directory run

```sh
python3 -B verify_paper.py
```

## License

The manuscript and figures use CC BY 4.0. See [LICENSE](LICENSE) for software terms.
