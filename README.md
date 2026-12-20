# Unconditional Resolution of the Nielsen–Okamura Midpoint Rigidity Conjecture in Dimension Three

This repository contains the complete unconditional proof of **Conjecture 9.1 of Nielsen and Okamura** (`arXiv:2609.07551v2`) in dimension $d = 3$: every $C^2$ symmetric cubic tensor field $C : \Omega \to \mathrm{Sym}^3(\mathbb{R}^3)^*$ on a connected open set $\Omega \subset \mathbb{R}^3$ whose dual Euclidean connections $\nabla^{\pm} = D \pm K$ satisfy the local geodesic midpoint identity $M_+(P, Q) + M_-(P, Q) = P + Q$ near the diagonal must be constant.

## Contents

- `main.tex`, `main.pdf`: Full 10-page manuscript (zero LaTeX warnings, standalone bibliography).
- `lean/NielsenOkamuraD3Closure1700.lean`: 16 first-principles, zero-Mathlib Lean 4.37.1 theorems (`lean -DwarningAsError=true` and `leanchecker --fresh` clean) certifying the sparse quartic contraction evaluator, Stratum 2 elimination, axial orbit matrix identity, exact rank-29 inverse and 4-row shared-Hessian witness at $t = 1/5$, split-dipole polynomial inverse $M_{29}(k)\,\mathrm{Inv}_{29}(k) = 114240 k^2 I_{29}$, and weighted-degree / fiber-length saturation bounds.
- `analysis/1700_nielsen_okamura_d3_complete_resolution.py`: Exact characteristic-zero FLINT verification script (including exact $\mathbb{Z}[\gamma]/(h_{10}(\gamma))$ verification across all $1{,}970 \times 169$ entries of $C_{\mathrm{iso}}$ and formal-germ non-attachment proofs across all five 1D curves).
- `tests/test_1700_nielsen_okamura_d3_complete_resolution.py`: Pytest regression suite.
- `v1_prior/`: Prior companion manuscript (`10.5281/zenodo.25099626`) archived for provenance.

## Quick Verification

```bash
lean -DwarningAsError=true lean/NielsenOkamuraD3Closure1700.lean
pytest -q tests/test_1700_nielsen_okamura_d3_complete_resolution.py
```

## License

Manuscripts and PDFs under **CC BY 4.0**; code and Lean proofs under **MIT**.
