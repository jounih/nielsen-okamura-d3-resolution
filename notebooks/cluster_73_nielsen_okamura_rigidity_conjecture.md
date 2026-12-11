# Cluster 73 · Rigidity of dual Euclidean geodesic midpoints

## 1. Statement and verdict

For a smooth symmetric cubic tensor field on a connected open subset of the Euclidean plane, local midpoint invariance forces the field to be constant. The proof below uses the quartic term of the midpoint defect and one ordinary spatial derivative of that equation. The sixth-order term is unnecessary for the planar proof. This notebook treats the statement of Conjecture 9.1 supplied with the research request. Bibliographic priority and the text of the cited September 2026 preprint were outside the offline verification.

The same calculation proves generic injectivity of the pointwise quartic symbol in every finite dimension. In three dimensions it also identifies exceptional families and tests whether their first derivatives extend to a symmetric second derivative. A classification of all full-support ternary cubics remains open here. All derivatives in this notebook are in a fixed Euclidean frame. A frame chosen at a point stays fixed during differentiation.

## 2. Solving the endpoint problem order by order

Set the endpoints to $x\pm\epsilon h$ and the time interval to $[-1,1]$. Write the geodesic as $x+\sum_{n\ge1}\epsilon^n y_n(t)$ with $y_1=th$. Each higher coefficient vanishes at both endpoints. This is a finite Taylor computation for a smooth connection: local smooth dependence follows from the inverse function theorem for the endpoint map at zero velocity. Analyticity of the field is unnecessary.

For a polynomial forcing $f$, take any twice primitive $q$ and set
\[
 Gf(t)=q(t)-\tfrac{1-t}{2}q(-1)-\tfrac{1+t}{2}q(1).
\]
Then $(Gf)''=f$ and the endpoint values vanish. Let $s=+1$ or $-1$ be the sign of the connection. With all tensors evaluated at the center, the following recursion determines the full sixth-order coefficient in any dimension:
\[
 y_n=-sG\sum_{m=0}^{n-2}\frac1{m!}
 \sum_{i_1+\cdots+i_m+j+k=n}
 D^m K[y_{i_1},\ldots,y_{i_m}](y'_j, y'_k).
\]
Indices in the inner sum are positive. Reversing time exchanges the endpoints, so odd midpoint coefficients vanish. Adding the two signs retains exactly the terms with an even number of tensor factors. The raw results give every surviving contraction and its exact rational coefficient, including all 27 at degree six. The notation `K[U,V] (a,b)` means $D^2K[U,V] (a,b)$. This recursion together with the table below specifies the expansion without choosing coordinates.

Put $A=K(h,h)$, $B=(D_hK)(h,h)$. Then $y_2=s(1-t^2)A/2$. The part of $y_3$ linear in $s$ is $s(t-t^3)B/6$. In the sign-even part of $-y_4''$, the three terms are $(1-3t^2)K(h,B)/3$, $(1-t^2)(D_AK)(h,h)/2$, and $-2t^2(D_hK)(h,A)$. Since $(-G1)(0)=1/2$ and $(-Gt^2)(0)=1/12$, adding both signs gives
\[
 M_+ + M_- -2x
 =\frac{\epsilon^4}{12}\{2K(h,B)+5(D_AK)(h,h)-4(D_hK)(h,A)\}
 +\epsilon^6 S_6+O(\epsilon^8).
\]
There is no residual quadratic term. This determines the sign and normalization for endpoints defined by a half-displacement $h$.

| Sixth-order contraction | Coefficient |
|---|---:|
| `K[K[] (K[] (K[] (h,h),h),h)] (h,h)` | -11/90 |
| `K[K[] (K[] (h,h),K[] (h,h))] (h,h)` | 7/90 |
| `K[K[] (K[] (h,h),h)] (K[] (h,h),h)` | 1/15 |
| `K[K[] (h,h),h,h] (h,h)` | 1/40 |
| `K[K[] (h,h)] (K[] (K[] (h,h),h),h)` | -8/45 |
| `K[K[] (h,h)] (K[] (h,h),K[] (h,h))` | 1/20 |
| `K[K[h,h] (h,h)] (h,h)` | 7/180 |
| `K[K[h] (h,h),h] (h,h)` | 1/60 |
| `K[] (K[K[] (K[] (h,h),h)] (h,h),h)` | -1/30 |
| `K[] (K[K[] (h,h)] (K[] (h,h),h),h)` | -1/10 |
| `K[] (K[K[] (h,h)] (h,h),K[] (h,h))` | 13/90 |
| `K[] (K[] (K[K[] (h,h)] (h,h),h),h)` | -13/90 |
| `K[] (K[] (K[] (K[h] (h,h),h),h),h)` | -1/15 |
| `K[] (K[] (K[] (h,h),K[h] (h,h)),h)` | 1/90 |
| `K[] (K[] (K[] (h,h),h),K[h] (h,h))` | -1/15 |
| `K[] (K[] (K[h] (K[] (h,h),h),h),h)` | 4/45 |
| `K[] (K[] (K[h] (h,h),h),K[] (h,h))` | 1/15 |
| `K[] (K[] (h,h),K[h] (K[] (h,h),h))` | -4/45 |
| `K[] (K[h,h,h] (h,h),h)` | 1/90 |
| `K[] (K[h] (K[] (K[] (h,h),h),h),h)` | 1/45 |
| `K[] (K[h] (K[] (h,h),K[] (h,h)),h)` | 1/15 |
| `K[h,h,h] (K[] (h,h),h)` | -1/45 |
| `K[h,h] (K[h] (h,h),h)` | -1/180 |
| `K[h] (K[] (K[] (K[] (h,h),h),h),h)` | 2/15 |
| `K[h] (K[] (K[] (h,h),K[] (h,h)),h)` | -2/45 |
| `K[h] (K[] (K[] (h,h),h),K[] (h,h))` | -1/45 |
| `K[h] (K[h,h] (h,h),h)` | -1/45 |

## 3. Binary cubics and the differentiated obstruction

Represent a cubic by its tensor entries $(a,b,c,d)$, so its polynomial is $aX^3+3bX^2Y+3cXY^2+dY^3$. Write $J=(v_0,\ldots,v_7)$ for the four entries of $D_1 C$ followed by those of $D_2 C$. Expanding the quartic into its two output components gives $L(C)J=0$ with ten rows. The row order is the first output with $Y$ exponent from zero to four, then the second output in the same order. Since $L$ is linear in $C$, at a point of a smooth solution,
\[
 L(C)D_iJ + L(D_i C)J = 0.
\]
This equality is the additional integrability test used below. The pointwise quartic alone admits nonzero derivatives.

The trace covector is $(a+c,b+d)$. If it is nonzero, choose an orthonormal frame with first axis along the trace and rescale the entire field by a fixed nonzero number to normalize the first trace component to one. Homogeneity preserves both quartic equations used here. This gives $C=(1-c,b,c,-b)$. Exact rational Gröbner reduction of all 45 maximal minors gives the ideal $(b,c^2-c)$. Thus the only exceptional chart points are $(b,c)=(0,0),(0,1)$. Independently of that Gröbner computation, six polynomial row combinations in Lean prove directly that any nonzero kernel vector forces one of those points. If the trace vanishes, the polynomial is a real linear combination of the real and imaginary parts of $(X+iY)^3$. A rotation and rescaling reduce any nonzero such cubic to $(1,0,-1,0)$, whose kernel is zero. In particular the rank over $\mathbb Q(a,b,c,d)$ is exactly eight and the nullspace is zero. Specializing to $(1,0,0,1)$ already witnesses it.

| Cubic representative | Rank | All first derivatives allowed at a point by the quartic |
|---|---:|---|
| Zero | 0 | All eight components |
| $X^3$ | 7 | $J=(0,0,0,0,0,0,0,t)$ |
| $3XY^2$ | 7 | $J=t(-1/4,0,-1/2,0,0,-1/8,0,1)$ |
| Every other nonzero real cubic | 8 | Zero |

For $X^3$ the last row of $L(C)$ vanishes identically. Differentiate that row in direction 2. Its term containing $D_2J$ is zero, and its other term is $3t^2$. For $3XY^2$ the first row of $L(C)$ vanishes identically. Differentiate that row in direction 1. Its remaining term is $3t^2/16$. These two squares force $t=0$. Neither calculation requires an assumption that the field remains on its rank-drop locus. Both also work if the two Hessian slices are treated as independent. The usual mixed-partial compatibility therefore supplies no escape.

This proves $DC=0$ wherever $C\ne0$. At interior points of the zero set the derivative is zero by local constancy. At every other zero it follows by continuity from nonzero points. A connected open set in Euclidean space is path connected, hence $C$ is constant. Conversely, for constant $K$, if $\gamma$ is the plus geodesic, $2x-\gamma(-t)$ satisfies the minus equation with the same endpoints. Local uniqueness gives exact midpoint invariance at every order. This classifies the smooth planar solutions of the quartic PDE, and hence also the smooth solutions subject to the sixth-order condition. There is a sharper distinction at a single point. Fix either nonzero exceptional first jet. The two homogeneous sextics give fourteen equations in twelve Hessian entries and sixteen third-derivative entries. These equations are affine-linear in those 28 unknowns. A term with four tensor factors has just one spatial derivative; a term with two factors has three derivatives distributed between them. Evaluation at seven distinct projective directions determines each sextic. In both exceptional cases the resulting 14 × 28 matrix has rank 14. The raw result includes both matrices and particular solutions; Lean multiplies a square submatrix by its exact rational inverse in each case. Rescaling the nonzero free first-derivative parameter only rescales the Hessian block and the affine term. Thus in either branch the set of higher jets canceling the sixth-order defect at that point is a 14-dimensional affine space. None of these nonzero first jets passes the differentiated quartic test on a neighborhood.

For the mixed branch we realized one corrected jet as a cubic polynomial tensor field. The independent endpoint expansion now gives zero through degree six. Shooting at radii 1/200 and 1/400 gives first-coordinate defects of $-3.844\times10^{-16}$ and $-1.502\times10^{-18}$. Their ratio is about 256, consistent with the next even order. For the pure branch the affine field $(1,0,0,y)$ already cancels both orders at the origin, and fails the quartic at the neighboring point $(0,1/9)$.

## 4. Ternary strata and the dimension-independent generic result

Take $C=\sum_i e_i^{\otimes3}$. In an output equation with $h$ in a coordinate subspace, $K(h,h)$ stays in that subspace. Projecting to the same subspace commutes with all three terms of the quartic for this **diagonal** cubic. Each component of $DC$ uses at most four distinct coordinate labels. The equations grouped by an exact set of one, two, three, or four labels give respectively 1, 6, 9, or 4 unknowns and 1, 8, 18, or 16 scalar rows. Each block has trivial kernel, as checked in Lean. Every component belongs to one of these blocks for every $d$. Therefore a maximal minor is nonzero at this diagonal witness in each dimension, and full rank holds on a nonempty Zariski-open set. The generic ranks in dimensions three and four are 30 and 80. In fact one full-rank value anywhere forces global constancy on a connected domain: the preimage of that value is closed and nonempty, and is open because each preimage point has a neighborhood of full rank on which the field is constant. Any nonconstant solution must therefore take exceptional values everywhere. For an arbitrary tensor, projecting to a plane introduces normal contractions, so this argument does not transfer planar rigidity to every higher-dimensional field.

For a ternary tensor supported on a plane, align its null direction with axis 3. Group the derivative components by the number of indices equal to 3. In the nonzero binary trace chart from section 3 the five maximal-minor ideals are as follows. The zero ideal in the last row means the purely normal derivative is always free at first order.

| Normal indices | Matrix shape | Generators over the rationals |
|---:|---:|---|
| 0 | 10 × 8 | $b, c(c-1)$ |
| 1 | 13 × 10 | $b^4-b^2/4,bc,c^2$ |
| 2 | 10 × 7 | $b^2,bc,c^2(c-1)$ |
| 3 | 7 × 4 | $b^2,bc,c^2$ |
| 4 | 4 × 1 | zero ideal |

The generic plane block therefore has just the purely normal derivative. The extra trace-chart cases occur at $(b,c)=(0,0),(0,1),(\pm1/2,0)$. Reflection exchanges the two signs. A trace-free plane cubic is represented by the harmonic cubic of section 3. In these representatives, the kernel dimensions are respectively 8, 3, 2 and, for the harmonic cubic, 2.

To prolong the equation in three dimensions, write $J=\sum z_iJ_i$ in an exact kernel basis. Stack the three differentiated systems using the **same** 60 Hessian variables (six symmetric derivative pairs and ten cubic entries). Project onto the rational left nullspace to eliminate the Hessian exactly. The resulting homogeneous quadrics in the $z_i$ are necessary and sufficient for this linear Hessian lift. For the ordinary plane case the surviving normal scalar satisfies $z_0^2=0$. For the mixed, extra and harmonic plane representatives the resulting ideals contain the square of every kernel coordinate. The harmonic example needs the shared Hessian for this test. With three independent Hessian slices a spurious direction survives.

At the pure cube, the exact eight-dimensional kernel consists of the arbitrary binary jet on the orthogonal plane. On that plane the differentiated equations require $L(T)J=0$ for each cubic $T$ in the image of this binary jet. If that image contains a nonzero $T$, section 3 applies to it. For a pure $T$, the image of every kernel jet consists of cubes along the perpendicular line. For a mixed $T=3XY^2$, its kernel image is spanned by $-X^3/4-3XY^2/2$ and $-3X^2Y/8+Y^3$. Neither image contains its own $T$. This rules out a real nonzero jet. The raw complex Gröbner ideal at the pure cube is positive dimensional, so a zero-dimensional complex-ideal assertion here would be false.

We also eliminated the maximal minors for the three-dimensional family $Z(3X^2+3bY^2+cZ^2)$. The two reflection parities split the matrix into four blocks. For $b\ne0$ it has full support. Its only rank drops then occur at $(b,c)=(1,0),(-1,0),(1,3)$. The middle cubic rotates into a multiple of $XYZ$. At all three representatives the shared-Hessian test forces all first derivatives to vanish. The raw results include the ideals, bases and prolongations, and an additional orthogonal sum of a mixed binary cubic and a cube. These higher-dimensional stratum calculations are exact Python computations. The Lean diagonal-block certificate covers the generic-rank argument. The general full-support ternary exceptional locus and its smooth solutions remain unclassified.

## 5. Independent endpoint and matrix experiments

The shooting code solves for both initial velocity components independently for the two signs. It integrates the IVP from the left endpoint by a time-Taylor series, separate from the boundary Green recursion. Calculations use 65 decimal digits and time degree 34, with a degree-48 repeat for the sixth-order escape. The recorded endpoint residual belongs to the truncated IVP. It is a diagnostic, not an interval bound for the infinite series. Constant binary cubics from both exceptional strata, a generic cubic and a harmonic cubic all gave midpoint defects below $2\times10^{-44}$ at the tested separations. A noncommuting constant ternary $XYZ$ and the diagonal witnesses in dimensions three and four supply further positive controls.

The affine field $(-2x,-y,1-4x,8y)$ realizes the nonzero mixed-cubic kernel at the origin. With $h=(1,2)$ the quartic vanishes and the sixth-order coefficient is $(284/15,296/15)$. At radius 0.01 the second component of the measured defect was $1.97825\times10^{-11}$. At radius 0.005 it was $3.08526\times10^{-13}$. The first derivative can occur at one point of this affine field, but the neighborhood invariance fails. A separate nonlinear scalar check using the affine coordinate $\int^x\exp(\pm\int^u K)\,du$ gives quartic coefficient $1/4$ and sixth-order coefficient $-5/18$ for $K=1+x+2x^2-3x^3$. This exercises the higher spatial derivatives absent from affine shooting.

For SPD inputs, let $X$ be the positive solution of $XA^{-1}X=B$. Then $XB^{-1}X=A$. The arithmetic and harmonic iterates $A',H'$ obey $X(H')^{-1}X=A'$, so they have the same geometric mean. In coordinates whitened by $A$, both iterates are functions of the same positive matrix. In a scalar eigendirection their product is invariant. With $g=\sqrt{ab}$ and $r=(a-g)/(a+g)$, one arithmetic step sends $r$ to $r^2$ once $b=g^2/a$. This gives quadratic convergence. The paired power means use $m_p=(a^p+b^p)^{1/p}/2^{1/p}$ and $m_{-p}=ab/m_p$ in those coordinates. We tested $p=1,1/2,1/4$.

The 2 × 2 Lean laws use cleared matrix equations. With $t=\sqrt{\det B/\det A}$ and $N=B+tA$, they give $N\operatorname{adj}(A)N=(\operatorname{tr}(\operatorname{adj}(A)B)+2t\det A)B$. Thus dividing $N$ by the positive square root of $\operatorname{tr}(A^{-1}B)+2t$ gives the positive Riccati solution. The reflected equation for the next arithmetic and harmonic pair is certified independently. Positivity and the positive-root choice are used in the mathematical interpretation.

Each CPU example uses two independent seeded orthogonal eigenbases with geometric spectra from 1 to the indicated condition number. The comparison eigendecomposes both the input and the symmetrized whitened product. For an independent reference, factor $A=LL^T$, $B=RR^T$ and compute $L^{-1}R=U\Sigma V^T$. Then $X=(LU)\Sigma(LU)^T$. This avoids squaring the relative factor's condition number. Both are floating-point evaluations of exact formulas. The stopping rule uses the first arithmetic iterate within $10^{-12}$ relative Frobenius error of the SVD reference. The raw file also records the discrepancy from the requested eigen baseline.

| d | Condition | AH steps | AH ms | Eigen ms | Eigen error | SVD ms | Half-power steps / ms | Quarter-power steps / ms | MPS AH ms / error |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 100 | 7 | 0.315 | 0.186 | 8.29e-15 | 0.143 | 5 / 0.127 | 5 / 0.183 | 62.157 / 3.90e-07 |
| 32 | 10000 | 10 | 0.458 | 0.181 | 3.58e-12 | 0.130 | miss / 0.177 | miss / 0.193 | 85.607 / 4.45e-06 |
| 32 | 1000000 | 13 | 0.586 | 0.189 | 1.44e-08 | 0.130 | miss / 0.167 | miss / 0.192 | 110.125 / 1.66e-04 |
| 64 | 100 | 7 | 0.612 | 0.719 | 1.22e-14 | 0.427 | 5 / 0.374 | 5 / 0.395 | 73.814 / 4.55e-07 |
| 64 | 10000 | 10 | 0.857 | 0.677 | 8.55e-12 | 0.375 | miss / 0.409 | miss / 0.463 | 112.482 / 4.62e-06 |
| 64 | 1000000 | 13 | 1.136 | 0.687 | 2.07e-08 | 0.405 | miss / 0.455 | miss / 0.465 | 159.694 / 1.76e-04 |
| 128 | 100 | 7 | 1.927 | 2.860 | 1.94e-14 | 1.531 | 5 / 1.572 | 5 / 1.487 | 99.968 / 5.08e-07 |
| 128 | 10000 | 10 | 2.799 | 2.838 | 6.39e-12 | 1.501 | miss / 1.517 | miss / 1.696 | 142.657 / 4.30e-06 |
| 128 | 1000000 | 13 | 3.695 | 2.741 | 9.64e-09 | 1.365 | miss / 1.545 | miss / 1.615 | 183.503 / 1.24e-04 |
| 256 | 100 | 7 | 12.292 | 13.202 | 3.96e-14 | 9.165 | 5 / 7.107 | 5 / 7.346 | 137.969 / 6.56e-07 |
| 256 | 10000 | 10 | 17.239 | 12.948 | 6.37e-12 | 8.848 | miss / 7.100 | miss / 7.173 | 204.329 / 8.53e-06 |
| 256 | 1000000 | 13 | 22.794 | 12.788 | 1.08e-08 | 8.669 | miss / 6.502 | miss / 7.040 | 259.893 / 3.52e-04 |

On the Apple M1 Max, CPU inputs and outputs were float64; timings are median milliseconds over five warm complete calls. The process requested one Accelerate thread. The power-mean timing includes its generalized spectral setup and reconstruction. Misses were timed at the predeclared limit of 22 steps. Input generation, reference formation and the external accuracy checks are excluded from method timings. The raw data give a warm single arithmetic–harmonic step, reference formation, power-mean setup and synchronized MPS input transfer. The CPU arithmetic–harmonic kernel uses Cholesky solves, while MPS uses float32 matrix inverses. MPS lacks float64 and its native symmetric eigensolver was unavailable. Its timings use the corresponding CPU iteration count. Even rounding the accurate largest answer once to float32 incurs relative error above $2\times10^{-8}$.

Probe 837 concerns covectors transported into a common metric frame. This test measures the cost and accuracy of a two-metric geometric mean once the matrices have compatible coordinates and variance. Its applicability to downstream donor fusion has yet to be measured.

## 6. Replay and proof boundary

Run from the repository root with local dependencies and the installed Lean toolchain.

```sh
export ELAN_TOOLCHAIN=leanprover/lean4:v4.36.0
export VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH=.:crystal_brain
python3 -B -W error analysis/951_astra_nielsen_okamura_rigidity_conjecture.py --dry-run-cpu
python3 -B -W error analysis/951_astra_nielsen_okamura_rigidity_conjecture.py
python3 -B -W error -m pytest -q tests/test_951_nielsen_okamura_rigidity_conjecture.py
```

The standalone module imports Init. Its `binaryChecked` theorem takes the actual contraction defining the quartic and its directional product-rule equations in a normalized trace or harmonic frame. It proves both derivative cubics vanish over any characteristic-zero field admitting the specified field operations. It includes a direct conversion from vanishing for all $h$ to ten vanishing polynomial coefficients. The six row-combination identities are universal polynomial identities checked by the kernel. The Green calculation checks the rational time integrals and endpoint conditions for the enumerated trees. The analytic existence of smooth local midpoints, the rotation into a real normal form, the treatment of the zero set, and the connectedness argument are supplied in sections 2 and 3. There is no end-to-end Lean theorem about smooth manifolds in this experiment.

The raw result records the source digest and the Probe 866 readings. Most readings name defined propositions whose full statements are in the standalone module; the scalar rational theorem is also audited with explicit binders. Exact algebra and finite shooting have distinct roles. A finite list of shooting tests cannot establish local invariance for an arbitrary field. The open task in dimension three is to analyze full-support cubics beyond the families above that admit a nonzero first jet with a compatible common Hessian, and then test their sixth-order compatibility. An exact elimination entry point for any rational representative is `ternary_prolongation`.
