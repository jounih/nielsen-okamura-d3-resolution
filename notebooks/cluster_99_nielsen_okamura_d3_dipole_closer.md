# Cluster 99 · Dipole normalization and the remaining ternary curves

## 1. The gauge and the question

**Every two-dimensional component at nonzero trace in the normalized chart has deficient support.** The potential full-support obstruction to Nielsen–Okamura Conjecture 9.1 in dimension three is confined to curves and isolated points. Its real shared-Hessian feasibility is unresolved.

Use the ordinary Euclidean Laplacian and the polynomial convention P(X)=C(X,X,X). For a linear form ℓ, Δ(|X|²ℓ)=10ℓ. Hence ℓ=ΔP/10 and H=P−|X|²ℓ give the unique decomposition with ΔH=0. In particular (∇ΔP)/5 is **twice** the coefficient vector of ℓ. The two unit normalizations in the question differ by a factor of two. We use unit ℓ when writing P=|X|²z+H. In the computation, we rotate z to slot zero and normalize the tensor trace to one, as in Probe 954. The polynomial then has ℓ=3x/5. Multiplication by 5/3 restores unit ℓ. Scaling by a nonzero constant preserves the rank question and shared-Hessian feasibility.

For an explicit coordinate proof, group the ten monomials by parity. In the row for x, write a,b,c for the coefficients of x³, xy², xz². Its Laplacian coefficient is 6a+2b+2c. Adding |X|²vx adds v to all three entries. There are three such rows, and xyz has zero Laplacian. The two independent harmonic coordinates in each row together with xyz give seven. The three dipole coordinates account for the remaining dimensions. The Lean statement proves existence and uniqueness over every commutative ring with a specified inverse of ten. This includes the real case by specialization.

A real transverse rotation diagonalizes the restriction of C(x,·,·) to the plane normal to the trace. The lexicographically ordered tensor entries become
$$
C=(1-2t,-p-r,-q-s,t+u,0,t-u,p,q,r,s).
$$
Tensor entries omit the multinomial factors. This chart is precisely the earlier dipole gauge, including the repeated-eigenvalue case. Its six coordinates are not independent orbit invariants on that exceptional set. All spatial differentiations below use a fixed Euclidean frame. The jet has 30 entries even for a symmetric representative.

## 2. The known affine surfaces and their specialized Hessians

A normal annihilating all tensor slices is perpendicular to the trace, so write it as (0,n,m). The contraction equations reduce to
$$
 (t+u)n=(t-u)m=pn+qm=qn+rm=rn+sm=0.
$$
The omitted 00 equation is the negative sum of the last two diagonal contraction entries. A nonzero normal exists exactly on the following union.

| Component | Equations | Parametrization |
| --- | --- | --- |
| First plane | t=u, q=r=s=0 | free t,p |
| Second plane | t=−u, p=q=r=0 | free t,s |
| Cone | t=u=0, pr=q², ps=qr, qs=r² | (p,q,r,s)=α(a³,a²b,ab²,b³) |

For the cone, p≠0 gives (p,q,r,s)=p(1,v,v²,v³), with v=q/p. At p=0 only the last slot is free. The cone is irreducible as the affine cone over the twisted cubic. If both normal coordinates are nonzero the transverse eigenvalues vanish and the three minors follow. Otherwise one obtains a plane. Conversely the two-column matrix with rows (p,q),(q,r),(r,s) has a nonzero kernel when all three minors vanish. Lean checks this equivalence over fields of characteristic different from two.

Rotate each real support plane to the first two axes. With binary trace normalized, the binary entries are (1−c,b,c,−b). The complete binary-block rank calculation in Probe 951 leaves a single purely normal first jet except at (b,c)=(0,0),(0,1),(±1/2,0). Directly specializing L and the common 135-by-60 Hessian system gives the following witnesses.

* At an ordinary point the last index of J is its only free coordinate, with amplitude a. Row 134 of the differentiated equations has zero Hessian coefficients and quadratic contribution 3a². This single specialized left-null row suffices.
* At (0,1) there are three jet amplitudes. Combining differentiated rows 0, 5, 32 and 134 with weights 16/3, −1/6, 1/4 and 1/3 gives the sum of their three squares. At (1/2,0) ten rows give the sum of two squares. Reflection handles the other sign. The raw record gives every rational coefficient. The Lean certificate rebuilds the tensor contractions, certifies the ranks and the jet bases, cancels every shared Hessian coefficient and checks positivity of the diagonal coefficients after clearing denominators.
* At (0,0) the earlier pure-cube real-radical certificate applies. Harmonic binary forms at trace zero are covered by Probe 954. Intersections of chart components require no assumption that the field or its derivative stays in its support plane.

Thus the shared-Hessian equation eliminates every real first jet on the three surfaces. The remaining issue is whether there are further surfaces. The following count takes place over the algebraic closure.

## 3. A finite projective section with length at most 35

Homogenize the six-coordinate chart using h in place of 1 in its first tensor entry. In projective six-space take the four-plane with coordinates [h:x:y:z:w] obtained by setting the shape coordinates to hB+xD₁+yD₂+zD₃+wD₄, where
$$
 B=(0,0,0,1,2,3),\quad D_1=(1,0,0,0,0,0),\quad D_2=(-1,3,2,-3,0,3),
$$
$$
 D_3=(0,1,-1,-3,3,-3),\quad D_4=(2,-1,3,2,-2,1).
$$
The D's together with the last two coordinate directions form a basis of determinant 17. For the finite-module calculation put w−2h=1, retaining x,y,z,h as independent variables. The homogeneous leading pencil in these four variables has no rank drop on its projective three-space. Indeed, at degree six the 45 symbol rows multiplied by all degree-five monomials span all 2520 jet monomials. The square coefficient matrix is invertible modulo 101 and 1009, so is invertible over the rationals. This projective three-space is the center of linear projection to a projective plane. It misses the entire projective rank locus. Every projection fiber is finite since a positive-dimensional projective subset of a four-plane meets its hyperplane at the center.

Here are the details of the stronger length calculation. Take the polynomial module with 30 jet slots modulo the row relations. Its support is the rank locus. At a cubic C its fiber dimension equals the nullity of L(C), by row-column duality. Multiply the rows by monomials and eliminate leading pivots in degrees one through six. After the lower-degree remainders are substituted, the successive numbers of free slots through each degree are 105, 225, 375, 525, 630 and 630. The chosen pivots lift to characteristic zero by using the selected unit minors. Each row identity expresses its pivot slot in terms of lower-degree slots and current free slots. Every module element can now be expressed in at most 630 slots. Four 630-square matrices Xᵢ give representatives for multiplication by the four variables on these slots.

In a commutative polynomial module, each row of XᵢXⱼ−XⱼXᵢ is zero, as is its right multiple by any Xₖ. On the dual the commutators leave 450 dimensions. Imposing their first multiples leaves 35, stable under further multiplication. For the upper bound alone, the raw record supplies 595 specific independent rows of these relations, with 595 pivot columns. The selected determinant is 14 modulo 101. This proves length at most 630−595=35 over the rationals. It requires no assumption about lifting numerical eigenvectors. For characteristic-zero reduction choose the same leading pivot columns as in the record, invert that square submatrix over the rationals and express the remaining columns in its basis. All resulting denominators are units at 101.

Arithmetic in the modular panels uses binary64 to multiply exactly represented integers. Residues are reduced between products. Even a dot product of 2520 residues below 1009 is below 2⁵³. The 48-column panel updates, the multiplications of the provisional 630-slot bases and the explicit minor check stay within this bound. The only square zero test in the characteristic-zero upper bound is nonvanishing of integer minors after denominators are cleared. Numerical SVD plays no part in it.

## 4. Where all 35 dimensions go

Use h=1 for affine points of the four-plane. Its intersections with the two planes of section 2 have w=8 and w=−8/7. The cone supplies the three distinct roots of
$$
311w^3-6152w^2+30496w-5872=0.
$$
All three are real. The shape-position Gröbner basis expresses x,y,z uniquely as polynomials in w. The raw record gives the full bases and the primitive irreducible eliminants. These five points each have at least one jet.

At h=0 use w=1. Points with h=w=0 would belong to the excluded center. Let F be the 3-by-9 flattening of the resulting harmonic tensor. For binary cubics set its three-row minors to zero. For the scalar Gram condition impose FFᵀ proportional to the identity using five quadrics. Gröbner reduction over the rationals gives x=X(z), y=Y(z) in each case. The binary eliminant is irreducible of degree ten, with two real roots. The scalar Gram eliminant is irreducible of degree five, with one real root. They are coprime. Their exact coefficients and rational coordinate polynomials are in the raw record. There are fifteen distinct geometric points. The count includes the nonreal roots.

Why do all these points belong to *surfaces* of generic nullity at least two? A real binary harmonic representative is a rotated scaled copy of the binary harmonic normal form, and a real nonzero harmonic tensor with scalar Gram is a rotated scaled copy of xyz, by Probe 954. Each has nullity two. Each complex projective rotation-orbit closure in the full projective space of harmonics has dimension three. The projective stabilizers are finite, as seen from the three linear factors of xyz or the binary support plane and three distinct factor lines of the binary harmonic. Each orbit closure is defined over the rationals and is contained in the closed locus of nullity at least two. Intersect it with the hyperplane C₀₁₂=0 that defines the transverse-diagonal trace-zero chart. Every intersection component through one of our points has dimension at least two by the hyperplane dimension theorem, and at most two by finiteness of the projection. Irreducibility of each eliminant, its real conjugate and the rational equations of the orbit closure put *all* its Galois conjugates on this intersection. This argument uses the real orbit classification only at real representatives.

For completeness, compare generic and special lengths. The module on the projective support pushes forward along the finite projection to a coherent module on the base. Over the patch w−2h≠0 this can also be seen directly from the 630 generators. Its generic rank is bounded by the length of the tested fiber, hence by 35. Every projective surface component maps onto the base plane. Its degree equals the degree of this linear projection on that component, since the center is disjoint. A proper complementary linear section meets a reduced surface in at most its degree many distinct points. Equivalently, intersect with two hyperplanes properly and count positive intersection multiplicities. Therefore the three known affine closures contribute generic module rank at least five. The sections of the harmonic orbit closures contribute at least twice fifteen. For this count assign each distinct section point to one surface through it, and count each surface only once. Generic module rank over a reduced component is at least its generic fiber nullity; a possible thickening only increases the length over the generic base. The affine and harmonic surfaces are distinct because the latter lie in h=0. The total lower bound is 35. Any other surface would add at least one. This proves exhaustion of the two-dimensional components at h≠0 and, separately, exhausts the special four-plane set-theoretically.

## 5. The split curve, and an exact equation for the remaining search

Start from 3XY²+kZ³ with real k≠0. With b=1/(1+k²) and c=k²b², choose the unit trace axis proportional to (1,0,k), and transverse axes along Y and (−k,0,1). Normalize the magnitude of the trace. The chart coordinates are
$$
(t,u,p,q,r,s)=((b+c)/2,(b-c)/2,0,-kb,0,kb²).
$$
In particular this is a parametrized curve of *rank drops*. Its first jet fails the differentiated test for every nonzero k by Probe 953. Before quotienting by rotations or scale one can ask whether another component meets this family. Work in the original fixed frame, pinning a nonzero entry of its unique projective jet. The incidence Jacobian has 29 free jet columns and ten unrestricted cubic columns. The recorded 34-row minor is
$$
 -5826613539137126400\, k^{12}.
$$
The Lean certificate verifies the index grading that makes the determinant a single power of k. It checks invertibility at one modulo 101 after clearing the jet columns. The exact integer scalar in this display uses the rational jet normalization and comes from the separate symbolic determinant. At every k≠0, the implicit function theorem bounds local incidence dimension by five. Three independent infinitesimal rotations, scaling, and variation of k supply five independent tangents to the known family. The variations of scale and k change only the two original nonzero coefficient slots. Rotations create the other monomials in three independent directions. Thus the known family is open locally inside the five-dimensional smooth zero set of the selected equations. The other incidence equations vanish on it. The kernel is one-dimensional, so locally pinning its projective coordinate loses no branch. This rules out another branch through every nonzero split representative.

As a control, move the projection base from (0,0) to (31/13,1/13), the exact image of k=1 under this choice of coordinates. Both modular calculations now give length at most 36. The rational intersections again give two plane points, three cone points and fifteen harmonic points at infinity, all distinct in their respective charts. The split point lies outside the deficient support and has nullity one. It accounts for the additional dimension. Its test-section coordinate is in the raw record; k−1 is the defining polynomial for the selected family parameter. It supplies no feasible nonzero jet.

Interchanging the transverse eigenaxes gives a second parametrization in the same chart by replacing (u,p,q,r,s) with (−u,s,−r,q,−p). In both orderings the base map is rational of degree four. Eliminating k between U=U(k) and V=V(k) gives two distinct irreducible plane quartics. The penultimate subresultant is linear in k, giving a rational inverse generically. The raw record includes both primitive implicit polynomials and both inverses. In the second ordering k=1 projects to (539/211,85/211). A third complementary four-plane through this base gives the same length 36, with the same accounting. Across the six modular calculations for these first three four-planes the complete characteristic polynomial of multiplication by h agrees with the independently recovered rational coordinate polynomials: each affine w gives h=1/(w−2) and the thirty harmonic jet slots give h=0.

These controls also exclude an *additional curve mapping onto either of the two split quartics*. At the chosen base on each quartic the computed gradient is nonzero. Pull the quartic back to each known projective surface. Every section point on that surface lies on a curve in this pullback by the principal ideal theorem. Finiteness makes each such curve dominate the quartic. Over the smooth test base point, the number of distinct points of each reduced curve is at most its generic degree: on normalizing the source, each of these points has a preimage, and a finite torsion-free module over the local discrete valuation ring is free. The harmonic curves carry generic nullity at least two. These pullbacks thus contribute at least 35 to the generic fiber length on the quartic. The split curve supplies one further point generically, since it is birational to its image and is generically distinct from the known surfaces. The special test length bounds the generic length from above by 36. An additional curve dominating this quartic would exceed the bound. An unknown isolated point, or an intersection with a curve projecting elsewhere, still requires a fiber test.

An explicit necessary base equation can accelerate work on other fibers. Write an arbitrary homogeneous chart vector as
$$
 hB+xD_1+yD_2+zD_3+wD_4+Ue_r+Ve_s.
$$
On w−2h≠0 normalize w−2h=1. The two base parameters are U,V in this patch. Add U L(eᵣ)+V L(eₛ), using the linear parts, to the constant matrix of section 3. Its leading matrices and all selected leading pivots stay fixed. The four multiplication matrices consequently have polynomial entries in U,V with constant rational denominators. Using the recorded commutator rows, right multiples and columns gives an explicit polynomial D(U,V) by one determinant. Its definition includes the order of the rows, their multipliers, and the basis order in the script. D(0,0) is 14 modulo 101. Its vanishing is necessary for an additional branch in this patch. Indeed at D≠0 the finite module has at most 35 generators locally and generic rank 35. It is locally free there: a surjection from a free module of rank 35 has zero kernel by passage to the fraction field and torsion freeness of the source. A module free over the base has no associated prime over a nonzero base prime. Thus a lower-dimensional component cannot be supported there. This argument does not divide out the line w−2h=0; that line is included in the remaining base search. The polynomial may contain extraneous factors.

There is an independent check on the omitted base line. Use homogeneous base coordinates [w−2h:U:V] and take [0:1:3] and [0:1:4]. Set U=1, so w=2h and the same homogeneous leading reduction applies. In computing the rational affine intersections at h=1, the last elimination variable now denotes U before this rescaling. Its reciprocal is the eigenvalue of multiplication by h. Each section has the expected five affine shapes and fifteen harmonic shapes. At [0:1:4] both primes give length 35. At [0:1:3] the bound is 35 at prime 1009 but only 39 at prime 101. The four extra modular eigenvalues there are an arithmetic specialization effect: the independent upper bound at 1009 and the characteristic-zero lower count already agree. This is a concrete reason to distinguish a finite-field jump from an additional complex or real branch.

The smooth-base-point degree argument of the preceding paragraphs now applies to the pullback of the base line as well. No additional curve maps onto that line. Because the projection is finite, every still-possible curve maps to an affine factor of D other than the two known quartics. Isolated points or intersections can still map to any of these three excluded generic base curves. The full fiber test retains them.

For exact membership throughout the original real trace chart retain the following equations, including on the missing projective patch. Take L(C) from the three contractions of Probe 951. Form the 135-by-60 matrix S by placing the three copies of L on symmetric derivative pairs, and put q(J) in block i equal to L(Jᵢ)J. The unresolved feasibility set consists of
$$
 L(C)J=0,\qquad J^\top J=1,\qquad
 \operatorname{rank}[S(C)\mid q(J)]=\operatorname{rank}S(C).
$$
Require flattening rank three and rank five of the map X↦([X,Cᵢ]) on traceless symmetric X. The latter excludes orthogonal splits: real symmetric commuting X with unequal eigenvalues gives a common orthogonal eigenspace decomposition, and a split supplies a commuting projection. Previously closed cases can be removed explicitly, including the normalized axial and trace representatives. On any stratum take independent columns T spanning S. The last equation is equivalently the vanishing of the squared norm of q projected onto the orthogonal complement of T. It is precisely the specialized left-cokernel test, with no division by a minor that vanishes on that stratum. The projection of this real set to the six cubic coordinates has dimension at most one. The degree-three, degree-five and degree-ten polynomials above are *section* eliminants. They do not define a new feasible residual curve. No such curve or isolated point has been isolated here. The complete real-radical decomposition of the curve-and-point remainder is open.

## 6. Numerical controls, kernel boundary and replay

Twelve deterministic starts were screened in the six-dimensional unit-trace chart for normalized tensor support, commutant singular value and distance in chart coordinates from the axial family. Each starts with the least right singular vector. We fitted L(C)J=0 together with unit jet norm, with no symmetry constraints on C or J. The three best numerical endpoints were refined by 65-decimal-digit SVD Newton updates. They returned to numerically split tensors. Two further 65-digit refinements required all three separation margins to remain above 0.10 at every accepted step, with a decreasing incidence residual. Neither produced a separated zero. The records include unsuccessful fits and all initial and final margins. This search has no role in the real exhaustion proof.

For shooting, extend the known k=1 split cubic by its exact linear first jet in a fixed frame. Shoot both signs independently around center (1/10,0,0), direction (1,2,1), at radii 1/200 and 1/400, at 65 decimal digits with time-Taylor degree 26. The first component of the midpoint defect decreases from about 1.92 × 10⁻¹¹ to 1.20 × 10⁻¹² on halving the radius. This controls a specified, already obstructed field. The endpoint residuals pertain to the truncated integrator. A pointwise cubic value does not determine a geodesic boundary problem for a varying field.

| Lean 4.36.0 declaration in Astra977 | Scope |
| --- | --- |
| decompositionChecked | Existence and uniqueness for all ten monomial coefficients when ten is invertible. |
| branchesChecked | Necessary and sufficient support equations for the two planes and the cone. |
| normalSquareChecked | The single purely normal square forces zero amplitude in characteristic zero. Python verifies its location in the symbol. |
| mixedSquareChecked, extraSquareChecked | Actual tensor contractions, kernel bases and positive shared-Hessian squares at the two exceptional binary forms. |
| splitMinorChecked | Nonzero graded incidence minor along the full nonzero split pencil, via the exponent check and a modular inverse at one. |

Probe 866 checks each English rendering against its compiled theorem type. The source defines each named proposition explicitly. The long projective module-length calculation and the ensuing degree comparison are exact computer algebra and written mathematics. They have no end-to-end Lean certificate in this probe.

From the repository root:

```sh
export ELAN_TOOLCHAIN=leanprover/lean4:v4.36.0
export PYTHONPATH=.:crystal_brain
export VECLIB_MAXIMUM_THREADS=2 OPENBLAS_NUM_THREADS=2
python3 -B -W error analysis/977_astra_nielsen_okamura_d3_dipole_closer.py --dry-run-cpu
python3 -B -W error analysis/977_astra_nielsen_okamura_d3_dipole_closer.py
python3 -B -W error -m pytest -q tests/test_977_nielsen_okamura_d3_dipole_closer.py
```

The replay calls Lean with warnings as errors, runs the fresh independent checker, audits the English types, validates the local Atlas card, and writes both JSON files. On an Apple M1 Max, preparing the four-plane coefficient matrices took 0.13 seconds. On the same 90-by-30 stacked integer symbol at prime 101, the warm complete rank call took a median 1.94 milliseconds with reduced binary64 panels and 12.42 milliseconds with SymPy domain conversion and finite-field rank. Both returned 30. All data stayed in host memory. The raw record gives the full section times, including construction of the base minor where requested. The recorded nonzero base determinant is a reproducible starting point for factoring the rank-jump ideal. Extracting the unknown components from that ideal still requires removing the known and extraneous factors, examining the base line at infinity, and testing the specialized quadratic equations.
