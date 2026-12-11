# Cluster 75 · Higher-dimensional rigidity of dual Euclidean midpoints

## 1. The statement and the reach of the result

We study the formulation recorded in Probe 951. On a connected open subset of Euclidean space, let a smooth symmetric cubic field $C$ define $K$ by $\langle K(u,v),z\rangle=C(u,v,z)$. The two connections have coefficients $+K$ and $-K$ in a fixed Euclidean frame. The hypothesis is that the sum of their local geodesic midpoints for endpoints $x-h,x+h$ equals $2x$. The conjectured conclusion is that $C$ is constant. The cited preprint and its priority were not checked externally. All arguments below start from the quartic necessary condition derived in Probe 951. The planar result and its two normal forms are used from that probe.

There are two conclusions about higher dimensions. First, an orthogonal cube summand can be removed from the first-jet calculation in *any* dimension. In dimension three this settles every nonzero orthogonally decomposable cubic value, even when the field changes its decomposition nearby. Second, a smooth solution whose values are orthogonal sums of cubes and at most one arbitrary binary cubic is constant in any dimension. A rank or multiplicity change does not invalidate this statement. The unrestricted ternary conjecture remains open in this investigation.

## 2. Differentiate in a fixed frame

Write $A=K(h,h)$, $J_u=D_uK$, $B=J_h(h,h)$ and $R=J_w(h,h)$. Write $H_{wu}=D_wD_uK$ for derivatives along constant vector extensions. $H_{wu}=H_{uw}$, and lowering the output index gives symmetry in the three cubic slots. No interchange of a derivative slot with a cubic slot is assumed. The quartic is the bilinear symbol
$$
 L(K)J(h)=2K(h,B)+5J_A(h,h)-4J_h(h,A).
$$
Hold $h,w$ fixed while differentiating. Differentiating the direction $A$ in $J_A$ accounts for the fifth term below:
$$
 D_w[L(K)J] (h)=
 2K(h,H_{wh}(h,h))+5H_{wA}(h,h)-4H_{wh}(h,A)
 +2J_w(h,B)+5J_R(h,h)-4J_h(h,R).
$$
Equivalently this is $L(K)H_{w,\cdot}+L(J_w)J=0$. A linear functional annihilating the image of $L(K)$ in the entire vector-quartic coefficient space therefore annihilates $L(J_w)J$. No derivative of that functional is taken. If $\ell$ depends on the point, it is chosen *after* differentiation.

If $A=0$, contract the displayed identity with $h$. Cubic symmetry makes the first Hessian term $2\langle H_{wh}(h,h),A\rangle$. The other two Hessian terms already contain a zero argument. The quadratic terms reduce to
$$
 5(D_R C)(h,h,h)-2\langle B,R\rangle=0.
$$
For $w=h$ this gives $5(D_B C)(h,h,h)=2\|B\|^2$. The first term has no prescribed sign by itself. A useful special case occurs if $\ker K(h,\cdot)=\mathbb R h$, with $h\ne0$. The undifferentiated vector equation gives $B=\beta h$. Then $(D_B C)(h,h,h)=\beta\langle B,h\rangle=\|B\|^2$, forcing $B=0$. A generic smooth plane section does not commute with $K$ or $J$; these derivations stay in the ambient Euclidean space.

The need for a *common* Hessian is visible at $C=X^3-3XY^2$ in three dimensions. In the zero-based lexicographic order of cubic multisets, take the normalized jet in the raw record named `harmonic.jet`. Its nonzero entries, with the derivative index written first, are $J_{0,012}=-3, J_{1,002}=-3, J_{1,112}=3, J_{2,001}=-1, J_{2,111}=1$. It satisfies $L(C)J=0$. Each of the three systems $L(C)S_w=-L(J_w)J$ has a displayed integer solution. Nevertheless all lifts in direction 0 require $H_{01,001}=12$, and all lifts in direction 1 require $H_{10,001}=-21$. The disagreement is independent of the choice of lifts. The Lean module checks the equations and incompatible components. Extending every tensor and lift by zero to extra coordinates preserves the equations, and restriction of a putative common Hessian gives the same contradiction. Thus independent left-cokernel tests alone admit nonzero jets in every dimension at least three.

## 3. Remove an orthogonal cube summand

At a single point suppose $V=U\oplus\mathbb R e$ orthogonally and $C=P+t e^{\otimes3}$ with $P$ supported on $U$ and $t\ne0$. Every jet has a derivative index and three cubic indices. Split it into pieces $J_n$ according to how many of these four indices equal $e$. Split each output coefficient in the same way, counting the output index and the four monomial indices. The three contractions with $P$ preserve this count. Each contraction with the pure cube adds one occurrence of $e$ when it is nonzero; it requires a contracted $e$ in the input. In particular the pure cube ignores $J_0$.

Here is the finite injectivity check needed for the descent. In a diagonal cubic, any nonzero matrix coefficient adds one copy of an index already appearing in the input and preserves the *set* of labels. A four-slot column therefore lives in a block with at most four distinct labels. Use sorted monomials without multinomial normalization in the rows, and symmetric tensor entries in the columns. For a fixed set of $m$ labels, relabel its $a$ active diagonal entries first. At unit active weights, the following are the ranks of the blocks:

| Distinct labels $m$ | Columns | Active counts $a$ tested | Rank for every such count |
|---|---:|---|---:|
| 1 | 1 | 1 | 1 |
| 2 | 6 | 1, 2 | 6 |
| 3 | 9 | 1, 2, 3 | 9 |
| 4 | 4 | 1, 2, 3, 4 | 4 |

The raw file records each block and an invertible row selection. Lean derives the selected coefficients from the three diagonal contractions and proves their homogeneous equations have zero kernel. For arbitrary nonzero active weights assign $u_i=t_i$ on active labels and $u_i=1$ elsewhere. Multiply each row by the product of its five weights and divide by the product of the four column weights. On a nonzero coefficient the ratio is exactly the weight of the added label. This diagonal equivalence proves the same rank statements for unequal or negative weights. If the set contains only inactive labels the entire block is zero.

For the single pure cube the symbol is consequently injective on every $J_n$ with $n>0$. Start with the row containing five normal occurrences. Its $P$ contribution vanishes, so it forces $J_4=0$. Now use rows with four, three and two normal occurrences in descending order. At each stage the $P$ term is already zero, and pure-cube injectivity forces the next jet piece to vanish. The remaining equations are precisely $L_U(P)J_0=0$. Conversely a kernel jet on $U$, extended by zero, solves the full equation. This proves an equality of kernels, including when $P=0$.

With $w,h$ and the output in $U$, the differentiated equation restricts as well. The preceding paragraph has already put the *whole first jet* in $U$, so no normal quadratic term is lost. The restricted Hessian inherits its mixed-partial symmetry. For ternary $C$ and nonzero binary $P$, the normalized planar jet theorem of Probe 951 now gives $J=0$. At $P=0$ the restricted equation reads $L(J_w)J=0$ for every $w\in U$. If the image of the binary jet contains a nonzero cubic $T$, the planar kernel classification forces $T$ to be pure or mixed. At $T=X^3$ the image of its permitted jet is contained in the span of $Y^3$. At $T=3XY^2$ it is contained in the span of $-X^3/4-3XY^2/2$ and $-3X^2Y/8+Y^3$. Neither span contains its own $T$. This proves the pure ternary case too. If the one-dimensional summand has coefficient zero, the cubic is plane-supported; Probe 951's plane-block elimination covers this branch. In the generic plane block the one pure-normal degree of freedom is eliminated by $3s^2=0$ on the null axis. The special binary shapes are treated by its shared-Hessian test.

There is a separate smooth-field corollary in every dimension. Suppose every value of the field is an orthogonal sum of cubes. By the block calculation $DC$ can then have entries only when **all four** indices belong to the radical $N=\{v:C(v,\cdot,\cdot)=0\}$. On an open set where the rank of the flattening $V\to\mathrm{Sym}^2 V^*$ is constant, $N$ has smooth local sections. For radical sections $u,v,z$, differentiate $C(u,v,z)=0$. In each term that differentiates a section there are still two radical arguments, so $D_w C(u,v,z)=0$. This eliminates the entire derivative. Locally constant-rank points are dense: in every open ball the largest attained integer rank persists on a nonempty open subset by a nonvanishing minor (rank zero throughout is immediate). Continuity and connectedness give global constancy. This proof allows varying axes, variable numbers of summands, and the zero tensor.

**One arbitrary binary summand is also allowed.** Suppose at every point the cubic is an orthogonal sum of pure cubes and at most one arbitrary binary cubic, with any number of unused directions. The planes and axes can vary. On a constant-rank open set write $N$ for the radical of the whole tensor. Differentiating on two smooth radical sections shows $J_w(n,n',u)=0$ for all $n,n'\in N$. Indeed every term from differentiating a section still contains a radical argument. The same differentiation on *one* radical section gives $J_w(n',u,z)=C(v,u,z)$ at the point, where $v=-D_w n'$ for the chosen extension. Its projection into the support is independent of that extension.

Remove the nonzero pure cubes by the preceding pointwise descent. Call the remaining support $U$. When $\dim U=2$ it carries a binary cubic $P$ of full binary support. Components of $J$ on any removed axis already vanish. There is one more kind of component with two normal indices: the derivative index may be normal and only one cubic index normal. To dispose of it, evaluate the original quartic at $h=u+\tau n$, project its output onto $n'$, and take the coefficient of $\tau$, for any $u\in U$. The $K$ term projects to zero. The terms in the other contractions that have two radical cubic arguments vanish by the previous paragraph. The remaining equation is $J_n(n',u,K(u,u))=0$. Using the one-section formula this reads $\langle K(u,v),K(u,u)\rangle=0$ for every $u\in U$, where $v$ is projected to $U$. Taking $u=v$ gives $K(v,v)=0$. Substituting $u+v$ and subtracting the equation at $u$ gives $2\|K(u,v)\|^2=0$. Hence $v=0$ by full binary support. All jet entries with two or more normal indices now vanish, including different derivative and cubic normals. This step matters because restricting to one normal at a time would miss an antisymmetric component in two distinct normal directions.

Normalize the binary polynomial at an absolute maximum on its unit circle to $P=X^3+3cXY^2+dY^3$. Then $c\le1/2$ and $(c,d)\ne(0,0)$. For a fixed $n\in N$, its one-normal coefficients are described by a two-by-two matrix $M$ and the four entries of $J_n$ on $U$. Specifically, $J_i(n,a,b)=P(M_i,a,b)$ for $i,a,b\in U$. The 13 one-normal quartic rows give a linear system on eight variables in order $(u,t,v,w,a,f,g,h)$, with the first four the rows of $M$. The raw record gives the polynomial matrix. Only its coordinate $t$ can be freely specified: if $t=0$ the entire solution vanishes. To see this with zero-based rows, rows 8 and 0 give $u=a=0$. Row 4 gives $f=0$ since $c\ne2$, and rows 1 and 9 give $v=0$. Rows 11 and 12 then give $8cdw=(d^2-4c^2)w=0$. Since $(c,d)\ne(0,0)$ these imply $w=0$. Rows 2 and 5 give $g=0$, and rows 6 and 7 give $h=0$. Lean checks this implication over a characteristic-zero field. As a separate arithmetic check the minor on rows 1, 4, 9 and columns 1, 2, 5 is $-16c(c+1)(30c^2-39c+14)$.

The map from $n$ to these eight coefficients is linear. For the four entries of $M$ this follows because $v\mapsto P(v,\cdot,\cdot)$ on $U$ is injective and has a fixed linear inverse on its image. Thus only one linear functional $t(n)$ on the *whole* radical can appear. Choose a unit normal in its representing direction if it is nonzero. Both $P$ and the entire remaining jet are supported in the same space of dimension at most three. The quartic and differentiated quartic restrict there, including their quadratic terms. Removed cubes do not contribute to these restricted equations. If all normal components vanish, the planar theorem gives $J=0$. If some $t(n)\ne0$, rows 1, 4 and 9 have a nonzero solution in columns $(t,v,f)$ and their displayed minor vanishes. The quadratic factor is positive because $120(30c^2-39c+14)=(60c-39)^2+159$. If $c=0$, full support gives $d\ne0$, and row 11 gives $-4d^2t=0$. Hence $c=-1$. The values of $P$ at $(1/2,\pm\sqrt{3}/2)$ are now $-1\pm3\sqrt{3}d/8$, so the maximum normalization gives $d=0$. This leaves precisely $P=X^3-3XY^2$. Its binary kernel is zero, and its one-normal solution space has dimension one and contains the nonzero jet from section 2. Any nonzero multiple gives the same incompatible mixed partials after dividing the Hessian by the square of the multiplier. This proves $J=0$ using only the planar result and the explicit ternary conflict. With no binary core the diagonal argument applies directly. Continuity across rank changes completes the smooth theorem. In particular it covers every smooth solution of flattening rank at most two in any ambient dimension.

## 4. Two exact ternary pencils

For $3XY^2+tZ^3$, a fixed $29\times29$ minor is $-20616183182209843200t^8$. The companion kernel vector is supported on the binary plane and independent of $t$. At $h=w=e_X$ the projected equation for its amplitude $s$ is $3s^2/16=0$. Lean checks the coefficient-row elimination over a characteristic-zero field. The value $t=0$ is the embedded binary mixed cubic.

For the Hesse pencil $X^3+Y^3+Z^3+6tXYZ$ write the symbol as $A+tB$. The integer matrices in the raw file satisfy
$$
 (P+tQ)(A+tB)=(1+2t)D,
$$
where $D$ is diagonal with positive integer entries. Lean checks all three coefficient identities and independently expands the quartic to recover $A,B$. Thus the only finite exceptional parameter is $t=-1/2$; this exhausts all real parameters without sampling them. At that parameter a separate integer row certificate bounds the kernel dimension by one, and the rational generator is recorded in the raw results. For its recorded normalization and $h=w=(1,1,1)$, $K(h,h)=0$, $J_h(h,h)=(18/7)(1,1,1)$, and the three components of $w\mapsto(D_w C)(h,h,h)$ are also $18/7$. The null row gives $2916s^2/49=0$. Lean uses the generator multiplied by 21, yielding the integer coefficient 26244. This exceptional cubic factors as $(X+Y+Z)(X^2+Y^2+Z^2-XY-YZ-ZX)$ and is orthogonally axial. The projective point at infinity is $XYZ$, already handled by Probe 951.

For twelve rank-dropping representatives the raw record also contains a sparse row vector $y$ on the 135 differentiated equations. In the recorded rational kernel coordinates $z$, direct multiplication gives
$$
 yS(C)=0,\qquad yq\Big(\sum_i z_i J_i\Big)=\sum_i z_i^2.
$$
The entries of $y$ are indexed by $45w+i$, where $i$ indexes the quartic row. This is an explicit certificate over the reals, including for the trace cubic with no nonzero null direction. The standalone certificate clears denominators, checks the defining symbol entry by entry, and checks kernel bases and pivot left inverses. It then checks that every common-Hessian coefficient cancels, every cross term vanishes, and every surviving square has a positive integer coefficient. The pure cube has an eight-dimensional kernel and is handled by the planar image argument in section 3. These representatives include overlaps between families.

The raw records also give individual rational ranks, pivot minors, kernel generators and shared-Hessian elimination at the named representatives. The nodal example $Y^2Z-X^2(X+Z)$ and tilted cusp $Y^2Z-(X+Y)^3$ both have full rank. The ordinary cusp $Y^2Z-X^3$ has rank 29 and its derivative is eliminated. Projective equivalence of cubics does not preserve the fixed Euclidean contractions. An orthogonal change and constant rescaling do preserve the tests.

| Representative | Rank | Kernel dimension | Elimination |
|---|---:|---:|---|
| Cube | 22 | 8 | Binary image argument |
| Binary mixed | 27 | 3 | Shared-Hessian sum of squares |
| Binary diagonal | 29 | 1 | Shared-Hessian sum of squares |
| Binary generic | 29 | 1 | Shared-Hessian sum of squares |
| Binary extra | 28 | 2 | Shared-Hessian sum of squares |
| Binary harmonic | 28 | 2 | Shared-Hessian sum of squares |
| Mixed plus cube | 29 | 1 | Shared-Hessian sum of squares |
| Xyz | 28 | 2 | Shared-Hessian sum of squares |
| Axial | 29 | 1 | Shared-Hessian sum of squares |
| Axial saddle | 28 | 2 | Shared-Hessian sum of squares |
| Trace | 29 | 1 | Shared-Hessian sum of squares |
| Fermat | 30 | 0 | Full-rank minor |
| Oblique reducible | 30 | 0 | Full-rank minor |
| Real node | 30 | 0 | Full-rank minor |
| Ordinary cusp | 29 | 1 | Shared-Hessian sum of squares |
| Oblique cusp | 30 | 0 | Full-rank minor |
| Harmonic full | 30 | 0 | Full-rank minor |
| Hesse exception | 29 | 1 | Shared-Hessian sum of squares |

## 5. Numerical search and geodesic check

We used 512 reproducible Gaussian starts on the unit sphere in the ten symmetric tensor-entry coordinates. A right singular vector initialized each unit jet. Levenberg–Marquardt used the analytic Jacobian of $(L(C)j,\|C\|^2-1,\|j\|^2-1)$ with up to 150 function evaluations. Minimizing over unit $j$ gives the smallest singular value. The raw record preserves all endpoints, final normalized singular values, flattening diagnostics and evaluation counts. On the recorded run 459 ended below $10^{-8}$. A small singular value suggests a nearby stratum. Among the 459 hits, 107 had a flattening singular value at or below $10^{-5}$. Of the others, 299 fitted an orthogonal mixed binary cubic plus cube with relative tensor error below $10^{-5}$, 16 fitted the axial form, and 37 had small trace and nearly isotropic flattening Gram matrix. These are floating-point diagnostics. In particular they did not recover the known trace-cubic orbit as a distinct cluster.

For the harmonic diagnostic one can identify its exact limiting condition. If the trace is zero and the flattening Gram matrix is scalar, use the critical-axis chart in section 6. The trace conditions give $b+c=-1$, $r=-p$, $s=-q$. The two transverse diagonal Gram entries are $2(p^2+q^2+b^2)$ and $2(p^2+q^2+c^2)$, and the axial entry is $1+b^2+c^2$. Equality gives $b=c=-1/2$ and $p^2+q^2=1/2$. A transverse rotation acts by triple angle on the harmonic binary part, so this is a single orbit up to scale. The cubic $XYZ$ has zero trace and scalar flattening Gram matrix and realizes that orbit. The argument classifies the exact condition and supplies no error bound from a small numerical residual to orbit distance. Finite starts do not establish exhaustion, exact rank, or a smooth solution.

For the conflicting harmonic jet we also realized $C(x)=C(0)+J_x$ as an actual affine test field. At the origin the quartic vanishes in all directions. In direction $(1,2,1)$ the exact sixth coefficient is $(292/15,-344/15,11/5)$. Degree-40 shooting at radii $1/200$ and $1/400$ gave second-coordinate defects of $-3.5831\times10^{-13}$ and $-5.5989\times10^{-15}$, a ratio near 64. At the nearby center $(1/10,0,0)$ in direction $(1,2,1)$, the exact quartic midpoint coefficient is $(-19/20,16/5,5/2)$. The sixth coefficient is $(20437/1500,-662677/15000,-28181/3750)$. Shooting separately for the initial velocity of each dual geodesic at 65 decimal digits gave a second-coordinate defect of about $1.9993\times10^{-9}$ at radius $1/200$, and $1.2499\times10^{-10}$ at $1/400$. The factor near 16 checks the quartic scaling. The same constant harmonic cubic gave a defect below $2\times10^{-53}$ at the larger radius. The nearby-center controls use time degree 30; a degree-40 repeat agrees within $10^{-40}$ at the smaller radius. These finite computations carry no interval error guarantee. No nonconstant field satisfying the neighborhood equations emerged.

## 6. Exact remaining locus, certificates and replay

For a ternary cubic let $C_i=(C_{ijk})_{jk}$. A full-support cubic splits orthogonally precisely when a nonscalar real symmetric matrix commutes with every $C_i$. Indeed each eigenspace is then invariant under all multiplication operators; cubic symmetry kills every mixed component between distinct eigenspaces. Conversely an orthogonal summand gives a commuting projection. Thus the commutant test is a linear system identifying which remaining cubic values are indecomposable.

A yet-unexcluded **varying nonzero point** must have full support and scalar symmetric commutant, outside the resolved orthogonal/scaling orbits (in particular the axial/reflection family of Probe 951 and the pencil above). In that set the exact remaining *second-jet feasibility question* is
$$
 \exists J\in\mathbb R^{30}:\quad J^TJ=1,\quad L(C)J=0,\quad
 \operatorname{rank}[S(C)\mid q(J)]=\operatorname{rank}S(C).
$$
Here $S(C)$ stacks the three $45\times60$ maps on the same symmetric Hessian, and $q(J)$ stacks $L(J_w)J$ for the three basis directions. The sign of the augmented column is immaterial. Unit normalization is legitimate because the Hessian can be scaled by the square of the jet scale. This is a real semialgebraic incidence problem (rank conditions are minors on each rank stratum). Its projection is a necessary candidate set. No claim is made that it is nonempty or that a feasible jet integrates. At a zero where the derivative varies, any neighborhood also contains a varying nonzero point. A complete exclusion of the displayed locus would therefore give the theorem by continuity.

There is an explicit six-parameter chart for this question. Choose a maximum of the absolute cubic on the unit sphere and use a constant scale to make its value one. Use this direction as the $X$ axis. Stationarity removes $X^2Y,X^2Z$. Diagonalize the transverse symmetric Hessian and order its eigenvalues. The resulting polynomial is
$$
 X^3+3X(bY^2+cZ^2)+pY^3+3qY^2Z+3rYZ^2+sZ^3,\qquad -1\le b\le c\le 1/2.
$$
The upper bound follows from the second derivative at the maximum. For the lower bound, average the polynomial at $(X,Y,Z)=(1/2,\pm\sqrt{3}/2,0)$ to obtain $(1+9b)/8\ge-1$. These inequalities are necessary at the chosen maximum. Allowing chart points with another, larger maximum still gives actual cubics.

In this chart the scalar-commutant condition is exactly the simultaneous strict positivity of $b^2+c^2$, $b^2+q^2+r^2$, and $c^2+q^2+r^2$. Here is a direct check. A symmetric matrix commuting with $\operatorname{diag}(1,b,c)$ has zero $01,02$ entries since neither $b$ nor $c$ equals one. Call its diagonal entries $a,u,v$ and its remaining off-diagonal entry $z$. The next two commutators give $bz=cz=0$, so $z=0$ under the first inequality. They then give $b(a-u)=c(a-v)=q(u-v)=r(u-v)=0$. The other two inequalities force $a=u=v$. If one of the inequalities fails, projection onto the $X$, $Y$ or $Z$ axis, respectively, commutes with all three matrices. The forward algebra is checked by Lean.

The trace-cubic control also explains why a null direction cannot be assumed. For $3Z(X^2+Y^2+Z^2)$ the last component of $K(h,h)$ is $h_X^2+h_Y^2+3h_Z^2$, strictly positive away from the origin. The quartic symbol nevertheless has rank 29 there.

The executable function remaining_chart builds these real polynomial constraints together with the actual quartic and shared-Hessian equations. At the trace cubic $b=c=1/3,\ p=q=r=s=0$, the normalized quartic system is satisfiable and the shared-Hessian system is unsatisfiable. The unrestricted shared-Hessian run in local Z3 returned unknown at its 30-second resource limit. This leaves the feasibility question open. The raw record contains the solver version, timings and trace control, separately from the Lean certificates.

The standalone Lean module imports Init. Probe 866 reads its named propositions back against the compiled declarations. It covers the universal algebra, concrete rank and obstruction certificates and the finite support systems. The product rule for smooth fields, the combinatorial support reduction, passage to a smooth radical bundle, and global connectedness are written mathematical arguments. The tests independently contract a moving polynomial symbol, check the Hesse inverse and rational minors, and verify a four-dimensional extension of the conflicting lifts.

From the repository root:

```sh
export ELAN_TOOLCHAIN=leanprover/lean4:v4.36.0
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH=.:crystal_brain
python3 -B -W error analysis/953_astra_nielsen_okamura_all_dims.py --dry-run-cpu
python3 -B -W error analysis/953_astra_nielsen_okamura_all_dims.py
python3 -B -W error -m pytest -q tests/test_953_nielsen_okamura_all_dims.py
```
