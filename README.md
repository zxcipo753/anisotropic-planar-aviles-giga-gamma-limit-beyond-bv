# The planar anisotropic Aviles–Giga Γ-limit beyond BV

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Revised manuscript](main.tex) · [Companion checks](verify.py) · [Citation metadata](CITATION.cff) · [Published preprint record](https://doi.org/10.5281/zenodo.25733170)

**Version note.** The local source for 1.1.0 lowers the regularity of the well to $C^2$, gives a minimal two-flux criterion, extends the quartic comparison, computes the elliptic reversal price in two sectors, proves local rigidity of the circle and treats the non-BV example for every admissible norm. The [archived PDF](main.pdf) is the 1.0.1 text. The revised source supersedes it.

## Result

Let $F$ be a centrally symmetric norm on the plane, of class $C^2$ away from zero, whose unit circle $K$ has strictly positive curvature. On a bounded Lipschitz open set $O$ in the plane consider

$$
E_\varepsilon(v;O)=\int_O\left(\varepsilon |D^2v|_{\rm Fr}^2+
\varepsilon^{-1}(1-F(Dv)^2)^2\right)\,dz .
$$

There are no prescribed boundary data. Theorem 1 determines the strong $W^{1,1}$ Γ-limit. Its domain consists of potentials with $p=Du\in K$ almost everywhere for which the two productions $\operatorname{div}\Psi_i(p)$ are finite Radon measures. In positive arclength $s$ of period $2L$ on $K$, the fluxes are given by

$$
(\Psi_i\circ P)'(s)=A_i(s)JP'(s),\qquad
A(s)=(\cos(2\pi s/L),\sin(2\pi s/L)).
$$

Here $P$ parametrizes $K$ and $J$ is the positive quarter-turn. The two tests are equivalent to domination of all test entropy productions by one finite measure with flux-dependent constants. A test entropy has a smooth scalar coefficient in arclength. The jump identity holds for all $C^{1,1}$ entropies. No single $C^{1,1}$ entropy suffices.

On this class the limit is $\int_{J_p}g_P(p^-,p^+)\,d\mathcal H^1$. The cell uses one tangential period, varies the diffuse parameter and fixes both affine ends exactly. Its cost is continuous and comparable to the cube of the jump. The [planar Euclidean preprint](https://github.com/zxcipo753/planar-aviles-giga-gamma-limit) treats the round well, including clamped data. Its free density is exactly one third of the cubed jump. The present paper keeps the Euclidean bending penalty while changing the well. It gives the needed geometric and analytic arguments without assuming any recent preprint theorem.

## Reading the manuscript

| Sections | Main step |
| --- | --- |
| 1–2 | Compare the free square, periodic cell and flat profile. Equation (3) gives a countable criterion for equality. |
| 3–4 | Prove the two-flux criterion and lower bound, then study tangents and jumps. |
| 5–7 | Control cubic jump measures by signed turning, descending paths and paired sublevel counts. |
| 8–9 | Remove boundary excess and recover the exact price by two local replacements. |
| 10 | Compute two sectors of elliptic reversals and compare the quartic seam price with the flat price. |
| 11 | Compare curved seams in all orientations and prove local rigidity of the circle. |
| 12 | Construct a finite-energy gradient of infinite local variation for every admissible norm. |
| 13 | Prove nonattainment for distinct states in the smooth class with exact ends and describe the checks. |

For the quartic of Theorem 2 take $-1/3<\delta<0$, $R=(1+\delta)^{-1/4}$ and $k=8\delta/(1+\delta)$. A vertical reversal costs $8R/3$ in one dimension. The row of cones gives an upper bound $I$ on the periodic price, with $(8R/3-I)/R>|k|/24$. The normalized row saving $(8R/3-I)/(R|k|)$ increases strictly with $k$. Its sharp bounds are its endpoint limits at $-4$ and $0$. In particular $(8R/3-I)/R>0.149|k|$ for $-1/801\le\delta<0$. Positive parameters below $1/3$ give the same conclusions after rotation by $\pi/4$ and substitution of $-\delta$. The exact quartic price is not determined by this comparison.

For the ellipse $F^2(p)=p_1^2/S_1^2+p_2^2/R^2$, Theorem 3 gives the exact vertical reversal price $(8R/3)\min\{1,S_1^2/R^2\}$. A row of cones realizes the smaller price in the limit when $S_1<R$.

More generally let $r=S_1^2/R^2<1$ and let $t$ be the absolute tangent of the angle of a reversal from the long axis. The ratio $g_P/g_1$ equals $(t^2/r+r)/(1+t^2)$ for $0\le t\le r$ and equals one for $t\ge1$ (including the horizontal direction). For $r<t<1$ the lower bound is $2t/(1+t^2)$ and the upper bound is the smaller of the two formulas. Their largest difference is $(1-\sqrt r)^2/(1+r)$, at $t=\sqrt r$. The exact value in this intermediate sector is left undetermined.

Theorem 4 shows that in a sufficiently small $C^{2,\alpha}$ neighborhood of the circle, for each $0<\alpha\le1$, only circles have one-dimensional price for every reversal. Normalize the mean radius to one and write the radial function as $1+f$. For $u$ the angular mean of $|f|$ and $d$ the $C^2$ norm of $f$, if $u>0$ and $d(1+\log(d/u))$ is sufficiently small, some reversal satisfies $g_1-g_P\ge c u$ with an absolute $c>0$. The comparison does not require reflection symmetry.

## Reproducing the checks

With Python 3.9 or later, run the following in this directory. Only the standard library is required.

~~~sh
python3 verify.py
~~~

The exact calculation reproduces the first 15 coefficients and the tail bounds for the series and its derivative in Section 10 by rational arithmetic and a Machin-series enclosure of π. It retains the earlier local estimate as a separate check. It also checks the elliptic shear and calibration on 136 rational parameter pairs and tests the trace inequality on 177 semidefinite integer matrices, local identities, 2,055 noncrossing matchings and binary traces of length at most 12. Floating-point quadrature compares (25) and (26), estimates the derivative in (27) and tests signed turning on 18 disks. It also checks 16 angular modes and compares the first variation from the moving seam with the angular formula in six directions. At $k=-1/10000$ it gives $I/R\approx2.666651681951$.

The proofs, including the recurrence and error bounds, are in the manuscript. The finite tests do not certify the continuum arguments. The program performs no formal proof checking.

## License

The manuscript and companion materials are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
