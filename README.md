# The planar anisotropic Aviles–Giga Γ-limit beyond BV

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [Manuscript source](main.tex) · [Companion checks](verify.py) · [Citation metadata](CITATION.cff)

## Result

Let $F$ be a centrally symmetric norm on the plane, smooth away from zero, with strictly positive curvature of $K=\{F=1\}$. On a bounded planar Lipschitz open set $O$, the energy is

$$
E_\varepsilon(v;O)=\int_O\left(\varepsilon |D^2v|_{\rm Fr}^2+
\varepsilon^{-1}(1-F(Dv)^2)^2\right)\,dz .
$$

The functional is finite on $W^{2,2}(O)$ and has free boundary data. Theorem 1 gives its strong $W^{1,1}$ Γ-limit. For $p=Du$ the finite-energy condition requires $p\in K$ almost everywhere and one finite measure $m$ on $O$ such that $|\operatorname{div}\Phi(p)|\le C_\Phi m$ for every smooth entropy. In the polar parametrization of $K$ these fluxes satisfy $(\Phi(p(\theta)))'=a(\theta)Jp'(\theta)$, with $J$ the positive quarter-turn.

On this class the cost is $\int_{J_p}g_P(p^-,p^+)\,d\mathcal H^1$. The cell uses one tangential period, allows the diffuse parameter to vary, and fixes both affine ends exactly. The density is comparable to the cube of the jump size. The proof uses the geometric ideas of the authors' [planar Euclidean preprint](https://github.com/zxcipo753/planar-aviles-giga-gamma-limit) and develops the necessary arguments here. No theorem from an unrefereed recent preprint is assumed.

## Reading the manuscript

| Sections | Main step |
| --- | --- |
| 1–2 | Compare the free square, the periodic cell and the one-dimensional profile. Equation (3) gives a countable criterion for equality. |
| 3–4 | Obtain the lower bound, analyze tangent measures and locate the points where affine approximation fails. |
| 5–7 | Control the cubic cost of BV approximations by signed turning, descending paths and paired sublevel counts. |
| 8–9 | Remove boundary excess and recover the periodic price by two local replacements. |
| 10 | Beat the flat axial reversal by an array of distance cones and correct both ends of the period. |
| 11 | Construct a finite-energy distance function with infinite gradient variation in every neighborhood of the accumulation point. |
| 12 | Specify the scope of the result and the finite checks. |

For the fourfold symmetric quartic norm of Theorem 2, put $R=(1+\delta)^{-1/4}$ and $k=8\delta/(1+\delta)$. Throughout $-1/801\le\delta<0$, equivalently $-1/100\le k<0$, the flat vertical reversal costs $8R/3$. The lattice gives an upper bound $I$ on the periodic infimum, with $(8R/3-I)/R>3|k|/40$. At $\delta=-1/80001$ we have $k=-1/10000$ and the normalized saving exceeds $0.0000147$. The derivative $2\pi-92/15$ in (27) is that of $I/R$ with respect to $k$ at zero. The exact infimum and its attainment remain open.

## Reproducing the checks

Run the following from this directory with Python 3.9 or later. The program uses the standard library and requires no input files or network access.

~~~sh
python3 verify.py
~~~

The rational calculations check the parameter conversion, constants in the first variation, the remainder bound $7.361k^2$ and the resulting two savings estimates using a Machin-series enclosure of π. The program checks the Frobenius norm bound and its equality case on 177 symmetric semidefinite integer matrices with entries from −4 to 4. It also tests local algebra, the cutoff and block estimates, 2,055 noncrossing matchings and both signs on binary traces through length 12. Floating-point quadrature compares (25) with (26) and tests signed turning on 18 examples. At $k=-1/10000$ it gives $I/R\approx2.666651681951$.

The continuum arguments, including compactness, rectifiability, traces, coverings and recovery, require mathematical review. The program performs no formal proof checking.

## License

The manuscript and companion materials are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
