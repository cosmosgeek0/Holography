# When a balanced junction can move downhill

Computational note · admin@cosmosgeek.org · b321014@iiit-bh.ac.in

**One test for a four-arm junction.** Keep the four directions fixed, move two endpoints closer and optimize the time of the junction after each spatial move. The total length now decreases in a direction where it previously increased. Force balance survives because the first derivative sees only the directions. The second derivative weights each arm by its inverse length. Testing just the two coordinate axes misses the change.

**Reconstruction.** The input and predicted answer come from the written G64 calculation. OpenAI ChatGPT reconstructed the Python code and this note from the ChatGPT Pro project record and ran the internal checks. The bytes of the November programs `G64_local_checks.py` and `G65_frozen_clock_cone.py` were unavailable. Their reported random trials were not rerun.

Run `python3 -B unequal_radii_check.py` with Python 3.8+ and the standard library. The script checks all six ray pairs and the matrix entries with rational arithmetic. It separately solves the time optimization by decimal bisection of the derivative at each of three spatial positions. The last column approximates the second derivative with a centered step of 0.00001.

```text
Exact checks passed.
equal    analytic +3.666666666667  centered +3.666666666732
unequal  analytic -1.170988378169  centered -1.170988385579
```

## Model and calculation

In flat spacetime with coordinates $(x,y,t)$ and metric $g=\mathrm{diag}(1,1,-1)$ use four unit-tension straight segments. Their fixed endpoints are $Q_i=r_i U_i$ in the order $R_+,R_-,L_+,L_-$. Take

$$
R_\pm=(1/2,\pm\sqrt3/2,0),\qquad
L_\pm=(-1/2,\pm\sqrt7/2,\pm1).
$$

Use $r=(1,1/4,1/4,1)$ and compare with $r=(1,1,1,1)$. For a common junction $P=(z,t)$ with $z=(x,y)$, define

$$
F(z,t)=\sum_i\sqrt{g(Q_i-P,Q_i-P)},\qquad
\Phi(z)=\max_t F(z,t).
$$

Take the common open interval where all four radicands are positive. At the origin each $g(U_i,U_i)=1$ and $\sum_i U_i=0$, so $dF=0$. Each length has time second derivative equal to minus the squared spatial separation divided by the cubed length. Thus near the origin the time maximizer is unique, interior and smooth by strict concavity and the implicit function theorem.

**All spoke pairs are admissible locally.** Distinct rays have inner products $-1/2$ or $(-1\pm\sqrt{21})/4$, all less than one. For nonnegative distances $s,u$ the squared separation is $(s-u)^2+2su[1-g(U_i,U_j)]$, positive away from the shared origin for different rays. The strict upper bounds persist for the unit directions of the perturbed spokes by continuity. The finite fan therefore stays acausal. Adjacent pairs also have inner product greater than $-1$, so their planes give a piecewise linear spacelike graph by sector interpolation. No prescribed exterior is imposed.

Write $U^\flat=gU$. Differentiating each square root at $P=0$ gives the full Hessian $H$. Differentiating $F_t(z,t_*(z))=0$ gives $D t_*=-H_{tz}/H_{tt}$. Hence

$$
H=\sum_i\frac{g-U_i^\flat(U_i^\flat)^T}{r_i},\qquad
S=D^2\Phi(0)=H_{zz}-\frac{H_{zt}H_{tz}}{H_{tt}}.
$$

The unequal case gives $H_{tt}=-15$, $H_{zt}=(-3/2,5\sqrt7/2)^T$ and

$$
S=\begin{pmatrix}
153/20 & 3\sqrt3/4+\sqrt7/2\\
3\sqrt3/4+\sqrt7/2 & 5/12
\end{pmatrix}.
$$

For $v=(1,-2)$ the directional second derivative is

$$
v^TSv=559/60-3\sqrt3-2\sqrt7<-41/60<0,
$$

using $\sqrt3>5/3$ and $\sqrt7>5/2$. Thus $\Phi(ev)-\Phi(0)=e^2 v^TSv/2+o(e^2)<0$ for small nonzero $e$. Both diagonal entries are positive. Equal radii instead give $S=\mathrm{diag}(3,1/6)$ and $v^TSv=11/3$. The two baseline lengths are $5/2$ and $4$, respectively. Compare changes within each configuration.

## Scope and source trail

This rules out extending the positive spatial Hessian to arbitrary independent radii from balance and acausality alone. The equal-within-pair result stands. The junction moves as a single point. The endpoint events and routing stay fixed. There are no additional exterior constraints or topology changes. It says nothing about selection of a global web or a boundary entropy inequality.

- `scheduled-continuation-through-G192.txt`, SCHEDULED:G64-local lines 640–644 and 662–684, especially (64.7)–(64.8) at 675–680. The common-radius derivation is G64-amend lines 1375–1436. MAIN `research-state.txt` lines 758–760 corroborate the inputs. In `covariant-holography-working-record.txt` see lines 88, 1263, 3328–3337 and 3385. The negative direction mixes $x$ and $y$.
- SCHEDULED:G65-local lines 720–732 explicitly retain G64. Its frozen-clock test at $T=1/2$ is already in `Holography-checks.zip`, `GEOMETRY.md` line 65 and `finite_checks.py` lines 112–124. Lines 734–742 refine that same test at small $T$. G65-amend lines 1509–1535 and G72 lines 1977–1997, 2059 allow two distinct paths to separate at an accidental contact. That variation changes the one-junction constraint.
- Comparison baseline — the five TeX manuscripts in [Holography at c0f0d23](https://github.com/cosmosgeek0/Holography/tree/c0f0d23c9162a7d3d3dee26bda2e4cda05767c53). The closest discussion in `pinned-geodesics-curvature.tex` lines 857–875 takes a time maximum for a null-direction support estimate. The present test translates a four-arm junction in a spatial direction after optimizing its time.
