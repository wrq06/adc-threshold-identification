# Simultaneous ADC histogram inference with shared setting errors

A monotone ADC has ordered real thresholds $T_1<\dots<T_K$. At setting $j$, its true applied shift $a_j$ is common to all thresholds and samples at that setting. It lies in a calibrated closed interval $[A_j,B_j]$. The stimulus follows a shared unknown, continuous, strictly increasing, full-support CDF $F$. At a finite voltage, $p_{ij}=F(T_i-a_j)\in(0,1)$. The model covers bounded setting-specific calibration errors and calibrated reference shifts, for which $A_j=B_j$. It assumes no unmodeled within-setting drift.

## What the finite histograms identify

Let $[l_{ij},u_{ij}]\subseteq[0,1]$ be simultaneous probability bands. Any band equal to $\{0\}$ or $\{1\}$ makes the system infeasible. For all other bands, retain threshold order and the offset boxes. For every ordered pair of distinct cells $(i,j),(k,\ell)$ impose

$$
\begin{aligned}
T_i-a_j &< T_k-a_\ell &&\text{if }u_{ij}<l_{k\ell},\\
T_i-a_j &\le T_k-a_\ell &&\text{if }u_{ij}=l_{k\ell}.
\end{aligned}
$$

The resulting partially open linear polyhedron in $(T,a)$ is **exactly** the set consistent with some admissible $F$ attaining all the bands. The desired set in $T$ is its existential projection over **one shared vector** $a$. Intersect the extended polyhedron with any known linear anchors or span restrictions before projection.

**Proof.** Necessity follows from monotonicity. Fix a solution $(T,a)$, sort the distinct arguments, and combine all bands at each distinct argument into the interval $[L_g,U_g]$ formed by their intersection. It is nonempty, or disjoint bands at an equal argument would have forced a strict inequality. Whenever $h<g$, we have $L_h<U_g$, since the reversed pair of cells would otherwise have required the later argument to be no larger than the earlier. Adjoin auxiliary endpoint groups $\{0\}$ and $\{1\}$. The cross inequalities remain strict by the full-support band restrictions. Choose $\epsilon>0$ smaller than every $(U_g-L_h)/(g-h)$ over $h<g$. Then $y_g=\max_{h\le g}(L_h+(g-h)\epsilon)$ lies in the corresponding band and the $y_g$ increase strictly. Assign those probabilities to the ordered arguments. Integrating an everywhere-positive smooth density can realize every prescribed positive interval mass: take a small smooth positive baseline density and distribute the missing mass using one nonnegative smooth bump inside each interval, including both tails. This constructs one common $F$.

For a concrete confidence procedure, use code counts $N_{0j},\ldots,N_{Kj}$ from $n_j>0$ independent draws at setting $j$. Their cumulative sums divided by $n_j$ are $\widehat p_{ij}$. The Dvoretzky–Kiefer–Wolfowitz–Massart inequality and a union bound give simultaneous $(1-\alpha)$ coverage with

$$
l_{ij}=\max(0,\widehat p_{ij}-r_j),\quad
u_{ij}=\min(1,\widehat p_{ij}+r_j),\qquad
r_j=\sqrt{\frac{\log(2m/\alpha)}{2n_j}}.
$$

No independence between settings is required. On this single event all true thresholds and all contrasts belong to their joint projections. Coverage can exceed the nominal level. If the offset boxes themselves are statistical confidence intervals, their simultaneous failure probability must also be included in the error budget. The software takes deterministic valid boxes and rounds the DKW radii outwards on a rational grid, using explicit bounds on the logarithm series. [Massart, 1990](https://doi.org/10.1214/aop/1176990746)

## The exact confidence graph and scalar projections

**Testing a threshold vector.** Create one graph vertex per setting and a reference vertex $o$. With the proposed $T$ fixed, every comparison gives an edge $j\longrightarrow\ell$ of weight $T_k-T_i$, flagged strict or weak as above. Add weak edges $o\longrightarrow j$ of weight $B_j$ and $j\longrightarrow o$ of weight $-A_j$. An edge from $j$ to $\ell$ is an upper bound on $a_\ell-a_j$. Threshold order is checked separately.

The threshold vector is feasible exactly when the graph has no negative-weight cycle and no zero-weight cycle containing a strict edge. Necessity follows by summing around a cycle. For sufficiency reduce each strict edge weight by the same sufficiently small positive amount. Every simple cycle containing a strict edge had positive slack. Ordinary shortest-path potentials then supply feasible offsets relative to the reference. The implementation tests the same criterion by adding edge weights lexicographically as $(w,-1)$ for strict and $(w,0)$ for weak weights. In particular projecting onto all $T$ is equivalent to imposing the weight-sum inequality of every directed simple cycle, strictly whenever that cycle uses a strict edge. These cycle inequalities can involve three or more different thresholds, even though each input band comparison uses only two.

**A linear-size formulation for many ADC codes.** The pairwise construction can require quadratically many edges in $Km$. Introduce one real vertex $Q_p$ for every distinct band endpoint $p$ strictly between zero and one. For adjacent sorted endpoints impose $Q_p<Q_{p'}$ when $p<p'$. Each cell contributes at most two weak constraints,

$$Q_{l_{ij}}\ \le\ T_i-a_j\ \le\ Q_{u_{ij}},$$

omitting the lower comparison when $l_{ij}=0$ and the upper comparison when $u_{ij}=1$. A feasible $F$ supplies $Q_p=F^{-1}(p)$. Conversely an increasing assignment of these finitely many $Q_p$ admits an everywhere-positive smooth-density CDF through $(Q_p,p)$ by the interval-mass construction. That single CDF obeys every cell band, proving exactness. This representation uses at most $2Km$ quantile vertices, $2Km$ cell constraints and $2Km-1$ quantile order constraints when endpoints exist. After endpoint sorting its total number of rows and nonzero coefficients is $O(Km)$.

For a fixed $T$, write $b_j=-a_j$. The lower comparison is the edge $b_j\to Q_l$ of weight $T_i$, the upper one is $Q_u\to b_j$ of weight $-T_i$, and the adjacent quantile order is $Q_{p'}\to Q_p$ of strict weight zero. Offset boxes now give $b_j\in[-B_j,-A_j]$. Thus membership still has an exact strict-cycle graph, even with the smaller formulation. For variable $T$, each graph edge yields a sparse linear row with at most three nonzero coefficients; use the same rows for the joint LP. The linear bound applies to the representation size. The Bellman–Ford decision routine can take more than linear time.

**Bounding a contrast.** For any linear contrast $y=c^\top T$ or a linear functional of $(T,a)$, use the joint polyhedron. Exact Fourier–Motzkin elimination with a strict flag gives its sharp interval, including attainment at each finite endpoint. Eliminating a variable pairs every lower bound with every upper bound; the resulting inequality is strict if either source inequality is strict. A family with bounds in only one direction imposes no condition after eliminating that variable. Finitely many real bounds satisfying these comparisons admit a common real value, proving exactness at each iteration. The method can grow exponentially and is intended here as a rational reference for small calibration problems.

An alternative for larger designs is ordinary linear programming **with a strictness check**. For every strict row $b_h^\top x<d_h$ impose $b_h^\top x+\epsilon\le d_h$ with $0\le\epsilon\le1$ and maximize $\epsilon$. The system is feasible exactly when the LP is feasible and the optimum is positive (for no strict rows set $\epsilon=1$). Given a feasible system, replacing all strict inequalities by weak ones yields its closure: interpolate any point of the weak relaxation toward one feasible point. Thus optimizing over the weak polyhedron gives exact infima and suprema, finite or infinite. To test attainment of a finite endpoint, fix the objective equal to that value and repeat the positive-slack test. Rounding numerical LP solutions can change endpoint classifications, especially on a zero-slack face.

## A finite histogram where separate endpoint bounds lose information

Take two settings, the first exactly zero and the second with $a\in[3/4,5/4]$. Anchor the three thresholds at $(0,z,z+w)$. The four code counts, from low to high, are

| Applied setting | Code 0 | Code 1 | Code 2 | Code 3 |
|---|---:|---:|---:|---:|
| $0$ | 3000 | 1000 | 2000 | 1000 |
| $a$ | 1000 | 1000 | 3000 | 2000 |

Each row has 7,000 conversions. At simultaneous 95% confidence, neighboring cumulative fractions in the pooled rank order differ by $1/7$, exceeding twice the DKW radius. The bands therefore force

$$-a < z-a < 0 < z < z+w-a < z+w.$$

The exact projection is $0<z<5/4$, $w>3/4$, **and** $z<w$. Indeed the displayed chain is equivalent to $0<z<a<w$ and the offset is common. The choices $(z,w)=(6/5,13/10)$ and $(7/10,4/5)$ both occur. Combining their first and second coordinates gives $(6/5,4/5)$, ruled out by $z<w$. The sharp lower bound for the curvature contrast $T_3-2T_2+T_1=w-z$ is zero, unattained. Treating the two occurrences of $a$ as independently adjustable would falsely allow negative curvature. The shaded plot restricts its vertical range for display; the mathematical upper limit on $w$ is infinite.

![Joint threshold-spacing inference](joint-region.png)

## Reproduction

Use Python 3 and run from this directory.

~~~sh
python check.py
~~~

The standard-library code implements the DKW bands, strict bias-graph membership, and independent exact rational Fourier–Motzkin projections. The checks cover strict, weak, tied, infeasible and unbounded cases, and 810 Fourier–Motzkin versus graph comparisons. The functions accepts_compact and sparse_joint expose the linear-size graph and joint LP. Both graph formulations are checked again on ordered threshold vectors from randomized feasible band models. Both extended formulations give the three exact contrasts in the figure. Plot regeneration requires Matplotlib and NumPy.

~~~sh
python plot.py
~~~
