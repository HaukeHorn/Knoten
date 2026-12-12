# Paper I: Nonlinear diffusion with empty start and growing horizon

Date: 2026-12-01. Analytical note for review, not a numerically
measured coefficient or a submission recommendation. It extends
the [fixed-horizon transport proof](../../../reports/reference/fading_memory_diffusive_transport_2026-11-21.md)
using the same [future coupling](../../../reports/reference/fading_memory_future_mixing_2026-11-21.md).
No new target run.

## What survives as a Paper I result

Keep the dimension, gains, geometrical retention $0<q<1$, bounded
radial Gaussian force, and nonzero iid isotropic Gaussian noise
fixed. The force uses the native unnormalized age weights: under
truncation, the discarded weights are not added back to younger ages.
The [implementation](../../../src/emergenz_knoten/core.py) starts
with no marks; it deposits the first position after the first update
and reads only the written prefix of the weight array.

**Claim for review.** Write $X^{(H_N)}$ for a run with horizon $H_N$
fixed within that run, started with empty memory. For every integer
sequence $H_N\to\infty$ and every fixed finite $T$,

$$
\left\{\frac{X^{(H_N)}_{\lfloor Nt\rfloor}-X^{(H_N)}_0}{\sqrt N}
       :0\le t\le T\right\}
\ \Longrightarrow\ \{A_\infty^{1/2}W_t:0\le t\le T\}.
$$

Here $W$ is standard Brownian motion, $A_\infty$ is the positive
isotropic covariance of the untruncated nonlinear model, and
convergence is in the Skorokhod $J_1$ topology. The same proof
applies to a filled deterministic history, which may depend on the
row, and to an empty start at a single fixed horizon with $A_H$ in
place of $A_\infty$. No relation between $H_N$ and $\log N$ is needed.
This is not a result for a moving horizon *within* a run, for
$q\uparrow1$, for $\varepsilon\downarrow0$, or for a practical estimate
of when a given run reaches its diffusive regime.

## Empty start is not a burn-in assumption

Write $b_H$ for the drift of the augmented increment history. Put
$B=|\eta|M_0\sup|\nabla K|$, so $\|b_H\|_\infty\le B$ uniformly in
$H$. Couple a filled stationary run to an initially empty run of the
same nominal horizon by maximal coupling of their conditional Gaussian
increments. After $k$ successive matched increments, both have the
most recent $k$ post-update positions, up to their common relative
coordinates. The same contributions with ages $j<k$ agree.
This is still true before the initially empty run has filled.
At age $k$ the old mark can already be missing; hence the safe
bound for the difference of the Gaussian means is $2Bq^k$,
not the slightly sharper filled-scalar bound with $q^{k+1}$.

The one-step failure probability is thus bounded by
$a_k=2\Phi(Bq^k/\varepsilon)-1$. These numbers are decreasing,
strictly below one, and summable with an exponential moment. The
reset-chain proof in the cited coupling note gives a uniformly
exponential tail for its last reset time, and all later increments
of the two runs agree. Uniform fourth moments and Cauchy--Schwarz give

$$
\|\sup_{n\ge0}|(X_n-X_0)-(\widetilde X_n-\widetilde X_0)|\|_{L^2}
\le \sum_{i\ge1}\|v_i-\widetilde v_i\|_{L^2}
\le C\sum_{i\ge1}\Pr(T_{\rm reset}\ge i)^{1/4}<\infty,
$$

with no $H$ in the constant. Thus a stationary row can replace the
empty-start row on the diffusive scale without waiting $H$ updates.
The coupling is for a proof, not shared noise in the native simulator.

## A uniform conditional-variance estimate

For the stationary rows let $P_H$ be the history operator, $\pi_H$ its
stationary law, and $g_H=\sum_{\ell\ge0}P_H^\ell b_H$ the Poisson
corrector. Orthogonal symmetry gives $\pi_H b_H=0$. The fixed-horizon
proof supplies uniform constants $C<\infty$, $r<1$ with
$\|P_H^\ell b_H\|_\infty\le Cr^\ell$.
The martingale difference and its conditional variance are

$$
m_H=v'+g_H(h')-g_H(h),\qquad
V_H(h)=E[m_Hm_H^T\mid h].
$$

Uniform boundedness of $g_H$ and the conditional Gaussian increment
give a uniform conditional fourth moment for $m_H$. For histories
with a common $k$-suffix, maximal coupling has a first mismatch
probability bounded by $\sum_{j\ge k}a_j=O(q^k)$. On no mismatch up
to time $\ell$ their common suffix has grown to $k+\ell$. Thus

$$
|P_H^\ell b_H(h)-P_H^\ell b_H(\bar h)|
\le 2Bq^{k+\ell}+2B\sum_{j\ge k}a_j .
$$

Sum this bound for $\ell\le k$ and the uniform $Cr^\ell$ bound
afterwards. For $\rho=\max(q,r)$ the resulting suffix oscillation
of $g_H$ is at most $C'(k+1)\rho^k$. For $V_H$, couple just the
next increment: on success, the two martingale differences differ
by at most the $k$- and $(k+1)$-suffix bounds on $g_H$; on failure,
the fourth moment bounds the contribution to $V_H$ by $C\sqrt{a_k}$.
Hence $V_H$ is uniformly bounded and its suffix oscillation decays
exponentially (the factor $k+1$ can be absorbed at any slower rate).

Now compare a row at lag $\ell$ to a stationary run. On the event
that the last $\lfloor\ell/2\rfloor$ increments have coupled, apply
the suffix estimate to $V_H$; the complement costs the bounded
observable times an exponentially small reset tail. Therefore
$\|P_H^\ell V_H-A_H\|_\infty\le C''r_1^\ell$ with $r_1<1$ uniform,
where $A_H=\pi_H V_H$. Each entry of the normalized accumulated
predictable variance has variance $O(N^{-1})$ in a stationary row.
Boundedness of $V_H$ upgrades fixed-time convergence in probability
to uniform convergence on compact time intervals by a finite grid.
The [truncation bound for the integrated covariance](../../../reports/reference/fading_memory_diffusive_transport_2026-11-21.md#4-fehler-des-langzeitkoeffizienten-beim-trunkieren)
gives $A_{H_N}\to A_\infty$, so the predictable limit is $tA_\infty$.
The fourth-moment sum bounds the expected square of the largest
rescaled jump by $O(N^{-1/2})$, and the predictable bracket jumps are
uniformly $O(N^{-1})$. Thus the predictable-bracket case of
[Whitt's martingale functional CLT, Theorem 2.1](https://arxiv.org/abs/0712.1929)
applies. The Poisson boundary correction is uniformly bounded, and
the empty-start coupling transfers the limit.

## The nonlinear force law is not new

[Fagan, McBride and Koralov, Eq. (2.3) and Section 2.1](https://doi.org/10.1098/rsif.2022.0700)
already specify an age-weighted radial force on past positions and its
Riemann-sum Euler discretization. Set their separate central-place and
resource terms to zero and take constant isotropic noise. For step $h$,
choose their radial profile $U(r)=K'(r)$, continued with zero vector
force at $r=0$, and their temporal weight $T$ so that

$$
h^2 T(jh)=\eta M_0(1-q)q^j,\qquad
\sigma\sqrt h=\varepsilon .
$$

Exponential $T(s)$ gives the untruncated rule; setting it to zero for
$s\ge Hh$ gives the finite horizon, without renormalization. Their
direction points from the current to the past position, so it gives
our minus-gradient convention. This is a specialization of the
general model formulation, not an identification with their displayed
numerical examples. The native empty-buffer simulator matches the
discretization after its first free update, with $x_1$ as the source
starting point; a source initialized by the native $x_0$ is not the
same step-for-step path. A [fixed synthetic check](../../../tests/test_core.py)
exercises both the writing prefix and the hard cutoff against the
actual simulator.
The inspected study does not give the uniform path-limit theorem here.

## What distinguishes the limit from the linear Aging example

The comparison is not just that one force is nonlinear. At fixed
$q,\varepsilon$, the [untruncated exponential linear comparator](aging_full_text_comparison_2026-10-25.md#continuous-and-discrete-transport)
with flat prehistory has a critical gain $g=-(1-q)/q$. Its increment
filter gives weights $\varepsilon[1+(1-q)(N-j)]$ for the innovation
$\xi_j$ in $X_N-X_0$, so the per-coordinate variance grows as
$\varepsilon^2(1-q)^2 N^3/3$. For the bounded-force walk, even before
using mixing, the drift contribution is bounded by $NB$ and the sum
of free innovations has $L^2$ norm $O(\sqrt N)$. Its $N^{-3/2}$-scaled
displacement therefore vanishes in $L^2$. The FCLT then identifies the
actual Brownian scale for the nonlinear walk. This compares two force
laws, not a limit uniform in the force bound, noise or aging rate.
The [critical width-window calculation](critical_saturation_crossover_2026-12-06.md)
supplies the complementary joint limit: at fixed critical slope,
widths of order $N$ give a cubic drift in the rescaled velocity,
while widths much larger than $N$ retain integrated Brownian motion.

## Closest comparisons and the decision for Paper I

| Primary source | What it covers, and what cannot be reused without a proof |
| --- | --- |
| [Milišić, Meunier and Roux, *Self-Interacting Diffusions with Aging*](https://doi.org/10.2139/ssrn.6659876) | The supplied full text already covers the untruncated **linear** Euler comparator under the [exact model mapping](aging_full_text_comparison_2026-10-25.md). Its critical regime cannot be assigned to the bounded nonlinear force. |
| [Fagan, McBride and Koralov, *Reinforced diffusions as models of memory-mediated animal movement*](https://doi.org/10.1098/rsif.2022.0700) | Their general radial model and Euler prescription already include the **nonlinear model class**. The candidate contribution is the path law and horizon/start control for this specialization, not the force ansatz. |
| [Cruz-Suarez, *Weighted-memory random walks*, Theorems 2 and 3](https://doi.org/10.1088/1751-8121/aea8ab) | Fixed-scale geometrical memory already gives a Brownian path limit and explicit variance for a one-dimensional walk that samples a previous **increment** and keeps or reverses its sign. The geometrically weighted increment sum in that proof is not a bounded radial force over past **positions** with Gaussian innovations. The Brownian class alone is not a novelty claim. |
| [Maillard and Schöpfer, *A functional central limit theorem for regenerative chains*, Sections 1.2 and 2](https://arxiv.org/abs/0801.2263) | An FCLT from fading dependence is known. The cited statement uses a finite alphabet. Our Gaussian coupling and moment bounds address the unbounded increments directly; the renewal/martingale strategy is not a new general method. |
| [Bernard and Wu, *Stochastic linearization: the theory*](https://doi.org/10.1239/jap/1032265219) | Only the publisher abstract was accessible in this check. It reports rigorously founded statistical linearizations; it does not settle theorem-level overlap for the separate weak-noise coefficient. No claim to priority in rigorous linearization is appropriate. |

For review, lead with the scope of the **full nonlinear** path limit,
including empty initialization and growing horizon, not with a new
force or relaxation law. The local radius data address a different observable;
they are not a test of this limit. The weak-noise formula remains a
separate coefficient calculation under a stricter contraction domain
that does not cover the active archived gains. The uniformity here is
in the horizon, not in noise or all parameter values collectively.
This note warrants checking by a mathematical reader before changing
the frozen manuscript or claiming publication novelty.
