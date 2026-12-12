# From critical spreading to ordinary diffusion at two memory slots

Analytical result for review, 2026-12-07. It joins the
[critical velocity limit](critical_memory_cutoff_2026-12-07.md) to
the [fixed-horizon diffusion coefficient](transport_scope_2026-12-01.md)
at $H=2$. No target run, fitted coefficient or claim for longer horizons.

## Result

Use the pure repulsive Gaussian force of width $R$ at the critical
gain for $H=2$, with per-coordinate innovation standard deviation
$\varepsilon$. Set $h=\varepsilon/R$. Let $A_2(R,\varepsilon)$ denote
the scalar Brownian covariance per step and per coordinate of the
position, not the convention of half the covariance. Then

$$
\frac{A_2(R,\varepsilon)}{R^2}\ \longrightarrow\
\mathcal A_d=2\int_0^\infty \mathbb E_\pi[U_1(0)U_1(t)]\,dt
\quad\text{as } h\downarrow0,
$$

where $dU=-\frac12|U|^2U\,dt+dW$ and
$\pi(du)\propto e^{-|u|^4/4}\,du$. The constant is finite and positive.
For the empty start, for $n\ge2$ and $0<h\le1$,

$$
\left|\frac{\mathbb E[(x_{n,1}-x_{0,1})^2]}{nR^2}
-\frac{A_2(R,\varepsilon)}{R^2}\right|
\le \frac{C_d}{nh}.
$$

In particular, $n\varepsilon/R\to\infty$ and $\varepsilon/R\to0$
give the same limiting covariance slope in mean square. This
bound is not a uniform-in-noise functional central limit theorem.
At fixed $R$, the zero-noise empty-start walk does not move.
Taking long time first at positive noise and then letting the
noise vanish therefore gives a different result.

## Exact reduction and uniform mixing

After the empty start, the first two velocities are independent
free innovations. From then on the only nonzero age force is
$v_n e^{-|v_n|^2/(2R^2)}$, since $\lambda w_1=1$.
In units of $\sqrt{\varepsilon R}$ the velocities form a chain
with transition $P_h$,

$$
u'=u e^{-h|u|^2/2}+\sqrt h\,\xi=u+h b_h(u)+\sqrt h\,\xi .
$$

The local limit of $b_h(u)$ is $-|u|^2u/2$. Compact-window
convergence alone does not determine the integral of the stationary
velocity correlation. For that, use the following uniform bounds.

**Drift.** Write $V_p(u)=1+|u|^{2p}$ for $p=1,2$ and $s=|u|^2$.
The conditional second moment is $s e^{-hs}+dh$, and the fourth is
$s^2 e^{-2hs}+2(d+2)h s e^{-hs}+d(d+2)h^2$. For $s\ge1$,
$1-e^{-jhs}\ge (1-e^{-j})h$ for $j=1,2$ and $h\le1$.
In the fourth moment the negative multiple of $hs^2$ absorbs
the positive multiple of $hs$ for large $s$. In both cases this
gives $P_hV_p\le(1-c_ph)V_p+C_ph$ with constants independent of $h$.
After $m=\lceil1/h\rceil$ steps the drift factor is at most
$e^{-c_p}$, and the additive bound is at most $C_p/c_p$.

**Minorization over $m$ steps.** The drift is $b_h=-\nabla\Psi_h$,
with convex potential

$$
\Psi_h(u)=\frac{e^{-h|u|^2/2}-1+h|u|^2/2}{h^2},\qquad
0\le\Psi_h(u)\le |u|^4/8,\qquad |b_h(u)|\le |u|^3/2.
$$

Convexity follows from the Hessian
$(1-e^{-hs/2})I/h+e^{-hs/2}uu^\top$. Relative to the
Gaussian walk with the same step variance, the log density
ratio of a path $(u_0,\ldots,u_m)$ is

$$
\sum_{i<m} b_h(u_i)\cdot(u_{i+1}-u_i)
-\frac h2\sum_{i<m}|b_h(u_i)|^2
\ \ge\ \Psi_h(u_0)-\Psi_h(u_m)-\frac h2\sum_{i<m}|b_h(u_i)|^2.
$$

The inequality is the telescoping convexity bound. For paths
in a fixed ball of radius $M$ it gives a positive uniform lower
bound on the density ratio, since $1\le mh\le2$. The reference
Gaussian endpoint density has a positive uniform lower bound
when the start is in a given compact ball and the endpoint
is in the unit ball. Conditional on the endpoint, the path is
the time grid of a Brownian bridge plus linear interpolation.
For $M$ sufficiently large, it stays inside the ball of radius
$M$ with probability at least $1/2$, uniformly in both endpoints
and $mh\in[1,2]$: the centered bridge has the law of
$W_t-(t/(mh))W_{mh}$, whose supremum has uniformly bounded second
moment. Integrating the path density on this event minorizes
$P_h^m$ on the given compact start set by a fixed positive multiple
of uniform measure on the unit ball.

[Hairer and Mattingly's weighted Harris bound, Theorems 1.2 and 1.3](https://arxiv.org/abs/0810.2777)
applied to the block kernel gives a unique invariant law $\pi_h$
and exponential convergence with uniform constants on the block
time scale, in both $V_1$ and $V_2$ norms. The invariant block law
is invariant for $P_h$ by commutation and uniqueness.
The drift bound also bounds the operator norms for the remaining
fewer than $m$ steps. Thus, for $|f|\le V_p$,

$$
|P_h^k f(u)-\pi_h f|\le C e^{-c kh}V_p(u),\qquad
\sup_{0<h\le1}\pi_h V_p<\infty .
$$

## Passing to correlations and position

The invariant laws are tight by the fourth moment bound. With
initial laws converging along a subsequence, coupling to Brownian
increments and using local convergence of $b_h$ gives the limiting
SDE on each compact time window. More explicitly, on a fixed ball
the stopped Euler error tends to zero by local Lipschitz continuity
and Brownian continuity; the exit probability can be made small
using tight initial laws and the nonexplosive SDE. For the latter,
Ito's formula for $|U|^2$ has drift $d-|U|^4$.
Stationarity passes to the limit. The limit SDE has unique invariant
law $\pi$ (positive transition densities and the integrable reversible
density), so every subsequence gives the same stationary limit.
Uniform fourth moments let products of two coordinates pass to
expectations.

Set $C_h(k)=\mathbb E_{\pi_h}[u_1(0)u_1(k)]$. Symmetry gives
zero mean. The $V_1$ bound gives $|C_h(k)|\le C e^{-c kh}$
and, for each fixed $t$, $C_h(\lfloor t/h\rfloor)$ tends to
the limiting stationary correlation. The discrete integrated
covariance for the position is
$A_2=\varepsilon R[C_h(0)+2\sum_{k\ge1}C_h(k)]$.
Dividing by $R^2$ and passing to the limit in the time integral
of the step-function correlation yields $\mathcal A_d$ by
dominated convergence. This constant is positive: reversibility
makes the limiting correlation the squared $L^2(\pi)$ norm
of the coordinate propagated for half the time, and it is
strictly positive at time zero and continuous there.

In stationarity the normalized finite-time variance differs from
$A_2/R^2$ by at most $(2h/n)\sum_{k\ge1}k|C_h(k)|=O((nh)^{-1})$.
For the empty start use
$f_\ell(u)=u_1(P_h^\ell u_1)(u)$, with the second $u_1$
denoting the coordinate function. The $V_1$ estimate on that
coordinate gives $|f_\ell|\le C e^{-c\ell h}V_2$. The $V_2$
estimate then makes each covariance error at times $i,i+\ell$
at most $C e^{-c(i+\ell)h}$, with a uniform initial moment
since the chain starts at $v_2/\sqrt{\varepsilon R}$.
Summing and multiplying by $h/n$ costs $O((nh)^{-1})$.
The independent first velocity and the difference between $n-1$
chain terms and $n$ total steps are absorbed in the same bound.

## Literature and scope

The *continuous* coefficient of cubic velocity friction was
already calculated by [Lindner, Eq. (13)](https://doi.org/10.1007/s10955-007-9438-2).
For $d=1$, his $m=1,\gamma=1/2,D=1/2$ matches our limiting SDE.
His convention is half the position covariance, so
$\mathcal A_1\approx1.95$ in the convention used here. As a
normalization check this also follows from the one-dimensional
Poisson equation: if $p$ is the normalized density of $\pi$ and
$-\mathcal L\phi=u$, then
$\phi'(u)=2\int_u^\infty y p(y)\,dy/p(u)$ and
$\mathcal A_1=\int_{\mathbb R}(\phi')^2p$.
The proposed contribution is the transfer of that coefficient to
the actual discrete, bounded position-memory force, with control
of the empty-start mean-square crossover. This proof uses only
the latest two stored positions; for longer or growing horizons
it does not control the lag vector in stationarity as $h\downarrow0$.
