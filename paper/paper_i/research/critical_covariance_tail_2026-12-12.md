# Uniform decay of critical velocity correlations

Analytical result for review, 2026-12-12. This supplies the covariance-tail
estimate left open in the [stationary critical limit](critical_stationary_velocity_2026-12-12.md).
The force and critical tuning are unchanged. No target run or parameter fit.

## Result and regime

Keep $0<q<1$ and the spatial dimension fixed. Use the pure repulsive Gaussian
and tune the gain to $1/\mu_{1,H}$ for the actual horizon $H\ge2$, including
$H=\infty$. In the notation of the stationary limit write $h=\varepsilon/R$,
$u_n=v_n/\sqrt{\varepsilon R}$, and
$C_{H,h}(k)=\mathbb E[u_{0,1}u_{k,1}]$ in stationarity. There are $c,C,h_0>0$
independent of $H$ such that

$$
|C_{H,h}(k)|\le C e^{-c kh}\quad (0<h\le h_0,\ k\ge0).
$$

Consequently, along any $H_h\to H_*$ and $h\downarrow0$, the scalar Brownian
position covariance per step satisfies

$$
\frac{A_{H_h}(R,\varepsilon)}{R^2}\longrightarrow
2\int_0^\infty \mathbb E_{\pi_*}[U_1(0)U_1(t)]\,dt,
\qquad dU=-\beta_*|U|^2U\,dt+B_*^{-1}dW.
$$

The stationary law $\pi_*$ and constants $B_*,\beta_*$ are those in the
stationary critical limit. This proves transfer of the infinite-time
coefficient, not a simultaneous empty-start, large-time variance bound.

## A conditional drift bound without losing old lags

Use the [lag weights](critical_memory_cutoff_2026-12-07.md#exact-slow-projection-and-uniform-control-of-the-other-lags)
$p_i=\sum_{j\ge i}^{H-1}w_j/\mu_{1,H}$ and $b_i=\sum_{j\ge i}p_j$.
Here $b_1=1$, $B_H=\sum_i b_i$ is uniformly bounded, and
$b_{i+k}\le q^k b_i$: from the double sum defining $b_{i+k}$, shift the
geometric weights back by $k$ and extend the upper cutoff. Use $c_j=jw_j/\mu_{1,H}$,
$s_{n,j}=j^{-1}\sum_{i=1}^j u_{n+1-i}$ and the conditional mean
$F_h(n)=\sum_j c_j s_{n,j}\exp(-h j^2|s_{n,j}|^2/2)$, as before.

For an integer $p\ge12$ form the two nonnegative functionals

$$
L_n=\sum_{i\ge1} b_i |u_{n+1-i}|^{2p},\qquad
J_n=\sum_{i\ge2}\left(\sum_{j\ge i}b_j\right)|u_{n+1-i}|^{2p}.
$$

The second tail gives the exact identity
$J_{n+1}-J_n=B_H|u_n|^{2p}-L_n$, and $J_n\le L_n/(1-q)$.
Jensen's inequality for the conditional Gaussian mean, retaining the
deficit from $j=1$, bounds $\mathbb E[\Delta L\mid\mathcal F_n]$ by
$-c_p h|u_n|^{2p}+C_p h+\eta h L_n$ for any $\eta>0$ (the last constant
may depend on $\eta$). Indeed the age-one loss is
$c_1|u_n|^{2p}(1-e^{-ph|u_n|^2})$, and $c_1\ge(1-q)^2$. When $|u_n|\ge1$
the parenthesis is at least $h(1-e^{-p})$. The Gaussian correction of
order $h$ involves moments of degree at most $2p-2$ with lag weights
$p_i\le b_i$, so it is absorbed by $\eta h L_n+C_{p,\eta}h$.

Take $V_n=L_n+\delta h J_n$, first with $\delta B_H<c_p/2$ uniformly,
then with $\eta<\delta/2$. For all sufficiently small $h$ this gives
$\mathbb E[V_{n+1}\mid\mathcal F_n]\le(1-\gamma h)V_n+C h$ and
$L_n\le V_n\le C' L_n$ uniformly in $H$. This is a conditional bound;
stationarity is not needed to control the start of a block.

## A uniform probability of moving away from zero

For any fixed $K$, initial histories with $V_0\le K$ admit the same
finite-window approximation of the slow velocity as the stationary
proof, now with arbitrary subsequential limits of $y_0$. Here are the
additional initial-history estimates needed for that application.
For $1\le r<2p$ and a fixed nonnegative integer $s$, Jensen bounds
$\sum_j c_j j^s |s_{n,j}|^r$ by $\sum_i a_i |u_{n+1-i}|^r$, where
$a_i=\sum_{j\ge i}w_j j^s/\mu_{1,H}\le C_s i^s b_i$. Weighted Holder
then bounds the latter by $C_{p,r,s} L_n^{r/(2p)}$; the series of
polynomial moments of $b_i$ are uniformly bounded. For the part $j>n$
there is in addition a factor $C\theta^n$, $\theta<1$. To see this,
split the weighted Holder sum at $i=n/2$: for $i\le n/2$ the ratio of
the restricted $a_i$ to $b_i$ is at most $C_s(n+1)^s q^{n/2}$, using
$b_i\ge w_i/\mu_{1,H}$; for $i>n/2$ the weight $b_i$ itself has an
exponential tail. These estimates and the conditional drift bound
give uniform $L^r$ estimates at the needed exponents: in particular the
linear saturation deficit is $O(h)$ in $L^4$ and the Taylor remainder
after the cubic term is $O(h^2)$ in $L^1$.

To apply the inverse lag filter to this nonstationary row, set the
velocity to zero before index zero **in the filter inputs only**. The
contribution of the actual negative-time prehistory to $y_n$ is bounded
by $C_K q^n$ using $b_{i+n}\le q^n b_i$. The zero-extended filter's
output increments therefore have $L^4$ bound $C_K(\sqrt h+q^{n-1})$
for $n\ge1$, with a bounded jump at zero. The uniformly exponential
inverse-filter coefficients give
$\|u_n-y_n\|_4\le C_K(\sqrt h+\rho^n)$ for some $\rho<1$.
For $j\le n$ the lag average differs from $y_n$ by at most
$C_K((1+j)\sqrt h+\rho^{n-j})$ in $L^4$. For $j>n$ use the age-tail
estimate above. Inserting these in the cubic drift replacement of the
stationary proof gives a per-step error at most $C_K h(\sqrt h+\rho_1^n)$
in $L^1$, for some $\rho_1<1$. Its sum over $T/h$ steps vanishes.

It follows by the same Brownian coupling and stopping argument that
the slow process converges on each bounded slow-time window along
subsequences with $H\to H_*$ and $y_0$ convergent. Moreover $u-y$ tends
to zero uniformly in probability on windows separated from zero (use
the $L^4$ bound and a union bound). With $m=\lceil1/h\rceil$, this gives
a probability bounded below by $a_K>0$, uniformly over $V_0\le K$ and
$H$, for the event $|u_n|\ge1$ throughout $m\le n<2m$.
Otherwise take a contradicting sequence with $h\downarrow0$, compact
$y_0$ and a convergent subsequence of horizons. For each such limiting
SDE, the event of staying strictly outside the unit ball over $[1,3]$
has positive probability: a smooth controlled path can reach a point
of norm two before time one and stay there, and additive Brownian noise
has positive probability in a sufficiently narrow uniform tube around
the corresponding control. Continuity of the stopped solution with
respect to that driving path establishes the positive-probability
event. The compact-window convergence then contradicts probabilities
tending to zero. This argument makes no assertion about an empty buffer
in the model; the zero extension above is solely a filter identity.

## Coupling and integrating the correlation tail

Run two filled histories with identical new Gaussian innovations, and
write $d_n=|u_n-\tilde u_n|$, $D_n=\sum_i b_i d_{n+1-i}$. The radial
map $G_h(z)=z\exp(-h|z|^2/2)$ has derivative norm at most one everywhere.
More precisely, $\|DG_h(z)\|\le1-c\min(h|z|^2,1)$, by the radial and
tangential eigenvalues. If $|u_n|\ge1$, at least one quarter of the
segment from $u_n$ to $\tilde u_n$ lies outside the ball of radius $1/2$:
for short segments use the quarter near $u_n$, and for length greater
than two use the bound of one on the chord through the ball. Thus its
age-one contribution contracts by a factor at most $1-c'h$.
Every other age map is nonexpanding. Since the oldest lag obeys the
exact weighted difference identity, this yields

$$
D_{n+1}-D_n=d_{n+1}-\sum_i p_i d_{n+1-i}
  \le -\eta_0 h\,\mathbf1_{\{|u_n|\ge1\}}d_n,
$$

with $\eta_0>0$ uniform in $H$. In an active block indexed $0$ to $m-1$,
monotonicity and $D_n\le q^n D_0+\sum_{k=1}^n b_{n+1-k}d_k$ imply
$(m-1)D_m\le C_qD_0+B_H\sum_{n=0}^{m-1}d_n$. Combining the bounds gives
$D_m\le \rho_2 D_0$ uniformly for sufficiently small $h$, $\rho_2<1$.
Thus in the full block $2m$ the **expected** contraction is strict on
the set $V_0+\tilde V_0\le K$, while $D$ never increases elsewhere.

For clarity, let $V_\Sigma=V+\tilde V$. At block endpoints the conditional
drift is $\mathbb E V_\Sigma'\le\lambda_0 V_\Sigma+C_0$ with
$\lambda_0<1$. Choose $K>2C_0/(1-\lambda_0)$. On that sublevel set
$\mathbb E D'\le(1-\sigma_0)D$ with $\sigma_0>0$ from the active block;
outside it use $D'\le D$ and the drift. For sufficiently small fixed
$\tau>0$, these inequalities give strict contraction of
$\mathbb E[D'(1+\tau V_\Sigma')]$ relative to $D(1+\tau V_\Sigma)$ on
both sets. Indeed use $D'\le D$ on the $\tau V_\Sigma'$ term, absorb
$\tau C_0$ by $\sigma_0$ on the sublevel set, and by the drift of
$V_\Sigma$ outside. This is a direct weighted-coupling argument of the
type used by [Hairer, Mattingly and Scheutzow](https://arxiv.org/abs/0902.4495),
not an appeal to a total-variation minorization of a growing history.

Iterating the block inequality and using $d_k\le D_k$ and monotonicity
between blocks bounds $\mathbb E[d_k\mid\text{initial histories}]$ by
$C e^{-c kh}D_0(1+\tau V_{\Sigma,0})$. Choose initially independent
stationary histories, also independent of the shared future noise.
Then $\tilde u_k$ is independent of $u_0$; orthogonal symmetry gives zero
mean. Multiply the coupling bound by $|u_{0,1}|$ and average. All weights
have bounded sum and all stationary moments are uniformly bounded by
the preceding stationary result, so the prefactor is bounded. This
proves the covariance estimate. The
[fixed-parameter Green--Kubo identity](../../../reports/reference/fading_memory_diffusive_transport_2026-11-21.md)
gives $A_H/R^2=h[C_{H,h}(0)+2\sum_{k\ge1} C_{H,h}(k)]$.
The stationary compact-window limit and the new exponential bound
allow dominated convergence of the rescaled covariance integral.
