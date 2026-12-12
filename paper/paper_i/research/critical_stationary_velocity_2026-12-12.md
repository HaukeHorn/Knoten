# Stationary critical velocities for finite and growing memory

Analytical result for review, 2026-12-12. This joins the
[critical time-window proof](critical_memory_cutoff_2026-12-07.md) to
stationary velocity laws, without a new force or target run. It does not
yet extend the [integrated covariance result at two slots](critical_diffusion_bridge_2026-12-07.md).

## Result

Keep dimension and $0<q<1$ fixed. Use the pure repulsive Gaussian of
width $R$, innovation amplitude $\varepsilon>0$, weights $w_j=(1-q)q^j$,
and the horizon-specific critical gain $\lambda_H=1/\mu_{1,H}$, where
$\mu_{k,H}=\sum_{1\le j<H}j^k w_j$. For $h=\varepsilon/R\downarrow0$
let $H=H_h\to H_*\in\{2,3,\ldots,\infty\}$, fixed within each run,
and start in its stationary relative history. There is no lower bound
on the rate of horizon growth. With $u_n=v_n/\sqrt{\varepsilon R}$,
$u_{\lfloor t/h\rfloor}$ converges on every fixed time interval in
Skorokhod $J_1$ to the stationary solution of

$$
dU=-\beta_*|U|^2U\,dt+B_*^{-1}dW,\qquad
B_H=\frac{\mu_{2,H}+\mu_{1,H}}{2\mu_{1,H}},\qquad
\beta_H=\frac{\mu_{3,H}}{2\mu_{1,H}B_H}.
$$

Here $B_*=B_{H_*}$ and $\beta_*=\beta_{H_*}$. The one-time density
is proportional to $\exp[-\beta_*B_*^2|u|^4/2]$. Stationary two-time
velocity covariances converge for each fixed rescaled lag.

## Moment bounds independent of the horizon

Set $c_j=jw_j/\mu_{1,H}$, $s_{n,j}=j^{-1}\sum_{i=0}^{j-1}u_{n-i}$.
The weights $c_j$ sum to one. The exact conditional mean of $u_{n+1}$
and the noise are

$$
F_h=\sum_{j<H}c_j s_{n,j}e^{-h j^2|s_{n,j}|^2/2},\qquad
u_{n+1}=F_h+\sqrt h\,\xi_{n+1}.
$$

For each fixed $h>0$, $F_h$ is bounded even at infinite horizon, so
the stationary history laws from the
[future-coupling argument](../../../reports/reference/fading_memory_future_mixing_2026-11-21.md)
have finite velocity moments of all orders. To make the bounds
uniform, put $M_p=\mathbb E|u_n|^{2p}$ in stationarity. Conditional
Gaussian moments give a correction at most $C_p h(1+|F_h|^{2p-2})$
to $|F_h|^{2p}$ for $0<h\le1$. Convexity, followed by stationarity of
each velocity in every average, gives

$$
\mathbb E|F_h|^{2p}\le
M_p-c_1\mathbb E\left[|u_n|^{2p}(1-e^{-ph|u_n|^2})\right].
$$

We kept only the youngest nonzero age's deficit. All other deficits
are nonnegative. The same convexity bounds $\mathbb E|F_h|^{2p-2}$
by $M_{p-1}$, with $M_0=1$. Since $c_1\ge(1-q)^2$ and
$1-e^{-ph|u_n|^2}\ge h(1-e^{-p})$ for $|u_n|\ge1$, stationarity yields
$M_p\le C_{p,q,d}(1+M_{p-1})$. This proves all uniform moment bounds
without controlling the oldest lag individually.

## The slow velocity is stationary as well

Use the lag coefficients $p_\ell$ and $b_\ell$ from the
[exact slow projection](critical_memory_cutoff_2026-12-07.md#exact-slow-projection-and-uniform-control-of-the-other-lags).
On the two-sided stationary history write
$y_n=\sum_\ell b_\ell u_{n+1-\ell}/B_H$ and $F_0=\sum_j c_j s_{n,j}$.
Then $\Delta y_{n+1}=(F_h-F_0+\sqrt h\,\xi_{n+1})/B_H$ exactly.
The uniform moments and $1-e^{-z}\le z$ bound $F_h-F_0$ in every fixed
$L^p$ by $C_p h$, since the requisite geometric age moments are bounded.
Thus $\|\Delta y\|_p\le C_p\sqrt h$.

The inverse lag filter from the same proof acts on the two-sided
stationary sequence by absolutely summable convolution. In particular
$u-y$ is that proof's uniformly summable filter of $\Delta y$.
Consequently $\|u_n-y_n\|_p\le C_p\sqrt h$ and, by telescoping the
slow increments inside an average,
$\|s_{n,j}-y_n\|_p\le C_p(1+j)\sqrt h$. Expanding $F_h-F_0$ using
$|1-e^{-z}-z|\le z^2/2$ and replacing $s_{n,j}$ by $y_n$ gives

$$
y_{n+1}-y_n=-h\beta_H |y_n|^2y_n
       +B_H^{-1}\sqrt h\,\xi_{n+1}+r_{n,h},\qquad
\mathbb E|r_{n,h}|\le C h^{3/2}.
$$

The Taylor error uses the bounded fifth age moment; the replacement
error uses $|s|^2s-|y|^2y$ bounded in norm by
$C(|s|^2+|y|^2)|s-y|$. The sum of remainder norms over any $T/h$
updates therefore tends to zero in $L^1$.

The initial slow marginals are tight. Along each convergent subsequence,
couple these initial values and use Brownian grid increments for the
future innovations, independently of the initial history. The displayed
recursion converges to the SDE on stopped balls by the locally Lipschitz
drift, Gronwall, and Brownian continuity. The limiting SDE is nonexplosive
by the negative quartic term in the drift of $|U|^2$, so localization
removes the balls. A union bound with any $p>2$ transfers the path limit
from $y$ to $u$ on the whole compact time window. Stationarity gives the
same limiting marginal at every time. The nondegenerate SDE has positive
transition densities, so its reversible quartic density is the unique
invariant probability and no choice of subsequence remains. The fourth
moment bound gives uniform integrability for the two-time covariances.

## Remaining transport question

This settles the stationary lag-scale problem without imposing an order
on the limits of horizon growth and weak noise. It does not bound the
covariance tail uniformly as rescaled time tends to infinity. Pointwise
convergence of covariances does not justify their integration; the
long-time covariance transfer outside $H=2$ still needs that separate
estimate. The paper's frozen manuscript has not been changed.
