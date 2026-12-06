# Critical aging with a bounded Gaussian force

Analytical result for review, 2026-12-06. No target trajectory, parameter
search, or change to the model. This uses a pure repulsive Gaussian,
not the archived two-Gaussian parameter cells.

**Result.** Keep geometrical aging and noise fixed, and choose the
linear critical slope. If the Gaussian width grows much faster than
the observation horizon $N$, the critical position limit is integrated
Brownian motion. When width is proportional to $N$, the cubic force
correction survives: the position limit is the integral of a noisy
velocity with cubic damping. At each *fixed* finite width, the separate
[long-time theorem](transport_scope_2026-12-01.md) gives ordinary
diffusion instead. These limits are not interchangeable.

## Scaling and exact reduction

Fix dimension $d$, $q\in(0,1)$, $\alpha=1-q$, noise $\varepsilon>0$,
and weights $w_j=\alpha q^j$. Start with the native empty buffer and
$x_0=0$. Within a run with Gaussian width $R_N$, use

$$
v_{n+1}=\lambda\sum_{j=0}^{n-1} w_j z_{n,j}
  \exp[-|z_{n,j}|^2/(2R_N^2)]+\varepsilon\xi_{n+1},\qquad
z_{n,j}=x_n-x_{n-j},\quad \lambda=\alpha/q .
$$

The empty sum is zero. At finite horizon $H_N$, also require $j<H_N$.
This is the kernel $K_R(z)=R^2\exp[-|z|^2/(2R^2)]$ with its
curvature held fixed as its width changes. In auxiliary expressions
only, extend the path flat by $x_k=0$ for $k<0$. Put
$s_n=\sum_{j\ge0}w_jx_{n-j}$ and $y_n=\lambda(x_n-s_n)$.
Let $E_n$ be the flat-history deficit from the saturation,

$$
E_n=\lambda\sum_{j\ge0} w_j z_{n,j}
  (1-\exp[-|z_{n,j}|^2/(2R_N^2)]),
$$

and let $L_n$ be the saturated force contribution of the auxiliary
marks omitted in the actual sum. Thus $s_{n+1}=q s_n+\alpha x_{n+1}$
gives the exact relations

$$
v_{n+1}=y_n-E_n-L_n+\varepsilon\xi_{n+1},\qquad
y_{n+1}=y_n-\alpha(E_n+L_n)+\alpha\varepsilon\xi_{n+1}.
$$

The coefficient of $y_n$ in the second relation is exactly one because
$q(1+\lambda)=1$. Without saturation, this is the critical mode of the
[linear Aging comparison](aging_full_text_comparison_2026-10-25.md).

## Joint limit

If $R_N/N\to r\in(0,\infty]$, the rescaled paths
$(y_{\lfloor Nt\rfloor}/\sqrt{N},x_{\lfloor Nt\rfloor}/N^{3/2})$
converge on every fixed finite time interval (in Skorokhod $J_1$) to
$(V_t,\int_0^t V_s\,ds)$, where

$$
dV_t=-\beta(q,r)|V_t|^2V_t\,dt+\alpha\varepsilon\,dW_t,\quad
V_0=0,\qquad
\beta(q,r)=\frac{\alpha\lambda\sum_{j\ge1}j^3 w_j}{2r^2}
=\frac{1+4q+q^2}{2(1-q)r^2} .
$$

At $r=\infty$, set $\beta=0$. The finite-horizon version holds if
$N\sum_{j\ge H_N}j w_j\to0$. This is a sufficient condition for
the critical scaling, not required by the fixed-width diffusion theorem.

**Control of omissions.** Write $S_n=\max_{k\le n}|v_k|$ ($S_0=0$).
The first age moment satisfies $\lambda\sum_j j w_j=1$, so for any
width or horizon $S_n\le\varepsilon\sum_{k=1}^n|\xi_k|$.
The missing empty-start tail contributes at most
$\lambda q^n|x_n|$ and has a uniformly bounded expected sum over all
times, by $E|x_n|\le C n^2$. The separate cutoff tail contributes at
most $\lambda S_n\sum_{j\ge H_N} j w_j$; allowing both bounds can
overcount but bounds their union. On $n\le NT$ the maximum empty-tail
error and the largest innovation are both at most $N^{1/4}$ with
probability tending to one.

**Stopped expansion.** Stop before $|y_n|>M\sqrt N$. Up to the exit,
the first exact relation gives $S_n\le(M+1)\sqrt N$ by induction on
the preceding high-probability event (for fixed $M,T$ and large $N$).
Indeed, assuming this bound so far, $|E_n|\le C_M N^{-1/2}$ from
$1-e^{-u}\le u$ and the third age moment, and the cutoff error is
$o_M(N^{-1/2})$. The two remaining errors of order $N^{1/4}$
fit below the spare $\sqrt N$. The empty-tail sum, divided by
$\sqrt N$, vanishes in probability. For each fixed $j$, the exact
relations then give uniformly for $n\ge j$ before exit
$z_{n,j}/\sqrt N=j y_n/\sqrt N+o_P(1)$: the changes of $y$ over
finitely many recent steps and the differences of $v$ and $y$
are at most $O_{M,j}(N^{1/4})$ on the same event.

Using $|(1-e^{-u})-u|\le u^2/2$, the fifth age moment bounds the
Taylor error in $\sqrt N E_n$ by $O_M(N^{-1})$. To replace the lag
vectors by $j y_n$, first keep finitely many ages and discard their
finite start interval in the time sum. The remaining age tail is
bounded by $C_M\sum_{j>J}j^3w_j$, which goes to zero. Consequently
the drift in the rescaled $y$ recursion has the stated cubic limit
in its time sum, uniformly up to the exit on $[0,T]$.

**Removal of the stop.** Realize each row's Gaussian innovations as
the rescaled increments on a Brownian grid. On each bounded ball the
cubic drift is Lipschitz, so comparison of the stopped integral
equations by Gronwall gives convergence uniformly on compact time
intervals in probability under this coupling. The limit cannot
explode: the Ito drift of $|V|^2$ is bounded above by
$d\alpha^2\varepsilon^2$, which bounds the exit probability by
$d\alpha^2\varepsilon^2 T/M^2$. Localization then gives the unstopped
convergence. The first relation also shows that $v_{\lfloor Nt\rfloor+1}/\sqrt N$
has the same limit as the slow state. Summing it gives the position
integral; the scaled sums of the innovations, the saturation and the
omitted tails vanish on the $N^{3/2}$ position scale.

## Scope for Paper I

The cubic coefficient is computed from an age moment, not fitted.
Nonlinear velocity friction itself is known, for example in
[Erdmann et al.](https://arxiv.org/abs/cond-mat/9912465). The claim here
is the reduction from the spatial Gaussian-memory recursion at its
linear critical slope, including the empty start, not a new friction
law. Neither $R_N/N\to0$ with $R_N$ diverging nor the time needed at a
finite width to see diffusion is covered. No anomalous stationary phase,
particle interpretation, or priority claim follows.
