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
Below, a [finite-window bound](#a-finite-critical-window-at-fixed-width)
also controls the critical linear approximation at a given width.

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

The [horizon-specific critical limit](critical_memory_cutoff_2026-12-07.md)
removes the growth condition when the gain is calibrated on the actual
retained first age moment. It also gives the linear drift that survives
when the gain differs from that value by order $1/N$.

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

## A finite critical window at fixed width

Let $x^{\rm lin}$ denote the untruncated, flat-prehistory, critical
linear path with exactly the same innovations as $x$. For every
fixed or varying width $R>0$ (constant within the run) and horizon
$H$, put $T_H=\sum_{j\ge H}j w_j=q^H(H+q/\alpha)$, with $T_\infty=0$.
Then, uniformly in $R,H,\varepsilon$ and integer $N\ge1$,

$$
\frac{\|\max_{0\le k\le N}|x_k-x_k^{\rm lin}|\|_{L^2}}
     {\varepsilon N^{3/2}}
\le C(q,d)\left[(\varepsilon N/R)^2+NT_H+N^{-1/2}\right].
$$

The three terms come from saturation, cutoff, and empty initialization,
respectively. This controls an actual finite run under the coupled law,
not only convergence under a joint limit.

**Moment bound.** The conditional drift is a nonnegative weighted sum
of earlier $v_{n+1-l}$. The coefficient of lag $l\ge1$ is at most
$\lambda\sum_{j\ge l}w_j=\alpha q^{l-1}$, and these upper bounds sum
to one. The native start and finite cutoff only drop terms. Jensen's
inequality (assign the unused weight to zero) and independence of the
next Gaussian innovation give, for every integer $p\ge1$,

$$
E|v_n|^{2p}\le (\varepsilon^2 n)^p E|G|^{2p},\qquad
G\sim\mathcal N(0,I_d).
$$

Indeed, for a fixed drift $b$ the conditional $2p$-th moment after
adding noise is a polynomial in $|b|^2$ with nonnegative coefficients.
Induct in time on the moments up to order $2p$. By Jensen and the lag
bounds the $2k$-th drift moment at step $n$ is at most
$(\varepsilon^2 n)^k E|G|^{2k}$. In the conditional polynomial those
upper moments are precisely those of $\varepsilon\sqrt n G$; adding
independent noise to it gives the claimed bound at step $n+1$.

For $M_3=E|G|^6=d(d+2)(d+4)$ and $\mu_3=\sum j^3w_j$, this yields
$\|E_n\|_2\le\lambda\mu_3\sqrt{M_3}\,\varepsilon^3 n^{3/2}/(2R^2)$.
The empty-start omission has norm at most
$\lambda\varepsilon\sqrt{d}\,q^n n^{3/2}$, and the cutoff omission at
most $\lambda\varepsilon\sqrt{dn}\,T_H$. These follow from Minkowski
on the age displacements and $1-e^{-u}\le u$. Subtract the exact
linear recursions, then sum the velocity difference:

$$
x_k-x_k^{\rm lin}=-\sum_{n=0}^{k-1}[1+\alpha(k-1-n)](E_n+L_n).
$$

Taking the largest $k\le N$ and summing the norm bounds proves the
estimate. For example, the constant can be taken as
$(1+\alpha)\lambda[\mu_3\sqrt{M_3}/2+\sqrt d(1+\sum_{n\ge0}q^n n^{3/2})]$.

**Consequence.** The normalized root-mean-square endpoint differs by
at most the same bound from the explicit critical value
$[d N^{-3}\sum_{j=0}^{N-1}(1+\alpha j)^2]^{1/2}$, which tends to
$\alpha\sqrt{d/3}$. Thus the $N^3$ mean-square growth is a controlled
finite-window approximation when $N$ is large but $\varepsilon N/R$
and $NT_H$ are small. The bound does not give an upper time for the
onset of diffusion and does not apply to a mixed-sign two-Gaussian
force. The moment bound also gives uniform integrability of the
squared rescaled endpoint in the joint critical limit; the convergence
of its second moment does not have to be assumed.

## Scope for Paper I

The cubic coefficient is computed from an age moment, not fitted.
Nonlinear velocity friction itself is known, for example in
[Erdmann et al.](https://arxiv.org/abs/cond-mat/9912465). The claim here
is the reduction from the spatial Gaussian-memory recursion at its
linear critical slope, including the empty start, not a new friction
law. Neither $R_N/N\to0$ with $R_N$ diverging nor the time needed at a
finite width to see diffusion is covered. No anomalous stationary phase,
particle interpretation, or priority claim follows.
