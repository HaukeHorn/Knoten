# Critical transport with a finite or growing memory cutoff

Analytical result for review, 2026-12-07. It strengthens the
[critical saturation limit](critical_saturation_crossover_2026-12-06.md)
without changing the force family. No target trajectory or parameter fit.

**Result.** At the critical gain for the **actual** memory horizon,
the integrated cubic velocity diffusion survives even at fixed finite
horizon. There is no minimum growth rate for the horizon if it tends
to infinity. An $O(N^{-1})$ error in the actual linear gain instead
survives as linear drift in the velocity limit.

## Statement

Use the pure repulsive Gaussian recursion, from the empty start,
with unnormalized weights $w_j=(1-q)q^j$, fixed $q\in(0,1)$, Gaussian
innovations of amplitude $\varepsilon>0$, width $R_N$, and a horizon
$H_N\in\{2,3,\ldots,\infty\}$ constant within each row. Write
$v_n=x_n-x_{n-1}$, $x_0=0$, and define the age moments and lag scale

$$
\mu_{k,H}=\sum_{1\le j<H}j^k w_j,\qquad
B_H=\frac{\mu_{2,H}+\mu_{1,H}}{2\mu_{1,H}} .
$$

Suppose $H_N\to H_*\in\{2,3,\ldots,\infty\}$,
$R_N/N\to r\in(0,\infty]$, and the positive force multiplier
$\lambda_N$ satisfies $N(\lambda_N\mu_{1,H_N}-1)\to\kappa\in\mathbb R$.
On each fixed time interval, the paths
$(v_{\lfloor Nt\rfloor}/\sqrt N,x_{\lfloor Nt\rfloor}/N^{3/2})$
converge in law in Skorokhod $J_1$ to $(V_t,\int_0^t V_s\,ds)$, where

$$
dV_t = \left[\frac{\kappa}{B_{H_*}} V_t
-\frac{\mu_{3,H_*}}{2r^2\mu_{1,H_*}B_{H_*}}|V_t|^2V_t\right]dt
+\frac{\varepsilon}{B_{H_*}}dW_t,\qquad V_0=0.
$$

At $r=\infty$ the cubic term is zero. At $H_*=\infty$,
$B_\infty=(1-q)^{-1}$ and the cubic coefficient agrees with the
untruncated limit. At $H_*=2$ the velocity alone already obeys a
first-order Markov recursion once the buffer is filled; $B_2=1$
and the cubic coefficient is $1/(2r^2)$. The limiting power
$N^{3/2}$ is thus not evidence of a long memory.

## Exact slow projection and uniform control of the other lags

Extend $x_n=v_n=0$ for $n\le0$ only in auxiliary expressions. Suppress
the row indices, set $\gamma=\lambda\mu_{1,H}$, and define
$p_\ell=\sum_{j=\ell}^{H-1}w_j/\mu_{1,H}$ for $\ell\ge1$
(infinite upper limit at $H=\infty$). These nonnegative coefficients
sum to one. Write $b_\ell=\sum_{k\ge\ell}p_k$, so $\sum b_\ell=B_H$,
and set $y_n=\sum_{\ell\ge1}b_\ell v_{n+1-\ell}/B_H$.
Let $E_n$ be the saturation deficit of the flat-history force
(sum over $j<H$), and $L_n$ the saturated force of its unwritten
slots ($n\le j<H$). With $z_{n,j}=x_n-x_{n-j}$ this means

$$
E_n=\lambda\sum_{j<H}w_j z_{n,j}
        (1-e^{-|z_{n,j}|^2/(2R^2)}),\qquad
L_n=\lambda\sum_{n\le j<H}w_j z_{n,j}e^{-|z_{n,j}|^2/(2R^2)} .
$$

Telescoping the lag displacements and the weights gives the exact
identities

$$
\begin{aligned}
v_{n+1}&=\gamma\sum_{\ell\ge1}p_\ell v_{n+1-\ell}
  +\varepsilon\xi_{n+1}-E_n-L_n,\\
B_H(y_{n+1}-y_n)&=(\gamma-1)\sum_{\ell\ge1}p_\ell v_{n+1-\ell}
  +\varepsilon\xi_{n+1}-E_n-L_n .
\end{aligned}
$$

The second identity does not require the discarded tail to be small
on the $N$-step time scale. To control the difference between $v$
and $y$, let $P_H(\zeta)=\sum_{\ell\ge1}p_\ell\zeta^\ell$.
The filter mapping $v$ to $y$ is
$F_H(\zeta)=(1-P_H(\zeta))/(B_H(1-\zeta))$, with $F_H(1)=1$.
It has no zeros on the closed unit disk. For $|\zeta|<1$,
$|P_H(\zeta)|<1$; on the unit circle, $P_H(\zeta)=1$
requires $\zeta=1$ since $p_1>0$.
There is a common disk of radius greater than one on which all
the filters are zero-free. In fact $p_\ell\le C_q q^{\ell-1}$,
and $F_H$ converges uniformly on compact disks of radius less than
$q^{-1}$ to $F_\infty(\zeta)=(1-q)/(1-q\zeta)$ as $H\to\infty$.
This handles large $H$; finitely many remaining filters can be
handled by decreasing the common radius. On a smaller such disk,
$(F_H^{-1}-1)/(1-\zeta)$ is analytic and bounded uniformly in $H$,
including its removable value at one. Its power series coefficients
therefore have uniformly bounded absolute sum by Cauchy's estimate.
Inverting the filter gives

$$
|v_n-y_n|\ \le\ C_q\max_{1\le k\le n}|y_k-y_{k-1}|.
$$

## Passage to the limit

For $n\le NT$ the positive age and velocity weights bound
$S_n=\max_{k\le n}|v_k|$ by
$S_{n+1}\le\max(1,\gamma)S_n+\varepsilon|\xi_{n+1}|$.
Since $\gamma=1+O(N^{-1})$, $E|x_n|\le C_T n^2$ on the window.
The empty-start term obeys $|L_n|\le\lambda q^n|x_n|$; hence its
expected sum is uniformly bounded. With probability tending to
one, both $\max_{n\le NT}|L_n|$ and
$\varepsilon\max_{n\le NT+1}|\xi_n|$ are at most $N^{1/4}$.

Stop when $|y_n|>M\sqrt N$. Up to the stop, induction gives
$S_n\le(M+1)\sqrt N$ before exit for large $N$. Indeed, given
this bound through the old step, $|E_n|\le C_M N^{-1/2}$ by
$1-e^{-u}\le u$ and the uniform third age moment. The detuning
term in the second identity is also $O_M(N^{-1/2})$.
Consequently $|\Delta y|=O_M(N^{1/4})$, including the step into
the stop. The filter bound then shows $v_n-y_n=o_P(\sqrt N)$
uniformly before exit, which closes the induction.

For each fixed age, the lag displacement divided by $\sqrt N$
is $j y_n/\sqrt N+o_P(1)$ before exit, once $n\ge j$.
For the remaining ages the third moment tail bounds the error
in $\sqrt N E_n$, and the first moment (or the $p_\ell$ tail)
bounds the error in the detuning term. The Taylor remainder in
$\sqrt N E_n$ is $O_M(N^{-1})$ by the fifth moment and
$|(1-e^{-u})-u|\le u^2/2$. Taking a fixed finite set of ages
first, its finite initial interval can be discarded in the
time integral. The resulting drift in the rescaled recursion
converges in its time sum to the two stated drift terms.
The total contribution of $L_n/\sqrt N$ tends to zero.

Couple the row innovations to increments of a Brownian motion on
the $1/N$ grid. The stopped rescaled recursion now converges by
Gronwall on bounded balls, where the limiting drift is Lipschitz.
The stopped Ito estimate for $|V|^2$, with drift bounded above
by $C(1+|V|^2)$ even if $\kappa>0$, bounds the finite-window exit
probability by $C_T/M^2$. Localization removes the stop. The
velocity and $y_n$ have the same limit, and summation of the velocity
gives the position integral.

## What the cutoff changes

Exact critical retuning means $\lambda_N=1/\mu_{1,H_N}$, with no
extra growth condition on $H_N$. If the infinite-horizon critical
gain $\lambda_\infty=(1-q)/q$ is kept instead, then
$\gamma-1=-\lambda_\infty T_{H_N}$ exactly, where
$T_H=q^H(H+q/(1-q))$ is the lost first age moment. Thus along any
sequence with $NT_{H_N}\to\ell\in[0,\infty)$ the cutoff gives
$\kappa=-\lambda_\infty\ell$. For integer horizons such a limit
may require a subsequence. The previous condition $NT_{H_N}\to0$
keeps that drift at zero; it is not a requirement on critical
scaling with the horizon-specific gain. The case $NT_{H_N}\to\infty$
at unretuned gain is outside this near-critical theorem.

The comparison to linear aging in
[Milisic, Meunier and Roux](https://doi.org/10.2139/ssrn.6659876)
still applies to the linear threshold. The bounded Gaussian force,
cubic term and horizon-uniform lag control are the contributions
to review; stochastic reduction near delay instabilities itself
is established, for example in
[Lingala and Sri Namachchivaya, Section 8](https://arxiv.org/abs/1403.3029v4).
This result does not give a quantitative late crossover at fixed
width or extend to the archived mixed-sign force.
