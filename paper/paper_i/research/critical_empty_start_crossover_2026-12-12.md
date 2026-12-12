# The empty-start crossover is uniform in the critical memory horizon

Analytical result for review, 2026-12-12. This transfers the stationary
[covariance-tail bound](critical_covariance_tail_2026-12-12.md) to the
native empty buffer, with no simulation or force retuning beyond the
critical choice for the actual horizon.

## Result

Fix dimension and $0<q<1$. Use the pure repulsive Gaussian of width $R$
with innovation scale $\varepsilon$, native weights $w_j=(1-q)q^j$ without
renormalization, and gain $1/\mu_{1,H}$ for $2\le H\le\infty$. Write
$h=\varepsilon/R$, $u_j=(x_j-x_{j-1})/\sqrt{\varepsilon R}$. There are
$C,h_0>0$ independent of $H$ such that, from the empty start, for $n\ge1$
and $0<h\le h_0$,

$$
\left|\frac{\mathbb E[(x_{n,1}-x_{0,1})^2]}{n R^2}
            -\frac{A_H(R,\varepsilon)}{R^2}\right|\le\frac{C}{nh}.
$$

Here $A_H$ is the scalar Brownian covariance per step, in the same
convention as the [two-slot result](critical_diffusion_bridge_2026-12-07.md).
For any $H_h\to H_*$ and $h\downarrow0$, the normalized variance therefore
has the covariance-bridge limit whenever $nh\to\infty$, without waiting
for $n\ge H_h$. For $nh\to t\in(0,\infty)$ its limit is instead
$t^{-1}\mathbb E[(\int_0^t U_1(s)\,ds)^2]$, where the critical limiting
velocity diffusion starts at zero. These statements compare the same
rule at different times; they do not give a new functional central limit
theorem in the joint long-time and weak-noise regime.

## The missing ages are a summable perturbation

Write $Z_j=(u_j,u_{j-1},\ldots)$ for the relative history, with zeros at
nonpositive indices for the empty start. Let $P$ denote the filled-buffer
operator and $Q_j$ the [native update](../../../src/emergenz_knoten/core.py)
from time $j$ to $j+1$ at the empty start. It drops force terms at ages
$\ell\ge j$: $x_0$ was not deposited. In particular $u_1,u_2$ are both
free innovations. On an empty
history at time $j\ge1$, the dimensionless lag displacement for any
omitted age is exactly $\sum_{k=1}^j u_k$. The filled and empty next
histories, coupled with the same innovation, differ only in their first
entry, by a vector $a_j$ with

$$
|a_j|\le \mu_{1,H}^{-1}\sum_{\ell\ge j}w_\ell
                         \left|\sum_{k=1}^j u_k\right|.
$$

The increment difference vanishes at $j=0$ and after all ages have
been filled. The conditional Lyapunov estimate of the covariance-tail
proof still holds for $Q_j$ after $j\ge2$: age one is then present, and
the other missing terms reduce the positive Jensen upper bound.
The two initial free steps have bounded moments on the scaled units.
Thus all fixed moments of the lag functionals
$L_p(z)=\sum_i b_i|z_i|^{2p}$ are bounded in expectation uniformly in
$j,H,h$ for the empty row. The same holds for a single filled step
from an empty history by the filled drift bound. Consequently
$\|a_j\|_{L^r}\le C_r(1+j)q^j$ for every fixed finite $r$.

## Track both times in a velocity correlation

Let $f(z)$ be the first coordinate of the newest velocity, and let
$D(z,z')=\sum_i b_i|z_i-z_i'|$. The weighted coupling in the covariance-tail
proof gives, for any sufficiently large integer $p$, the estimate

$$
\mathbb E[D(Z_m,Z_m')(1+L_p(Z_m)+L_p(Z_m'))]
\le C e^{-cmh}D(z,z')(1+L_p(z)+L_p(z')).
$$

In that proof the contraction is shown at block endpoints. The same
estimate between endpoints follows by nonincrease of $D$ and the
conditional drift bound for $L_p+\delta h J_p$, a functional comparable
to $L_p$. The constants may depend on $p$, not on the horizon.

For $g_k=f P^k f$, this yields, at a possibly larger exponent $p'$, the
bound

$$
|P^m g_k(z)-P^m g_k(z')|
\le C e^{-c(m+k)h}D(z,z')(1+L_{p'}(z)+L_{p'}(z')).
$$

Indeed $f$ is $D$-Lipschitz. Integrating the coupling against a stationary
second history gives $|P^k f(z)|\le C e^{-ckh}(1+L_p(z))^{1+1/(2p)}$,
using zero stationary mean and the weighted Holder bound on $D$.
Apply the product rule for differences to $f P^k f$ and use
$L_p^2\le B_H L_{2p}$ to absorb the resulting weights into $L_{2p}$.
The weighted coupling at exponent $p'=2p$ then gives the displayed
estimate. For $f$ alone the same estimate, without the $k$ factor,
follows directly from the coupling.

Let $\nu_i$ be the empty-start law of $Z_i$ and $\pi$ the invariant
law. First compare $\nu_i g_k$ with $\pi g_k$ by replacing the incomplete
writes one at a time:

$$
\nu_i g_k-\pi g_k=(\delta_0 P^i-\pi)g_k
       +\sum_{j=0}^{i-1}\nu_j(Q_j-P)P^{i-1-j}g_k .
$$

The first term costs $C e^{-c(i+k)h}$. Each summand costs at most
$C(1+j)q^j e^{-c(i-1-j+k)h}$, because the single-step coupling distance
is $|a_j|$ ($b_1=1$) and the moments in the weight are bounded.
Reduce $h_0$ if needed so $q e^{c h_0}<1$. The sum still costs
$C e^{-c(i+k)h}$. This is an application of the kernel replacement
identity used in [Rudolf and Schweizer's perturbation bounds](https://arxiv.org/abs/1503.04123),
here with a deterministic time-dependent write defect.

There is a second error because writes *between* observation times
$i$ and $i+k$ can also be incomplete. Telescoping the future operator
gives its exact contribution

$$
\sum_{j=i}^{i+k-1}
\mathbb E\left[f(Z_i)(Q_j-P)P^{i+k-1-j}f(Z_j)\right].
$$

The conditional expectation of the one-step difference uses the same
coupling, the Lipschitz bound for $P^r f$, and Holder's inequality with
the extra factor $f(Z_i)$. Uniform moments again give a summand bound
$C(1+j)q^j e^{-c(i+k-1-j)h}$. The same geometric sum applies. Thus,
including $k=0$ (empty second sum),

$$
|\mathbb E[u_{i,1}u_{i+k,1}]-C_{H,h}(k)|\le C e^{-c(i+k)h}.
$$

## Summing the variance and taking the limits

Sum over the two observation times, with weight $h/n$ in the
normalized position variance. The last bound contributes at most
$C(h/n)(\sum_{i\ge0}e^{-cih})^2\le C/(nh)$. In the stationary variance,
replacing the finite triangular covariance weights with the infinite
Green--Kubo sum costs at most $2(h/n)\sum_{k\ge1} k|C_{H,h}(k)|$, also
$O((nh)^{-1})$. The empty-start velocities are centered by reflection
symmetry, so this is also a variance bound.

When $nh\to\infty$, combine it with the stationary diffusion bridge.
For $nh\to t$ finite and positive, rescale positions by $\varepsilon$
first to fix the unscaled noise at one and use the
[empty-start critical time-window limit](critical_memory_cutoff_2026-12-07.md)
at $N=\lfloor h^{-1}\rfloor$ and width $h^{-1}$. It gives the path
limit of $h\sum_{j=1}^n u_j$ from zero. The uniform fourth moments and
Jensen give uniform integrability of its square on bounded windows.
Dividing the limiting second moment by $t$ gives the other stated
regime. Horizon growth requires no additional relationship with $h$.
