# Independent check: canonical stress noise and the null limit of the flat helical quotient

**Scope.** A free real massless minimally coupled scalar with twist \(\alpha=0,\tfrac12\), in the pullback of the usual cylinder ground state on each fixed spacelike quotient. Separate scalar species are independent; stress is the canonical \(T_{\hat0\hat0}=\tfrac12\sum_{\mu=0}^{3}(\partial_\mu\phi)^2\) in the stationary lab's inertial Cartesian frame. Units \(c=\hbar=1\). Phillips–Hu studied related cylinder Casimir fluctuations with different smearing/point-separation observables [PRD 62, 084017](https://arxiv.org/abs/gr-qc/0005133); the following check keeps the **unsmeared local Wick stress** and only then smears it on the lab time axis. The variances below are state covariance (centering by a \(c\)-number does not change them), not a new subtraction prescription.

## Mode pushforward and exact Gaussian formula

Let the generator be \((\Delta,L,0,0)\), \(0\le v=\Delta/L<1\). The compact rest frame has \(t'=\gamma(t-vx),x'=\gamma(x-vt)\), circle length \(\ell=L/\gamma\), and momenta \(q_n=2\pi(n+\alpha)/\ell\). Along the lab line \(x=y=z=0,t=\tau\) a positive-frequency mode with \(\omega=\sqrt{q_n^2+k_\perp^2}\) has

\[
\Omega=\gamma(\omega+vq_n),\quad p_n=\gamma(q_n+v\omega)=v\Omega+\frac{2\pi(n+\alpha)}{L},\qquad k_\perp^2=\Omega^2-p_n^2 .
\]

The transverse mode measure \(\ell^{-1}d^2k_\perp/[(2\pi)^2 2\omega]\) becomes \(d\Omega/(4\pi L)\) after angular averaging. The threshold is \(\gamma(|q_n|+vq_n)=2\pi |n+\alpha|/(L-\Delta)\) for \(q_n\ge0\), or \(2\pi |n+\alpha|/(L+\Delta)\) for \(q_n<0\). Angular averaging of the gradient amplitudes \((-\Omega,p_n,k_y,k_z)\) and their second-point conjugates gives \(W_{\mu\nu}(\tau)=\int_0^\infty A_{\mu\nu}(\Omega)e^{-i\Omega(\tau-i0)}d\Omega\), with

\[
A(\Omega)=\frac1{4\pi L}\sum_{\Omega\ge\Omega_n}
\left[
\begin{pmatrix}\Omega^2&-\Omega p_n\\-\Omega p_n&p_n^2\end{pmatrix}
\oplus \frac{\Omega^2-p_n^2}{2}I_2
\right].
\]

For \(g_\sigma=(2\pi \sigma^2)^{-1/2}e^{-\tau^2/(2\sigma^2)}\), define \(O=\int g_\sigma\, T_{\hat0\hat0}\,d\tau\); then

\[
V_\alpha:=\operatorname{Var}(O)
=\frac12\int_0^\infty\!\!\int_0^\infty
e^{-\sigma^2(\Omega+\Omega')^2}\operatorname{tr}[A(\Omega)A(\Omega')]\,d\Omega\,d\Omega'.
\]

The factor \(1/2\) is the canonical \(1/4\) times two connected Wick pairings, and the **sum** of positive frequencies is essential. \(A\) is real symmetric positive semidefinite and its products have nonnegative trace. A Gaussian has tails on both sides; this is a variance diagnostic, not a causal finite-support bit-detection protocol.

**Flat control.** Replace the compact sum by its continuum measure in \(p\in[-\Omega,\Omega]\). This gives \(A_M(\Omega)=\Omega^3/(4\pi^2)\operatorname{diag}(1,\tfrac13,\tfrac13,\tfrac13)\). The resulting unaveraged covariance \(3/[2\pi^4(\tau-i0)^8]\) matches [Ford–Roman, App. C](https://arxiv.org/pdf/gr-qc/0506026v3). Using \(s=\Omega+\Omega'\), \(\xi=\Omega/s\), the angular integral is \(B(4,4)=1/140\) and \(\int s^7 e^{-\sigma^2s^2}\,ds=3/\sigma^8\), so
\[
V_M=\frac1{1120\pi^4\sigma^8}.
\]
The periodic \(q=0\) term alone gives the lower bound \(V_0\ge (1.5+v^2+1.5v^4)/(960\pi^2 L^2\sigma^6)\) (\(\xi\) integral \(B(3,3)=1/30\)); all mixed contributions with other modes are nonnegative.

**Mean and noise are different.** The usual image sum for a real scalar gives rest \(\rho_\alpha=-\sum_{k\ge1}\cos(2\pi k\alpha)/(\pi^2\ell^4k^4)\); \(\rho_{1/2}=-(7/8)\rho_0\). The full rest-frame tensor is a common multiple of \(\operatorname{diag}(1,3,-1,-1)\); the constant expectation of the improvement term vanishes here. Thus 7 periodic and 8 antiperiodic species cancel the mean tensor, including in the boosted frame. Their variance is \(V_{\rm mix}=7V_0+8V_{1/2}>0\), with Minkowski reference \(15V_M\). Subtracting this *variance* for comparison changes neither its positivity nor the state. \(V_{\rm mix}-15V_M\) may have either sign.

## Two inequivalent detector limits

At fixed \(L,\sigma>0\), \(v\uparrow1\) removes all positive \(q\) branches of nonzero \(n+\alpha\), preserving thresholds \(\pi|n+\alpha|/L\) on the negative branch and the periodic zero mode. To exchange limit and integration, admitted mode count is at most \(2+L\Omega/\pi\), and each mode matrix has Frobenius norm \(\le2\Omega^2\). This gives a Gaussian-integrable uniform polynomial bound. The limit at the chosen lab clock is finite and strictly positive, **not necessarily equal to Minkowski**. By contrast, observers at rest in the shrinking circle frame are a different family of clocks. For them \(v_{\rm obs}=0,L_{\rm obs}=\ell\), and at fixed proper \(\sigma\) the periodic zero mode dominates with an exponentially suppressed remainder; their mixture variance is asymptotic to \(7/(640\pi^2\ell^2\sigma^6)\).

If the lab sampler instead tracks the optical gap, \(\sigma=c(L-\Delta)=c\delta\) for fixed \(c>0\), put \(w=\sigma\Omega,\ h=2\pi\sigma/L\). The rescaled matrix is \(h/(8\pi^2)\) times the shifted-lattice sum of the same matrix polynomial in \(p\) at \(p=vw+h(n+\alpha)\in[-w,w]\). This Riemann sum tends to \(A_M(w)\), with uniform integrable Gaussian bound as above. Thus \(V_{\rm mix}/(15V_M)\to1\): the leading \(\sigma^{-8}\) growth is also in Minkowski at that resolution and must not be called topology-induced amplification.

The signed first-order excess can also be checked. Euler–Maclaurin for a shifted lattice gives a right-endpoint coefficient \(F_\alpha(u)=\tfrac12-\{u-\alpha\}\) at \(u=w/(2\pi c)\), times the endpoint matrix at \(p=+w\). The left endpoint has a zero-mean sawtooth at frequency \((1+v)/h\); smearing against the smooth integrated Gaussian kernel makes that contribution \(O(h^2)\), by integrating the bounded periodic primitive once. Errors from the matrix polynomial quadrature and the quadratic correction to the Wick product are also \(O(h^2)\) after smearing. The contraction with \(A_M(w')\) of the right endpoint matrix is \(w^2w'^3/(3\pi^2)\), giving
\[
\frac{V_{\rm mix}}{15V_M}=1+\frac{\delta}{L}C(c)+O((\delta/L)^2),\qquad
C(c)=\frac{280\pi c}{3}\frac{7I_0(c)+8I_{1/2}(c)}{15},
\quad I_\alpha=\int_0^\infty\!\!\int_0^\infty w^2 w'^3 e^{-(w+w')^2}F_\alpha(w/(2\pi c))\,dw'\,dw .
\]

The raw difference can grow as the clock window shrinks, but its ratio to the ordinary UV noise goes to zero and its sign depends on the window. Independent checks (actual Python/NumPy segmented quadrature, \(L=1\), Exit 0):

| \(c\) | \(C(c)\), endpoint integral | \((V_{\rm mix}/15V_M-1)/\delta\), \(\delta=.005\) |
|---:|---:|---:|
| .25 | -.019585980968 | -.019661900502 |
| .50 | +.027979208565 | +.030753894570 |
| 1.00 | +.894807545445 | +.911443393628 |

For the endpoint integral I split at each sawtooth jump to cutoff 10 with 64 Gauss nodes per interval; the inner integral \(J(w)=\tfrac12(1+w^2)e^{-w^2}-(\tfrac32 w+w^3)\tfrac{\sqrt\pi}{2}\operatorname{erfc}(w)\) was analytic. Independently the full double integral was split at all positive- and negative-branch thresholds; I summed admissible \(p_n,p_n^2\) by arithmetic-progression moments and integrated along each Cartesian pair of open frequency cells. Increasing 5→7 nodes per cell and cutoff 7→8 changed each ratio in the last column by less than \(6\times10^{-16}\) in double precision (not a formal roundoff certificate). At fixed \(\sigma/L=.25\) the ratio is 2.155234297922 at \(v=.99\), 2.185205273207 at \(v=.999\), and 2.188571657338 for the limiting spectrum; at \(\sigma/L=1\) those ratios are 21.074144071228, 21.456143522693, 21.499123290819. The limiting spectra here are numerical controls, not a state definition on the null quotient.

## Finite single smear does not imply a Hadamard endpoint

There is an analytic local-state obstruction in the very same lab normalization. Write \(z=\tau-i\epsilon\), \(\epsilon>0\). Integrating the scalar (no gradients) spectral density and then taking the limit at fixed \(z\) yields
\[
W^+_{\rm p,\lim}(z)=\frac1{4\pi i L z(1-e^{-i\pi z/L})}
=-\frac1{4\pi^2z^2}+\frac1{8\pi i L z}+O(1).
\]
At finite \(v<1\) the two geometric sums with frequencies \(2\pi/(L+\Delta)\) and \(2\pi/(L-\Delta)\), minus one for the shared zero mode, have constants \(1/2+1/2-1=0\) in their local expansion. The order of the near-null and coincidence limits matters. A locally Hadamard two-point function on a flat convex patch must differ from the local Minkowski expression by a smooth biscalar; pulldown to this inertial lab line preserves smoothness. The periodic limit has an additional \(1/z\) singularity, independent of the mean of the *different* fields.

Even the antiperiodic sector fails this smooth-difference check for a differentiated pullback. The scalar pullback has factor \(e^{-i\pi z/(2L)}\) times \(W^+_{\rm p,\lim}\), canceling the scalar-line \(1/z\) term. But in its limiting \(k\)-th surviving mode let \(a_k=(k+\tfrac12)\pi/L\), \(k\ge0\). Then \(p_x=\Omega-2a_k\), so \(A_{yy}\)'s numerator on \(\Omega\ge a_k\) is \(2a_k(\Omega-a_k)\). With \(S=\sum_{k\ge0}e^{-ia_kz}=1/[2i\sin(\pi z/(2L))]\),
\[
W^+_{yy,\rm a,\lim}(z)=\frac{i S'(z)}{2\pi L (i z)^2}
=\frac{1}{2\pi^2 z^4}-\frac{1}{48L^2 z^2}+O(1).
\]
The first term is the local Minkowski derivative covariance and the \(1/z^2\) term is not smooth. For \(L=1\), direct complex evaluation at \(z=-.001i\) gave \(z(W_{\rm p,\lim}-W_M)=-.03980956910i\) vs the limiting coefficient \(-i/(8\pi)\), and \(z^2(W_{yy,\rm a,\lim}-W_{yy,M})=-.02083331534\) vs \(-1/48\) (refined offset check, Exit 0). These singularities are boundary values with the same lower-half-plane prescription as the spectrum. This tests continuity of the chosen **family of vacuum two-point data and derivatives in the identified lab patch**; it is neither an exclusion of every possible state on a different completion nor an application of a theorem about a dynamically formed Cauchy horizon.

**Physical decision:** no retarded past signal is obtained at any \(\delta>0\); the first winding return is still in the future. Cancellation of mean stress is not a construction of the topology and the stationary vacuum family does not provide regular endpoint data through the null member. A lab-time projection of matter covariance does not determine gravitational noise, displacement of null geodesics, or an operational instability threshold. Apply the full spacetime noise kernel with a specified retarded, gauge-controlled gravitational response, initial state, dissipation, and finite source/detector before inferring metric fluctuations [Hu–Roura–Verdaguer](https://arxiv.org/abs/gr-qc/0508010).
