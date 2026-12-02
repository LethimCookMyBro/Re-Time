# Physical time-split subtraction at a reflection center

**Scope.** A real massless conformally coupled scalar, in four dimensions, on the smooth static reflection-symmetric metric $N(y)^2 d\tau^2+dy^2+R(y)^2d\Omega^2$. The time coordinate is rescaled **once**, so $N(0)=1$; lengths are measured in units of the throat radius $R(0)=1$. $s$ is Euclidean *proper* time separation on the throat. This computes what to subtract, not the state-dependent stress. The radial and one angular null contraction, together with the anomaly, give all three center components; they do not give a radial profile.

## Prescription and coefficients

Use the Euclidean two-point Green function (not the doubled symmetrized two-point function),
\[
 H=(U/\sigma+V\log(\sigma/\ell_H^2))/(8\pi^2),\qquad U=\Delta^{1/2}.
\]
There is no smooth $W$ in $H$. Use the conserving Hadamard prescription with no additional finite curvature tensors at the declared scale, e.g. $\ell_H=a$. Its trace is $(K-\mathrm{Ric}^2+\Box S)/(2880\pi^2)$, with $S$ the scalar curvature. The correction enforcing conservation is proportional to the metric and drops out of either null contraction. This is a specified finite convention: matching the trace or the BR null alone does **not** calibrate a possible traceless finite Weyl-squared coupling. See [Décanini & Folacci, Eqs. (60), (77), (108)–(111), (136)–(143)](https://arxiv.org/pdf/gr-qc/0512118).

Write $n=N''/N, r=R''/R, b=N''''/N, c=R''''/R$ at zero, and $k=1$ for the unit two-sphere. On the temporal geodesic $\sigma=s^2/2$ exactly. For $i=r,A$,
\[
 8\pi^2 D_iH=16/s^4+B_i\log(s^2/(2\ell_H^2))+C_i+O(s^2\log|s|).
\]
The $s^{-2}$ coefficient vanishes in **both**, not just in the reference. The coefficients are
\[
\begin{aligned}
180 B_r&=-n^2+r^2+b-c, &180 C_r&=2n^2-6nr+r^2+b-2c+k^2,\\
360 B_A&=-5n^2+4nr+r^2+3b-3c+2k^2,&
180 C_A&=(n-r)^2+2b-2c+k^2 .
\end{aligned}
\]
Changing $\ell_H\$ to $\lambda\ell_H$ while holding the other finite couplings fixed adds $2 B_i\log\lambda/(8\pi^2)$ to the reported *renormalized* null. For a shot-minus-BR bare calculation subtract $B_i\log(s^2/(2\ell_H^2))+C_i-1/45$ before dividing by $8\pi^2$, if the bare result is also expressed with $8\pi^2$ absorbed.

## Why transverse derivatives survive a temporal split

Start before coincidence with $p=y',\ d=y-y',\ z=$ angular distance on the unit sphere. The tangent frames at the two points are related by trivial parallel transport along the center geodesic. Time differentiation after continuation, mixed endpoint derivatives, the same-point improvement term and the curvature term give exactly at the split
\[
 D_r=\partial_s^2-\partial_d^2+\tfrac23\partial_d\partial_p-r/3,\qquad
 D_A=\partial_s^2-\partial_z^2+(k-r+n)/6 .
\]
In particular $\partial_d\partial_p$ cannot be recovered from the on-axis time correlator. For $P=\Box-S/6$ the transport equations used are
\[
 (\nabla\sigma)^2=2\sigma,\quad
 (2\nabla\sigma\cdot\nabla+\Box\sigma-4)U=0,\quad
 (2\nabla\sigma\cdot\nabla+\Box\sigma-2)V_0=-PU,\quad
 [V_1]=-[PV_0]/4 .
\]
Here $U(x,x)=1$ and $V=V_0+V_1\sigma+\cdots$. Expand in total coordinate degree at both endpoints to degrees 6, 4 and 2, respectively, then differentiate and set $p=d=z=0$. The leading transport derivative counts the separation coordinates $(s,d,z)$, **not** $p$. Angular differentiation retains the two-sphere radial Laplacian $\partial_z^2+\cot z\,\partial_z$. [Ottewill & Wardell](https://arxiv.org/abs/0906.0005) derive the covariant transport framework; [hadamard_jets.py](hadamard_jets.py) performs the center expansion in rational multivariate polynomials, with no fitted divergent or finite terms.

## Independent controls

* Generic jets: the two log coefficients agree exactly with separate contractions of the published covariant $V_{0;ab}$, DF Eq. (108c). The coincidence $V_1$ agrees identically with DF Eq. (109), including the scalar Laplacian. Locally flat Cartesian product gives only the universal $16/s^4$.
* **BR, invariant global vacuum:** $N=\cosh y, R=1$. Its exact $8\pi^2G=(\cosh\lambda-\cos z)^{-1}$, $\cosh\lambda=\cosh y\cosh y'\cosh s-\sinh y\sinh y'$. Both bare nulls after differentiation are $4(\cosh s+2)/(3(\cosh s-1)^2)=16/s^4+1/45+O(s^2)$. The counterterms give the same finite constant, hence both renormalized nulls vanish. [Ottewill & Taylor, Eqs. (3.33), (3.41), (4.30)](https://arxiv.org/pdf/1209.6080). The BR mixed stress is a multiple of the identity; it is not the zero tensor.
* **Einstein static universe:** at an equator $N=1, R=\cos y$. The vacuum Green kernel is $8\pi^2G=(\cosh s-\cos\chi)^{-1}$, where $\chi$ is the unit $S^3$ distance (equivalently sum its harmonic modes). The bare result at the equator is the same as for BR, but the local finite counterterm is **zero**. Both renormalized nulls are $1/(360\pi^2)$, consistent with $\rho=1/(480\pi^2), p=\rho/3$ in [Ford's independent calculation](https://doi.org/10.1103/PhysRevD.11.3370). Blind reference subtraction would fail this control.

Reproduce from the project root: `uv run --offline --no-project --with sympy==1.13.3 python -B research-mission/throat-source-verification/hadamard_jets.py`. The script checks both exact series and both generic curvature identities; no solver or geometry file is changed.

## What to subtract on the saved shot

Use row 4 (zero-based) of [shoot-results.json](../optical-rn-gate-verification/shoot-results.json), $\epsilon=\pi/1000,\ r=\eta=1/32768$. From [the shooting equations](../optical-rn-gate-verification/trace_shoot.py), with $\kappa=\delta=\epsilon/(360\pi)$ and $b_{\rm tail}=\epsilon/(30\pi)$,
\[
\begin{aligned}
 P_0&=4-8r+18r^2,& n&=1-2r+\kappa P_0/2,\\
 c&=r(1-10r+3\delta-6b_{\rm tail}+d),&
 b&=n^2-2c-4nr-2r-S''/2 .
\end{aligned}
\]
The first fourth derivative follows by differentiating $R'^2=F(R)$, the second from differentiating the geometric scalar curvature. $S''=-\kappa r P_p$, with $P_p$ the throat derivative of the **physical**, not areal-radius-rescaled, reduced curvature source in the shooting code. This gives $n=0.9999445200602, c=0.00003050183021, b=0.9996449391467, S''=3.39015817\times10^{-9}$.

| Null | $B_i$ | $C_i-1/45$ |
|---|---:|---:|
| Radial | $-1.5255830593\times10^{-6}$ | $-4.5615138634\times10^{-6}$ |
| Angular | $-1.3328876990\times10^{-6}$ | $-5.2395167064\times10^{-6}$ |

**Positive-split order of limits matters.** A sharp frequency/angular cutoff difference at zero splitting is not this finite part. Require a converged split correlator and the same physical split in both geometries, or an analytic regulator conversion that includes its finite constant. Only after this subtraction and a controlled coincidence limit does the BR comparison give an absolute value in this scheme.

## Fixed coupling, a family rather than one shot

Keep $\epsilon=\pi/1000$, $0<\eta\le1/32768$, $|d|\le1/250$ and the same polynomial $F$; any mass-matched shoot remaining in this box is included. Two family-level statements are available **without** inferring a stress from the trace:

1. **The uncorrected family is not an exact solution of the full trace equation, even at the center.** Write the already-solved reduced trace as $S=-\kappa P$. The exact center residual evaluated on that fixed geometry is $E=\kappa^2[2(3\eta-1)P_0+\eta P_p-\kappa P_0^2/2]$. All three products in $P_p=(8-28\eta)(-2n)+(8-36\eta)(-1+11\eta-3\delta+6b_{\rm tail}-d)+(8-8\eta)(-2-2\eta)$ are negative throughout the box. Therefore $E\le-2\kappa^2(1-3/32768)(4-8/32768)=-6.1718976401\times10^{-11}$, and its limit at zero is $-8\kappa^2(1+\kappa)$. This is an exact rejection of these **unmodified** metrics at fixed coupling in the stated trace scheme. Its order is precisely the order omitted in the shot; it is not a rejection of an iterated family at one-loop accuracy.

2. **Every regular member with $\eta>0$ is spectrally nonnegative for the test scalar; there is no globally bounded zero-energy resonance.** The old $V_0\ge0$ proof no longer applies: $V_0(0)/N_0^2=\eta-\kappa P_0/6$ changes sign at $\eta\simeq1.851845\times10^{-6}$. Instead, take the positive comparison function $u_*=R/\sqrt N$ and $A_0=-\partial_X^2+V_0$, $dX=dy/N$. Direct differentiation, *without dropping $S$*, gives
\[
 \frac{A_0u_*}{N^2w^4u_*}=\frac L2-\frac{H^2}4+\frac{\kappa B}{12},\quad
 w=1/R,\quad L=(1-F+w F_w)/w^2,\quad H=R^2N_y/N.
\]
For example, before using the trace equation the quotient $A_0u_*/(N^2u_*)$ is $N''/(2N)-(N'/N)^2/4+(N'/N)R'/R+S/6$. Eliminating $N''$ by the **geometric** scalar identity gives the displayed formula. Here $B=16(Y+Z+W/4)^2+2(Y-Z)^2+3W^2\ge0$ in the reduced trace variables. The Bernstein coefficients of $F,F_w,L$ at the four parameter corners enclose every intermediate polynomial on $0\le w\le1$. They imply $0\le F\le1$, $-2\le F_w\le0$, $718511/720000\le L\le61570643/61440000$. The reduced Riccati vector field points inward at $H=0$ and $H=11/10$ on the positive half. Reflection gives $|H|\le11/10$. The open-end factor $F/u^2$ is positive by $1-|d|-6b_{\rm tail}>0$ for $u=1-w>0$.

For any compactly supported $\psi$ the ground-state identity for the radial quadratic form is
\[
 Q_0[\psi]=\int u_*^2|(\psi/u_*)'|^2\,dX+
 \int (A_0u_*/u_*)|\psi|^2\,dX
 \ \ge\frac{282911}{1440000}\int N^2 w^4|\psi|^2\,dX .
\]
All higher angular momenta add a nonnegative term. If a bounded solution at zero existed, multiply it by a cutoff equal to one on $[-T,T]$, supported on $[-2T,2T]$, with slope $O(1/T)$. The equation gives $Q[\chi\psi]=\int|\chi'|^2|\psi|^2dX=O(1/T)$. The positive local weighted term contradicts this for any nonzero $\psi$. The bound is **weighted**; asymptotic flatness still permits continuum spectrum down to zero, and it does not control the quantum stress or metric perturbations.

The exact-rational [family_gate.py](family_gate.py) reuses the existing Bernstein verifier; run it in the same environment as the Hadamard checker. The inequalities hold for any regular shoot in the box, not a proof of a mass root at every $\eta$.

### Why the observed radial null does not prove a family no-go

On fixed center proper-distance intervals, $R\to1$ and $N/N_0\to\cosh(\sqrt{n_*}y)$ with $n_*=1+2\kappa$. The limiting product has an $AdS_2$ radius **different** from the sphere radius at fixed $\epsilon$; it is not unit BR. A vacuum preserving the product isometries has exactly zero radial null for any ratio, since the stress on its two-dimensional factor is proportional to that factor's metric. This conclusion requires the limiting **state**, not just convergence of local curvature. For that product, $B_r=0,\ C_r=(3n_*^2+1)/180$; the raw finite subtraction is not generically the unit-BR value. The necessary target $8\pi\epsilon(\rho+p_r)=-2\eta$ vanishes too. A slope bound (or sign control), not a zero intercept, is required.

In the reference product optical coordinate the separated operator is $-\partial_X^2+[\ell(\ell+1)+(1-n_*)/3]\sec^2(\sqrt{n_*}X)$. Its near-end indicial powers are $1/2\pm\nu_\ell$, $\nu_\ell^2=1/4+[\ell(\ell+1)+(1-n_*)/3]/n_*$. The s wave is slightly **above the BF lower mass bound** and admits two local powers; replacing the asymptotically flat outer region by a preferred global-AdS boundary condition is not automatic. The whole-line zero-resonance exclusion at each finite $\eta$ does not bound how matching coefficients vary as the limit degenerates.

**Which limiting state?** There is a stronger conclusion from the *uniform coefficient* in the weighted estimate. With $x=N_0X$ and the center clock, its right-hand side becomes $c_*\int W_\eta|u|^2dx$, $W_\eta=(N/N_0)^2w^4$, $c_*=282911/1440000$. Fix any compact subinterval $I$ of the limiting optical interval and any forcing $f$ supported there. $W_\eta$ is bounded below on $I$ uniformly at small $\eta$. For the decaying two-ended resolvent $u=(A_{\ell,\eta}+q^2)^{-1}f$, $q>0$, the quadratic form is bounded above by $|\langle f,u\rangle|$, hence by $\|f\|_2(Q/(c_*\inf_I W_\eta))^{1/2}$. In particular its weighted norm is bounded independently of $\ell,q,\eta$. In this equation $A_{\ell,\eta}$ is the operator in the **rescaled** $x$ coordinate. The same bound holds for any compact observation interval in the central region.

For each fixed mode the ODE coefficients converge on compact interior intervals: use $R''=F_R/2$ and the lapse equation in proper distance with center values $R=N/N_0=1$, first derivatives zero. Smooth ODE dependence gives convergence of all derivatives; any bounded subsequential $d$ has the same product limit. Interior ODE regularity and a diagonal subsequence yield a limiting solution. The weighted bound and Fatou then require $\int \sec^2(\sqrt{n_*}x)|u_*|^2dx<\infty$ all the way to both ends. Near an end at distance $z$, the slow branch gives $z^{-1-2\nu_\ell}$ in that integral and is excluded. The fast (Friedrichs) product resolvent is unique; no subsequence can select a different boundary condition. This excludes a noninvariant Robin **limit**, not a large first correction to it.

For the decaying Euclidean ground-state Green kernel and a fixed local subtraction prescription one also obtains a qualitative **zero radial-null intercept**. The above uniform local bilinear resolvent bound is an $L^2$ bound on test pairs. Fourier transformation in the rescaled time and spherical harmonic decomposition, followed by dominated convergence/Plancherel, gives distributional convergence on the interior of the full kernels ($1/(RR')$ converting radial kernels back to Green functions is smooth there). To evaluate a local stress, use a symmetric local Hadamard parametrix to sufficiently high order in a common convex neighborhood, not just the displayed truncated jet. Its coefficients converge with the metrics. After the two diagonal delta distributions cancel, the doubled operator $P_x+P_{x'}$ acting on the remainder has residuals bounded in any prescribed finite smoothness order by taking sufficiently many Hadamard coefficients. This operator is uniformly elliptic on the compact doubled neighborhood. Interior elliptic estimates, distributional convergence, and compact Sobolev embedding therefore give local $C^2$ convergence of the subtracted kernels on a smaller neighborhood. This identifies the limiting center stress with that of the invariant fast product state. It is a local convergence argument, **not** an estimate for $(\rho+p_r)/\eta$ and not a numerical error bound. For background on symmetric Riemannian parametrices, see [Hack & Moretti](https://arxiv.org/abs/1202.5107); for the interior estimates, see [TIFR, Lectures on Elliptic Partial Differential Equations, lectures VII–VIII](https://mathweb.tifr.res.in/Documents/Publications/Lectures/tifr10.pdf).

For an estimate of scaling only, suppose $d(\eta)\to d_*$, set $C=1+3\delta-6b_{\rm tail}+d_*>0$. In the overlap $R-1\ll1$, the leading areal expansion solves $R-1\simeq(\eta/C)(\cosh(\sqrt C\,y)-1)$. An outer cap at fixed small $R-1$ is thus at unperturbed product boundary distance of order $\eta^{\sqrt{n_*/C}}$. A generic **bounded, nonresonant** Robin slope there gives a homogeneous slow-to-fast coefficient of order $\eta^{2\nu_0\sqrt{n_*/C}}$; this estimates neither the inhomogeneous perturbation of the collar nor its contribution to stress. At $\eta=2^{-30},2^{-40}$, separate 1600-step mass fits gave $d=0.00016388346,0.00016388901$, respectively. Using the latter as a proxy, the exponent is about $1.000013$, far too close to one to identify a family slope from a few shots. A family obstruction would need a uniform estimate for the renormalized spectral response and the cap, especially the low-frequency s wave, with error smaller than the $\eta$-dependent target. None of the exact geometric or spectral inequalities above establishes it.
