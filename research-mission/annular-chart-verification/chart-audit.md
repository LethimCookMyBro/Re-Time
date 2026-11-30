# Independent audit: a harmonic one-arm control for the new annular chart

## Exact incoming harmonic chart on a finite box

Use \(ds^2=-du\,dv+Wdu^2+dx^2+dy^2\) with \(W=\varepsilon P(x,y)f(u)\), and set \(F(s)=s+\lambda F_0(s)\), \(F_0'=f\), \(F_0=0\) for \(s\le0\). This note uses the half-normalization \(T=(F(u)+v)/2,\ Z=(v-F(u))/2\) for an exact single arm. Swapping \(u,v\) gives the opposite arm. For the two incoming pieces simultaneously use \(T=(F(u)+F(v))/2,\ Z=(F(v)-F(u))/2\): on each piece the inactive argument is unchanged. In old coordinates \(\det g=-1/4\), \(g^{uu}=0,\ g^{uv}=-2,\ g^{vv}=-4W\). Both old longitudinal *coordinate labels* are harmonic by the divergence formula, but in the active arm only \(du\) is a null covector in general. Hence \(\Box F(u)=F'\Box u+F''g^{uu}=0\) for constant \(\lambda\). The inactive \(F(v)=v\) is harmonic before overlap. In an exact one-arm evolution, leave \(v\) untransformed **everywhere**; applying \(F(v)\) also where \(0<v<1\) would generally give \(\Box F(v)=-4W\lambda f'(v)\).

With \(a=1+\lambda f(u)\), \(du=(dT-dZ)/a\) and \(dv=dT+dZ\) give the exact longitudinal blocks

\[
g_{\{T,Z\}}=\begin{pmatrix}-1/a+W/a^2&-W/a^2\\-W/a^2&1/a+W/a^2\end{pmatrix},
\qquad
g^{\{T,Z\}}=\begin{pmatrix}-(a+W)&-W\\-W&a-W\end{pmatrix}.
\]

A constant \(\lambda\ge\sup_{\rm box}[-\varepsilon P]_+\) gives \(g^{TT}\le-1\) throughout either exact arm wherever the half-normalized chart applies. Unlike the radial weight in [ANNULAR_LIMIT](../../chronos/chronos_next_drive/ANNULAR_LIMIT.md), a single such constant does not control all radii for the positive annular source's negative log tail. Two useful independent tests follow:

- With \(W=0\) and \(\lambda>0\), the metric is a nontrivial exact gauge wave in flat space. In particular, a code returning an unchanged Minkowski array in these coordinates would be wrong despite having zero curvature. Gauge-wave and shifted-gauge-wave convergence tests have precedent in [Babiuc, Szilágyi & Winicour, CQG 2006](https://doi.org/10.1088/0264-9381/23/16/S03).
- With the exact annular \(W\) and \(k^a=-g^{ab}\partial_bu\), \(k^T=k^Z=1\), \(k^\perp=0\), and \(\sqrt{-g}=1/a\). For \(T_{ab}=\rho k_a k_b\), the null-gradient condition implies affine geodesic transport: \(k^b\nabla_bk_a=\frac12\partial_a(k^2)=0\). Thus mass conservation becomes \(\partial_T D+\partial_Z D=0\) with \(D=\sqrt{-g}\rho k^T=\rho/a\). Independently test translation of \(D\) and nullness of the optical covector on the evolving metric. An exact prescribed stress is useful to isolate geometry but does not exercise conservative dust transport.

An independent Python/Numpy spot-check (RNG seed 9361, 1000 samples \(a\in[1,5]\), \(W\in[1-a,2]\)) compared the analytic inverse with NumPy's dense matrix inverse and each of the two analytic \(Z\)-null directions with the covariant quadratic form. Maximum inverse difference was \(2.665\times10^{-15}\); all checked null norms were below \(2\times10^{-14}\). This was a formula check, not a PDE-convergence run.

## Gauge source and smooth overlap handoff

In Lindblom's sign convention \(H_a=g_{ab}\Box_gX^b\), \(C_a=H_a+\Gamma_a\), \(\Gamma_a=g^{bc}\Gamma_{abc}\). Without constraint damping the reduced equations are

\[
R_{ab}-\nabla_{(a}C_{b)}=8\pi(T_{ab}-\tfrac12g_{ab}T), \quad
g^{cd}\partial_c\partial_dg_{ab}=2Q_{ab}-2(\partial_{(a}H_{b)}-\Gamma_{ab}{}^c H_c)-16\pi(T_{ab}-\tfrac12g_{ab}T).
\]

Here \(Q\) is the relevant quadratic first-derivative term of the Ricci identity in [Lindblom et al., Eqs. 4–7, 11–15](https://arxiv.org/pdf/gr-qc/0512093). Prescribe \(H_a(X)\) and its derivatives as a known spacetime function. The connection in \(\nabla_{(a}H_{b)}\) uses the current numerical metric; \(H,\partial H\) do not. Replacing \(H\) by \(-\Gamma[g,\partial g]\) at every stage merely makes the displayed \(C_a\) vanish and restores the metric second derivatives removed from the reduced principal part. An actual evolved gauge driver can maintain hyperbolicity by introducing an independent field, not this substitution. See [Lindblom et al., PRD 2008, Eqs. 1–4](https://doi.org/10.1103/PhysRevD.77.084001).

An explicit smooth extension for the radially varying \(\lambda\), if needed: in an exact active arm with opposite argument left alone,
\(\Box F_\lambda(u)=F_0(u)\Delta_\perp\lambda\). Then \(H^T=\frac12 F_0(u)\Delta_\perp\lambda,\ H^Z=-H^T,\ H^x=H^y=0\). Lower with the **reference** metric when prescribing \(H_a\). More generally define the equation's fixed \(H_a(X)\) as
\(H_a[g^{\rm ref}_+](X)+H_a[g^{\rm ref}_-](X)-H_a[g^{\rm ref}_0](X)\), where the three references are respectively each known exact one-arm metric and flat space, all pulled back by the same smooth two-argument \(X(u,v,x,y)\). In the incoming region the inactive metric equals the flat reference locally, so the formula recovers the exact incoming gauge there. It is smooth beyond overlap and uses neither candidate overlap stress nor candidate overlap curvature. This is only a choice of **coordinate source functions in one fixed chart**, not a superposition of physical metrics. With constant \(\lambda\), \(H_a=0\) already works on both incoming pieces and may be prescribed to remain zero; actual coordinates must then be determined by the evolution, not by stipulating the unsupported two-arm pullback.

A jump or derivative mismatch in the prescribed gauge against the exact one-arm benchmark can create a forcing error since \(\partial H\) enters the PDE. A globally smooth alternative agreed only at the initial slice is allowed, but the later exact-chart comparison is then unavailable unless solutions are mapped by physical observables. Check \(C_a\), its normal derivative on initial data, independent Einstein constraints, and both tidal channels over a finite interval. Taking the trace and divergence of the undamped reduced system above gives the continuum budget
\(\Box_g C_b+R_b{}^a C_a=-16\pi\nabla^aT_{ab}\).
An exact prescribed stress on its reference metric need not be conserved on the numerically perturbed metric. Track the right-hand side independently before attributing growth of \(C_a\) to the boundary or gauge; a discrete equality needs consistent derivative operators and is not implied by this continuum derivation.

## Boundaries and overlap caveat

Whenever a slice is physically spacelike, with \(N=(-g^{TT})^{-1/2}\), \(\beta^i=N^2g^{Ti}\), and \(\gamma^{ij}=g^{ij}+N^2g^{Ti}g^{Tj}\), every future-causal path obeys
\(\left|dx^i/dT\right|\le|\beta^i|+N\sqrt{\gamma^{ii}}\). For exact one arm the axial null speeds are \(1\) and \((W-a)/(W+a)\), and max absolute transverse component is \(1/\sqrt{a+W}\). In the constant-\(\lambda\) box above this yields exact causal enclosures \(c_{x,y}\le1,\ c_Z\le1+2\sup_{\rm box}[-W]_+\). Exact boundary data on the one-arm fixture can test the discretization under controlled inflow, but are not an exterior match. Repeat a common physical interior cone in a larger box or with independent characteristic boundary controls, since stencil dependence is not exactly the continuum domain of dependence. A real finite exterior needs compatible physical, gauge and constraint boundary data and treatment of corners; [Kreiss et al., CQG 2007](https://doi.org/10.1088/0264-9381/24/23/017) and [Babiuc et al., PRD 2007](https://doi.org/10.1103/PhysRevD.75.044002) provide harmonic Sommerfeld formulations, not a proof about the present frozen-box implementation.

Do not extrapolate the incoming bound with the additive two-\(W\) comparator. For \(W_u=\varepsilon P f(u), W_v=\varepsilon P f(v)\) and \(a=F'(u), b=F'(v)\), its longitudinal determinant is \(W_uW_v-\tfrac14\) and
\[
g^{TT}_{\rm add}=\frac{W_va^2+ab+W_ub^2}{4W_uW_v-1}.
\]
If \(4W_uW_v>1\), changing coordinates cannot fix its non-Lorentzian inertia. Even with determinant negative, a chart loss is possible: the algebraic test \(W_u=-.64,\ W_v=-.39,\ a=1.64,\ b=1.39\) has longitudinal eigenvalues approximately \((-1.0303882,+.0003882)\) but \(g^{TT}_{\rm add}=+3.68\). This illustrative counterexample is not an identified physical sample of the collision. The additive metric is generally not an Einstein–dust overlap solution.

**First falsifier:** evolve the exact constant-\(\lambda\) gauge-wave control and exact annular one arm on matched resolutions with analytic outer data. Require convergence of both metric and GH constraints; then try an independently transported one-arm matter variable and test exact profile translation. A failure here distinguishes implementation or boundary errors from collision physics. A pass is still only solver qualification—not traversal through the coupled overlap, a matched exterior, or a causal return.
