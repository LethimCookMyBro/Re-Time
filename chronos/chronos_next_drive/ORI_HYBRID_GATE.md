# Ori hybrid: invariant junction and reference-core causality

[Source comparison](../../research-mission/ori-hybrid-junction-verification/PRIMARY_DISCOVERY.md) · [Numerical results](../../research-mission/ori-hybrid-junction-verification/results.json) · [Verification](../../research-mission/ori-hybrid-junction-verification/VERIFICATION.txt)

Scope: audit the literal Schemoul v1.0 parameters and the stated Ori handoff. This is initial-data and reference-geometry analysis, not a vacuum/dust evolution, an experiment, or a universal chronology-protection theorem.

## 1. The axial period is part of the data

[Schemoul v1.0, §§4–5 and Appendix A](https://labs.libertai.io/papers/hybrid-construction.pdf#page=5) gives \(z\sim z+L_z\), \(L_z=1\), with axial coefficient \(h_{zz}=L_*^2\) at the end of Stage 2, \(L_*=20\) m. [Ori 2007, Eqs. (6), (19)–(25)](https://arxiv.org/html/gr-qc/0701024v3#S5) uses \(2\pi\)-periodic \(\psi\) and physical axial radius \(L_0\). The circumference of the same marked axial cycle is \(\int_0^{L_z}L_*\,dz=L_zL_*\); \(\psi=2\pi z/L_z\) therefore gives \(L_0=L_zL_*/(2\pi)\). Writing \(L_0=20\) directly on the Ori side compares 20 m with 125.663706 m. This is not a coordinate error removable by renaming the same, once-traversed cycle. A covering or a change in identification would be different gluing data.

Normalizing the period first gives \(L_0=3.18309886184\) m. The colored bands in Fig. 2, scaled by the horizontal tick spacing, put RW at \(15.7\)–\(16.2\) m and the \(L\)-deformation at \(16.2\)–\(24.0\) m (see local figure log). Ori's displayed RW and deformation have \(F'=1\) in the corresponding proper-radius chart. If using those widths, \(s_3=F(15.7)+8.3\ \mathrm m>8.3\ \mathrm m\) for any positive handoff \(F(15.7)\), independently of the unspecified Stage 2 shape. The signed inner axial radius for the Euclidean torus is \(L_0-s_3<-5.11690113816\) m; the positive coefficient's square root must vanish somewhere before the end, rather than giving the required nondegenerate marked torus. If the drawing is schematic and not the intended widths, the check to reapply is \(F_*+w_{\rm RW}+w_L<L_0\). If 20 m was instead meant as a physical \(L_0\) with \(L_z=1\), use \(L_*=40\pi\) m in the original chart and reevaluate all gates; this is not the v1.0 literal dataset.

The retuned local Stage 1 arithmetic is independently recovered: \(F(2.7)=2.72846289737746\) m, \(F'(2.7)=0.792937224950647\), \(F(3.7)=3.52140012232811\) m. Those are local radii, not the first outer spherical areal radius. The council's separate Appendix A jet calculation matches the printed \(H_1-2|\mathcal M|\) at the stated 1 mm point; this is evidence for the retuned local collar, not for its global join.

## 2. Pure-trace contraction cannot be tapered enough in the same cosine band

Assume \(0<s_2<s_3<L_0\), a regular spatial metric \(h=ds^2+s^2d\varphi^2+L^2d\psi^2\), \(L=L_0+s q(s)\cos\varphi\), \(0\le q\le1\), \(q(s_2)=0,\ q(s_3)=1,\ q'(s_i)=0\), and \(K=-H(s)h\) with \(H>0\) and the ADM convention \(K=+\frac12\mathcal L_n h\). Suppose that \(H_3=H(s_3)\) is carried unchanged to the first flat round sphere of radius \(R_1>L_0+s_3\). No monotone \(H\) assumption is needed.

The warped-product identity gives \({}^{(3)}R=-2\Delta_{\mathbb R^2}L/L\), \(\Delta L=(s q''+3q')\cos\varphi\). The ADM constraints give \(16\pi \rho_n={}^{(3)}R+6H^2\), \(8\pi |j|=2|H'|\). Impose the necessary dust/current gate \(\rho_n\ge |j|\), retaining the momentum term even if \(H\) varies. At \(\varphi=\pi/2\), \(|H'|\le3H^2/2\); then at \(\varphi=0\),
\[
D:=s q''+3q'\ \le\ L(3H^2-2|H'|)\ \le\ B(3H^2-2|H'|),\qquad B=L_0+s_3 .
\]
The endpoint conditions give \(\int_{s_2}^{s_3}D\,ds=2\). Put \(w=s_3-s_2\), \(x=1/H\), \(X=\min x>0\), \(Y=x(s_3)\). The bound \(|x'|\le1.5\) also prevents reaching \(H=0\) over finite width from positive \(H\). Integration and total variation give
\[
2/B\le\int (3-2|x'|)/x^2\,ds
\le[3w-2\,{\rm TV}(x)]/X^2
\le 2(X-b_0)/X^2,\qquad b_0=Y-1.5w.
\]
If \(b_0>0\), the last expression is \(\le1/(2b_0)\) by \((X-2b_0)^2\ge0\). If \(b_0\le0\), the same bound on \(Y\) below follows immediately. Hence
\[
1/H_3\le B/4+1.5w < B < R_1 .
\]
Here \(w<s_3<B/2\). The future round-sphere expansions, normalized with \(n\pm e_R\), are \(\theta_\pm=-2H_3\pm2/R_1<0\). Thus simply tapering \(H(s)\) **in this band** does not prevent the first matching sphere from being future trapped when \(H_3\) is carried to it. This is not a proof of an event horizon for arbitrary outer extensions.

For constant \(H\), \(2\le3H^2w[L_0+(s_2+s_3)/2]<(9/8)H^2B^2\), so the homogeneous spherical collar has \(2M(R_1)/R_1=(HR_1)^2>16/9\). If the spherical exterior mass is nondecreasing, the ADM mass, in geometrized units, is \(>32/(27H)\). Inserting \(H=2.2\times10^{-12}\ {\rm m}^{-1}\) only as a constant-\(H\) example gives \(>7.25\times10^{38}\) kg; this is a **different outer collar** assumption, not a refutation of the preprint's local inner-layer mass scaling. With the further regular collapsing spherical LTB exterior and common-exterior setup of [the earlier LTB shield check](ORI_LTB_SHIELD.md), any radius \(R_1<R_*<2M(R_1)\) in the regular outer region has \(g^{-1}(dR,dR)<0\) with \(dR<0\) to the future. A ray leaving the core cannot cross it outward. This causal corollary depends on the stated exterior; shear in \(K\), an additional taper outside the band, and nonspherical or altered-matter exteriors are not tested here.

## 3. Sharp core-only domain-of-dependence check

In the vacuum reference written as [Ori 2005](https://arxiv.org/pdf/gr-qc/0503077), use
\[
 ds^2=d\rho^2+\rho^2d\varphi^2-2\,dT\,dz+(f-T)\,dz^2,\qquad
 f=(a/2)\rho^2\cos(2\varphi).
\]
The umbilical core cap is \(U:=T+\rho^2/4=-A\) with \(A=-\tau_0>0\), since \(T=\tau+f-e\rho^2\) on the preprint chart. Here \(g^{-1}(dU,dU)=U-f\), negative on the cap on \(0\le\rho\le b\) for \(A>a b^2/2\), \(a\ge0\). Choose \(\partial_T\) future. A past-directed curve can use \(u=-\Delta z\) when \(dz<0\); constant-\(z\) causal segments move down in \(T\) and cannot improve the optimum. From the axis \(T=-\epsilon\), for a fixed positive \(u\)-length \(\ell\) and edge \(\rho=b\), the best endpoint \(T\) is attained when the null bound is saturated and the path uses the meridian \(f=-a\rho^2/2\) with no angular motion. The ODE is \(T'-T/2=-(\rho'^2+f)/2\) there.

With \(y=e^{-u/4}\rho\), the minimum of the integral of \(e^{-u/2}(\rho'^2-a\rho^2/2)\) is the sum of the endpoint term \(y(\ell)^2/4\) and the minimum of \(\int(y'^2+\nu^2y^2)du\), \(\nu=\sqrt{1-8a}/4\), for \(0\le a<1/8\). At fixed endpoints the strictly convex quadratic is minimized by \(y=b e^{-\ell/4}\sinh(\nu u)/\sinh(\nu\ell)\) (the resulting \(\rho\) increases to \(b\)); use integration by parts with \(y''=\nu^2 y\). This gives the sharp edge value
\[
U_{\rm edge}^{\max}=-\epsilon e^{\ell/2}+b^2[1/8-(\nu/2)\coth(\nu\ell)] .
\]
At \(U=-A\) the gradient is timelike and is past-directed, so past-directed crossing can only be downward. An edge endpoint strictly above \(-A\) thus certifies that the relevant path reaches the side **without** hitting the core cap. A strict gap also allows a small timelike perturbation. For \(\epsilon<A\), edge access before reaching the cap is possible exactly when
\[
\epsilon<\epsilon_*=\max_{\ell>0}e^{-\ell/2}\big[c-d\coth(\nu\ell)\big],\quad c=A+b^2/8,\quad d=b^2\nu/2.
\]
The unique stationary root with \(v=\coth(\nu\ell)>1\) satisfies \(2d\nu v^2+dv-c-2d\nu=0\). At \(a=0\), \(\epsilon_*=(\sqrt{b^2+4A}-b)^2/4\). At the retuned reference values \(A=1\ {\rm m}^2,\ b=.5601\ {\rm m},\ a=.02\), the test finds \(U_{\rm edge}^{\max}(.01,1)>-.2\ {\rm m}^2>-A\). This is a core-only domain failure in the exact reference restricted to the patch, not loss of determinism from the **full** initial slice. Once continued through the side, the curve can meet the outer part of the full initial data. It means the reference core alone cannot determine the near-axis event via a direct Ori-2005 proof; it does not exclude CTCs in the true development. \(T,U,\epsilon\) have units of \({\rm m}^2\) in this chart, not seconds of the observer's proper time.

The three gates answer different questions: seam compatibility, an energy-condition/stability proxy (initial trapping) under a restrictive repair, and whether the reference vacuum core can be used without exterior data. A joined dust/vacuum development with a physical selection law and same-end controllable backward receipt was not computed.
