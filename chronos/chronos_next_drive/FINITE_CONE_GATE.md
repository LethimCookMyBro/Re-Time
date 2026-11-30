# Finite rotating sources: an elliptic causality gate in 3+1 GR

**ผลที่เปลี่ยนทิศทาง:** การทำกระบอก Class III ให้ยาวจำกัดโดยยังคงความคงตัว, circularity, สมมาตรตามแกน, แกนเรียบ และภายนอก asymptotically flat ไม่อาจรักษาเส้นทางย้อนกลับเดิมได้ ถ้าครบสมมติฐานด้านล่างและสสารผ่าน NEC. คราวนี้ยอมให้เมตริกขึ้นกับ \(z\) จริง ไม่ได้สืบทอดข้อสมมติฐานความยาวอนันต์ ผลเป็นข้อห้ามในคลาสนี้ ไม่ใช่ทฤษฎีห้ามการย้อนเวลาทั่วไป.

## 1. State the candidate class without assuming the conclusion

Assume a time-oriented four-dimensional solution of Einstein's equation, with commuting stationary and axial Killing fields \(K=\partial_t\) and \(m=\partial_\phi\); \(t\) is real and single-valued and \(\phi\) has period \(2\pi\). Circularity means that in the same Killing basis the metric on the off-axis orbit domain is
\[
 g=\gamma_{ij}(x)dx^i dx^j+B_{ab}(x)dy^a dy^b,\qquad y=(t,\phi).
\]
\(\gamma\) is positive definite, \(B\) Lorentzian and nondegenerate, \(V=\sqrt{-\det B}>0\), and \(L=B_{\phi\phi}\) is initially **unrestricted**. In particular \(K\) may be spacelike in an ergoregion. The boundary criterion for an off-axis point is an enclosing compact simply connected orbit domain with connected boundary and \(L>0\) on that boundary. Require \(C^2\) on compact subdomains (piecewise extension below).

For an isolated regular cylinder-like source in ordinary space, sufficient global hypotheses are a whole half-plane orbit domain with no internal singular/horizon/rod boundaries, a regular axis with timelike \(K\), and an asymptotically flat end in the same basis with \(L>0\) uniformly off the axis outside a compact set. Enclose any chosen point in a rectangle: three far edges in the latter region, and the remaining edge sufficiently close to the regular axis on its finite interval. This avoids degenerate coordinates at the axis and does not assume \(\nabla t\) timelike in the interior. In particular neither positive \(L\) nor a \(3+1\) spacelike \(t\)-slice formulation is allowed as an input to the interior test.

## 2. Cone-angle identity and maximum principle

Use fixed units for \(t\) and \(\phi\) when representing a null vector by its Euclidean angle. Lift both future null ray directions continuously over the simply connected domain. Write \(k=(\cos\theta,\sin\theta)\), \(\ell=(-\sin\theta,\cos\theta)\), \(W=B(k,\ell)\), and \(C=B(\ell,\ell)\). Since \(B(k,k)=0\), \(\det B=-W^2\) and \(W=\pm V\) labels the two branches. Let \(K_i=\partial_i B/2\), \(q_i=K_i(k,k)\), and \(D\) be the meridional covariant derivative. Differentiating the null relation gives \(q_i=-W\partial_i\theta\). The fibre connection preserves \(B\), so \(\partial_i k+B^{-1}K_i k=\alpha_i k\); contracting with \(\ell\) gives \(2\alpha_i=\partial_i\ln V+(C/W)\partial_i\theta\).

The orbit components of Ricci have the block form
\[
 R_{ab}=-V^{-1}D_i(VK^i_{ab})+2(K_i B^{-1}K^i)_{ab}.
\]
Here \(D_i\) in the first term acts on the base vector index. Product differentiation using the fibre connection gives \(R_{kk}=-V^{-1}D_i(Vq^i)+2\alpha_i q^i\), hence
\[
 R_{kk}=W(\Delta_\gamma\theta+D\ln V\cdot D\theta)-C|D\theta|_\gamma^2 .
\]
The \(|D\theta|^2\) term can be treated as a drift coefficient of the *given* solution:
\[
 {\cal L}_\pm=\Delta_\gamma+[D\ln V-(C/W)D\theta_\pm]\cdot D,\qquad
 {\cal L}_\pm\theta_\pm=R_{k_\pm k_\pm}/(\pm V).
\]
The identity is exact, not a weak-field approximation. Compare the matrix curvature reduction in [Harmark, Appendix D](https://doi.org/10.1103/PhysRevD.70.124002) and the different 2+1 chronology result in [Raeymaekers](https://doi.org/10.1007/JHEP11%282011%29024).

With \(L>0\) on the connected boundary, choose \(dt(k)>0\) there (orient \(t\) to agree with the asymptotic clock). The principal angles of slopes \((-B_{t\phi}\pm V)/L\) are in \((-\pi/2,\pi/2)\); they label \(W=\pm V\), respectively. A lift chosen at one boundary point matches the principal values over the connected boundary. Its two future rays remain ordered, \(0<\theta_+-\theta_-<\pi\), because the null lines are distinct and never parallel. By NEC, \(R_{kk}=8\pi G T_{kk}\ge 0\); therefore \(\theta_+\) is subharmonic with its drift, and \(\theta_-\) superharmonic. The elliptic maximum principle on the compact off-axis domain gives
\[
 -\tfrac\pi2<\min_{\partial D}\theta_-\le\theta_-<\theta_+
       \le\max_{\partial D}\theta_+<\tfrac\pi2 .
\]
There is no axial null direction in the interior, so \(L>0\) there. The inverse metric now obeys \(g^{-1}(dt,dt)=-L/V^2<0\). At the regular timelike axis the limit is \(1/B_{tt}<0\) since \(B_{t\phi}=O(r^2)\). Under the global enclosure hypotheses \(t\) is a temporal function: stable causality and **no earlier receipt on any same-clock future-directed path**. This is not a proof of global hyperbolicity or a dynamical formation result.

For continuous locally Lipschitz circular metrics with finitely many smooth invariant timelike Israel layers (bounded derivatives on the two sides in a common regular compact base chart), the junction gives \(8\pi G S_{kk}=W[\partial_n\theta]\) for the common outward normal \(n\); the induced metric, \(V\), and \(k\) are continuous. Thus distributional NEC gives a nonnegative normal-derivative jump for \(\theta_+\) and nonpositive for \(\theta_-\), exactly the weak sub/supersolution sign for the principal divergence term. The same weak maximum principle with bounded drift applies. This statement does not cover singular rods, degenerate blocks, non-Lipschitz junctions or a shell breaking circularity.

## 3. Independent checks and a direct finite-core falsifier

| Control | What it tests |
|---|---|
| Kerr exterior with \(g_{tt}>0\) | Both orbit Ricci null contractions are vacuum to numerical error; the ergoregion is not an exception to the identity and does not give \(L<0\). The full Kerr extension is not in the enclosure class. |
| Prior Class III annulus | At \(r/R=4\), \(L/R^2=-0.236215289\); the angle branch overshoots by \(0.0298262802\) rad. Vacuum Ricci is still zero. The infinite cylinder with the nonconical Rindler cap has no ordinary enclosing causal boundary as above. |
| Exact Bonnor cloud | Off-axis dust still has positive density where \(L<0\). This exact solution has the singular origin and fails the regular-axis enclosure hypotheses. [Bonnor (1977)](https://doi.org/10.1088/0305-4470/10/10/004) · [Astesiano et al., Eqs. 19–22](https://doi.org/10.1103/PhysRevD.109.124011) |
| Regularized Bonnor profile | Negative orbit-null Ricci is forced already at a simple explicit point; see below. Inferred stress is not a dust or material solution. |

In the ultrastationary subclass with unit norm of the stationary Killing field (not unit ADM lapse) use \(g=-(dt-Nd\phi)^2+r^2d\phi^2+e^\mu(dr^2+dz^2)\). For \(k_\pm=(1\pm N/r,\pm 1/r)\) the null energy normalization is \(-g(\partial_t,k_\pm)=1\). The orbit equations give
\[
 e^\mu R_{k_\pm k_\pm}=\frac{|\partial N|^2}{r^2}\mp\frac{\mathcal D N}{r},
 \qquad \mathcal D N=N_{rr}+N_{zz}-N_r/r.
\]
Both signs of NEC imply \(|\mathcal D N|\le|\partial N|^2/r\). Regarding \(\pm \partial N/r\) as drift fields gives one subsolution and one supersolution bound for \(N\). With regular \(N=O(r^2)\) on the axis, uniform \(N\to0\) at infinity and no inner boundary, the maximum principle then forces **\(N=0\)** in this narrower unit-Killing-norm subclass, even when there would have been no CTC. This does not exclude ordinary rotating stars whose stationary Killing norm is not constant.

As a concrete core check regularize Bonnor's \(N=m^2r^2/(r^2+z^2)^{3/2}\) by \(r^2+z^2\mapsto r^2+z^2+\varepsilon^2\) (the azimuthal sign is reflected relative to Astesiano et al.). Do not assign dust to the modified metric. At \(r=\sqrt2\,\varepsilon,\ z=0\) one has \(\partial N=0\) and
\[
  \mathcal D N=-\frac{15m^2\varepsilon^2 r^2}{(r^2+z^2+\varepsilon^2)^{7/2}},
  \quad
  e^\mu\min_\pm R_{k_\pm k_\pm}=-\frac{15\sqrt2\,m^2}{3^{7/2}\varepsilon^4}.
\]
The sign cannot be fixed by choosing a different positive meridional factor. For \(\varepsilon=.5m\), the base-scaled contraction is \(-7.257747386/m^2\) at a point with \(L/m^2=-.09259259\). At \(\varepsilon=m\), \(\max|N|/r=2m^2/(3\sqrt3\,\varepsilon^2)<1\) eliminates axial CTCs but the NEC violation remains. The replay checks the matrix Ricci contraction separately from the cone-angle derivatives and compares the exact dust and core contractions to the analytic values; it is not numerical evolution.

## 4. Asymptotic flatness by itself is not enough: a singular adverse control

An independent [Bonnor–Ward replay](../../research-mission/finite-cone-verification/iwp_singular_control.py) uses the unequal parameters of [Rosa–Letelier (2009)](https://doi.org/10.1007/s10714-008-0687-4), with their [earlier metric coefficients, Eqs. 3–5](https://doi.org/10.1016/j.physleta.2007.05.041). Here the convention is **+---**, \(ds^2=f(dt+\omega d\phi)^2-f^{-1}(d\rho^2+\rho^2d\phi^2+dz^2)\). The algebraic cancellation \(m_1\mu_2+m_2\mu_1=0\) removes the torsion line in that example, not the two point singularities. A fixed-\(\phi\) radial outward/inward pair between \(\rho=100\) and \(\rho=12\) at \(z=-.1\), plus ten timelike azimuthal turns, closes at the same station: \(\Delta\tau=-48.6640436534\) in their units. The calculated turn decreases \(t\) by \(32.4962869\); an elementary bound on the two positive radial times gives \(-61.5946131\le\Delta\tau\le-6.86723277<0\) without quadrature. The test route avoids the singular points, but the **whole** orbit domain fails the enclosure on a regular axis. It is an eternal, point-singular electrovac with ideal carriers; it does not supply finite matter or controllable earlier information. In particular, looking only for a torsion line is an insufficient source check.

## 5. A physical route to test rather than tapering the metric

Dropping circularity changes the sign test through actual curvature. Write the metric with horizontal base and invariant fibre one-forms \(dy^a+A^a_i dx^i\). With \(F^a=dA^a\), the fibre Ricci contraction is that of the circular calculation with the same \(\gamma,B\), plus
\[
 \Xi_k=\tfrac14 B(k,F_{ij})B(k,F^{ij})\ge0.
\]
The sign follows by raising only base indices in the positive \(\gamma\). The full-coordinate control \(g=-(dt+a x\,dy)^2+d\phi^2+dx^2+dy^2\), with \(k=\partial_t+\partial_\phi\), gives \(R_{kk}=a^2/2=0.06845\) at \(a=.37\) as predicted; this local control is not a proposed source or an asymptotically flat solution. In two base dimensions, \(Q_a=VB_{ab}(*_\gamma F^b)\) gives \(\Xi_k=(Q_a k^a)^2/(2V^2)\). The mixed Einstein equation is \(D_i(VB_{ab}F^{bij})=-16\pi G V T_a{}^j\) in this convention, so arbitrary \(F\) would not satisfy the model. Meridional momentum currents are physical sources of this term. In vacuum \(Q_a\) is constant; in an axis-connected regular external vacuum the circularity boundary data fix it to zero. [Gourgoulhon–Bonazzola](https://doi.org/10.1103/PhysRevD.48.2635) · [Birkl–Stergioulas–Müller](https://doi.org/10.1103/PhysRevD.84.023003).

For an azimuthal CTC the cone proof must fail in at least one branch, i.e. on an enclosing domain \(\Xi_k>8\pi G T_{kk}\) somewhere or another hypothesis must break. A useful *nonlocal* check is obtained with clearance \(u_+=\pi/2-\theta_+\), \(u_-=\theta_-+\pi/2\): \(-{\cal L}_\pm u_\pm=(8\pi G T_{kk}-\Xi_k)/V\). A positive Dirichlet Green function \(G_\pm^{D}\) and harmonic boundary clearance \(u_\pm^{H}\) give the necessary condition, at any proposed negative-clearance point \(x\),
\[
 \int_D G_\pm^{D}(x,y)\frac{[\Xi_k-8\pi G T_{kk}]_+(y)}{V(y)}\,d{\rm vol}_\gamma(y)
 \ \ge\ u_\pm^{H}(x)-u_\pm(x).
\]
The coefficients and normalization must come from the candidate itself; this is not an affine null energy integral or a quantum inequality. Reproducing the old Class III annulus at \(r=4R\) in the same Killing basis requires overcoming the boundary clearance **plus** \(0.02982628\) rad at that point. This number depends on fixed coordinate units, whereas the crossing and the bound compared in a common convention are geometric. The separate robustness check for preserving *that whole* earlier path: on each segment use the reference unit observer \(U\) from the original construction and \(P=g+2U^\flat\otimes U^\flat\). Requiring \(\|\delta g\|_{P}<\min[-g(v,v)/P(v,v)]=.0099500\) on the fixed ribbon keeps the stated radial and annular tangents and station timelike (and their future orientation by continuous deformation). At the ideal junction use both one-sided reference norms. This is a sufficient geometry check with fixed station/path identification, not a metric sourced by regular matter.

For an isentropic perfect-fluid trial the null source is \(T_{kk}=(\rho+p)(u_a k^a)^2\). Baryon conservation can be imposed by \(V n u^j=\epsilon^{ij}D_i\Psi\), and Euler plus stationarity make \(C_a=h_{\rm ent}u_a\), \(h_{\rm ent}=(\rho+p)/n\), constant along each connected streamline. The mixed equation becomes \(D_iQ_a=-16\pi G C_a D_i\Psi\) with that orientation; \(T_{kk}=(n/h_{\rm ent})(C_a k^a)^2\). Match \(Q_a\) to the regular exterior, not to arbitrary homogeneous data. The streamline functions need not be single-valued across disconnected cells or stagnation sets. Use these conservation laws to evaluate \(\Xi_k-8\pi G T_{kk}\) with a specified EOS and ordinary boundary. **Next test:** calibrate on a noncircular meridional-flow equilibrium with no chronology violation, then test the sign/budget in an orbit formalism that does not impose a spacelike \(t\)-slice or \(g_{\phi\phi}>0\) by construction. If the fluid's conserved currents cannot supply sufficient twist before the configuration loses equilibrium or the orbit block degenerates, reject that material branch. Even a positive twist surplus is not sufficient for a CTC, a finite formation, or a freely selectable earlier bit. A noncircular metric can also have paths not addressed by the axial test.

Technical checks came from three independent tracks (derivation/risk, primary sources, and an applied adverse control; no model diversity claim). The targeted search identified the 2+1 predecessor and matrix-Ricci reduction but does not establish novelty. A path that crosses a true event horizon relative to a station's own future infinity cannot return to that station if the station can later signal to that infinity; singular continuations and chronology formation cannot be replaced by such a path. See [primary-source matrix](../../research-mission/finite-cone-verification/PRIMARY_SOURCES.md); assessment of operational independent inputs remains separate.

[Code](finite_cone_gate.py) · [Data](finite_cone_gate_results.json) · [PDF archive](../../PAPER/finite-cone/MANIFEST.json) · [Verification](../../research-mission/finite-cone-verification/VERIFICATION.txt)
