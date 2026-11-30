# Smooth charged throat: an affine-null quantum-state gate

**Disposition: no smooth two-ended throat in the controlled standard Polyakov branch under the hypotheses below.** This is a necessary-condition argument, not an extrapolation of the RN–Vaidya shell or a test of arbitrary quantum matter. The earlier affine-clock and thin-seam Ward results do not themselves rule out metric backreaction, but backreaction with the *same* dilaton-independent CFT meets the bulk obstruction below.

## Model and double-null constraints

Take speed of light \(1\), keep \(G,\hbar\), and write \(ds_4^2=-C\,du\,dv+r^2d\Omega^2\), \(C=e^{2\rho}>0\), with \(r\) the areal radius. Let the quantum source be an ordinary nonchiral 2D CFT (e.g. \(N\) independent neutral free massless scalars, \(c_{\rm CFT}=N\)); the central charge below is the one for the relevant chirality. Its covariantly renormalized stress is lifted by \(T^{(4)}_{ab}=T^{(2)}_{ab}/(4\pi r^2)\), with zero angular quantum pressure. This is a specific model, not the exact spherical reduction of 4D scalar quantum matter. Source-free spherical Maxwell gives a constant geometrized charge \(Q\) and contributes zero to either radial null projection. Set \(\gamma=c_{\rm CFT}\hbar/(12\pi)\), \(\ell^2=G\gamma\). With \(t_x\) in units of 2D stress,
\[
T^{(2)}_{xx}=\gamma(\rho_{xx}-\rho_x^2)+t_x(x),\quad
T^{(2)}_{uv}=-\gamma\rho_{uv},\qquad
r_{xx}-2\rho_xr_x=-\,G T^{(2)}_{xx}/r \quad(x=u,v).
\]
The state terms transform with the Schwarzian under a null relabeling; setting them to zero independently in both Bondi frames is in general a state change. Combining the mixed and angular Einstein equations gives
\[
r^2\rho_{uv}+r r_{uv}=-\frac{CQ^2}{4r^2},\qquad
(r^2-\ell^2)\rho_{uv}=r_ur_v+\frac C4\!\left(1-\frac{2Q^2}{r^2}\right).
\]
Thus smooth crossing of \(r=\ell\) in this unregularized model first requires the second right-hand side to vanish, and that cancellation alone does not prove regular continuation. The charged equations (18)–(21) of [Boyanov–Hilditch–Semião](https://arxiv.org/html/2506.04845) agree with these equations. As printed, the first denominator in their Eq. (23) is \(r^2+L_p^2\) in both the preprint and the [published PDF](https://inspirehep.net/files/8062509ae33a86696669813f934bb9f0#page=7), inconsistent with the direct substitution \(s=r_u,\ t=r_v\) in Eq. (21); derive from (18)–(19) rather than trusting the first-order transcription. This does not establish which expression the authors actually used in code.

## No-go on a complete AF-to-AF radial ray

**Hypotheses.** There is a smooth affinely parametrized radial null geodesic \(\lambda\in\mathbb R\) from one asymptotically flat (AF) end to the other, with \(r>0,\ r\sim a_\pm|\lambda|\) for \(a_\pm>0\), and \(r'=O(1)\) on the tails. The 2D orbit metric is globally conformal to Minkowski (a sufficient QEI hypothesis); matter is in the state class obeying the ordinary 2D affine-null quantum energy inequality (QEI), with no reflecting boundary, spatial compactification, external nonlocal coupling, additional negative radial null source, or modifications to the area lift/gravity equation. The bound is [Flanagan, Phys. Rev. D 66, 104007 (2002), arXiv v4 Eq. (11)](https://arxiv.org/html/gr-qc/0208066) for a free massless scalar, additive for \(N\) scalars, and [Freivogel–Kontou–Krommydas, SciPost Phys. 13, 001 (2022), App. A, Eq. (103)](https://arxiv.org/html/2012.11569#A1) for the stated class of positive-energy unitary 2D CFTs.

For \(k=d/d\lambda\), the radial null Einstein equation is \(r''=-G T^{(2)}_{kk}/r\), since the 2D Ricci tensor has zero null contraction and the spherical warp gives \(R^{(4)}_{kk}=-2r''/r\). The QEI for any real smooth compactly supported \(h(\lambda)\), with weight \(f=h^2\), gives
\[
\mathcal D[h]=\int_{\mathbb R}\left(\ell^2(h')^2+G h^2T^{(2)}_{kk}\right)d\lambda
=\int_{\mathbb R}\left(\ell^2(h')^2-r r''h^2\right)d\lambda\ \ge0.
\]
An additional classical source with \(T_{kk}\ge0\) only strengthens the necessary geometric inequality. For the explicit conformal-vacuum class one can check the QEI independently: choose the state chart with \(t_v=0\) on \(u=\mathrm{const}\), normalize \(d\lambda=C\,dv\), and then \(T^{(2)}_{kk}/\gamma=\rho''+(\rho')^2\). The stress-side \(\mathcal D[h]\) is exactly \(\ell^2\int(h'-h\rho')^2d\lambda\).

Choose \(h=\chi_L/r\), where \(\chi_L(\lambda)=\chi(\lambda/L)\), \(\chi=1\) on \([-1,1]\) and \(0\) outside \([-2,2]\), with a smooth interpolation. Writing \(w=r'/r\), integration by parts gives
\[
\mathcal D[\chi_L/r]
=\int \left[2\chi_L\chi_L'w-\chi_L^2w^2+
           \ell^2\frac{(\chi_L'-\chi_Lw)^2}{r^2}\right]d\lambda
\xrightarrow[L\to\infty]{}-\int \left(1-\frac{\ell^2}{r^2}\right)w^2\,d\lambda .
\]
The cutoff supports are compact at every \(L\); the cross term tends to zero as \(O(L^{-1})\) by the AF falloff, and the remaining integrands converge in the integrated expression. No independent integrability assumption on \(T^{(2)}_{kk}\) is needed. For \(r\ge\ell\) everywhere the limiting residual is strictly negative (the ray cannot be constant on both AF tails); hence a sufficiently long **finite** cutoff already contradicts the QEI. Any counterexample in this same source/state class would have to pass below \(\ell\), i.e. encounter the singular coefficient in the mixed evolution. This is not a proof about what happens at or below that coefficient, arbitrary 4D fields, a different lift, non-AF ends, or boundaries/compact channels.

**Reproducible sign check (fixture, not a solution).** For \(r=\sqrt{a^2+\lambda^2}\), \(\int w^2=\pi/(2a)\) and \(\int w^2/r^2=\pi/(8a^3)\). With \(a=2,\ell=1\), the limit is \(-15\pi/64=-0.736310778185\). Independent standard-library Python composite Simpson quadrature on \([-2L,2L]\) used \(t=|\lambda|/L-1,\ b(s)=e^{-1/s}\) for \(s>0\) and \(0\) otherwise, and \(\chi_L=b(1-t)/(b(t)+b(1-t))\) for \(0<t<1\). At \(L=8,16,32,64,128,256\), the residuals were \(-0.730653815010,-0.735582374671,-0.736219037752,-0.736299288866,-0.736309341339,-0.736310598558\). Direct and parts forms agreed within \(6.5\times10^{-15}\); 18,000 vs. 36,000 panels at \(L=256\) changed the direct result by \(6.7\times10^{-16}\). The run exited 0; the finite-cutoff error from the exact infinite limit was \(1.8\times10^{-7}\).

## What this changes

- **One falsifiable gate, before adding a collar or an evolution:** on any claimed full smooth two-ended candidate, take one affine radial crossing ray with \(r=\text{measured areal radius}\). Compare stress-side and geometry-side \(\mathcal D[\chi_L/r]\) as the window grows and numerical resolution increases. Report \(\min r/\ell\), affine endpoint coverage and individual residuals; the geometric and stress forms must agree to convergent error and the state form must be nonnegative. A negative residual larger than refinement/quadrature error rejects the same-model candidate. If the ray terminates, the minimum enters the critical branch, or a QEI hypothesis fails, classify that separately; none constitutes a successful crossing.
- **Nearest dynamics.** [Kain, Phys. Rev. D 111, 124057 (2025)](https://arxiv.org/html/2507.00109), §§II–V and App. A, evolves an uncharged, one-regular-end semiclassical Schwarzschild neck; the static model is unstable, with expansion under the reported vacuum perturbation and collapse in the tested classical-pulse evolutions. [Arrechea et al., Class. Quantum Grav. 38, 115014 (2021)](https://arxiv.org/html/2102.03544), §§2.3, 4 and 7, find a singular other end beyond the undercharged static neck with a *regularized* Polyakov source. [Boyanov, Hilditch & Semião, Class. Quantum Grav. 43, 025007 (2026)](https://arxiv.org/html/2506.04845), §§2–4 and App. A, evolve charged collapse in an in-state and find trapped-region disappearance plus a long-lived anti-trapped region; the simulation does not exhibit a complete radial connection to a second AF end. Their collapse geometry is a useful **non-throat validation benchmark** for independently derived constraints, affine-parameter tracking, and convergence.
- **Different matter and topology are separate hypotheses.** [Fabbri, Farese & Navarro-Salas, Phys. Lett. B 574, 309–318 (2003)](https://arxiv.org/html/hep-th/0309160), Eqs. (6), (12), (37)–(40), give dilaton-dependent state transformation, Ward source and trace for the actual s-wave action; the bound used here cannot be assumed for that theory merely by replacing the anomaly. [Maldacena, Milekhin & Popov, Class. Quantum Grav. 40, 155016 (2023)](https://arxiv.org/html/1807.04726), §§1, 3–5, instead use charged massless fermions on effectively compact magnetic field lines, with both mouths in one ambient exterior and a slower interior transit. This is a useful comparison outside the gate, not a second AF end, a substitute source in the same model, or a timing-loop result.

**Reading boundary:** inspected the linked open full-text portions (not abstracts alone) of all seven papers above, plus the Boyanov published PDF for Eq. (23). No publication-priority claim, independent PDE reproduction, geometry interpolation, or exact 4D state construction was attempted.
