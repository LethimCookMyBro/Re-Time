# Independent council note: state compatibility of signed transparent RN–Vaidya

**Result: degenerate within its own idealization; no stable same-state realization.** The fixed, stable EOS used in `transparent_vaidya.py` cannot simultaneously support (i) purely signed transparent null-dust transport and (ii) the same propagated conformal state as the sole source of both dust powers. A different, exactly tuned EOS gives a loophole for the bare classical junction, but loses all restoring stiffness. Neither statement is a general chronology-protection theorem or an experiment.

## Exact state obstruction

Use \(c_{\mathrm{light}}=1\), \(G=1\) in junction variables, and \(c_{\rm CFT}\) for central charge. Use the common static past to normalize the affine advanced/retarded Bondi labels \(v=v_A\), \(u=u_B\), with \(v=u\) along the shell in an open undriven interval. Let \(X(u)=v\) label the same transmitted ray; the shell-proper-time derivatives satisfy \(X_u=\dot v/\dot u>0\). Assume a regular \(C^3\) map, a chiral **non-dilatonic** 2D CFT with \(c_{\rm CFT}\ne0\), no independent outgoing preparation, and classical dust power on each exterior identified with that exterior's flat-reference chiral state flux. Let \(g>0\) be the same fixed conversion from chiral flux to Bondi mass rate on both exteriors:

\[
  m_{A,v}=g\,t_A(v),\quad -m_{B,u}=g\,t_B(u),\qquad
  m_{A,v}\dot v^2=-m_{B,u}\dot u^2.
\]

The second equality is the shell's stipulated zero net flux (signed power, not magnitude). It implies \(t_B=X_u^2t_A(X)\). In contrast, the same-state propagation law including the Virasoro anomaly is [Fabbri, Farese & Navarro-Salas, Eq. (5)](https://arxiv.org/pdf/hep-th/0309160):

\[
  t_B=X_u^2t_A(X)-\frac{c_{\rm CFT}}{24\pi}\{X,u\},\qquad
  \{X,u\}=\frac{X_{uuu}}{X_u}-\frac32\left(\frac{X_{uu}}{X_u}\right)^2.
\]

Subtracting gives \(\{X,u\}=0\). Its regular solutions are fractional linear; matching the identity on an open interval fixes \(X=u\) on the connected regular domain. With a different constant synchronization origin the result is only shifted by that origin. This is a constraint on the relation between physically calibrated clocks, not a relabeling of one to force an equality. A vacuum or specific incident flux is not needed for this step. CFT state functions are not by themselves covariant renormalized stress; geometrical contributions restore tensorial transformation of the complete stress. The identity result therefore tests the **dust-as-state-only identification**, not transmission of a general renormalized stress.

## Junction mechanics: why the stationary family is the only possible barotrope

Write \(w=\dot R\), \(f_i=1-2m_i/R+Q^2/R^2\), \(\beta_i=\sqrt{w^2+f_i}\), \(F=1-2M/R+Q^2/R^2\). In the project convention \(\dot v=(\beta_A-w)^{-1}\) and \(\dot u=(\beta_B+w)^{-1}\). Set \(\Delta(v)=m_A(v)-M\). The identity map and power equality imply \(m_B(u)=M-\Delta(u)\). With \(L=\beta_A-w=\beta_B+w>0\), the two squared-norm equations give

\[
 f_A=L^2+2Lw,\qquad f_B=L^2-2Lw,
 \qquad L=\sqrt{F(R)},\quad w=-\frac{\Delta}{R\sqrt{F(R)}}.
\]

The exact trajectory relation (proper radial speed divided by \(\dot v=1/L\)) is

\[
 R^2(v)=R_0^2-2\int_{v_0}^{v}\!\Delta(q)\,dq.
\]

Israel angular jump gives \(\sigma=-(\beta_A+\beta_B)/(4\pi R)=\sigma_{\rm stat}(R)=-\sqrt F/(2\pi R)\). With no net shell flux, \(\dot\sigma=-2(\sigma+p)w/R\). At every point with \(w\ne0\),

\[
  p=-\sigma_{\rm stat}-\tfrac R2\sigma'_{\rm stat}
    =p_{\rm stat}(R)=\frac{F'/(2\sqrt F)+\sqrt F/R}{4\pi}.
\]

Here primes denote radial derivatives. The remaining Israel curvature sum gives \(K_A+K_B=F'/\sqrt F\) also at turning points: set \(\mathcal L=\Delta_v/L^2\), then \(K_i=[\dot w+(m_i-Q^2/R)/R^2+\mathcal L/R]/\beta_i\) and \(\dot w=-\Delta_v/(RL^2)-w^2/R-w^2 F'/(2L^2)\). The denominators cancel to leave \(K_A=(L-w)F'/(2L^2)-w/R\), \(K_B=(L+w)F'/(2L^2)+w/R\). This checks the pressure equation without dividing by a vanishing radial speed.

For the project EOS \(p=p_0+\eta(\sigma-\sigma_0)\), define \(H(R)=p_{\rm EOS}(\sigma_{\rm stat}(R))-p_{\rm stat}(R)\). A continuous nonconstant trajectory starting at \(R_0\) must follow \(H=0\) over an interval. Differentiating the symmetric thin-shell potential \(V=F-(2\pi R\sigma)^2\) and using intrinsic conservation gives

\[
   8\pi(p'_{\rm stat}-\eta\sigma'_{\rm stat})(R_0)
    =\frac{V''(R_0)}{\sqrt{F(R_0)}}.
\]

Thus \(V''(R_0)>0\) isolates the zero of \(H\); the same-state dust ansatz is incompatible with any nonzero drive departing from the static equilibrium with this EOS. At \(M=1\), \(Q=0.99999\), \(R_0=1.15\), \(\eta=0.85\), the independently evaluated values were \(F=0.01699810971644618\), \(V''=0.04933247565554433\), \(\sigma'_{\rm stat}=-0.08901739237093356\), and the tangent-matching threshold is \(\eta_{\rm crit}=0.6808710828273028\). Tangency alone does not guarantee a solution: the entire traversed interval must match the static curve. An EOS constructed to match does give a classically admissible kinematic trajectory for sufficiently small smooth signed \(\Delta\) on any compact interval with \(R>0\), \(f_i>0\), \(\beta_i>0\). For the corresponding undriven symmetric family \(V\equiv0\) on that interval; this is not restoration or stability of a neighboring equilibrium.

**Numerical cross-check (not proof):** in `python -`, import canonical `f` and `equilibrium`, take \(v\in[0,1]\), \(B(v)=v^5(1-v)^5\), \(A=10^{-3}\), \(\Delta=A B'\), \(R^2=R_0^2-2AB\). Evaluate both EF rates, both Israel curvatures and pressures at 2,001 evenly spaced samples directly from the formulas above. Result: `min_f=0.01699094777 rate_error=4.62e-14 curvature_sum_error=5.33e-15 pressure_error=1.94e-16 sigma_error=5.9e-17`; assertions of all residuals below `1e-12` exit `0`. The profile is a prescribed signed source, not a constructed quantum state.

Even the tuned EOS does not give a clean finite-cycle reset for a nontrivial positive-central-charge conformal reparametrization of the affine vacuum. If \(t_A=-c_{\rm CFT}\{P,v\}/(24\pi)\) with \(P'>0\), set \(a=\log P'\). Then \(\{P,v\}=a''-a'^2/2\). When \(a'\to0\) at both ends and its square is integrable,

\[
  \int t_A\,dv=\frac{c_{\rm CFT}}{48\pi}\int (a')^2\,dv>0
\]

for non-affine \(P\). With no other source, \(\Delta_{\rm post}=g\int t_A\,dv>0\), so the identity branch cannot settle in another stationary region (there \(w=0\) would imply \(\Delta=0\)). For arbitrary classical signed data, restoring both mass and radius instead requires \(\Delta_{\rm post}=0\) and \(\int\Delta\,dv=0\) over the pulse. The quantum-energy integral here is only a statement for this prepared vacuum-reparametrization class, not a generic curved-space energy inequality.

## Nearest primary designs, and a falsifiable next gate

- [Maldacena, Milekhin & Popov, Traversable wormholes in four dimensions](https://arxiv.org/html/1807.04726), §§5.3–5.4 and Fig. 7: 4D Einstein–Maxwell plus charged massless fermions gives Casimir-like negative energy and a smooth long throat in their expansion, with internal transit slower than the exterior. This is an existence benchmark for quantum support, not a transparent RN–Vaidya shell, a fast loop, or a stable driven result.
- [Fu, Grado-White & Marolf, Traversable Asymptotically Flat Wormholes with Short Transit Times](https://arxiv.org/abs/1908.03273): quantum fluctuations on a wrapped string yield a perturbative opening, with a second string supporting the exterior arrangement and an explicitly fragile early traversability window. It is not a free barotropic interface.
- [Arrechea, Barceló, Carballo-Rubio & Garay, Reissner–Nordström geometry counterpart in semiclassical gravity](https://arxiv.org/abs/2102.03544): static self-consistent charged model with a regularized Polyakov source; undercharged neck runs into a singular region, not a second regular exterior. [Kain, Dynamical evolution and stability of quantum corrected Schwarzschild black holes](https://arxiv.org/html/2507.00109), §V, demonstrates expansion/collapse in an uncharged Polyakov relative and identifies the static charged counterpart's evolution as a separate question. [Boyanov, Hilditch & Semião, Semiclassical evolution of a dynamically formed spherical black hole with an inner horizon](https://arxiv.org/html/2506.04845), App. A, provides a charged double-null discretization/convergence benchmark, not the evolution of a two-ended traversable solution.
- [Mehulić & Prokopec, Quantum backreaction and stability of topological wormholes, Phys. Rev. D 114, 105012 (2026)](https://doi.org/10.1103/rqr3-6w4j): freely propagating massive scalar vacuum on a classically anisotropic-fluid-supported \(M_2\times S^2\), with renormalized one-loop solution at first order in \(\hbar\); that is not a conserved, fully self-consistent source for this junction. It is useful as a comparison for renormalization and stability, not evidence that arbitrary surface pressure can be adjusted independently of the state.

**Decision:** retire the dust-equals-state-only identification for a dynamical quantum source. Test a benchmark with a common Hadamard-state prescription in a smooth double-null collar or globally smooth reduction, a specified effective action and quantum stress including geometrical and mixed components, and evolved Einstein constraints with no independently tuned outgoing source. Verify stress conservation, both null constraints, energy balance and a refinement test before classifying a first loss of traversability; a breakdown of the approximation remains a separate event. A consistent counterexample would need to identify exactly which hypothesis is relaxed (physical reflection/interface exchange, other stress components, or different matter/reduction), not merely change a sign or apply a coordinate redefinition. The sources above are a targeted overlap check, not an exhaustive novelty search.
