# CHRONOS-X — Moving shell: prior art and optical comparison

**Result.** On the ordinary exterior branch, a positive-mass neutral timelike shell cannot return a newly chosen bit before the ideal radial null echo in shell-free Reissner–Nordström (RN) of the **inner mass**. This holds both in infinity-normalized time and on each run's finite station clock. Against shell-free RN of the **outer mass**, the sign can instead reverse. None of these model comparisons shows a manufactured device or an earlier arrival than a directly competing null front in the same spacetime.

## Independent exact derivation

Take \(G=c=1\), \(f_\pm(r)=1-2M_\pm/r+Q^2/r^2\). A neutral shell \(R(\sigma)\), parametrized by shell proper time, joins equal-\(Q\) RN domains. In the ordinary orientation (both radial normal signs positive), the Israel condition is \(\sqrt{\dot R^2+f_-}-\sqrt{\dot R^2+f_+}=4\pi R\Sigma>0\) for positive surface energy \(\Sigma\). Therefore \(M_+>M_-\) and \(f_->f_+\). These implications need the orientation. Keep a fixed exterior station \(b\) outside the shell and a fixed immediate radial turnaround \(a<b\) inside it, all segments in static regions \(f_\pm>0\). Let \(R_1,R_2\) be the inbound and outbound crossing radii. Use matching radii, local trigger and ideal turnaround in the shell-free reference.

The actual exterior clock is \(t_+\), infinity-normalized. The RN convention \(t_-\) is not an exterior instrument in the shell run. At the same shell event, timelike normalization gives
\[
dt_\pm/d\sigma=\sqrt{\dot R^2+f_\pm(R)}/f_\pm(R),\qquad
A=dt_+/dt_-=q(R)\sqrt{\frac{\dot R^2+f_+(R)}{\dot R^2+f_-(R)}},\qquad q=f_-/f_+ .
\]
Thus \(\sqrt{q(R)}\le A<q(R)\) for finite \(\dot R\) and \(M_+>M_-\). Write \(I_\pm(x,y)=\int_x^y dr/f_\pm(r)\). The exact intervals are
\[
\begin{aligned}
\Delta t_{\rm shell}&=I_+(R_1,b)+\int_{t_{-,1}}^{t_{-,2}} A\,dt_-+I_+(R_2,b),\\
t_{-,2}-t_{-,1}&=I_-(a,R_1)+I_-(a,R_2),\\
\Delta t_{{\rm RN},-}&=2I_-(a,b).
\end{aligned}
\]
Subtracting gives two nonnegative exterior integrals of \(1/f_+-1/f_-\) and an inner integral of \(A-1\), strict for the nondegenerate positive-shell protocol. The result concerns the earliest radial echo via the prescribed fixed turnaround, not an unconstrained fastest path between two events on the same station. In each static segment the causal condition gives \(dt_\pm\ge|dr|/f_\pm\), with equality for radial null motion.

**Finite station proper clock.** The two conversion factors differ: \(\Delta\tau_{\rm shell}=\sqrt{f_+(b)}\,\Delta t_{\rm shell}\), while \(\Delta\tau_{{\rm RN},-}=\sqrt{f_-(b)}\,\Delta t_{{\rm RN},-}\). Coordinate delay by itself establishes no proper-time sign. On a sub/extremal \(+\) outer branch \(r>|Q|\), \(q=1+2(M_+-M_-)/(rf_+)\) decreases outward since \((rf_+)'=1-Q^2/r^2>0\). Then \(A\ge\sqrt{q(b)}\) for the entire shell interval. The ratio of exterior integrands is \(q(r)\ge q(b)>\sqrt{q(b)}\). Consequently \(\Delta t_{\rm shell}>\sqrt{q(b)}\,\Delta t_{{\rm RN},-}\) and \(\Delta\tau_{\rm shell}>\Delta\tau_{{\rm RN},-}\). This stronger result uses monotonicity and a station that stays exterior.

**Outer-mass reference.** If \(a\) is also outside the heavier RN outer horizon, use the continuous shell time map to label the interior interval. Along the front inside the shell, \(r\le R(t_-)\) implies \(A<q(R)\le q(r)\), so \(A/f_-(r)<1/f_+(r)\). Exterior legs are identical to the heavier-RN integrals. Thus \(\Delta t_{{\rm RN},-}<\Delta t_{\rm shell}<\Delta t_{{\rm RN},+}=2I_+(a,b)\). For the upper comparison the exterior station clocks are already identical. Redistributing matter can beat the heavier-RN counterfactual without beating the lighter one.

### Moving-dust cross-check

With \(M_-=1,\ M_+=1.2,\ Q=0.6,\ 4\pi R^2\Sigma=0.22,\ a=7.5,\ b=12,\ R_1=9\), integrated \(\dot R=\pm\sqrt{\beta_-^2-f_-}\) with \(\beta_-=(M_+-M_-)/0.22+0.22/(2R)\), RK4 step \(0.001\) in \(\sigma\), a bisection solve for the second crossing and analytic RN tortoise differences. Both branches passed matching residual magnitude \(<10^{-10}\), positive station-clock delay, and the strict coordinate-time sandwich:

| Model | \(R_2\) | Exterior coordinate interval | Station proper interval |
|---|---:|---:|---:|
| Collapsing dust | 8.299059 | 11.862849 | 10.627021 |
| Expanding dust | 10.044749 | 11.781884 | 10.554490 |
| Shell-free \(M_-\) | — | 11.332771 | 10.360864 |
| Shell-free \(M_+\) | — | 11.970331 | — |

## Closest primary sources checked

- [Israel (1966), DOI 10.1007/BF02710419](https://link.springer.com/article/10.1007/BF02710419) supplies the surface-layer formalism. [Berezin & Dokuchaev, arXiv:1404.2727, §III, Eqs. (22)–(25)](https://arxiv.org/pdf/1404.2727#page=14) treats the exact equal-charge neutral dust junction and its orientation-dependent mass jump, not this optical protocol. [Dokuchaev & Chernov (2010), DOI 10.1134/S1063776110010024 / arXiv:1002.4602](https://arxiv.org/abs/1002.4602) generalizes the matter model to a polytropic surface fluid; oscillations into further regions of extended RN are not repeatable echoes to the original exterior station.
- [Cao, Li & Liu, arXiv:2511.13077v1, §§II–III, V](https://arxiv.org/html/2511.13077v1) is the closest optical method found: moving Israel shell matching of null rays and travel times for imaging for \(Q=0\), not the same benchmark. [Penna (2012), DOI 10.1016/j.physletb.2011.12.038 / arXiv:1112.3638](https://arxiv.org/abs/1112.3638) treats optical timing of a finite-thickness collapsing dust shell onto a Schwarzschild black hole, not a matched two-pass RN comparison.
- [Gao & Wald (2000), DOI 10.1088/0264-9381/17/24/305 / arXiv:gr-qc/0007021, Theorems 1–2](https://arxiv.org/pdf/gr-qc/0007021): NEC, null genericity and null completeness constrain achronal signals with sufficiently remote endpoints; the second theorem constrains propagation with suitable fixed conformal boundary (application to AdS) and causality/compactness hypotheses. The echo is not an achronal geodesic between station endpoints, the boundary is not a shared AdS boundary, and regularity/completeness cannot be assumed for the ideal distributional shell/RN completion. Neither theorem compares these finite-radius runs.
- [Penrose, Sorkin & Woolgar, arXiv:gr-qc/9301015](https://arxiv.org/abs/gr-qc/9301015): asymptotic retardation and focusing underpin a positive-mass theorem, not this finite-radius comparison. [Visser, Bassett & Liberati (1999), DOI 10.1063/1.1301601 / arXiv:gr-qc/9908023](https://arxiv.org/abs/gr-qc/9908023): perturbative cone narrowing relative to Minkowski, not nonlinear RN-vs-RN. [Olum (1998), DOI 10.1103/PhysRevLett.81.3567 / arXiv:gr-qc/9805003](https://arxiv.org/abs/gr-qc/9805003): an energy-condition obstruction for a same-spacetime fastest path between surfaces under a genericity assumption; different from the round-trip metric subtraction.

The bounded source search did not locate the exact fixed-station inequalities above. This is not a priority or novelty claim.

## One-clock wormhole race: what transfers

The proof can bound unchanged, ordinary-oriented equal-charge RN access legs, not the new throat, the competing outside path, stress needed for topology, or a different orientation. Compare both routes from the **same emission event** on the **same receiver worldline**, using first distinguishable controlled bits and the same detector. Include access/exit legs, clock maps, relay waits, gate preparation and an actual best outside path. A monotone access-leg delay orders total arrival only if other path transfer maps and the comparator are fixed; a changed throat or outside geometry requires recomputation.

- [Friedman, Schleich & Witt (1993), DOI 10.1103/PhysRevLett.71.1486 / arXiv:gr-qc/9305017, Theorem 1](https://arxiv.org/pdf/gr-qc/9305017#page=3) constrains topology probed by causal curves from past to future null infinity under asymptotic flatness, global hyperbolicity and ANEC. It is not an unconditional numerical bound on finite-station arrivals.
- [Maldacena, Milekhin & Popov, arXiv:1807.04726v3, §1, Fig. 7](https://arxiv.org/pdf/1807.04726) obtains a quantum negative-Casimir-supported traversable configuration, but the throat trip is longer than the ambient trip. [Fu, Grado-White & Marolf (2019), DOI 10.1088/1361-6382/ab56e4 / arXiv:1908.03273, §§3–4](https://arxiv.org/pdf/1908.03273) gives \(t_{\min}=d+\text{logs}\) for appropriately timed early signals with an asymptotic cosmic string and exponentially fragile nonextremal traversability. It improves on the former wormhole's time, not a demonstrated physical win over the best outside route.
- [Gao, Jafferis & Wall, arXiv:1608.05687](https://arxiv.org/abs/1608.05687) opens the AdS/BTZ bridge via a boundary coupling producing negative averaged null energy. The coupling is part of the causal protocol; this is not an uncoupled asymptotically flat shortcut.

**Not checked:** charged shells, nonordinary orientations, horizon-crossing rays, backreaction of finite-energy modulation, feasibility of an actual controllable apparatus, or exhaustive source novelty.
