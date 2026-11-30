# A transmitting semiclassical cavity: static match versus mechanical passivity

**คำตอบของรอบนี้:** ในทฤษฎีลดมิติ พบโพรงสถิตที่ผนังส่งผ่านที่ความถี่สูงได้ โดยทั้งความเค้นผิวรวมและสสารผิวหลัง renormalization ผ่าน DEC. แต่การนำผนังนี้ไปใช้เป็นกระจก δ เดี่ยวแบบแบนและไม่คิด recoil ไม่ผ่านเกณฑ์ passivity หากให้มวลเฉื่อยเท่าพลังงานพักของผนังจาก Israel. การมีสมดุลสถิตจึงไม่พอสำหรับสร้างอุปกรณ์ที่ขยับได้ และแบบจำลองนี้ไม่มีทางส่งบิตสู่อดีต.

## 1. One action and one state

Keep the geometry and Einstein–Maxwell–Polyakov reduction of [the ideal cavity](SEMICLASSICAL_CAVITY.md): `ds²=−N²dt²+dℓ²+r²dΩ²`, with `b=r′`, `a=(ln N)′`, and `g=Gc_q/(12π)`, where `c_q` counts independent real massless 2D scalar fields in units `ℏ=c_light=1`. Use the entire optical line `dx=dℓ/N`, not a field defined only on a strip. For each scalar the two identical defects contribute

\[
 S_X=-\tfrac12\int\sqrt{-g_2}\,(\nabla X)^2d^2x
        -\tfrac{\lambda}{2}\sum_j\int X_j^2\,ds_j, \qquad \lambda>0.
\]

The optical jump is `[∂ₓX]=μX` with `μ=N_w λ` and `r(iξ)=−μ/(2ξ+μ)`. The real-frequency pole is at `ω=−iμ/2` in optical time. This causal scattering law is **not** a proof that the moving wall is mechanically passive. With two ends in the same static Killing ground state, the state-dependent optical stress is traceless and conserved within each interval. It vanishes outside by its value at infinity. The exterior still has geometric Polyakov polarization; setting that to zero and using exact RN would change the model.

For optical distance \(D\), \(\beta=\mu D\), \(y=\xi D\), and \(H=2y+2\ln(1+2y/\beta)\), subtract both single-wall energies before forming the interaction determinant:

\[
 \frac{D E_{\rm int}}{c_q}=e(\beta)=\frac1{2\pi}\int_0^\infty
 \ln(1-e^{-H})\,dy,\qquad
 J=24\int_0^\infty\frac{y\,dy}{e^H-1}.
\]

The pressure at fixed `μ` is \(p_{\rm opt}=-c_q J/(24\pi D^2)\) and \(t_\pm=p_{\rm opt}/2\) inside. The bulk ODEs use \(z=k/N\) and phase \(\phi'=z\), with symmetry conditions \(N(0)=1\), \(a(0)=b(0)=0\). Matching the state gives \(kD=\sqrt J\), \(D=2\phi_w/k\), and the nonzero optical wall equation \(4\phi_w^2=J(2\lambda\phi_w/z_w)\). This recovers the ideal phase \(\pi/2\) as \(\beta\to\infty\). Wave propagation through the geometry is a test null ray of a separate, transparent species.

The pressure is **not** \(E_{\rm int}/D\). Feynman–Hellmann gives the proper interaction energy \(c_q\lambda e'(\beta)/2\) at each wall; \(e=-J/(24\pi)+\beta e'\) checks the bulk/surface decomposition. See [Milton (2004), `2](https://doi.org/10.1088/0305-4470/37/24/014) and [Jaekel–Reynaud (1991)](https://doi.org/10.1051/jp1:1991216).

The flat isolated-wall self-energy is logarithmically divergent. For example, the proper cutoff form from \((c_q/2\pi)\int_0^\Lambda \log(1+\lambda/2\xi)\,d\xi\) has leading term \(c_q\lambda[\ln(2\Lambda/\lambda)+1]/(4\pi)\). Use an isolated-wall *renormalized* EOS, not bare wall mass. Under Weyl rescaling, the local transmittal heat coefficient contains both the geometric and defect terms; the term local to a single wall cancels in the interaction subtraction. At fixed \(\lambda\) the explicit breaking operator is already accounted for by the wall variation, not an independent interaction mass. For the geometry use the common smooth-to-thin Polyakov convention: \(R_2^{\rm sing}=-2[a]\delta_\ell\) and \(8\pi G\Sigma_{\rm an}=2g[a]/R^2\); do not count the same distribution twice. This fixes the finite renormalization prescription (no extra finite curvature/area wall term). [Gilkey–Kirsten–Vassilevich (2001), Thm. 2.3(3)](https://doi.org/10.1016/S0550-3213(01)00083-9). This is a reduced matter model, not a 4D mode sum or a demonstration of UV-complete materials.

## 2. Matching both walls without re-fitting the EOS

Use outward proper derivatives on each reflected half. Write \(B=b_o\), \(A=a_o\), \(b=b_i\), \(a=a_i\), and scaled \(\sigma=8\pi G\Sigma,\;p=8\pi GP\). The two Israel conditions and the chosen split are

\[
\begin{aligned}
\sigma &=2(b-B)/R=\sigma_m+2g(A-a)/R^2+
                     12\pi g\lambda e'(\beta)/R^2,\\
p &= A-a+(B-b)/R = w\sigma_m,\\
\sigma_m(R)&=\sigma_* (R_*/R)^{2(1+w)} .
\end{aligned}
\]

The EOS follows from a conserved surface particle number and surface energy density proportional to \(n^{1+w}\); \(dp_m/d\sigma_m=w\). At fixed proper \(\lambda\) independent of density/area, neither included quantum surface term furnishes an angular pressure. If \(\lambda\) varies with density or an actuator, this angular balance must be re-derived. Calibrate \((R_*,\sigma_*,w)\approx(1.95048,0.07827,0.85483)\) once in units \(|Q|=1\): use the old opaque interior and its exterior radial slope, now with exterior Polyakov stress. Hold this **renormalized EOS** fixed in the continuation; this compares static theories at different couplings, not a time-dependent switch on a real material.

With \(S=1-Q^2/R^2\) and exterior \(z=0\), the constraint is \(B^2+2RAB+gA^2=S\). Set \(H_m=Rb+ga-R^2(\sigma_m+\sigma_{\rm int})/2\). The mass equation gives \(RB+gA=H_m\), hence \(B^2=(H_m^2-gS)/(R^2-g)\). Pick \(0<B<\sqrt S\), \(A>0\). The remaining root is the pressure residual in \(d=(r_0-r_{\rm crit})/g\) for \(|Q|=1\). Verify the normal balance independently:

\[
 -\bar a\,\sigma +(B+b)p/R
 = g(a^2+z_w^2-A^2)/R^2.
\]

**Pressureless wall obstruction (algebraic).** Subtract constraints across the wall. With \(d_b=b-B\), \(\Delta_a=A-a\), and bars arithmetic means, one gets
\[
 2(R\bar b+g\bar a)\Delta_a-2(\bar b+R\bar a)d_b=gz_w^2>0 .
\]
For \(p=0\), \(\Delta_a=d_b/R\), and the left side is \(-2\bar a\,d_b(R^2-g)/R\le0\) if \(\sigma\ge0,\;\bar a\ge0,\;R^2>g\). No such static pressureless nonnegative-total wall in this branch. A positive surface pressure is required for the witness. This rules out simply replacing the walls with fixed-rest-mass delta obstacles under these conditions, not arbitrary shell theories.

**Exterior and clock.** In units \(|Q|=1\), the exterior constraint gives \(a'=(2/r^2-1+b^2)/(r^2-g)-a^2\). The branch \(a>0\) cannot escape through zero because there \(a'=1/[r^2(r^2-g)]>0\). For \(R>1.6,\;b\le0.2\), \(a'<0\) and \(b'=ab-ga'/r>0\), so \(b\) stays bounded below by \(\min(B,0.2)\). The constraint then implies \(a=O(r^{-1})\), and \(m=r(1+r^{-2}-b^2)/2\) obeys \(dm/dr=g(a'+a^2/2)=O(r^{-2})\). Thus \(m\) tends to a finite constant, \(b\to1\), and the constraint improves the falloff to \(a=O(r^{-2})\); the lapse tends to a finite positive value. The code advances \(m\) and \(\log(N/N_w)\) in \(\log(r/R)\) with the constraint enforced at each RK stage. A radar echo between \(r=3|Q|\) stations in the two ends has \(2e^{s_3}[N_wD+2\int_R^{3|Q|}e^{-s}dr/b]\) on the departure clock, with \(s=\log(N/N_w)\).

## 3. Reproducible results and a conditional dynamical rejection

At \(g/Q^2=0.8,\;\lambda|Q|=8\), the fine run gives:

| Observable | Value |
|---|---:|
| \(R/|Q|\) | 1.884222653 |
| \(\beta,\;\phi_w\) | 142.460468; 1.549209400 |
| \(8\pi G|Q|(\Sigma-|P|)\), total shell | 0.081954331 |
| Material-only DEC margin, same scaling | 0.012916808 |
| Anomaly and finite interaction in \(8\pi G|Q|\Sigma\) | +0.069881772; −0.000844249 |
| Mass aspect at \(r=256|Q|,\;4096|Q|\), in \(|Q|\) | 0.949478857; 0.949467352 |
| Same-station forward echo, in \(|Q|\) | 66.098308648 |
| Pressure residual; normal-force residual | \(−7.15\times10^{-12};\ -2.03\times10^{-15}\) |

An opaque bracket and every sampled finite case \(\lambda|Q|=32,16,8,6,5\) yield static matches. At \(4,2\) the predeclared \(d\) bracket \([10^{-4},0.025]\) gives equal endpoint signs; `NO_BRACKET` does **not** prove no root inside or outside that bracket, nor estimate a global bifurcation. The selected branch has asymptotic mass below \(|Q|\), not a subextremal RN solution; the actual polarized exterior and excision must be used. Whether such data can form with physical sources is open.

**Movable δ wall gate.** For the flat isolated no-recoil moving mirror in proper time, write \(\Omega=\lambda/2\). [Jaekel–Reynaud (1992), Eqs. 5–7, 11–17](https://doi.org/10.1016/0375-9601(92)90195-R) give \(\chi(\omega)\sim-\mu_{\rm mot}\omega^2\) and \(\mu_{\rm mot}=c_q\lambda/(4\pi)\). The inertial coefficient at large positive Laplace frequency is \(m_{\rm mech}-\mu_{\rm mot}\). For a positive static spring, if \(m_{\rm mech}<\mu_{\rm mot}\) the inverse admittance changes sign along the positive Laplace axis, so the isolated model has a runaway. This is **distinct** from the static log-divergent counterterm. If one identifies \(m_{\rm mech}=4\pi R^2\Sigma_{\rm total}=R(b-B)/G\), the necessary passivity inequality is \(3g\lambda\le R(b-B)\). Equality is not a positive-inertia margin.

The result need not rely on the extreme UV tail. For this δ law, \(\Gamma_R(v)=6\int_0^1 du\,u(1-u)/(1+v^2u^2)\), \(v=\omega/\Omega\), so \(\Gamma_R(v)\ge(1+v^2)^{-1}\). The contribution to \(\mu_{\rm mot}\) on \([\Omega/2,2\Omega]\) is bounded below by \(\mu_{\rm mot}(\arctan2-\arctan(1/2))/(3\pi)\). Exchanging integrals gives the exact fraction below \(v=x\):
\[
 F(x)=\frac{4}{\pi}\int_0^1(1-u)\arctan(xu)\,du
 =\frac{2}{\pi}\!\left[(1-x^{-2})\arctan x+
                         \frac{1-\ln(1+x^2)}{x}\right].
\]
The exact band fraction is \(F(2)-F(1/2)\simeq0.231012\). At \(\lambda|Q|=8\) the lower bound alone is **4.67×** the Israel rest-mass budget; the exact flat band gives **15.81×**. The total-to-surface comparison already uses the entire shell density, not only the positive material fraction. All five finite matched samples fail this **conditional** isolated screen. Preserving that isolated band intact and simply suppressing higher frequencies cannot rescue this identification. This is not a curved two-wall instability theorem: the actual force spectral matrix, radial/gauge constraints, reflected paths, local contact/stress terms, material internal modes and true mechanical inertia are not supplied by the equilibrium junction. Recoil may also change the specified scattering in the test band. See [the primary-source audit](../../research-mission/transparent-cavity-verification/WALL_DYNAMICS_SOURCES.md) and [two-wall response, Jaekel–Reynaud (1992)](https://doi.org/10.1051/jp1:1992130).

## 4. Intermediate control: does two-wall interference erase the field-only band?

At the weakest matched row, \(\lambda|Q|=5\), a separate [fixed-background spectral replay](../../research-mission/transparent-cavity-verification/field_only_double_delta.py) uses wall proper time and the full optical separation \(N_wD\,\Omega=64.86447\). It includes repeated reflections of the massless field **on the fixed conformal metric**, but only the fluctuating stress-jump part of the displacement force. The normalized mode data at the left wall are \(f=(1+\mathcal R,\mathcal T)\) with \(\mathcal R=r+t^2 r e^{2ikD_p}/(1-r^2e^{2ikD_p})\), \(\mathcal T=t^2e^{ikD_p}/(1-r^2e^{2ikD_p})\), \(t=1+r\), \(D_p=N_wD\). The jump condition fixes the mean derivative \(f'\). The vacuum two-particle amplitude is proportional to \(f(k)f'(k')+f'(k)f(k')\); reflecting the spatial problem swaps the left/right incidence channels. Integrate the squared projected amplitude (one-sided, outward even, outward odd) with the positive-frequency dispersion weight \(2/(\pi\omega^3)\) on the prescribed band. This tests static two-wall optical interference without reusing the one-wall amplitude. Resonance-aware refinement, the exact isolated dispersion moment, S-matrix unitarity and equality of the one-sided value to the average of the parity pair are controls.

The last refinement gives \(\mu_B/(c_q\Omega)=0.0366411,\,0.0360653,\,0.0372168\) for the three channels against the isolated control \(0.0367667\); standing-wave scattering by itself does not cancel the band on this fixed background. The ratios to the Israel rest-energy scale are about \(9.25,\,9.11,\,9.40\), **not** to a measured dynamical inertia. This calculation omits lapse variation of the defect coupling, support forces, recoil, contact terms, and gravitational/radial constraints. It is not a passive-impedance verdict for the self-gravitating system.

## 5. Link to the mission and a falsifiable next decision

This static spacetime has a globally increasing \(t\) on future causal curves, and no common exterior return arm. Finite transmission plus DEC therefore improves a geometry/material *screen*, not a mechanism for an earlier bit. Even stable motion would still require a clock identification derived from a dynamical, conserved source. For a future stationary candidate, write \(ds^2=-N^2(dt-\eta)^2+h_{ij}dx^idx^j\); along a directed null spatial loop the station coordinate round-trip time is \(\oint\eta+\oint dl_h/N\). The first integral is invariant under single-valued stationary clock relabelling, and the proper sign on the same station is unchanged. Static data here have \(\eta=0\), so no tuning of these measurements can make a past return. A hand-imposed multivalued time shift would not implement physical control.

Advisory input came from five agents: static geometry, primary-source verification, contrarian, executor and outsider (no verified model diversity). An anonymized cross-review separated the decisive same-clock causal gate from the material gate. There was agreement that static DEC does not establish stability, but disagreement over priority: the executor favored the finite-band two-wall test as a short falsifier, while the outsider and cross-review favored the physical return gate for the mission. The flat result alone was insufficient to select a particular finite-recoil model.

| Next bet, ranked for the past-bit mission | Novelty | Math validity | Physical plausibility | Feasibility | Falsifiability | Publication potential |
|---|---|---|---|---|---|---|
| 1. Matched common-exterior null-front and holonomy audit | New only for a derived architecture | Exact stationary test with timelike stationary Killing field; otherwise use endpoint solve | No such support yet | Medium for known candidates | High, sign and matching | Conditional on concrete new result |
| 2. Proper-normal projected two-wall spectral mass versus mechanical inertia | Possible reduced-gravity gap, not flat-space novelty | Known linear response; contacts and constraints needed | Material model not established | Medium | High for a specified passive completion | Conditional |
| 3. Switch to a recoil/finite-thickness material now | Undetermined | No action selected | Possible, not evidenced here | Low | Low until parameterized | Undetermined |
| Control: calibrated differential future-clock experiment | Low for the effect itself | Established | High | High with clocks | High for calibration, not for a past bit | Not a past mechanism |

**Next mission action:** try to derive a physically supported common-exterior return and its complete null-front interval for a candidate that is not globally static with the same single-valued time. Require a strictly negative proper-clock margin after decoding time and error before discussing independent later choices. For the cavity as a separate material benchmark, compute the finite-band projected impedance on the weakest matched row, including actual renormalized proper-normal inertia, with the isolated limit as a control. A projected spectral mass above that inertia can reject the specified passive completion; an inequality in the opposite direction is not a stability result. Do not optimize the already-positive static echo in pursuit of a past bit.

## Replay

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B chronos/chronos_next_drive/transparent_cavity.py --output chronos/chronos_next_drive/transparent_cavity_results.json
python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_transparent_cavity.py'
~~~

[Data](transparent_cavity_results.json) · [primary PDFs manifest](../../PAPER/transparent-cavity/MANIFEST.json) · [verification and rollback record](../../research-mission/transparent-cavity-verification/VERIFICATION.txt)
