# Exterior phase budget for an earlier same-clock return

เพิ่มเกณฑ์ซึ่งไม่ต้องอนุมานการย้อนเวลาจาก lapse, fold, horizon หรือการมาถึงเร็วกว่า flat reference: วัด phase change ของขาเดินทางภายนอกและนาฬิกาสถานี แล้วหาขั้นต่ำที่ช่วงเรขาคณิตยังไม่ทราบต้องย้อน phase ให้ได้

## Invariant criterion

Let a station send at event \(E\) and receive earlier on the same clock at \(R\). Write the candidate future-causal path as \(E\to A\to B\to R\), with exterior legs \(E\to A\) and \(B\to R\). Fix one *unwrapped* optical phase \(\Phi\) on the exterior, calibrated by the common preparation, not separately reset between the two legs. Assume \(-g^{-1}d\Phi\) is nonzero future null on the exterior. Then the future exterior legs have nonnegative increments and the station increment from \(R\) to \(E\) is strictly positive. Telescoping on the timed endpoints gives the necessary phase regression across the uncomputed connector:

\[
 \Phi(A)-\Phi(B)=
 [\Phi(A)-\Phi(E)]+[\Phi(R)-\Phi(B)]+\int_{\tau_R}^{\tau_E}d\Phi(U)\,d\tau>0.
\]

The clock rate \(d\Phi(U)\) is a local phase/frequency observable of the calibrated wavefront labels. For \(\Phi\mapsto a\Phi+b\), \(a>0\), all terms in the budget scale by \(a\); the sign and the obstruction do not depend on the coordinate chart. Independent rephasing, a phase read only modulo a cycle, a clock shift assigned to the return arm, or a coordinate leg with no matching causal connector is not this observable. This condition is necessary, not sufficient: an extension must still justify a causal connector, a matched receiver, and independent input/output dependence.

**Exact-phase obstruction.** If the same \(\Phi\) extends as a single-valued future-positive optical function over the connector, \(\Phi(B)-\Phi(A)\ge0\) and the budget is impossible. Even one such null phase excludes a closed causal path with a timelike station leg; it need not increase strictly along every null generator. With two exact, nonparallel, similarly oriented phases on the whole extension, their sum has timelike gradient there. This is distinct from measuring only the local nullness of each phase or from assuming their extension across a cut. For a globally defined **closed but not exact** normalized one-form, a loop would need nonzero circulation at least as large as the sum of the exterior and station increments. This points to a concrete global test of a proposed identification; it does not supply a physical identification. See [Minguzzi, semi-time versus temporal functions](https://doi.org/10.1007/s00220-010-1048-1).

## Exact one-arm exterior calibration

Use the existing annular Brinkmann seed in \(ds^2=-du\,dv+dx^2+dy^2+H(x,y,v)dv^2\), \(H=\varepsilon P f(v)\) and \(f\) the normalized pulse in \((0,1)\). In the exact model the entire single-valued phase is \(\Phi=v\), \(g^{-1}dv=-2\partial_u\). The log tail is subquadratic transversely and \(M_0=\mathbb R^2\) complete, so this unquotiented one-arm spacetime is also globally hyperbolic by [Flores–Sánchez, Theorem 4.1](https://arxiv.org/abs/gr-qc/0211086). This does not assert asymptotic flatness or global hyperbolicity of the coupled annular collision.

Hold ideal test station and transponder at \((x,y,z)=(3.20,0,0)\) and \((3.52,0,0)\), both beyond the matter radius \(2.8\). The controls require no matched transponder/actuator stress; they are finite-radius receiver calibrations on the exact metric, not a construction of the apparatus. Reflection symmetry fixes \(y=0\); \(z=0\) holds only at the endpoints. Rays have affine \(v\) up to constant affine scaling, \(x''=H_{,x}/2,\ u'=x'^2+H\). Shoot in launch slope and \(\Delta v\) so that the other station's \(x\) and \(u=v\) are hit, with \(d\tau=\sqrt{1-H}\,dv\) for either held station. See [Candela–Flores–Sánchez, Proposition 3.1](https://doi.org/10.1023/A:1022962017685). For a hypothesized \(0.05\) proper-unit early receipt, solve its station phase first and **backtrace** the future-oriented exterior arrival ray to \(B\); in a time-varying geometry, reusing the late forward echo leg would give a different budget. No ray or gluing from \(A\) to \(B\) is supplied.

| \(\varepsilon\) | Actual forward echo proper elapsed | Actual echo phase increment | Required phase regression for \(0.05\) early proper receipt |
|---:|---:|---:|---:|
| 0 | .640000000000 | .640000000000 | .690000000000 |
| .006 | .637667711042 | .632731737670 | .686880574368 |
| .03 | .629109540801 | .605248918442 | .675712891425 |

For \(\varepsilon=.03\), same send phase \(v_E=.15\), the exterior port phases are \(v_A=.455738292048\) and \(v_B=-.219974599377\). The three positive budget terms are `.305738292048`, `.319999534693`, and `.049975064684`. The ordinary echo advances relative to flat by `.010890459199` proper units but is still `.629109540801` after its own send. Both derived exterior polarities agree outside the support; the script checks the exterior potential and its first and second axial derivatives against the existing seed. All numerical RK stages stay beyond the matter radius, endpoint residuals are less than \(10^{-12}\), and doubling 64 to 128 RK4 steps changes phase budgets and proper elapsed by at most \(8.49\times 10^{-12}\) in the tested cases. Refinement difference is a diagnostic, not an interval-certified numerical error bound. The exact-phase veto is analytic and does not depend on the numerical search covering all rays.

Replay from the workspace with `OPENBLAS_NUM_THREADS=1`:

    python -B research-mission/annular-limit-verification/causal_phase_radar.py

The measured regression gate would be useful on a regular two-arm or other matched exterior proposal: calibrate endpoint phases from the same receiver reference, check global continuation or actual phase circulation, then test two independently chosen payloads. No coupled two-arm exterior, phase-monodromic connector, or causal return to an earlier station event was established here.
