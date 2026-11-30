
# CHRONOS-X · การทดสอบถัดไปที่ตัดสินแรงขับได้

**คำถามเดียว:** ผลของแรงขับจากเปลือก RN ที่ระบุ stress ได้ ทำให้หน้าคลื่นขาออกและกลับมาถึงนาฬิกาภายนอกเดิมเร็วขึ้นมากกว่าความคลาดเคลื่อนหรือไม่เมื่อรวมผลของสนามที่พยุงคอ?

เริ่มจาก **weak forced monopole** หนึ่งกรณีใน [source note](../chronos/chronos_next_drive/PRIMARY_DRIVE_RESEARCH.md). กำหนด matching worldtubes, physical shell displacement และ wavefront observer ใน asymptotic rest frame. Linearize รอบ positive-delay MMP control; โหมด field-line occupancy แต่ละทิศวัดใน common precursor state. สร้าง exterior electromagnetic/optical perturbation และ δ stress/δ current จาก mapping ตัวเดียวกัน ตรวจ \(\nabla T_{\rm total}=0\), Maxwell constraint, junction time normalization, retarded history และ dependence ต่อ gauge. ใช้ static analytic length variation และ fixed-loop response เป็น independent limit checks ไม่ถือว่าได้ 4D matching ผ่านโดยอัตโนมัติ.

คำนวณ signed completion interval \(\Delta\tau=\tau(\mathrm{รับ})-\tau(\mathrm{ส่ง})\) พร้อม error budget. ถ้า \(\sup|\delta\Delta\tau|+u<\Delta\tau_0\) ตลอดหน้าต่างของ drive นี้ ให้ปิด **เฉพาะ drive family**. ถ้า stress, support, numerical control หรือโดเมน EFT พังก่อน บอกว่าการทดสอบกรณีนั้นยังไม่ชี้ขาด. ถ้าพบ \(\Delta\tau<0\) เกินความไม่แน่นอน ให้ผู้ตรวจอิสระทวนก่อนย้ายจาก causal front ไปทดสอบถอดบิต 0/1 ที่เลือกหลังผลถูกปิดผนึกแบบไม่คัดย้อนหลัง.

ผลที่อาจเปลี่ยนลำดับคือแหล่งขับที่มี response จริงสูงกว่าขอบที่แบบจำลองย่อคาด หรือทฤษฎีสร้างคอ FGM ที่มีช่องกว้างยั่งยืนพร้อมแหล่งและจุดสังเกต. ใช้ผลในรอบนี้คุมสมมติฐาน แทนการเพิ่มค่า clock shift ใน simulation จนเลขติดลบ.

## ปิดส่วน comparator ภายนอกแล้ว

[Moving-shell front](../chronos/chronos_next_drive/MOVING_SHELL_FRONT.md) ให้ขอบแน่นอนสำหรับ echo ทรงกลมใน ordinary RN และแยกผลเฟสนาฬิกาออกจากเวลาของหน้าสัญญาณ ตัวตรวจอิสระพบว่าการย้ายสถานีเข้าไปภายในกลับเครื่องหมายของผลต่าง **ข้ามรอบ** ได้ จึงใช้เป็น negative control. สำหรับงานจับคู่ ให้ตรึง areal interfaces และนาฬิกาสถานีขณะคำนวณ \(\delta T_{ab},\delta J_a\) ของสนามเฟอร์มิออนจาก precursor เดียวกัน แล้วคำนวณผลรวมของ front โดยใช้ค่าจากภายนอกเป็น benchmark ไม่ใช้ค่าแทนเส้น field line จริง. หาก quench เปลี่ยน topology หรือสถานะก่อนจุดตัด causal ให้รายงานช่องว่างของวิธีคำนวณแยกจาก physical shutdown.

## จาก benchmark สนามสู่คำตอบที่ปาก

[retarded fermion forcing](../chronos/chronos_next_drive/FERMION_RETARDED_FORCING.md) ทดสอบส่วนแผนที่ขาเดียวและ quantum memory แล้ว ไม่พบ first-order enhancement สำหรับแรงขับช้าตัวอย่างใน frozen probe และพบว่าขอบนี้ใช้แทน nonlinear ไม่ได้. **การทดสอบลำดับถัดไป** แก้ method of steps ใน [สองปาก](../chronos/chronos_next_drive/TWO_MOUTH_FORCING_CONTRACT.md): รับข้อมูล \(\lambda_i,h_{i,l},J_i\) ที่ derive จาก tube/mass/current matching เดียวกัน, ตรวจ even/odd และ physical readout แยกจาก gauge, ใช้ finite drive ก่อนทดลองถือขับนาน. ความเค้นที่โตโดยที่เวลาหน้าสัญญาณยังบวกไม่ใช่การย้อนอดีต. หาก actuator/support work กำหนดไม่ได้ ให้ติดป้ายผลเป็น reduced comparator เท่านั้น.

[ผล finite pulse สองปาก](../chronos/chronos_next_drive/TWO_MOUTH_FINITE_PULSE.md) ปิดการทดสอบ timing-only สำหรับ \(J=0\) ในแบบจำลองหนึ่งวง. วิธี trapezoid มีรากโตเทียมซึ่งละลายเมื่อใช้สมการ continuous ไม่ใช่สัญญาณกายภาพ. **งานถัดไปที่ไม่ใช่การเพิ่มความละเอียด:** กำหนดคำตอบ matched tube และขอบ \(J\) จาก actuator/support และ Maxwell energy flux ใน [source audit](../chronos/chronos_next_drive/TUBE_SOURCE_MATCHING.md); ถ้ากำหนดไม่ได้ใน MMP ให้ทดสอบ trajectory ที่มีแหล่งระบุได้ใน FGM short-transit comparator และวัด front margin พร้อม choice/readout window. ทั้งสองทางใช้ตัวชี้วัด same-worldline ที่แยก bits ไม่ใช้การตัด \(J\) หรือค่าถึงเร็วขึ้นเป็นบทพิสูจน์ย้อนเวลา.

[FGM finite-radius budget](../chronos/chronos_next_drive/FGM_MATCHED_BUDGET.md) ให้ comparator ของขากลับจริงแบบคลาสสิกและขอบ positive affine impulse ต่อช่อง. [Spherical actuator](../chronos/chronos_next_drive/LOCAL_ACTUATOR_FLUX.md) ระบุ flux ที่ผิวได้เมื่อแหล่งปล่อยพัลส์มีสมการอนุรักษ์ แต่การยกเข้า JT/FGM ยังต้องแก้ state และ matching. **ทดสอบต่อ:** ตั้ง precursor สองเปลือกสมมาตร ขับ A แบบจำกัดเวลาแล้วคืน geometry สมมาตร. ตรวจ Israel/แรงค้ำและโพรบในเวลาเดียวกัน แล้วคำนวณ ray map ของสตริงซึ่งขนส่ง initial state พร้อมทั้ง Schwarzian และ image term. ให้คำนวณ quantum opening โดยตัดทิ้งกรณี flux/precursor ประกอบไม่ครบ; ไม่คงค่า HH เดิมในขณะที่ \(\kappa_A^{\rm ext}\ne\kappa_B^{\rm ext}\). เป้าตัดสินยังเป็นการรับบิตที่แยกกันได้ก่อนเลือกบน proper clock เดียว ไม่ใช่เวลาวนที่ลดลงจากฐาน.


## Pivot after the FGM local-state test

[FGM state test](../chronos/chronos_next_drive/FGM_CHIRAL_STATE.md) rules out enhancing complete integrated negativity by a conformal state change on the **fixed** quotient cylinder, but not reshaping a finite signal window. Derive the retarded endpoint kernel for both lifts from the same matched pulse and source. Include emitter and receiver boundary terms, angular response and reaction to the support. Test the exact full-generator limit, zero drive, and sampling outside the causal domain; where the actual stress weight is positive, compare against the cylinder QEI and evaluate state fluctuations. No insertion of a free clock offset; if matching fails, record theory validity separately from physical loss of traversability.


## Retarded receiver is now a regression, not a candidate time machine

[Benchmark](../chronos/chronos_next_drive/RETARDED_RECEIVER.md) incorporates source, flight, and the shared clock. It exhibits genuine local time advance from signed flux with positive total energy, and an exact positive-gap bound that rules out scaling this radial annulus to earlier receipt. Do not extrapolate the sharp sampler or sign-crossing amplitude into FGM. Next discriminator: use the fixed-clock spherical limit as a regression for a source-driven two-lift response with finite transverse support and physical emitter/receiver, including support and reaction. Retain same-precursor bit interventions; confirm all clock and flux calculations refer to the same observable, and distinguish the chiral noise proxy from a full 4D detector result.


## Replace the lossless scalar probe with a carrier-specific finite-window test

[Payload junction results](../chronos/chronos_next_drive/PAYLOAD_JUNCTION.md) give a conserved exterior benchmark and an exact weak-lapse energy envelope; do not equate gain with earlier receipt or a coherent-state mean cap with eventwise source control. Prioritize [Freivogel–Fumagalli–Tomašević §4.3](https://arxiv.org/html/2606.12528v2#S4.SS3) charged lowest-Landau-level carrier in MMP: construct a local finite-duration sender/receiver with a charge/phase reference, compute early distinguishability from its transmitted bandwidth, and send its stress/current through the same dynamical throat/support equations. Confirm a positive margin against backreaction (separate failure of weak description from actual closure) before testing two-mouth event order. Keep the FGM angular/source matching as a separate route; neither fixed MMP nor this exterior comparator supports a claim of earlier-than-choice receipt.


## LLL signal now has a conditional forward pass; test contact with the mouths

[Finite-window LLL benchmark](../chronos/chronos_next_drive/LLL_WINDOW.md) replaces an all-mode ideal decoder with a timed current meter, includes a deterministic mean JT response, and closes timing-only improvement for the symmetric cuts in that model. Next discriminator: build/derive a retarded transfer for a specified transverse aperture and compare partial orbital capture with the all-orbital flavor source. Include the charge reference, angular Maxwell modes, actuator/array stress and forward communication to one reader. The finite d result rules out using the short-distance clock budget blindly. Pass only if an energy/noise margin and a causally collectable bit survive; then test a source-driven global loop under common-precursor interventions. Preserve separate FGM angular route and alternative mechanisms.


## Solve the locality of the coupler before optimizing the aperture again

[LLL aperture audit](../chronos/chronos_next_drive/LLL_APERTURE.md) sets a physical filter: ordinary flavor-blind singlet readout cannot recover the previous antipodal bits, and angular near-throat advances are quantitatively irrelevant to a closed loop. Prioritize a covariant species reference or the exchange-even two-window code, with explicit support, source Ward work and the retarded particle–hole transfer of a specified exterior/contact model. Require a usable matched axis, deadline, and a margin against angular-channel loss and device backreaction. Preserve the alternative FGM/global dynamics route; aperture tuning alone is not a candidate for chronology violation.

## Track Ori reachability, not another local CTC marker

[Ori access gate](../chronos/chronos_next_drive/ORI_ACCESS_GATE.md) gives an exact-data starting family and identifies the initial trapped collar. First validate a smooth monotone profile and an LTB mass function; integrate against the analytic flat-dust characteristic to measure the numerical error. Classify termination as Schwarzschild escape/not escaped within regular controlled sector, shell crossing/focusing, or EXTENSION_INDETERMINATE; do not assign an exterior black hole from initial trapping alone. Then test Ori's own nonspherical route to weaker trapping using its exact constraints, and require a common-precursor controllable bit with a record on the receiver's earlier proper-clock event. Run a dual bound for the optimal monotone profile only if its compactness materially changes reachability. Keep the finite LLL meter as a forward benchmark until a 4D contact propagator and the portion of locally emitted stress that enters the throat are specified.


## Change the Ori inner matching, not the distant mass profile

The [LTB separator and trapped core test](../chronos/chronos_next_drive/ORI_LTB_SHIELD.md) cut off the original predictable Schwarzschild receiver for the smooth monotone spherical family. First test a replacement of the flat enclosing collar directly against the near-core constraints: with K=k0 h and dust at rest, require scalar curvature >= -6 k0^2, regular boundary jets/no hidden thin shell, and trace a genuine outward route rather than only reducing round compactness. The original toroidal core contains trapped tori, so an improved spherical matching screen is not in itself sufficient. Strongest positive timing calibration is the exact Fermi–Pizzocchero torus and Fermi's follow-up null analysis with invariant frequency ratio; the remaining test is independently chosen two pulse codewords to one detector under fixed boundary/extension rules. Do not transfer either model's matter assumptions to the other.


## Require a physical response before treating the Fermi ray as a channel

[Wave gate](../chronos/chronos_next_drive/FERMI_NULL_AND_WAVE.md): no-incoming-only has exterior-visible, past-decaying modes. First verify the projected stable-vs-retarded ambiguity or the outgoing resolvent pole with a converged axisymmetric elliptic calculation and explicitly state which preparation class excludes it; a future boundedness condition is not by itself a device. If there is an independently justified class, require two local pulses prepared identically before the choice, equal external state and rule, bounded stable response, and a common earlier detector window. Keep Fermi as geometric control if this fails. For positive dust, [Ori seam obstruction](../chronos/chronos_next_drive/ORI_COLLAR_OBSTRUCTION.md) disallows weak trapping via the radial diagonal circular seam. Any positive-dust redesign must first supply angular covariance beyond that reduction or a genuinely different junction, solve constraints with no hidden layer, then locate actual MOTSs and trace to the same exterior; do not perform another radial density sweep.


## Establish matter and finite-packet transfer for a separate two-mouth route

The [Fermi response gate](../chronos/chronos_next_drive/FERMI_RESPONSE_GATE.md) and [Maxwell proof](../chronos/chronos_next_drive/FERMI_MAXWELL_AXIS.md) distinguish branch-conditioned early output from an independent source intervention; do not count adding electromagnetic rays as progress toward physical control. Test the [FKZ separation between clock control and negative-tension support](FERMI_TO_PHYSICAL_CHANNEL.md). First construct or verify a finite-cross-section solution matching the original exterior and redshift holonomy, with conserved, specified stress model; estimate an observable first-pass pulse and bound lap-dependent transmission, detector delay, preparation and reaction. If the finite core cannot be specified, retain FKZ as a geometric control and prioritize a sourced, externally testable alternative. Keep the common finite-time state and same-clock earlier record as the acceptance criterion, and keep the goal active.

## Do not optimize the unforced FKZ collar

The [matched finite core](../chronos/FKZ_FINITE_CORE.md) rules out full WEC for every static orthogonal disk matched to its constant-lapse collar, and NEC in the ultrastatic subclass. The finite Maxwell packet is a forward control, separate from the prescribed time holonomy. Start any dynamical escape of this bound with specified matter action, actuator and matching, solving the momentum constraint as well as the Hamiltonian constraint; maximal data with the same narrow collar still fail nonnegative energy. For a free-scalar semiclassical alternative, fix renormalized gravity couplings and compute the product vacuum energy or an absolute QEI before coupled evolution. Neither a prescribed shift nor a large \(\lvert\mathrm{tr}\,\mathcal K\rvert\) alone is a viable route. Return to the same-clock bit test only for matched, controllable evolutions that pass their source gate.

