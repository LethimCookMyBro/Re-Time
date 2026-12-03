# CHRONOS-X · บันทึกรอบ affine clock และแหล่งขับ

30 พฤศจิกายน 2026 JST. รอบก่อน (ยืนยันจากโค้ด, archive, การทดสอบและหลักฐาน dashboard) เป็น **ความคืบหน้า**: ข้อคัดออกของริง, ทวน MMP สถิต, Maeda บนนาฬิกาปาก และ PTB จากข้อมูลวัดจริง. รอบนี้ตรวจว่าผลเวลา **บนสถานีภายนอกเรือนเดิม** ยังเปลี่ยนไปในทิศที่ต้องการไหม.

- [ผลหลัก](../chronos/DRIVEN_CLOCK_GATE.md): ทวน archive 3,648 จุด, 6 กรณี, fixed point ที่ขับและเกณฑ์ stress แบบมี derivation. ค่านาฬิกาปากที่ลดลงยืนยันได้ แต่ minimum ที่เก็บตัวอย่างบน affine exterior ไม่ลดลงในทุกกรณีที่ตรวจ.
- [แหล่งขับมวลบวก](../chronos/chronos_next_drive/PRIMARY_DRIVE_RESEARCH.md): วิเคราะห์ matching ใน RN annulus, โหมดรัศมีและ optical delay. จำกัดเฉพาะ source/length-only control, ไม่ได้แก้ coupled 4D.
- [ความเค้นจากเส้นสนามจริงใน static comparator](../chronos/chronos_next_drive/FROZEN_FIELDLINE_ENDPOINT.md): ทำ geometry endpoint แบบ uniform และทดสอบ quadrature อิสระ. การกระจายเส้นสนามลดกำลัง divergence ที่กำหนดไว้ แต่ไม่ได้สร้าง state แบบปิดวง.
- [สเปกตรัมลูปเดียว](../chronos/chronos_next_drive/UND_DRIVE_SPECTRUM.md) และ [โครงปิดหลายลูป](../chronos/chronos_next_drive/FIXED_LOOP_CONTINUUM.md): ตรวจทุกความถี่ของ **สมดุล** ภายใต้สมมติฐานรูปร่างและเวลาบินคงเดิม; ไม่เท่ากับความเสถียรของแรงขับตามเวลาหรือระบบสี่มิติ.
- [FGM finite-signal comparator](../chronos/chronos_next_drive/FINITE_SIGNAL_FGM.md): เงื่อนไขเวลาเลือก–รับ feature ล่าสุดในหน้าต่างเปิดคอ; ไม่อ้างว่าความยาวสัญลักษณ์มีค่าตายตัวทั่วไป.

ใช้ Deep Research แบบตรวจแหล่งปฐมภูมิและแยกทีม: source 4 มิติ, spectrum/renormalized stress, ทางเลือก FGM, independent endpoint review. สังเคราะห์และทวนแบบ anonymous โดยแยกคำแนะนำจากหลักฐาน. ไม่มีการทดลองใหม่กับฮาร์ดแวร์หรือการยิงสัญญาณผ่านรูหนอน. เป้าหมายหลักยัง active.

## รอบ moving-shell causal front

รอบก่อนเป็นความคืบหน้า: สร้างหลักฐานที่หักล้างการตีความว่าค่า Maeda บนนาฬิกาปากเป็นการลดเวลาที่สถานีภายนอก ตรึงข้อมูลดิบและทดสอบจริง รอบนี้ปิดส่วน optical comparator ที่อยู่ก่อนงานจับคู่ควอนตัม ไม่หยุดที่การเสนอขั้นตอน.

- [ข้อพิสูจน์และผลคำนวณ](../chronos/chronos_next_drive/MOVING_SHELL_FRONT.md) ให้ขอบสองด้านของ echo เมื่อสถานีอยู่นอกเปลือกตลอด ตัดแหล่ง time advance โดยตรงใน corridor ที่จับคู่ได้ โดยแยก RN มวลด้านในออกจาก RN มวลรวม.
- [prior art และผลทวนอิสระ](../chronos/chronos_next_drive/MOVING_SHELL_PRIOR_ART.md) กับผู้ตรวจสมการและผู้พยายามหาตัวอย่างโต้แย้งอีกสองคน สนับสนุนผลภายใต้สมมติฐานที่ระบุ และหากรณีที่ proper echo กับเวลาที่อนันต์เปลี่ยนคนละทิศได้ ไม่มีข้ออ้างว่าเป็นทฤษฎีบทใหม่หรือการอนุมัติด้วยเสียงโหวต.
- [PDF ต้นฉบับเพิ่ม 4 ฉบับ](../PAPER/shell-front/README.md) และ [หลักฐานทำซ้ำ](shell-front-verification/VERIFICATION.txt). ไม่มีการใช้เวลานาฬิกาในสองการทดลองแทน causal order ภายในการทดลองเดียว.

## รอบ shell-driven retarded fermions

รอบ moving-shell เป็น **ความคืบหน้า**: ยืนยันข้อพิสูจน์ optical comparator, ทดสอบแหล่ง dust และแยกเวลาที่สถานีออกจากเฟส. รอบนี้นำ junction เวลาเดินทางขาเดียวทั้งสองทิศไปขับ NS quantum state พร้อม prehistory เดียวกัน.

- [ผลหลัก](../chronos/chronos_next_drive/FERMION_RETARDED_FORCING.md): แรงขับช้าตัวอย่างมีขอบความเค้นอันดับหนึ่ง \(4.051\times10^{-16}|T_{\rm NS,0}|\) ตลอดเวลาในวงที่ตรึง geometry ส่วนอื่น. มี stress imbalance และทดสอบ time phases, Schwarzian exact derivative, fundamental/second harmonic แยกกัน.
- ผู้ตรวจอิสระแสดงตัวอย่าง nonlinear subharmonic ที่ล้มการอนุมาน all-time จาก linear nonresonance และยังมีเวลาวนบวกทุกเที่ยว. [สมการปิดสองปาก](../chronos/chronos_next_drive/TWO_MOUTH_FORCING_CONTRACT.md) ระบุ phase, gauge, JT constraint, steady control และ pole สังเคราะห์ที่ไม่ควรตัดเพียงดูความถี่.
- [prior art](../chronos/chronos_next_drive/FERMION_RETARDED_PRIOR_ART.md), [ต้นฉบับเพิ่ม 3 ฉบับ](../PAPER/fermion-forcing/README.md), [หลักฐานรัน](fermion-forcing-verification/VERIFICATION.txt). สามคนแยกค้นต้นฉบับ ทวนคณิตศาสตร์ และพยายามปิดสมการคู่ ไม่ใช่หลักฐานอิสระสามชุดสำหรับผลฟิสิกส์จริง. ไม่มีการทดลองฮาร์ดแวร์และยังไม่พบการรับบิตก่อนเลือก.

## รอบ finite-pulse สองปาก

รอบก่อนเป็น **ความคืบหน้า**: solver quantum probe จาก optical junction มีผลดิบทำซ้ำและแยก counterexample nonlinear. รอบนี้ใส่ feedback ของ JT ในแบบจำลองหนึ่งวง และวัดช่วงรับ–ส่งที่ผิวของปากเดียวกันโดยรวมความเปลี่ยนแปลงของอัตรานาฬิกา.

- [finite-pulse solver และผล](../chronos/chronos_next_drive/TWO_MOUTH_FINITE_PULSE.md): ช่วงเวลาเต็มต่ำสุดยังประมาณ 4.488. หน้าต่างและการใส่ shell timing เป็นจริงใน reduced equations; \(J=0\), การตรึงเส้นทางที่เหลือและการให้ probe กับเฟอร์มิออนใช้ขานอกเดียวกันยังเป็น proxy.
- วิธี time step แรกสร้างรากโตเทียม. ตรวจสมการลักษณะเชิงสัญลักษณ์และรากดิสครีต, เก็บ [ผลที่ปฏิเสธ](two-mouth-verification/REJECTED_TRAPEZOID.json), และใช้ Bromwich inversion ของสมการ continuous แทน. ผู้ตรวจอิสระทวน numerical artifact, phasor และ physical matching แยกกัน; ไม่ใช้คะแนนโหวตแทนการทวน.
- [source matching audit](../chronos/chronos_next_drive/TUBE_SOURCE_MATCHING.md), [ฉบับเต็มเพิ่ม 2 ฉบับ](../PAPER/two-mouth/README.md), [หลักฐานทดสอบ](two-mouth-verification/VERIFICATION.txt). มี sensitivity ต่อ flux ที่ยังไม่รู้และหลักเทียบ fast-light ที่ใช้ error rate ของบิต ไม่ใช่ค่าพีค.

## รอบ FGM กับแหล่งฟลักซ์ที่ระบุได้

รอบ finite-pulse สองปากเป็นความคืบหน้า: มี solver/ข้อทวนอิสระและพบว่า \(J\) เป็นข้อมูลสำคัญที่ยังไม่ได้จาก 4D. รอบนี้ทดสอบ FGM เป็นกลไกแข่งขันพร้อมเปิดทาง flux ไม่ใช่เพิ่มความละเอียดให้ผล \(J=0\).

- [FGM budget](../chronos/chronos_next_drive/FGM_MATCHED_BUDGET.md) คำนวณเส้นทางขากลับจาก exact Emparan–Teo และแยกผลจากช่องอันดับหนึ่ง. เส้นโค้งตัวอย่างเร็วกว่าเส้นตรงเล็กน้อย; ผล combined timing และ positive-pulse closure ยังจำกัดที่ comparator.
- [แหล่งปล่อยพัลส์ทรงกลม](../chronos/chronos_next_drive/LOCAL_ACTUATOR_FLUX.md) ให้ Brown–York flux จากมวลเดียวกับ lapse/geometry และทดสอบการชะลอสะท้อนบนสถานีเดิม. ยังไม่ใช่ JT charge ของ binary. ผู้ตรวจแยกคำนวณ optics, flux และ frozen-dwell obstruction พร้อมท้าทายสมมติฐานสมดุลเดิม.
- การถือ lapse ต่างกันและตรึง HH สองปากไว้พร้อมกันไม่ผ่าน stress regularity ใน CFT ที่ระบุ. ผลนี้เลือกการขับแบบสมมาตรที่ต้นและปลายเป็น candidate ต่อ ไม่ใช่ปิดทุกกลไก. [ฉบับเต็ม 3 ฉบับ](../PAPER/fgm-budget/README.md) · [หลักฐานทดสอบ](fgm-budget-verification/VERIFICATION.txt)


## FGM: finite Israel shell, chiral-state transport, and complete-affine bound

[Derivation, source comparison and numerical results](../chronos/chronos_next_drive/FGM_CHIRAL_STATE.md). Independent reviews checked shell stress/null matching, FGM affine and deck conventions, and causality/receiver interpretations. This focused three-role check is not a replacement for project-wide novelty review. The shell produces a static-normalized clock phase but is not a solved 4D driven wormhole. Full affine chiral energy cannot become more negative in the unmodified positive-energy quotient CFT, while partial energy can. The best result on the ingoing grid nominally reduces the frozen transit requirement by $8.376\times10^{-5}m_-$, compared with the earlier deficit $\sim626.82m_-$. The single-map deck extension fails a derivative match. Advance to a causal finite-endpoint kernel or explicit metric/support coupling; do not substitute the isolated clock phase for the FGM opening.


## Finite receiver: signed source, energy budget and positive exact gap

[Proper-time RN–Vaidya receiver benchmark](../chronos/chronos_next_drive/RETARDED_RECEIVER.md). Previous goal turn counted as progress: the fixed FGM chiral bound and finite gauge counterexample changed the test from an integrated stress to a retarded measured endpoint. Here a conserved compact chiral state difference, including the compensating stress, advances an exact same-station echo by $9.63\times10^{-6}M$ despite positive final mass change. Increasing the sample amplitude reverses the sign; its positive proper-clock interval remains bounded below by $20.1979M$. A finite source-energy bound and an explicit smooth chiral-stress noise proxy were also tested. Three independent checks (geometry, quantum/noise, and literature/numerics) agree on local advance versus baseline—not retrocausality. No full 4D scalar RSET, driven FGM, or detector was solved.


## Payload junction: energy gain does not remove the launch cap

[Exact crossing and conditional decoder](../chronos/chronos_next_drive/PAYLOAD_JUNCTION.md). Previous goal turn was progress: it tested the retarded same-station echo from a signed source and bounded proper receipt away from zero. This turn includes a finite-energy outgoing null shell, matches both streams by DTR/Ori, and proves relative lapse loading decreases between crossings and is continuous across them. Uniform weak drive permits amplification but cannot maintain finite exit energy as launch approaches the outer horizon. Verified the gain/arrival-Jacobian identity and a compact coherent-code energy-duration lower bound; neither the mean cap nor a thin dust shell is a per-trial quantum detector. New primary evidence for near-unit low-energy chiral carrier transmission in fixed MMP motivates changing carrier and a finite-band decoder test, not repeating the same spherical drive.


## First-pass LLL flavor channel with the same pulse's JT reaction

[Finite window and cut calculation](../chronos/chronos_next_drive/LLL_WINDOW.md). Previous turn counted as progress: DTR/Ori payload reaction and an explicit decoder resource changed the question from marker arrival to decodable signals. This turn constructs an ideal neutral species-difference chiral code, bounds finite-gate covariance including unequal loop lengths, and solves the monopole mean retarded JT constraints for the same nonzero stress. Using actual finite-separation stationarity changes the q=4096 sufficient-cut verdict; the higher q sample passes the conditional mean/spectral checks but still delays the matched signal tail. Three independent reviews checked the Weyl/receiver construction, the retarded solution, and flavor/LLL physics. Neither positive transmission nor the oscillator energy-tail bound establishes physical apparatus performance or chronology violation.


## Aperture, exact angular collar, and a symmetry gate for physical readout

[Projected aperture and angular Einstein–Maxwell results](../chronos/chronos_next_drive/LLL_APERTURE.md). Prior turn was progress: it changed the finite-separation JT budget and established a timed forward ideal meter. Here exact LLL projection distinguishes angular coupling strength from transmission; smoothing cuts its off-LLL operator defect while concentrating common stress. The exact mean-zero Kundt angular sector yields a universal static-cut return advance bound and has its own time function. The finite cap reduces array timing but cannot close the order-one causal gap. A new operational gate gives BER 50% to the previous antipodal code with exchange-blind apparatus, and a two-window invariant relative-code resource check prices one possible workaround, not a demonstrated coupler. Three independent checks cover spin-coherent projection, the Einstein–Maxwell residual, and local apparatus/reference conditions.

## Detector backaction and positive-dust chronology access

[Local pointer](../chronos/chronos_next_drive/LLL_LOCAL_METER.md) revises the prior ideal LLL result: the mean fits for the perfect contact at q=65,536 but the sufficient 1% oscillator tail does not (598.775 vs 294.468); realistic collection and group delay have not been derived. [Ori access](../chronos/chronos_next_drive/ORI_ACCESS_GATE.md) is an independent GR branch. For the original monotone interpolation, the exact positive-density inequality and regular L give alpha > 4.7978646 and initial compactness > 30.69267. Local null winding and trapped surfaces were known; the calculation quantifies them without Eq. (22)'s sufficient derivative-norm recipe. Conditional trapped-exterior propagation is not a global event-horizon verdict. No early record on either branch.

Independent Council checks: local-meter audit derived the CCR disturbance and flagged regulator-dependent shear; retarded-contact audit supplied a causal model and a guard/fourth-order response cutoff, rejecting inference from unit transmission; GR portfolio audit independently checked the original matching equations, tightened the bound and flagged conditional rather than global access. Their objections fixed the scope of the reported claims. Prior-art cross-check found Lock's existing local return calculation, Hu's linearized curvature result, and Xavier's distinct but not fully globally matched core. Prioritize Ori nonlinear access over further aperture tuning because it can actually separate an interior loop from receipt at a receiver; keep FGM independently until supported dynamics are specified.


## A predictable exterior separator, not just a trapped marker (Ori)

Previous goal turn counted as progress: it incorporated local receiver backaction and established conditional geometric bounds for Ori. This turn used the exact classical LTB exterior compatible with Ori's initial conditions, a smooth two-scale nonnegative density profile, and nonincreasing mean density to eliminate shell crossing before focusing. [Ori LTB shield](../chronos/chronos_next_drive/ORI_LTB_SHIELD.md) separates the backward null separator at the original Schwarzschild end from the reference outgoing front ending at focus. The separator lies outside the common exterior cut in four profiles and the analytic sign argument guarantees the cut in the stated regular class. Initial vacuum core tori are also trapped: replacing only the external blob does not remove them, but this observation is not a global statement about arbitrary extensions. Fermi's exact negative-density metric serves only as a positive timing control; Fermi's 2019 follow-up already studies null and frequency return.

Council (five independent Codex lenses, two anonymized peer reviews; model diversity not established): the expansionist and outsider favored a near-core matching redesign after the rejected exterior-only variants; the contrarian and first-principles analyses prioritized proving the shared domain/barrier, not extrapolating the reference front; the executor preferred calibrating the positive same-clock geometry before interpreting any new ray. Reviewers independently rejected using persistent tori, local 2M/R, or a first singularity as a global claim, and the prior-art check found Fermi 2019. Verdict: preserve the LTB separator as a negative control, run the near-core constraint feasibility check, and use Fermi only as a kinematic control. Actual send/receive in a single coherent extension remains the acceptance test.


## A collar no-go and the gap from rays to a unique field response

Previous goal turn was progress: it computed the LTB causal separator and identified why a distant spherical mass change cannot reach the original receiver. This turn tested the next specific design. [Ori collar obstruction](../chronos/chronos_next_drive/ORI_COLLAR_OBSTRUCTION.md) derives a contradiction between the averaged torus seam and an untrapped enclosing round open-FLRW sphere under nonnegative dust; radial diagonal extrinsic-curvature adjustments under DEC still fail. A local positive-dust variance example identifies a genuine loophole in the averaged inequality, not a matched escaping solution.

[Fermi null/wave audit](../chronos/chronos_next_drive/FERMI_NULL_AND_WAVE.md) confirms a strict planar interval and 27 off-plane fixed-patch samples in a wider variant of the exact negative-energy metric. That benchmark is not an actual carrier experiment. Independent deductions found an axisymmetric scalar spectral sign crossing (and higher min–max crossings): no-incoming radiation and past quiescence alone do not fix what the receiver sees, even with zero source. Bachelot is precedent for other backgrounds, not a discovery of the general mechanism here. Fermi's own 2019 paper already included rays and frequency shift and raised the propagator as open. The optional future-bounded projected kernel has a pre-source tail by its boundary choice, which is not proof of independent signaling.

Council: four independent Codex subagent analyses (construction, skeptical curvature/DEC, field/ray research, executor) and one anonymous peer review; remaining outsider pass was main-chat synthesis, no model-diversity claim. Main disagreement was whether to prioritize an exotic field test for early falsification or classical positive-dust initial data. Peer independently checked both analytic signs and caught one test-only unpack error, repaired and rerun. Decision: stop widening rays or retuning radial collar parameters; require a justified physical preparation class and test uniform field stability or pursue geometry outside the proved DEC ansatz with an actual exterior acceptance gate.


## Exit audit: exterior scalar pole, a selected two-sided channel, and Maxwell growth

Previous goal turn was progress: it excluded the circular Ori collar and narrowed Fermi to a field preparation question. This turn [resolved the scalar first crossing](../chronos/chronos_next_drive/FERMI_RESPONSE_GATE.md) on two metric profiles, separately varied grid and box for wide case, verified source/detector coupling by a forced solve, and compared identical-support ± pulses under two response prescriptions. An analytic outgoing resolvent plus unbounded physical growing rates excludes a generic finite-advance/exponentially bounded full response in its stated class. A two-sided future-bounded spectral prescription nevertheless produces genuine early exterior scalar field differences, and cannot be counted as a controllable bit from identical finite-time preparation. No-incoming-only leaves even a finite vector of generic detector samples adjustable by homogeneous modes.

The [separate Maxwell proof](../chronos/chronos_next_drive/FERMI_MAXWELL_AXIS.md) uses regular mixed flux, elliptic Fredholm inversion, and compact-resolvent comparison; the physical complex field, not just a potential gauge mode, has infinitely many real growing rates on this fixed metric. A two-sided Maxwell pulse comparator is analytic and conditional, not a hardware or Maxwell numerical test. Practical selector, self-consistent metric preparation, and backreaction remain missing. Bachelot gives related scalar resonances in a different metric; no claim of exhaustive novelty.

Council: three independent Codex analyses (operator/receiver, Maxwell, alternative families) plus a separate read-only proof review; other perspectives integrated in main chat, no claim of model diversity. Alternatives were independently checked against [the path forward](FERMI_TO_PHYSICAL_CHANNEL.md), including actually deriving the coordinate removal for Xavier's displayed example and rechecking MMP's stationary energy inequality. Decision: demote additional fixed-background Fermi pulse scans to controls. Advance FKZ only through finite-cross-section source/matching and per-lap response; retain the MMP long-throat obstruction and do not graft uncomputed matter models.

## FKZ: finite ring core, profile-independent matter gate, and one-pass Maxwell control

[Derivations, gap update and Council](../chronos/FKZ_FINITE_CORE.md) · [numerical replay](../chronos/results/fkz_finite_core.json). The exact \(C^\infty\) cap joins the unforced FKZ flat collar. Three independent analyses and an anonymized skeptical review separated geometry regularity, matter admissibility and transmission. The review strengthened the static no-go from a narrow tube to every \(0<R<a\) with constant collar lapse and zero shift, using a vanishing integrated axial-null contraction. The dynamical necessary bound on the trace of the extrinsic curvature does not solve any constraint evolution. The curved difference-QEI retains an explicit reference energy, and the independently sourced Maxwell pulse in the chronal seed and earlier guided curve in a prescribed separate metric do not jointly demonstrate backward signaling. Local PDF copies are archived separately from website data.

## FKZ: canonical source admits a forward control; vacuum-collar and scalar-source gates tightened

[Source equations, calculations and Council](../chronos/chronos_next_drive/FKZ_PRODUCT_SOURCE.md). A detachable exact full vacuum collar forces a local initial-data DEC defect by positive-mass rigidity, even if the cap is not maximal. With different extrinsic curvature, we constructed exact canonical classical-scalar data on the same spatial cap, including a smooth localization to complete positive-ADM ends. Local Einstein–scalar uniqueness gives an expanding axial flight of 7.45834 ns, not a prescribed metric holonomy; the contracting comparator has a 1.412 mm FLRW comoving range, and the localized contracting example has a vacuum Schwarzschild separator before the predictable exterior. The independent quantum calculation on the **static** product patch removes finite curvature-squared dependence by projecting \(D=\rho-p_H\); the clamped-sampler difference-QEI requires roughly \(3.43\times10^{61}\) minimal free scalar species as a necessary bound at this geometry. Numerical replay and reference hashes preserved. The checkpoint on GitHub was prior concrete progress; the new calculation is a separate local continuation, not a new push or the completion of the goal.

## MRV: physical-frame characteristic shortcut, no stationary chronology violation

[Derivation, primary sources and limits](../chronos/chronos_next_drive/BH_SIGNAL_GATE.md) · [replay data](../chronos/chronos_next_drive/bh_signal_gate_results.json). Three independent analyses resolved a factor-four determinant mismatch by reducing the time kinetic terms and cross-checking the full angular matrices, rather than accepting a product of printed speed coefficients. The regular principal model has a circular angular ray and a finite same-exterior antipodal shortcut: at R=20τ, the characteristic takes 39.49019767 τ/c versus a Euclidean-projection lower bound 40.00000000 τ/c for all matter-light routes. It gains no axial advantage, and all tested future carriers increase the common stationary t. A conserved-stress principal overlap is nonzero for the circular ray, but compact-source transmission, nonlinear interaction cutoff, and the absence of tachyons have not been proved. Move the backward-bit effort to a model with an explicit time-dependent source and a full round-trip proper-clock test.



## FGM: same-source causal precursor and an affine cancellation gate

The prior goal run made progress on the common-source RN–Vaidya precursor; the separate GitHub checkpoint 2c78cf0 preserved that code and replay. The outer station receives one echo 0.022633717 M earlier than its undriven control but still 38.702304573 M after its own emission. A frozen RN separatrix measurement does not establish closure or past signaling in the two-mouth geometry.

[Derivation, prior-art comparison, and Council](../chronos/chronos_next_drive/FGM_CAUSAL_QEI.md) · [replay](../chronos/chronos_next_drive/fgm_causal_qei_results.json). An all-state affine-line CFT inequality, applied to the actual proper-time reservoir pulse, gives a causal common-history witness for positive cumulative focusing before the end of the pulse: at Gc/M²=10⁻⁸ and vanishing line-reference chiral flux, some prefix has at least 0.00484832738 M of residual geometric impulse. The tested sampler requires Gc/M²≥0.325487923 for all-prefix cancellation, rather than a claim that any retrospective or terminal compensation fails. Separately, on fixed FGM quotient vacuum, a compact-return delay-only projective map cannot improve the positive-half affine energy nonperturbatively. Independent junction analysis rules out leaving the far collar in electrovac if a conserved positive probe reaches it unabsorbed. Finite-cutoff JT permits a prescribed one-way shortcut but not an earlier same-clock return; the critical open part remains dynamic two-mouth matching.


## Retarded outgoing RN–Vaidya test: response on both sides and finite pulse tolerance

The preceding goal turn was progress: its affine QEI screen narrowed a possible compensation route and showed why a far clock lapse by itself was not a valid junction. [Transparent matched-shell comparator](../chronos/chronos_next_drive/TRANSPARENT_VAIDYA.md) now makes the exit mass respond to the same exact neutral incoming bulk pulse. The Israel equations, angular constraint, independently integrated first law and normal balance are checked. At Q/M=.99999 and initial R/M=1.15, the seed is radially linearly stable under the assumed exotic EOS. Across the .0006M pulse the shell stays untrapped up to s=24M; an A–B–A passive-probe echo at v=13M takes +15.852792456M on A's own proper clock. With .001M the moving shell reaches a marginal sphere at s=14.545011939M while a fixed cut at the initial radius would stay timelike. This is a local crossing, not a claim of a future event horizon. The same-time function proof rules out earlier records throughout the compatible regular two-ended domain, including driven times. Replay, references and resource limits are preserved; pulse energy does not make the exotic shell physical.

Next matter: independent peer review caught an off-domain extrapolation for an artificially late input; the outgoing ray is now bounded by the evolved seam clock and a regression covers it. A same-exterior extension must match both mouths on a common constraint solution and place a finite emitter with conservation. A direct stationary-to-accelerated Born-rigid spherical seam fails induced metric matching already at the worldtube scalar, before any quantum energy estimate.


## FGM paired constraint data: nonlocal dose versus a confined reservoir perturbation

The previous goal turn made progress by closing the dynamical pressure and outgoing mass junction on a two-ended thin-shell comparator with a common causal time. [FGM paired constraints](../chronos/chronos_next_drive/FGM_PAIRED_CONSTRAINT.md) now use the actual classical two-rod Weyl dihole, fixed conical deficits and both deck-related throat faces. The nonlinear Einstein–Maxwell initial constraint solve on a finite box for a positive neutral source at one physical mouth produces a nonzero remote response, larger marked throat area, and opposite signed normal changes; independent Neumann conditions would correspond to the wrong physical source pairing. The separate static-lapse Green check converges on fixed box; absolute long-distance shape remains sensitive to the box. No horizon displacement or optical lapse is inferred.

A second construction changes only the positive reservoir profiles locally from the solved initial data. The exact conformal inversion leaves both collar germs and both asymptotic data (if extended with common exterior) fixed, with signed density difference but both profiles nonnegative. The checked finite-volume example leaves the outer boundary and both marked seams fixed and changes total proper rest mass slightly. This is the better input class for a local finite-boundary actuator. It is not a switch from a common prior physical history by itself and does not create an earlier signal.

A two-bump continuation in that same positive reservoir holds total rest mass as well as the exterior fixed: numerical Δmass 7.62E-21 m, with varying local matter. The compact-support mass-functional derivative and implicit-function argument justify the corresponding small-amplitude continuum possibility. Still an initial-data statement.


## FGM axial retardation: angular channel without a first-order meridional clock shift

The preceding goal turn progressed by finding paired positive-rest-mass initial data with the same collar germs and an exactly compensated total mass, not a post-choice evolution. [Retarded axial Einstein–Maxwell comparator](../chronos/chronos_next_drive/FGM_AXIAL_RETARDED.md) now evolves an explicitly conserved compact counter-torque on the exact static electric dihole exterior. The charge-coupled axial wave model produces a nonzero twist and electromagnetic response at the far exterior detector; reflected drives exchange signs at equal energy. The angular ribbon observable is 5.40549e-8 rad in the fine grid. No lapse was prescribed. Off-axis domain padding and a separate temporal-gauge Stokes check support the results, while the threshold time is not a continuum front or a physical bit.

The full fibre decomposition proves the restriction that matters for the project: at fixed base metric every causal path projects to a base causal path, and zero-angular-momentum light has the same base null trajectory and no meridional proper-time shift at first order. A nonzero angular response, gyroscope shift or winding Sagnac differential therefore does not validate a clock offset at either FGM mouth. Preserve this exterior comparator; the next advance must compute a conserved parity-even source or the induced second-order base and quantum response with paired collars. No cross-throat or hardware transit was computed.


## Polar radar: relational advance with two positive total stresses; curved transplant rejected

The previous goal turn made progress by separating an actual retarded axial curvature signal from a nonexistent first-order meridional timing response. [Polar radar](../chronos/chronos_next_drive/POLAR_RADAR.md) now computes the even sector's operational timing on a finite conserved quadrupole in weak-field GR. A compact superpotential provides source mass redistribution, momentum and internal stress; both signed controls over one common reservoir satisfy a sufficient strict flat DEC bound. The exact finite-source kernel, full Lorenz formula (motion, clock and two legs) and radial curvature formula agree. At the reference emission t=10, the light-only term is +7.79870e-8 while the same-clock interval change is -1.86625e-7; a weak-field driven round trip remains +8.038157463 in model units. Prefront control is unchanged, later clock/mirror displacement can remain after the metric pulse leaves, and finite-source leading radiation must be paid from a reservoir at second order.

The calculation is not a matched dihole evolution. Naive densitized transfer of the Cartesian flat source to the actual FGM exterior leaves nonzero connection-force residual at the source center. This is a concrete reason not to use the verified flat delta as an adjustable throat lapse or import the flat curvature integral to a curved seed. The next real timing result requires a covariantly conserved source and induced base metric on that seed, plus both physical mouth/event maps.


## FGM scalar ports: a curved conserved field and a directionally dark phase

The previous goal turn progressed with a relational same-clock polar response in flat linear GR and a nonzero covariant conservation defect for its naive FGM transplant. [Scalar ports on the classical FGM exterior](../chronos/chronos_next_drive/FGM_SCALAR_PORTS.md) now solve the on-shell neutral Klein–Gordon equation with two physical face-fitted finite ports on the exact Weyl background. Both sign commands have equal numerical Killing work. The reflected odd field has exactly zero Tkk on the chosen equatorial null ray, while its local energy density can be nonzero through the transverse gradient. The even branch gives I=2.71032e-7 at h=.05, relative step sensitivity about 6.3%, and neither branch has negative Tkk. This is directional suppression of positive focusing, not a scalar contribution that opens the wormhole or a metric readout. An independently integrated baseline ray and an independent direct three-field run verify the proxy. Finite gate energy contrast is not a converged decoder margin.

The scalar stress is conserved in the bulk by its action; the port remains ideal. Equal injected scalar Killing work does not solve the holding force, local battery cost, coupled Einstein–Maxwell matter or quantum support. With the usual fixed-state FGM positive angular response, either scalar choice can at most reduce positive closure relative to the other; neither exceeds the undriven opening. Keep the horizon characteristic matching and same-clock causal acceptance gates separate.

## RN scalar phases: the affine horizon budget does not order finite clock echoes

[RN scalar horizon and finite radar](../chronos/chronos_next_drive/RN_SCALAR_HORIZON.md) extends the ideal fixed FGM-exterior ports with freely evolved canonical Cauchy packets and a horizon-regular spherical RN comparator. Disjoint initial supports make the complete stress tensors and the leading gravitational constraints identical for the two sign preparations; the scalar data themselves differ. An outgoing reference backscatters into an ingoing pulse. The leading metric is reconstructed from both the mass and lapse constraints, and an ideal mirror returns an echo to the same finite station clock.

At fixed initial energy, the plus phase has less positive affine loading by 2.39141e-7 M and less absorbed mass by 2.69655e-7 M, but its leading echo at seed emission v=11 M takes 4.42157e-6 M longer than the minus phase. Both take >8.838 M, later than both emission and the blank echo. The differential sign persists on four grids, with the fine station mass closure residual 0.184% of input energy. A bounded regular ingoing EF slab has a common increasing time: this is a forward control, not evidence of chronology violation. It rules out using the affine horizon proxy to rank finite clock returns in general even in the spherical model. No FGM matching, late command, or universal no-go has been shown.

## FGM source closure: phase transfer with reaction and no driven local wall

The [dynamical two-field FGM model](../chronos/chronos_next_drive/FGM_DYNAMICAL_SOURCE.md) uses the exact classical Weyl exterior and a nonnegative local coupled potential. Both fields evolve, so their combined stress is conserved on shell and the exchange ledger includes the reaction absent from the old Dirichlet source. Disjoint compact data give the two phases the same pointwise initial stress, but not the same field state. On the fine grid, total Killing energy drift is 7.22e-5 and the signed gated receiver-density contrast is -1.53638e-9, with its sign stable on four grids. The independent tangent solve matches the weak-coupling density trace to 3.72e-6 relative. No detector contrast occurs when either the coupling or the common reference is absent. Halving field amplitude reduces the gate by approximately 8 while reducing initial energy by about 4.

This qualifies a parity-even source input, not an aperture gain or a late command. In this source class each branch has nonnegative added null stress, and the stress contrast is not a metric clock difference. Put the next aperture effort into an explicitly locally coupled retarded quantum response with fixed bundle/precursor, rather than further optimising classical phase amplitude.

The same note (§4) eliminates a specific direct quantum candidate at linear order: on the fixed free cylinder in the derivative vacuum sector, an isotropic local kinetic modulation couples as :J_+J_-:, and either null-stress chiral commutator has an unpaired opposite current with zero expectation. This is a nonlocal first-order kill test outside the support, not the result for second order, contact terms, a changed metric, or the complete averaged null energy.

## FGM stiffness at second order: a causal negative prefix, a nonnegative whole lift

[Fixed FGM worldsheet response](../chronos/chronos_next_drive/FGM_STIFFNESS_RESPONSE.md) evolves a compact isotropic kinetic pulse from the original quotient free vacuum. Retarded characteristics, symmetric point splitting with the contact term, and independent canonical Bogoliubov evolution give the same sign: at \(q=1.025\) the affine prefix coefficient times \(L\) is \(-5.36850\), while the causally evaluated whole positive half is \(+1.33357\). The other half is causally blind, and extrapolating the final free state backward would instead give \(+1.42567\) over the full lift. The negative mean survives a smooth window, but its differential relative to that window's per-polarization vacuum RMS at \(\epsilon=.005\) is only \(1.94\times10^{-5}\).

For any smooth compact single-diamond pump in this sector, causal taper, the positive vacuum-subtracted Möbius generator, and an exact positive superposition of its shifted prefix weights prove nonnegative live full-lift change at order \(\epsilon^2\). This is not a general chronology no-go. The finite negative prefix is a target waveform, not a gravitational shift or a bit sent into the past; the coefficient source is externally imposed and its apparatus stress is absent.

## The negative prefix meets an actual proper clock in the spherical receiving chart

[FGM finite collar window](../chronos/chronos_next_drive/FGM_COLLAR_WINDOW.md) now propagates the prior quantum waveform as a covariantly conserved signed spherical null-dust proxy in exact fixed-Q Vaidya. Both branches use a common presource outgoing ray and receiver epoch. The negative affine prefix at q=1.025 raises the outgoing radial slope but still moves the ray inward versus baseline. A second test observer at q≈1.10 has a coordinate advance of -1.03250e-4 M but a positive proper delay +1.65563e-10 M after counting its lapse. Both close receivers intercept before the affine repayment root q=1.109807 and have positive proper delay. A predeclared outer receiver at 2.10 M intercepts after the full waveform and delays +6.66258e-4 M.

The early areal band shrinks as Gc/r+ for the aperture-scaled family; a neutral self-supporting static RN/RN shell with fixed charge instead requires R≥2.0262087348 M for DEC in the zero-load limit at Q=.8. The weak-coupling far delay limit only persists when the launch is moved toward the horizon as coupling shrinks. Holding launch and receiver fixed makes the proper delay vanish proportionally in the recorded scan. None of these results fixes the angular solution, actuator, near-extremal double scaling, or same-clock return.

## A closed static Casimir cavity, with both matching layers and one end-to-end clock

[Two-ended semiclassical cavity](../chronos/chronos_next_drive/SEMICLASSICAL_CAVITY.md) replaces the receiving-side horizon proxy with a different, self-consistent static reduced model: Einstein–Maxwell in spherical symmetry plus genuine 2D conformal matter in an ideal Dirichlet strip. The strip Casimir coefficient is tied to the optical distance of its two walls. A common RN mass outside each wall is allowed with a positive total Israel layer and P/sigma=.939014 at g/Q^2=.8. Normal force and the complete radial ANE, including the two positive layers and the electrovac exteriors, pass independent normalization checks. A minimally interacting transparent test ray makes a forward round trip of 56.7697634 |Q| on the station clock at R=3|Q|.

There is an exact material obstruction for regular symmetric profiles whose full half-collar remains r≤2|Q|/sqrt(3): the radial combination r a−2b enters the positive branch, excluding a neutral static DEC layer. This includes the fixed-k weak near-extremal limit. The positive witness requires strong mean-field backreaction, ideal mirrors and a stipulated renormalized total surface tensor; neither material reflectivity/stability nor a shared exterior or time-shift actuator is solved. It is forward traversability of this reduced two-ended model, not an earlier-bit mechanism.

## Finite-transmission cavity: the static match survives, the isolated-mirror identification does not

[Transmitting cavity](../chronos/chronos_next_drive/TRANSPARENT_CAVITY.md) uses one reduced theory with two covariant delta defects, the whole optical line, and the same static Killing vacuum. The Casimir pressure fixes the optical wall equation; the wall energy also contains a finite (negative) interaction contribution after subtracting the isolated mirrors. Exterior Polyakov polarization is solved rather than discarded. A stipulated renormalized pressure-bearing material EOS calibrated once at the opaque witness gives static matches at five finite couplings. At lambda |Q|=8, both total and material DEC margins are positive, and the forward same-clock echo is 66.098308648 |Q|. Junction constraints rule out a nonnegative pressureless wall in the outward positive-mean-lapse-gradient branch. Two weaker trials are not bracketed, not excluded.

The isolated flat no-recoil passivity test fails **if** the radial response mass is identified with the total Israel rest energy: at lambda |Q|=8, even the conservative band lower bound is 4.67 times that budget, with an analytic exact flat-band ratio 15.81. This does not compute the actual coupled radial inertia or stability and is distinct from static self-energy renormalization. The global static time is strictly increasing on future causal curves. No earlier bit or physically shared exterior is demonstrated.

## A rotating GR route with earlier geometric arrival, and a nonconical end cost

The preceding goal turn made progress: it found a transmissive static cavity and isolated-wall inertia constraint but no common return. [Class III return](../chronos/chronos_next_drive/VAN_STOCKUM_RETURN.md) tests a different source in GR. A 4D radially parallel angular null flux excludes matching supercritical van Stockum dust to a growing conical end with NEC in the stationary z-orthogonal symmetry class. A locally flat nonconical Rindler times circle end has the other sign of extrinsic curvature and admits an open Israel DEC window. At w=.65 and post-band phase .02, scaled acceleration .07 gives margin .085. The matched exterior station at x=R has a future-directed path via the vacuum annulus giving -293.017800163 R/c on its own clock. Both angular phase and time orientation were checked independently. This is the geometric sign, not independently selectable information, and not an isolated finite or preparable source. The path uses timelike test carriers/guides and no apparatus stress; the shell is not a dynamical material.

## An orbit-space exclusion for finite rotating matter with ordinary boundaries

The previous turn was progress: the exact Class III/Rindler DEC junction gave a geometric earlier same-clock path, but not a finite source. [Finite cone gate](../chronos/chronos_next_drive/FINITE_CONE_GATE.md) now allows both meridional coordinates. The null directions of a stationary circular 4D Killing block satisfy signed elliptic equations. With NEC, a causal enclosing orbit boundary, regular connected axis and ordinary asymptotic end, the maximum principle makes the common t temporal. Thus no regular stationary circular NEC completion of that kind can retain the earlier return, even with axial variation and allowed regular NEC shells. This is a restricted classical theorem, not a statement about all GR formation or Hawking's conjecture.

Kerr's ergoregion, the infinite Class III vacuum and the singular Bonnor dust independently test the curvature normalization and boundary assumptions. A softened Bonnor core has a negative null contraction even when its axial circles are all spacelike. A separate torsion-line-free Bonnor–Ward control reaches the same AF clock earlier, with analytic as well as numerical sign, but keeps two point singularities. Genuine noncircular orbital twist adds a positive term to Ricci that NEC alone does not bound in the cone equation; the weighted clearance gate specifies what a conserved meridional source would have to supply.

## Source the noncircular twist: real positive timing, not a past-return margin

The previous turn was progress: exact circular finite-source obstruction and a source budget for noncircular motion. [Meridional circulation](../chronos/chronos_next_drive/MERIDIONAL_TWIST.md) converts Birkl's published energy stream exactly to Q_t=16*pi*psi (reference amplitude .00373537945 in geometric units); it is not the baryon stream. A coupled leading-order Euler/mixed-Einstein mode on a calibrated Gamma=2 TOV star is independently reproduced in the transfield eigenvalue and constant-drive controls. It is not an exact GRNS replication: the published velocity mean is not reproduced and second-order matter/geometry is omitted. Maximum sampled twist/matter source ratio is 5.069e-5; even a global envelope on the represented profile is .002353, with temporal t for the reconstructed metric. An explicit meridional same-clock optical contour has a nonzero .369070283 us direction difference and a +151.636547560 us faster return. Exact axial and nonaxial guards distinguish a time ordering change from directional timing.


## Finite counter-moving null annuli: separate holonomy, trapping and chronology

[Derivation and parameter scan](../chronos/chronos_next_drive/FINITE_LOOP_SHOCK.md): starting from positive-energy incoming pp shocks, the exact Eardley–Giddings matching extends to radial annuli that are wholly inside the seam. In the simply connected full-support disk class, strictly disjoint rings admit such a seam for some offset iff S/R_out > 2.533221348061303, where S=4GE/c^4 for either equal wave. Extended-source independent quadrature gives normal-product residual 1.24e-14 in an explicit disjoint case. A separate test yields hyperbolic based ribbon trace 5.717617659 even beyond the full-support point impact cap; the regular incoming chart nevertheless has a temporal function. Neither local holonomy nor the absence of this selected surface is a positive chronology result. The interaction region and the same-clock return remain uncalculated. This is an exact incoming characteristic model, not a boosted Einstein–Abelian–Higgs convergence result.


## Finite smooth overlap: genuine curvature blowup and a sharp same-clock echo cutoff

[Smooth two-stream overlap](../chronos/chronos_next_drive/SMOOTH_NULL_OVERLAP.md) is an exact nonlinear, separately conserved positive null-dust control after intersection, with smooth longitudinal pulses and a finite flat-top transverse preparation patch. Analytic past-cone aperture bounds include the incoming arms to a local spacelike slice, not just characteristic axes. At kappa=.40, .45 the Kasner vacuum tail ends at proper times 1.356529981 and 1.263564756 in pulse-width units; at .85 curvature diverges while both pulses are on (0.912313775 proper units). Compact strict trapped spheres before the vacuum-tail singularity fit within the causal patch of a 14-width flat-top preparation. At .40, a transverse mirror at 75% of the exact cutoff gives +0.339171433 on the same clock, and no return at or beyond the cutoff within this causal region. Classical local geometry is temporal throughout the regular patch. No global AF initial-data completion, finite annulus/vortex collision, event horizon or earlier bit is established.


## Polarized vacuum inside finite annular hollows: regularity versus causal aperture

[Polarized annular core](../chronos/chronos_next_drive/POLARIZED_ANNULAR_CORE.md) embeds exact vacuum quadrupolar incoming data in positive finite annular sources. For smooth fixed-sign tides, an integrated Rosen inequality gives Abel density >1 before the individual fold and aligned two-stream k>2; the opposite symmetric center k=0 has divergent Kasner curvature as well. The causal past aperture remains bounded at these nonflat Kasner centers, conditional on matched initial data. A different smooth signed tidal profile constructed by inverse Abel plus the vacuum constraint gives an exact open k=1 plateau and analytic Milne extension in the ideal infinite plane solution. An actual shrinking-axis null ray needs transverse aperture at least J log(F0/epsilon), so no fixed finite bore guarantees that extension from its core data. Detuning k=1+eta makes the full transverse power integral finite but scales as 4/eta^2. No off-axis collision, global exterior, chronology violation or earlier bit was demonstrated. This is a discrimination between local regularity and finite-data predictability, not a finite-beam no-go theorem.


## Same-core, same-exterior annuli and the first causal influence of the edge

[Edge causal gate](../chronos/chronos_next_drive/EDGE_CAUSAL_GATE.md) gives exact positive incoming pairs H±=H0±eta b(u)g(r) with compact support of their metric difference in the matter shell, unchanged core, net energy and exterior field, and different normalized incoming Ruu. In the actual nonflat polarized plane comparator, an analytic off-axis penalty (C F0^4=0.031013 < 4) proves the diagonal ray is earliest from the specified edge. For F0=.01 and Y/J=2 it reaches the center when 0.135342171968 of the ideal clock duration remains; it is not a forecast of post-edge evolution or an arrival from an unspecified annular location. In an explicitly separate unquotiented flat Milne control, two positive side pulses with finite core radius 5 produce curvature blowup at elapsed 0.970751449 while a single pulse is regular at the common reference reading 1. The histories share their prepared central data, not their entire Cauchy data, so this is not independently chosen past information. Full nonlinear annular overlap and exterior clock access remain open.


## Retarded 2PM dynamics of the actual positive matched annular pair

[Annular 2PM](../chronos/chronos_next_drive/ANNULAR_2PM.md) computes coupled post-collision dynamics at second post-Minkowskian order (not a Milne substitute and not the full nonlinear solution). The all-transverse sectional curvature coefficient C=Rxyxy(2) obeys Box C=-2[(Delta H)(Delta K)-Hess H:Hess K]. Optical transport of both streams is required for conservation but only the vanishing transverse T(2)_ij enters this projection. In the vacuum bore Ezz=-epsilon^2 C. Equal inner/outer incoming fields give zero paired contrast up to t=2; the contrast is nonzero inside (2,3.8), e.g. delta Ezz/epsilon^2=-.006881713892 at t=2.8, and vanishes after 3.8 at this order. The contrast leaves a nonzero longitudinal Jacobi velocity memory +.0002518635898*epsilon^2, checked by independent integral coordinates. These are weak-field results for symmetric smooth bumps on the matched shapes, not the engineered k=1 waveform, a solved horizon, or earlier receipt.


## First 3+1 GH runs with optical matter on the actual annular pair

[Annular GH](../chronos/chronos_next_drive/ANNULAR_GH.md) evolves ten metric components with the nonlinear generalized-harmonic reduced equations, two eikonal phases and two densitized continuity equations, starting with the exact disjoint incoming annuli and an analytically differentiated reference. The reference is not the evolved metric. The local code executes on the real pair and measures Ezz through the Gauss relation and integrated center proper time. This is not a qualified strong-field solution: signed numerical density undershoots, constraint residuals and the small paired contrast are audited separately from the much larger common tidal signal. The determination of qualification uses the actual run table, not existence of code or passing seed tests.

The tested hierarchy improves the common pre-edge tide: Ezz+/eps^2 at tau=1.25 is .481228, .627542, .638253 versus .64. The paired-tide sign at tau=2.8 remains opposite the 2PM reference on every nonlinear run, including the largest tested box and the finest grid; density undershoots remain. On the same three grids an independent scalar wave step driven by the known paired 2PM source retains the correct negative sign. This rules out blaming scalar propagation alone, not identifies a unique numerical cause.


## Identify a curvature-stencil sign error and transport nonnegative annular mass

[Annular FCT](../chronos/chronos_next_drive/ANNULAR_FCT.md) separates two previous failures. A tensor 2PM control using the previous metric evolution/discrete grid reverses the late paired tide with the second-order mixed curvature stencil; changing only the readout to fourth order gives the expected negative sign at all three tested resolutions. The nonlinear solver now advances cell-averaged densitized matter with a shared conservative outgoing limiter and exact moving-reference face fluxes in SSPRK stages; point stress retains the exact single-wave reference. Independent harnesses check a backwards reference interval in Shu-Osher stage two and prevent a synthetic donor from overdraw without clipping mass. Actual reports compare old and new curvature readouts on the same nonlinear trajectory. This is qualification work at weak field, not an extension across a horizon or the receipt of an earlier bit.


### Measured FCT outcome

The flat control and thread-count byte replay passed. Finite-volume transport had no observed negative density; the maximum boundary-accounted stage mass defect was 2.628e-20 in solver units. At tau=2.8 the same finest nonlinear states give L2 +0.006590969 and L4 -0.002908518, vs retarded 2PM -0.006881714. The 57.7% L4 amplitude error grows to 69.5% at half the perturbation on the same grid. The computation is NOT_QUALIFIED_FOR_STRONG_FIELD and does not test earlier reception.


## Prescribed-stress / damping factorial separates the weak-field error

[Annular PM control](../chronos/chronos_next_drive/ANNULAR_PM_CONTROL.md) prescribes the derived optical stress through second order on the same geometry solver and compares it with conservative FCT for GH damping 0 and 1. On the finest weak grid the normalized late FCT-minus-prescribed difference goes from +0.000088152 without damping to +0.003435141 with damping; same-SSPRK3 transverse tensor control is within 1.77% of the late retarded value. A manufactured pure-gauge observer error is also measured, but the exactly cancelling alternative stencil does worse on the actual tensor benchmark at that resolution. Default replay remains byte-identical. The data justify isolating the spatially resolved constraint feedback, not disabling damping as a production fix or interpreting the evolution as an earlier receipt.


## Retarded constraint feedback and direct-axis qualification failure

[Annular feedback](../chronos/chronos_next_drive/ANNULAR_FEEDBACK.md) integrates a passive scalar with the true stagewise C_t at every active mesh node. At fine weak amplitude its transverse projection reproduces the factorial with 0.3233% full-wave relative L2 residual. A mathematically separate central tetrad reading now rules out qualifying the apparent undamped result: at tau 2.8 the FCT undamped direct reading is +0.001249026, vs Gauss -0.006649833, retarded -0.006881714. A one-arm null-ray Jacobi control has rank loss in an exactly flat post-pulse region and a proved lower screen bound for weaker amplitudes, not a coupled fold. The receiver must already leave the domain of dependence of the acausal preparation for a same-station earlier bit, even if a candidate route leaves and re-enters the numerical chart.


## Independent axial 2PM benchmark, on-grid Ricci budget, and optical test

[Annular Ricci](../chronos/chronos_next_drive/ANNULAR_RICCI.md) gets the same retarded axial waveform from the longitudinal metric sources without a receiver-side Einstein/Ricci substitution; maximum 187-sample disagreement is 1.62e-13. The finest native undamped FCT late gap +0.007898867 is dominated by measured grid constraint +0.010300173, not the KO readout +0.000042842. Composed derivatives pass a manufactured pure-gauge check but neither stencil qualifies both weak waveforms. The interior PM2 source-compatibility residual is independently measured before wave evolution. Actual occupied-ray tracing resolves no fold for its 24 labels through t=2.86 at eps=.006 across two meshes or through eps=.018 on the coarse mesh. At .03 and half CFL the FCT positivity baseline stops at last complete t=.45439 with no rank-loss bracket. This is a numerical stop; not a physical horizon or earlier bit.


## Source-balanced staggered 2PM passes the weak-field waveform test

[Annular balance](../chronos/chronos_next_drive/ANNULAR_BALANCE.md) keeps the analytic spatial reduced source and reconstructs temporal momentum from the metric at every SSP stage. Collocated square matched both curvature reads but remained wrong by 53.77% at h=.056; true staggered sampling removes the Nyquist zero and reaches 2.868% in both independent waveform comparisons at h=.042, CFL=.32. Source correction is still 13.02% at its source-active snapshot, and nonlinear accuracy is not established. The separate .03 coupled test localizes outgoing CFL failures and one vacuum-tail low-order negative mass; CFL=.08 passes that gate until a distinct geometry/optical guard with no resolved fold. The new null-index screen excludes specific too-focused candidate generators in exact one-arm controls, including a vacuum direction with zero Ricci trace; it does not test a physical extension or earlier receipt.

Fixed mesh follow-up: CFL=.16 at h=.042 also passes both waveforms (2.723% L2); common-grid waveform change 0.990799% of reference norm.


## 2026-12-01 — Annular weak limit and genuine return gate (PROGRESS)

[Derivation and results](../chronos/chronos_next_drive/ANNULAR_LIMIT.md) ·
[Verification](annular-limit-verification/VERIFICATION.txt) ·
[Primary PDF manifest](../PAPER/annular-limit/MANIFEST.json).

- In a crossed mesh/amplitude comparison, prescribed PM2 approaches the same-grid raw coefficient while direct FCT need not follow the same amplitude scaling. At h=.084 and eps=.0001875, the direct FCT–PM2 gap is 118.011% of the retarded L2 reference versus .362% transverse; almost all of the direct discrepancy is in the measured grid GH constraint-curvature term. This separates a local numerical limitation from a physical strong-field conclusion.
- At eps=.03 the original rejected stage remains Lorentzian but g^tt>0. Enlarged/refined cases reject a trial metric at vacuum corners. Neither result is a continuum singularity, loss of traversability or event chronology. An exact alternative incoming embedding gives g^{-1}(dT,dT)<=-3.75 for T<=0, and sampled metric derivatives and constraints support its use as initial input only.
- A calibrated exterior echo at eps=.03 arrives +.629109540801 station units after send. A genuinely earlier receipt by .05 units would require calibrated connector phase regression .675712891425 in this exterior test, and no such connector was constructed. Matching instead of removing the positive-source log tail remains necessary.

No physical earlier bit or completed absolute goal; no new push or deployment.


## 2026-12-01 — Harmonic collision onset and finite-end gate (PROGRESS)

[Derivation and experiment](../chronos/chronos_next_drive/ANNULAR_CHART.md) ·
[Reproducible native evidence](annular-chart-verification/VERIFICATION.txt) ·
[Finite exterior hypothesis audit](annular-chart-verification/finite-return.md).

- Constant-lambda null maps make the exact incoming slice harmonic on a finite box, with g^TT<=-1, and leave H=0 prescribed independently of the evolved metric. The generalized harmonic + null dust solver passed a flat gauge wave and separated incoming controls; near onset the GH constraint refined from 3.60009e-7 to 1.76145e-8.
- At amplitude .03 the coupled metric and FCT transport ran into overlap, but all six strong configurations rejected at the outer evolved corners. Lowering the step, changing the box or enabling damping did not qualify the solve. At fixed evolved radius the fine-to-coarse raw differences in two tidal channels over common proper clock [.275,.40] were .878416/.145355. The strong local result and the earlier-bit result remain NOT_QUALIFIED / NOT_DEMONSTRATED.
- Outside the computational box: symmetric positive two-arm initial data have positive first-order enclosed energy 2.59972415977*eps and cancelling vector charges. Bifurcate characteristic gluing gives a weak initial-data existence route to a Schwarzschild end; this does not supply finite-amplitude glued data, a calibrated post-collision exterior, or a horizon that escapes the noncompact-surface/NCC compact-generation obstruction.

This was an additional local research iteration; no push, website or deployment change.


## 2026-12-01 — Untrapped annular collar and localized classical no-go (PROGRESS)

[Derivation and data](../chronos/chronos_next_drive/ANNULAR_SPHERE.md) ·
[Independent causal gate](annular-sphere-verification/CLASSICAL_CAUSAL_GATE.md) ·
[Verification](annular-sphere-verification/VERIFICATION.txt).

- A constant subtraction from the active Brinkmann potential is implemented as an exact shift of the inactive null coordinate, not a change of curvature or stress. At eps=.03, changing the physical sphere embedding gives an entire incoming collar [7.75,8.25] with theta_out>=.01663798 and theta_in<=-.01663798, evaluated from analytic inequalities rather than sample signs alone. The incoming ball remains spacelike.
- Nonlinear corner projections in the CR normalization give E_raw=.69077499965, centered dipoles consistent with zero and a positive raw energy-gap screen for a hypothetical .125 Schwarzschild end. But the finite m=0 spectral projection alone lower-bounds the X outgoing H6 term by 1.0366e10 (unit-round reference, specified gauge); best analytically untrapped sampled alternative is still 2.4550e9. Do not infer smallness or a constructed seam from ten moments. The exported corner contains both vacuum tidal polarizations and leaves null lapse jets unspecified.
- A smooth compact spacetime operation with a protected globally hyperbolic exterior and NCC cannot realize an earlier same-clock bit under the stated regularity and preparation assumptions. The causal slab argument supplies compact generation without inferring it from a finite matter or numerical box. This is not a theorem against noncompact or NCC-violating extensions. No earlier-bit connector or external publication/push.


## 2026-12-01 — Null-translation test of mean-stress cancellation (PROGRESS)

[Helical vacuum](../chronos/chronos_next_drive/HELICAL_VACUUM.md) ·
[Verification](helical-vacuum-verification/VERIFICATION.txt).

- A chronal family on the exact spacelike translational quotient cancels the entire renormalized mean stress with seven periodic and eight antiperiodic real massless fields. It assumes the quotient rather than forming it. Adding common mass gives a residual lab energy density asymptotic to m^2/(16 gap^2); this is not an invariant metric-failure threshold.
- Fixed-lab Gaussian canonical energy variance has a finite one-sided endpoint (ratio 2.18857165734 at sigma/L=.25). If sigma tracks gap, the variance ratio to the identical Minkowski reader tends to one, with a proved BV-grid envelope; the raw sigma^-8 growth alone is not a chronology signal. A changing comoving rest observer has a different limit.
- The null quotient itself has no locally Hadamard homogeneous KG bisolution under the stated assumptions: a local spacelike pair can be connected by a winding null line, and propagation gives a contradictory wavefront. Both sectors also give extra singular terms in the one-sided station two-point restrictions. The retarded winding front is strictly +gap in every tested spacelike case; periodic self-return piles up logarithmically during switching-on, without yielding an earlier bit. No metric-noise solve or external publish/push.

## 2026-12-01 — Same-state flux and finite affine quantum gate (PROGRESS)

[Derivation and numerical replay](../chronos/chronos_next_drive/FGM_STATE_JUNCTION.md) · [verification](fgm-state-junction-verification/VERIFICATION.txt) · [primary PDFs](../PAPER/fgm-state-junction/MANIFEST.json).

- A chiral CFT transmitted from one prepared affine-past state at both mouths adds the Bondi term −h{q,u} that the classical transparent dust misses. The fixed barotropic junction cannot satisfy zero Schwarzian for a nonzero drive and stable equilibrium. The neutral static-curve EOS loophole has no restoring stiffness and a vacuum reparametrization has strictly positive integrated input energy when nontrivial, so it does not reset. The bulk geometric trace is a separate obstruction already in the static past.
- With the regular classical comparator at h=.01, eta=.85, measured peak Bondi mismatch 5.10226184e−7 (4,800 steps), shortest sampled classical station return +15.025613739 M. The mismatch scales as h² and as h³ at tangent stiffness, not zero. The earlier positive-mass-pulse report replayed byte-identically. None of this is a coupled semiclassical solution.
- A distinct smooth Einstein–Maxwell model with an area-lifted 2D CFT obeys a finite-radius affine QEI budget from the completed square with χ/r. A complete nonconstant crossing staying above the model scale ell is excluded. The same ell is the principal coefficient degeneracy of unregularized smooth field equations; large charge requires a spacelike critical level, excluding a compact subcritical pocket surrounded by a supercritical boundary in one global conformal chart. The proof applies to its stated QEI/state/topology, not a 4D chronology-protection theorem.
- No semiclassical trajectory, earlier bit, deployment, or push in this research iteration. The finite-affine and state constraints now distinguish a genuine next candidate from a larger scan of an excluded surrogate.



## 2026-12-01 — Passive conversion between unequal magnetic loops (PROGRESS)

[Derivation, model comparison, and station protocol](../chronos/chronos_next_drive/MMP_PASSIVE_MIXER.md) · [Verification](mmp-passive-mixer-verification/VERIFICATION.txt) · [PDF manifest](../PAPER/mmp-passive-mixer/MANIFEST.json).

- For fixed unequal exterior legs and a common MMP-type conformal throat, spectral log-majorization gives dE_C(T,U)/dT ≤ dE_C(T,I)/dT for every stationary unitary vertex without creation-annihilation mixing. It excludes a shorter stationary throat solely by passive conversion in the same radial energy functional. It does not supply the stress or mass of a physical connector. This closes the passive part of one mode-conversion gap left by fixed-throat scattering and rigid-exterior loop models.
- For q=16 the π/2 dipole variation reduces the force derivative to 0.7770488322 of the unmixed value and lengthens the same-station geometric lap floor from +3.3225581802 to +4.1206903035 d/c; q=64 preserves the sign. An independent commensurate spectral ladder yields energy agreement at 2.22e−16. The positive-delay retarded recurrence adds whole exterior return legs: no prelaunch signal is inferred from mode phases or covariance.
- A separate unmixed stationary helical comparator keeping the original anomaly and relying on both chiralities loses slow-direction negative support for H≥y−1, before the hypothetical fast lap becomes null at H=y+1. This is a stress consistency test in that specific geometry, not a solved source or a general chronology conjecture. No past bit, push, or deployment.



## 2026-12-01 — Retarded Maxwell polarization port and coherent stress (PROGRESS)

[Action, causal geometry gate and results](../chronos/chronos_next_drive/MMP_ACTIVE_PORT.md) · [Verification](mmp-active-port-verification/VERIFICATION.txt) · [Primary PDFs](../PAPER/mmp-active-port/MANIFEST.json).

- The local Schwinger singlet is excited through a dynamical neutral polarization field with a conserved electric current, fixed past displacement, and a causally activated common-precursor source. The exact finite-cut Ferrers kernel and an independent characteristic solve fix the front; screening adds a causal tail, not a different cone. For the actuator-to-current channel the first nonzero signal turns on at fifth order in post-front time, so a detection threshold can lag the front.
- At mu=.9, 960 cells give zero pre-front signal, work 2.040062772e-4 (relative discrete residual 8.57e-14), held beta force peak 1.11195e-6 and positive affine null load 6.9409022e-5. Opposite electrical bits produce exactly opposite fields but equal quadratic field stress and work. This excludes coherent linear driving as a source of extra negative null support under the centered, already-coupled reference; it does not establish full backreaction or device realizability.
- A complete geometry must still solve the Ward/matching equations with pump and support, and compare through-throat and ambient optical paths on the same station clock. The conditional metric cone bound is not supplied by the work/flux numbers. No earlier bit, push, or deployment.



## 2026-12-01 — Dynamical mass pump: negative window fails the classical actuator gate (PROGRESS)

[Reduced action, field/actuator budget, and covariance analysis](../chronos/chronos_next_drive/MMP_SQUEEZED_PUMP.md) · [verification](mmp-squeezed-pump-verification/VERIFICATION.txt) · [primary PDFs](../PAPER/mmp-squeezed-pump/MANIFEST.json).

- A local, positive squared-mass interaction drives a Gaussian target while the classical pump evolves with subtracted quantum tadpole feedback. The same Hamiltonian balances pump and target work. An independent small-amplitude RK4 oracle agrees with the split solver's tube derivative within 2.66e-7; positive wall-bounded sector Hessian checked. No implied covariant 4D stress closure.
- For the selected gate t=1.52 at amplitude −8, 239 sites give target −.00769249 and pump +.00404167, combined −.00365082; a later disjoint gate is positive. All use a finite reference vacuum and a compact tube, not absolute RSET or complete ANEC. Target-only RMS 30.93542. Spectrum/phase and time-step checks are separate from detection.
- Peak coherent pump occupation .00140564 gives displacement/noise ceiling .074984 for every linear quadrature. No scanned amplitude uses a controlled coherent classical actuator (largest N_X .00564538). The negative reduced-model mean is a real mathematical candidate, not a physical source that qualifies for a metric solve. No same-clock past bit, push, or deployment.

## 2026-12-01 — Quantized pump, work-limited readout and mode-locality gate (PROGRESS)

[Derivation](../chronos/chronos_next_drive/MMP_QUANTUM_PUMP.md) · [replay/rollback](mmp-quantum-pump-verification/VERIFICATION.txt).

- Ground-prepared quantum target and pump, matched to the earlier classical drive at the same detector. Four/two modes, A=-2: the quantum two-field contrast is -8.1871364e-5; bare free-vacuum-subtracted load is still +0.0055697134 and RMS is 7.3453575 with nonzero covariance. Halving dt retains the contrast; test with independent one-mode spectral/backward-column oracle. The full prior A=-8 negative gate is absent already in matched low-mode classical control and returns at the sampled 16/4 and higher resolutions; a few-mode quantum sign does not adjudicate that gate.
- Common post-pulse observable gives fidelity/work bounds on the two-branch contrast and exact best whole-system equal-prior discrimination. Measured work and gap upper-bound the low-drive case at 50.4321%; pre-cone response at 4/2 exceeds the weak contrast. Pushing the single-mode actuator to peak occupation 8.23 makes total sampled load positive, not a timing resource.
- Gate failed for use as a physical locality-preserving gravitational source. Next focus: use a sourced FGM geometry to judge the size of a retarded same-station return functional, not amplification of the fixed-cavity number. No remote push or new web deploy.
## 2026-12-01 — Same-station sourced clock kernel and opening-only gate (PROGRESS)

[Derivation](../chronos/chronos_next_drive/FGM_CLOCK_RESPONSE.md) · [verification](fgm-clock-response-verification/VERIFICATION.txt).

- Derived the two-ended transparent RN–Vaidya first variation, preserving the linked incident/transmitted Bondi flux and including both seam terms, both ray paths, and the station clock. Full radial+time gauge control residual 4.93e-16 M; verified fixed-proper-launch nonlinear differences. The positive impulse kernel cannot shorten the first-order echo for any waveform reaching the station at/after launch under the stated sufficient radius/stability conditions.
- A preconditioning counterexample uses that very same positive spline but launches in late shell ringdown: proper lapse 14.619359618 M at amplitude +1e-4 versus 14.973088004 M, both future. The other signed control shortens only through exterior/clock after both throat crossings. A nondecreasing matched EF label rules out earlier same-station return throughout the covered spherical control regardless of a relative gain.
- On the separate frozen FGM nominal route, changing only the opening would require log gain 73.455738 in its fixed affine normalization; even the formal extrapolation to w=1 leaves 180.45557 M proper margin. Not a physical bound on dynamical FGM. Next require a conserving finite-angle source and finite-cut angular collar residual on an already open FGM seed. No GitHub push, physical experiment, or web deployment.
## 2026-12-01 — Polar retarded collar fields survive optical reset (PROGRESS)

[Derivation](../chronos/chronos_next_drive/FGM_ANGULAR_COLLAR.md) · [verification](fgm-angular-collar-verification/VERIFICATION.txt).

- Constructed equal-mass-history positive dust branches on an RN collar, sharing the precursor and differing by even quadrupole redistribution. Finite affine trace restoration needs two source moments. For a single positive pulse, cancellation only with later negative flux fails the first moment; the [6,8] late window requires affine negative flux at least 1.953113 times the incident positive affine flux, if the same generator cuts must reset. The common monopole of the two positive branches does not reset.
- Five taps cancel four moments of the special RT response, but its nonzero incident EM disqualifies it as a dust-only reset. Independent local tensor differences agree with the RT field equations. The general retarded 2-channel RN response with no prescribed free incoming waves leaves horizon amplitudes (1.86991e-3, 7.6588e-4) per pulse mass at v=6. Its finite Eq. (33) terms cancel to 1.22e-11 at that cut without erasing the fields; manufactured RT, uncharged and pre-pulse controls passed.
- A frozen polar exterior is not compatible with the tested schedule. Next require actual open reference + return ray and dynamic receiving data; no local result fixes the common exterior, quantum state or a before-choice detector. No remote push, deploy or physical experiment.

## 2026-12-01 — Exact smooth flyby; geometric return passes, physical source/state do not (PROGRESS)

[Derivation](../chronos/chronos_next_drive/SMOOTH_FLYBY.md) · [results](smooth-flyby-verification/results.json) · [verification](smooth-flyby-verification/VERIFICATION.txt).

- Two inertial disjoint mouths share one Minkowski exterior, joined by a finite smooth bridge. The lower adjusted-label enclosure gives a closed radial null orbit at 16.9322356372. A free ray emitted at station proper time 19.2312650918 returns at 19.1906465837 (advance 0.0406185082 R/c); the precritical control returns late. This is a smooth benchmark of known flyby kinematics, not a new time-travel mechanism.
- Radial finite-pass and angular NEC violations are required. Smooth collar uniqueness excludes the neutral CFT-only ultrastatic source within the stated semiclassical trace equation. The default compact-generation proof makes the Kay–Radzikowski–Wald restriction on initial Hadamard scalar data applicable, without establishing physical backreaction or an independent past bit.

## 2026-12-01 — Static EsGB source gate after the smooth flyby (PROGRESS)

[Derivation and prior art](../chronos/chronos_next_drive/ESGB_THROAT.md) · [data](esgb-throat-verification/results.json) · [verification](esgb-throat-verification/VERIFICATION.txt) · [paper archive](../PAPER/esgb-throat/MANIFEST.json).

- Independently derived the proper-radial constraint and curvature-coupled scalar equations. In the canonical potential-free static spherical source, a smooth throat requires 4(N'/N)f' >= 1; there both physical odd tensor squared speeds are negative. Exact flat collar uniqueness holds for the same static ansatz and is distinct from curved-tail perturbative failure.
- The potential cancels from a background integrating-factor identity. Two opposite weak ends require 16 G (f_phi K_ang)^2 > 1 somewhere with nonzero scalar gradient. The two local odd-positive examples have the same odd squared speeds but differ in mixing and the static normal determinant; both patch examples have negative even-scalar kinetic sign at the throat, whereas the separate f_phi=.2 jet passes the local radial sign test only. The known static Horndeski global obstruction was independently specialized with consistent normalization. A separately constructed nonthroat jet crosses the monotone variable zero without rank loss, so the global mixing criterion cannot be identified with a universal static singularity. No numerical common exterior, chronology onset, or earlier bit.
- Council: five separate Codex analyses (source literature/expansion, first principles, executor, contrarian, outsider) and one anonymized Codex review; no claimed external-model diversity. Agreement: static EsGB is not a next timing candidate. Dissent: check alternative curvature couplings versus returning to a retarded semiclassical MMP control; local odd passes, static rank tests and full signal control are different. First next gate: off-shell regularity, canonical interactions and usable cutoff of the fixed GLPV asymptotic vacuum. No site change or GitHub push.

## 2026-12-01 — Fixed GLPV vacuum fails; exact two-sector Galileon control (PROGRESS)

[Derivation](../chronos/chronos_next_drive/GLPV_VACUUM.md) · [data](glpv-vacuum-verification/results.json) · [verification](glpv-vacuum-verification/VERIFICATION.txt) · [papers](../PAPER/glpv-vacuum/MANIFEST.json).

- GLPV: reconstructed the weighted tensor coefficients from the field and stability equations, not the ambiguous printed asymptotic weights. The scalar Schur norm in the retained scalar gauge is proportional to exp(3 rho)/rho. At fixed physical metric, v=X/X_bg=c exp(rho/3) gives vanishing Schur-normalized independent gradients but tensor radial coefficient H approaches 1−11 c^3; the undeformed trajectory has H=1. A separate asymptotic metric-equation check excludes keeping both exact profiles in an analytic replacement in a nondegenerate scalar chart. Off-branch symbol test only; no measured nonlinear cutoff or on-branch instability.
- Galileon: BDRHT's explicit derivative mixing is proportional to kappa^2 f''; in a massless comparator the mode matrix commutes along the entire cylinder. Exact periodic monodromy keeps all nonzero kappa roots real. With separately imposed ideal switching, the combined cones for a=3.5 and mixing=.3 give delta t/L = -.252850447547, past the exact winding threshold a=2.69389347592; the unforced system itself does not implement this switching.
- Council: five independent Codex analyses (amplitude, completion, cones, contrarian, outsider); final comparison by the main agent because the host declined an additional reviewer slot. Agreed the unchanged GLPV collar is not a working source. Formal scalar WKB cutoff estimates are not accepted as a verified coupled scattering result. Prioritize a genuinely coupled Galileon response over another static ray. No push, website deploy or physical experiment.

## 2026-12-01 — Finite-mass Galileon: exact growth threshold and source-response separation (PROGRESS)

[Derivation and scope](../chronos/chronos_next_drive/GALILEON_MASS.md) · [data](galileon-mass-verification/results.json) · [verification](galileon-mass-verification/VERIFICATION.txt).

- For the explicit derivative coupling, proved by a matrix norm and positive ordered switch integrals that a nonreal periodic mode exists above B=1 and none at or below; no branch stitching is used. For every finite |kappa| range there is a right neighborhood of B=1 without nonreal roots. Independent RK4, asymptotic, commuting and zero transverse momentum controls reproduced the scaled midpoint solver. At m=.4 and eta=.3 the sampled root rises from gamma=8.03138 at B=1.3 to 149.73391 at B=1.025.
- Actual one-mass conversion (not external perfect conversion) gives zero below threshold at the selected earlier clock event, and a nonzero supercritical single-winding Born term. The entire supercritical cone envelope can reach any finite event and provides no global retarded selection; the all-orders response to either physical choice remains undetermined. On the subcritical ring a common periodic time gives exactly no earlier response to later interventions.
- Derived the exact external drives needed for a C² ramp from the flat precursor to a supercritical plateau; both inverse effective metrics stay local Lorentzian with uniform shared local covector. This establishes a sourced background construction only, not a conserving dynamical actuator or physical extension. Three independent Codex analyses and one anonymous review separated eternal spectral growth, scope of local WKB stability, and controlled formation; no external model diversity claimed. No push, deployment, or physical experiment.

## 2026-12-01 — Galileon ramp joint Cauchy boundary (PROGRESS)

[Proof and actuator identity](../chronos/chronos_next_drive/GALILEON_RAMP_DOMAIN.md) · [data](galileon-ramp-domain-verification/results.json) · [verification](galileon-ramp-domain-verification/VERIFICATION.txt).

- The previous turn completed a verified public checkpoint (24 files, main a63670e), not a physical experiment. This pass worked in the current local source and kept that checkpoint unchanged.
- Proved the right-envelope shooting map has a unique periodic graph for the existing exact ramp. In four dimensions t<h(t+x) is the initial-data region after t=0; strict envelope loops exist exactly above the graph. Nonmonotone winding and transverse paths are included by cover-time comparison. The fixed-station boundary is t≈52.75867. At t_write=53 the earliest geometric return is t≈52.98269, outside D+. Pre-horizon example t_write=52.5 stays causal and returns later. This is not an observable post-horizon field response.
- The analytic source/controller construction supplies one conserving on-shell trajectory, not dynamical selection across H. Two independent Codex analyses separately checked the horizon proof and controller regularity/energy balance (no external model diversity); gap noted: any representable response must be derived from finite-band dynamics and common preparation, not a postselected solution. No push, web change, or physical trial.


## 2026-12-01 — Retarded Galileon pulse and exact two-conversion support gate (PROGRESS)

[Derivation](../chronos/chronos_next_drive/GALILEON_PULSE.md) · [waveforms](galileon-pulse-verification/results.json) · [wide/fine control](galileon-pulse-verification/wide-results.json) · [verification](galileon-pulse-verification/VERIFICATION.txt).

- Last turn made progress by proving the fixed ramp's joint domain boundary. This turn integrated the actual local mass-coupled 1+1 field system from common zero perturbations. The outward interval front oracle bounds the admissible deck lifts: through 50.43 only direct and first winding; first winding excluded through 50.19. The first winding is absent even up to 50.55 with no more than one mode change, implying an exact O(m^4) lower bound on the first possible order in the small-mass response.
- Fine 8th-order result: delayed winding ~4.87e-11 vs direct ~1.62e-4 in the full-image window; the two fine stencils differ by up to 1.36e-11. Prefront falls from 9.09e-7 to 1.23e-12 with refinement. Widening at the same fine resolution does not alter the winding trace. Filtered arrival, work balance, fixed-flat analytic control and mass-off scope logged separately; no physical detector data.
- Two independent Codex checks supported the causal-lift exclusions, passive filter interpretation, mass-basis projections and work sign. Neither classical envelope nor this finite pulse fixes post-horizon evolution or a UV cutoff. No push or public deployment.


## 2026-12-01 — Finite clocks and same-clock receipt in a noncausal process (PROGRESS)

[Writeup](../chronos/chronos_next_drive/PROCESS_CLOCK.md) · [audit](process-clock-verification/results.json) · [verification](process-clock-verification/VERIFICATION.txt) · [papers](../PAPER/process-clock/MANIFEST.json).

- Prior turn produced the retarded Galileon waveform and numerical precursor falsifier. This turn pivoted to quantum-causal-process prior art and the classical Lugano closed-port rule. All 64 operation profiles have unique fixed points, but two synchronous profiles cycle and six out of 384 periodic profile/order pairs fail to settle. A heterogeneous three-clock trajectory persists for an open interval of positive link delay.
- Proved an all-profile finite-lag Poisson settling bound, an exact sharp fresh-read lower spectral exponent, and a causal vanishing-lag limit that computes the fixed point only after setting. An operational sealed-record control gives zero early TV; a future equality test produces TV=1 at equal acceptance 1/8. The composition extremum 1±D supplies a separate falsifier for a claimed context-independent past-signaling kernel.
- Three independent Codex reviews checked primary literature, delayed/fair dynamics and the recorded-bit/feedback hypotheses. The recent closed-lab and categorical trace studies are distinct from the clock model. No external-model diversity claimed, hardware run, new push or deploy.


## 2026-12-01 — Positive-frequency neutral Dirac source loading (PROGRESS)

[Derivation](../chronos/chronos_next_drive/DIRAC_LOADING.md) · [results](dirac-loading-verification/results.json) · [verification](dirac-loading-verification/VERIFICATION.txt) · [papers](../PAPER/dirac-loading/MANIFEST.json).

- The previous pass progressed by distinguishing logical fixed points from physical receipt. This pass tests an actual 4D spherical source instead of another port game. Reproduced Weinbaum's held-geometry positive-frequency ANEC sign and frequency with Prüfer and original-component shooting, but its geometric 8πG R² rho is −33.25820522, incompatible with the source's positive local excitation density.
- Proved a finite-occupation pressure bound from the proper-distance Dirac transport norm, lapse comparison and throat Einstein constraint. It is one-sided even for an asymmetric lapse, sharper when the throat's lapse is minimum and both sides are available. In the stipulated 1 m neutral electron-mass κ=1 full shell control, excitation support is ≤1.402e−44 of the required radial tension for b≤1, and still ≤1.675e−22 at Planck radial tide. Higher occupancy and vacuum stress are distinct hypotheses rather than a rescaling of one eigenfunction.
- Three independent Codex reviews verified the primary model/sourcing distinctions, the positive-frequency binding and flare gate, and the opposite-parity multifrequency/asymmetric alternatives. The charged dynamical cases and the held neutral negative-ANEC geometry are not interchangeable. No self-consistent BVP, full Dirac RSET, experiment, push or deploy.


## 2026-12-01 — Full angular Dirac winding and Maxwell–Einstein holonomy test (PROGRESS)

[Derivation](../chronos/chronos_next_drive/DIRAC_WINDING.md) · [data](dirac-winding-verification/results.json) · [verification](dirac-winding-verification/VERIFICATION.txt) · [papers](../PAPER/dirac-winding/MANIFEST.json).

- Prior pass made progress on normalized particle loading. This pass computes a different state contribution: ground-state winding minus boost-invariant cover on a spherical compact product. Verified full monopole tower, pressure by geometric variation, trace subtraction, and Poisson/Bessel vs real-momentum quadrature. Neutral loss is exponential in L/R; charged massless zeros dominate the long-loop sample, but mL=20 suppresses their null load by over six orders.
- At exact radius the radial Einstein equation requires zero total null projection. A tunable Wilson phase does reach zero; for a single charged field the same phase carries nonzero longitudinal current, incompatible with source-free Maxwell on the product. Derived separate throat pressure and density budgets, and an optical exit inequality rejecting the very short formal neutral pressure-match length on a smooth collar. The closed null winding has timelike-related endpoints and is not an achronal through-ray.
- Three independently tasked Codex analyses checked mode multiplicity, phase/current, tail and smooth-exit assumptions, and primary MMP/2026 scattering literature. No absolute Dirac RSET on an open geometry, CTC, physical readout, push or deploy.

## 2026-12-01 — A transmitting massive magnetic return need not be a viable source (PROGRESS)

- [Derivation and relative stress](../chronos/chronos_next_drive/MMP_MASSIVE_RETURN.md) / [calculated results](mmp-massive-return-verification/results.json) / [primary sources](../PAPER/mmp-massive-return/MANIFEST.json).
- This is a prescribed free 1+1 LLL on a leading AdS/RN-matched, clipped dipole return. A compact packet has an exactly zero prefront in both phase-tagged readouts. At m r_e=0.08 the 9216-point station return peaks at +1118.0751557 r_e/c; open T=0.99963056, but relative NS energy has fallen to 7.0272e-11 of massless. Both local longitudinal winding stresses remain negative; their absolute RSET counterparts are not known here.
- Two exact bounds give the fixed-line order |E_w| ~ ell^(-1-2 m r_e) up to positive constants, modulo physical cutoffs. Against only the positive classical energy, the ratio grows or decays on opposite sides of m r_e=1/2; that is not a new universal mass threshold. The finite-distance massless equilibrium plus the first angular threshold gives q<=5 versus q>=8028 even for the carrier alone at the chosen scale and g<=1. Do not infer four-dimensional transmission from the imposed LLL numerical result.
- Independent review carried from three bounded Codex advisors: distinguish Floquet prior art from the clipping and validation, separate positive energy vs stationary force, and reject physical transmission without transverse bandwidth and same-state support. Next move is a charge-compatible, gauge-invariant low-energy readout; keep the backward signal goal open.

## 2026-12-01 — Neutral launch is not neutral return; compensate only a calibrated causal link (PROGRESS)

- [Derivation](../chronos/chronos_next_drive/MMP_NEUTRAL_READOUT.md) / [results](mmp-neutral-readout-verification/results.json) / [sources](../PAPER/mmp-neutral-readout/MANIFEST.json).
- On the leading MMP massless branch with q=524288, g=.3, exact finite-flux angular moments and distinct dipole delays give 3.69% singlet leakage for a fixed neutral address, even before full electrodynamics. A causal two-port encoder cancels that row and preserves 72.82% in the ideal relative readout at the refined time grid. This fraction is of normalized launched chiral energy, not apparatus efficiency. No prefront signal was found; the ideal same-clock return peaks at +132.1026 d/c.
- At a 2% prescribed drift residual energy is 2.40e-6 (quadratic order about 1.97); the p=7 allowance for omitted rays is already 1.15e-4. This numerical drift is not observable without a physical aperture calibration. The explicit one-Proca calculation gives a local quadrupole residue of about .005, even when the reduced mode remains gapless.
- Research Council: angular photon/rotational constraints, allowed q/g/d and binding window, and the ambient threshold gap were checked independently. The present first-return matrix omits real reflected/radiated Maxwell and gravitational channels. Use the threshold-state ambient calculation as a hard gate before a physical temporal mismatch test.

## 2026-12-01 — Exact isolated axial-mouth form; real threshold pole still needs matching (PROGRESS)

- [Derivation](../chronos/chronos_next_drive/MMP_AXIAL_AMBIENT.md) / [results](mmp-axial-ambient-verification/results.json) / [sources](../PAPER/mmp-axial-ambient/MANIFEST.json).
- After canonical symmetrization and signs the original leading axial RN mouth has nonpositive off-diagonals and a componentwise positive exact zero solution, including (7.19). Its quadratic form is a sum of weighted derivative and inter-channel squares plus explicit conormals. Thus pointwise negative potential and finite-box tests do not limit the theorem for the isolated leading operator. This is not closed-system stability.
- The aligned current in a clipped flat dipole gives a nonzero toroidal Maxwell energy with dimensionless coefficient 0.55670463, independently tested in cylindrical coordinates. The ideal retarded line has zero static load on equal transported amplitudes and positive even inertia, while actual persistent current is singular relative to the zero-frequency boson variable. Its current/matter/metric matching and conserved sector are not optional.
- With q=524288 and g=.3, reference conormals at the geometric-mean release are about 2.24e6 times the quoted attractive throat scale. The frozen root conditional on all unknown static shifts being zero gives an orbital angular frequency about 659 times the growth rate; a projected l=2-only return also misses substantial l=4 cross load. Complete co-rotating canonical matching and the unknown second-order terms before assigning a physical sign or adjusting a clock offset.

## 2026-12-02 — Integrated orbital clock bound and exact positive-energy shell cycle (PROGRESS)

- [Derivation](../chronos/chronos_next_drive/MMP_CLOCK_BUDGET.md) / [orbital results](mmp-clock-budget-verification/results.json) / [radar results](mmp-clock-budget-verification/shell-results.json) / [sources](../PAPER/mmp-clock-budget/MANIFEST.json).
- Equal radiating mouths retain no differential ageing under charge-conjugate exchange symmetry. If the asymmetric exterior point masses remain within the allowed stationary binding budget, even the adaptive leading clock offset divided by pi*ell0 is bounded by (1+g^2/(24q))*epsilon*g^2*chi_i/1024. The two branch trials give adaptive offset/final loop 7.68e-15 and 4.26e-19. This grants an optimistic conversion of exterior ageing to gluing and does not bound an externally driven shell by the deposited mass constraint.
- A neutral shell outside one RN annulus admits prescribed timelike compression/decompression with reconstructed positive Israel energy and max |p|/sigma=.0753. It leaves a one-way calibrated phase -7.7605237 r_e/c, but the stopped plateau's same-station proper echo before and after is +88.1040557 r_e/c. The radial signal ordering follows analytically from monotone null coordinates and is verified by separate high-precision phase/optical delay integration. This does not test the other mouth or determine the stability of a full throat assembly.
- Three independent council reviews and a separate junction sign check dictated two gates: remove self lapse and compare to the final branch threshold for the ordinary orbit; require operational same-clock return before interpreting an acquired shell phase. The next input is a physically matched two-mouth switch, not a fitted time advance.

## 2026-12-02 — Exact geometric loop from a positive driver with exotic supports (PROGRESS)

- [Geometry, junctions and proof](../chronos/chronos_next_drive/COMPENSATED_SHELL_LOOP.md) / [results](compensated-shell-loop-verification/results.json) / [sources](../PAPER/compensated-shell-loop/MANIFEST.json).
- Two disjoint compensated spheres in a common flat exterior, fixed Schwarzschild masses, and a symmetric thin-shell throat determine both time maps from one early static phase. No time shift inserted. Moving just one positive Israel shell inward and back gives final A→B→A interval -93.5183496 GM0/c^3 after an 18,000-unit hold, while the parked, short-hold, reverse, and A-only reflector controls are positive. This traces locally future-directed legs in an exact ideal classical spacetime, not independent bit choice on a globally hyperbolic state.
- Both outer skins and throat are explicitly energy-negative. Incoming-normalized radial null energy summed at shells agrees with integrated expansion; its magnitude is bounded below by [sqrt(f1(b))/a+(1-sqrt(f1(b)))/b]/(4 pi G). The selected throat also has V''<0 for local fixed-mass 0<=dp/dsigma<=1, so it cannot be treated as stable material merely because the background is exact.
- In the held window exterior tie precedes zero loop; the aligned ray frequency gain is 1.009892 per lossless circuit, not a computed RSET or proof of physical chronology protection. Three independent domain checks separate global clock closure, energy signs and primary prior art; next test a smooth source and its stability rather than fitting phase.

## 2026-12-02 — Smooth compensated shell fails the declared quantum-source test (PROGRESS)

Replaced static cap and neck by finite-width smooth patches with the actual common-clock lapse. The numerical geometry recovers the Israel trace and null integrals. The local conformal anomaly rejects all Hadamard states of the free scalar source on the exact collars. At the chosen cap's flat edge the Ricci term is linear in the smooth tail, quadratic anomalies are subleading, and Box R/R diverges; no single finite coefficient of Box R rescues even the 13-scalar/Maxwell Ricci-flat cancellation. This depends on the fixed edge profile and four-derivative truncation.

An unequal-width control matches integrated scalar support at n_s*l_P^2/M0^2=3327.019367 (delta_cap=0.0206676164, delta_neck=0.05); lower bounds on n_s*l_P^2*K_max are about 144 and 554. Tuning the neck to a=3M removes the leading Weyl term but leaves an Euler flux and worsens the curvature criterion. The separate Decimal oracle and source audit are in [verification](compensated-smooth-source-verification/VERIFICATION.txt); [council](compensated-smooth-source-verification/COUNCIL.md) recommends a backreacted curved-exterior candidate, not a larger offset in this model. No RSET state, dynamical susceptibility, apparatus or past bit verified.

## 2026-12-02 — Positive optical spectrum does not give a self-supporting vacuum throat (PROGRESS)

Exact massless conformal modes and an independent radial solve exclude negative and bounded zero modes for optical Ellis. The equal-clock trace-flat lapse has ADM/Komar masses +0.73795265 and -0.73795265 in a/G units; its required pressure is R^-3, absent from the selected vacuum of Carlson et al. The two independent far-field equations also veto every regular lapse with the fixed optical Ellis shape and the stated vacuum falloff. A trace-tuned zero-monopole control still requires R^-4 stress.

Derived the first-order slope -1/1440 of the scaled lapse tail, a leading mass-gap condition for the one-knob optical family, and the optical boundary coefficient through s^-3 for the next variable-optics solver. Decimal reconstruction confirmed convergence of this coefficient with and without the leading vacuum tail. [Verification](optical-ellis-source-verification/VERIFICATION.txt) and [council](optical-ellis-source-verification/COUNCIL.md). No full self-consistent RSET at the throat or earlier receipt demonstrated.

## Open-neck scalar vacuum: center sign and BR control

Computed the state on a smooth two-ended ultrastatic neck without replacing either end by a mirror. At L=4a, d=a the center orthonormal radial null stress estimates in units of hbar/a^4 were -1.43237e-4 (minimal) and +3.64056e-7 (conformal); each numerical enclosure excludes zero. The long-neck massless scattering/Casimir limit has prior art. Extreme-RN zero-frequency Green functions and a local analytic BR value are controls, not an RN RSET reproduction. Changing the optical half-strip D switches the sign of the minimal s-wave contribution relative to global BR (positive at 5a, negative at 8a); the higher-mode curved-core calculation and coupled flare remain open. No earlier-received bit or material worldline has been demonstrated. [Derivation](../chronos/chronos_next_drive/OPEN_NECK_VACUUM.md) | [results](open-neck-vacuum-verification/results.json) | [review](open-neck-vacuum-verification/COUNCIL.md).

## 2026-12-02 — Curved-core scalar source and RN transition cost

Integrated all scalar modes on the specified D=8a, L=4a core. Two numerical methods put the original center Tkk at -0.00411535 hbar/a^4 (higher modes contribute 61%); using independent density and pressures gives a locally consistent first-order flaring center, not a global solution. Constructed a separate smooth RN-ended family with a Dirichlet-energy comparison proving negative radial null stress everywhere on its common core. A positive far tail forces a sign change. Simply increasing its central redshift does not give a perturbative Einstein-Maxwell cap: complete limiting-horn comparison requires an order-one transverse curvature excess. Prior art, geometry and derivations: [analysis](../chronos/chronos_next_drive/CURVED_CORE_VACUUM.md), [results](curved-core-vacuum-verification/results.json), [source checks](curved-core-vacuum-verification/PRIMARY_SOURCES.md), [scientific review](curved-core-vacuum-verification/COUNCIL.md). No physical transmission, global backreaction or CTC demonstrated.


## 2026-12-02 — Moving overlap and whole-space neutral-scalar source gate

Varied the mouth location, exterior RN mass at fixed charge, and harmonic length. Compared a direct dispersive monopole solve with variational bounds; 17 shared cases agree. A full half-space integrated trace test including the RN exterior was run on 45 frozen geometries; 42 lie on the joint comparison domain. Combined with the all-mode core bound, the apparent unit neutral opening instead tends to zero (Theta(theta^4) in the favorable large-defect regime, not a new chronology no-go). The positive trace weight constraint is not an adjustable extra source. Pressure and Komar weights and the quantum shift of the two extremal reference radii were checked separately. [Derivation](../chronos/chronos_next_drive/MOVING_RN_OVERLAP.md) · [joint results](moving-rn-overlap-verification/joint-results.json) · [review](moving-rn-overlap-verification/COUNCIL.md) · [papers](../PAPER/moving-rn-overlap/MANIFEST.json). No causal drive, self-consistent open branch or earlier bit established.

## Dressed RN, full conformal source, and a nonconformal trace shoot

Previous goal turn advanced the public checkpoint (main fc38335); this local experiment continues the physical research, not the publication. [Reference study](../chronos/chronos_next_drive/DRESSED_RN_REFERENCE.md): folded ADM coefficient -0.00230048 with stated finite couplings. A common patch has negative total opening even after adding the absolute reference. For a complete p=4 conformal bridge, the ground-state opening is positive but the radial pressure has the wrong sign. For general fixed ERN optics the first quantum far tensor imposes a nonconformal cubic coefficient.

[Constructive study](optical-rn-gate-verification/TRACE_SHOOT.md): fitting only a center and an integral masked a held-out full-trace violation. Solving for the lapse point by point gives end mass matching and an O(epsilon²), nonzero full-trace residual; exact scalar spatial positivity and twelve low mode loads are available on the resulting shoot. No actual renormalized pressure has been obtained on the nonconformal trial and no message or object has returned to its past. Replays and full/rollback suites recorded in [verification](dressed-rn-reference-verification/VERIFICATION.txt).


## Neutral conformal vacuum ruled out on the sampled trace shots; tried a different state in the limiting geometry

[Center RSET and state test](../chronos/chronos_next_drive/THROAT_SOURCE.md). Previous (interrupted) goal turn made verified progress: covariant parametrix and paired mode solver were saved, with the main pressure result still preliminary. After resumption we matched the subtraction scale to Arrechea, added and tested the high-mode completion, checked an independent whole conformal ERN bridge, and solved the full local source contractions of the actual shot. In Einstein units the reference p_r is +2.7787254e-6 versus required +2.7777778e-6, but radial null is +2.20513e-9 versus required -6.1035156e-5. Eight prescribed flares fail numerically at fixed epsilon and couplings; the smallest case has unresolved sign near the numerical floor, not enough magnitude. New positive-operator certificates cover the branch with a locally negative bare potential.

A separate Hilbert-space calculation tested a different source state. In exact BR the crossing-duration radial null average is nonnegative for finite-mode excitations. In the slightly detuned product, a physically motivated weak-band cut misses the required negative value; a high-frequency explicit pair state can pass only the tuned-window average in that control, with large positive spikes and wrong sign on the longer shot-duration window. This is not the actual shot's driven scattering state. Prioritize actual magnetic return fidelity and source budgets; this remains theoretical progress, not a physical observation. [Verification](throat-source-verification/VERIFICATION.txt).

Started the alternative matter calculation: [magnetic slice](throat-source-verification/MAGNETIC_SLICE.md) verifies the exact q−1 transverse zero modes and their tails. A scalar midplane barrier is not sufficient to infer return fidelity.


## Magnetic exterior: central return verified in a leading model; passive clock offset fails focusing

The last goal turn made concrete progress by testing the scalar source and building the transverse magnetic basis. [New open test-field model](../chronos/chronos_next_drive/MAGNETIC_RETURN.md): spinful bispherical Weyl equation, two frozen local ports, outlying numerical absorption with cutoff holds, explicit current and Euclidean mirror checks. A finite band gives ~100% central return and 62.43–62.97% in the chosen long-path sector, not an early front. The far-edge real amplitudes remain dependent on absorber/cutoffs. Conditional AP winding support was evaluated using the calculated exterior instead of ideal prescribed delays.

Independent distance/passivity bound shows no stationary T≤D in the same anomaly and leading fixed-source balance. When a hypothetical pre-null clock offset is added, the unequal chiral winding pressures imply a momentum flux forbidden by the fixed diagonal static equation. Even an NEC compensator limits negative support to the weaker direction: at the sampled central channel Δ=2d raises the untreated sum, but compensated support is at most 69.59% of the unshifted value. Under the matching/lapse assumptions, the focusing condition is strict T>D+|Δ|. This redirects effort toward physical collar loads and a real driven momentum balance, not a chronology claim. [Tests and replay](magnetic-return-verification/VERIFICATION.txt).

## Finite magnetic RN–BR port and an invariant driven-clock test

Added spherical Dirac loads on two extremal RN arms and a finite leading BR core. Analytic subgap comparison bounds the higher angular through amplitude; a separate finite collar in the bispherical solver returns virtually the same central and outlying coefficients as frozen loads for the sample, while the far-fringe grid sensitivity remains large. Real return changes by at most 4.88e-8 at the same grid; optical positivity persists (9.00315–9.00887 d/c minimum circuit time at the sampled cuts). No spin/Wilson phase, true outgoing full continuum or semiclassical source inferred from this.

On physically defined timelike cuts, the mixed Einstein projection constrains the flux, and affine radial focusing provides a lower bound on the proper-clock transfer derivative when added classical matter obeys NEC. Independently checked the same-station echo and the proper-clock derivative on a sourced fixed-charge ingoing RN–Vaidya annulus: the positive pulse delays echo and gives the mandated ΔΓ=-0.05203037. This control does not traverse a wormhole. [Derivation and limitations](../chronos/chronos_next_drive/RN_DIRAC_PORT.md), [calculation and review](rn-port-verification/VERIFICATION.txt), [Council](rn-port-verification/COUNCIL.md). Focused SciSpace/primary-source screening also identified a known symmetric clock mode obstruction; the versioned Zenodo preprint and two balance-law papers are archived separately. Next: a conserved asymmetric drive and the sourced two-cut state, not another stationary phase knob.


## Physical charged recoil collar and finite mass/clock discrimination

Reproduced all four Maxwell and sixteen Einstein components for the accelerating type-D ansatz in the versioned source literature. Bare Coulomb charge has local dipole current even at fixed total flux. In the corrected retarded Maxwell field the pure-dust solution uniquely fixes the dipole mass aspect within the chosen ansatz; computed the angular positivity envelope and the integrated logarithmic mass bound, including both acceleration ramps. Two smooth finite positive-null-dust drives at the same timelike fixed cut separated a permitted mass-budget control from exit below the stipulated near-MMP reference. The result limits this conditional kinematic comparator, not a full coupled chronology bound.

Tested a deformation that exactly cancels the dual Maxwell pullback and retains intrinsic roundness of u cuts; magnetic flux density is then nonuniform, so a frozen round monopole is still not a physical match. This supplies real characteristic input for a retarded low-angular-mode matching test. [Derivation and scope](../chronos/chronos_next_drive/RECOIL_DRIVE.md), [replay and results](recoil-drive-verification/VERIFICATION.txt), [Council](recoil-drive-verification/COUNCIL.md), [four checked primary PDFs](../PAPER/recoil-drive/MANIFEST.json). No earlier reception, no isolated complete wormhole, no Git push.

## Retarded magnetic dipole, direction of recoil matter, and a shorter but forward echo

Exact Gauss–Codazzi/Maxwell projection excludes a smooth timelike join from the charged accelerating dust exterior to electrovac independent of the recoil cut shape in the graph class. If the interior transmits a single conserved null stream, the flux signs instead force dust to exit the throat at that cut, requiring earlier upstream preparation. The l=1 physical combination \(Nb=-E_1+(Q/2)\kappa_1\) removes the gauge displacement contribution. Two deformable cuts pass the retarded *partial* Robin load test; rigid/Maxwell-adapted recoil cuts or a physically frozen opposite cut do not. Refined Laplace agreement 0.203%; exact signal front 3.1290475 T, not the grid peak or an earlier station read.

Fixed smooth Kundt spheres forbid positive nonzero mean dust in that ansatz. A separate exact spherical Einstein–Maxwell solution with a finite positive entering stream and a fixed affine mirror gives local proper echo 1.5707356985 a/c at epsilon=0.001 vs pi/2 in the cold control. Independent derivative -0.0606317699968; the patch still has a certified temporal covector. No full semiclassical junction or selection-to-earlier-bit channel. [Derivation](../chronos/chronos_next_drive/DIPOLE_JUNCTION.md) · [test receipts](dipole-junction-verification/VERIFICATION.txt) · [Council](dipole-junction-verification/COUNCIL.md) · [primary papers](../PAPER/dipole-junction/MANIFEST.json). Local results only; no push.


## Stress-balanced ERN dipole and finite non-wormhole wall gate

Closed the generalized-even linear Einstein–Maxwell equations independently for compact toroidal current plus its mechanical reaction, using invariant Z (flux density + angular extrinsic curvature at a static cut). Radial force balance requires opposite-sign current somewhere in the support in the stated diagonal holder; exact spherical positive preload gives DEC slack, but no constitutive switch or nonlinear work law. Closed-form finite-cut Green functions distinguish a passive static suppression proportional to cut depth squared from a negative-load zero mode. The mechanical term reduces the sampled static moment by 19.66%; cold pulsed peak amplitudes remain about 3.1–3.3e−5 on the two Neumann cuts, while analytic fronts delay from 32.464 to 175.381 a/c. The signed local MP echo changes by 3.83946e−7 a/c, and the separate supported synchronized BR/RN clock is strictly forward. [Derivation](../chronos/chronos_next_drive/CURRENT_DRIVE.md).

Pivoted beyond wormholes: in a prescribed smooth late stationary Krasnikov pair a finite strict future-timelike route returns to the same exterior clock −5.5 geometric time units, including caps/bridges. Direct tensor projections prove NEC violation and a transverse density integral no greater than −ln²(2/δ)/(16 ln(R1/R0)); the smooth example evaluates −0.7955793 against −0.3898953. This is a source requirement, not an ADM or null-geodesic average and not a formed physical device. [Wall proof](../chronos/chronos_next_drive/KRASNIKOV_WALL.md) · [Verification](current-drive-verification/VERIFICATION.txt) · [Council](current-drive-verification/COUNCIL.md) · [Four primary papers](../PAPER/current-drive/MANIFEST.json). No evidenced earlier bit or Git push.

## Krasnikov: ตัด trace-free wall และทดสอบ pp ที่รอด trace ด้วยแหล่งที่ตีพิมพ์จริง

ตรวจ \(FR=-2\nabla\cdot(F\nabla p)+F|\nabla p|^2/2,\ C^2=(\Delta p)^2/3\) และ Euler/□R divergences จากเทนเซอร์ตรง. เมื่อ anomaly มาตรฐานและไม่มี extra trace ทั้งสองข้างของสมการ trace มีเครื่องหมายตรงข้ามสำหรับ wall ที่ไม่คงที่; radial flat-jet uniqueness ตรวจซ้ำแม้ไม่กำหนดเครื่องหมาย anomaly. สำหรับ minimal, zero-flux radial Wick square เป็นคลาสย่อยที่ตก; absolute QEI บน pre-onset GH diamond ให้ signed log −0.31338109 ที่ภาระ \(G_{KK}/8\pi=-3.49557167\), จึงตัด homothetic macro regime แบบมีเงื่อนไข แต่ฐาน curved bound ยังไม่ประเมิน.

เปลี่ยน \(g_{uv}\) เป็นค่าคงที่แล้วย้าย axial tilt ไป \(g_{uu}\) ได้ prescribed pp comparator ที่รักษา −5.5 ในทางเรขาคณิตของคู่ที่ formed. ท่อเดียวมี temporal function; ใน in-vacuum ของ smooth pp, nonlocal logarithm ให้ exterior \(T_{uu}(r/L=1.5)=-0.00178785560193\,N\hbar/L^4\) แม้ geometry ตั้งให้แบน. ไม่มี compact classical source ที่ชดเชยได้; สมมติ NEC แต่ปล่อย tail ก็ชน zero transverse integral. แยกตรวจ finite \(v\)-dependent Kerr–Schild caps แบบ exact: \(R=H_{vv}\), \(C^2=R^2/3\), Euler เป็นศูนย์ และอนุพันธ์รวม; conformal + trace-free ไม่รองรับ compact caps ทุกสเกลใน ansatz นี้. [Derivations and scope](../chronos/chronos_next_drive/KRASNIKOV_QEI.md) · [Replay](krasnikov-qei-verification/results.json) · [Council](krasnikov-qei-verification/COUNCIL.md) · [Primary papers](../PAPER/krasnikov-qei/MANIFEST.json). ไม่พบหลักฐานก่อตัวของท่อหรือการอ่านบิตย้อนหลัง; ไม่แก้เว็บไซต์.


## Incoming pp repair fails even without state symmetry; an exact null-flux source control requires optical memory

Proved complete-plane \(\mathcal Q_v=\hbar\langle d\Gamma(p_v)\rangle\) for the regulated packet domain, not arbitrary curved ANEC. With exact \(vv=0\) and separately NEC ordinary matter, regular incoming state must remain in-vacuum. Positive invariant Hadamard covariance difference has zero \(p_v\) after matching; tilted NEC forces transverse constants for \(\xi<1/2\), and minimal/conformal cannot use an exterior constant to repair the LM tail. The remaining vacuum flow has zero transverse classical residual integral for compact profiles of either sign. Near-zero normalized in-packets at finite energy and transverse RMS obey \(P_u P_v\ge\hbar^2\mathcal N^2(m^2+R_\perp^{-2})/2\).

Numerical in-Fock squeeze on original wall: local axis \(T_{vv}\) is negative in incoming and plateau samples, but \(P_v/\hbar=1.15089846539\) and finite window gives 1.15089846485 on the plateau. No fit to geometrical source assumed. Finite \(H(u,v,Y)\) caps have \(G_{vv}=0\), with curvature² vv terms pure boundary and a distinct negative conformal trace budget. Verified positive Einstein–Maxwell optical control changes the transverse screen with \(a'(1)=-0.281362765141\) even though the exit geometry is locally flat; no finite aperture or chronology claim. [Derivations/next gate](../chronos/chronos_next_drive/PP_NULL_MOMENTUM.md) · [Results](pp-null-momentum-verification/results.json) · [Council](pp-null-momentum-verification/COUNCIL.md) · [Primary papers](../PAPER/pp-null-momentum/MANIFEST.json). No earlier bit was observed.

## Finite aperture: ตรวจการเปลี่ยนเครื่องหมายโดยปล่อยนาฬิกาและ transponder ตกอิสระ

ทำงานต่อจาก checkpoint สาธารณะ 3c4f562 โดยใช้สำเนาแยกและไม่ push งานวิจัยรอบนี้. กราฟ positive kinetic มี finite transverse support, endpoint recoil ทั้งคู่, Ward identity อันดับหนึ่ง และ retarded field ไม่มี branch dependence ก่อน modeled front. Shared exact Hamiltonian slice มี ADM 4.5. Pure-gauge regression ยืนยันว่าขาดการเคลื่อนปลายทางหรือนาฬิกาจะได้ echo ปลอม.

OFF/ON หลัก 6.6024510290/6.6026271041. ที่ระยะคงที่ 8, สแกนพบ contrast เปลี่ยนเครื่องหมายที่ช่วง [1.1, 1.2]; sample x=1.60 ให้ -0.00033942133 เพราะ endpoint drift แม้ light term เป็นบวก. Proxy ทั้งหมดมี temporal t (global h00 ≤ 0.092348224); ไม่มีสัญญาณกลับก่อนส่ง. Flat quotient ก็ classify เป็นเรขาคณิตย้อนหลังได้ตรงตาม analytic control แต่ไม่ใช่อุปกรณ์. [Derivations](../chronos/chronos_next_drive/FINITE_APERTURE_SOURCE.md) · [Replay](finite-aperture-source-verification/VERIFICATION.txt) · [Council](finite-aperture-source-verification/COUNCIL.md) · [PDF manifest](../PAPER/finite-aperture-source/MANIFEST.json).

## Finite closed scalar pump: local negative expectation, conformal first response, conserved particle work

ต่อจาก finite-aperture ที่ผ่าน 430 tests. ซ่อม caveat ของ box truncation เดิมด้วย 3+1 continuum causal log; ปั๊มและ field แลก stress divergence แบบตรงข้าม. Pair spectrum ให้ Gaussian coefficient 0.212961201500; retarded 1+1 radial image solution ให้ pump loss 0.212961201498; relative defect 8.25e-12. หา geometric bound จาก spherical constraints และ retarded bubble, ไม่ตัดหางใส่ flat cap. First-order quantum Weyl เป็นศูนย์ แม้ matched Tkk เฉลี่ยมีเครื่องหมายลบที่ช่วงแคบ. Vacuum RMS reference ใหญ่กว่าค่า mean ของตัวอย่าง sigma=.001 อย่างมาก; ไม่ได้ใช้เป็น full stochastic geometry.

Compact-shell late interior ให้ exact cancellation ของ Wick-square order g; ใช้เป็นสถานที่ทดสอบ second Born ที่ไม่มี local RV,V² หรือ pump cross term. [Derivation](../chronos/chronos_next_drive/CLOSED_SCALAR_PUMP.md) · [Verification and runs](closed-scalar-pump-verification/VERIFICATION.txt) · [Council](closed-scalar-pump-verification/COUNCIL.md) · [PDF manifest](../PAPER/closed-scalar-pump/MANIFEST.json). ไม่พบข้อมูลรับก่อนเลือกและไม่มี push.

## 2026-12-03 — ปั๊มทรงกลมมี late Ricci แต่ไม่เปิด CTC; Brill echo ผ่านเฉพาะสถานีทดสอบ

[Compact pulse](../chronos/chronos_next_drive/LATE_SCALAR_STRESS.md): real W1 หายเมื่อปลายทั้งคู่อยู่ใน late ball; coincidence-first damping สร้างสัญญาณปลอม −1.04513e−3. รวม 11+02+20 ก่อนเอา regulator ออกแล้วได้ nonzero minimal trace ที่ (2,0) และ (2,0.35). Compact pair work 0.0143094894986 และ retarded recoil 0.0143094920730 ต่อ λ²/L; ไม่ระบุเครื่องหมาย Weyl ที่ split audit ยังเปลี่ยนตามการละเอียด. ต่อให้ curvature ใหญ่ขึ้น smooth spherical regular-center class เดิมก็ stably causal จาก simply connected 2D double; ปิดทางนี้สำหรับสัญญาณตาม metric cones ไม่ใช่ no-go ทั่วไป.

[Brill–Taub–NUT](../chronos/chronos_next_drive/COMPACT_HORIZON_STATION.md): exact source-free Einstein–Maxwell, compact S³ preparation, selected one-sided continuation. สอง null legs กลับถึงเหตุการณ์คนละจุดบน station clock ด้วย Δτ/n=−12.5801881746 ใน fixture; D=P คือเกณฑ์ของ one-wrap echo ไม่ใช่ onset ของ CTC. ข้อขัดแย้งเมื่อใส่สถานีจริง: ที่ actual compactly generated horizon, fluid core ที่มี positive enthalpy ให้ Tkk>0 แต่ Einstein + NCC horizon rigidity ต้องให้ Tkk=0. ไม่ได้คำนวณ nonlinear fate ของ H, device ที่สร้างหลัง H, หรือช่องบิตจาก common preparation. ไม่มีผลสังเกตการส่งย้อนหลัง. [Results](late-scalar-stress-verification/results.json) · [Council](late-scalar-stress-verification/COUNCIL.md).

## 2026-12-03 — Slit: บิตในสมการกลับถึงสถานีเดิม แต่ไม่มีเสถียรภาพหรือแหล่งสสารปกติ

[Exact slit station](../chronos/chronos_next_drive/SLIT_SOURCE.md): ใน \(Q_e\times S^2\) ที่ cap เรียบ, two-leg ray give −3/16; uncut +29/16. ทำต่อถึงสอง scalar \(l=0\) ที่มี reciprocal local relay ตัวเดิม, zero prep และ source \(b J_A\) อยู่ในอนาคตท้องถิ่นของจุดเลือก. Fixed-background equations มีคำตอบ smooth เดียวสำหรับ b=0,1 ที่ทดสอบ: อ่าน [0,1] ที่ proper offset −17/32; relay off [0,0]. วงปิดบังคับ net source moment ศูนย์ก่อนลดเป็น Volterra; numerical relay converges. Arbitrarily small common prep perturbation ทำให้ one-sided ∂uA ที่ H ต่างกัน ε/2 จึงไม่ใช่ช่องที่ทน noise หรือควบคุมทุก feedback policy.

ใน complete spherical NCC factor รัศมีต้องคงที่และ radial NEC อิ่มตัว. Regular Maxwell/Born–Infeld ไม่ให้ p_perp ที่แปรตาม K; electric square-root Lagrangian ให้ exact support แต่ D_E=0 และให้ coupled evolutions ที่ curvature ต่างกันจากข้อมูลเดียวแม้บน uncut globally hyperbolic product. เพิ่ม Maxwell kinetic ใด ๆ คืน flux rigidity. Canonical signal stress ไม่เข้ากับ saturation เดิมเมื่อส่วนอื่นยัง NEC. ไม่อ้าง finite physical controller หรือผลสังเกตย้อนหลัง. [ผลคำนวณ](slit-source-verification/results.json) · [Council](slit-source-verification/COUNCIL.md).


## Finite Gott: incoming-sheet screen and endpoint comparators

คงข้อมูลงานเดิมและเพิ่ม [finite-ribbon derivation](../chronos/chronos_next_drive/FINITE_GOTT.md), [replay data](finite-gott-verification/results.json) และ [source matrix](finite-gott-verification/PRIMARY_SOURCES.md). Exact NG ใน flat spacetime รักษาปลายปิดและสี่โมเมนตัม; finite positive ribbon ใน GR ขาเข้าเป็นโมเดลแยก. Green-centroid, perimeter และ flux affinity ให้ strict exclusion ที่ \(\alpha=1.08\); kick ที่ inherited witness เหลือน้อยกว่าครึ่งอย่างมีขอบเชิงวิเคราะห์. High-density analytic existence อยู่คนละ regime กับ numerical candidates \(\alpha=1.45\) (sample residual \(2.64317436\cdot 10^{-6}\)) และ \(1.50\) (\(1.88643911\cdot10^{-7}\)). Pilot ที่ไม่ลู่เข้าไม่ตัด surface. ตรวจอิสระ normalization, geometric assumptions และ fixed-point proof. ไม่มีผล postcollision, matched EAH หรือสถานีรับบิตก่อนเลือก. ไปต่อที่ smooth characteristic collision และ optical escape gate.


## Cross-ribbon: local nonlinear vacuum evolution and calibrated forward echo

[รันและสมการ](../chronos/chronos_next_drive/CROSS_RIBBON.md), [ข้อมูล](cross-ribbon-verification/results.json), [การตรวจคัดค้าน](cross-ribbon-verification/COUNCIL.md). Recenter affine pp ในโดเมนแยกก่อนชน; cap estimate ให้ vacuum clearance ≥.0125L สำหรับกล่องใหญ่สุดที่ α1.50, และ incoming Jacobi error bound <.028. Corrected mixed-jet reflection หลัง blind check และรันซ้ำ 12 เคส. ที่ finest: echo .599063304ℓ / .598700872ℓ สำหรับ α1.08/1.50 เทียบ .600000000ℓ flat, ความต่างอธิบายได้ถึง 1% ด้วย leading tidal term. ตรวจ direct Ricci off-axis และ box convergence; ไม่ extrapolate beyond domain. ไม่มีข้อมูลย้อนหลังและไม่ติดตาม matter หลังชน.


## AF ribbon: true constraints, calibrated energy and pp–Kerr junction obstruction

[Derivation](../chronos/chronos_next_drive/AF_RIBBON.md) · [Results](af-ribbon-verification/results.json) · [Primary sources](af-ribbon-verification/PRIMARY_SOURCES.md). Smooth compact canonical massless Vlasov solves maximal AF constraints uniquely within the stated conformal family; not exact pp exterior or an evolution. Green barriers give strong finite-amplitude and thin-limit line diagnostics; cutoff of two-beam floor derived independently from −Δlogψ. Adversarial check covers ADM scaling, actual source aperture Tkk>0, direct non-null Weyl and null no-impulse rank. Three new arXiv PDFs and two existing reference copies verified. No collapse, outgoing global connector or past-bit data.


## 2026-12-03 — Exact Kerr clock witness and compact-spectrum scalar gate

ต่อจาก AF ribbon: จับ finite-\(u\) infall ด้วย horizon-regular charts, บังคับ test station ผ่านรอบ ring และประกอบ same-station loop; independent referee ตรวจ finite-\(v\) station route ด้วย inequalities ใน ingoing chart. ทั้งสองใช้ analytic extension ที่เลือกเอง. Scalar ODE แยกตัวแปรและ Wronskian, 3 spins, ควบคุม \(\omega\to0\); พิสูจน์ divergence แบบ one-sided Fourier–Laplace ของ proper-time stress integral สำหรับ strict-band data ไม่อาศัยการ extrapolate cutoff. สถานี/ผู้ส่งสารเป็น test curves; ไม่ได้แก้ nonlinear collapse, semiclassical stress หรือแสดง late-bit intervention.

[Derivation](../chronos/chronos_next_drive/KERR_PACKET_GATE.md) · [Numbers](kerr-packet-verification/results.json) · [Reproduction](kerr-packet-verification/VERIFICATION.txt) · [Primary-source notes](kerr-packet-verification/PRIMARY_SOURCES.md) · [Council](kerr-packet-verification/COUNCIL.md) · [PDF archive](../PAPER/kerr-packet/MANIFEST.json)


## 2026-12-03 — Retarded first-jet notch vs approach dose; incoming corner gate

ต่อจาก exact Kerr strict-band: เปลี่ยนเป็น \(C_c^\infty(v)\), derive sharp causal offset และ Laplace transfer; derivative notch ตัด horizon growth แต่ไม่ตัด real-\(\omega\) reflection และ proper-time exposure สำหรับ late translated test observers. ตรวจ constraint discriminators ของ Kerr inner corner และคำนวณจริงใน one-ended Israel/Maxwell control: รากล่างถูกข้ามที่ \(v=.594995377051\), field/clock forward, ตรวจ launch threshold \(v_{\rm crit}=.514692455288\) ที่ \(r=.399\). ไม่ใช้ spherical root เป็น Cauchy-boundary crossing, ไม่ใช้ fixed scalar test เป็น nonlinear result. [Derivation](../chronos/chronos_next_drive/FINITE_V_RETARDED_GATE.md) · [Results](finite-v-collapse-verification/results.json) · [Verification](finite-v-collapse-verification/VERIFICATION.txt) · [Primary sources](finite-v-collapse-verification/PRIMARY_SOURCES.md) · [Council](finite-v-collapse-verification/COUNCIL.md) · [PDFs](../PAPER/finite-v-collapse/MANIFEST.json)


## 2026-12-03 — True incoming Kerr corners and signed spin-profile obstruction

ผ่านด่านเรขาคณิตของ exact finite-v sheet ด้วย analytical proof and ray/Jacobi RK4 across both horizons; distinct outgoing branch, Komar and Raychaudhuri vacuum controls. Derived an all-tilt diameter bound on the selected inner collar; derived per-ray affine/shape shear budget and rejected artificial half lengths. One prescribed chiral free-sheet control matches total \(C_Y/(8\pi)=.05\) while failing boost/diffeomorphism-invariant polar normal curvature at the fixed exterior Kerr cut. Positive/negative density integrals on an inner cut tend to opposite \(O(M^2)\) values as net spin vanishes. Still no physical collapse matched, no metric perturbation evolution or earlier bit. [Derivation](../chronos/chronos_next_drive/INCOMING_KERR_CORNER.md) · [Data](incoming-kerr-verification/results.json) · [Verified replay](incoming-kerr-verification/VERIFICATION.txt) · [Sources](incoming-kerr-verification/PRIMARY_SOURCES.md) · [Council](incoming-kerr-verification/COUNCIL.md) · [PDFs](../PAPER/incoming-kerr/MANIFEST.json)


### 2026-12-03 — Regular-vertex cap gate (exact Kerr cut)

The deep cut \(a/M=.05, r=.9r_-\) has \(m_H/M=-19.2871325371\), not an ADM mass. Independent re-derivation compared the integrated cross-focusing relation and per-ray area concavity, obtaining a nonnegative finite-cut Hawking mass for a regular embedded outgoing cone in vacuum/DEC with nonpositive inward expansion at the end only. Equality would force zero normal-bundle curvature, excluding rotating Kerr equality. The negative mass is robust to the quadrature; the unique mass-sign crossing leaves a radial (not proper-distance) layer of width \(2.0766321\times 10^{-7}M\). The signed axis-average inverse converges, yet the \(0.1\) belt needs \(0.9627170 M^2\) versus a capacity of \(0.1462659 M^2\) for the specified family of closed low modes. The half-shoulder passes the sign test only. No simulated or physical information returned before its choice.

[Derivation](../chronos/chronos_next_drive/INNER_VERTEX_CAP.md) · [Numerical ledger](inner-cap-verification/results.json) · [Council](inner-cap-verification/COUNCIL.md) · [Replays](inner-cap-verification/VERIFICATION.txt) · [PDF archive](../PAPER/inner-cap/MANIFEST.json).


### 2026-12-03 — Exact outgoing Kerr half-shoulder recuts

Positive terminal Hawking mass does not certify a finite past Kerr overlap. The true outgoing cut at \(r=.999833r_-\) has \(m_H/M=-.000146665409\) and strictly negative inward expansion; an analytic full-sphere lower bound \(\alpha>1.0056\) excludes this connected exact overlap under the regular-vertex vacuum/DEC hypotheses. For shorter overlaps, weighted cross-focusing rejects homothetic Kerr-shape transport, and endpoint Hodge torsion gives a normalized affine rate floor \(3.0263\times10^6\); slow-spin endpoint coexact action scales \(2\pi^2(a/M)^{-3}\). The constant boost to BL unit normals fails even at the half-shoulder, and frozen inner-horizon evolution amplifies incoming mismatch. These are necessary discriminators, not an actual cap, one-ended prep, selected extension or earlier unconditional signal.

[Derivation](../chronos/chronos_next_drive/KERR_SHOULDER.md) · [replay](kerr-shoulder-verification/results.json) · [verification](kerr-shoulder-verification/VERIFICATION.txt) · [papers](../PAPER/kerr-shoulder/MANIFEST.json).


### 2026-12-03 — Affine vacuum intrinsic shooting and thin-pulse limit

A smooth chiral trial, evolved from a flat regular vertex with exact tip data and no inserted torsion, matches the target cut area and total \(J\). The best-resolved pulse has outgoing \(\theta_L>0\) but integrated inward expansion \(+11250.5157\) instead of \(-19.18098\), torsion action \(5637.8242\), and a distinct signed axial profile. Cross-focusing and weighted identities agree independently with the integration. In the fixed-profile thin scaling, focus and torsion produce a Cauchy–Schwarz bound \(I_\zeta\ge (8\pi J/R_f^2)^2/(4\int h)\); the analytic lower bound is \(81.1859\), exceeding the Kerr limit \(6.2845\). This does not reject diffuse multi-stage control, different initial data or one-ended constructions by other methods. Neither a Kerr overlap nor a physical time-travel signal was realized.

[Derivation](../chronos/chronos_next_drive/KERR_NULL_SHOOT.md) · [numerical replay](kerr-null-shoot-verification/results.json) · [verification](kerr-null-shoot-verification/VERIFICATION.txt) · [papers](../PAPER/kerr-null-shoot/MANIFEST.json).


### 2026-12-03 — Distributed WKB spin and stored torsion

Joint tail averaging of stored mean torsion and fast shear production gives a whole-axis charge floor \(22.2210106\) at the positive \(a=.05M\) subinner cut, vs conservative upper \(6.2852784\). This covers arbitrary smooth axially symmetric moving reference (including meridional axial shift) in the prescribed single-phase nonstationary WKB limit, not general finite-amplitude vacuum data. A signed equatorial belt floor \(343.2553\) includes upper-bounded angular drift; a separate exact conformally axisymmetric final interval of \(1.1\times10^{-4}\) costs at least \(6.6192292\). A moving-base WKB trial fits \(J=.05M^2\) but fails full cross-focusing. The fixed smooth reference comparator resolves non-averaged vacuum optical and torsion transport toward the limit. This closes a construction class, not chronologically earlier information transfer or all regular preparations.

[Proof](../chronos/chronos_next_drive/KERR_DISTRIBUTED_GATE.md) · [results](kerr-distributed-verification/results.json) · [verification](kerr-distributed-verification/VERIFICATION.txt) · [PDFs](../PAPER/kerr-distributed/MANIFEST.json).

### 2026-12-03 — Smooth Kerr–Schild core / same exterior clock

- [Derivation](../chronos/chronos_next_drive/KERR_SCHILD_CORE.md) · [Replay](kerr-schild-core-verification/results.json) · [Source delta](kerr-schild-core-verification/PRIMARY_DISCOVERY.md) · [Manifest](../PAPER/kerr-schild-core/MANIFEST.json).
- General \(F\) fixed Kerr congruence: strict flat-to-Kerr NEC obstruction, high-order time/angular cross-check, sharp peak and weighted exposure infima, plus mandatory sign-changing first exit of an NEC positive-\(H\) flat KS collar even if \(k\) may vary. Most restrictive peak ray at \(|\cos\theta|=.0094951052\) for subinner benchmark: \(1.452920327\times10^9 M^{-2}\). Worst optical exposure is instead equatorial (\(1.546179547\times10^9 M^{-2}\), not ANEC).
- Positive deposit alone stays temporal despite transverse NEC violation. Sign-changing family: thresholds \(.4859088693<.6379809866\) for KS slicing vs axial chronology in horizonless control. Free courier orbit and radial legs yield \(\Delta\tau=-.080218208094M\) at \(r=4M\); stationary model is already totally vicious and needs prescribed exotic stress. Exact Kerr slab blocks same-end return for the subinner benchmark despite successful infall. No verified bit control, source evolution or backreaction.


### 2026-12-03 — Li–Yu outer data, optical prediction and extension gate

[Derivation](../chronos/chronos_next_drive/LI_YU_CAUSAL_FRONT.md) · [Results](li-yu-causal-front-verification/results.json) · [Sources](li-yu-causal-front-verification/PRIMARY_DISCOVERY.md)

- For \(R_0>r_+\), \(p_\phi=0\) exact outward normal atlas gives true earliest front and uniform \(\partial_b\theta\ge\cos(|a|/R_0)-(|a|/R_0)^4/12\), verified against independent elliptic quadrature. Exact delay from equator to pole bounded by \(a^2(1/R_0-1/r)/2\); not a coordinate-only proxy for the same-station cutoff.
- Static equator benchmark \(M=1,a=.05,R_0=3,r=4\): proper time to Kerr-subset front \(1.686766085786M\). Forward same-clock round trip has \(+0.607574302293M\) and margin to front \(0.404485349178M\). These are geometric controls, not sourced transfer.
- Open isometric first-exit inclusion for \(D^+\) means an extension that preserves the old achronal prep cannot send to any earlier read still in the original Cauchy future. A full late exterior station in a verified collapsed Kerr DOC therefore does not become a candidate by postulating a Kerr inner continuation.


### 2026-12-03 — Post-\(D^+\) Vaidya controls

[Derivation](../chronos/chronos_next_drive/VISIBLE_CAUCHY_GATE.md) · [Numerics](visible-cauchy-gate-verification/results.json) · [Primary gap matrix](visible-cauchy-gate-verification/PRIMARY_DISCOVERY.md)

- Complete one-ended smooth initial slice \(T_0=-2L\), positive null dust and final \(M=.025L\); finite regular station crosses actual ambient \(D^+\) from the whole slice via outgoing tip generator. Verified smooth-onset truncation and convergence from finite-radius origins.
- Standard answer still temporal (\(+.412912101845L\) post-cut echo); imposed late Schwarzschild cross-gluing yields \(-.389871773792L\) at same clock with both events beyond original D+, and sharp station threshold \(D>2(x_R-B)\). No claim about formation, regular filling of the excisions, or controllable intervention.
- Finite matched-mass preload changes actual initial annulus \(2.55L<r<2.75L\), producing \(+.001367376117L\) clock-front shift. This cannot be used as a late command under common initial data. Nonspherical naked-horizon work has trace/regularity evidence, not a selected measurable continuation.

### 2026-12-03 — Ori hybrid period, pure-trace taper, and reference core cut

[Derivation](../chronos/chronos_next_drive/ORI_HYBRID_GATE.md) · [Results](ori-hybrid-junction-verification/results.json) · [Verification](ori-hybrid-junction-verification/VERIFICATION.txt)

- Literal Schemoul v1.0 circumference \(L_zL_*=20\) m versus \(2\pi L_0=125.6637\) m under the direct coefficient identification. Period-normalized \(L_0=3.1831\) m, yet \(s_3>8.3\) m under the two shown Ori stages; fails the positive inner orbit test independently of the Stage 2 profile.
- Necessary dust current gate in the cosine band implies \(1/H_3\le(L_0+s_3)/4+1.5w<L_0+s_3\), even with nonmonotone \(H\). The first round sphere is trapped if \(H_3\) is kept there. The same-end LTB corollary additionally assumes the earlier regular spherical exterior.
- Exact reference core has a sharp finite-side exit criterion verified by symbolic and independent numerical checks. This restricts use of the core-only proof, not the actual development from complete initial data. No proof of physical backward signalling or universal prohibition.
