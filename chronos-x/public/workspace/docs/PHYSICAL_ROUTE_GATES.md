
# CHRONOS-X · เกณฑ์คัดเส้นทางที่อาจส่งข้อมูลย้อนสู่อดีตได้จริง

30 พฤศจิกายน 2026 JST · งานต่อเนื่อง, **ยังไม่มีการส่งข้อมูลย้อนอดีต หรือการสร้างแหล่งกำเนิดที่ทำให้เกิดได้**. งานนี้ทดสอบเงื่อนไขจำเป็นของสองเส้นทางที่ต่างกัน; ไม่ใช่ทฤษฎีบทห้ามการย้อนเวลาทั่วไป.

## 1 · สิ่งที่จะนับว่าเดินหน้า

เริ่มจากส่งข้อมูลหนึ่งบิตก่อนมนุษย์. ให้ E เป็นเหตุการณ์ที่แหล่งกำเนิดเลือกและป้อนบิตที่เพิ่งสร้างอย่างอิสระ และ R เป็นเหตุการณ์ที่ตัวรับถอดรหัสและปิดผนึกบันทึก ทั้งคู่อ้างอิงเหตุการณ์บนเส้นโลก timelike ของห้องทดลองเดียวกัน. แบบจำลองต้องทำนาย causal front ที่ทำให้ \(\tau(E)-\tau(R)>0\) เกิน uncertainty และใช้พลังงาน สภาวะควอนตัม แรงพยุง และผลย้อนกลับของ **การส่ง** นี้ร่วมกัน. หาก E และ R อยู่บนเส้นโลกเดียวกันและช่องส่งสัญญาณในเรขาคณิตเดียวเชื่อม \(E\to R\) แบบ future causal ขณะที่ \(R\ll E\) บนเส้นโลกนั้น จะได้วง causal ที่มีช่วง timelike. ค่าเร็วกว่าเส้นภายนอกเฉย ๆ, peak/group delay, เลือกข้อมูลหลังทดลอง, เปลี่ยน origin หรือรายงาน \(H\) จากรูปที่กำหนดไว้ไม่ผ่านเกณฑ์นี้.

การทดลองต้องกำหนดล่วงหน้าว่ายอมรับข้อมูลอะไร บันทึกทุก trial มี channel-off/sham, ตรวจเวลาและตัวรับอิสระ แยกข้อมูลรั่วไหล และทดสอบซ้ำ. โปรโตคอลนี้ใช้คัดหลักฐานของ **อุปกรณ์ส่งบิตที่ควบคุมได้** ไม่ได้สมมติว่าทุกจักรวาลที่มี CTC อนุญาตให้เลือกบิตได้ตามใจ. ผลทดลองจริงของนาฬิกาต่างระดับเป็นบวกสำหรับ differential proper time ไม่ใช่บวกสำหรับการส่งบิตย้อนอดีต.

## 2 · ผลเชิงคณิตศาสตร์: เกณฑ์ NEC ของแกนเรียบ

เหตุจูงใจ: [Frolov–Krtouš–Zelnikov, PRD 108, 024034 (2023), §§II.D,V,VI](https://arxiv.org/html/2305.03887) มี same-exterior CTC แบบมีเงื่อนไขและ lapse holonomy จากเปลือกมวลสนามอ่อน. 4π คือมุมรอบแกนตัดของริง ไม่ใช่วงเดินทางของผู้โดยสาร. แบบจำลองเริ่มจากริงเชือกแรงตึงลบ ไม่ได้สร้างจากสสารปกติ. [Gibbons–Volkov (2016), Eq. 33](https://doi.org/10.1016/j.physletb.2016.07.012) ให้สเกลแรงตึงที่สอดคล้องในกรณี conical line source. คำถามที่ใช้ตัดสิน: แทนส่วน singular ด้วยแกนเรียบโดยทำให้ NEC เป็นบวกทุกทิศ และยังคงกรวยเดิม ภายใต้สมมาตรที่ระบุ ได้หรือไม่?

ใช้ Einstein gravity 4 มิติและเมตริกแกนตรงสถิตแนวทแยง \(ds^2=-e^{2A}c^2dt^2+dr^2+f^2d\phi^2+e^{2B}dz^2\); \(\phi\sim\phi+2\pi\); \(r\) เป็น proper radius; \(f>0\) สำหรับ \(0<r\le R\); smooth axis \(f(0)=0,f'(0)=1,A'(0)=B'(0)=0\) และไม่มีผิวกระโดดที่ R. นิยาม \(N_i=R_{\hat t\hat t}+R_{\hat i\hat i}=\kappa(T_{\hat t\hat t}+T_{\hat i\hat i})\), \(\kappa=8\pi G/c^4\); ไม่มี mixed flux ใน ansatz นี้. ตรงรอยต่อกรวยบริสุทธิ์ให้ \(A=B=A'=B'=0,\ f'=\beta\) หลัง normalize พิกัดภายนอก. \(\beta>1\) คือ angle excess.

จากองค์ประกอบ Ricci ใน orthonormal frame:
\[
N_r=-B''-(B')^2-f''/f+A'B'+A'f'/f,\qquad
N_\phi=A''+(A')^2+A'B'-f''/f-B'f'/f.
\]
ตั้ง \(S=A+B\), \(X=e^{-S}(f'+fB')\), \(Y=e^S(f'-fA')\). คำนวณอนุพันธ์ให้
\[
X'=-fe^{-S}\big(N_r+2(B')^2\big),\qquad Y'=-fe^S N_\phi .
\]
ทั้ง \(X,Y\) จึงไม่เพิ่มเมื่อ radial และ azimuthal NEC เป็นจริง. ที่แกน \(X(0)Y(0)=1\); สำหรับขอบที่ \(X_R,Y_R>0\), **\(X_RY_R\le1\)** เป็นเงื่อนไขจำเป็น. สูตรผลคูณไม่เปลี่ยนเมื่อ rescale time หรือ axial coordinate ด้วยค่าคงที่. ที่กรวยบริสุทธิ์ \(X_R=Y_R=\beta\) จึงได้ \(\beta\le e^{-|S(0)|}\le1\). ไม่ต้องสมมติ \(A=B\), small warp, หรือ axial NEC. ขอบที่ผ่านไม่รับรอง NEC จุดต่อจุด.

ให้ \(I_r=\int_0^Rfe^{-S}N_r\,dr\), \(I_\phi=\int_0^Rfe^{S}N_\phi\,dr\). ได้ \(I_r=e^{-S(0)}-\beta-2\int_0^R fe^{-S}(B')^2dr\) และ \(I_\phi=e^{S(0)}-\beta\). ดังนั้น \(\min(I_r,I_\phi)\le 1-\beta\) แม้จงใจย้ายภาระไปอีกทิศด้วย warp. สำหรับ FKZ \(\beta=2\), เมื่อแปลง \(2\pi/\kappa\), อินทิกรัลของ null contraction แบบถ่วงน้ำหนักอย่างน้อยหนึ่งทิศ \(\le-3.025639\times10^{43}\ {\rm J/m}\). เป็น **ผลรวมแนวขวางที่นิยามข้างต้น ไม่ใช่ ADM mass, ANEC ตาม null geodesic หรือ QEI**. ตัวอย่าง warp สูงให้ \(I_\phi=+1.32012\) ขณะที่ \(I_r=-2.04060\); การตรวจเฉพาะทิศวงรอบอาจสรุปผิด. ทั้ง 7 profiles × 6 meshes ผ่าน flux identity; error สูงสุดที่ 1024 intervals \(5.54\times10^{-11}\).

## 3 · ผลสำหรับริงโค้งจริง: time-symmetric tube

กรณีนี้ไม่ใช้สมมาตรการหมุนในหน้าตัด. เลือกสไลซ์ที่ extrinsic curvature เป็นศูนย์ใน GR (\(\Lambda=0\)); สมมาตรตามแนวยาวของวงแหวนและ orthogonal orbit, วงโคจรไม่ยุบภายในท่อ; transverse quotient เป็นดิสก์เรียบ \(D\). เขียน spatial metric \(h=q+e^{2B}d\varphi_{\parallel}^2\), โดย \(q\) คือเมตริกของ \(D\) และ \(B\) คือ log ของสเกลแนวยาว (หารด้วยหน่วยอ้างอิงคงที่ก่อน log). Hamiltonian constraint และ scalar curvature ของ warped product ให้
\[
\kappa\int_D \rho\,dA=2\pi-\oint_{\partial D}k_g\,ds-\oint_{\partial D}\partial_nB\,ds-\int_D|\nabla B|^2dA.
\]
ที่นี่ \(\rho=T_{\hat n\hat n}\) คือ energy density ของ normal observer ของสไลซ์. ใช้ Gauss–Bonnet แบบ smooth disk และ outward-normal divergence. ต้องรู้ \(C^1\) metric boundary data ไม่ใช่เพียงค่าเมตริกที่ขอบหรืออัตราส่วนรัศมี.

ต่อขอบท่อกลมรัศมี \(s<a\) เข้ากับ **flat FKZ ring ก่อนเปิด shell ขับ lapse** โดยท่อไม่ครอบ mouths อื่น: \(q=ds^2+s^2d\theta^2\) ตาม collar, \(\theta\sim\theta+4\pi\), \(e^B\propto a+s\cos\theta\). ดังนั้น
\[
\oint k_g ds=4\pi,\quad \oint\partial_nB\,ds=4\pi\left(1-\frac{a}{\sqrt{a^2-s^2}}\right),\quad
\kappa\int_D\rho\,dA\le 2\pi\left(\frac{2}{\sqrt{1-(s/a)^2}}-3\right).
\]
**ที่ \(s/a<\sqrt5/3\approx0.74536\) ต้องมี \(\rho<0\) ที่บางจุด**. ตัวอย่าง \(s/a=0.1\) ให้ \(\int_D\rho\,dA\lesssim-2.9952\times10^{43}\ {\rm J/m}\) ใน normalization ของผลรวมหน้าตัด (ไม่ใช่ total axial Killing energy). ที่ \(s/a\ge\sqrt5/3\) ขอบนี้เพียงไม่ตัดทิ้ง ไม่ได้สร้างแหล่งที่ผ่าน WEC. ผลยังใช้ได้หากควบคุมความคลาดเคลื่อนของฟลักซ์ขอบได้ต่ำกว่า margin ลบ; การต่อเข้ากับ geometry ตอน drive จริงต้องคำนวณฟลักซ์ใหม่. \(K_{ij}\ne0\), ไม่มี Killing orbit แนวยาว หรือ topology หน้าตัดอื่น เป็นโจทย์ใหม่. อย่านำเงื่อนไข NEC ของแกนตรงไปอ้างเป็น NEC ของริงจำกัด.

**บริบท / ความใหม่:** [Comtet–Gibbons, §2 (1988)](https://doi.org/10.1016/0550-3213(88)90370-7) มีวิธีเชื่อมความหนาแน่นพลังงานกับ deficit/geometry ที่ time symmetry; [Dahia (1998), Eq. 25](https://arxiv.org/abs/gr-qc/9806090) และ [Frolov–Israel–Unruh (1989), §II](https://doi.org/10.1103/PhysRevD.39.1084) มี Killing flux/pressure และ internal structure ของสตริงใกล้เคียง; [Futamase–Garfinkle (1988)](https://doi.org/10.1103/PhysRevD.37.2086) แยกมุมจากมวลในแกนทั่วไป. ผลในรายงานเป็นการใช้อัตลักษณ์กับเงื่อนไขขอบ FKZ อย่างเจาะจงและการตรวจซ้ำ ไม่อ้าง priority. การหักล้างทำได้ด้วยข้อผิดพลาดใน constraint/normalization, หรือ solution ที่เข้า assumptions และให้ \(\rho\ge0\) ในดิสก์ทั้งใบที่มีฟลักซ์ขอบเกิน \(2\pi\). การเปลี่ยนสมมติฐานไม่ใช่การหักล้าง แต่เป็นวิธีหาทางเลือกใหม่.

## 4 · เส้นทางที่ยังควรตรวจ: แหล่ง Casimir ของ MMP ที่ระบุได้

[Maldacena–Milekhin–Popov, Eqs. 5.44/5.47 และ D.20–D.21](https://arxiv.org/html/1807.04726v3#S5.SS5) ให้ ground-state model ที่ energy ของเฟอร์มิออนขึ้นกับความยาว **ทั้งวง** ไม่ใช่ slider ของพลังงานลบ. นิยาม \(y=\pi\ell/d\), \(\lambda=d_0/d\), \(f(\nu)=L_{\rm field-line}/d\ge1\). เงื่อนไข stationary ของ Eq. 5.47 คือ
\[
\left\langle\left(\frac{y}{y+f(\nu)}\right)^2\right\rangle-\frac14-\frac{3\lambda}{4y}=0,\qquad \langle\cdot\rangle=\frac12\int_0^2(\cdot)d\nu .
\]
ด้านซ้ายเพิ่มอย่างเคร่งครัดกับ \(y>0\); ที่ \(y\to\infty\) ไป \(3/4\) และใกล้ศูนย์เป็นลบ จึงมีรากเดียว. เมื่อ \(\lambda>0\) รากสูงกว่าลิมิต \(\lambda=0\); \(f(\nu)>1\) เกือบทุกเส้น จึงได้ \(y_\infty>1\). อินทิเกรต geometry ของเส้นสนามใหม่ด้วย Gauss–Legendre 4 resolutions, ตรวจความยาวเทียบ polyline ในพิกัดเดิม: max difference \(3.61\times10^{-8}\) ใน 5 เส้นที่เลือก, \(y_\infty=2.347117860\) สอดคล้องกับ ≈2.35 ของต้นฉบับ. ลิมิต \(\lambda=0\) เป็น formal extrapolation ของสมการ reduced; เงื่อนไขการควบคุม EFT/fluctuation ดู Eq. 5.49 ไม่ใช่ใช้ \(d\to\infty\) จริงโดยไม่เพิ่มพารามิเตอร์อื่น.

เพื่ออ่านความหมายทางภารกิจ: **หาก** ใส่ time advance \(\Delta\) ในแบบคิดบัญชีเท่านั้น โดยตรึงเวลาในคอ \(\pi\ell/c\) และขากลับภายนอก \(\ge d/c\), ส่งกลับไปยังอดีตของ A ได้เฉพาะเมื่อ \(\Delta>(y+1)d/c\). แม้ในลิมิตที่ได้เปรียบที่สุดของการประมาณนี้ต้อง \(>3.347117860\,d/c\) ไม่ใช่เพียง \(\Delta>0\) หรือ \(>d/c\). นี่ไม่ใช่ขอบของ MMP **ที่ถูกขับจริง** เพราะแรงขับเปลี่ยน flight, state, exterior delay และ backreaction ร่วมกัน. การวิเคราะห์ perturbation ที่ควบคุมได้ต้องรายงานขอบบนของการเปลี่ยน round trip เทียบกับ static delay บน proper clock เดียว; อย่าเดาแค่ \(\Delta\).

งานใกล้ที่สุด: [Yukie Maeda, Zenodo v1.0, 2026](https://doi.org/10.5281/zenodo.23917339) linearized JT throat with driven mouths. ไม่เห็นเกณฑ์วง null ถึงในช่วงที่รายงาน; การหยุด solver ไม่ใช่คอพัง และมี failed gauge controls และการตรวจมนุษย์ไม่ได้ครอบคลุม derivation/code ที่ผู้เขียนแจ้ง (ดู §§V–VIII). PDF ฉบับเจ้าของข้อมูล [เก็บในคลัง](../PAPER/30_Maeda_2026_Driven_Quantum_Wormhole_Preprint.pdf), SHA‑256 05c186fccc3c2502a528dc42fde426012c5624a1d53bbcb04cf557a70b208691. **ทวนข้อมูลจาก archive โดยไม่รัน solver ของผู้เขียน:** ในกรณี R2, d/d0=1, δ=0.1, คงแรงขับ M=1024, คำนวณเวลาวนกลับบนหน้าปัดปาก 1 จาก 604 ตัวอย่างด้วย B = L − |Δ_net| ได้ค่าต่ำสุด +3.96510191073 เทียบสถิต +4.31488777715 (ลดประมาณ 8.1% แต่ยังมาหลังส่ง). นี่คือ post-processing ไม่ใช่ independent backreaction evolution. [ผล replay JSON](results/maeda_round_trip_replay.json). เพื่อไปต่อให้เริ่มจาก benchmark ที่ไม่ต้อง extrapolate: ตรวจ condition/gauge ของ reduced model ด้วยตัวแก้อิสระในช่วงที่เทียบได้ แล้วหา retarded response ที่รวม external driver และ state วงเฟอร์มิออนจริงก่อนเข้าใกล้เกณฑ์ ไม่ถือว่าการเปลี่ยน gauge คือ time shift.

## 5 · การตัดสินใจกับเส้นทางอื่น

| เส้นทาง | หลักฐานที่ตรวจ | เงื่อนไขให้กลับมาลงแรง |
|---|---|---|
| FKZ + สสารปกติ | ผ่าน chronology ในแบบจำลองที่สั่ง topology/negative ring ไว้; ผล §§2–3 ตัดทิ้ง NEC แกนตรง / nonnegative density ริง time-symmetric ที่ขอบกำหนด | เสนอ action/state ที่สร้าง stress ติดลบจริง หรือเปลี่ยน boundary/matching และพิสูจน์ด้วยคำตอบสมการ |
| Quantum self-supported throat | [MMP](https://arxiv.org/html/1807.04726v3), [Fu–Grado-White–Marolf](https://arxiv.org/html/1908.03273): แหล่งควอนตัมระบุได้ทางทฤษฎี แต่ MMP เป็นทางยาว; Fu–Grado-White–Marolf ผ่านชั่วคราว \(d+\) logs และต้องเทียบ Shapiro กับ exterior จริง | forced state + controlled return-front solution เป็นหลัก ไม่ใช่ปรับระยะหรือ time shift ตามใจ |
| Rotating geometry | [Gödel](https://doi.org/10.1103/RevModPhys.21.447), [Tipler](https://doi.org/10.1103/PhysRevD.9.2203), [Gott pair constraints](https://arxiv.org/abs/gr-qc/9404065): global solution/ideal infinite sources ไม่เท่ากับ formation from laboratory data; [rotating Ellis–Bronnikov (2026)](https://arxiv.org/abs/2610.29941) ใช้ phantom scalar และ finite observation window ไม่ครอบคลุมทุกโหมด | สารตั้งต้นและ evolution ทั้งหมด ตรวจ accessibility จาก exterior และความเสถียรนอกสมมาตร |
| Warp | [Sajeendran–Ralph (2025)](https://doi.org/10.1103/1gmk-3zdq) ให้ free-fall CTC บน metric construction; [Santiago–Schuster–Visser](https://arxiv.org/abs/2105.03079) ให้ข้อจำกัดในตระกูลและ premises ของตน; [Fuchs et al.](https://arxiv.org/abs/2405.02709) เป็น constant-velocity **subluminal**, ต่อให้สสารผ่านตามที่รายงานก็ไม่ให้ past bit | สร้างและขับ stress จาก action จริง พร้อม causal front ที่ไม่ขึ้นกับ shift gauge |
| Quantum circuits / holography | [Gao–Jafferis–Wall](https://doi.org/10.1007/JHEP12(2017)151) ใช้ boundary interaction และไม่ละเมิด causality; [Lloyd et al.](https://doi.org/10.1103/PhysRevD.84.025007) และ [การจำลอง P‑CTC ปี 2026](https://doi.org/10.1103/tm83-sxpm) ใช้ postselection; [Jafferis et al.](https://doi.org/10.1038/s41586-022-05424-3) เป็นควอนตัมโปรเซสเซอร์และมี [ข้อโต้แย้ง](https://doi.org/10.1038/s41586-025-08939-7) ไม่ใช่เวลาของเครื่องที่ย้อน | ผลแบบไม่คัดย้อนหลังบน earlier record อิสระ ถ้าข้อเสนอไม่เปลี่ยน ordinary channel การทำวงจรมากขึ้นไม่ได้ช่วย |
| Quantum gravity / chronology protection | [Topological censorship](https://arxiv.org/abs/gr-qc/9305017) ต้องมีเงื่อนไข causal/global และ energy; [Graham–Olum](https://arxiv.org/abs/0705.3193) เงื่อนไข self-consistent achronal ANEC ไม่ใช่กฎทั่วไปที่ทดลองได้; [KRW](https://arxiv.org/abs/gr-qc/9603012) ใช้ compactly generated Cauchy horizon สำหรับสนามที่ระบุ; [Ismail–Mattingly](https://arxiv.org/abs/2604.08511) เปลี่ยน gravity action, ไม่ได้พิสูจน์ทั่วไป | ทฤษฎีที่กำหนด state/observable และทำนายได้ในช่วงคุมการประมาณ พร้อมเทียบ physical signal |
| ไปอนาคตโดย proper-time differences | [Skytree optical-clock test](https://doi.org/10.1038/s41566-020-0619-8), [Grotti et al.](https://doi.org/10.1103/PhysRevApplied.21.L061001) ยืนยัน relative clock rate ทางกายภาพ; การขนส่ง clock ต้องรักษา phase หรือวัด rate อย่างจำกัดขอบเขต | positive control ที่แยก clock rate จาก signal delay; ไม่ให้เครดิตย้อนหลัง |

## 6 · ทำซ้ำ

~~~powershell
Set-Location ./
python .\chronos\ring_core_gate.py
python .\chronos\mmp_static_gate.py
python -m unittest discover -s chronos -p "test_*gate.py" -v
~~~

[rings JSON](results/ring_core_gate.json) · [ริง mesh CSV](results/ring_core_gate_mesh.csv) · [MMP JSON](results/mmp_static_gate.json) · [baseline route](RESEARCH.md). เดิม **+13 s** ยังอยู่ในซอฟต์แวร์ แต่ไม่เข้าไปในอัตลักษณ์ข้างต้นและอยู่ในคนละ geometry.

