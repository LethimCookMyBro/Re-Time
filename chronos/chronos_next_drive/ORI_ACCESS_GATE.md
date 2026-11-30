# Ori (2007): มีวงปิดในแกน แต่ผู้สังเกตภายนอกเข้าถึงข้อมูลได้หรือไม่?

เกณฑ์ของ CHRONOS-X ไม่ใช่แค่พบ \(g_{vv}<0\): สำหรับผู้สังเกตภายนอกเส้นโลกเดียวกัน ต้องมีบันทึกที่แยกแยะบิตได้ที่ \(\tau_\text{record}<\tau_\text{choice}\) สำหรับการเลือกสองทางที่ตั้งจาก precursor เดียวกัน. [Ori, Phys. Rev. D 76, 044002 (2007)](https://doi.org/10.1103/PhysRevD.76.044002) เป็นสายอิสระจากรูหนอน: แกนสุญญากาศ exact พร้อมข้อมูลตั้งต้นเรียบและ asymptotically flat ที่ใช้ฝุ่นไม่ติดลบ. แกนมี closed null generator ที่ขอบเขตของ development ที่ระบุไว้ และมี CTC ใน vacuum extension ที่ผู้แต่งให้; ยังไม่รู้ causal structure ทั้งชั้นฝุ่น

## 1. ขอบล่างชนิดจำเป็นภายในวิธีเชื่อมดั้งเดิม

ใน [Ori §§V.1–3, App. A](https://arxiv.org/html/gr-qc/0701024v3) ให้ \(r_0=3\mu,\ \alpha=L_0/r_0,\ L/r_0=\alpha+\theta f(\theta)\cos\varphi,\ A=2\operatorname{arcosh}2+1,\ \delta=\theta_3-\theta_2\). สมมติการเลือกชั้นก่อนหน้าของ Ori \(\theta_2>\theta_1>2\theta_0+1>A\). ใช้ \(0\le f\le1,\ f'\ge 0,\ (f,f')(\theta_2)=(0,0),\ (f,f')(\theta_3)=(1,0)\). อนุพันธ์ต่อ \(\theta\) ไม่ใช่ \(\hat\theta\) ในต้นฉบับ

จาก \(\Delta L\le L\) ทุก \(\varphi\) ได้ **exact** \(|\theta f''+3f'-\theta f|\le\alpha\); และ \(L(\theta_3,\pi)>0\) ให้ \(\alpha>\theta_3>A+\delta\). ดังนั้น \(f''-f\le\alpha/\theta_2\). Green kernel \(\sinh(\theta-s)\) เป็นบวกสำหรับ \(s<\theta\); อินทิเกรตจาก \(\theta_2\) ได้
\[
1=f(\theta_3)\le \frac{\alpha}{\theta_2}(\cosh\delta-1),\qquad
\alpha>\max\left(A+\delta,\frac{A}{\cosh\delta-1}\right).
\]
กิ่งแรกเพิ่ม กิ่งที่สองลด ตัดกันที่ \(\delta=1.16394885\ldots\); เป็น infimum ของ **relaxation** ไม่ใช่ profile ที่สร้างได้พอดี เพราะ derivation ยังไม่ใช้ \(f'(\theta_3)=0\). จึงได้ \(\alpha>4.79786465\ldots\). จาก \(R_1/r_0>\alpha+\theta_3\) หา infimum ของ \(\max(A+\delta,A/(\cosh\delta-1))+A+\delta\) ที่จุดเดียวกัน (อนุพันธ์ด้านซ้ายเป็นลบ เพราะ \(A\sinh\delta/(\cosh\delta-1)^2\) ลดและยังมากกว่า 1 ที่จุดตัด). ใช้ \(M(R_1)=R_1^3/(54\mu^2)\) จึงบังคับ \(2M(R_1)/R_1>30.69267\ldots\). **Ori พิสูจน์ไว้แล้วว่า \(R_1\) trapped**; ส่วนนี้ให้ตัวเลขขอบล่างที่คำนวณจากอสมการจริง แทนการตีความ sufficient bound ของ Eq. (22) เป็นขอบต่ำสุดจริง ไม่ครอบคลุมการเลือกชั้นก่อนหน้าอื่นหรือการเชื่อมแบบไม่ทรงกลมที่ Ori เสนอ

## 2. รังสีที่พันแกนและการออกสู่ภายนอกเป็นคนละโจทย์

ใช้ \(ds^2=f_v(r)dv^2+2dv\,dr+r^2dH_2^2\), \(f_v=1-2\mu/r,\ v\sim v+l,\ l=2\pi\sqrt3 L_0\). ที่ \(r=2\mu\), \(k=\partial_v\) มี \(\nabla_k k=-k/(4\mu)\); affine tangent หลังเพิ่ม \(v\) ครบรอบและกลับที่เหตุการณ์เดิมมีสัดส่วน \(e^{l/(4\mu)}\), จึง \(l/(4\mu)>39.16064\) และ gain \(>1.0168\times10^{17}\) ต่อรอบสำหรับ generator นี้. ในสาขารังสีที่พันวงและเริ่ม \(r>2\mu\), \(dr/dv=-f_v/2\) ให้
\[
x=(r-2\mu)/(2\mu),\quad
\log x_n+x_n=\log x_0+x_0-nl/(4\mu).
\]
\(x_n>0\) ทุกจำนวนรอบจำกัด. รหัสใช้ \(\log x\) เพื่อไม่ให้ทศนิยมปัด \(r_n\) เท่ากับ \(2\mu\) แล้วรายงานข้ามขอบปลอม. ตัวสังเกตหน่วย \(U=\partial_v-(1+f_v)\partial_r/2\) วัด \(\omega=-g(U,\dot\gamma)=p_v/f_v\) สำหรับสาขานี้. อีกสาขา \(v=\mathrm{const}\) ข้ามได้อย่าง regular ในพิกัดนี้; ผลรังสีทดสอบไม่ใช่ RSET divergence หรือผลย้อนกลับของแรงโน้มถ่วง. การคำนวณ geodesic/return มีงานเดิม เช่น [Dietz–Dirmeier–Scherfner (2012)](https://doi.org/10.1016/j.geomphys.2011.11.013) และ [บันทึกอิสระเรื่อง Ori return map](https://github.com/dakotalock/chronology-horizon-null-return-theorems/blob/main/ori-cdch-null-return/COUNTEREXAMPLES.md#31-verified-protected-core) (ไม่ใช่สิ่งพิมพ์ peer reviewed)

**ขอบการเข้าถึงแบบมีเงื่อนไข:** ในส่วน Lemaître–Tolman–Bondi ที่ทรงกลม ยุบตัว และยังเรียบ ให้ \(q=R(0,q), R_q>0,\ E(q)=q^2/(54\mu^2)-M(q)/q\ge0\). เนื่องจาก \(\dot R=-\sqrt{2M/R+2E}\) และทาง causal มี \(R_q\,dq/d\tau\le\sqrt{1+2E}\),
\[
dR/d\tau\le\sqrt{1+2E}-\sqrt{2M/R+2E}<0\quad (2M/R>1).
\]
ถ้าสัญญาณตัดผิว \(q=R_1\) ขณะที่ trapped แล้วเดินทางใน sector \(q\ge R_1\) ที่ยังทรงกลมและเรียบ, \(M(q)\ge M(R_1)\) ทำให้ \(R\) ลดและ trapped ต่อเนื่อง. ถ้าถึง interface \(q=R_2\) ภายใต้สมมติฐานเดิม จะเข้า Schwarzschild ที่ \(R<2m\) บนกิ่งยุบตัว ไม่ใช่เส้นทางถึง \(\mathscr I^+\). ไม่อนุมานผลเดียวกันสำหรับสัญญาณที่ออกจากบริเวณควบคุมหรือหลัง Cauchy horizon. สำหรับชั้นฝุ่นเนื้อเดียวใน **reference** ทรงกลม \(a=(1-\tau/\tau_c)^{2/3},\ \tau_c=2\sqrt3\mu\); อินทิกรัล \(\int_0^{\tau_c}d\tau/a=6\sqrt3\mu\) ให้ระยะ comoving สูงสุดก่อน crunch. ถ้าช่องจากทรงกลมครอบ torus ถึง \(R_1\) กว้างกว่าค่านี้ ไม่มี characteristic ตัดกันแบบ regular ใน reference; ถ้าแคบกว่า เวลาตัดคือ \(\tau_c[1-(1-\Delta R/(3\tau_c))^3]\). ยังไม่ใช่เส้นทางจาก CTC จริง

## 3. แยกข้ออ้างจาก prior art และการทดสอบที่ตัดสินได้

| งาน | ตรวจอะไร | ยังไม่ตอบอะไรให้ CHRONOS-X |
|---|---|---|
| [Ori 2007](https://arxiv.org/html/gr-qc/0701024v3) | ข้อมูล Einstein–dust, แกน vacuum exact และ trapped initial sphere | nonlinear exterior/access; ผู้แต่งแยกกรณี black hole ออกจาก Cauchy horizon ไปถึงอนันต์ |
| [Dietz et al. 2012](https://arxiv.org/abs/1111.2822) | geodesics ของแกนและ compact construction | การคัปเปิล/รับสัญญาณภายนอก |
| [Lock 2026](https://github.com/dakotalock/chronology-horizon-null-return-theorems/blob/main/ori-cdch-null-return/COUNTEREXAMPLES.md#31-verified-protected-core) (บันทึกจากผู้เขียน; พบ preprint ผ่าน [SciSpace](https://scispace.com/papers/local-kay-radzikowski-wald-obstructions-in-the-protected-045z8wnanq02)) | one-lap map และ geodesic incompleteness ของแกนเป็น prior art โดยตรง | งานวิเคราะห์ส่วนใน ไม่ได้วิวัฒน์ชั้นฝุ่นหรือแก้ global access; ไม่ถือว่าได้ทวนข้อพิสูจน์ QFT ทั้งฉบับ |
| [Lasky–Lun–Burston 2007](https://archive.austms.org.au/Publ/ANZIAM/V49P1/491-2496-LaLunBu/index.html) | LTB evolution และ shell crossing | formalism ทรงกลมทั่วไป ไม่ใช่ผลคำนวณของ envelope Ori หลังได้รับอิทธิพลจากแกน |
| [Hu 2026 v2](https://www.preprints.org/frontend/manuscript/a10e59b9887fa39664779c9d8d1b1888/download_pub) (preprint) | exact nonlinear constraints ของข้อมูล perturbation, linearized curvature growth | nonlinear endpoint และ access |
| [Xavier 2026](https://arxiv.org/html/2607.00788v1) (preprint) | vacuum core ทางเลือก มีข้อเสนอ degenerate holonomy | ไม่ระบุ exterior matching; ตัวอย่าง sech² ใน Eq. (2) ไม่ periodic ภายใต้การ identify \(z=0\) กับ \(z=L\) ที่ \(t\) เดียวกันตามที่เขียน ต้องแก้ gluing หรือให้ profile ที่ลงบนวงก่อนตีความ boost ว่าเป็นผล global |
| [Zhang 2026 §VI.2](https://arxiv.org/html/2610.33706v2#S6.SS2) (preprint) | no-CTC ถ้ามี global nonzero exact null gradient; Ori มีพิกัดวง ไม่ได้ตอบสมมติฐานนั้น | ไม่พิสูจน์ global accessibility หรือ chronology protection สำหรับ Ori |
| [Frolov–Krtouš–Zelnikov 2023](https://arxiv.org/html/2305.03887) | holonomy จากมวลบวกข้างปากรูหนอนวงแหวน มีการกลับลำดับภายในแบบจำลอง weak-field | support ของวงแหวนยังมีแหล่งละเมิด NEC; ไม่ใช่ matching ของ Ori/MMP และไม่แก้ backreaction ของการก่อตัว |

**ทดสอบถัดไป:** ใช้ค่า \(\alpha\) และ \(R_1\) ที่มี smooth matching จริง เลือก \(M(q)\) ตาม Eqs. (32)–(35), ติดตาม outgoing characteristic ใน domain ที่ทรงกลมจนแตะ interface, shell crossing/focusing หรือขอบ validity. บันทึกว่าเหตุการณ์ไหนเกิดก่อนโดยใช้ proper time ของ dust หรือป้ายเหตุการณ์เชิง causal ไม่ใช้เวลาพิกัดเทียบกันข้ามโมเดล. จากนั้นทดสอบว่ากลุ่ม nonspherical data ที่เริ่มหลบ trapped sphere ได้จริงใน §V.3 มีทางออกที่ควบคุมได้หรือไม่; กรณีออกจาก controlled development เป็น `EXTENSION_INDETERMINATE` ไม่ใช่ `CENSORED`. อีกงานที่แยกได้ชัดคือหาค่า \(\alpha\) ต่ำสุดพร้อมเงื่อนไข \(f'(\theta_3)=0\) และ dual certificate; ไม่อ้างว่าโจทย์การเข้าถึงหรือขอบเชิงตัวเลขนี้ใหม่โดยสมบูรณ์จากการค้นแบบเจาะจงรอบนี้

[โค้ด](ori_access.py) · [ผลดิบ](ori_access_results.json) · [คลังเปเปอร์](../../PAPER/lll-local-meter/README.md)

