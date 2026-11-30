# แยกข้อผิดพลาดของฟลักซ์ฝุ่นออกจากการวัดความโค้งที่แกน

รอบนี้ทดสอบสัญญาณเล็กของคู่ข้อมูลเดิมที่ \(\tau=2.8\ell/c\) ใน [ตัวแก้ GH 3+1](ANNULAR_GH.md). เปลี่ยนสองจุดโดยแยกหลักฐาน: ใช้ค่าเฉลี่ยเซลล์และฟลักซ์ร่วมที่รักษาความหนาแน่นไม่ติดลบ และคำนวณ mixed derivative ของความโค้งที่อันดับสี่ โดยเก็บผลอันดับสองเดิมจาก **เมตริกเดียวกัน** ไว้เปรียบเทียบ. อ้างอิงสัญญาณหลังขอบจาก [retarded 2PM](ANNULAR_2PM.md) คือ \(\Delta E_{zz}/\varepsilon^2=-0.006881713891674\) ในหน่วย \(\ell^{-2}\). ไม่ปรับค่าอ้างอิงให้เข้ากับผล nonlinear run และไม่ใส่แหล่ง 2PM ลงใน GH RHS.

## 1. พบสาเหตุหนึ่งของการกลับเครื่องหมาย

เมื่อวิวัฒน์เฉพาะเมตริกขวางอันดับสองจากแหล่ง tensor ในเกจ harmonic ตาม stencil, RK4 และช่วงเวลาของ GH เดิม, สมการที่ใช้คือ \(\Box h^{(2)}_{ij}=-2(H_{,i}K_{,j}+K_{,i}H_{,j})\) โดยยังไม่ดิฟเพื่อลดเป็น scalar ก่อนเก็บตัวอย่างบนตาข่าย. ตัวตรวจ \(E_{zz}\) มีส่วน \(-\partial_{xy}h_{xy}\). ความสมมาตรทำให้ \(h_{xy}\) คี่ใน \(x\) และใน \(y\) แยกกัน เช่น stencil อันดับสี่ที่ origin ให้
\[
 \partial_{xy}h_{xy}\ \simeq\
 \frac{64h_{xy}(h,h)-8h_{xy}(2h,h)-8h_{xy}(h,2h)+h_{xy}(2h,2h)}{36h^2}.
\]
การเปลี่ยนเฉพาะ operator ตอนอ่าน จาก tensor trajectory เดียวกัน ให้:

| \(dx\) | อันดับสองเดิม | อันดับสี่ | retarded 2PM |
|---:|---:|---:|---:|
| .168 | +.0026247703 | −.0037366600 | −.0068817139 |
| .112 | +.0036738482 | −.0055819064 | −.0068817139 |
| .084 | +.0029006930 | −.0065831132 | −.0068817139 |

ดังนั้น discretization ของ **การอ่าน mixed derivative จากเมตริก** เพียงอย่างเดียวก็สร้างเครื่องหมายผิดได้ในกรณีควบคุมนี้. Scalar control รอบก่อนคำนวณอนุพันธ์กับแหล่งใน continuum ก่อนสุ่มลงตาข่าย จึงไม่ได้ตรวจขั้นตอนนี้. มันยังไม่บอกว่าความคลาดอื่นของ GH หมด: constraint damping และผลการขนส่งสสารยังมีผลต่อเมตริกจริง. ใช้ \(L_2\) และ \(L_4\) กับ metric state เดียวกันจึงจำแนกได้ทันทีว่าส่วนใดมาจาก operator อ่านค่า. สำหรับ observer ยังแก้พจน์ Ricci เป็น \(8\pi(T_{00}-T_{zz})\) ในเฟรม orthonormal เพราะ \(T^\mu{}_\mu=0\); ตามสมมาตรของคู่นี้ \(T_{00}=T_{zz}\) ที่แกน จึงไม่ใช่สาเหตุของสัญญาณที่กลับเครื่องหมาย.

## 2. ฟลักซ์ที่รักษามวลและความไม่ติดลบในแต่ละ stage

เก็บ \(\bar D=\overline{\sqrt{\gamma}\rho\omega}=B+d\) ใน virtual Cartesian cell ที่ศูนย์อยู่บนตาข่ายเดิม. \(B\) คือ density reference ที่แปลตำแหน่งด้วย \(s=\pm1\), เฉลี่ยตามขวางด้วย Gauss \(3\times3\) และเฉลี่ยตามยาวด้วย primitive ของพัลส์เรียบ:
\[
B(t)=\varepsilon \bar q_{xy}\frac{I(t-s z+h/2)-I(t-s z-h/2)}h.
\]
ใช้ **primitive เดียวกัน** สำหรับเวลาเชิงบวกหรือลบของฟลักซ์อ้างอิงผ่านหน้าตาม \(z\),
\[
\int_{t_a}^{t_b}F_{0,z}\,dt=s\varepsilon\bar q_{xy}[I(t_b-s z_{\rm face})-I(t_a-s z_{\rm face})].
\]
จึงเคารพสมการ discrete moving reference ภายในความละเอียดของการปัดเศษ; \(I\) ใช้ตาราง primitive monotone ของพัลส์ที่อินทิเกรตจากเส้นตรงแบบเป็นช่วงและ reflection รอบ \(1/2\) เพื่อไม่หัก \(1-\text{tail}\) ใกล้พัลส์ปลาย. ยังคงใช้ analytic point \(q\) แยกต่างหากใน Ricci equation. ที่ stage คำนวณ point stress จาก cell mean โดยปรับการสร้างกลับเข้าหาค่าเฉลี่ยเฉพาะกรณีที่ **point sample** จะติดลบ; ไม่ clip หรือลบมวลจากเซลล์. วิธีนี้รักษาค่าจุดเดิมเมื่อเป็น exact one-wave reference แต่ไม่ได้อ้างอันดับสี่ของ reconstruction ของสสารในบริเวณ limiter เปิด.

ใช้ Shu–Osher SSPRK(3,3) สาม stage สำหรับเมตริก เฟส และ density. ที่แต่ละ stage เขียน \(d_e=a d_n+b(d_s+\Delta t L_s)\). high flux เป็น centered face flux ของ \(\bar D v-Bv_0\) กับ **reference flux ที่อินทิเกรตตามเวลาจริง** \(a\int_n^e F_0\,dt+b\int_s^e F_0\,dt\), ไม่ใช้ฟลักซ์ reference ที่ stage time แบบประมาณคงที่ หนึ่งพจน์จงใจมีช่วงเวลาย้อนในสูตร stage ที่สองเพื่ออินทิเกรต reference เท่านั้น ไม่ได้ให้สสารเดินทางย้อนหลัง. ตัวเลือก low คือ conservative donor-cell กับ \(\bar D_s\) และขนาด \(b\Delta t\) และกำหนด outgoing CFL ของขั้น FE ให้ต่ำกว่า 1 ทุกจุดทุก stage.

ถ้า high candidate ของทุกเซลล์ไม่ติดลบให้รับโดยไม่ปรับ เพื่อรักษา \(d=0\) แบบพอดีในกรณีคลื่นเดี่ยว reference. มิฉะนั้นให้ \(\mathcal A_f=F_{H,f}-F_{L,f}\) ตามทิศของหน้าร่วม ซึ่งรวมปัจจัยเวลา/ระยะแล้ว. สำหรับเซลล์ \(i\), \(P_i\) เป็นผลรวมขนาดของ **outgoing** corrections และใช้ \(\theta_i\le\min(1,D_i^L/P_i)\). ใช้ \(\theta\) ของผู้เสียมวลกับฟลักซ์หน้าเดียวกันของทั้งสองเซลล์. จึง \(D_i^{\rm new}=D_i^L-\mathrm{out}_i+\mathrm{in}_i\ge0\) และฟลักซ์ภายในหักล้าง; การตรวจ budget คิด flux ที่ขอบโดเมนด้วย. กรณี \(D_i^L<10^{-290}\) ปิดเฉพาะ outgoing anti-diffusive correction เพื่อหลีกเลี่ยงการแบ่ง budget ระดับ subnormal; ยังรักษาและขนส่งมวลด้วยฟลักซ์ low. การบวก inflow/outflow ทำแยกและตรวจไม่ติดลบหลังอัปเดตทุก stage. นี่ไม่ใช่ upper-bound limiter เพราะสสารสามารถอัดตัวจริง. แนวทางอาศัย [Zalesak](https://doi.org/10.1016/0021-9991(79)90051-2), [Hu–Adams–Shu](https://doi.org/10.1016/j.jcp.2013.01.024) และแนวคิดลบ error ของ exact background ใน [East–Pretorius](https://doi.org/10.1103/PhysRevD.87.101502); การประกอบสามอย่างนี้กับข้อมูลวงแหวนเป็นสูตรที่ทดสอบที่นี่ ไม่ใช่ทฤษฎีบทที่รับรอง GH–null dust ทุกกรณี.

## 3. เงื่อนไขตัดสินและขอบเขต

- ตรวจ C++ ด้วยกรณีเอกฉันท์ reference ที่ stage สอง และกรณี flux ที่พยายามดึงมวลออกเกินงบ จากนั้นเทียบ run ทั้งคู่ด้วย \(\tau\) ที่นาฬิกาอ่านจริง. ค่า min density ที่รายงานและ discrete budget เป็นคนละหลักฐานกับ Hamiltonian/GH residual.
- ต้องแยกการลู่เข้าเมื่อ \(dx\to0\) ที่ \(\varepsilon\) เดียวกันจากการเปลี่ยน \(\varepsilon\). การหารผลต่างที่เล็กด้วย \(\varepsilon^2\) ขยาย error; near-vacuum limiter อาจเปลี่ยน stencil ระหว่างสองการเตรียม. ตรวจเครื่องหมายที่เวลาอื่นและการเลื่อนขอบด้วย ไม่ตัดสินจากจุด 2.8 จุดเดียว.
- ยังไม่ได้รับรอง caustic detector, constraint-preserving outer boundary หรือเส้นทางสู่ exterior station. การรันสมการเต็มที่สนามอ่อนและการแก้ numerical artifact ไม่ใช่หลักฐานขอบฟ้าหรือการรับบิตก่อนส่ง. ดู [แหล่งปฐมภูมิ](../../research-mission/annular-fct-verification/PRIMARY_SOURCES.md).


## 4. Measured paired results

At the same central proper-time stamp (tau = 2.8), the entries are the paired tidal difference divided by eps squared. L2 and L4 use *the same metric states*.

| Case | dx | eps | L2 | L4 | Retarded 2PM | L4 relative error | Max net mass defect |
|---|---:|---:|---:|---:|---:|---:|---:|
| coarse | 0.168 | 0.006 | +0.004814439 | -0.001166690 | -0.006881714 | 83.0% | 2.123e-20 |
| medium | 0.112 | 0.006 | +0.006591905 | -0.002538153 | -0.006881714 | 63.1% | 1.392e-20 |
| fine | 0.084 | 0.006 | +0.006590969 | -0.002908518 | -0.006881714 | 57.7% | 1.079e-20 |
| fine-half | 0.084 | 0.003 | +0.007337341 | -0.002098323 | -0.006881714 | 69.5% | 4.513e-21 |
| box | 0.168 | 0.006 | +0.004814102 | -0.001167103 | -0.006881714 | 83.0% | 2.124e-20 |
| time-half | 0.168 | 0.006 | +0.005842872 | -0.000676547 | -0.006881714 | 90.2% | 2.628e-20 |

- Flat control passed; a second run of the coarse case with four instead of six threads reproduced both CSVs and the report byte-for-byte. Nonnegative density was observed throughout all tested paired FCT runs. The maximum stage mass-balance defect after accounting for boundary flux was 2.628e-20 in solver units; the minimum measured outgoing CFL margin was 0.197316.
- Spatial refinement at fixed amplitude moved the late L4 reading toward the retarded benchmark on these three grids, but the finest late residual is still 57.7%. Halving the amplitude on the finest grid increased the relative discrepancy to 69.5%. Doubling time resolution on the coarse mesh also moved that reading away from the benchmark. The larger box changed the coarse L4 value by 4.128e-07; this is a finite-box control, not a general boundary certificate.
- At tau = 2.65 the finest L4 reading was +0.003816696 vs +0.003513050. At tau = 2.4 the numbers were +0.000403245 vs +0.000006280. At the prearrival stamp 2.0 the finest contrasts were -1.216e-05 (L4) and -1.322e-05 (L2), instead of exactly zero. The control establishes an observer-side failure mode, not quantitative agreement of the GH evolution or a new signal.
- Result: **NOT_QUALIFIED_FOR_STRONG_FIELD**. The next numerical discriminator is a prescribed optical second-order stress test on the same mesh and boundary with the same L4 observer, separating metric/GH propagation error from optical transport and stress reconstruction. Monitor off-axis constraints and the optical Jacobian before seeking any physically regular continuation.
