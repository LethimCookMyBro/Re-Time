# Unequal fermion loops: passive mixing does not shorten the shared throat

**ข้อค้นพบ:** ในแบบจำลอง effective free Dirac ของ MMP ให้ขาภายนอกยาวต่างกันและยอมให้เฟอร์มิออนแปลงโหมดผ่านตัวผสมคงที่ ตัวผสมแบบ passive **เพิ่มแรงพยุงจากพลังงาน Casimir ที่จำเป็นต่อการทำคอให้สั้นไม่ได้**. ผลนี้ครอบคลุมเมทริกซ์ unitary ทุกตัวในแบบจำลอง ไม่ใช่ผลจากการเลือกสองวงตัวอย่าง. การคำนวณ retarded แยกต่างหากให้สัญญาณใหม่วนกลับถึงสถานีเดิมหลังส่งเสมอ. ยังไม่ใช่การแก้ Einstein–Maxwell–Dirac แบบขับเคลื่อนสี่มิติ.

## 1. ปิดวงตามเส้นทางภายนอกจริงที่อันดับนำ

ใช้หน่วย \(c=\hbar=1\) และเวลาที่ normalize กับระบบภายนอกสถิต. [Maldacena–Milekhin–Popov (MMP) §5.5, Appendix D](https://arxiv.org/html/1807.04726v3#S5.SS5) ให้ขาคอร่วม \(T=\pi\ell\) และขาภายนอก \(b_i=d f(\nu_i)\ge d\), โดย \(\nu=(j+m)/j\) จากเส้นสนามของประจุตรงข้าม. นำค่าความยาวจากตัวคำนวณเส้นสนามเดิม ไม่เลือกคาบอิสระเพื่อให้สัญญาณเร็วกว่าจุดส่ง. \(L_i=T+b_i\) คือเวลาวนเมื่อสายเดี่ยวไม่ผสม.

ที่รอยต่อเลือกสภาพ NS (antiperiodic) และตัวผสม \(U\) ที่คงที่, frequency-independent, รักษา norm/charge ของแต่ละทิศ, ไม่ผสม creation กับ annihilation, ไม่มีแหล่งทำงานหรือเส้นทางลัดใหม่ และเป็นอิสระจาก \(T\) ระหว่างการแปรผัน. ตัวผสม reverse ใช้ reverse unitary; บทพิสูจน์แรงใช้แยกได้กับ unitary ทั้งสองทิศ. ตัวอย่าง numerics ใช้ \(\exp[i\theta Pn_xP]\), \(Pn_xP=J_x/(j+1)\) ใน LLL (ตาม angular wave functions ของ MMP §2.3); จำกัดอยู่ในกลุ่มเส้นปิด \(\nu\ge.25\) จึงเป็นระบบควบคุมของกลุ่มโหมดที่เลือก ไม่ใช่การตัดโหมดออกจากเรขาคณิตสี่มิติจริง. การยอมให้ \(U\) ใด ๆ ครอบคลุมตัวผสม passive ที่ทำได้จริงเป็น subset แต่ไม่ได้แปลว่าสร้าง \(U\) ใดก็ได้บนสองปาก.

## 2. จาก secular determinant ถึงขอบแรงที่พิสูจน์ได้

แผนที่ของคลื่นฮาร์มอนิกมี secular equation \(\det[I+\operatorname{diag}(e^{i\omega L_i})U]=0\). ใน winding subtraction ตัดเฉพาะ bulk/contact self energy ที่ไม่มีการวน. สำหรับคู่ทิศที่เป็น conjugate, ทำ Wick rotation แล้วได้

\[
E_C(T,U)=-\frac{2}{\pi}\int_0^\infty\!d\kappa\ \log|\det(I+M)|,\quad
M=D U,\quad D=\operatorname{diag}(e^{-\kappa(T+b_i)}).
\]

วิธี contour/spectral determinant ใน Dirac metric graph มีตัวเทียบจาก [Harrison–Weyand–Kirsten, §§III–IV](https://arxiv.org/html/1606.07834); ที่นี่เป็น directed massless sector ซึ่งกำหนดโดยแผนที่ด้านบน. อีกวิธีเห็น normalization: ขยาย \(\Re\operatorname{Tr}\log(I+DU)\) เป็นผลรวม winding powers สำหรับ \(\kappa>0\), และเมื่อ \(U=I\) ได้ \(E_C=-\pi\sum_i(1/L_i)/6\) สำหรับ complex Dirac สองทิศ. เมื่อ \(U=-I\) ได้ periodic control \(+\pi\sum_i(1/L_i)/3\); zero-mode logarithm ที่ \(\kappa=0\) อินทิเกรตได้. สำหรับสองทิศที่ใช้เมทริกซ์ต่างกันให้รวมสอง chiral contributions ด้วยตัวคูณครึ่งหนึ่ง. การตัด contact self energy ไม่ได้บอกว่ามวล/ความเค้นของอุปกรณ์จริงเป็นศูนย์.

ที่ \(b_i,U\) คงที่, \(\partial_T M=-\kappa M\), ดังนั้น
\[
\partial_T E_C=\frac{2}{\pi}\int_0^\infty\!d\kappa\,\kappa\Re\operatorname{Tr}[M(I+M)^{-1}].
\]
ถ้า \(\lambda\) เป็น eigenvalue ของ \(M\) และ \(r=|\lambda|<1\), จะมี \(\Re[\lambda/(1+\lambda)]\le r/(1+r)\), เพราะนิพจน์นี้เพิ่มตาม \(\cos(\arg\lambda)\). จาก exterior powers, ผลคูณของ eigenvalue moduli ที่ใหญ่ที่สุด \(k\) ตัวไม่เกินผลคูณ singular values ใหญ่สุด \(k\) ตัว; ที่ \(k=N\) เท่ากัน. singular values ของ \(DU\) คือค่าทแยงของ \(D\). ใช้ความนูนของ \(F(x)=e^x/(1+e^x)\) บน \(x<0\) กับ log-majorization ได้
\[
\boxed{\partial_T E_C(T,U)\ \le\ \partial_T E_C(T,I)=\frac{\pi}{6}\sum_i(T+b_i)^{-2}.}
\]
เครื่องหมายอ้างถึงอนุพันธ์พลังงานตามความยาว; แรงกล \(-\partial_T E_C\) จึงเป็นแรงดึงให้สั้นลงที่อ่อนลง. เงื่อนไขเท่ากันต้องให้ eigenvalues ของ \(DU\) เป็นบวกและมี moduli ตรง singular values. Schur form และ Frobenius norm บังคับให้ \(DU\) เป็น normal, จึง positive และ polar decomposition บังคับ \(U=I\). สำหรับพลังงานเองใช้ \(\log |1+\lambda|\le\log(1+r)\) และความนูนของ \(\log(1+e^x)\); ได้ \(E_C(T,U)\ge E_C(T,I)\). ตัวอย่างที่ \(U=U(T)\) จะมี derivative อีกเทอม ไม่อยู่ใน theorem. เฉพาะส่วน algebra ยังใช้กับ \(U(i\kappa)\) ที่เป็น contraction และไม่ขึ้นกับ \(T\) ด้วย weak log-majorization; ใช้กับเครื่องจริงได้ก็ต่อเมื่อพิสูจน์ scattering formula, extra poles และการลบ self energy ของอุปกรณ์นั้นแยกต่างหาก.

คง classical/anomaly terms ของ [MMP Eq. (5.44)](https://arxiv.org/html/1807.04726v3#S5.SS5): \(E(T)=A/T^2+B/T+E_C(T,U)\), \(A,B>0\). สำหรับ \(U=I\),
\[
T^2 E'_I=-2A/T-B+\frac{\pi}{6}\sum_i[T/(T+b_i)]^2
\]
เพิ่มอย่างเข้มงวดและมีรากอ้างอิง \(T_0\) ใน MMP. ที่ \(T<T_0\) อนุพันธ์ของ mixed energy ยังติดลบ จึงไม่มีสมดุลที่คอสั้นกว่าเดิม (และถ้า \(U\ne I\), ไม่มีรากที่ \(T_0\) เอง). ไม่ต้องสมมติว่ารากของแบบผสมมีหนึ่งเดียว. นี่คือข้อจำกัด **common radial variation**; ไม่ยืนยัน response เฉพาะมุม, minimum หลังเปลี่ยน exterior, หรือ stability ของสมการทั้งระบบ.

## 3. เปลี่ยน spin/phase ไม่เท่ากับเปลี่ยนเวลาในเรขาคณิต

แยกจากตัวผสม: สมมติ geometry มี stationary time holonomy จริง \(\delta=\oint\beta_i dx^i\) ใน metric \(-V^2(dt-\beta_i dx^i)^2+h_{ij}dx^idx^j\). \(t\mapsto t+\chi\) เปลี่ยน \(\beta\) ด้วย exact differential จึงไม่เปลี่ยนวงปิด. ใน helical **unmixed** Dirac comparator ที่คงแถบ conformal throat เดิม ให้ \(y=T/d\), \(H=|\delta|/d\), \(P_{\rm slow}/d=y+f(\nu)+H\). ตราบที่ deck spacelike และใช้ NS ground state, ส่วน slow chirality ของความเค้นรัศมีเฉลี่ยมีขอบ
\[
T_{\rm slow}^{2D}\ge\frac{q\pi}{12d^2}\left[\frac{1}{4y^2}-\frac{1}{(y+1+H)^2}\right].
\]
มาจากค่า Casimir ของ chirality เดียว \(-\pi/(12 P^2)\) บวก anomaly \(+q/(48\pi\ell^2)\) ของ \(\rho=-\log\cos(x/\ell)+\mathrm{const}\), และ \(f\ge1\); ดู [MMP Eqs. (5.25)–(5.27)](https://arxiv.org/html/1807.04726v3#S5.SS2). เพื่อให้ sector นี้ยังพยุง flare ใน slow null direction ตาม spherical leading constraint ต้อง \(H<y-1\). แต่จะให้ขาเร็ววนกลับก่อนส่งต้อง \(H>y+1\). ดังนั้นในชั้นนี้ขาเร็วสุดยังใช้เวลา \(>2d\) หากทั้งสอง chirality ยังทำหน้าที่เดิม แม้ retune \(y\). นี่เป็น **necessary stress check** ภายในแบบ helical ที่กำหนดไว้ ไม่ได้สร้าง \(\delta\) จากแรงจริง, ไม่ใช้สูตร vacuum ต่อหลัง null identification, และไม่ปฏิเสธระบบที่มีแหล่งพยุงหรือ angular structure อื่น.

## 4. คำนวณแรงเทียบกับสัญญาณที่กลับสถานีเดิม

ตั้ง \(d=1,d_0/d=.1\), มี \(A=\pi N(d_0/d)/16, B=\pi N/24\); ยึดค่าของ classical/anomaly ระหว่างเปรียบเทียบแต่ละตัวผสม. คำนวณ Gaussian quadrature ของ log-det/trace และตรวจแยกกับ discrete spectrum. กรณีสองวงคาบ \(L=(1,3)\), \(U\) เป็น rotation .83 rad, ใช้รากบนวงกลมของ \(1+\cos(.83)(z+z^3)+z^4\) เพื่อรวมพลังงาน Hurwitz-zeta ladders. ผลต่างจาก integral **\(2.22\times10^{-16}\)** ในกรณีหลัก; เทสต์เพิ่มเติมใช้หลายมุม, finite-difference derivative, NS/periodic limits และ random unitary.

| ตัวผสม (q=16, retained N=14) | Casimir derivative เทียบ baseline ที่ \(T=T_0\) | รากแรก \(T/d\) | เวลาเรขาคณิตของวงสั้นสุด \((T+\min b)/d\) |
|---|---:|---:|---:|
| ไม่ผสม | 1.0000 | 2.322558 | +3.322558 |
| dipole \(\pi/2\) | 0.777049 | 3.120690 | +4.120690 |
| dipole 2 rad | 0.638732 | 4.142151 | +5.142151 |
| dipole \(\pi\) | 0.110224 | ไม่เจอใน scan ถึง \(128T_0\) | — |
| periodic \(-I\) | −2.0000 | ไม่มีใน energy model (ทุก term ของ \(E'\) ติดลบ) | — |

ตรวจอีกครั้ง q=64 (56 retained): สามแถวแรกให้ \(T/d=2.328127,3.243363,4.559072\), ทิศทางผลเดิม. q เป็น discretization control ของวงเปรียบเทียบและ \(d_0/d\) ถูกตรึง; ไม่ใช่การเรียนรู้ค่า physical q ที่สร้างได้จริงหรือการตรวจ large-q expansion ของอุปกรณ์. กรณี dipole \(\pi\) โปรแกรมหาเพียง sign-change แรกภายในช่วงที่กำหนด ไม่ถือว่าไม่พบแล้วไม่มีราก.

ทดสอบการแทรกแซงใหม่ที่สถานี A: ตรึงตัวผสมและสถานะเดิมก่อน \(t=0\), ให้ \(x_b\) เป็น source difference ที่เริ่มที่ \(t=0\). Retarded recurrence คือ \(a_{\rm ret}(t)=-D_{\rm delay}U[x_b(t)+a_{\rm ret}(t)]\), ที่ \(D_{\rm delay}\) เลื่อน channel \(i\) ไป \(L_i\). ทุกพจน์ใน Neumann expansion มีผลรวมหน่วงบวก; ก่อน \(\min_i L_i\) ไม่มีผลต่าง. โปรแกรมรวมสองเที่ยวแรกเท่านั้นก่อนจะมีเที่ยวสาม; swap สองทางยืนยันว่า mixing เลื่อนช่องที่ถูกจับได้ไปคาบยาวกว่า และ NS sign กลับสองครั้ง. ขาที่คำนวณเดินผ่านคอและกลับภายนอกถึงจุดเลือกเดิมหนึ่งรอบ (ไม่ใช่ reflection ผ่านคอสองเที่ยว). สำหรับสถานีสถิต \(\Delta\tau=N_A\Delta t\), \(N_A>0\); latency ของ emitter/receiver เพิ่มแต่ไม่ทำให้เครื่องหมายเปลี่ยน. ไม่ถือว่า ideal transfer norm คือ BER หรือ \(|t|\sim1\) ของ throat เพียงอย่างเดียวคือประสิทธิภาพทั้งวง.

ตัวควบคุมเชิงทดลองที่ไม่ต้องรู้ \(T\): ถ้าแยก packet ในกลุ่ม \(\nu=1\) และ \(1.5\) ได้ ขากลับต่างกัน \(0.835250935438\,d/c\) ก่อนคูณ lapse สถานี เพราะขาคอร่วมกันหักล้าง. ได้ค่าเดิมที่ 48/96/192 nodes. ไม่เสนอแยก mode ติดกันที่แกนด้วยเวลามาถึง: ความต่าง \(O(d/q)\) ต้องใช้ bandwidth \(O(q/d)\) ซึ่งเกิน exterior LLL band \(\omega\ll\sqrt q/d\) ของ [MMP §3.1](https://arxiv.org/html/1807.04726v3#S3.SS1). การจับ packet ที่มีช่วงมุมแคบพอแล้วยังอยู่ใน band เป็นสิ่งที่ต้องทดสอบต่อ.

## 5. จุดที่ยังทำให้ข้อสรุปเปลี่ยนได้

- [Freivogel–Fumagalli–Tomašević v2 §4.3](https://arxiv.org/html/2606.12528v2#S4.SS3): LLL fermions ถึงปากฝั่งตรงข้ามได้ดีใน fixed short-separation geometry; singlet มี Schwinger screening. งานนั้นเสนอการกลับปากเดิมผ่านเส้นสนาม ไม่ได้วัดทั้งวงพร้อมตัวผสมหรือประสิทธิภาพเครื่องเก็บ. [Mondal–Sadhukhan v3](https://arxiv.org/abs/2511.22671v3) ศึกษา scalar/gauge barrier echoes คนละช่องกับวงเฟอร์มิออน.
- [Tsai v4 §6](https://hexagonmath.org/pdf/2611.00646v4) มีข้อจำกัด dynamical JT + rigid exterior และวงหลายความยาว; ระบุไม่ครอบคลุม conversion ระหว่าง species/paths. เป็นงานเผยแพร่เองที่ยังไม่ผ่านการตรวจโดยนักฟิสิกส์ ไม่ใช้เป็นฐานของบทพิสูจน์วง Dirac ข้างบน. [Sadhukhan axial v2](https://arxiv.org/html/2610.09847v2) ให้ Schwinger current และการเปลี่ยนโหมดเชิงมุม; ตัวแปรที่ยังขาดคือ constitutive response/ambient matching และแรงของตัวขับ, ไม่ใช่การเลือกเฟสของสัญญาณให้เร็ว.
- ตรวจอิสระ 3 คน: spectral/log-majorization, geometry/slow chirality, และ response ของ current. สองมุม council ที่เหลือสังเคราะห์ใน main chat, ไม่ใช่อีกสองโมเดลอิสระ. ผู้ตรวจ current แย้งว่าตัวแยกผลที่สำคัญต่อการทดลองคือ finite-window distribution และการ screening ของกระแสรวม; ผู้ตรวจเรขาคณิตแยก delay ของวงเฟอร์มิออนจาก scalar echo และกำหนดให้บันทึกก่อนเลือกบิตไม่ถูกคัดผลย้อนหลัง. ทั้งคู่ไม่ใช้เป็นข้อพิสูจน์ทดแทนสมการ field ที่ยังไม่แก้. การค้นครั้งนี้เจาะจง ไม่อ้างความใหม่แน่นอนในวรรณกรรมทั้งหมด.

**ก้าวถัดไป:** ใช้ตัวขับ **local ตามเวลา** จาก action ของ Maxwell–fermion ไม่ใช่ \(U\) คงที่หรือ phase shift กำหนดเอง. เริ่มจากเปรียบเทียบผลต่างกระแสรวมกับช่อง traceless ระหว่าง cuts ที่ระยะจำกัด แล้วรวมแรงและงานตัวขับเพื่อคำนวณ \(\delta(\tau_{\rm throat}-\tau_{\rm ext})\) จากสองเส้นทางบนเรขาคณิตเดียวกัน. ถ้าคำตอบติดลบเฉพาะเมื่อทิ้ง stress ของตัวขับหรือใช้ peak แทน causal front ให้ตัดกลไกนั้น. นับบิตย้อนหลังต่อเมื่อ distribution ของบันทึกทั้งหมดที่ปิดผนึกบนสถานีเดิม *ก่อน* การเลือกอิสระเปลี่ยนตามสอง intervention โดยไม่ใช้การคัดผลย้อนหลัง.

[ซอร์ส](mmp_passive_mixer.py) · [ผลคำนวณ](../../research-mission/mmp-passive-mixer-verification/mixer.json) · [q=64](../../research-mission/mmp-passive-mixer-verification/mixer-more-orbitals.json) · [การตรวจ](../../research-mission/mmp-passive-mixer-verification/VERIFICATION.txt) · [เปเปอร์ฉบับเต็ม](../../PAPER/mmp-passive-mixer/MANIFEST.json).
