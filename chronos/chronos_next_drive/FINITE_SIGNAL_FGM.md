# Fu–Grado-White–Marolf: ขอบเวลาสำหรับสัญญาณบิต

**สถานะ:** อนุมานการส่งสัญญาณที่มีระยะเวลาจำกัดภายใน first-order test-ray map; ไม่ใช่คำตอบเรขาคณิตที่ออกแรงขับหรือหลักฐานการย้อนอดีต.

แหล่งปฐมภูมิ [Fu, Grado-White & Marolf, CQG 2019, DOI 10.1088/1361-6382/ab56e4](https://doi.org/10.1088/1361-6382/ab56e4), [arXiv v2 PDF](https://arxiv.org/pdf/1908.03273v2), §§2–4, Eqs. (2.20), (3.3), (3.6)–(3.9) และ (3.13)–(3.17). คู่หลุมดำ RN ประจุตรงข้ามถูกยึดด้วยสตริงภายนอก; ความผันผวนของสตริงปิดในสถานะ Hartle–Hawking ให้ negative averaged null energy. ที่ fixed nonzero surface gravity ระยะไกล ช่อง affine เหลือเล็กแบบเอ็กซ์โพเนนเชียล แม้เวลาผ่านสั้นสุดสำหรับ test ray เป็น \(d+O(\log d)\) เมื่อ \(c=1\). นี่ไม่ใช่การแก้ backreacted metric เต็มรูปหรือพิสูจน์ว่าเร็วกว่าทางภายนอกจริงใน 4D ซึ่งมี Shapiro delay. ใกล้ extremality ข้อประมาณลำดับหนึ่งใช้ไม่ได้เมื่อ backreaction โต.

## 1. อนุมานเกณฑ์

**สมมติฐาน:** (i) nonextremal FGM ในช่วงที่ calibration ภายนอกคงที่, angular ray ที่เลือก และ \(\Delta V<0\) คงที่ตลอดสัญญาณ; (ii) ยึด Kruskal normalization ของ FGM และใช้นาฬิกา convention เดียวในการประกอบเที่ยวผ่านและขากลับก่อนอ่านลำดับบนเส้นโลกผู้ตรวจจับเดิม; (iii) โปรโตคอลต้องได้รับ feature สุดท้ายที่ปล่อยอย่างน้อย \(B\ge0\) หลังเหตุการณ์เลือกบิต; (iv) เวลาขากลับภายนอกหลัง feature สุดท้ายมีขอบล่าง \(R_{\min}\ge0\) และเวลาถอดรหัสมีขอบล่าง \(T_{\rm dec}\ge0\), ทั้งหมดใน matching convention เดียวกัน; (v) ถ้าใส่ time advance \(\delta\) ให้ถือเป็น offset ทดลองทางคณิตศาสตร์เท่านั้น โดยตรึง \(\kappa,\Delta V\), matching ที่เหลือ และขากลับ. FGM ไม่ได้หาแหล่งกำเนิด \(\delta\); ความต่าง proper time ของนาฬิกาสองปากไม่เท่ากับ \(\delta\) โดยอัตโนมัติ.

ตั้ง \(w=-\kappa\Delta V>0\), \(z=\kappa V_{\rm in}=e^{\kappa v_{\rm in}}\). จาก Eqs. (3.3), (3.7) ต้อง \(0<z<w\) และ \(V_{\rm out}=(z-w)/\kappa<0\). ดังนั้น

\[
 v_{\rm out}(z)=-\ln(w-z)/\kappa,\qquad
 T_{\rm wh}(z)=-\ln[z(w-z)]/\kappa.
\]

ผลคูณมากสุดที่ \(z=w/2\) ให้ \(T_{\rm wh,min}=-2\ln(w/2)/\kappa\), ตรงกับ Eq. (3.9). **พิกัด affine ที่ขยับไม่ได้เท่ากับเวลานำภายนอก.**

เลือกบิตที่เวลาเริ่มปล่อย \(v_-\) และส่ง feature สุดท้ายที่ \(v_+=v_-+B\); เขียน \(\mathcal Q=e^{\kappa B}\), \(z_+=\mathcal Qz_-\). เนื่องจาก \(v_{\rm out}\) เพิ่มกับ \(z\), เวลาตั้งแต่เลือกถึง feature สุดท้ายออกคือ
\[
 \kappa[v_{\rm out}(z_+)-v_-]=-\ln[z_-(w-\mathcal Qz_-)].
\]
บน \(0<z_-<w/\mathcal Q\) ผลคูณมากสุด \(w^2/(4\mathcal Q)\) ที่ \(z_-=w/(2\mathcal Q)\), \(z_+=w/2\); เวลาสั้นสุดตั้งแต่เลือกจน feature สุดท้ายออกเป็น \(T_{\rm wh,min}+B\). ถ้าเลือกก่อนเริ่มส่งยิ่งช้ากว่านี้. \(B\) คือ feature สุดท้ายจำเป็นสำหรับโปรโตคอลนี้ (ถ้าแยกบิตได้ก่อนอย่างเชื่อถือได้ ให้ลด \(B\) ตามโปรโตคอลที่ทดสอบ); ไม่ใช่ universal information bound.

เงื่อนไขจำเป็นเพื่ออ่านบิตก่อนเลือกจึงเป็น
\[
 \delta>T_{\rm wh,min}+B+R_{\min}+T_{\rm dec}.
\]
ต้องเผื่อ error budget และ response ของสัญญาณจริงก่อนอ้างผล. เมื่อ \(\delta=0\), สมการร้องขอ \(w>2e^{\kappa(B+R_{\min}+T_{\rm dec})/2}\ge2\); อยู่นอก small-opening near-horizon approximation. ไม่ใช่การคาดการณ์ว่าระบบจริงเพิ่มช่องได้เท่านี้.

ถ้าเริ่มปล่อยได้เมื่อ \(v_-\ge v_{\rm ctrl}\), ต้องมี \(\exp(\kappa v_{\rm ctrl})<w/\mathcal Q\), และจุดดีที่สุดที่อนุญาตคือ \(z_-=\max[\exp(\kappa v_{\rm ctrl}),w/(2\mathcal Q)]\). ต้องผูก origin กับเหตุการณ์เตรียมจริงก่อนใช้. หากช่องใน proxy เหลือ \(w_{\rm eff}=(1-\rho)w\), \(0\le\rho<1\), เวลาที่ต้องชดเชยเพิ่ม \(-2\ln(1-\rho)/\kappa\). ยังไม่ได้คำนวณว่า payload จริงสร้าง \(\rho\) เท่าใด.

## 2. โปรแกรมเช็กและผลที่รันจริง

ตัวอย่างไร้มิติใน PowerShell: \(\kappa=1\), \(\kappa d=40\), เลือก \(w=2e^{-20}\) เป็น leading-exponential proxy และ \(R_{\min}=40\) เป็นค่าประกอบ proxy ไม่ใช่การวัด Shapiro delay.

~~~powershell
@'
import math
D = 40.0
k = 1.0
w = 2*math.exp(-D/2)
B,R,dec = 1,40,0.25
q = math.exp(k*B)
p = lambda z: z*(w-q*z)
z = w/(2*q)
v0 = math.log(z)/k
exit_time = -math.log(w-q*z)/k
latest_start = math.log(w/q)/k
minimum = -2*math.log(w/2)/k
numeric_grid = max(p(i*w/q/4096) for i in range(1,4096))
assert math.isclose(numeric_grid,p(z),rel_tol=1e-13)
assert abs(exit_time-v0-(minimum+B))<1e-13
assert math.isclose((exit_time-v0+R+dec),81.25)
print(f"minimum={minimum:.9f}; duration={exit_time-v0:.9f}; latest-start-v={latest_start:.9f}; at optimal: launch={v0:.9f}, exit={exit_time:.9f}; required-advance={exit_time-v0+R+dec:.9f}; frozen-loop-opening-multiplier={math.exp(k*(R+B+dec+minimum)/2):.6e}")
'@ | python -
~~~

ผลที่ได้ (exit 0):

~~~text
minimum=40.000000000; duration=41.000000000; latest-start-v=-20.306852819; at optimal: launch=-21.000000000, exit=20.000000000; required-advance=81.250000000; frozen-loop-opening-multiplier=4.397576e+17
~~~

Multiplier คือ factor ที่สมการ frozen map ร้องขอถ้าตั้ง \(\delta=0\), ไม่ใช่การขยายช่องที่มีแหล่งกำเนิดจริง; กริดตรวจความสอดคล้องกับคำตอบ analytic เท่านั้น.

## 3. เทียบ MMP และจุดที่จะเปลี่ยนคำแนะนำ

ใน leading-order proxy ที่ตรึงเวลาบินและใช้ขากลับ \(d\), FGM ต้องชดเชยประมาณ \(2d\) เทียบกับ \(3.347d\) ของ [MMP ระยะไกล](https://arxiv.org/abs/1807.04726). แต่ FGM จำกัดหน้าต่างการเตรียมและความเปราะบางแบบเอ็กซ์โพเนนเชียลพร้อมกัน: การเพิ่มจำนวนสตริงต้องยังรักษา \(\mu r_0^2\gg1\) และ \(N G_N\mu\ll1\) (FGM §2) และยังไม่มี coupled drive + return solution ที่คงช่องได้หลังรวมสัญญาณ. **ให้ MMP เป็นงานขับหลักก่อน** เพราะเริ่มจากสาขาสถิตที่ผ่านได้ตลอดในแบบจำลองและระบุวงเฟอร์มิออนที่ให้ stress; ใช้ FGM เป็นตัวเทียบ near-shortcut ที่ต้องผ่านเกณฑ์ finite signal. เปลี่ยนคำแนะนำเมื่อมีแหล่งขับของ FGM ที่ระบุได้, ray map และ backreaction ใน geometry เดียวกัน, และนาฬิกาตัวเดิมอ่านบิตก่อนเลือกจริงโดยมี margin เหนือ uncertainty. ผลนี้ไม่ตัดกลไกนอกสมมติฐานและไม่แก้แอปหรือต้นฉบับ.
