# CHRONOS-X · แรงขับช่วงจำกัดในระบบสองปาก

**ผลที่คำนวณได้:** การใส่แรงตอบสนองของคอในสมการ JT/Abel แบบลดรูปไม่ได้ทำให้สัญญาณกลับก่อนส่งในหน้าต่างที่ทดสอบ. ช่วงเวลาเดินทางบนนาฬิกาที่ผิวรัศมีคงที่ของปาก 1 ลดได้มากสุด \(2.18948\times10^{-14}\) หน่วยเทียบฐาน \(P=4.487989505128276\); ช่วงเวลาเต็มที่สั้นที่สุดยัง \(4.487989505128254\). นี่เป็นผล **เชิงเส้นสำหรับแบบจำลองหนึ่งวงและ \(J_i=0\) ที่กำหนด** ไม่ใช่ขอบของระบบ Einstein–Maxwell–fermion สี่มิติ. [ผลดิบ](two_mouth_results.json)

## 1. ใช้แรงขับเดียวกันสำหรับอัตรานาฬิกาและเวลาบิน

ใช้ \(\Delta=3\pi/7\), \(P=\pi+\Delta\), \(\ell=10^{12}/\Delta\). เหลือหนึ่ง radial RN patch ที่ปาก 1 ระหว่าง \(r_A=100\) กับ \(r_B=2\times10^{10}\) รอบเปลือก \(R_0=10^{10}\); ส่วนทางนอกที่เหลือมีเวลาคงที่ให้ผลรวม \(\Delta\). หลังหารด้วย \(\ell\), \(L=0.0134639684\) เป็นเวลาบินจากปาก 1 ไปถึงเปลือกใน baseline. \(C\) และ \(k_R=\partial_R\ln\alpha\) มาจากสมการ [moving-shell junction](MOVING_SHELL_FRONT.md), ไม่ใช่พารามิเตอร์อิสระ. เมื่อ \(\xi\) คือ displacement ในหน่วยเรขาคณิตเดิม:

\[
\begin{aligned}
\lambda_1(t)&=k_R\xi(t),\quad \lambda_2=0,\\
h_1(t)&= (C/\ell)\xi(t+\Delta-L)-\int_{t+\Delta-L}^{t+\Delta}\!\lambda_1(z)dz,\\
h_2(t)&= (C/\ell)\xi(t+L)-\int_t^{t+L}\!\lambda_1(z)dz.
\end{aligned}
\]

\(h_i\) ระบุตามเวลา **ปล่อย** เส้นทางไปยังปาก \(i\), และยังส่งผลต่อ state ได้เมื่อ ray ไปถึงปากเท่านั้น. \(D_{1,2}=2(1,\alpha_0)/(1+\alpha_0)\) ชดเชย static clock ratio ของเปลือก. ใช้พัลส์ cosine \(\omega\ell=0.0007445798754\), amplitude \(10^8\), ramp ขึ้นหนึ่งคาบ ลงหนึ่งคาบด้วย \(S_7\), ไม่ถือขับไว้ตลอดไป. แหล่งถูกเปิดหลังช่วง precursor ศูนย์. การตั้ง \(J_i=0\) แยกผล timing ที่ระบุได้; [audit ผิว RN](TUBE_SOURCE_MATCHING.md) พิสูจน์ว่า standalone neutral shell ไม่ส่ง classical flux ผ่าน fixed-r wall แต่ **ไม่ได้** กำหนด flux ของระบบสองปาก. ตัวเลข \(r_A=100\) อยู่นอก overlap ใกล้ extremal ที่ต้องใช้สร้างคอจริง และ probe ถูกตั้งให้ใช้ optical timing เดียวกับเฟอร์มิออนในแบบจำลองนี้.

## 2. วิธีแก้และการตรวจที่ทำให้ผลผิดถูกคัดออก

จาก [สมการสองปาก](TWO_MOUTH_FORCING_CONTRACT.md) กำหนด \(X\) เป็นเมทริกซ์สลับปาก, \(E=e^{-s\Delta}\), \(Q=e^{-s\pi}\), \(T=s(s^2+b)/(1-e^{-sP})\) และ \(A=\pi s(s^2+1)\). การแปลง Laplace ของ causal retarded state ให้
\[
 R=T[(I-EX)v-E h],\qquad
 [s A D+k T(I-QX)(I-EX)]v=-J-A D\lambda+k T(I-QX)E h.
\]
ใช้ even/odd basis และตัวแปร \(s v_e\) เพื่อแก้โดยไม่หารตัวเลขสองค่าที่ใกล้กัน, แปลง probe ที่ผูกกับเวลาออกเป็นผลตามเวลา **รับ** ด้วย \(e^{-sP}\). คำนวณ Bromwich บน \(\operatorname{Re}s>0\) ด้วย damped FFT; ไม่เอาอนาคตมาเติมประวัติ. ทวนการแก้กับ causal convolution ของ R1, สมการเต็มที่มี \(D_1\ne D_2\) และ \(J\ne0\), และอีก implementation อิสระที่ให้ผล finite pulse ตรงกัน. ทิศสังเคราะห์ R1 มีเทอม \(h(t)\) ที่ receipt ในทิศ throat-first แต่เป็น \(h(t-\pi)\) ในทิศ exterior-first; ไม่บังคับให้ทั้งคู่เท่ากันขณะพัลส์ผ่าน. [บริบท method of steps](https://doi.org/10.1093/acprof%3Aoso/9780198506546.001.0001)

วิธี trapezoid แบบ node-aligned ผ่านตัวควบคุมช่วงสั้น แต่ให้ค่าปลายทางโตเทียมรุนแรงเมื่อใช้พัลส์จริง. การตรวจ characteristic equation ของ odd sector พบว่าแทน \(s\) ในอนุพันธ์ด้วย \(\delta_h=(2/h)\tanh(sh/2)\) แต่ไม่ได้แทนใน delay exponentials จึงแยกรากคู่ใกล้ \(s=i\). ที่ refinement 2, 4, 8, 16 ได้ \(\operatorname{Re}s=0.0412022,0.0210556,0.0105877,0.00530143\) ตามลำดับ; ค่า residual ของสมการ continuous ที่รากเหล่านี้ไม่ใช่ศูนย์. การลด step สองระดับไม่พอเมื่อช่วงเวลายาว ~17,000 หน่วย. เก็บผลที่ถูกปฏิเสธแยกไว้ใน [หลักฐานตัวเลข](../../research-mission/two-mouth-verification/REJECTED_TRAPEZOID.json); ไม่ใช้เป็นทรัพยากรฟิสิกส์หรือเหตุบ่งชี้ instability.

การตรวจเพิ่มเติม: สำหรับเปลี่ยนป้ายเวลาให้ \(v_i=g\), \(\lambda_i=-g'\), \(h_i(t)=g(t+\Delta)-g(t)\) ค่าความเค้นยังศูนย์และ apparent shift หายเมื่อคิด proper clock. กรณีที่ ray ออกก่อน source แต่ผ่านเปลือกหลัง source แสดงผลเมื่อรับหลัง source เท่านั้น. จึงเก็บตาราง \(h\) ของ departure ก่อน \(t=0\) เท่าที่ arrival อยู่หลังเปิด ไม่บังคับศูนย์ผิดใน solver. เทสต์นี้ไม่สมมติว่าโหมด odd ทุกอย่างเป็น gauge; \(J_o\) ที่มาจากแหล่งจริงอาจขับ invariant readout ผ่านโหมดที่ timing-only ไม่ขับ.

## 3. ผลบนสองมาตรฐานนาฬิกา

ที่ปาก 1 เวลาวนเต็มในนาฬิกาผิวคือ \(P+\delta P^{(T)}+\int_{u}^{u+P}\lambda_1(z)dz\) เมื่อหารด้วยอัตราคงที่ของ clock พื้นฐาน. ภายใต้ relabel \(T\mapsto T+g_1(T)\), เทอมเวลาเดินทางได้ \(g_1(u+P)-g_1(u)\) แต่เทอมนาฬิกาเสียส่วนเดียวกัน. เปรียบเทียบจึงตรึง **คู่เหตุการณ์เดิมบนเส้นโลกเดียว** ไม่ใช่หักเฟสนาฬิกาสองเรือน. เวลาร่วม \(T\) เป็นผล comparator สำหรับการอ้างอิงภายนอก ไม่ได้เพิ่มเส้นทางแสงจากสถานีไกลเข้าไปโดยอัตโนมัติ.

| การวัดใน 56,729 ตัวอย่างตามเวลา **รับ** | ผ่านคอก่อน | ผ่านขานอกก่อน |
|---|---:|---:|
| \(\min\delta P_{\mathrm{tube}}\) | \(-2.189478403\times10^{-14}\) | \(-2.189478418\times10^{-14}\) |
| \(\max\delta P_{\mathrm{tube}}\) | \(+3.720491721\times10^{-14}\) | \(+3.720491708\times10^{-14}\) |
| \(\max|\delta P^{(T)}|\) | \(7.674964561\times10^{-15}\) | \(7.674964522\times10^{-15}\) |

เวลาวนสั้นลงได้เพียง \(4.88\times10^{-15}\) ของฐาน ไม่ได้กลับก่อนส่ง. สี่ FFT configurations เปลี่ยน spacing, padding และ \(\gamma T_{\rm FFT}\); ผลต่างสูงสุดที่จุดร่วม \(6.26\times10^{-28}\), numerical leakage ก่อน drive \(1.42\times10^{-30}\). ตัวเลขเหล่านี้บอกความเสถียรของการอินทิเกรตใน proxy ไม่ใช่ uncertainty ของ 4D. ค่า \(\max|v_i|\simeq3.14\times10^{-12}\) ซึ่งใหญ่กว่าผลหน้าสัญญาณ ไม่วัดเป็น time advance. การตรวจด้วย phasor ให้ \(|\delta P^{(T)}|/P=1.71011\times10^{-15}\) และ \(|\delta P_{\mathrm{tube}}|/P=8.28989\times10^{-15}\); สองทิศมี amplitude เท่ากันใน steady sinusoid นี้แต่ phase ต่างกัน.

**ข้อจำกัดที่เปลี่ยนลำดับการวิจัย:** ใน normalization ของสมการนี้ even \(J_1=J_2\) ที่ความถี่เดียวกันมี amplitude เพียง \(1.27150\times10^{-17}\) ก็ให้การเปลี่ยน common timing ขนาดเท่ากับ proxy ถ้าเฟสเหมาะสม. นี่เป็น sensitivity ไม่ใช่ค่าของ \(J\) ที่วัดหรือทำนาย. การเพิ่มความละเอียด 2D ไม่ชดเชยข้อมูล flux ที่หายไป. ขั้นชี้ขาดคือระบุ actuator/support และ match near-extremal tube จริงเพื่อตรึง \(J\) กับ Maxwell/fermion response; หากยังปิดไม่ได้ให้เปรียบเทียบกับ [FGM short-transit](FINITE_SIGNAL_FGM.md) ที่ margin เดิมเล็กกว่าโดยคงเกณฑ์รับบิตเดิม. [หลักเทียบ experiment fast-light](https://webhome.phy.duke.edu/~qelectron/pubs/MStennerThesis.pdf) แสดงว่าพีคสัญญาณมาก่อนเวลาอ้างอิงได้โดยที่เวลาอ่านบิตที่กำหนดจาก BER ไม่ได้มาก่อน.

ทำซ้ำ: `python chronos/chronos_next_drive/two_mouth.py --output chronos/chronos_next_drive/two_mouth_results.json` และ `python -m unittest discover -s chronos/chronos_next_drive -p test_two_mouth.py -v`.
