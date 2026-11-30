# Near-boundary scaling of received null windings

ผลคำนวณแยกจาก \(\tau_{\rm CTC}\): สิ่งที่วนรอบคือ **สัญญาณแสงที่กลับถึง receiver ในอนาคต** ไม่ใช่ผู้เดินทางกลับสู่อดีต. ใช้ branch เดียวกับ [Emparan–Tomašević, JHEP 02 (2022) 182, §4](https://arxiv.org/abs/2109.03611) และ [MISNER_PHASE.md](MISNER_PHASE.md), \(0<r\le r_e<1\), \(\mu>0\), \(F=1-r^2+\mu/r\), หน่วย \(L_3=1\). พารามิเตอร์ระยะห่างมุมคือ period \(\Delta\) ของวง compact. ในโดเมนนี้ \(dr\) เป็น timelike covector เพราะ \(g^{rr}=-F<0\), ดังนั้นมี temporal function และไม่มี CTC ในองค์ประกอบนี้. ไม่เปรียบเทียบเวลา singularity กับ CTC onset จากอีก branch.

## Derived limits

นิยาม phase reach ถึงขอบ \( \Phi_e=\int_0^{r_e}dr/[r\sqrt F]\), และ \(C_e=8r_e/(1+\sqrt{1-r_e^2})\). แยก integrand flat matched kernel \(1/\sqrt{r(\mu+r)}\) (primitive \(2\operatorname{asinh}\sqrt{r/\mu}\)). Difference มีลิมิต integrable \((1/\sqrt{1-r^2}-1)/r\), จึงได้
\[
\Phi_e=\ln(C_e/\mu)+o(1).
\]
ให้ \(n\) โต และ \(\mu=C_e e^{-n\Delta-\delta}\) โดยตรึง \(\delta>0\), เพื่อให้สัญญาณลำดับ \(n\) เพิ่งมีช่องว่างเชิงมุมถึงขอบ. จุดรับ \(r_n\) แก้สมการ \(\int_0^{r_n} dr/(r\sqrt F)=\Phi_e-n\Delta\). ใส่ \(r=\mu\sinh^2(z/2)\) แล้ว angular integral กลายเป็น
\[
\int_0^{Z} \frac{dz}{\sqrt{1-r(z)^3/(\mu+r(z))}}.
\]
สำหรับ \(Z\) compact, integrand ลู่เข้า 1 แบบสม่ำเสมอ. ดังนั้น \(Z_n\to\delta\) และ \(r_n/\mu\to\sinh^2(\delta/2)\). Receiver ที่ \(\chi,\phi\) คงที่เป็น geodesic และเวลาเฉพาะที่ **เหลือหลังรับถึงขอบ** คือ \(s_n=\int_0^{r_n}dr/\sqrt F\), จึงได้
\[
\boxed{\displaystyle \lim s_n/\mu=\int_0^\delta\sinh^2(z/2)\,dz=\tfrac12(\sinh\delta-\delta)} .
\]
เมื่อ \(\delta\ll1\), right side \(=\delta^3/12+O(\delta^5)\). สามารถอ่าน proper time ในหน่วย \(L_3/c\); \(\mu\) ในสูตรไร้มิติ ไม่ใช่หน่วย SI acceleration.

## Falsification and scope

[misner_scaling_check.py](misner_scaling_check.py) ใช้ kernel หลังเปลี่ยนตัวแปร, composite Simpson 512/2048/8192 และ bisection แยกจากวิธีของ phase engine. ตรวจทั้ง closed-form limits และให้ test cross-check กับ integrals ใน misner_phase.py. [CSV](results/misner_scaling.csv) ครอบคลุม 54 ชุด. สมการนี้อธิบายโครงสร้างที่ลู่เข้าหาขอบของแบบจำลองหนึ่งเท่านั้น: convergence ไม่ยืนยันว่ามีผู้สังเกตตรวจ echo ได้ที่ความโค้งสูง หรือว่า semiclassical description ยังใช้ได้. ที่กำหนด curvature cutoff \(r_K\propto\mu^{1/3}\), ระยะเข้าถึงเปลี่ยน และ scaling ของ threshold ต่างกัน (ดู MISNER_PHASE.md); ขอบแบบ diagnostic ไม่ใช่สมการ backreaction เพิ่มใหม่. ไม่อ้าง priority; การค้นพบคำตอบที่กำหนดสมการเดียวกันแต่ได้ limiting function อื่น จะเป็นตัวหักล้างที่คำนวณตรวจได้.
