# Fermi: มีเส้นแสงกลับก่อนเวลา แต่สนามที่ตัวรับยังไม่ถูกกำหนดจากอดีตอย่างเดียว

เทียบกับ [ข้อจำกัดรอยต่อ Ori](ORI_COLLAR_OBSTRUCTION.md), ใช้เมตริกทอรัส exact ที่สร้างขึ้นเป็นตัวเทียบเพื่อ *ทดสอบเกณฑ์ผู้รับ* ไม่ใช่รับรองแหล่งพลังงาน. งาน [Fermi–Pizzocchero 2018](https://doi.org/10.1088/1361-6382/aace6e) ให้การกลับของอนุภาค และ [Fermi 2019 §§6,8–10](https://arxiv.org/html/1812.09021) ให้รังสี null และการกลับโดยไม่เลื่อนความถี่ไว้แล้ว; §10 ยังตั้งโจทย์ causal propagator. งานนี้เพิ่มการทดสอบช่วงมุมและจุดรับที่กำหนด แล้วตรวจอุปสรรคต่อการตีความว่าเป็นบิตที่ควบคุมได้

## 1. การกลับถึงนาฬิกาเดิม: ผลของเมตริกที่กำหนดไว้เท่านั้น

ใช้ \(r=\rho/R,\ T=ct/R\), \(\lambda/R=.6,\Lambda/R=.8\). Shape \(X\) คือ Eq. (2.8) ของ Fermi. กรอบตั้งฉากในทิศ \(T,\phi\) มี one-forms \(u\,dT+aX\,d\phi,\ r u\,d\phi-bX\,dT\) โดย \(u=1-X,\ D=r u^2+abX^2\). Lie momenta \(-p_T=1,\ p_\phi=-\omega\) ให้
\[
U=r u+b\omega X,\quad V=aX-\omega u,\quad
P=(U+V)(U-V)/D^2,\quad
\dot T=(ruU-aXV)/D^2,\quad \dot\phi=(bXU+uV)/D^2 .
\]
Reduced null Hamiltonian \(2{\cal H}=p_r^2+p_z^2-P\). ในระนาบ ใช้ \(\sqrt{P}\) เป็นความเร็วรัศมี แยก primitive ของส่วนแบนกับ integral กำแพงสองข้าง. นอกระนาบ ใช้ ODE ของ Hamiltonian เทียบกับ planar quadrature, วัด residual ของ null constraint และตรวจ \(U/D>0\) (future orientation). รับที่ผิว \(r=2\) ขาออก ซึ่งมี \(dr/d\lambda>0\); จาก patch ที่กำหนดส่งต่อใน Minkowski ต่อถึงนาฬิกาหลัก \(r=2,\phi=z=0\). ทางบนผิวกระบอกและ chord จากกลาง patch อยู่ใน \(r>1.8\) ทั้งหมด; ใช้ relay ย่อยความเร็ว \(0.9c\) และเผื่อเวลาเสริม \(R/c\). ความถี่กล้อง/นาฬิกาที่อยู่กับที่ภายนอกทั้งสองปลายเท่ากันจาก \(-p_T\), ตาม [Fermi Eq. (8.8)](https://arxiv.org/html/1812.09021#S8)

| แบบ | เงื่อนไข | ผล |
|---|---|---|
| ค่าเดิม \(a=.09,b=10\) | \(\omega=.009003\) ที่ \(r=2\) | ออก \(T=-8.17214131\), มุม \(-0.563831\) rad; affine length \(949.371R\); 9 ตัวอย่างรอบศูนย์ออกและถึง patch ภายในประมาณ \(-5.85R/c\) หลังรวม relay |
| ค่าเดิม นอกช่วง | \(\omega=.009003,\ p_z=10^{-6}\) | ออกที่ \(T\simeq+8.84986\) ไม่ผ่านการกลับก่อนเวลา |
| ปรับรูปแบบเดียวกัน \(a=.068,b=.4\) | \(\omega=.185\) ที่ \(r=2\) | ออก \(T=-12.9465631,\ \phi=0.452910\) rad |
| แบบปรับ: fixed patch | \(\omega=.185\pm5\cdot10^{-5},\ p_z\in\{-0.01,0,0.01\},\ z_0/R\in\{-0.005,0,0.005\}\), 27 จุด | ทุกจุดผ่าน: record \([-10.4282,-10.3699]R/c\), max null residual \(3.34\cdot10^{-10}\) |

Fixed patch ของแบบปรับมี \(\phi=.453\pm.228\), \(|z|/R\le.035\); ยังเผื่อ azimuth เริ่ม \(\pm.02\) ด้วยสมมาตร. ความต่อเนื่องและการตัดผิว \(r=2\) แบบ transverse รับประกันว่ามีช่วงเปิดรอบรังสีกลาง แต่ **27 จุดไม่รับรองกล่องสามมิติทั้งกล่อง** และไม่ได้จำลอง diffraction/การจับพัลส์. ส่วนช่วงสองมิติในระนาบ (หนึ่งพารามิเตอร์มุม) ได้รับรองแบบต่างกัน: สำหรับ *ทุก* \(\omega\in[.18495,.18505]\) ใช้เลขตรรกยะ 32 cells ต่อกำแพง ประเมิน upper numerator และ lower denominator ของ \(dT/dr=(ruU-aXV)/(D\sqrt{(U+V)(U-V)})\) จาก endpoint ของ \(r\) และ monotone \(X\), ใช้ integer floor กับรากที่ตัวหารและ ceiling กับรากของเวลาลบในแกน. ได้ upper bound \(-11.7062476R/c\) ที่ขาออก และ \(-3.7221206R/c\) เมื่อส่งต่อด้วยวงแหวนรับทุกมุมที่ \(0.9c\) พร้อมเผื่อ \(R/c\). เป็นการรับรองช่วงของ **เส้นทดสอบและ relay อุดมคติ** เท่านั้น. ภาควัสดุของเมตริกถูกกำหนดแบบย้อนจาก Einstein tensor และมีความหนาแน่นพลังงานติดลบ (§9)

## 2. อุปสรรคของสนามจริงกว่าเส้นแสง: โหมดบวกที่ไม่มีคลื่นขาเข้า

ในภาค axisymmetric \(m=0\) ของ massless test scalar ให้ \(w=D/r>0\) และ \(W=-g^{TT}=(r^2u^2-a^2X^2)/D^2\). ในหน่วยข้างต้น \(W=1\) นอกทอรัส และ \(W=-1/b^2\) ในแกน. สัมประสิทธิ์นอกทอรัสเป็น Minkowski และ \(w=1\); ไม่มีปัญหาพิกัดที่แกนเมื่อใช้การยกเป็นฟังก์ชัน axisymmetric บน \(\mathbb R^3\). ตั้ง \(\Phi=e^{\kappa T}\psi\), ได้สมการ
\[
H_\kappa\psi=0,\qquad H_\kappa=-w^{-1}\operatorname{div}(w\nabla)+\kappa^2 W .
\]
เลือก self-adjoint form ใน \(L^2(w\,d^3x)\) ด้วย axis regularity. คูณด้วย \(\sqrt w\) แปลงเป็น flat Laplacian บวก potential ที่ต่างจากค่าคงที่ \(\kappa^2\) ใน compact set เท่านั้น; essential spectrum เริ่มที่ \(\kappa^2\). หลักฐานการมี eigenvalue ศูนย์ที่ \(\kappa>0\):

1. ส่วนลบของ \(W\) อยู่ภายในบอลรัศมี 1.8. จาก Hardy ใน 3 มิติ \(\int_K\psi^2\le4(1.8)^2\int|\nabla\psi|^2\). ใช้ \(D\ge r ab/(r+ab)\) ในทอรัส (\(.2\le r\le1.8\)) จากการ minimize quadratic in \(X\), จึง \(w\ge ab/(1.8+ab)\), \(wW_-\le a^2/(.2 D_{\min})\), \(D_{\min}=.2ab/(.2+ab)\). ดังนั้นสำหรับ \(\kappa\) เล็กพอ quadratic form เป็นบวกและไม่มี zero mode.
2. ใน meridional disk \(d=\sqrt{(r-1)^2+z^2}<.6\) ของแกน ใช้ trial \(\psi=(1-d^2/.6^2)_+\). Measure \(D\,dr\,dz\,d\phi\) คงที่ในแกน. การอินทิเกรตแบบ polar ให้ gradient-to-norm \(6/.6^2\), ดังนั้น Rayleigh quotient \(6/.6^2-\kappa^2/b^2<0\) เมื่อ \(\kappa>b\sqrt6/.6\).
3. ค่าต่ำสุดของ spectrum ต่อเนื่องใน \(\kappa^2\) เพราะ \(W\) bounded; ต้องข้ามศูนย์ที่เป็น discrete eigenvalue. Ground state เลือกให้เป็นบวกและมองเห็นได้จากตัวรับภายนอกที่มี nonnegative smearing. ได้ช่วงคุมแบบเดิม \(0.32236\lesssim \kappa_{\rm phys}R/c\lesssim40.82483\) และแบบปรับ \(0.034489\lesssim\kappa_{\rm phys}R/c\lesssim1.632994\); ไม่ได้ resolve ค่า eigenvalue จริง. ทำ min–max ด้วย \(N\) ฟังก์ชันอิสระที่มี support ในแกนให้มีรากอัตราโตสูงได้ไม่จำกัด: ที่ \(\kappa\) คงที่ positive essential gap, จำนวนระดับไม่บวกจำกัด และบน compact \(\kappa\)-interval ที่ห่างศูนย์ควบคุมพร้อมกันด้วย Neumann bracketing บนบอลครอบทอรัส.

ภายนอก \(\psi\) ลดแบบ Yukawa. \(\Phi\) ลดเมื่อ \(T\to-\infty\) ที่ตำแหน่งคงที่ และ \(r\Phi\to0\) ที่ \(\mathscr I^-\) เมื่อคง \(T+r\). มี spatial norm จำกัดที่ทุก \(T\) จำกัด (ไม่เรียกว่าพลังงานบน Cauchy slice เพราะ \(T=\text{const}\) ไม่ spacelike ทุกที่), แต่โตในอนาคต. ดังนั้น **ไม่มีคลื่นขาเข้า + สงบเมื่อย้อนถึงอดีตอนันต์** ไม่ได้กำหนดผลอ่านแม้แหล่งส่งเป็นศูนย์. นี่คือข้อจำกัดที่ชัดเจนของ scalar + กฎขอบดังกล่าว ไม่ได้ตัดทุก wave sector, ทุก prescription หรือ Maxwell. [Bachelot §§IV–V](https://www.numdam.org/item/SEDP_2001-2002____A7_0.pdf) พิสูจน์กลไก exponential outgoing resonances คล้ายกันบนเมตริกอื่น และศึกษาชั้นฟังก์ชันที่แคบลง; [Friedman–Morris](https://arxiv.org/abs/gr-qc/9411033) เป็นผลมีเงื่อนไขสำหรับ time tunnels อื่น ไม่ใช่การรับรอง Fermi.

## 3. พัลส์ที่ดูเหมือนมาก่อน อาจมาจากกฎขอบอนาคต

เมื่อมีแหล่ง \(J\) ให้ \(Q(T)=\langle\psi,W\Phi(T)\rangle_w\) และ \(S(T)=\langle\psi,J(T)\rangle_w\). Projection ให้ \(Q''-\kappa^2Q=-S\). คำตอบ zero-before-source ใช้ retarded \(\sinh\) kernel และโตในอนาคตสำหรับแหล่งทั่วไป; การบังคับ bounded **ทั้งอดีตและอนาคต** ใช้ \(Q=\int e^{-\kappa|T-s|}S(s)/(2\kappa)\,ds\) ซึ่งมีหางก่อนพัลส์. ดังนั้นห้ามนับ pre-choice response เป็นการส่งบิตถ้ายังไม่ได้อธิบายว่าฟิสิกส์เลือกเงื่อนไขอนาคตนี้อย่างไร. โจทย์ที่ตัดสินได้ถัดไปคือหา preparation/กฎขอบที่เป็นอิสระจากบิต และพิสูจน์ source→detector map ที่มีอยู่ ไม่กำกวม และเสถียร; ถ้าหลักฐานนี้ไม่มี ให้คง Fermi เป็นตัวเทียบทางเรขาคณิต ไม่เพิ่มความละเอียดการยิงรังสีแล้วอ้างประโยชน์ทางกายภาพ

[ซอร์ส](fermi_null.py) · [ผลดิบ](fermi_null_results.json) · [เปเปอร์ที่เก็บ](../../PAPER/chronos-exit/README.md)

