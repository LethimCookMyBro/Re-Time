# CHRONOS-X · ข้อมูลตั้งต้นของแหล่งเฉพาะที่บน FGM cover ที่มีสองคอ

**ผล:** แก้ Hamiltonian constraint แบบไม่เชิงเส้นบนผิว \(K_{ij}=0\) ของ **classical FGM dihole** ในโดเมนจำกัด โดยต่อทั้งสองหน้าคอตาม deck symmetry จริง ไม่ตั้ง Neumann แยกทุกคอ. พบว่าเพิ่มมวลพักบวกจาก electrovac ที่ปากเดียวทำให้ผิวตั้งต้นฝั่งไกลเปลี่ยนในคลาสนี้. แต่สร้างคู่ข้อมูลอีกแบบที่ **มีความหนาแน่นสสารไม่ติดลบทั้งคู่และต่างกันเฉพาะในคลังสสารใกล้ปากเดียว** ได้ โดยข้อมูลที่คอและขอบนอกเหมือนกันและสามารถคงมวลพักรวมได้. ความต่างนี้ช่วยแยก “เพิ่มมวลใหม่” ออกจาก “ขับโดยจัดสรรมวลเดิม” ก่อนนำไปแก้พลวัต. ทั้งสองกรณีเป็นข้อมูลตั้งต้น ไม่ใช่เหตุการณ์รับบิต.

## 1. เรขาคณิตและรอยต่อที่ใช้

ใช้ [Emparan–Teo, §§3–4](https://arxiv.org/html/hep-th/0104206v3#S3) สำหรับ exterior exact และ [FGM, Fig. 3](https://arxiv.org/html/1908.03273v2#S1) สำหรับ cover: มี exterior สองแผ่น แต่ละแผ่นมี rods สองอัน. Sheet reflection \(S\) ต่อแต่ละ rod เข้ากับ rod เดิมบนอีกแผ่น; deck \(J=S\,P\) สลับแผ่น **และ** สะท้อนตำแหน่งปาก \(P:z\mapsto-z\) (ส่ง frame และฟลักซ์กำกับด้วย). ดังนั้นแหล่งที่ \((+,z>0)\) มีภาพที่ \((-,z<0)\); ไม่ใช่เพิ่มแหล่งที่สองใน exterior ตัวแทน. ใช้ magnetic dual ของ electric seed; \(A_t=-\mathcal C/(\mathcal A+\mathcal B)\) เป็น odd ใน \(z\) ขณะที่ \(f,e^{2\gamma}\) เป็น even. เลือก lift รักษา orientation เพื่อให้ Maxwell two-form ต่อภายใต้ deck; code audit ใช้ \(|B|^2\) ไม่ได้ประมาณ dynamics ของ charged currents.

ใน exterior ตัวแทน ให้ \(u=\psi-1\). ที่ผิวคู่ ใช้ \(u_N=P^*u_S\) และ \(n_N(u_N)=-P^*n_S(u_S)\) เมื่อ normals ชี้เข้า retained exteriors. ใน parity split \(P\)-even ใช้ Neumann ที่ rods, ส่วน \(P\)-odd ใช้ Dirichlet; มีแรงเฉลี่ยแบบ odd ตั้งฉากผิวได้ แม้ค่าที่หน้าคอทั้งคู่เท่ากัน. ส่วนแกนจริงนอก rods ใช้ regular branch บน cone ไม่มี \(\log\rho\) หรือฟลักซ์ไปยังเส้นแกน. การตั้ง Neumann แยกที่ rods เท่ากับเพิ่ม mirror symmetry ที่ source จริงไม่มี.

## 2. แก้ข้อจำกัดทั้ง Hamiltonian และ Maxwell บนผิว

ตั้ง \(h=\psi^4 h_0,\ K_{ij}=0,\ E=0,\ B=\psi^{-6}B_0\) และมวลพักเป็นกลางที่หยุดชั่วขณะ \(\rho=\psi^{-6}\rho_*\), \(j_i=0\). Maxwell Gauss constraint คงเดิมเพราะ \(i_B dV_h=i_{B_0}dV_0\). Momentum constraint เป็นศูนย์ ไม่รองรับการสมมติว่ามีเพียง null dust ขาเข้าในข้อมูล \(K=0\) นี้. \(\rho_*\) เป็นความหนาแน่นเทียบ volume พื้นหลังจึงรักษามวลพัก \(\int\rho_* dV_0\) ที่กำหนดไว้ในการแก้โจทย์.

คง tension และ embedding ของ ideal strings บนผิวนี้; \(\rho_{\rm string,\psi}=\psi^{-4}\rho_{\rm string,0}\) เพราะ transverse proper delta เปลี่ยนตามพื้นที่. พจน์ distributional \(R_0\psi\) และ string energy หักกัน และ conformal factor regular ไม่เปลี่ยน cone deficits. ดู [Fursaev–Solodukhin](https://doi.org/10.1103/PhysRevD.52.2133) สำหรับการตีความ curvature บน ideal cone; ไม่ใช่การแก้โครงสร้างภายใน string. จาก constraint ในหน่วย \(B\) geometrized:
\[
 -\Delta_0\psi+\frac{|B_0|^2}{4}(\psi-\psi^{-3})
     =\frac{2\pi G\rho_*}{\psi},\quad
 L u_{\rm lin}=2\pi G\rho_*,\qquad L=-\Delta_0+|B_0|^2.
\]
สำหรับ \(\rho_*\ge0\) พจน์ reaction เมื่อนำทุกเทอมมาอยู่ด้านซ้ายเพิ่มตาม \(\psi>0\); \(\psi=1\) เป็น subsolution. Maximum principle และความต่อเนื่องผ่านผิวคู่ให้คำตอบบวกที่มีขอบ \(\psi=1\) (หรือ regular solution ที่ลู่เข้าหา 1 ที่อนันต์) เป็น \(\psi>1\) ในส่วนเชื่อมต่อด้านในเมื่อแหล่งไม่เป็นศูนย์. Finite regular domain มี supersolution จาก Poisson upper barrier และความเป็นเอกลักษณ์จาก monotonicity. เครื่องหมายนี้ใช้เฉพาะตัวแปร conformal ของคลาสนี้ ไม่ใช่คำตัดสินเกี่ยวกับผลต่างสสารสองสถานะหรือการเคลื่อนของแสง.

**ตรวจแยกจาก nonlinear residual:** lapse พื้นหลัง \(N_0=\sqrt f\) แก้ \(LN_0=0\) นอก strings. สำหรับ linear source \(\mathcal S=2\pi G\rho_*\) หรือ effective \(\mathcal S=L(\psi-1)\) ในกรณี nonlinear, ใช้ Green identity ใน exterior ตัวแทน:
\[
 -\int_{\partial_{\rm out}}N_0\partial_{n_{\rm out}}u\,dA_0
 =\int N_0\mathcal S\,dV_0+\sum_{\rm rods}\kappa_H\int_Hu\,dA_0 .
\]
ที่ rod \(N_0=0,\ \partial_{n_{\rm out}}N_0=-\kappa_H\); ที่ขอบนอก \(u=0\). แกนกรวย regular ไม่มีเทอมฟลักซ์. ที่อนันต์ต้องใช้ conical area normalization; finite box flux ในผลนี้ **ไม่ใช่ ADM mass**.

## 3. ค่าที่คำนวณได้บน classical FGM seed

ใช้ \(m=1,a=6,b=.6,\alpha_{\rm in}=.998\) ใน Weyl units, ไม่ใช้ nominal \(a=100\) หรือ quantum-opened metric. แหล่งเป็น toroidal density bump รัศมีพิกัดใน meridional plane .5 ใกล้ \((\rho,z)=(1.2,7.3)\), มวลพัก .04 ต่อ physical source. เขียน finite volume บนสอง half-domains \(z>0\) และ \(z<0\) ปรับเครื่องหมายพิกัดของหลังให้เท่ากัน. ค่าคอนดักแตนซ์คือ \(\rho/N_0\): ที่แกนจริงลู่ศูนย์ แต่บน interior ของ horizon rods ลู่ค่าที่ไม่เป็นศูนย์. ต่อ cells สองฝั่งที่ \(z=0\) และจับคู่ cell faces ของ rods พร้อม orientation; ตรึง \(\psi=1\) ที่ outer box. น้ำหนัก Maxwell ใช้ \(\rho f^{-3/2}|\partial A_t|^2\) จากการ dualize ไม่สมมติสนาม RN ทรงกลมแยกแต่ละปาก.

| การทดสอบ | ผลที่สังเกต |
|---|---|
| \(h=.1,\ \mathrm{box}=12\), solve nonlinear | \(u\) ฝั่งไกล \(5.54326\times10^{-4}\) ที่จุดสะท้อนของศูนย์แหล่ง; พื้นที่ผิวคอที่ทำเครื่องหมายไว้เพิ่ม **0.811%**. Mean curvature จาก normals ที่ชี้เข้า exteriors เปลี่ยนเครื่องหมายตรงข้าม \(\pm .0027101/m\); ผิวเดิมจึงไม่ใช่ minimal surface ทั้งคู่ตาม coordinate เดิม. |
| วิเคราะห์ error | relative residual ของสมการ discrete \(2.19\times10^{-14}\); lapse flux identity ต่าง \(1.56\times10^{-4}\) ในกริด .1 จาก \(4.55\times10^{-4}\) เมื่อ \(h=.3\). ขยายกล่อง 12→18 ที่ \(h=.15\) ให้ far sample \(7.54624\times10^{-4}\) ในกล่องใหญ่และ area \(0.914\%\); ขนาดผลขึ้นกับขอบมากกว่า solver residual. |
| ทดสอบข้อมูลแบบชดเชย | บนกริด .1 สร้าง \( \max|\Delta\psi|=6.47\times10^{-6}\) ในคลังเดียว. น้ำหนักมวลแต่ละ cell เปลี่ยนทั้งลบและบวก แต่ density ของทั้งสองสภาวะไม่ติดลบ. \(\Delta\psi=0\) ที่ทั้งสองคอและขอบนอก; residual \(2.21\times10^{-14}\). ไม่อ้างว่ามวลพักรวมเท่ากัน. |
| ทดสอบคงมวลพักรวม | ใช้ compact bumps สองอันต่างเครื่องหมายและหาคูณของอันที่สอง \(1.248014747\). ทั้งสอง profile มี density ไม่ติดลบ, ทั้งสองคอและขอบนอกเหมือนเดิม. \(\max|\Delta\psi|=8.27\times10^{-6}\), มวลพักรวมต่าง \(7.62\times10^{-21}m\) ใน discrete arithmetic; residual \(2.20\times10^{-14}\). |

คำนวณพื้นที่ของ **marked rods** ด้วย \(\int_H\psi^4dA_0\), \(dA_0/dz=2\pi/\kappa_H\); ยังไม่ได้ค้นหา MOTS/minimal surfaces ใหม่. Mean curvature ใช้ \(H=\psi^{-2}(H_0+4n_0\log\psi)\) และวัดที่ผิวเดิม. มุมกรวยให้ข้อเช็กเฉพาะเชิงมุม: นิยาม \(x\in[-1,1]\) จากพื้นที่ฝาครอบบนผิว axisymmetric และ \(\mathcal F(\pm1)=0,\ \mathcal F'(\mp1)=\pm2\alpha_\mp\) ใน \(h_H=(A/4\pi)(dx^2/\mathcal F+\mathcal F\,d\phi^2)\). อินทิเกรต \(K_{\rm reg}=-(2\pi/A)\mathcal F''\) ได้ \(\int_H xK_{\rm reg}dA=2\pi(\alpha_+-\alpha_-)\), ซึ่งถูกหักหมดเมื่อรวม curvature deltas ที่ขั้ว. จึงไม่ควรใช้ intrinsic curvature dipole นี้อ้างว่าไม่มีปฏิกิริยาเชิงมุม; ให้ใช้ normal ที่ผิวตัดหรือ higher moments แทน.

## 4. ช่องที่ยังไม่ถูกปิด: ใช้คลังสสารเดิมแทนการเติมมวลจากศูนย์

เมื่อ \(\psi_0\) มี \(\rho_{*,0}>0\) ใน collar, เลือก \(\varphi\) smooth มี compact support อยู่ลึกในส่วนที่ density มี positive lower bound, พร้อมภาพ \(J\). ตั้ง \(\psi_1=\psi_0+\epsilon\varphi\) และนิยาม
\[
 \rho_{*,1}=\frac{\psi_1}{2\pi G}
 \left[-\Delta_0\psi_1+\frac{|B_0|^2}{4}(\psi_1-\psi_1^{-3})\right].
\]
นอก support ทุกอนุพันธ์กลับเป็นค่าเดิม. สำหรับ \(\epsilon\) เล็กพอ, \(\rho_{*,1}\ge0\) ตามความต่อเนื่องและ positive lower bound ในบริเวณที่แก้จริง. ทั้งสองข้อมูลจึงต่อเข้าคอ, ฟลักซ์แม่เหล็ก และขอบนอกเดิมได้โดยไม่ต้องใส่ stress ติดลบเฉพาะตัว actuator, แม้ \(\rho_{*,1}-\rho_{*,0}\) มีทั้งสองเครื่องหมาย. ตัวอย่าง finite volume ทดสอบ support ของ divergence term ด้วย ไม่ได้ตรวจแค่ support ของ \(\varphi\). คงมวลพักรวมได้ด้วยสอง bumps ที่แยกกัน: first variation ของ \(2\pi G\int\rho_* dV_0\) ในทิศ \(b\) คือ \(\int (4\pi G\rho_*/\psi+|B_0|^2\psi^{-3})b\,dV_0\), จากการอินทิเกรต Laplacian ทีละส่วน. ค่านี้เป็นบวกสำหรับ smooth \(b\ge0\) ที่ไม่เป็นศูนย์ในคลัง. Implicit function theorem จึงให้ปรับ amplitude ของอันที่สองด้วยเครื่องหมายตรงข้ามเพื่อคงมวลพักรวม โดยยังมี density บวกบริเวณที่เปลี่ยน. ข้อนี้ไม่สร้างการเปลี่ยนสภาวะจากอดีตร่วมโดยอัตโนมัติ; ต้องหา actuator ที่มี stress-energy อนุรักษ์และทำการจัดสรรนั้นหลังคำสั่งจริง.

ข้อจำกัดจากงานต้นฉบับ: [Khuri–Weinstein–Yamada, §5](https://arxiv.org/abs/1409.3271) ใช้ positive conformal source, Maxwell scaling และ minimal boundary อยู่แล้ว. ส่วนที่ใหม่สำหรับโครงการคือการใช้ตัวดำเนินการเดียวกันบน geometry conical ของ **FGM จริง**, แยกคู่ \(J\) จากการเพิ่ม mirror source, และใช้ counterexample แบบคลังสสารเพื่อเลือกการขับ. ไม่อ้างความใหม่เชิงวารสารหรือการค้นหาฐานข้อมูลครบทุกงาน.

Council: สาม subagents ตรวจแหล่งงาน, เรขาคณิต/สมการข้อจำกัด และ counterexamples แยกกัน; outsider กับ executor สังเคราะห์ใน main chat ไม่ใช่โมเดลอิสระ. Cross-review โดย subagent เดิมใช้ผลรวมกำลังสองของ jump บน faces ตรวจ positivity และ symmetry ของ operator, ตรวจ static lapse PDE แยกจากตัวแก้ที่ห้าจุด, และยืนยันว่า total added rest mass ของกรณีชดเชยเพิ่มประมาณ \(9.09\times10^{-8}m\) แม้ข้อมูลขอบคงเดิม. ผลที่เห็นต่างคือควรเริ่มจาก positive dose หรือเริ่มจาก reservoir ที่มีอยู่แล้ว: dose ใช้ยืนยันเงื่อนไขรอยต่อและทดสอบโค้ด; reservoir เป็นสาขาที่เอาไปตั้งคำถาม causal ได้. **การทดสอบถัดไป:** ขับคลังสสารรัศมีจำกัดแบบอนุรักษ์จาก precursor และ Maxwell flux ชุดเดียว แล้ววิวัฒน์สอง collars พร้อมกัน (รวมโหมด axial ที่ลง quotient ได้) เพื่อหา event maps จริง. การที่ separate clock maps ขัดกันเพียงอย่างเดียวไม่ได้ให้ CTC ต้องประกอบเส้นทางผ่านคอและขาภายนอกที่เดินได้จริงและกลับก่อนเลือกบน proper clock เดียวกัน.

[โค้ด](fgm_paired_constraint.py) · [ผลคำนวณ](fgm_paired_constraint_results.json) · [เทสต์](test_fgm_paired_constraint.py) · [เอกสารฉบับเต็ม](../../PAPER/fgm-paired-constraint/MANIFEST.json)
