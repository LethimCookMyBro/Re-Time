# Krasnikov \(Q_e\times S^2\): จากเส้นแสงไปถึงช่องบิตในสมการ และด่านที่ยังไม่ผ่าน

**ผลสำคัญ:** ตัวถ่ายทอดแบบ reciprocal ที่กำหนดเหมือนกันสำหรับบิต 0 และ 1 ให้คำตอบคลื่นเรียบเพียงคำตอบเดียวต่อคำสั่ง ในโหมดที่คำนวณและบนเมตริกที่ตรึงไว้. สถานีเดียวกันอ่าน 0 หรือ 1 ที่ \(\tau_R-\tau_C=-17h/(32c)\). แต่การรบกวนข้อมูลเตรียมเล็กเพียงใดก็สร้างข้อมูลที่ไม่มีคำตอบ \(C^1\) บนขอบฟ้าในโปรโตคอลนี้ และแหล่งสสารที่ทำให้เมตริก exact ต้องเสียความกำหนดได้ของวิวัฒนาการในแบบที่สร้างสำเร็จ. นี่ไม่ใช่ผลการส่งบิตที่วัดได้จริง.

## 1. เลือก quotient และพิสูจน์ว่าไม่ได้เอาข้อห้าม compact horizon มาใช้ผิดคลาส

ใช้ [Krasnikov 1998, §§2.1–2.3](https://arxiv.org/pdf/gr-qc/9702031v3#page=2), **กิ่ง \(Q_e\times S^2\)** บนระนาบเต็ม ไม่ใช่กิ่งฝังในจักรวาลเกือบ Friedmann. เขียน \(x=\chi,\ t=\tau\), ตั้ง \(h=c=1\), metric \(g=q+r_0^2d\Omega^2,\ q=f^{-2}(-dt^2+dx^2)\). เจาะปลายสี่จุดของรอยตัด \(t=\pm1,\ |x|<1\); ขอบด้านล่างของรอยตัดบน \(t=1^-\) ระบุเป็นขอบด้านบนของรอยตัดล่าง \(t=-1^+\) ที่ \(x\) เดิม และ \(t=-1^-\) ระบุเป็น \(t=1^+\). ไม่เปลี่ยนมุมบนทรงกลม.

ใกล้จุดเจาะ \((t_i,x_i)\) ตั้ง \(s=64[(t-t_i)^2+(x-x_i)^2]\), \(f=\eta(s)\) เมื่อ \(0<s<1\), \(\eta=1-e^{-s/(1-s)}\); นอกสี่จานไม่ทับกันให้ \(f=1\). Cap แปลกันตรง ๆ ที่ banks ทั้งเมตริกและอนุพันธ์. ให้ \(K\) เป็น Gauss curvature ของ \(q\):
\[
K=f(f_{xx}-f_{tt})+f_t^2-f_x^2
 =4\cdot64^2[(x-x_i)^2-(t-t_i)^2]\,(\eta\eta''-\eta'^2).
\]
ด้วย \(z=(1-s)^{-1}\), \(\eta'=z^2e^{1-z}\), \(\eta''=z^3(2-z)e^{1-z}\); ตรวจ extremal points \(z=2,3\pm\sqrt3\) ด้วย rational bounds ได้ \(|K|<3904<r_0^{-2}=4096\) ที่ \(r_0=1/64\). \(K=0\) ด้านนอก แต่ไม่คงที่ใน cap.

Radial nulls มี \(dx/dt=\pm1\), \(\lambda\propto\int f^{-2}dt\) ต่อกันผ่าน translations. ข้าม bank ไม่เกินหนึ่งครั้งในแต่ละทิศทาง เพราะเดิน \(2h\) ใน \(x\) ระหว่างสองรอยตัดที่มีความกว้างเปิด \(2h\). ปลายเส้นที่ \(t\to\pm\infty\) หรือที่จุดเจาะมี affine length ไม่จำกัด (ที่จุดเจาะ \(f\asymp|t-t_i|^2\)). ข้อพิสูจน์นี้ใช้กับ **radial nulls** โดยตรง ไม่ต้องยืมคำอ้าง b-completeness ของกิ่ง Friedmann.

สถานี \(x=5/4\) ไม่แตะ bank และ \(f=1\) ตลอด. ที่สถานี \(H^+(\Sigma)\) เริ่มที่ \(t=-3/4\), \(\Sigma:t=-2\): ก่อนเวลานี้ไม่มีเส้นอดีตที่ถึงรอยตัดล่างใน \(|x|\le1\); ที่ขอบมี null \(u=t-x=-2\) ไปถึงปลายที่ถูกเจาะในทิศอดีตที่ affine time อนันต์; อีกฝั่งหนึ่งเส้นอดีตเข้าบริเวณวงปิดและหลบ \(\Sigma\) ได้. Generator นี้หลบออกจากทุก compact set เมื่อย้อนอดีต จึงไม่ใช่ compactly generated Cauchy horizon ในความหมายที่ใช้กับ [Brill](COMPACT_HORIZON_STATION.md).

**ตัวเทียบสองขา:** ส่งที่ \((1/8,5/4)\), เข้า bank \((1,3/8)\sim(-1,3/8)\), สะท้อนที่ \((-31/32,11/32)\), ถึงสถานีที่ \((-1/16,5/4)\). รังสีทั้งสองเป็น future-null และอยู่ห่าง cap; proper offset \(-3/16\). บนระนาบไม่ตัดแบบ control เส้นทางเดียวกันใน lift ใช้ \(+29/16\). นี่ยังเป็น **test ray กับกระจก** ไม่ใช่ข้อพิสูจน์ว่าคลื่นและเครื่องส่งทำงาน.

## 2. ทางคลื่นที่คำนวณได้จริงบนพื้นหลัง

ใช้ real scalars สองตัว \(A,B\) ใน spherical \(\ell=0\) sector; ทั้งสองมี principal part \(\Box_g=f^2(-4\partial_u\partial_v)\), \(u=t-x,\ v=t+x\). Emitter และ relay จึงเป็น shell ตามมุม ไม่ใช่อุปกรณ์จุดเดียวที่ไม่มี higher angular modes. ตรึง tensor coupling \(M=M^T\) และข้อมูล \(\Phi=\partial_t\Phi=0\) บน \(\Sigma\), \(\Phi=(A,B)^T\). ให้ \((\Box_g-M)\Phi=bJ_A e_A\), \(b=0,1\), ซึ่งได้จาก kinetic terms มาตรฐาน พร้อม \(-\Phi^TM\Phi/2-bJ_A A\). \(M,J_A\) เป็นโปรไฟล์ภายนอกที่ระบุไว้ ไม่ได้ถือว่ามีสสารคอยสร้างมันโดยอัตโนมัติ.

ให้ \(h_A(v),h_B(u)\) เป็น bump peak 1 ที่ \(v_A=11/8,\ u_B=1/4\), halfwidth \(2w,w\) ตามลำดับ, \(w=1/64\); \(s_A(u),s_B(v)\) เป็น smooth steps ขึ้นจาก 0 เป็น 1 รอบ \(u_A=-9/8,\ v_B=-5/8\) ที่ halfwidth \(w\). บน chart ที่ตัดออก:
\[
\begin{aligned}
A_*&=\mathbf1_{t<1}\,h_A(v)s_A(u)
     +\mathbf1_{t>-1}\,h_A(v+2),\\
B_*&=\mathbf1_{-1<t<1}\,h_B(u)s_B(v)
     +\mathbf1_{t>-1}\,h_B(u+2).
\end{aligned}
\]
ตัวบ่งชี้ไม่ได้เป็นพจน์ source กระโดดบน **quotient**: outgoing pulses ที่ \(t=1^-\) มี support ใน slit และตรงกับ translated profiles ที่ \(t=-1^+\) ทั้ง values และ jets; ที่อีก bank และนอก slit เทอมที่ถูกตัดหายเป็นศูนย์ในย่านของขอบ. \(A\) ข้ามครั้งแรกแล้ว excite relay ที่ \((u_B,v_B)\); \(B\) ข้ามอีกครั้งก่อนถึงสถานี. สัญญาณไม่วิ่งออกนอก metric cones ในพิกัดท้องถิ่น.

\(J_A=-4h_A'(v)s_A'(u)\) รองรับใกล้ \((t,x)=(1/8,5/4)\), \(J_B=-4h_B'(u)s_B'(v)\) รองรับใน relay box \(\mathcal P\) ที่ f=1. ที่ \(J_B\ne0\), \(A_*\ge e^{-1/3}\), ดังนั้นใช้ **ตัวถ่ายทอดเดิมทั้งสองคำสั่ง**
\[
M=\begin{pmatrix}-J_B B_*/A_*^2 & J_B/A_*\\ J_B/A_* &0\end{pmatrix}
\]
บน patch และศูนย์ด้านนอกได้อย่างเรียบ; \(M(A_*,B_*)^T=(0,J_B)^T\). การสลับบิตเปลี่ยนเฉพาะ local drive \(bJ_A\); \(\Phi_b=b(A_*,B_*)^T\) เป็นคำตอบ exact. กำหนดเลือกที่ \(t_C=1/32\); support ของ emitter อยู่ในอนาคตท้องถิ่นของจุดเลือกด้วย margin \(1/16>\pi r_0\), แม้รวมทางแสงยาวสุดรอบส่วนของทรงกลม. ไม่ต้องบังคับข้อมูลบน bank ตามบิต.

### คำตอบไม่ต้องเลือกย้อนหลังในคลาสเรียบที่ใช้

ให้ \(\delta\Phi\) เป็นผลต่างของสองคำตอบเรียบที่มี drive และข้อมูลเดียวกัน. ตั้ง \(j=M\delta\Phi\) ซึ่งรองรับใน \(\mathcal P\), \(u_-\le u\le u_+\subset(0,1/2),\ v_-\le v\le v_+\subset(-3/4,-1/2)\). ใช้ \(\partial_v \delta\Phi_u=\partial_u\delta\Phi_v=-j/4\); radial rays ที่ไม่ใช่ exceptional labels มาถึง \(\Sigma\), source ถูกนับด้วย translation ตาม bank. สองขั้นใช้ได้ทีละ component:

1. บนวง \(x=0,\ -1<t<1\) ที่ระบุปลายเข้าด้วยกัน, \(\delta\Phi_v=0\) เพราะอดีตทางนั้นมี \(x\ge0\). \(\delta\Phi_u\) เจอ \(\mathcal P\) ครบหนึ่งครั้ง (สาย \(u<0\) ที่แปลไป \(u+2\in(1,2)\) ไม่เจอ). ดังนั้น \(\oint d\delta\Phi=-\frac14\int_{\mathcal P}j\,du\,dv=0\). หากมองข้ามเงื่อนไขโมเมนต์นี้จะนับคำตอบที่ไม่เป็น scalar single-valued.
2. ย้อนจากจุดใน \(\mathcal P\) ไปหา \(\Sigma\) ตาม \(v\) คงที่, อินทิเกรต \(\delta\Phi_u\). บนชิ้นไม่แปลได้สี่เหลี่ยม Volterra ถึงจุดนั้น. บนชิ้นหลังแปลไป \(v+2\) พบแหล่งเต็มสองครั้งที่ labels \(u\in[u_-,u_+]\) และ \(u\in[u_--2,u_+-2]\) ผ่านอีกสายย้อนหลัง; ทั้งสองโมเมนต์เต็มเป็นศูนย์จากข้อ 1. เหลือ
\[
\delta\Phi(u,v)=-\frac14\int_{u_-}^{u}\!\int_{v_-}^{v} M\,\delta\Phi\,dv'\,du'.
\]
iterate ขอบ \(\|M/4\|^n (2w)^{2n}/(n!)^2\) ให้ \(\delta\Phi=0\) ในกล่อง. ดังนั้น gradients ของผลต่างทั้งโดเมนหายด้วย characteristic transport จาก \(\Sigma\) บน dense set แล้วใช้ continuity บน exceptional rays; ค่าคงที่เป็นศูนย์จากข้อมูลเดิมและ connectedness. เป็น **uniqueness สำหรับสอง input ที่เข้ากันได้ใน smooth \(\ell=0\) problem** ไม่ใช่ bounded inverse สำหรับข้อมูลทั่วไป. ตัวนับ ray อิสระตรวจ \(1\) full moment บนวง และ \(2\) full moments บวก Volterra ที่ relay.

**ผลอ่าน:** \(B_b=b\) ที่ \(t_R=-1/2,\ x=5/4\). สถานีอยู่นอก **รอยตัด** แต่จุดเลือกและจุดรับอยู่ใน chronology-violating region (เส้นสถานีจากจุดรับไปจุดเลือกต่อกลับเป็นวง). ในช่วงเวลาจำกัด \(t_R\pm w/4\), mean สำหรับ \(b=1\) คือ \(0.9787703141824\), ขณะที่ \(b=0\) ศูนย์; threshold \(1/2\) ให้ \([0,1]\). ปิด relay ให้ \([0,0]\). ใน uncut spacetime การตอบสนอง retarded ยังไม่ถึง \(R\) จาก support ของ drive. ตัวแก้ Volterra อิสระแบบ trapezoid บน \(64,128,256\) panels ต่อแกน มี max field error \(1.6753\,10^{-3},4.2716\,10^{-4},1.0688\,10^{-4}\); outgoing peak ที่ละเอียดสุด \(0.9999912675\), numerical source moments ต่ำกว่า \(10^{-11}\). ไม่ต้องกรอง branch outcome ใดใน model นี้; ยังไม่มี detector หรือ feedback ที่ทำจริง. หากบังคับ \(b=1-\operatorname{decode}(R)\) จะไม่มีคำตอบเรียบสำหรับคู่ผล exact นี้ จึงไม่ใช่สิทธิ์ควบคุม arbitrary feedback.

การปิด relay ไม่ใช่แค่สั่งให้เครื่องอ่านศูนย์: สำหรับ bare massless \(\ell=0\) กับส่วนต่างของ drive ที่รองรับเฉพาะใน \(x>1\) หลังเวลารับ, สายอดีตขวามือก่อน actuation ไม่พบ source. ถ้า segment ที่แปลผ่าน slit วิ่งถึง \(t\) ภายหลัง มันมี \(x<1\) เมื่อย้อนตาม right-moving ray จึงยังไม่พบ source. ดังนั้น \(\partial_u\delta\Phi=0\) ก่อนรับบนด้านขวา; อินทิเกรตตาม \(v\) คงที่ย้อนหลังผ่าน \(x>1\) ถึง \(\Sigma\) ได้ \(\delta\Phi=0\) ณ จุดรับ. ผลนี้ไม่ตัด higher modes หรือแหล่ง/interaction ที่รองรับอยู่ใน slit.

### การรบกวนข้อมูลจริงทำให้เงื่อนไขเรียบล้มเหลว

ให้สัญญาณรบกวนร่วมบน \(\Sigma\): field ศูนย์, \(\partial_t A=\epsilon\,p(x)\) โดย \(p(0)=1\), support ใกล้ \(x=0\) ไม่แตะ \(-2\), และให้ \(B\) ไม่รบกวน. ที่สถานี \(u=-2\) สายอดีตสองฝั่งมี prep footpoints ต่างกัน \(x\to0\) กับ \(x\to-2\). สายตรง \(u=-2\) และสายแปล \(u'=0\) ไม่แตะ source หรือ relay supports จึงให้ \(\partial_u A\) ลิมิต \(\epsilon/2\) กับ 0. การรบกวน smooth มีพลังงาน \(O(\epsilon^2)\) เล็กได้ตามต้องการ; ไม่มี open neighborhood ของข้อมูลเตรียมที่คำตอบยังเรียบ. ไม่ได้ตัด weak solutions, higher \(\ell\), หรือ geometry ที่ปรับ dynamical. งาน [Aref’eva et al.](https://doi.org/10.1007/s11232-008-0137-1) เป็นตัวเทียบ discontinuities ของ slit แบบ **คนละทิศ** ไม่ใช่ทฤษฎีบทนี้โดยตรง.

## 3. แหล่งสสาร: เงื่อนไขพลังงานผ่าน แต่กฎวิวัฒน์เป็นอีกด่าน

สำหรับ warp \(q+r^2d\Omega^2\), \(R_{\mu\nu}k^\mu k^\nu=-2r''/r\) บน affine radial null ray. ถ้าสองทิศ affine complete, \(r>0\) และ NCC, ฟังก์ชัน \(r(\lambda)\) เป็นบวกและเว้าบน \(\mathbb R\) จึงคงที่ทั้งสองทิศ; gradients บนฐานหาย. ผลนี้ไม่ใช้กรณีศูนย์ปกติที่ \(r=0\). ที่ product \(r=r_0\), \(G_{ab}=-r_0^{-2}q_{ab},\ G_{AB}=-K g_{AB}\); ด้วย \(\Lambda=0\) ต้องมี \((\rho,p_\parallel,p_\perp)=(r_0^{-2},-r_0^{-2},-K)/(8\pi G)\). Bound ใน §1 ให้ DEC, NEC, WEC แต่ radial NEC **อิ่มตัว** ทั้งคู่. ดูตัวเทียบ product และสมการสถานะใน [Bronnikov–Kim–Skvortsova](https://arxiv.org/abs/1604.04905).

- **แหล่งทั่วไปที่ตรวจไม่ผ่าน:** canonical kinetic scalars มี radial gradients เป็นศูนย์เมื่อแต่ละองค์ประกอบเคารพ NEC. สำหรับ source-free nonlinear electrodynamics \(L(X,Y)\), \(X=-F^2/4\), สมมติ \(L_X>0\) บน branch; \(T_{kk}=0\) ทั้งสองทิศบังคับ \(F=E\,\mathrm{vol}_q+B_m\,\mathrm{vol}_{S^2}\). สมการ \(dF=0\) กับ displacement ให้ \(B_m,D=\partial_E L\) คงที่ตามฐาน. ถ้า electric constitutive map nondegenerate และเรียบย่อมให้ \(E\) คงที่ตามฐาน, pressure จึงเปลี่ยนตาม \(K\) ไม่ได้. ครอบคลุม Maxwell และ regular Born–Infeld [Russo–Townsend](https://arxiv.org/abs/2211.10689v3); ไม่ได้อ้างว่าตัดทุก anisotropic medium.
- **มีแหล่งจาก action แบบ exact แต่เสื่อม:** ใช้ pure electric \(F=E\,\mathrm{vol}_q\), \(L(X)=\mu\sqrt{2X}-C,\ \mu>0,\ C=r_0^{-2}/(8\pi G)\) บน \(E>0\), \(E=(r_0^{-2}-K)/(8\pi G\mu)\). ที่นี่ \(dF=0\); \(L_X\,{*F}\) เป็น \(\pm\mu\,\mathrm{vol}_{S^2}\) จึงปิด; \(D=\mu,\ \rho=ED-L=C,\ p_\parallel=-C,\ p_\perp=L=-K/(8\pi G)\) ตรง Einstein equations. การสร้างนี้ไม่เพิ่ม quantum stress สมมติ. แต่ \(D_E=0\) ทั้งช่วง. เพิ่ม Maxwell term เล็กแค่ไหน \(\epsilon X\) ให้ \(D=\mu+\epsilon E\), flux conservation บังคับ \(E\) คงที่ทันที ไม่ใช่ regular perturbation ของแหล่งที่สร้างได้.
- **ไม่กำหนดแม้ไม่มีวงเวลา:** บน uncut \(\mathbb R^{1,1}\times S^2\) เลือก \(f_1=1\) หรือ \(f_2=\exp[\delta p(t)p(x)]\), \(p(z)=\mathbf1_{|z|<1}\exp[1-1/(1-z^2)]\), \(\delta=0.1\). ทั้งคู่ globally hyperbolic, มี \(g\), extrinsic curvature, \(F\) และ flux เดียวกันในย่าน \(\Sigma\). \(\sup|p''|<84\) จากขอบ \(z^j e^{1-z}\) ที่ \(z=j\) (ใช้ \(z=(1-s^2)^{-1}\) ใน bound), จึง \(|K_2|\le 2\delta e^{2\delta}\sup|p''|<21<r_0^{-2}\); square-root action เดียวกันให้ exact solutions ทั้งสอง แต่ \(K_2\ne0\) เช่นที่ \((t,x)=(1/2,0)\), invariants ต่างกันจริง. **ความไม่กำหนดของ coupled evolution จึงไม่ใช่แค่ผลของ Cauchy horizon หรือ gauge.**

**เชื่อมด่านกลับสู่เป้าหมายจริง:** ตัวส่ง/คลื่นที่ใช้มี positive radial null stress บางจุด แม้ total product นี้ต้องมี \(T_{kk}=0\). เมื่อแหล่งทุกภาคเคารพ NEC ไม่สามารถเพิ่มคลื่นแบบ self-gravitating ลงในเมตริกเดิมได้. จาก action ด้านบน divergence ของ stress สนามบนคำตอบคือ \(-\Phi^T(\partial_\nu M)\Phi/2-A\,\partial_\nu(bJ_A)\); reciprocal matrix ไม่ได้ให้การอนุรักษ์พลังงานร่วมกับเครื่องส่งโดยอัตโนมัติ. ต้องมี stress ของเครื่องส่งและ relay ที่รับ exchange ตรงข้าม. สมการสสารที่สร้าง background ไม่ได้สร้าง relay/source/detector หรือเลือกให้เกิดรอยตัดจากการเตรียมจริง. ผลบวกอยู่ที่ **smooth fixed-background intervention test**; ผลลบอยู่ที่ stability, backreaction, การสร้าง topology และ constitutive predictability.

[ผลและข้อมูล](../../research-mission/slit-source-verification/results.json) · [แหล่งปฐมภูมิและ gap matrix](../../research-mission/slit-source-verification/PRIMARY_SOURCES.md) · [PDF manifest](../../PAPER/slit-source/MANIFEST.json) · [คำสั่งทดสอบและ rollback](../../research-mission/slit-source-verification/VERIFICATION.txt).
