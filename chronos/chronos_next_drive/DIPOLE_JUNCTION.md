# CHRONOS-X · ตัวขับ recoil ต้องรับสสารจากไหน และนาฬิกาเรือนเดิมเปลี่ยนอย่างไร

**ผลตัดสิน:** ผิว timelike ที่ตัดฝุ่นขาออกของ charged recoil ต่อแบบไร้ชั้นผิวเข้ากับ electrovac ไม่ได้ แม้ขยับผิวได้ arbitrary ในคลาสกราฟด้านล่าง ถ้าแก้ด้วยการให้ฝุ่นชนิดเดียวไหลข้ามคอโดยไม่มีแหล่งในคอ ฝุ่นต้องเข้าจากด้านต้นน้ำก่อน; ไม่ใช่ตัวขับที่เริ่มจากคอว่างและสั่งงานปากซ้ายเพียงข้างเดียว ที่สำคัญ **ฝุ่นบวกสามารถลดเวลาไป–กลับบนเรือนเดิม** ในตัวเทียบ Einstein–Maxwell เฉพาะที่ที่คำนวณแยกต่างหาก แต่ยังกลับมาหลังส่งและไม่ใช่คำตอบสองปากที่ประกบครบ

## 1. ข้อหักล้าง exact ที่ผิวตัด

ใช้ \(G=c=1\). จาก [charged recoil](RECOIL_DRIVE.md), \(z=\cos\theta\) และ
\[
 g=-Hdu^2-2du\,dr+
 r^2\left[\frac{(dz-A(1-z^2)du)^2}{1-z^2}+(1-z^2)d\phi^2\right],
 \quad H=f-2Az(r+2Q^2/r),\quad f=1-2m/r+Q^2/r^2 .
\]
มี \(F_m=Q\,dz\wedge d\phi,\ \star F_m=(Q/r^2)du\wedge dr+QA\,du\wedge dz\) ใน orientation ที่ใช้ และ \(T^{\rm dust}=\rho\,du^2\). ให้ \(w=r-R(u,z)\), \(\Xi^2=g^{-1}(dw,dw)=H+2R_u+2A(1-z^2)R_z+(1-z^2)R_z^2/R^2>0\). เลือก normal \(N=\nabla w/\Xi\) ชี้ไปยัง \(r\) สูงขึ้น และ \(U\) เป็นเวกเตอร์ future-directed หน่วยในผิวตัดที่ตั้งฉากกับหน้าตัด \(u=\mathrm{const}\). \(\partial_r\) เป็น null ตั้งฉากกับหน้าตัด และ \(g(\partial_r,N)=1/\Xi\), จึงได้ \(U+N=\Xi\partial_r\). เนื่องจาก \(g(\partial_r,\cdot)=-du\), จะได้
\[
   T_{NU}^{\rm dust}=-\rho/\Xi^2,\qquad
   T_{NN}^{\rm dust}=+\rho/\Xi^2,\qquad T_{NA}^{\rm dust}=0
\]
เมื่อ \(A\) ในดัชนีสุดท้ายหมายถึงทิศบนทรงกลม. ไม่มีการประมาณ \(A\) หรือการสันนิษฐานว่าผิวนิ่ง.

เมื่อ \([h]=[K]=0\), Gauss–Codazzi กำหนดว่า \(G_{NN},G_{Ni}\) ต้องตรงกัน. Pullback ของ \(F,\star F\) และ \(h\) ที่ตรงกันตรึงส่วน normal และ tangential ของ Maxwell ทั้งหมด (ใช้ normal convention เดียวกัน) จึงลบ Maxwell ออกจาก jump ได้. ถ้าอีกด้านเป็น electrovac จะเหลือ jump ข้างบนที่ไม่เป็นศูนย์ทันทีเมื่อ \(\rho>0\); ผลนี้ไม่ขึ้นกับการเลือกผิวกราฟที่จะชดเชยสนามไดโพล. ถ้าใส่ surface stress \(S_{ij}\), ต้องชดเชยทั้ง \(D_iS^i{}_j=-[T_{Nj}]\) และ \([T_{NN}]=\bar K_{ij}S^{ij}\) ใน convention ของ Israel พร้อม jump ของ Maxwell ที่เกี่ยวข้อง. ถ้าใช้ quantum stress ต้องคำนวณ projection จริง ไม่ได้สั่งให้มีค่าชดเชย. [Gürses–Sarıoğlu](https://doi.org/10.1088/0264-9381/19/16/302) · [Mars–Senovilla, §6](https://doi.org/10.1088/0264-9381/10/9/026).

**ทิศของฝุ่นเป็นข้อมูล ไม่ใช่เงื่อนไขให้เลือก:** หากอีกฝั่งเป็น single positive null stream เท่านั้น อัตราส่วน \(T_{NU}/T_{NN}=-1\) และ \(T_{NA}=0\) ตรึงทิศไปตาม \(U+N\) ที่ผิว—ฝุ่นไหลจากคอไปภายนอกที่ปากขับ. ข้อมูลตั้งต้นที่ไม่มีฝุ่น ไม่มี flux เข้าด้านอื่น และไม่มีแหล่งในคอ ไม่สามารถให้ flux ขาออกนี้จาก transport แบบอนุรักษ์. ข้อนี้ไม่ตัดกรณีมีการแปลงสสารใต้ผิวหรือมีตัวขับอื่นที่อนุรักษ์ความเค้น–พลังงานรวม.

## 2. ไดโพลที่วัดได้และทางแก้ retarded สำหรับส่วนหนึ่งของรอยต่อ

ใช้ leading magnetic BR \(g_2=a^2\sec^2 x(-dT^2+dx^2)\), \(g_S=a^2d\Omega^2\), \(a=|Q|\), ยก global time ไปบน universal cover. ในสาขา metric polar / Maxwell axial หลังเลือก \(K_{\rm sph}=h_{aI}=0\), ให้ \(Y=z\), \(\delta\mathcal A=b(1-z^2)d\phi\), \(\beta=b/Q\). สมการสาขานี้
\[
 \left(\Box_2-6/a^2\right)\beta=0,\qquad
 h_{ab}/Y=-4\beta\,g_{ab}+8\pi a^2 T^{(1)}_{ab}.
\]
พจน์สสารนี้ใช้กับ conserved radial null stress อันดับหนึ่ง \(T^{(1)}_{ab}\) ที่ coefficient ของ \(Y\); ไม่ใช่ quantum ansatz. ตรวจเทนเซอร์เชิงเส้นทั้ง 16 Einstein และ 4 Maxwell components สำหรับ \(T^{(1)}_{ab}=\rho_1(T+x)\,(d(T+x))^2\). ถ้าไม่มีฝุ่น การ perturb \(g_{ab}\) เป็น conformal และไม่เลื่อน radial null cone ที่อันดับหนึ่ง; endpoint และ lapse นาฬิกาเป็นคนละผล. ขีดจำกัดศักย์ตรงกับ [Burton–Osburn, App. C.1 (C5)–(C6)](https://arxiv.org/pdf/2010.12984v1) ใน electric dual และ [Pereñiguez, App. B.2](https://arxiv.org/html/2302.10942v4#A2.SS2); [Michelson–Spradlin §3.7](https://arxiv.org/pdf/hep-th/9906056v3) ให้สเปกตรัม dipole \(a^2m_{\rm eff}^2=6\). [Sadhukhan v2 §2.2](https://arxiv.org/html/2609.33511v2#S2.SS2) ไม่ปิด \(\ell=1\) ด้วยการยกสมการ higher multipoles มาใช้.

กำหนดข้อมูลที่ผิว \(\mathcal B=F_{\rm sphere}/d{\rm area}\), \(E_1dY=(\iota_U\iota^*\star F)_{\rm sphere}\) ที่ dipole, และ \(\kappa_1=(\operatorname{tr}_S K)_1\). ที่ BR เลื่อนผิวตาม normal \(\eta Y\):
\[
 \mathcal B_1=-2b/a^2,\quad E_1=-Nb+Q\eta/a^2,\quad
 \kappa_1=2\eta/a^2,\qquad Nb=-E_1+(Q/2)\kappa_1 .
\]
ดังนั้นค่า \(E_1\) เปลี่ยนได้เพราะเลื่อนผิว แต่ combination สุดท้ายตัดผลเลื่อนนั้นออก. ใช้ orientation ร่วมที่แต่ละผิว; เครื่องหมายประจุที่วัดด้วย normal ออกของคนละปลายไม่จำเป็นต้องเหมือนกัน.

ที่ exterior \(r=r_c+\zeta(u)Y\) ใช้ \(f=f(r_c)>0\) ของ reference:
\[
 E_1=\frac{Q(A+\zeta/r_c^2)}{\sqrt f},\qquad
 \kappa_1=\frac{-4AQ^2/r_c^2+\zeta(6m/r_c^3-4Q^2/r_c^4)}{\sqrt f}.
\]
ใน \(\kappa_1\), เทอม \(R_u\) ใน \(N^r\) และ \(\Xi\) หักกันที่อันดับนี้. จาก \(\mathcal B=Q/r^2\) ได้
\[
 \beta=\frac{a^2\zeta}{r_c^3},\qquad N\beta-\gamma\beta=-p A,\qquad
 \gamma=\frac{3m-r_c-2Q^2/r_c}{a^2\sqrt f},\quad
 p=\frac{1+2Q^2/r_c^2}{\sqrt f}.
\]
นี่คือ **เพียง** magnetic flux, dual pullback และ angular trace gate บน background ที่ทาบชั้นนำ ไม่ใช่ Darmois/Israel หรือ quantum matching ทั้งหมด.

- ผิวขับคง \(r_c\) เรียกร้องทั้ง \(\beta=0\) และ \(N\beta=-pA\). คำตอบ retarded จากศูนย์ กับอีกข้าง homogeneous มี \(\beta=0\) ตลอดเมื่อบังคับ Dirichlet ศูนย์; จึงไม่ตรงกับ normal derivative.
- ผิวปรับ Maxwell \(\zeta=-A r_c^2\) ตั้ง \(E_1=0\) แต่เรียกร้อง \(N\beta/\beta=3m/(a^2\sqrt f)\) ในช่วง \(A\ne0\). เท่ากับ homogeneous Robin สำหรับข้อมูลล่วงหน้าศูนย์ จึงยังไม่สามารถให้ waveform ที่ต้องการได้. ที่ \(s=0.2,1,4\) ค่าที่ร้องขอ \(479.1858/a\) ขณะที่ DtN diagonal ประมาณ \(2/a\). passive homogeneous termination \(N\beta_R=-Z\beta_R,\ Z\ge0\) ลด input load เป็น \(D_{LL}-D_{LR}^2/(D_{RR}+Z)\), ไม่ได้เพิ่มถึงค่านี้; พัลส์ไม่เป็นศูนย์ไม่สามารถมี Laplace transform ศูนย์ตลอดช่วงเปิดใน \(s>0\). ไม่สมมติความเสถียรของ Robin ที่ดัดแปลงนี้.
- ถ้าเปลี่ยนผิวสองฝั่งอิสระ ให้ฝั่งไกลเป็น RN อ้างอิงแบบไม่ขับแต่ยอมให้ cut ตอบสนอง. ใน Laplace ใช้ \((D-\gamma I)(\hat\beta_L,\hat\beta_R)^{\mathsf T}=(-p\hat A,0)^{\mathsf T}\). แต่ถ้าฝั่งไกลเป็น spherical wall แช่แข็งจริง \(\mathcal B_1=0\) บังคับ \(\beta_R=0\); angular lapse perturbation ในผิว \(cY=(2\tan X\,\delta x-4\beta_R)Y\) ให้ \(({}^{(3)}R_\Sigma)_1=2c/a^2\). จึงต้องมี \(\delta x=0\) เมื่อ \(X\ne0\), แล้ว \(E_1=0\) บังคับ \(N\beta_R=0\). ตัวรับแช่แข็งรับผล retarded สองเงื่อนไขนี้ไม่ได้โดยไม่มี sheet หรือการเปลี่ยน field/geometry. Clamp Dirichlet อย่างเดียวอาจมีแรงปฏิกิริยาโดยไม่ทำงาน canonical; แรงปฏิกิริยาไม่ใช่หลักฐานว่าป้อนพลังงาน.

**ตัวตรวจอิสระ.** ให้ \(X=\arctan\rho\), cuts ที่ \(\pm X\). สมการ Laplace \(\beta''-(s^2+6\sec^2x)\beta=0\) มีฐานสำหรับ \(s>0\)
\[
 u_\pm=e^{\pm sx}(s^2\pm3s\tan x+1+3\tan^2 x),\qquad
 W[u_+,u_-]=-2s(s^2+1)(s^2+4);
\]
ที่ \(s=0\) ใช้ \(U=1+3\tan^2x,\ V=xU+3\tan x,\ W=4\). Proper-normal derivative ใช้ \(\cos X/a\). Integrating by parts ให้ DtN quadratic form เป็น positive energy (คูณด้วยปัจจัยบวก); minimization ที่ \(s=0\) พิสูจน์ positive Robin stiffness ถ้า \(D(0)-\gamma I>0\), ไม่ได้อาศัย grid เพียงอย่างเดียว.

**ค่าที่รัน:** \(m_i=1-0.25/\ell^2,\ r_c=1.0063a,\ \ell/d=8/\pi,\ d/a=10^4,\ \max |A|a=2\times10^{-16}\). วางพัลส์เรียบยาว \(6\) ใน \(T\), จ่าย \(1.000001\,L_{\min}\) ตาม recoil source. \(f\) เปลี่ยนสัมพัทธ์ \(1.53\times10^{-6}\) จึง freeze เฉพาะ comparator นี้; มวลไม่หลุด floor ที่ตั้ง. ใน DtN มี \(\hat\beta_R/\hat\beta_L=9.28\times10^{-13}\) ที่ \(s=1\), ไม่ใช่ power transmission. Numerical weak operator ใช้ integral \(6\Delta\tan x\) ต่อ dual cell; mesh 1600→12800 ให้ relative error สูงสุดของ Laplace traces ที่ \(s=1.5\) จาก \(9.99\%\) เป็น \(0.203\%\), work–energy relative residual \(2.14\times10^{-14}\) ที่ mesh ละเอียดสุด. Front จริงมาจาก finite propagation ของสมการ \(L=2X=3.1290475\) ใน \(T\) (เท่ากับ \(7.96805\,d/c\) ใน reference normalization), ไม่ใช่เวลาของ peak จาก grid. Peak ฝั่งไกลคงต่างราว \(7.5\%\) บนสอง mesh ละเอียดสุด; ไม่ใช้รับรอง waveform ทั้งหมด. [Pulse data](../../research-mission/dipole-junction-verification/pulse-results.json).

## 3. การส่งฝุ่นผ่านคอไม่ใช่คำสั่งข้างเดียว

ให้ปากขับอยู่ที่ \(x=-X\). ฝุ่นที่ไหลออกที่นั่นเป็น chiral mode \(v=T+x=\mathrm{const}\), จากขวาไปซ้าย ตรงข้ามกับ front ของ magnetic dipole ที่ส่งจากฝั่งขับไปขวา. ใน leading control \(\rho_1(v)\) ต้องเกิดที่ขวา \(T_R=T_L-L\). พัลส์ซ้ายที่เริ่ม \(T_L=0\) ต้องมี inflow ขวาเริ่ม \(T_R=-3.1290475\), ไม่ใช่สัญญาณย้อนจากซ้าย; เป็นเหตุที่ป้อนมาก่อน. หากเริ่มป้อนขวาที่ \(0\), ที่ซ้ายต้องรออย่างน้อย \(L\) ในระบบหน่วยนี้. นี่เป็นเวลาใน leading cut normalization ไม่ใช่ proper time บนนาฬิกาตัวเดียวข้ามสองภายนอก. การขยับผิวแก้ค่าตัวเลขได้เมื่อแก้ geometry ใหม่ ไม่ได้สร้างฝุ่นใน past domain of dependence ที่ว่าง.

**ห้ามเก็บแต่ dipole แล้วเรียกว่า NEC:** ใน exact Kundt control
\[
 g=a^2[2\,dv\,dy+(-1-y^2+H(v,z))dv^2+d\Omega^2],\qquad
 8\pi T_{vv}^{\rm dust}=-\tfrac12\Delta_{S^2}H
\]
ใช้ unit-sphere Laplacian และ monopole Maxwell เดิม. Tensor checks ยืนยันสมการ; integrate บนทรงกลมปิดได้ค่าเฉลี่ยศูนย์ จึงไม่มี smooth \(H\) ที่ให้ \(\rho\ge0\) และไม่เป็นศูนย์ทั่วปัญหา. ต้องให้ monopole สสารกระทบเรขาคณิตที่กว้างกว่า ansatz นี้ (หรือเปลี่ยนแหล่งจริง). [(Kadlecová et al., Eq. (2.48), §III.C)](https://arxiv.org/pdf/0905.2476v2). สำหรับ **ส่วน signed dipole** ของพัลส์เดียวกัน \(v=T+x\), \(H(v,z)=2\ell^2(3mA-2Q^2A')z/r_c^2\) หลัง normalize ที่ผิว; \(\|H\|_\infty\le7.686\times10^{-7}\) ใน cut approximation. \(g^{-1}(dT,dT)=-(\cos^2x/a^2)(1+H\cos^2x)\) ติดลบ; ขา counter-propagating มี \(dT/dx=(1+H\cos^2x)/(1-H\cos^2x)\), เบี่ยงจากเวลาฐานไม่เกิน \(2.415\times10^{-6}\) ใน \(T\) เพื่อข้าม fixed cuts (ขา coflow เป็น \(v=\mathrm{const}\)). ส่วนนี้ไม่ครอบคลุม monopole, moving cut หรือภายนอก.

## 4. Counterexample เฉพาะที่: NEC ทำให้ echo เร็วขึ้นได้ แต่ยังหลังจุดส่ง

แก้ **exact local Einstein–Maxwell + conserved positive null dust** ในหน่วย \(a=G=c=1\) เพื่อแยกผล monopole, ไม่เอาผลนี้ไปแทนสสารของคอ MMP. เลือก \(g=-F(v,y)dv^2+2dv\,dy+R(v,y)^2d\Omega^2,\ F_m=dz\wedge d\phi,\ T_{vv}=\epsilon p(v)/(4\pi R^2)\). \(k=-\partial_y\) เป็น affine incoming generator; \(R^{-2}\) มาจาก conservation. \(\partial_y^2 R=0\) จาก \(yy\) Einstein จึงเขียน \(R=B(v)+C(v)y\). ยึดนาฬิกา geodesic \(y=0\) โดย \(F(0)=1,\ F_y(0)=0\) (เงื่อนไขที่ \(y=0\) ทุก \(v\)); \(v=\tau\) ที่เรือนนี้. ผิวสะท้อนทดสอบ \(y=1\) ตรึงที่ระยะ affine จากนาฬิกาโดย normalize \(k\cdot U=-1\), ไม่ตรึงจากชื่อพิกัดอย่างเดียว.

Trace ของสมการฐานให้ \(F_{yy}+2(2C'+CF_y)/R=2/R^4\), integrate ได้
\[
 F=1+\frac{y^2}{B^2R^2}-\frac{2C' y^2}{R},\quad
 2B C'=1-B^{-2}-2CB'-C^2,\quad B''=-C'-\epsilon p(v)/B.
\]
สองสมการ ODE มาจาก angular และ \(vv\) ที่เรือนนาฬิกา; อนุพันธ์ตาม \(y\) ของ angular residual หายด้วย trace, ส่วน \(R^2\) คูณ \(vv\) residual คงที่ตาม \(y\) ด้วย Bianchi และ conservation. Maxwell monopole ปิดทั้ง \(F,\star F\). ดังนั้นไม่ใช่การเดา delay function. ใช้ \(p=\sin^2(\pi(v-0.9)/0.5)\) ภายใน \([0.9,1.4]\), ศูนย์นอก. ทั้งช่วง \(y\in[0,1]\) เย็นก่อนพัลส์บน slice \(T=v-\arctan y=0\).

ขาออกแก้ \(dv/dy=2/F\) จาก \(v=0,y=0\); ขากลับ \(v=\mathrm{const}\). แบบ linear อิสระ \(B=1+\epsilon\psi'\), \(C=\epsilon\psi\), \(\psi'''+\psi'=-p(v)\), \(F_1=-6y^2\psi'-2y^3\psi\); ค่าตั้งต้นศูนย์ให้ \(\psi'=-\int_0^v\sin(v-s)p(s)ds\), \(\psi=-\int_0^v(1-\cos(v-s))p(s)ds\). ดังนั้น
\[
 \left.\frac{d\Delta\tau}{d\epsilon}\right|_0
 =-2\int_0^1\frac{F_1(2\arctan y,y)}{(1+y^2)^2}\,dy=-0.0606317699968.
\]
Exact-geometry numerical rays ที่ \(\epsilon=10^{-3}\) ให้ \(\Delta\tau=1.5707356985\,a/c\), เทียบ \(\pi/2=1.5707963268\,a/c\). ที่ \(\epsilon=6.25\times10^{-5}\) difference quotient เข้าใกล้อนุพันธ์คลาด \(2.17\times10^{-7}\). Bootstrap บน \(0\le v\le2,\ 0\le y\le1\) ให้ \(|F-(1+y^2)|<0.00950\) สำหรับ amplitudes ที่ทดสอบ; \(g^{-1}(dT,dT)=-1/(1+y^2)+(F-1-y^2)/(1+y^2)^2<0\) ตลอด control. ช่วงไป–กลับสั้นลงจริงตามนิยามเรือนเดียว แต่ไม่มีการส่งถึงอดีต. นี่ไม่ขัดกับ [Gao–Wald](https://arxiv.org/abs/gr-qc/0007021v2) ซึ่งใช้สมมติฐาน global และ fastest paths คนละกรณี. [Hadar–Lupsasca–Porfyriadis §V](https://arxiv.org/pdf/2012.06562v3) ศึกษา spherical null pulse/backreaction ใน connected near-AdS2; ตัวเทียบนี้จึงไม่ได้อ้างว่าเป็นการค้นพบกลไก backreaction ใหม่. ผลที่ตรวจคือเครื่องหมายของ observable แบบ affine-mirror ที่กำหนด. [Matter data](../../research-mission/dipole-junction-verification/matter-results.json) · [ตัวตรวจ symbolic](../../research-mission/dipole-junction-verification/symbolic.py).

## 5. ตัวตัดสินสำหรับกลไกจริง

ที่ recoil graph แต่ละปาก \(u+\lambda w\) temporal บน neighborhood กะทัดรัดสำหรับ \(\lambda>0\) เล็กพอ เพราะ \(g^{-1}(d(u+\lambda w),d(u+\lambda w))=-2\lambda+\lambda^2\Xi^2\). แต่นี่ไม่ใช่การพิสูจน์ global time function: ต้องผ่าน seam ทั้งสองใน common exterior, actuator, ขอบและทิศอนาคตเดียวกัน. ถ้ามีฟังก์ชันเวลาร่วมจริงและ \(\tau_R<\tau_S\) บนนาฬิกาเดียว มันตัดเส้นทาง future causal \(S\to R\). หากไม่มี certificate ไม่ได้แปลว่ามีเส้นทางนั้น. ถ้าพบทางจริงยังต้องแยกผลเลือกบิต 0/1 ภายใต้การเตรียมและ incoming/boundary controls เดียวกันโดยไม่กำหนดค่าอ่านล่วงหน้าหรือ postselection. [Bernal–Sánchez](https://arxiv.org/abs/gr-qc/0401112v3).

เกณฑ์ถัดไปคือ finite-current control ที่กระแสไฟฟ้าและแรงปฏิกิริยาเชิงกลอยู่ภายนอกผิวตัดและมาจาก local drive, ใช้ sourced magnetic-RN equations ของ Pereñiguez และตรวจ clock compatibility ทั้งสอง seam ก่อนลงทุนคำนวณ quantum stress. แยกกรณีที่ผ่านได้แต่มี temporal function ออกจาก topology ที่สูญเสียฟังก์ชันนั้นจริง; [FKZ ring comparator](https://arxiv.org/html/2305.03887v1#S6) ให้กรณีหลังทางคณิตศาสตร์แต่มีสตริงละเมิด NEC และยังไม่มีการเตรียมพร้อมแหล่งครบหรือการรับบิตจริง. ไม่มีการกำหนด clock offset เองหรือใช้ผลจาก simulator เป็นหลักฐานการย้อนเวลา.

[Verification](../../research-mission/dipole-junction-verification/VERIFICATION.txt) · [Prior work](../../research-mission/dipole-junction-verification/PRIMARY_SOURCES.md) · [Actuator source screen](../../research-mission/dipole-junction-verification/external-drive-screen.md) · [Council](../../research-mission/dipole-junction-verification/COUNCIL.md) · [Primary PDFs](../../PAPER/dipole-junction/MANIFEST.json).
