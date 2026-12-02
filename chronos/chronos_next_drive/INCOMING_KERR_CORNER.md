# Kerr incoming corner: ผ่านทั้งสองรากได้ใน metric เดิม แต่ยังประกบข้อมูลการยุบตัวไม่ครบ

**ผลตัดสิน:** ใน subextremal Kerr แบบ exact, แผ่น null ขาเข้าที่ตั้งฉากกับผิวจริง \((v,r)=(0,r_f)\) ไม่มี caustic เมื่อไล่ย้อนหลังจาก \(r_f>0\) ออกไปทุก \(r\ge r_f\). เมื่อเลือก \(r_f=.9r_-\) จึงมีแผ่นที่ข้ามทั้ง \(r_-\) และ \(r_+\) โดย \(v\) จำกัด ไม่ต้องใช้ twisting principal congruence. แต่ขาออกอนาคตจาก **ผิวเดียวกัน** ไป \(v\to+\infty\) ไม่ใช่หน้าที่สองจากภายนอกเดิม. และทุก graph cut บนแผ่นนี้ที่ยังอยู่ใน \([.9r_-,r_-]\) มี \(\operatorname{diam}/R_A<.956\pi\), เทียบกับ \(\pi\) สำหรับทรงกลม: เปลี่ยน cut อย่างเดียวแก้ความไม่กลมไม่ได้. ผลเหล่านี้เป็นด่านสำหรับการประกบ ไม่ได้สร้าง one-ended collapse หรือเลือกส่วนต่อข้ามขอบการทำนาย.

งานใกล้ที่สุดคือ [Kofroň 2024](https://doi.org/10.1103/PhysRevD.109.084029) และ [Flandera–Kofroň–Ledvinka 2026](https://doi.org/10.1103/k1lm-tbwz) ตั้ง angular Carter data ที่ **outer horizon** และมี chart แสดงทั้งสองรากอยู่แล้ว. [Pretorius–Israel](https://doi.org/10.1088/0264-9381/15/8/012) พิสูจน์ไม่มี caustic สำหรับ optical cones ที่เลือกทรงกลมที่อนันต์. การตรวจนี้ให้ proof จาก turning cut รัศมีจำกัดด้านใน และตรวจ branch, shear budget กับการประกบของโจทย์นี้ ไม่อ้างว่าเป็น chart Kerr ข้ามรากตัวแรก. [An–He](https://arxiv.org/abs/2505.11399v1), [Kehle–Unger](https://doi.org/10.1016/j.aim.2024.109816) และ [Czimek](https://arxiv.org/abs/2610.35836v1) เป็นตัวเทียบการก่อตัว/การประกบต่างขอบเขต ไม่เลือก finite-\(v\) inner cap ให้เรา.

## 1. Normal จริง, optical function และ proof ไม่มี caustic

ใช้ \(G=c=M=1\), \(S=r^2+a^2,\ \Delta=(r-r_+)(r-r_-),\ \Sigma=r^2+a^2\cos^2\theta\). ป้าย generator คือ \(b=\theta_f,\phi_f\); ให้ \(k=\sin b\), \(D=\sqrt{S^2-a^2\Delta k^2}\). เลือก future ingoing \(E=1,L_z=0,Q_{\rm Carter}=-a^2\cos^2 b\), polar momentum ที่หน้าเริ่มเป็นศูนย์. ลำดับ \(p_\theta^2=a^2(k^2-\sin^2\theta)\) และ \(\Sigma\dot r=-D\). \(D^2\ge S(r^2+a^2\cos^2 b)>0\) สำหรับ \(r>0\), จึงใช้ \(r\) ไล่ย้อนเป็นตัวแปร. บนซีกเหนือที่ \(r\) เพิ่ม \(p_\theta\ge0\). อัตราใน ingoing chart:
\[
\theta_r=-p_\theta/D,\quad
v_r=\frac{a^2}{D}\left[\sin^2\theta-\frac{Sk^2}{S+D}\right],\quad
\widetilde\phi_r=\frac{a}{D}\left[1-\frac{a^2k^2}{S+D}\right].
\]
ตัวส่วนไม่เป็น singular ที่ \(r_\pm\). \(v,\widetilde\phi\) มีขีดจำกัดที่อนันต์เพราะอนุพันธ์ \(O(r^{-2})\).

ให้ \(x=\arctan(r/a)\), \(q(x)=\cos^2x-2\sin x\cos^3x/a\le\cos^2x\). เขียน \(\sin\theta=k\cos y\) สำหรับ \(0<b<\pi/2\). การแยก Carter ให้
\[
\int_0^{y(r,k)}\frac{d\eta}{\sqrt{1-k^2\cos^2\eta}}
=\int_{x_f}^{x(r)}\frac{d\xi}{\sqrt{1-k^2q(\xi)}} .
\]
\(0\le y\le x-x_f<\pi/2\) เพราะ \(q(\xi)\le\cos^2(\xi-x_f)\). จับคู่ \(\eta,\xi\) ด้วยค่าปริพันธ์สะสมเดียวกัน จึง \(q(\xi)\le\cos^2\xi\le\cos^2\eta\). ตอน differentiate เทียบ \(k\), log-derivative ของ integrand คือ \(kz/(1-k^2z)\) ซึ่งเพิ่มตาม \(z\), และ measure สองฝั่งเท่ากันตามการจับคู่. ดังนั้น partial derivative ขวาไม่เกิน partial derivative ซ้าย (ที่ตรึงปลาย \(y\)); boundary integrand บวกให้ \(y_k\le0\). จาก \(\partial_k(k\cos y)>0\) ได้ \(\partial_b\theta>0\).

บนหน้าตัด \(r\) คงที่ orthogonality ให้ \(v_b=p_\theta\theta_b\). Kerr Killing subblock มี determinant \(-\Delta\sin^2\theta\); จึง \(\sqrt{\det\gamma}=D\sin\theta\,\theta_b\) ในป้าย \((b,\phi_f)\), ไม่ใช่การหา determinant ของค่าพิกัด \(v,r\). ที่ขั้ว \(\theta_b=\cos(\arctan(r/a)-\arctan(r_f/a))>0\) และ \(dA/d\Omega_f=(a^2+rr_f)^2/(a^2+r_f^2)\). ที่ศูนย์สูตร \(\theta_b=\cosh(a\int_{r_f}^r D_{\mathrm{eq}}^{-1}dr)>0\) จากสมการ polar ที่ linearize. ดังนั้นแผ่นไม่ self-intersect: \(r\) เดินทางเดียว, \(\theta\) เรียงป้ายมุม, \(\widetilde\phi=\phi_f+\) ฟังก์ชันของ \(r,b\). ความไม่เกิด caustic มาจาก proof ไม่ใช่จากตรวจ mesh. แปล cut ด้วย Killing time ให้ optical function \(v-V(r,\theta)\) โดย invert มุม; \(V_\theta=p_\theta,\ V_r|_\theta=a^2k^2/(S+D)\). Raychaudhuri ในทิศย้อนให้ expansion บวก เพราะถ้า \(\Theta\le0\) ที่จุดหนึ่งจะไม่กลับมาบวกใน vacuum แต่ Jacobian โตเหมือน \(r^2\) ที่อนันต์. นี่ไม่ให้ขอบเสถียรภาพต่อ perturbation; ที่แกน solid-angle factor normalized by \(D\) เล็กระดับ \(O((a/M)^2)\) สำหรับ \(r_f=.9r_-\) และ \(r/M\) ภายนอกคงที่ โดย **พื้นที่เทียบผิวเริ่มไม่ได้ล้มเป็นศูนย์**.

## 2. สองหน้าของ corner ไม่ใช่ทางผ่านแบบเดียวกัน

บน cut ที่ได้จริง (โดยทั่วไป \(v=V(r,\theta)\) ไม่คงที่) ให้ \(\ell=-\nabla(v-V)\) และ \(n=(\Sigma\Delta/(2D^2))\ell+(\Sigma/D)\nabla r\) เป็นสอง null normals, \(g(\ell,n)=-1,\ n^r=\Delta/(2D)\). ที่ \(r_f<r_-\), future \(n\) มี \(\dot r>0\). Rescale เป็น \(E=1\) บนผิวเริ่ม; พิกัดมุมตามรัศมีเหมือนขาแรก (polar momentum กลับเครื่องหมาย), แต่
\[
v_{\rm out}(r,b)= 2[r_*(r)-r_*(r_f)]-v_{\rm in}(r,b),\qquad r_*'=S/\Delta .
\]
ดังนั้น \(v_{\rm out}\to+\infty\) จากใต้ \(r_-\), \(u_{\rm out}=v_{\rm out}-2r_*\) จำกัด. ที่ \(a=.8\), trace \(v_{\rm in}\) ที่ศูนย์สูตรของ \(r_-,r_+,3\) คือ \(0.0164255602803,\ 0.268762789450,\ 0.350360883949\); ส่วน \(v_{\rm out}\) ขยับ \(2.97016,6.03006,9.09915\) เมื่อระยะถึงรากลดอีกทีละสิบเท่า. ไม่อ้างว่า \(v\) spread นี้เป็น proper-time lead. ในทิศย้อนของ \(n\) เส้นกลับไป **รัศมีเล็กลง**: ต้องทำ outgoing cap จากข้อมูลศูนย์กลางปกติจริง ไม่ใช่แทนหน้าอีกด้านด้วย exterior Kerr หรือจับมันยาวไป \(v=\infty\).

## 3. ทุก tilt ใน collar เดียวกันยังไม่กลม; มีงบ shear จาก endpoints

เพิ่ม \(dr\) ใน tangent vector ของ graph cut บนแผ่น null เท่ากับบวก generator ซึ่งไม่เปลี่ยน induced metric. Schur complement ของ meridian หลังตัดวง azimuth คือ \(D^2\Sigma\theta_b^2/A \le\Sigma\theta_b^2\), \(A=S^2-a^2\Delta\sin^2\theta\), เพราะ \(D^2=A-\Delta p_\theta^2\) และ \(\Delta\ge0\) ใน collar. แม้ graph ขึ้นกับ \(\phi_f\), เดินเส้น horizontal แบบ \(\phi_f'(b)=-\gamma_{b\phi_f}/\gamma_{\phi_f\phi_f}\) จากแต่ละจุดไปแต่ละขั้วใน screen ได้. ใช้ทางผ่านขั้วที่สั้นกว่า จึง \(\mathrm{diam}\le\int_0^\pi \sup_{\rm collar}\sqrt{\Sigma}\,|\theta_b|\,db\). พื้นที่ cut ไม่น้อยกว่าผิวเริ่มจาก \(\Theta>0\).

ให้ \(d_*=\sqrt{r_f^4+a^2r_f^2+2a^2r_f}\), \(\delta=r_--r_f\), \(Z=a\delta/d_*,\ Z_b=a^3\Delta_f\delta/(2d_*^3)\). Polar phase \(s=a\int dr/D\le Z\), \(|\partial_b s|\le Z_b\). จาก \(\theta_{ss}=-\sin\theta\cos\theta\), ได้ \(|\theta-b|\le Z^2/4\), \(|\theta_b|\le\cosh Z+ZZ_b/2\) (ใช้ Jacobi ณ \(s\) คงที่และ chain rule). จึง
\[
\frac{\mathrm{diam}}{R_A}\le(\cosh Z+ZZ_b/2)\,
\frac{\min(2a+\pi r_-,\,\pi\sqrt{r_-^2+a^2/2})+\pi aZ^2/4}
{R_{A,f}} .
\]
ใช้ \(R_{A,f}^2=\int_0^1\sqrt{d_*^2+a^2\Delta_f c^2}\,dc\ge d_*\). สำหรับ \(r_f=.9r_-\), ให้ \(x=r_-^2/a^2\in(0,1)\), \(E=d_*^2/a^4=.9+1.71x+.6561x^2\). \(E-(x+1/2)^2\ge.65,\ E\le3.2661,\ Z\le .1/\sqrt{.9},\ Z_b\le .005/.9^{3/2}\). แทนลง Jensen branch ให้ bound \(<.956\pi\) **ทุกสปิน**; round sphere ที่ normalize พื้นที่เท่ากันมี diameter \(\pi\). นี่เป็น invariant สำหรับทุก smooth graph cut ในแผ่นและ collar ที่ระบุ ไม่รวมแผ่นอื่นหรือตำแหน่งนอกช่วง. ในซับคลาส axisymmetric มีอีก check: \(R_A^2\min K\le2-B_{\max}^2/R_A^2\le2-r_+/r_-\) เมื่อขวาเป็นลบ, จาก \(|db_{\rm orbit}/dl|\le\sqrt{1+k_0^2 b_{\rm orbit}^2}\) เมื่อ \(K\ge-k_0^2\), และ \(A_{\rm cut}\le4\pi S_-\). ไม่ใช้ \(K\) ที่เส้นศูนย์สูตรของ coordinate sphere มาอ้างแทน tilted graph.

อีกตัวคัดสำหรับการประกบ: บนหนึ่ง ray affine stretch \(L\), ให้ \(w=\sqrt{dA/dA_i}\), shape metric \(\hat\gamma=w^{-2}\gamma\), endpoint log-distance \(d_{\rm sh}^2=\mathrm{tr}[\log(\hat\gamma_0^{-1}\hat\gamma_1)^2]\). Raychaudhuri twist-free ภายใต้ NEC ให้ \(w''=-w(|\sigma|^2+8\pi T_{\ell\ell})/2\). Shape path speed \(=2|\sigma|\); weighted Cauchy–Schwarz และ \(w\) อยู่เหนือ chord ให้ necessary bounds
\[
w_1'\le (w_1-w_0)/L\le w_0',\qquad
d_{\rm sh}^2\le 8L(w_0'-w_1')\frac{\log(w_1/w_0)}{w_1-w_0}
\]
(continuous limit ที่ \(w_1=w_0\)). ไม่รวม unknown angular relabelling ไว้เงียบ ๆ: ใช้ generator identification ที่จะประกบจริง และ boost constant ต่อ ray ต้อง rescale \(L,w'\) คู่กัน. Exact Kerr pair ผ่าน; ทดสอบปลอมบีบ affine length ครึ่งหนึ่งแต่คง endpoints, slopes, labels เดิมถูกคัดทิ้งที่หลาย labels ในทุกชุดที่รัน. เป็นเงื่อนไขจำเป็นก่อนเขียน nonlinear solver ไม่ใช่ test ว่าประกบสำเร็จ.

## 4. หมุนด้วย shear ได้ แต่เฉพาะโมเมนตัมรวมยังหลอกได้

ตรวจ vacuum Raychaudhuri จาก Jacobi expansion และ shear ของ screen โดย affine normalization เดียวกัน; ตรวจ Komar แยกด้วย normal connection \(\Omega_A=-n\cdot\nabla_A\ell\) และ axial Killing. \(J=(8\pi)^{-1}\int\Omega_\phi dA=Ma\) ที่ทุก cut. Independent primitive สำหรับ fixed \(r\), \(x=\cos\theta\):
\[
J=\frac{Ma}{4}\int_{-1}^1 (1-x^2)\left[\frac{S(r^2-a^2 x^2)}{\Sigma^2}+\frac{2r^2}{\Sigma}\right]dx
=\frac{Ma}{4}\int_{-1}^1 \left[2+\partial_x\frac{(1-x^2)Sx}{\Sigma}\right]dx .
\]
ดึงกลับบน tilted \(v=V(\theta)\) ได้ integrand เดิมเพราะ \((*d\eta^\flat)_{v\phi}=0\). ที่ exterior \(r=3>|a|\) density เป็นบวกตลอดมุมนอกแกน. แต่ที่ inner coordinate cut \(r<a/\sqrt3\) มี signed polar contribution ติดลบ: เขียน \(y=(r/a)^2\), zero ที่ \(x_0=\sqrt{y(3y+1)/(1-y)}\). เมื่อ \(\lambda=r_f/r_-\) คงที่และ \(j=a/M\to0\), \(x_0\sim r_f/a\sim\lambda j/2\). แทนใน primitive ให้ equatorial belt \(J_+=(Ma/2)[2x_0+(1-x_0^2)Sx_0/\Sigma(x_0)]\to M^2/(2\lambda)\), polar \(J_-=Ma-J_+\to-M^2/(2\lambda)\), **แม้ net \(J\to0\)**. ที่ \(a/M=.05\) ได้ \(J_+\simeq .556334M^2,\ J_-\simeq-.506334M^2\); ไม่ใช่ small signed profile. นี่คือส่วนร่วมของ axial normal connection บน cut เดียว ไม่ใช่โมเมนตัมอิสระของวัตถุสองชิ้นหรือความหนาแน่นพลังงานติดลบ.

สร้าง control หนึ่งแผ่น affine จากผิวกลมแบน \(R(0)=3,R'(0)=-1,Z_A(0)=0\) โดย conformal shape \(\hat\gamma=e^{\rho M_\psi}\) ใน orthonormal spherical frame, \(M_\psi=\left(\begin{smallmatrix}\cos\psi&\sin\psi\\\sin\psi&-\cos\psi\end{smallmatrix}\right)\), \(\psi=2\phi+\omega s\), \(\rho=\epsilon h(\cos\theta)f(s)\). Bumps smooth รองรับ \(|\cos\theta|<.85,\ 0<s<1\). ใช้ [Czimek Eqs. (3.9), (3.11), (3.13)](https://arxiv.org/html/2610.35836v1#S3.SS5) และ [Gourgoulhon](https://doi.org/10.1103/PhysRevD.72.104007). คำนวณ exact trace identities ให้ \(R''=-R(\rho_s^2+\omega^2\sinh^2\rho)/4\), \(C_Y'=-\omega\int R^2\sinh^2\rho\,d\Omega_0\), \(Y=\partial_\phi\). \(C_Y\) เป็น transported charge ระหว่าง nonaxisymmetric cuts, ไม่ใช่ physical Komar ถ้าไม่มี axial Killing. Ramp ที่หมุนกลับเฟสให้ focusing เท่ากันแต่ \(C_Y\) กลับเครื่องหมาย; standing (\(\omega=0\)) ให้ศูนย์แม้ shape ยัง nonaxisymmetric. ที่ \(\epsilon=.145574412569\) ได้ \(C_Y/(8\pi)=.0500000000108\); ODE มีขอบรัศมีบวก \(1.54147014147\) จาก \(R(s)\ge3-s-(3/2)e_{\max}s^2\), ไม่ได้เทียบแค่ค่า area ที่ปลาย.

สำหรับแผ่น outgoing ที่จะปิดโจทย์จริง ให้ normalize generator labels ด้วย area form เป้าหมายและกำหนด terminal expansion บวก; affine NEC บังคับ \(R(s,\theta)\le R_{A,f}\). ในตระกูลเฟส \(\psi=m\phi+\beta(s)\) ที่ \(R,\Omega\) เป็น axisymmetric และ \(|\rho|\le\rho_{\max}\), Eq. (3.13) ให้ \(|\Delta C_Y|/(8\pi)\le (|m|/4) R_{A,f}^2 \sinh^2\rho_{\max}\int |\beta'|ds\). ด้วย \(R_{A,f}^2=O(a^2)\), การให้ net \(Ma\) ต้องใช้ phase variation \(\gtrsim M/a\) หากตรึง deformation, หรือ deformation โตหากตรึง winding. เป็นข้อจำกัดเฉพาะตระกูลนี้ ไม่ใช่ bound สากลของ gravitational shear. Control ที่เริ่ม \(R=3\) ข้างบนไม่ได้ตอบโจทย์พื้นที่ของ inner cap นี้.

**ตัวหักล้างแบบจำลอง matching ค่าเดียว:** ใน caps ที่ \(h=0\), \(\hat\gamma\) กลม, \(R=3-s\), lapse affine; Eq. (3.11) มี RHS ศูนย์ ทำให้ \(Z=0\) ตลอดบน patch เปิดทั้งสอง. ดังนั้น \(d\Omega=0\) ตรงนั้น. บน exterior Kerr cut ที่เลือก \(\Omega_\phi(\theta)\) เป็น analytic, ไม่เป็นศูนย์นอกแกนและเป็นศูนย์ที่ขั้ว; จึงไม่อาจคงที่บนมุมเปิดใด ๆ และ \(d\Omega\) ไม่หายไปบน patch เปิด. Positive boost เพิ่ม exact 1-form, diffeomorphism รักษา property นี้. ไม่ว่าเทียบอย่างไร **control ที่ปรับ total ให้ตรงก็ประกบ normal connection ของ cut เป้าหมายนี้ไม่ได้**. ยังยืนยันไม่ได้สำหรับ cap ที่มี full angular support หรือ initial torsion ต่างออกไป. สำหรับการประกบไปผิวด้านใน ต้องจับ signed polar profile ด้วย ไม่ใช่เลือกอัตราหมุนให้สเกลรวมตรง.

## 5. ด่านถัดไปที่ยังตรงกับเป้าหมาย

**ทดสอบ outgoing cap จากศูนย์กลางปกติถึงผิว \(r_f=.9r_-\)** ด้วยข้อมูลไม่สมมาตรเรียบทั้งทรงกลม. ตรึง generator labels/boost ร่วม, ใช้โหมดสองเฟสที่เข้าถึงบริเวณขั้ว, ตรวจ \(d\Omega\), \(R,R'\), ทั้งสอง null second fundamental forms, corner jets และ endpoint shear budget ก่อนเชื่อว่าทั้งสองหน้ามาจากการเตรียมหนึ่งปลายเดียวกัน. ถ้าผ่านทั้งสองหน้า ค่อยตรวจ past Goursat development ว่าให้ spacelike prep จริง และแยก ambient \(D^+\) ออกจากส่วนต่อที่ยังต้องเลือก. ใน positive-\(r\) Kerr chart เอง \(T=v-r\) ยังเป็น temporal function, และ \(L_z=0\) ไม่สามารถเป็น tangent causal ที่ orthogonal กับ timelike axial Killing ใน CTC pocket. ดังนั้น optical pass ยังไม่เป็นการทดสอบบิตก่อนส่งหรือข้อพิสูจน์ว่าทำไม่ได้ในทุกเรขาคณิต.

[ตัวเลขและ refinements](../../research-mission/incoming-kerr-verification/results.json) · [หลักฐานย้อนตรวจ](../../research-mission/incoming-kerr-verification/VERIFICATION.txt) · [แหล่งปฐมภูมิ](../../research-mission/incoming-kerr-verification/PRIMARY_SOURCES.md) · [Council](../../research-mission/incoming-kerr-verification/COUNCIL.md) · [คลัง PDF](../../PAPER/incoming-kerr/MANIFEST.json)
