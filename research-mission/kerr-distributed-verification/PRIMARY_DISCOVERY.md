# Kerr inner cut — ข้อจำกัดของการกระจายแรงบิดและทางเลือก finite-sphere

**ผลสำหรับ \(M=1,\ a=.05,\ r_f/r_-=.999916986663\):** regular-vertex vacuum cap ที่เข้าสู่ช่วงท้ายซึ่ง conformal metric มีสมมาตรรอบแกนแล้วนานอย่างน้อย \(1.1\times10^{-4}\) ของ affine length **ถูกตัดทิ้ง** แม้อนุญาต shear นอกแนวทแยงให้โยก signed angular momentum ระหว่างละติจูด: เฉพาะแถบศูนย์สูตรในช่วงนั้นต้องใช้ torsion action \(>6.5999\) แต่งบทั้งกรวย \(<6.285279\). ข้อนี้ไม่สมมติ waveform, winding สูง/ต่ำ หรือ thin-pulse limit; ไม่ครอบคลุมช่วงท้ายที่ยังขับแบบ nonaxisymmetric หรือ finite-sphere prep อิสระ

## 1. ข้อห้ามจาก signed profile ระหว่างทาง ไม่ใช่ total \(J\) ที่ปลาย

ใช้ \(s\in[0,1]\) affine ต่อ generator, \(q=R^2c\), \(\det c=1\) ใน terminal area labels \((z,\varphi)\), \(Z=R^2\zeta\), \(h=c_{\varphi\varphi}\), และ \(R_f\) คงที่บน cut ปลาย. ขีดบนหมายถึงเฉลี่ยใน \(\varphi\) บน labels เดิม. ใน vacuum [Czimek (2.16), (3.9), (3.11)](https://arxiv.org/html/2610.35836v1#S3.SS4) ให้
\[
R_{ss}=-eR,\qquad e=\tfrac18\operatorname{tr}[(c^{-1}c_s)^2],\qquad
Z_s=\operatorname{div}_c(R^2c_s/2)+R_s\,dR-R\,dR_s.
\]
จาก \(R(0)=0,\ R_s(1)>0\) ได้ \(R_s>0,\ R\le R_f,\ R_s(s)\le R(s)/s\) และ \(\int_s^1 e\,ds'\le1/s\). เพราะ eigenvalues ของ \(c^{-1}c_s\) คือ \(\pm2\sqrt e\), มี \(|\partial_s\log h|\le2\sqrt e\) แม้ \(c\) ไม่เป็นแนวทแยง. เขียน \(u(s)=\exp[2\sqrt{(1-s)/s}]\); จึง \(h(s,z,\varphi)\le u(s)h_f(z)\). ใช้ \(|\zeta|_c^2\ge\zeta_\varphi^2/h\) และ Cauchy–Schwarz ใน \(\varphi\):
\[
 I(s)=\int_{S_s}|\zeta|_q^2dA
 \ \ge\ 2\pi u(s)^{-1}\int_{-1}^1
 \frac{\overline{Z_\varphi}(s,z)^2}{R_f^4 h_f(z)}\,dz.
\]
นี่คือต้นทุนของ **การคง** signed profile ทุกช่วง ไม่ว่าผลรวมบวก–ลบจะหักกันมากเพียงใด. Cross-focusing และ Gauss–Bonnet ให้ \(\int_0^1 I(s)\,ds=4\pi+\frac12\int_{S_f}\theta_U dA\le4\pi(1-\alpha)\), \(\alpha=-\int_{S_f}\theta_L\theta_UdA/(16\pi)\), จาก \(0<\theta_L\le2,\ \theta_U<0\) ที่ปลาย

**อนุญาต redistribution จริงบนช่วงท้าย:** เมื่อ \(c=dz^2/h+h(d\varphi+b\,dz)^2\) และ \(h,b\) independent of \(\varphi\), คำนวณตรงได้
\[
 (c^{-1}c_s)^z{}_\varphi=h^2 b_s,\qquad
 e=\tfrac14[(\partial_s\log h)^2+h^2 b_s^2],\qquad
 \partial_s\overline{Z_\varphi}=\tfrac12\partial_z(h^2 b_s\,\overline{R^2}).
\]
แม้ \(R\) มี sidebands สูตรสุดท้ายยังอยู่: \(\partial_s(R_s R_\varphi-RR_{s\varphi})=R^2\partial_\varphi e=0\), และที่ \(R(1)=R_f\) ค่าเฉลี่ยของ Wronskian นี้หายไป. ดังนั้นบิดแกนสามารถย้าย signed profile ได้ แต่เปลี่ยน net \(J\) ไม่ได้. ให้ \(B(s)=\int_{-z_b}^{z_b}\overline{Z_\varphi}\,dz\) และ \(Q_b=q_f(\partial_\varphi,\partial_\varphi)|_{z_b}\) (สองขอบเท่ากันใน Kerr). การไหลเข้า/ออกที่ขอบแต่ละด้านไม่เกิน \(Q_b u(s)\sqrt{(1-s)/s}\): ใช้ \(h|b_s|\le2\sqrt e,\ R\le R_f\) แล้ว Cauchy–Schwarz ตาม \(s\). สำหรับ \(d\) ส่วนท้าย, \(\nu=d/(1-d),\ U=\exp(2\sqrt\nu)\), ได้
\[
 \int_{1-d}^1 I(s)\,ds\ \ge\
 \frac{2\pi d}{U}\,
 \frac{\big[|B(1)|-2Q_b U\sqrt\nu\big]_+^2}{D_b},\qquad
 D_b=R_f^4\int_{-z_b}^{z_b} h_f\,dz .
\]

**ค่าจาก Kerr:** ให้ \(x=\cos\vartheta,\ x_b=r_f/a,\ \Sigma=r_f^2+a^2x^2,\ S=r_f^2+a^2,\ \mathcal A=S^2-a^2\Delta(1-x^2)\). \(dz=\sqrt{\mathcal A}\,dx/R_f^2\), \(Q_f(x)=\mathcal A(1-x^2)/\Sigma\), และ Kerr axial torsion ให้ \(B(1)=2Ma[2x_b+Sx_b(1-x_b^2)/\Sigma(x_b)]\) เมื่อเลือก orientation ให้เป็นบวก. Exact gradient จาก boost ไม่เปลี่ยนค่านี้. ได้ \(B(1)=2.00391708545,\ Q_b=1.99891457914,\ D_b=\int_{-x_b}^{x_b} Q_f\sqrt{\mathcal A}\,dx=.000393107164064\). ขอบ \(Q_b\le S^2/(2r_f^2)<2.001,\ D_b\le\pi S^3/(2ar_f)<.000394\) ใช้ \(\mathcal A\le S^2\). ที่ \(d=.00011\), ใช้ \(B(1)>2.003\) และขอบเหล่านี้ให้ \(6.59990597718\); quadrature โดยตรงให้ \(6.62138878810\). งบ \(4\pi(1-\alpha)=6.28450409\) จาก quadrature. ใช้ \(\alpha\ge\frac{\Delta}{16S^3}\int_0^1 \mathcal A_r^2/\Sigma\,dx\) จาก \(\mathcal A\le S^2\) และปริพันธ์ \(\arctan\) ให้ขอบงบ \(<6.285279\) โดยไม่พึ่ง quadrature. เช็ก matrix identities ด้วย rational test points และคำนวณ quadrature ด้วย composite Simpson 16,384 ช่วง; ขอบตัดใช้ค่าปัดออกด้านอนุรักษ์ ไม่ขึ้นกับ quadrature \(D_b\).

กรณีไม่โยกเลย (\(b_s=0\)) และ \(h=h_f\) หลังลง signed profile ครบแล้ว ต้นทุนต่อหน่วย affine fraction อย่างน้อย \(\int_{S_f}\zeta_{\varphi,f}^2/q_{\varphi\varphi,f}\,dA=148208.179117\); พักค้างได้ไม่เกิน \(4.2403221\times10^{-5}\). ตาม half-shoulder family ที่ \(\alpha\to1/2,\ j=a/M\to0\), มี \(B(1)\sim2M^2,\ Q_b\sim2M^2,\ D_b\sim\pi M^4 j^3\). ใส่ \(d=Cj^3\) ในขอบให้ต้นทุน \(\sim8C\); จึงต้อง \(\limsup d/j^3\le\pi/4\) สำหรับ axisymmetric tail ตามสมมติฐานข้างต้น. นี่คือ normalized affine fraction ไม่ใช่ proper time หรือ Boyer–Lindquist radial width; exact Kerr collar ที่ recut แบบไม่สมมาตรต้องตรวจแยก

## 2. แหล่งทดลองเทียบ: อะไรถ่ายโอนจากงาน gluing ได้จริง

- [Czimek, arXiv:2610.35836v1, §§5–7](https://arxiv.org/html/2610.35836v1#S6) คำนวณ signed axial transfer จาก closed rotating shear pulses แบบไม่เชิงเส้นได้จริง: weighted symmetric memory หักกันด้วยคู่เลื่อนเฟส \(\pi\) และ \(R^2\) affine ในตัวแปรควบคุม \(v\); skew memory ไม่หายและผ่านตัวดำเนินการ \(L_\sigma\) ไปยัง axial profile. เขากู้ lapse จาก Raychaudhuri; \(v\) ไม่จำเป็นต้อง affine แบบ \(s\) ข้างต้น. Theorems A/B เริ่มจาก *exterior* Kerr sphere ใช้ปลาย extremal ที่พื้นที่ใหญ่พอ และใช้ nonexpanding neck กับการประกบ transverse data. ใน [§13.4](https://arxiv.org/html/2610.35836v1#S13.SS4) ตัวอย่าง one-ended สร้าง interior strip จากข้อมูลเดิมจริง ไม่ได้ติด Kerr interior ล่วงหน้า. กลไก damping ของ neck นี้ไม่ใช่การดับ mismatch ของ future inner Kerr ใน Killing parameter ที่ \(\kappa_-<0\).
- [Czimek–Rodnianski, Theorem 2.9 และ §5.1](https://arxiv.org/html/2210.09663#S5.SS1) ใช้ fast oscillations ใน null-generator coordinate กับ **ชุด spherical harmonics คงที่** ใน near-Minkowski norms; ควบคุม 10 charges ภายใต้ energy increment และ spin size เฉพาะ. [Luk–Rodnianski](https://arxiv.org/abs/2009.08968) ได้ local high-frequency vacuum limits แบบ null dust ด้วย uniform higher angular regularity. ทั้งสองไม่ให้ convergence/endpoint control ของ fast **angular** winding ที่สร้าง torsion action ชั้นนำในโจทย์นี้.
- สำหรับ finite-width WKB ของรอบนี้ หาก leading oscillatory torsion เป็นครึ่งหนึ่งของ \(B_\psi\) ที่หดด้วย phase covector \(k=\epsilon\,d_{S_s}\psi\), ให้ \(T=\langle\operatorname{tr}(B_\psi^2)\rangle\), \(I_{\rm osc}=|k|_c^2T/8\), \(e_{\rm fast}=\Omega^2T/8\), \(\Omega=-\epsilon\psi_s\), และ \(|g_\varphi|=|\Omega k_\varphi|T/4\). จาก \(k_\varphi^2\le h|k|_c^2\) ได้ \(g_\varphi^2\le4h e_{\rm fast}I_{\rm osc}\). เทอม \(R^2g_\varphi\) ใน averaged transport สร้าง net spin, ขณะที่ \(\frac12\partial_z(R^2h^2b_s)\) ย้ายมัน. จึงต้องคิดทั้ง **ต้นทุนผลิต** \(I_{\rm osc}\) และ **ต้นทุนคง profile** \(I_{\rm mean}\) ข้างต้น ไม่ใช้ค่า torsion ที่ปลายหรือ phase cancellation แทน action. อสมการนี้เป็นพีชคณิตของ leading WKB model ไม่ใช่ทฤษฎีบท limit ของ Einstein สำหรับ fast angular data ทั่วไป; ข้อห้ามใน §1 ไม่ต้องใช้ WKB

## 3. Finite-sphere / spacelike เป็นคนละโจทย์

- ข้อมูลเริ่มบน finite sphere \(S_i\) เป็นคนละ boundary term: สำหรับ affine length 1, vacuum ให้ \(I_{\rm total}=4\pi+\frac12(\Theta_f-\Theta_i)\), \(\Theta=\int_S\theta_U\,dA\). เลือก \(\Theta_i\) เป็นค่าลบมากด้วยมือแล้วอ้างว่าจัดเตรียมได้ไม่ได้; cut ที่ตัดออกจาก regular vertex เดิมยังนับต้นทุนส่วนที่ตัดทิ้ง. NEC และ \(\theta_L(1)>0\) บังคับ \(R_s>0\) ตลอด จึงเริ่มจาก cut ที่ trapped หรือมีพื้นที่ใหญ่กว่าปลายไม่ได้บน future outgoing sheet เดียวแบบไม่เกิด caustic. การลองแผ่น **ingoing** เป็นคนละทิศ ต้องตรวจ constraints/corner และ past development ใหม่ ไม่ย้อนเวลาในสมการที่เลือกศูนย์กำเนิดตามใจ.
- [Kehle–Unger, Thm B §3.3 และ Cor. 1](https://arxiv.org/html/2304.08455#S3.SS3) เป็น positive control ที่ใกล้ที่สุด: Minkowski sphere → Kerr coordinate sphere ที่ *ตรึง* \(M,R>0\) และ \(|a|/M\le a_0(M,R)\); threshold ไม่ explicit และพิสูจน์ด้วย convergence ไป Schwarzschild ที่ตรึง \(R\), ไม่ uniform บน \(R\sim a^2/(2M)\). ที่นี่ \(a/r_f\approx40\) และพื้นที่ไม่ใกล้ทรงกลมที่มีรัศมีพิกัด \(r_f\). ตัวอย่าง one-ended collapse รับรอง exact **outer** horizon/exterior สำหรับ very small spin; exact interior slab ที่ระบุใน Cor. 2 เป็น Schwarzschild.
- [Mao–Oh–Tao, Thm 1.10/Rem. 1.11](https://arxiv.org/html/2308.13031#S1.SS4) ให้ vacuum \(\mathbb R^3\) ที่มี flat core และ exact prescribed Kerr **end far out** เมื่อ \(\Delta E>|\Delta P|\). นี่เป็น comparator การเตรียมหนึ่งปลาย ไม่ใช่ fill-in ถึง inner annulus. สำหรับ fill-in compact จริง ให้ \(P=K-(\operatorname{tr}_\gamma K)\gamma\), \(D_iP^{ij}=8\pi j^j\) ตาม convention ที่เลือก. ถ้า Kerr cut ครอบ compact regular region \(\mathcal B\) ไม่มี inner boundary, axial field \(Y\) ที่ extend เข้าไปให้
  \[
  8\pi J=\int_{\mathcal B}\big[\tfrac12 P^{ij}(\mathcal L_Y\gamma)_{ij}+8\pi j(Y)\big]\,dV_\gamma .
  \]
  Vacuum + global spatial axial Killing จึงให้ \(J=0\) แม้จะเลือก \(K\) ต่างไป; ต้องมี nonaxisymmetric geometry หรือ matter angular momentum (ภายใต้ DEC มี \(|J|\le(\sup_{\mathcal B}|Y|)\int_{\mathcal B}\rho\,dV\) กรณี axial Killing). เป็น necessary constraint ไม่ใช่สูตรหา fill-in. Small annular gluing หรือ local no-KID theorem ไม่รับประกันการเติม ball เข้า exact Kerr ที่มี Killing data; ต้องแสดง charge balance และ constraint solve จริง. และ [Jaramillo–Reiris–Dain](https://arxiv.org/abs/1106.3743) ไม่ให้ใช้ inner horizon เป็น stably outermost MOTS ภายใต้ DEC: \(A_-/(8\pi|J|)=r_-/|a|\simeq.0250<1\); cut ปลายปัจจุบันไม่ใช่ MOTS จึงไม่ถูกหักล้างโดย theorem นี้โดยตรง.

**เกณฑ์ทำต่อ:** ถ้าจะเปลี่ยนตระกูลเพื่อหลบข้อห้าม ให้คำนวณ signed belt flux/action บนทั้งแผ่นก่อนยิง transverse jets; หรือให้ finite sphere ได้มาจาก \((\gamma,K)\) ที่แก้ constraints จริงและแสดงโดเมนจาก spacelike slice หนึ่งปลาย. [Dafermos–Luk](https://annals.math.princeton.edu/2025/202-2/p01) ให้ \(C^0\) continuation ข้ามชิ้นหนึ่งของ Cauchy horizon ภายใต้ข้อมูล interior ที่เหมาะสม ไม่ให้ตัวเลือก continuation เชิงควบคุมหรือ exact inner Kerr fill. ไม่ว่าจะประกบสำเร็จหรือไม่ เส้นย้อนจาก choice ไป earlier read ของผู้สังเกตคนเดิมจะปิด causal loop กับ worldline และไม่อยู่ใน globally hyperbolic development; นอกโดเมนนั้นยังต้องพิสูจน์กฎ continuation เดียวที่ตั้งไว้ก่อนทั้งสองบิต และ unconditional readout ที่ต่างกัน. การเลือก analytic Kerr extension เองไม่ใช่การเตรียมภายนอกหรือผลทดลองส่งบิต.
