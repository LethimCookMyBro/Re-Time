# Kerr half-shoulder: สมการ affine และด่านปิดสำหรับ helical controls

**ผลรอบนี้:** ตรวจ convention ของ null constraints จากต้นฉบับสองสาย และได้ข้อจำกัดใหม่แบบมีขอบเขต: cap สุญญากาศจาก regular vertex ไปยัง cut \(a/M=.05,\ r_f/r_-=.999916986663\) ที่ใช้พื้นที่แบบ axisymmetric และชุด closed helical pulses ตามนิยามใน §3 ต้องมีอย่างน้อยหนึ่ง winding \(|m|\ge107\). ข้อนี้ตัดการค้นด้วย pulse ตระกูลนี้ที่ \(|m|\le106\), ไม่ตัดคอนโทรลทั่วไป ไม่ยืนยัน cap และไม่ยืนยันการส่งบิตย้อนอดีต.

## 1. สมการที่ควรใช้ใน shooting

ให้ \(L=\partial_s\) เป็น future-outgoing affine generator, \(g(L,U)=-2\), และขน labels \(x^A\) ด้วย \(Lx^A=0\). ใช้ \(q=R^2c\) มี \(d\mu_c=d\mu_0\) คงที่, \(R>0\) หลังจุดยอด, \(\chi_L=\tfrac12 q_s\), \(\theta_L=2R_s/R\), \(\hat\chi_L=R^2c_s/2\), และ physical torsion \(\zeta_A=g(\nabla_A L,U)/2\). ใน [Czimek, Lemma 2.4 และ Proposition 2.6](https://arxiv.org/html/2610.35836v1#S2.SS5) ตัวแปรของเราคือ \(\zeta=\tau=-\underline\eta\), ไม่ใช่ \(+\underline\eta\). บน cut เดิม positive boost \((L,U)\mapsto(bL,b^{-1}U)\) ให้ \(\zeta\mapsto\zeta-d\log b\) และ \((\theta_L,\theta_U)\mapsto(b\theta_L,b^{-1}\theta_U)\). ถ้าขยับไปคนละ cut ต้องคำนวณ normal ของ cut ใหม่ด้วย ไม่ใช่ใช้กฎ boost อย่างเดียว.

นิยาม \(e=\tfrac18\operatorname{tr}[(c^{-1}c_s)^2]\), \(Z=R^2\zeta\), และ \(W=R^2\theta_U\), ที่ \(\theta_U=\operatorname{tr}_q\chi_U\). สำหรับ vacuum, \(\Lambda=0\):

\[
\begin{aligned}
R_{ss}&=-eR,\\
Z_s&=\operatorname{div}_c(\tfrac12 R^2 c_s)-R\,dR_s+R_s\,dR,\\
W_s&=2[-\operatorname{div}_c(Z/R^2)+|Z/R^2|_c^2-K_c+\Delta_c\log R].
\end{aligned}
\]

ที่นี่ \(\Delta_c=\operatorname{div}_c\nabla_c\). สมการมาจาก Eqs. (2.13)–(2.16), (3.9), (3.11)–(3.12) ของ [Czimek §§2.7, 3.3–3.4](https://arxiv.org/html/2610.35836v1#S2.SS7): ใช้ \(\kappa=2\omega=0\), \(R^2\operatorname{div}_q\xi=\operatorname{div}_c\xi\) สำหรับ one-form หรือ tracefree symmetric 2-tensor ในสองมิติ, และ \(R^2K_q=K_c-\Delta_c\log R\). ตัวตรวจข้าม: [Chruściel–Paetz, *The mass of light-cones*, Eqs. (27)–(29), (36), (40)](https://arxiv.org/pdf/1401.3789v2#page=4) ใช้ \(\xi_{\rm CP}=2\zeta\), \(\zeta_{\rm CP}=\theta_U\), \(\tau_{\rm CP}=\theta_L\) ใน adapted normal gauge; \(\check R=2K_q\). บทความนั้นพิสูจน์ผลที่ null infinity; ที่นี่ใช้สมการระหว่าง cut จำกัด.

**Exact control:** ใช้ flat tip collar ที่ \(q=s^2b(x)^2c_0\), โดย \(c_0\) เป็น round metric ใน generator labels ที่เลือกและ affine radius ตาม ray คือ \(sb(x)\). เขียน \(q_f=b^2c_0\) ด้วย uniformization และ fixed pullback. จะได้ \(Z=0\), \(W=-2s(K_{c_0}-\Delta_{c_0}\log b)\), \(\theta_L=2/s\) และ \(\theta_U=-2K_{q_f}/s\). นี่คือ analytic sign/normalization test ไม่ใช่ Kerr fit: ทั้ง torsion และ polar sign ของ \(\theta_U\) ไม่ตรง. ใช้ flat collar จริงหรือ regular-vertex germ; เพียงกำหนด \(Z(0)=W(0)=0\) ไม่รับรอง smooth tip สำหรับ conformal path ทั่วไป.

## 2. ทำไมเพิ่ม modes รอบ seed ศูนย์ไม่แก้ axial row

ตรึง early data แล้ว perturb \(c=c_0+\varepsilon h+O(\varepsilon^2)\) ด้วย \(h\) tracefree และมี support หลัง early collar. เพราะ \(e=O(\varepsilon^2)\), จึงได้ \(\delta R=\delta R_s=0\) และ
\[\delta Z_f=\operatorname{div}_{c_0}\!\left(\tfrac12\int_0^1 R_0^2h_s\,ds\right).\]
เมื่อ pair กับ conformal Killing field \(Y\) ของ \(c_0\), integration by parts ให้ศูนย์ เพราะ \(\mathcal L_Y c_0\) เป็น pure trace. นี่รวม axial Killing ของ \(q_f=b^2c_0\) หลังดึงเข้ามาใน labels เดิม. ดังนั้นแม้เพิ่ม angular resolution, linearized axial charge row ยังคงศูนย์; boost บน cut ก็เพิ่มเพียง exact form ซึ่งไม่เปลี่ยน axial charge. ใช้ finite nonaxisymmetric seed แล้วหา linearized endpoint map รอบ seed นั้น แทนการคาดหวังว่า Jacobian รอบ flat path จะสร้าง \(J=Ma\). อัตลักษณ์นี้เป็นผลอนุมานของรอบนี้จาก torsion equation; เทียบกับ nonlinear flux ใน [Czimek Eq. (3.13)](https://arxiv.org/html/2610.35836v1#S3.SS5).

## 3. ด่านใหม่: closed helical pulses ที่ winding ต่ำ

**ขอบเขต:** smooth caustic-free, regular vertex \(s=0\), terminal cut \(s=1\) ตามข้อ 1; \(R(s,x)\) เป็น axisymmetric เทียบกับ transported \(Y=\partial_\varphi\) และ \(d\mu_0\) invariant. ยอมให้มี axisymmetric connectors และ closed pulses บนช่วงไม่ทับกัน โดยแต่ละ pulse ใช้ fixed axisymmetric conformal base \(c_B\) และใน axial orthonormal frame ให้ \(c=c_B\exp[\rho(s,x)S(m_j\varphi+\psi(s,x))]\). \(S(\xi)\) เป็น tracefree symmetric reflection matrix แบบ [Czimek Lemma 3.3](https://arxiv.org/html/2610.35836v1#S3.SS2), \(\rho=0\) ที่สองขอบ pulse และ tensor ต้องเรียบจริงที่ขั้ว. เปลี่ยน base ระหว่าง pulse ได้ผ่าน connector; ไม่สมมติว่าพลังงานหรือเฟสแยกตัวแปรใน \(s,x\). กรณีซ้อนทับหลาย winding หรือพื้นที่ขึ้นกับ \(\varphi\) ไม่อยู่ในข้อสรุปนี้.

1. จาก \(R''=-eR\), \(R(0)=0\) และ \(\theta_L(1)>0\), ได้ \(sR_f\le R(s)\le R_f\). ดังนั้น
   \[
   R_f-R'_f=\int_0^1 s eR\,ds,\qquad\int_0^1s^2e\,ds\le1-\theta_L(1)/2\le1.
   \]
   Eigenvalues ของ \(c^{-1}c_s\) คือ \(\pm2\sqrt e\), จึงมี \(\|Y\|_{L^2(q_s)}\le e^{\sqrt h}\|Y\|_{L^2(q_f)}\) สำหรับ \(s\in[1-d,1]\), \(h=d/(1-d)\): integrate \(|\partial_s\log c(Y,Y)|\le2\sqrt e\) ด้วย Cauchy–Schwarz และใช้ \(R(s)\le R_f\) ทั้งที่ norm และ measure.
2. อินทิเกรต \(W_s\) บนทรงกลมและใช้ Gauss–Bonnet: \(\int_0^1\|\Pi_{\rm coex}\zeta\|_{L^2(q_s)}^2ds\le4\pi+\frac12\int_{S_f}\theta_U\,dA\le 4\pi(1-\alpha)=B_0\), ที่ \(\alpha=-\frac1{16\pi}\int_{S_f}\theta_L\theta_U\,dA\). ขั้นหลังใช้ \(0<\theta_L(1)\le2\) และ \(\theta_U(1)<0\). นิยาม \(C_Y(s)=\int\zeta(Y)dA\). เพราะ \(Y\) divergence-free สำหรับ \(q_s\), exact part ไม่มีผล; มี \(s_0\in[1-d,1]\) ที่ \(|C_Y(s_0)|\le\sqrt{B_0/d}\,e^{\sqrt h}\|Y\|_{L^2(q_f)}\).
3. Connectors ให้ \(C'_Y=0\). บน pulse, [Czimek Eqs. (3.6), (3.7), (3.13)](https://arxiv.org/html/2610.35836v1#S3.SS5) ใน affine gauge ให้ \(e=(\rho_s^2+\sinh^2\rho\,\psi_s^2)/4\) และ \(C'_Y=-\frac{m_j}2\int R^2\sinh^2\rho\,\psi_s\,d\mu_0\); area gradient term หายเพราะ \(Y(R)=0\). เพราะ pulse ปิด, \(|\rho(s)|\le2\sqrt{(1-s)/s}\) จากข้อ 1 โดย integrate ไปยังขอบปลายของ pulse. อีกด้าน \(|\sinh\rho\,\psi_s|\le2\sqrt e\). ใช้ \(|\sinh\rho|\le |\rho|\cosh(2\sqrt h)\), แล้ว Cauchy–Schwarz กับ \(\int_{1-d}^1(1-s)s^{-3}ds=h^2/2\), ให้
   \[
   |C_Y(1)-C_Y(s_0)|\le \sqrt2\,m_{\max} A_f h\cosh(2\sqrt h).
   \]

**ประเมินด้วยขอบจาก target geometry ไม่ต้อง fit pulse:** จาก Kerr metric ใน [Czimek Eq. (4.1)](https://arxiv.org/html/2610.35836v1#S4.SS1) เขียน \(S=r_f^2+a^2\), \(\Sigma=r_f^2+a^2x^2\), \(A=S^2-a^2\Delta(1-x^2)\), \(\Delta=r_f^2-2Mr_f+a^2\), \(x=\cos\vartheta\). ตาม [Kerr cut convention และ cross-focusing budget เดิม](../../chronos/chronos_next_drive/KERR_SHOULDER.md) มี \(dA=\sqrt A\,dx\,d\varphi\), \(q_f(Y,Y)=A(1-x^2)/\Sigma\) และ \(\theta_L\theta_U=-\Delta A_r^2/(4\Sigma A^2)\). ใช้ \(A\le S^2\) ให้
\[
 A_f\le4\pi S,\qquad \|Y\|_{L^2(q_f)}^2\le4\pi S^3\frac{\arctan(a/r_f)}{ar_f},\qquad
 \alpha\ge\frac{\Delta}{16S^3}\int_0^1\frac{A_r^2}{\Sigma}\,dx.
\]
อินทิกรัลหลังใช้ \(A_r=B_1-B_2x^2\), \(B_1=4r_f S+2a^2(M-r_f)\), \(B_2=2a^2(M-r_f)\). ใช้ \(I_0=\arctan(a/r_f)/(ar_f)\), \(I_{2k}=(1/(2k-1)-r_f^2 I_{2k-2})/a^2\) สำหรับ \(k=1,2\), แล้วรวม \(B_1^2 I_0-2B_1 B_2 I_2+B_2^2 I_4\). ที่ \(d=.055\), ขอบปัดออกด้านนอกให้ \(B_0<6.285279\), \(A_f<.031435583M^2\), \(\|Y\|_{L^2(q_f)}<.069733193M^2\), และ
\[
 |C_Y(1)|/M^2 < .948842 + .002894493\,m_{\max}.
\]
ปลาย Kerr ต้องมี \(|C_Y(1)|=8\pi M|a|=1.2566370614M^2\): โดยตรงจาก \(\zeta_\varphi=\pm Ma\,P_x/\sqrt A\), \(P=2x+(1-x^2)Sx/\Sigma\) และ \(P(\pm1)=\pm2\); exact boost term ตกจากอินทิกรัล. ที่ \(m_{\max}=106\) ขอบขวาเป็น \(1.255658258\). ผิดเงื่อนไขแม้ยังไม่บังคับ pointwise torsion, weighted curvature test, หรือ transverse data. \(m=107\) เป็นขอบต่ำจำเป็น ไม่ใช่ winding ที่รู้ว่าเพียงพอ และ winding เชิงมุมนี้ไม่ใช่ความถี่ตาม generator.

## 4. แหล่งสร้างจริงและขอบเขตที่ถ่ายโอนได้

- **Kehle–Unger, Theorem B:** [§3.3](https://arxiv.org/pdf/2304.08455#page=21) ให้ Minkowski sphere → Kerr coordinate sphere ที่ **ทุก fixed** \(R>0\) แต่ต้อง \(|a|/M\le a_0(M,R)\) ที่ไม่ได้ระบุค่าตัวเลข. ใช้ near-Schwarzschild ที่รัศมีคงที่ ([Lemma 2.2](https://arxiv.org/pdf/2304.08455#page=13)); ไม่ได้ให้ uniform threshold เมื่อ \(R\sim a^2/(2M)\). ที่ cut นี้ \(a/r_f\simeq40\), พื้นที่มากกว่าทรงกลม Schwarzschild รัศมีพิกัดเดียวกันประมาณ \(1.6\times10^3\) เท่า; ความเล็กของ \(a/M\) จึงไม่ตรวจ hypothesis นั้น. [Corollary 1](https://arxiv.org/pdf/2304.08455#page=22) ที่สร้าง one-ended collapse รับรอง Kerr ที่ event horizon และ exterior ไม่ใช่ inner shoulder นี้.
- **Czimek, Theorems A/B:** [§1.3](https://arxiv.org/html/2610.35836v1#S1.SS3) เป็น constructive vacuum analogue แบบไม่ perturbative: จาก exterior BL sphere ไป **future event horizon ของ extremal Kerr** มวลปลายใหญ่พอ, full sphere data และ local \(C^2\) pasting; งานยังให้ one-ended collapse ในโจทย์นั้น. [§6.1](https://arxiv.org/html/2610.35836v1#S6.SS1) วาง cancellation บนหน้าตัดที่ \(R^2\) เป็น affine **ในตัวแปร \(v\)** แล้วแก้ lapse, โดยทั่วไป \(2\omega\ne0\). การนำ pulse ชุดเดิมมาใส่ \(s\) ที่ affine โดยไม่แปลง cuts ไม่รักษา exact cancellations. [Theorems 9.15/9.17](https://arxiv.org/html/2610.35836v1#S9.SS10) กลับออปเปอเรเตอร์ transversal ที่ limiting extremal corner ได้ทุกความถี่เชิงมุม; ไม่ได้ให้ inverse รอบ subextremal inner cut ที่มี \(\chi_L\ne0\). [§8](https://arxiv.org/html/2610.35836v1#S8) เป็น neck ที่มีเรขาคณิตควบคุมเฉพาะ ไม่ใช่การอ้างว่าตรึง future inner Kerr Killing neck แล้ว error ดับไปข้างหน้า.
- **Czimek–Rodnianski, Theorem 2.9/2.10:** [§2.4, §§5–6](https://arxiv.org/pdf/2210.09663#page=24) ควบคุมสิบ charges ไม่เชิงเส้นเมื่อ seed และ terminal data ใกล้ Minkowski และมี \(\Delta E=C_1\varepsilon>0\), \(|\Delta L|\le C_2\varepsilon^2\), \(\Delta E>C_3(|\Delta P|+|\Delta G|)\) ตาม theorem. High-frequency seed ตาม generator ไม่ได้ให้ arbitrary angular winding control หรือยกเลิก Raychaudhuri. งานเองประมาณ shear ระดับ \(\varepsilon^{1/2}\) และบาง curvature ระดับ \(\varepsilon^{-1/2}\) บน bridge; ควรวัด norms ของ curvature จริง ไม่อนุมานจาก endpoint charges.

## 5. สิ่งที่จะตัดสินรอบถัดไป

ใช้ determinant-preserving smooth nonaxisymmetric tensor path แล้วแก้ \((R,R_s,Z,W)\) ไปหน้าและย้อนจาก exact Kerr collar สั้นโดยใช้ labels และ affine normalization ร่วมกัน. ใช้ flat control ตรวจ sign, เพิ่ม resolution เชิงมุมและเชิง affine แยกกัน, และปฏิเสธ candidate ถ้าพบ \(R\le0\), optical budget ต่อ ray ไม่ผ่าน, weighted \(Q_{\rm avg}[x^2]\) ต่ำกว่าขอบ terminal, หรือ residual \(q,\chi_L,\zeta,\theta_U\) ไม่ลดพร้อมกัน. ถ้าใช้ helical class ใน §3 ให้ปฏิเสธ \(|m|\le106\) ก่อนยิง; ทางที่ยังไม่ถูกตัดคือ nonzero seed ที่มี azimuthally varying area หรือ closed pulses ที่ winding สูงกว่าและใช้ spectral resolution พอจริง. ติดตาม angular derivative loss (torsion 1, incoming form 2, incoming curvature 4; [Czimek Remark 2.7](https://arxiv.org/html/2610.35836v1#S2.SS7)) ก่อนอัปเกรดไปแก้ transversal Bianchi และ exact overlap jets.

แม้ผ่าน first-level shooting, [Luk, characteristic local existence](https://doi.org/10.1093/imrn/rnr201) ต้องมีสองแผ่นตัดกันพร้อม constraints/corner compatibility และให้เพียง local development. งาน one-ended global construction และการเลือก continuation ที่กำหนดไว้ก่อนทั้งสองแขนงยังแยกกัน. ภายใน maximal globally hyperbolic development ([Choquet-Bruhat–Geroch](https://projecteuclid.org/euclid.cmp/1103841822)) เส้นส่งที่ชี้อนาคตจาก choice กลับไป earlier read ของสถานีเดียวกันจะปิดเป็น causal loop กับช่วงเวลาบนสถานี จึงไม่เกิดภายใน development นั้น. การเลือก continuation ต่างกันเพื่อสร้างบันทึกสองค่าไม่ใช่ later-controlled change; ต้องกำหนดกฎและข้อมูลที่ไม่ขึ้นกับบิตล่วงหน้าและวัด readout แบบไม่ postselect.
