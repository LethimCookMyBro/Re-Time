# Kerr half-shoulder: ความยาวช่วงประกบและต้นทุนของกรวยแสง

**ผล:** ที่ \(a/M=.05,\ r_f=.999916986663\,r_-\) มี \(m_H(S_f)=.012506361647M\). แต่ถ้า exact Kerr overlap ย้อนตามกรวยแสงขาออก **แผ่นเดียวกัน** จนครอบคลุมทั้งหน้าตัดจริง \(r_b=.999833r_-\), จะได้ \(m_H(S_b)=-.000146665409M\) และ inward expansion ติดลบทุกมุม. จึงต่อจาก regular vertex เรียบและไม่มี caustic ภายใต้ vacuum/DEC (\(\Lambda=0\)) ไม่ได้. ยังไม่ตัด overlap ที่สั้นกว่านี้หรือการเตรียมที่ไม่ใช้ยอดกรวยเดียว.

## 1. คำนวณหน้าตัดจริง ไม่ใช้ทรงกลม BL ข้างเคียงแทน

ใช้ \(M=1,\ S=r^2+a^2,\ \Sigma=r^2+a^2\cos^2\vartheta,\ \Delta=(r-r_+)(r-r_-),\ A=S^2-a^2\Delta\sin^2\vartheta\). ผิวตั้งต้น \((v_f,r_f)\) คงที่ตรงกับ \((t_f,r_f)\) คงที่หลังเลื่อน azimuth ด้วยค่าคงที่. แผ่น outgoing \(t-t_f=H(r,\vartheta)\) มี \(H(r_f,\vartheta)=0,\ h=H_\vartheta,\ D=A-\Delta h^2\). Eikonal และ polar characteristics ให้
\[
 H_r=\sqrt D/\Delta,\quad d\vartheta/dr=h/\sqrt D,\quad dh/dr=-a^2\sin\vartheta\cos\vartheta/\sqrt D.
\]
อนุรักษ์ \(h^2+a^2\sin^2\vartheta=a^2\sin^2 b\) ตาม ray \(b=\vartheta_f\), จึง \(D=A_0+a^2\Delta\cos^2 b\), \(A_0=r^4+a^2r(r+2)\). ใช้ polar integrator ร่วมจาก [incoming Kerr derivation](INCOMING_KERR_CORNER.md) โดยกลับเครื่องหมาย polar momentum และ integrate ไป \(r<r_f\). ไม่ใช้ twisting principal congruence.

บน \(r=\mathrm{const}\) ของแผ่นนี้ tangent คือ \(\partial_\vartheta+h\partial_t,\partial_\phi\); \(dA=\sqrt D\sin\vartheta\,d\vartheta d\phi\). Trace ของ outward unit radial normal มาจาก \(\partial_r\log \sqrt D\) ที่ยึด \(h\) คงที่. Trace ของ future timelike unit normal ใน \(r\)-slice มาจาก divergence ใน Lorentzian 3-metric (volume factor \(\sqrt{\Sigma\Delta}\sin\vartheta\)). คู่ \(g(L,U)=-2\) จึงให้
\[
\theta_{L,U}=\sqrt{\Delta/\Sigma}(E\pm P),\qquad
E=\frac1{\sin\vartheta}\partial_\vartheta\frac{h\sin\vartheta}{\sqrt D},
\qquad P=\frac{A_r-\Delta_r h^2}{2D}.
\]
การ normalize affine parameter แยกตาม ray เพื่อให้ถึง cut นี้พร้อมกันไม่เปลี่ยน \(m_H\) หรือเครื่องหมายของ \(\theta_U\) ที่ปลาย.

**ขอบวิเคราะห์:** polar phase \(|y|\le Y=a(r_f-r)/\sqrt{A_0(r)}\), \(|y_b|\le Y_b=a^3(r_f-r)\Delta(r)/(2A_0(r)^{3/2})\). ใน \(y\), \(\vartheta_{yy}=-\sin\vartheta\cos\vartheta\). Jacobi ที่ \(y\) คงที่ถูกขอบด้วย \(\cosh Y\), และ chain rule ให้ \(\vartheta_b\ge2-\cosh Y-YY_b/2>0\) ที่ \(r\) คงที่. บนซีกเหนือ \(\vartheta\ge b(1-Y^2/2)\), จึง \(|h\cot\vartheta|\le aY/(1-Y^2/2)\) โดยใช้ \(|h|\le aY\sin b\); อีกขอบคือ \(|h|\le aY/2,\ |h_\vartheta|\le a(\sinh Y+Y_b/2)/\min\vartheta_b\). สมมาตรให้ซีกใต้และ polar limits. ที่ \(r_b=.999833r_-\) ได้ \(|E|<8.396\cdot10^{-5}/M\) ขณะที่ \(P\ge2r/S>.99983/M\). เพราะ \(D\le S^2,\Delta_r<0\), \(x=\cos\vartheta\) และ \(A_r=4rS+2a^2(1-r)(1-x^2)\),
\[
 \alpha=-\frac1{16\pi}\int\theta_L\theta_U\,dA\ \ge\
 \frac{\Delta}{32S^3}\int_{-1}^1 A_r^2/\Sigma\,dx
 -\frac{\Delta S}{8}\sup|E|^2\int_{-1}^1 1/\Sigma\,dx .
\]
สอง integral เป็น \(\arctan(a/r)\) กับ polynomial moments. ขอบที่ \(r_b\) ให้ \(\alpha>1.0056\) และ \(P>|E|\) ทุกมุม จึงใช้ [regular-vertex endpoint proof](INNER_VERTEX_CAP.md) ตัดทั้ง overlap นี้ได้ ไม่อาศัย sampling. ที่ \(r=.99985r_-\) ได้ \(m_H=.00241487805M\) และไม่ถูกตัดด้วยด่านนี้. จาก \(S_b\) ถึง \(S_f\) ที่ศูนย์สูตรมี affine lapse \(6.56844\cdot10^{-11}M\) ใน Killing \(E=1\) และ advanced \(v\) lapse \(0.00175071M\) จาก \(v_r=2S/\Delta-a^2/(S+\sqrt D)\). ไม่ใช่ proper thickness หรือ proper time ของสถานี.

## 2. ด่านสำหรับ solver ที่ยังมี overlap สั้น

**Relative boost ของ BL unit normals.** ให้ \(k=\sqrt{\Delta/\Sigma}A_r/(2A)>0\). Raychaudhuri และ cross-focusing ให้ \(s_f\max(bk)\le2,\ \int k/b\,dA\le8\pi s_f\). Constant \(b\) ไม่ผ่าน: \(bs_f\ge.01770057219M\) แต่ \(bs_f\le.01373002822M\). ถ้า \(C=\max b/\min b\), normalize \(\max(bk)=1\) แล้ว \(b\le\min(C/k_{\max},1/k)\), จึงต้อง \(\int k\max(k,k_{\max}/C)dA/(16\pi)\le1\). Clipped \(b\) ทำให้ขอบนี้ attain ได้ใน scalar relaxation; integrand \(k\sqrt A\max(k,k_{\max}/C)\) ลดตาม \(|x|\) ให้ rigorous left/right bracket: critical \(C\in(1.34,1.36)\). เป็นข้อจำกัดเทียบเฟรม BL เท่านั้น; ไม่ขัดกับ constant relative boost ของ incoming-\(E=1\) normal pair คนละเฟรม. Scalar pass ไม่ใช่ full match.

**Weighted cross-focusing.** Normalize \(s\in[0,1]\) และ transport smooth \(u\) จากผิวปลายแบบ \(Lu=0\). ใน convention \(\zeta=g(\nabla L,U)/2\), คูณสมการด้วย \(u^2\), integrate by parts, complete square:
\[
 \int_0^1 Q_s[u]ds=\tfrac12\int_{S_f}u^2(-\theta_U)dA
 +\int_0^1\int_{S_s} (|u\zeta+\nabla u|^2+\tfrac12u^2 G(L,U))dA ds,\qquad
 Q_s[u]=\int_{S_s}(Ku^2+|\nabla u|^2)dA .
\]
ตรวจสมการตั้งต้นจาก [Czimek §2.6](https://arxiv.org/html/2610.35836v1#S2.SS6) และ [Chruściel–Paetz Eq. (40)](https://arxiv.org/pdf/1401.3789v2#page=6). Raychaudhuri \(\theta_L\le2\) และ \(\theta_U\le0\) **เฉพาะปลาย** ทำให้ \(Q_{\rm avg}\ge\frac14\int_{S_f}u^2(-\theta_L\theta_U)dA\). เลือก \(u=x^2\) ใน terminal polar labels. ให้ \(B=A(1-x^2)/\Sigma,\ W=\sqrt A,\ KW=-\frac12(B'/W)'\). ขั้วให้ boundary \(4\pi\); หลัง parts ได้
\[
Q_f=2\pi[2-4A_0\int_0^1 x^2(1-x^2)/(W\Sigma)\,dx]=-3.24122420324
\]
และ analytic upper \(<-3.2407\) จาก \(W\le S\). ด้านขวาจาก terminal product \(+.00794617218\). จึงต้องเพิ่มเฉลี่ยจาก \(Q_f\) อย่างน้อย \(3.24917\); ตัด \(q_s=c(s)^2q_f\) ใน **generator labels เดิม**. การดึง test ตาม diffeomorphism ที่เปลี่ยนไปแต่ละ cut ทำให้ \(Lu\) ไม่ศูนย์. Control exact: uniformize \(q_f=e^{2u_0}\gamma_\circ\), ใช้ \(r=s e^{u_0}\) บน Minkowski cone. แม้ \(q_s=s^2q_f,\zeta=0\), แต่ \(\theta_U=-2K_f/s>0\) บน polar patches ที่ \(K_f<0\); จึงไม่ใช่ cap ที่ตรงข้อมูลขอบ.

**Coexact torsion:** \(f(s)=\|\Pi_{\rm coex}\zeta_s\|_2\). ที่ปลาย Hodge ตัด exact boost term; axial piece \(\zeta_\phi=Ma P_x/W\), \(P(x)=2x+(1-x^2)Sx/\Sigma\), ขึ้นกับ orientation. ได้ \(F^2=f(1)^2=\int \zeta_\phi^2/B\,dA=148208.179117\), ขณะที่ \(\int_0^1 f^2ds\le B_0=4\pi(2m_H/R_A)=6.284504103\). หาก \(D_f=\operatorname{ess\,sup}(f')_+\) จำกัด, \(f(s)\ge[F-D_f(1-s)]_+\). เพราะ \(B_0<F^2/3\) จึง \(D_f>F\); integrate wedge ให้ \(D_f\ge F^3/(3B_0)=3.02632795\cdot10^6\). ไม่ใช่อัตราต่อ proper second; DEC ไม่ให้ขอบบน. สำหรับ solver, \(f f'=\int[\langle\Pi_{\rm coex}\zeta,\partial_s\zeta\rangle-\hat\chi((\Pi_{\rm coex}\zeta)^\sharp,(\Pi_{\rm coex}\zeta)^\sharp)]dA\). เมื่อ \(j=a/M\to0\) ตาม half-shoulder, \(r/a\sim j/2\), rescale \(x=(r/a)y\) และ dominate tail ด้วย \(O(y^{-2})\) ให้ \(j^3F^2\to8\pi\int_0^\infty(1-y^2)^2/(1+y^2)^3dy=2\pi^2\); \(\mu=2m_H/R_A\to1/2\) จึง \(D_f\gtrsim(\sqrt2\pi^2/3)j^{-9/2}\).

**Damping ไม่ถ่ายโอน:** [Czimek Eq. (2.17) และ Remark 4.4](https://arxiv.org/html/2610.35836v1#S4.SS4) ให้ \(\partial_v P=-\kappa P+\mathcal E\) สำหรับ incoming second form บน nonexpanding neck ที่ตรึง optical data ใน Killing frame. Future inner Kerr มี \(\kappa_-=-399.249843554/M\), จึงขยาย error \(54.19\) เท่าที่ \(\Delta v=.01M\) ไม่ใช่ damping. ไม่ใช้สมการ frozen-horizon นี้กับ cut \(r<r_-\) โดยตรง.

## 3. ด่านถัดไป

ยิง null constraints จากสองด้าน: regular vertex และ exact Kerr overlap สั้นกว่าหน้าตัดที่ถูกตัด. ใช้ nonaxisymmetric conformal modes กับ angular affine map; ตรวจ \(q,\theta_\pm,\zeta\) พร้อม weighted integral และ coexact action/rate ก่อนแก้ incoming shear/Bianchi และ curvature jets ตลอด overlap. Global axial Killing ใน vacuum จะทำให้ Komar \(J=0\) จาก vertex; [Jaramillo–Reiris–Dain](https://doi.org/10.1103/PhysRevD.84.121503) ต้อง stably outermost MOTS ซึ่ง cut นี้ไม่ใช่. [Luk](https://doi.org/10.1093/imrn/rnr201) ให้ local development หลัง constraints ทั้งสองแผ่นผ่าน ไม่ใช่การผลิต data. [Dafermos–Luk](https://doi.org/10.4007/annals.2025.202.2.1) ให้ \(C^0\) extension ภายใต้ข้อมูลเฉพาะ; [Gurriaran](https://arxiv.org/abs/2603.17911v2) ให้ Lipschitz inextendibility ใกล้ \(i_+\) ภายใต้ Price-law เพิ่ม ไม่ได้ตัดทุก finite-\(v\).

แม้ประกบได้ยังต้องตรวจ past development เป็นการเตรียมหนึ่งปลายและ ambient \(D^+\). ใน \(0<r<r_-\) เอง BL \(t\) เป็น temporal function. การรับบิตก่อนเลือกต้องเกิดบนสถานีเดิมภายใต้กฎเดียวกัน ไม่เลือกคนละ extension หรือคัด trial ทิ้ง.

[JSON](../../research-mission/kerr-shoulder-verification/results.json) · [แหล่งปฐมภูมิ](../../research-mission/kerr-shoulder-verification/PRIMARY_DISCOVERY.md) · [Council](../../research-mission/kerr-shoulder-verification/COUNCIL.md) · [Verification](../../research-mission/kerr-shoulder-verification/VERIFICATION.txt) · [PDF](../../PAPER/kerr-shoulder/MANIFEST.json)
