# AF ribbon — เตรียมลำอนุภาคที่มีแรงโน้มถ่วงของตัวเอง และวัดความแรงหลังแก้ constraints

**ผลตัดสิน:** มีข้อมูลตั้งต้น Einstein–massless Vlasov แบบ complete และ asymptotically flat สำหรับริบบอนคู่ที่เลือก โดยไม่ตัดหางสนามและไม่ต้องเลือกข้อมูลในอนาคต. แต่นี่เป็นคนละตระกูลกับ incoming pp-wave. เมื่อใส่ค่ากำหนด \(1.08,1.50\) จากแบบเดิมเข้าไปตรง ๆ แอมพลิจูดจากพลังงานต่อความยาวจริงในส่วนกลางมีขอบบน **0.489, 0.589** ตามลำดับ. เพิ่มกำลังในข้อมูลอิสระแล้วความแรงในหน่วย proper ไม่โตตามเส้นตรง แต่ลู่เข้าเพดานจำกัดสำหรับแต่ละรูปร่าง. การต่อ pp เดิมเข้ากับ Kerr/Schwarzschild แบบตรงไม่มี shell ก็ไม่ผ่าน. ไม่ได้พิสูจน์ว่าการชนก่อ Cauchy horizon หรือเกิดเส้นใดถึงอดีต.

## 1. คำตอบ initial-value constraints จริงในตระกูลใหม่

หน่วย \(G=c=L=1\). แกน \(x\) คือทิศเคลื่อนที่; ริบบอนยาว 1 ตาม \(z\) มี taper \(s=.025\) ต่อปลาย; ความหนาพัลส์ตาม \(x\) เต็ม .01 และ halfwidth ตาม \(y\) .006. ศูนย์ของ plus/minus คือ \((\mp.015,\pm.05,0)\) ตามลำดับ, กระแสไปทาง \(\pm\hat x\). ระยะเหล่านี้คือพิกัด Euclidean **free data** ไม่ใช่ความยาวที่ตรึงใน physical metric. โปรไฟล์ \(q_\pm=f_x k_y h_z\) มี \(\int f_x dx=\int k_y dy=1\); ใช้ C∞ bump \(e^{-1/[s_x(1-s_x)]}\), \(e^{-1/(1-s_y^2)}\) บนช่วงเดิม และ \(h_z=1\) ใน \(|z|\le .475\) แล้ว taper ราบถึงศูนย์. \(q=q_++q_-\).

กำหนด distribution บน **canonical covectors** \(p_i\) เป็น \(\mu q_\pm\) คูณ smooth radial bump รอบ \(\pm e_x\), รัศมี .1, หารด้วย moment \(\int F(p)|p|\,dp\); ไม่มีอนุภาคที่ \(p=0\). กำหนด \(\tilde\rho=\mu q\), \(\tilde j=\mu v_0(q_+-q_-)\hat x\) โดย \(v_0=\langle|p|\rangle^{-1}\). ใน \( \gamma=\psi^4\delta,\ K=0,\ K^{ij}=\psi^{-10}A^{ij}\), \(E(p)=\psi^{-2}|p|\) และ \(dV_\gamma=\psi^6dx\) จึงให้ \( \rho=\psi^{-8}\tilde\rho,\ j_i=\psi^{-6}\tilde j_i,\ j^i=\psi^{-10}\tilde j^i\). เลือกไม่มี free TT part. ดู [Joudioux–Thaller–Valiente Kroon §2](https://doi.org/10.5802/aif.3414) สำหรับ cotangent massless weights.

Momentum constraint \(\partial_j A^{ij}=8\pi\tilde j^i\) แก้โดย convolution ของ smooth current กับ [York/Tonita kernel](https://arxiv.org/pdf/1107.4691v1):
\[
\mathcal A^{ij}(r,P)=\frac{3}{2r^2}
\left[P^in^j+P^jn^i-(\delta^{ij}-n^in^j)(P\cdot n)\right].
\]
divergence เป็นศูนย์นอกต้นกำเนิดและ normal flux ของ kernel ให้ \(8\pi P\); การอินทิเกรตกับ smooth source ไม่ใส่ point source หรือ puncture ลงในข้อมูล. กระแสสุทธิเป็นศูนย์, จึง \(A=O(r^{-3})\) และ \(P_{\rm ADM}=0\). สำหรับ rotation \(\phi=-y\partial_x+x\partial_y\), trace-free \(A\) กับ Euclidean Killing identity ให้ \(J_z=(8\pi)^{-1}\oint A(\phi,n)dS=\int\phi\cdot\tilde j\), เท่ากับ \(-\mu v_0d(1-s)\). นี่ไม่ต้องใช้ axisymmetry และไม่ใช่ Kerr bound.

Hamiltonian และขอบที่อนันต์:
\[
-\Delta\psi=a\psi^{-7}+b\psi^{-3},\quad
a=|A|^2/8,\quad b=2\pi\tilde\rho,\qquad \psi\longrightarrow1 .
\]
ให้ \(P=(-\Delta)^{-1}\) เป็น Newton Green operator. \(1\) และ \(1+P(a+b)\) เป็น lower/upper barriers. \(a=O(r^{-6})\), \(b\) compact; ทั้งสอง smooth. แก้บนลูกบอลที่ขยายออกด้วย Dirichlet 1 และ monotone iteration หลังบวก constant \(k\) ที่ให้ \(k+F'(\psi)\ge0\) ใน band, หรือผ่าน Green kernel ของ \(-\Delta+k\). Elliptic compactness และ upper barrier ให้คำตอบ smooth ทั่ว \(\mathbb R^3\) ที่ลู่สู่ 1; ความต่างของสองคำตอบแก้ \((-\Delta+c(x))w=0,c\ge0,\ w\to0\) จึงมีเอกลักษณ์จาก maximum principle. นี่เป็นการกำหนดคำตอบ continuum และลำดับที่ลู่เข้า ไม่ได้ export \(\psi\) เป็นกริดหรือใช้การประมาณ pp แทนมัน. \(\gamma\ge\delta\) ทำให้ slice complete; หาง \(1/r\) ให้ \(M_{\rm ADM}=(2\pi)^{-1}\int(a\psi^{-7}+b\psi^{-3})\). [Taylor, Thm. 12.1](https://doi.org/10.1007/s40818-017-0026-8) ใช้เป็นกรอบ local Einstein–Vlasov evolution; ไม่อ้าง small-data global stability ที่ strength นี้.

## 2. ขอบเขตที่เปลี่ยนการประเมินพลังงานของอุปกรณ์

วัด \(\Lambda(z)=\int_{\text{หนึ่งหน้าตัด}}\rho\,dA_\gamma=\mu\int q_\pm\psi^{-4}\,dxdy\). เป็น Eulerian slice diagnostic บน family ของหน้าตัดที่ระบุ ซึ่งใช้ proper area ไม่ใช่นำ \(\mu\) ที่ใส่เข้าไปมาอ่านตรง ๆ. อีก diagnostic ให้พลังงาน proper volume ต่อระยะที่วัดบนแกนกลางของลำ: \(\Lambda_{\rm axis}(z)=\mu\psi_{\rm axis}^{-2}\int q_\pm\psi^{-2}\,dxdy\). นิยามหลังรวม dilation ของระยะบนแกน. ทั้งสอง **ไม่ใช่** invariant เดียวกับ \(\gamma_{\rm boost}\,\mu_{\rm string}\) ของ cosmic strings ใน Gott.

สำหรับ \(U=P(2\pi q)\), ใช้ \(U^*\ge\sup U\) และ \(U_*\le\inf U\) บนส่วนกลางที่ต้องตรวจ. Newtonian lower barrier \(1+cU\) สำหรับ \(c(1+cU^*)^3=\mu\), และ \( \mu^{1/4} U/(U^*)^{3/4}\) (ค่าขอบศูนย์) ใช้ได้ทั้งสองอัน: \(-\Delta L\le b L^{-3}+aL^{-7}\). ตัวประกอบจาก extrinsic curvature ไม่ถูกทิ้งในสมการจริง; ทิ้งเทอมบวกเฉพาะใน **lower bound**.

- **ขอบ \(U^*\):** transverse density ของลำหนึ่งมีค่ามากสุด \(\le 2.5/(\ell w)\) จาก monotone lower sums ของ normalization. ตั้ง \(r_b=(\pi q_{\perp,\max})^{-1/2}\), \(B=L/2\). อินทิเกรตตาม \(z\) และใช้ decreasing rearrangement ให้ค่าสูงสุดลำเดียว \(\operatorname{asinh}(B/r_b)+B/(\sqrt{B^2+r_b^2}+B)\). จำกัดอีกลำด้วยระยะจาก support. ใช้ทั้งกรณีศูนย์ใกล้สุดในรัศมี \(D/4\) และกรณีที่ทั้งสองศูนย์ไกลกว่า \(D/4\) เพื่อปรับขอบ; \(D=\sqrt{(.03)^2+d^2}\).
- **ขอบ \(U_*\):** วงครอบ transverse ที่รัศมี \(r_0=\sqrt{(\ell/2)^2+w^2}\), ระยะสูงสุดถึง source คือ \(2r_0\) สำหรับลำเดิม และ \(D+2r_0\) สำหรับอีกลำ. อินทิเกรตเฉพาะ plateau \(|z'|\le H=.475\) ได้ \(\tfrac12[\operatorname{asinh}((H-z)/d_i)+\operatorname{asinh}((H+z)/d_i)]\) รวมสองระยะ. ขอบขั้นต่ำภายใน \(|z|\le.2\) ใช้ที่ปลาย band. บนแกนเปลี่ยน \(2r_0\) เป็น \(r_0\).

ตั้ง \(\alpha_{\rm seed}=4\pi\mu\). การประเมินสูตรเชิงวิเคราะห์แบบปัดออกให้ \(U_*=6.00814,\ U^*=9.04830\) และ axis lower 6.76508:

| \(\alpha_{\rm seed}\) | \(4\pi\Lambda(z)\) ขอบบนที่ทุกหน้าตัด \(|z|\le.2\) | \(4\pi\Lambda_{\rm axis}(z)\) ขอบบน | ขอบบนของค่า floor ตลอด plateau สองลำ |
|---:|---:|---:|---:|
| 1.08 | .488586 | .467172 | .447252 |
| 1.50 | .588922 | .559170 | .528871 |

**ขอบของ floor แยกอิสระ:** \(-\Delta\log\psi=2\pi\tilde\rho\psi^{-4}+a\psi^{-8}+|\nabla\log\psi|^2\). ถ้าทั้งสองลำมี \(4\pi\Lambda(z)\ge\alpha_*\) ทั้ง \(|z|\le H\), ประเมิน Newton lower bound ที่หน้าตัดกลางด้วยสอง source distances ได้
\[
\alpha_{\rm seed}\ge\alpha_*e^{K\alpha_*},\quad
K=\frac{\operatorname{asinh}(H/(2r_0))+\operatorname{asinh}(H/(D+2r_0))}{\pi}.
\]
จึงต้องมี \(\alpha_{\rm seed}\ge 7.17884,9.07742,28.85181\) ตามลำดับสำหรับ target floor \(1,1.08,1.50\) ใน layout พิกัดนี้. เป็นเงื่อนไขจำเป็น ไม่ได้สัญญาว่าเพิ่ม seed ถึงแล้วได้ค่าเป้าหมายจริง. อินทิเกรต \(-\Delta\log\psi\) ทั่ว slice ยังได้ \(M_{\rm ADM}\ge\sum_i\int\Lambda_i(z)\,dz\); อินทิกรัลด้านขวาไม่ได้อ้างว่าเป็น total proper-volume energy.

## 3. การเพิ่มกำลังหรือทำลำบางขึ้นเปลี่ยนขนาด ไม่ใช่คงเครื่องเดิม

กับ shape คงที่, \(A=\mu A_0,\ b=\mu b_0\). ให้ \(u_\mu=\mu^{-1/4}\psi_\mu\), จะได้ PDE เดิม \(-\Delta u=a_0u^{-7}+b_0u^{-3}\) ไม่ขึ้นกับ \(\mu\) แต่มี boundary \(e_\mu=\mu^{-1/4}\). เปรียบเทียบคำตอบที่ \(e_2>e_1\): เพราะ RHS ลดเมื่อ \(u\) เพิ่ม, \(u(e_1)\le u(e_2)\le u(e_1)+(e_2-e_1)\), และตัวล่าง strict ใน interior. มี uniform positive lower bound บน compact จาก \(U/(U^*)^{3/4}\). สำหรับ upper bound ที่อนันต์, \(w=C(1+r^2)^{-1/4}\) ให้
\[
-\Delta w=C(6+r^2)/(4(1+r^2)^{9/4}).
\]
เลือก \(C\) ใหญ่พอจาก \(a_0=O(r^{-6})\) และ compact \(b_0\), แล้ว \(w+e_\mu\) เป็น super-solution. Local elliptic compactness จึงให้ smooth positive decaying limit \(u_\infty\), และ \(0\le u_\mu-u_\infty\le\mu^{-1/4}\). ดังนั้น \(\Lambda\) และ \(\Lambda_{\rm axis}\) โตเข้าสู่เพดานจำกัดจริงของตระกูล (ยังไม่ได้แก้ค่าของเพดาน), ขณะที่ proper lengths บนเส้นพิกัดคงที่ใน core โต \(\Theta(\sqrt{\mu})\). ใน vacuum gap, orthonormal Weyl data บน slice เป็น \(O(\mu^{-1})\) บน compact โดย rescale \(\gamma=\mu u_\mu^4\delta,\ K_{ij}=\sqrt{\mu}\,u_\mu^{-2}A_{0,ij}\); เมื่อคูณด้วยระยะ proper กำลังสองไม่จำเป็นต้องหาย. ไม่ใช่ lapse หรือความถี่ที่ทํานายไปถึงผู้สังเกตที่อนันต์.

สำหรับ shape นี้ที่ \(J_z\ne0\) ยังได้ \(M_{\rm ADM}=\Theta(\sqrt{\mu})\): ที่ \(r\sim\sqrt{\mu}\), \(\psi\le1+C\) จาก barrier; Cauchy–Schwarz ของ flux \(\oint A(\phi,n)=8\pi J_z\) ให้ \(\oint_{S_r}|A|^2\ge24\pi J_z^2/r^4\). อินทิเกรต shell \([\sqrt\mu,2\sqrt\mu]\) ใน mass identity ให้ lower \(c\sqrt\mu\). Upper ใช้ spherical mean ของ Green potential ณ \(r=\sqrt\mu\) จำกัด source mass ภายใน, ส่วนนอกใช้ \(|A|^2\le C'\mu^2r^{-6}\). จึงไม่ได้คงเครื่องมือขนาดเดิม: พิกัด covector คงที่แต่พลังงานต่ออนุภาคที่ Eulerian observer อ่านแปรแบบ \(\psi^{-2}\). ไม่ได้พิสูจน์ trapped surface หรือ weak field. [Bai–Ó Murchadha](https://doi.org/10.1088/0264-9381/30/2/025013) เป็น prior art เรื่อง nonlinear free-data scaling แต่ trapping theorem ของ TT vacuum ที่ falloff แรงกว่าใช้แทนกรณี current นี้ไม่ได้.

ขอบแบบ **uniform ใน \(\mu\)** จาก lower barrier ที่ boundary ศูนย์คือ \(4\pi\Lambda(z)\le4\pi(U^*)^3/U_*^4\). ถ้าย่อทั้งความหนาและความกว้างพิกัดด้วย \(\epsilon\to0\) โดยตรึง \(d,L,s\), \(U^*,U_*=\log(1/\epsilon)+O(1)\). จึงทำให้ upper bound ของ \(4\pi\Lambda\) ลงเป็น \(O(1/\log(1/\epsilon))\) ไม่ว่าขยาย \(\mu\) เท่าไร. ที่ \(\epsilon=10^{-7}\) ขอบประเมินได้ .80585. นี่เป็นลิมิตในตระกูล maximal conformally-flat นี้เท่านั้น; ไม่ใช่การบังคับให้ทุกลิมิต boost หรือทุก proper geometry มีพฤติกรรมเดียวกัน.

## 4. ส่วนต่อกับด่านบิต

**ตัดการต่อโดยตรง:** ณ รอยต่อ non-null ที่ vacuum ทั้งสองฝั่งและไม่มี surface layer, ความต่อเนื่องของ \(h,K\) ให้ \(R_{abcd},R_{nabc}\) ตรงกันจาก Gauss–Codazzi และ \(R_{ab}=0\) ให้ \(R_{nanb}\) ตรงกันด้วย. Full Weyl จึงต้องตรง ณ ผิว. แต่ incident pp เป็น type N ถ้า Hessian ไม่เป็นศูนย์; ที่ \(z=0\) ใน vacuum และระหว่าง pulse, integration by parts ตาม taper ให้ \(\Phi_{yy}=-(2\alpha/\pi)\int k h'(z')z'/[(y-y')^2+z'^2]>0\). ไม่ตรงกับ type O ของ Minkowski หรือ type D ของ Kerr/Schwarzschild มวลไม่เป็นศูนย์. ถ้าตัดผ่านสสารไหลข้ามผิว timelike ทั้งที่ฝั่งนอก vacuum, \(G_{nn},G_{na}\) เป็น constraints ของผิวจึงให้ obstruction อีกแบบ.

**ผิว null แบบไม่มี curvature delta:** จาก [Mars–Senovilla, Eqs. 82–88 และ Thm. 12](https://arxiv.org/pdf/gr-qc/0201054v1#page=30), เมื่อสองฝั่ง vacuum, curvature jump ที่อนุญาตอยู่ในสอง polarizations ของ type N หรือ O ซึ่งแกน principal เป็น null normal ของ seam. เขียน Weyl เป็นออเปอเรเตอร์บน self-dual bivectors สามมิติเชิงซ้อนที่ผิว (มีเมตริกร่วม): pp N/O มี rank ไม่เกิน 1, jump ก็มี rank ไม่เกิน 1, ฉะนั้น Weyl ฝั่งต่อมี rank ไม่เกิน 2. Kerr D ที่ regular และ \(M\ne0\) มี eigenvalues \((-2a,a,a)\), \(a\propto M/(r-i a_{\rm Kerr}\cos\theta)^3\ne0\), จึง rank 3. **แม้เลือกผิว null ก็ข้าม obstruction ไม่ได้ภายใต้การต่อแบบไม่มี singular Riemann.** ไม่ตัด pp→flat null ที่แกนเข้ากัน, impulsive layer, finite radiative transition หรือการต่อข้อมูลบนกรวย null ไปสู่ Kerr ที่อยู่ห่างออกไป.

**Smooth kinetic aperture ไม่ได้เหมือน delta null dust:** ใน tetrad ให้ \(k=\omega(n+\hat s)\). \(T_{kk}=\omega^2\int f|p|(1-\hat s\cdot\hat p)^2 dp>0\) ทุกทิศที่ \(f\) smooth และไม่ศูนย์. เชิงปริมาณหาค่าน้อยสุดของ normalized moment ที่ \(\hat s=\hat x\) (หรือ \(-\hat x\)): axisymmetric quadratic ลดจนถึง alignment เพราะทุก \(\hat p\cdot\hat x>0\) และ moment กำลังสองไม่เกิน moment แรก. สำหรับ shell รัศมี momentum \(r<1\) รอบ \(e_x\), \(\langle|p|\rangle=1+r^2/3,\ \langle p_x^2/|p|\rangle=1-r^2/3+2r^4/15\). ฉะนั้นค่าต่ำสุด \(2\langle r^4\rangle/[15(1+\langle r^2\rangle/3)]>0\) และประมาณ \(1.943\times10^{-6}\) สำหรับ aperture .1. ตัวเลขนี้ของ data ชั้นนี้; positivity คงสำหรับ smooth, nonzero kinetic f ไม่ใช่การตรึง ratio หลัง evolve. ภายใต้ total NCC บริเวณสสารนี้จึงทับ generator ของ compactly generated horizon ไม่ได้. [Minguzzi, Thms. 18–19](https://arxiv.org/pdf/1406.5919v2) ให้ข้อห้ามทั่วสำหรับ connected noncompact prep เมื่อ horizon compactly generated; ไม่ครอบคลุม noncompact generation.

**แม้ส่งอ้อมส่วนต่อ:** ให้ \(M\) เป็น development ที่มี \(\Sigma\) เป็น Cauchy; ใน smooth isometric open extension \(N\), ถ้า \(R\in D_M^+(\Sigma)\) เส้น causal ย้อนอดีตจาก \(R\) ใน \(N\) ก่อน first exit จาก \(M\) เป็น past-inextendible ใน \(M\) จึงต้องตัด \(\Sigma\) ก่อนออก. จึง \(R\in D_N^+(\Sigma)\). ถ้า \(\Sigma\) ยัง achronal ใน \(N\), การรับก่อนเลือกบนสถานีสร้าง \(R\ll S\preceq R\), วน timelike ย้อนอดีตที่ไม่เจอ \(\Sigma\), ขัดนิยาม \(D^+\). ไม่ใช่ข้อห้ามทุก extension แต่บังคับว่าเหตุการณ์อ่านเองต้องอยู่นอกบริเวณที่กำหนดโดยข้อมูล ไม่ใช่แค่เส้นทางออกนอกกล่องคำนวณ.

**การทดลองถัดไป:** ไม่เพิ่ม seed เพื่อไล่ค่าป้าย Gott. ตรึง **สถานีที่ตกเข้าไป** เป็นผู้สมัครใน exact rotating black-hole continuation แล้วตรวจว่า finite null packet/finite-size detector ผ่าน inner horizon ได้หรือไม่ ทั้งสองเหตุการณ์ต้องอยู่นอก \(D^+\) และอยู่บนสถานีเดียว. ตัดสถานีที่คงอยู่ใน exterior ของปลายเดิมออกจากเส้นทางแบบนี้: สัญญาณจาก black-hole region ของปลายเดิมถึง \(R\in J^-(\mathscr I^+_{\rm เดิม})\) จะย้อนขัดนิยาม region นั้นด้วยการต่อเส้นทาง. [Dafermos–Luk](https://doi.org/10.4007/annals.2025.202.2.1) ให้เพียง \(C^0\) extension ภายใต้สมมติฐาน และ [Gurriaran](https://arxiv.org/abs/2603.17911v2) ให้ conditional Lipschitz inextendibility ใกล้ \(i_+\) ใน vacuum ภายใต้ nonlinear Price law; การมี finite accumulated strain ไม่ใช่ใบรับรองว่า finite signal flux หรือ coupled Einstein–matter evolution ผ่านได้. ต้องตรวจช่วงและกฎ continuation ที่สถานีใช้ก่อนทดสอบทั้งสอง late interventions โดยไม่ใส่บิตในขอบอนาคต.

**การรัน:** ตรวจ York flux/sign, independent exact algebra, 3 quadratures, convergence ของ vacuum momentum divergence และ \(r^{-3}\) tail; ที่ \(\alpha_{\rm seed}=1.50\) ได้ \(J_z=-.01162522\). [Data](../../research-mission/af-ribbon-verification/results.json) · [Primary sources](../../research-mission/af-ribbon-verification/PRIMARY_SOURCES.md) · [Verification](../../research-mission/af-ribbon-verification/VERIFICATION.txt) · [Council](../../research-mission/af-ribbon-verification/COUNCIL.md) · [PDF manifest](../../PAPER/af-ribbon/MANIFEST.json)
