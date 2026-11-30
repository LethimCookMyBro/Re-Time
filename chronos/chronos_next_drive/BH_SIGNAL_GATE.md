# CHRONOS-X · ทางลัดเชิงลักษณะใน beyond Horndeski ไม่ใช่การย้อนเวลา

รอบนี้ต่อจาก [ตัวควบคุม Einstein–scalar ของ FKZ](FKZ_PRODUCT_SOURCE.md) ไปยังแบบจำลอง static ของ [Mironov–Rubakov–Volkova (MRV), PRD 107, 104061 (2023)](https://doi.org/10.1103/PhysRevD.107.104061). กรอบสสารในรายงานคือการ couple ตัวส่ง/รับแบบ minimal กับ \(g\) เดิม ไม่ใช่ disformal metric ที่เปลี่ยนกรวยสสารไปด้วย. แยกสามคำถาม: สมการมี characteristic ไปถึงเร็วกว่าโฟตอนหรือไม่, มีแหล่ง/ผู้รับและ bandwidth ที่ใช้โหมดนั้นจริงหรือไม่, และมีการรับก่อนเลือกบนนาฬิกาเดียวหรือไม่

**คำตอบรอบนี้:** ใน stationary *principal theory* ข้อแรกมีตัวอย่างทั้งวงโคจรและการยิงข้ามฉากระหว่างจุด antipodal ใน exterior เดียวกัน; ข้อสองยังไม่มี finite-bandwidth retarded transfer; ข้อสามไม่เกิดจากการต่อสัญญาณบนพื้นหลังเดิม เพราะทุกแขนงที่ hyperbolic และเลือก future ร่วมกันยังใช้ \(t\) เดียวกันเป็น time function.

## 1 · แกะแบบจำลองจาก action ไม่อาศัยผลคูณความเร็ว

ใช้ [สมการ (70)–(83)](https://arxiv.org/html/2212.05969#S4). หน่วย \(c=1\), \(x=r/\tau\), เขียน \(J/\tau=j=\ln(1+2\cosh x)\), \(p=j'\), \(B=1+\mathrm{sech}\,x\), lapse \(A=1\); \(\pi=\tanh x-1\), จึงเข้า 0 ทางขวาและ \(-2\) ทางซ้าย; รัศมี \(J\to |r|\). ในสมการที่เหลือใช้หน่วย \(\tau=1\), อนุพันธ์ตาม \(x\), \(q=1-2\mathrm{sech}\,x,\ \mathcal H=\mathcal G=1,\ \Xi=\Gamma=0\).

\[
 F=\mathcal F=B(p^2+jp')+\tfrac12 B'jp,\qquad
 D=2P_1-F,\qquad
 P_1=\sqrt B\,\partial_x\left(\frac{j q}{2p\sqrt B}\right),\qquad
 V=(Bj^2)'/j .
\]

ให้ \(W=\bar H_2,\ v=\bar\psi,\ L=\ell(\ell+1)\). ลด [MRV quadratic action (38), constraints (39)–(43), redefinitions (47),(51)](https://arxiv.org/html/2212.05969#S3.SS2.SSS2) ที่ local high momentum ก่อนส่งรัศมีไปอนันต์. ที่อันดับนำ \(H_2=W+(2B/q)v'\), ตัวแปรเชิงมุมของ metric \(K_{\rm met}=-(q/F) W+[V/(jF)]v\). angular action ต่อ \(L\) หลังเอา constraints ออกคือ

\[
\int dx\,dt\left[-\sqrt B\,\frac{p}{j}H_2 v+
\frac{q H_2K_{\rm met}}{2\sqrt B}+
\frac{\sqrt B}{j^2}v^2+\sqrt B\,v K_{\rm met}'\right].
\]

ให้ \(\mathbf K\) เป็น time kinetic matrix และ \(\mathbf N=j^2\lim_{\ell\to\infty}(\mathbf M/L)\) เป็น angular matrix สำหรับ momentum **ใน matter orthonormal frame**. หลัง integration by parts ได้

\[
\begin{aligned}
K_{11}&=N_{11}=j^2q^2/(\sqrt B F),\\
K_{12}&=j(2BFp-qV)/(F\sqrt B),\\
K_{22}&=-4(B^{3/2}jp/q)'+V^2/(\sqrt B F),\\
N_{12}-K_{12}&=\sqrt B\,jp(q/F-1),\\
N_{22}&=-2\sqrt B-j^2(2B^{3/2}p/(jq))'
+2j^2(\sqrt B)' V/(jF).
\end{aligned}
\]

ทวนด้วย leading parts ของ full Eqs. (33a–c),(129) ใน [Mironov–Volkova (2025)](https://arxiv.org/html/2404.06297v2#S3) และด้วย raw matrices + numerical derivatives แยกจากโค้ดสูตรย่อ. Schur complement \(K_{22}-K_{12}^2/K_{11}=4 B^{3/2}p^2D/q^2\). หลังทำ time kinetic เป็น identity ได้ radial matrix \(\mathbf R=\operatorname{diag}(1/F,1/B)\) (ตรงกับ radial eigenvalues Eqs. (36),(83)) และ angular matrix

\[
\mathbf A_\Omega=
\begin{pmatrix}
1 & m\\ m & m^2+d
\end{pmatrix},\quad
m=\frac{N_{12}-K_{12}}{\sqrt{\det\mathbf K}},\qquad
d=\frac{\det\mathbf N}{\det\mathbf K}.
\]

บนบริเวณ regular ที่ใช้ \(p\ne0,\ q\ne0,\ D>0\), \(\det(\mathbf A_\Omega-I)=-m^2<0\): มี eigenvalue หนึ่งสูงกว่า 1 และอีกหนึ่งต่ำกว่า 1 แม้ผลคูณต่ำกว่า 1. ตัวอย่าง \(x=10\) ได้ \((0.611120407,1.000012986)\). นี่ไม่ใช่ข้ออ้างว่าไม่มี gradient problem ที่จุด singular chart หรือไม่มี slow tachyons. บทความ 2025 ให้ **sufficient conditions** และระบุว่า examples เก่าทั้งสองยังไม่ผ่านเกณฑ์เต็มชุด; การไม่ผ่านเกณฑ์เพียงพอไม่ได้พิสูจน์ tachyon.

**ข้อคลาดเคลื่อนในการถอดสมการ:** det \(\mathbf K\) ที่พิมพ์ใน MRV (61) ให้ตัวประกอบต่าง 4 จากการคูณ matrix components (145),(146) และการลด time action อิสระ; angular determinant/speed shortcuts ยังมีการนับกำลัง \(\ell\) ไม่สอดคล้องกัน. ที่ระดับ covariant action preprint ทั้งสองพิมพ์ \(2G_{4X}\) ในพจน์ Hessian แต่ radial TT term ใน Eq. (9) สอดคล้องกับ \(G_{4X}\) เมื่อ \(X=-\tfrac12(\nabla\pi)^2\), เหมือน [สมการ (1d) ของงาน 2019](https://arxiv.org/abs/1812.07022). การตรวจ local TT ด้วย scalar gradient \(v\) ตามแนวรัศมีให้ radial coefficient \(G_4-2\alpha XG_{4X}+4X^2F_4\) สำหรับ prefactor \(\alpha G_{4X}\); (9) ให้ \(\alpha=1\). จึงอ้างผลสำหรับ **intended published quadratic model** ที่ตรวจซ้ำได้ ไม่อ้างว่าทุกสมการ preprint ตามตัวอักษรเป็น nonlinear action ที่ผ่านแล้ว.

## 2 · ผลเวลาใน proper clock ของผู้ตรวจวัด

ให้ fix \(\tau\) เป็นความยาวของ background parameter (เวลาใช้ \(\tau/c\)). นาฬิกาสถิตในกรอบสสารอ่านเวลาต่างเท่ากับ \(t\) เนื่องจาก \(A=1\); เทียบเวลาเดินทางสองเส้นทางที่ส่งจาก event เดียวกันและวัดที่ผู้รับคนเดิม.

### ทางรัศมีข้ามสองปลายไม่มีข้อได้เปรียบ

เขียน \(C=\cosh x\), \(d_c=1+2C\). \(F/B=[4(C^2-1)+j(5+1/C)]/d_c^2\) ให้ \(1<F<B\). ขอบล่างตามจาก numerator ของ \(F-1\) เท่ากับ \((C+1)j(5+1/C)-5C-4>0\) เพราะ \(j\ge\ln3>1\); ขอบบนตามจาก \(4C+5-j(5+1/C)>0\), เป็นบวกที่ \(C=1\) และ derivative \(4-(5+1/C)2/d_c+j/C^2\ge0\) สำหรับ \(C\ge1\).

\(T_\gamma=\int dr/\sqrt B,\ T_{\rm tensor}=\int \sqrt{F/B}\,dr,\ T_{\rm scalar}=2R\) สำหรับการบินแนวรัศมีจาก \(-R\) ถึง \(R\) (คืนหน่วย \(c\) ตอนแปลผล). สำหรับ regular principal cone, ความเร็ว radial ของ oblique ray ไม่เกิน 1 ใน orthonormal frame เมื่อ angular matrix positive: Hellmann–Feynman ให้ \(|v_{\hat r}|=|k_{\hat r}|\langle \mathbf R\rangle/\omega\le\sqrt{\langle\mathbf R\rangle}\le1\). จึงไม่มีทางลดเวลา radial photon ด้วยการอ้อมผ่านทิศ superluminal. ที่ \(R=30\tau\) tensor ช้ากว่า photon **\(0.516437786\,\tau/c\)**; scalar ช้ากว่า **\(1.106606599\,\tau/c\)**. การลบ \(2R/c\) อย่างเดียวทำให้ tensor ดูเหมือนได้ advance ทั้งที่ช้ากว่า photon บนพื้นหลังเดียวกัน.

### ใน exterior เดียวกันมีทางลัดเชิงลักษณะสองแบบ

**วงโคจร:** \(\lambda_+(x)\) คือ angular eigenvalue ที่สูงกว่า, \(\rho_+(x)=j/\sqrt{\lambda_+}\). บน \([.375,1]\) ค่าที่ \(.675\) คือ \(1.0845299260\), ต่ำกว่าขอบทั้งสอง \(1.0905677127,1.1025275834\), และต่ำกว่าคอของ metric \(j(0)=\ln3\). จึงมี interior minimum ซึ่งให้ \(\partial_x H=0,\ \partial_{p_r}H=0\) ที่ \(p_r=0,\ H=|p_\phi|/\rho_+\): เป็น circular characteristic ไม่ใช่สมมติ relay. ที่ตำแหน่งเชิงตัวเลข \(x\simeq0.6802683\) โหมดใช้ \(3.407142423\,\tau/c\) ต่อครึ่งวง. ทุกเส้น photon ที่ปลายอยู่ตรงข้ามกันมี \(T_\gamma\ge\pi \tau\ln3/c\) เพราะ spatial length \(\ge J_{\min}\) คูณ angular distance. จากค่ากลาง witness (ไม่ต้องสมมติว่า optimizer พบ minimum แม่นสุด) ขอบล่างของส่วนต่างคือ **\(0.04424105\,\tau/c\)**. ตรวจยืนยันด้วยการคำนวณอิสระ; ยังไม่ใช่ interval-arithmetic certified digits. Linearized ray orbit ขยายความคลาดแนวรัศมีประมาณ \(5.07\times\) ตลอดครึ่งวง (Lyapunov exponent \(0.476274\,c/\tau\)); ไม่ใช่ tachyon ของสนาม.

**ยิงจากภายนอก \(R=20\tau\):** เลือก endpoints antipodal ใน exterior เดียว, ใช้ \(H_+=\sqrt{\lambda_{\max}(B\mathbf R p_r^2+\mathbf A_\Omega p_\phi^2/j^2)}\). ตรึง \(H_+=1\); \(\mathbf D_r=B\mathbf R,\ \mathbf E=\mathbf A_\Omega p_\phi^2/j^2\); ดังนั้น \(p_r^2=\lambda_{\min}[\mathbf D_r^{-1/2}(I-\mathbf E)\mathbf D_r^{-1/2}]\) บนแขนงออก. Shooting ให้ turn \(r/\tau=1.586005767\), ไม่เข้าใกล้ chart \(q=0\) ที่ \(1.31696\) หรือข้ามคอ, และ \(\phi\simeq\pi\). เปลี่ยน integration variable \(u=\sqrt{x-x_{\rm turn}}\) เพื่อลบ singular integrand ที่จุดกลับ; เปลี่ยน partition แล้วเวลาเปลี่ยน \(1.5\times10^{-11}\,\tau/c\). โหมดไปถึงที่ \(39.490197668\,\tau/c\), ขณะที่ matter photon ต้องใช้ \(\ge 2J(R)/c\) เพราะ map เชิงพื้นที่ \((r,\mathbf n)\mapsto J(r)\mathbf n\in\mathbb R^3\) ไม่เพิ่มความยาว: \(B p^2<1\), จาก \(1-Bp^2=(5C+4)/(C d_c^2)>0\). ขอบนี้ครอบคลุมแม้ photon อ้อมไปอีกฝั่งแล้วกลับ. ผลคือ **ก่อนขอบล่างของ photon ราว \(0.509802337\,\tau/c\)** สำหรับ characteristic ในสมการ ไม่ใช่ pulse วัดจริง. ไม่ extrapolate ถึง infinity ในผลนี้.

## 3 · ตัวส่ง/ตัวรับ, cutoff, และขอบเขตความเป็นเหตุ

**หลักฐานบวกที่เจาะจง:** ใน local tangential frozen symbol (\(k_{\hat r}=0\)) \(h_{\hat r\hat r}=H_2=\bar H_2\) ที่อันดับนำ. แหล่ง ideal principal stress \(T^{\hat r\hat r}\) เป็น transverse (\(k_\mu T^{\mu\nu}=0\)); ผู้รับ tidal \(R_{\hat0\hat r\hat0\hat r}\) มีพจน์ \(-\tfrac12\partial_t^2 h_{\hat r\hat r}\). ใน whitened basis เวกเตอร์ readout แปรตาม \(a=(1,-K_{12}/\sqrt{\det \mathbf K})\) และสัดส่วน pole numerator เร็วเท่ากับ \((a^T P_+ a)/(a^Ta)\). ได้ **0.97659** ที่วงโคจร: มี local overlap ในสมการ ไม่ใช่ 97.7% efficiency. ผลนี้ไม่ย้ายไปยัง mixed/radial \(k\) ของผู้รับนอกสุดโดยอัตโนมัติ และยังไม่มี compact covariantly conserved transmitter, retarded envelope, receiver noise หรือ normalization เป็นหน่วยทดลอง.

**ปลายที่ metric แบนไม่ได้รับประกัน field-theory readout.** ให้ \(x=|r|/\tau\to\infty,\epsilon=e^{-x}\). \(\mathcal F-1=5(x-1)\epsilon^2+\cdots,\ D=4(x-1)\epsilon+\cdots\); raw \(K_{22}\sim16(x-1)\epsilon\), raw \(N_{22}\sim8(x+1)\epsilon\). หลัง normalize และเอา kinetic mixing ออก, \(c_{\hat r}^2\to(1,1)\) และ \(c_{\hat\Omega}^2\to(1,1/2)\) ทั้งสองปลาย. ลิมิตคือทำ local WKB ก่อนส่งรัศมีไกล ไม่ใช่ให้ \(\ell\) คงที่. ผลที่ kinetic ของ master variable เล็กไม่ใช่ invariant proof ของ strong coupling; ใน regular scalar gauge สำหรับ absolute \(\delta\pi\) time coefficient โต \(\sim M_{\rm Pl}^2/(x\epsilon^3)\) แต่สำหรับ relative log-profile perturbation \(\sigma\) ลด \(\sim M_{\rm Pl}^2\epsilon/x\). Local relative fields ที่ normalize แล้วจึงเป็นคนละตัวกับสิ่งที่ fixed matter detector วัด.

Council ตรวจ power counting แบบ fixed metric จาก \(F\)-sector สำหรับ static radial log-variable \(y=\tau\partial_r\psi\), \(\psi\sim x\), ได้ \(M_{\rm Pl}^2\epsilon(3-6y^2+y^4)/\tau^2\). พจน์ quadratic ตาม radial deformation รอบ \(y=1\) หักกันอันดับนำแต่ cubic/quartic อยู่ และค่าสัมประสิทธิ์หลัง normalize โต. อีก test on-shell แบบเลือก transverse kinematics ให้สัญญาณว่าพจน์ scalar interactions อาจโตใน intended model แต่ยังไม่ได้ยืนยัน full coupled nonlinear action/metric exchange และ cutoff ที่ invariant ต่อ field redefinition. **ยังไม่ทราบว่ามีช่วง \(\tau^{-1}\ll\omega_{\rm local}\ll\Lambda_{\rm EFT}\) ที่แยกระยะเวลาได้**; หลักการเปรียบ cutoff กับ inverse background scale ดู [Ageeva et al.](https://arxiv.org/abs/2003.01202), ซึ่งเป็นอีก background หนึ่ง.

**ไม่ย้อนต้นทาง:** ใน intended stationary principal system ไม่มี odd-in-\(\omega\) mixing ที่อันดับนำ; ที่ regular hyperbolic patches \(\xi=dt\) เป็น common timelike covector ของ matter และทั้งสอง quadratic modes (\(K\) definite). เลือก time orientation ต่อเนื่องเดียวกันทำให้ทุก future-oriented propagation และ causal relay มี \(dt>0\); แม้โลกภายนอกจะเลือก coordinate chart เคลื่อนที่ก็ยังเพิ่ม \(t\) เดิม. Closure ต้องเปลี่ยน deformations/การจับคู่/สถานะให้ไม่เหลือ common time นี้จริง ภายใต้สมการที่ยัง well-posed และมีหลักฐานรับ bit ก่อนเลือกบนนาฬิกาเดิม. ผลนี้ไม่ใช่ทฤษฎีบทครอบคลุม nonlinear beyond-Horndeski ทั้งหมด และไม่อ้างการ regularize \(\Theta\)-crossing ครบทุกโหมด.

## 4 · ทำซ้ำและสิ่งที่ตัดสินขั้นถัดไป

~~~powershell
python chronos/chronos_next_drive/bh_signal_gate.py --output chronos/chronos_next_drive/bh_signal_gate_results.json
python -m unittest discover -s chronos/chronos_next_drive -p test_bh_signal_gate.py -v
~~~

[ผล JSON](bh_signal_gate_results.json) · [PDF ต้นฉบับและ hashes](../../PAPER/beyond-horndeski/MANIFEST.json). Council 3 การวิเคราะห์อิสระตรวจ action/characteristics, receiver/cutoff, และ adversarial flight comparator; ได้ข้อผิดพลาดเรื่อง factor 4 จากการคำนวณที่ขัดกันก่อนทวนกับ action. ไม่ได้ยืนยันความใหม่จากเพียงการค้นไม่เจอ.

**ใช้ข้อค้นพบเปลี่ยนการทดลอง:** เก็บวงโคจรนี้เป็นเกณฑ์เทียบเวลาไปข้างหน้าที่มี metric residue; อย่าประกอบ time shift จาก superluminal speed. หากจะใช้ MRV ต่อ ต้องเริ่มด้วย source และ receiver ที่ conserve และวัด curvature จริงใน bandwidth เดียวกัน แล้วตรวจ response ภายใต้ action ที่แก้ normalization เป็นหนึ่งเดียว. สำหรับเป้าหมายบิตย้อนอดีต ให้กลับไปหา **time-dependent, same-exterior, source-matched** mechanism (เช่น เส้นทาง FGM/MMP ที่กำลังตรวจ) ซึ่งสามารถตรวจ common time หรือการเสียมันไปจากข้อมูลเตรียมเดียวกัน. การยิง characteristic เพิ่มบน background สถิตเดิมไม่เปลี่ยนคำตอบเรื่องย้อนอดีต.
