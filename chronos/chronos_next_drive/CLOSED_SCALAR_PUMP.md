# CHRONOS-X · ปั๊มสเกลาร์ปิด: ซื้อความเค้นลบได้เฉพาะจุด แต่ยังไม่ได้กรวยแสงใหม่

**คำถาม:** แหล่งควอนตัมขนาดจำกัดยังให้ผลที่อาจเปิดทางกลับถึงอดีตหรือไม่ เมื่อนับตัวขับด้วย? ใช้สนามจริงสองชนิดใน \(3+1\) มิติและ vacuum ขาเข้าที่ระบุ ให้แหล่งและการสูญเสียพลังงานมาจาก action เดียว. คำนวณ stress ที่ \(O(g)\), การตอบสนองของเมตริกที่ \(O(Gg)\) และพลังงานที่แต่ละสนามแลกกันที่ \(O(g^2)\); ยังไม่ใช่คำตอบ stress เชิงจุดครบที่ \(O(g^2)\).

## 1. ตัวขับที่มีพลังงานจำกัดและกฎอนุรักษ์

ใช้ \(c=\hbar=1,\ \eta=(-,+,+,+)\), \(V=g\chi^2\), และ action
\[
S=-\frac12\int\sqrt{-g_\mathrm{metric}}\,[ (\nabla\chi)^2+(\nabla\phi)^2+V\phi^2 ]\,d^4x+S_\mathrm{match}.
\]
ในสัญกรณ์นี้ \(g\) ใน \(V\) คือ coupling; \(G\) คือ Newton constant. \(\chi\) เป็น mean-field คลาสสิก, \(\phi\) เป็น massless minimal quantum scalar. ฟิกซ์พารามิเตอร์ให้ tadpole ของ Minkowski vacuum หาย และตัวขับขาเข้าที่ไม่ couple เป็น massless minimal. พจน์ที่ match ได้แก่ vacuum term, \(V^2\) (quartic ของปั๊ม), และ \(RV\); ไม่ปรับค่าพจน์เหล่านี้เพื่อให้ stress ติดลบ. สนามขาเข้าของ \(\chi\) มีพลังงานสำหรับจ่ายระบบอยู่แล้ว ไม่มี external drive.

ให้ \(\chi_0=A[f((t-r)/L)-f((t+r)/L)]/r\), ใช้ Gaussian, Lorentzian (ตัวเทียบพลังงาน) และ compact bump. \(r\chi_0\) แก้ wave equation แบบ odd radial extension, \(\chi_0\) เรียบที่ศูนย์. ที่ fixed large \(|t|\) พัลส์อยู่ไกลและ \(\sup |V|\to0\). พัลส์ compact ใน argument ไม่ได้ทำให้แหล่งมี compact support **ทั้ง spacetime**: มีคลื่นขาเข้าจากอดีต. ไม่ได้สาธิตการเลือกบิตหลังเตรียมโดยแก้ incoming pulse.

จาก action เดียวเมื่อใช้การลบที่ match กัน,
\[
\partial^\mu\langle T^\phi_{\mu\nu}\rangle
=-\tfrac12 w\partial_\nu V,\qquad
\Box\chi=g\chi w,\qquad
\partial^\mu T^\chi_{\mu\nu}=+\tfrac12 w\partial_\nu V,
\qquad w=\langle\phi^2\rangle_\mathrm{ren}.
\]
Local action counterterms จะต้องอยู่ทั้งในสมการ \(\chi\) และ stress. นี่คือ [Fulling–Settlemyre–Milton, model 2 และ Ward Eq. (34)](https://doi.org/10.3390/sym10030054) ในรูป dynamical radial; ไม่ได้หมายความว่างาน static ของเขาได้เฉลย kernel ของเราหรือคิดค้น portal ใหม่.

## 2. คำนวณจาก in-in retarded response ไม่ใช้ Feynman real part

ที่อันดับหนึ่ง Wick square มาจากลบ Euclidean two-propagator bubble (\(-\delta O=-V\) ใน variation ของ inverse Klein–Gordon operator) ต่อเชิงวิเคราะห์เป็น retarded:
\[
\widehat{w_1}(\omega,\mathbf k)=
\left[\frac{\log[(k^2-(\omega+i0)^2)/\mu^2]}{16\pi^2}+c_w\right]\widehat V.
\]
ใช้ Fourier synthesis \(e^{-i\omega t+i\mathbf k\cdot\mathbf x}\). For \(\mathrm{Re}\,s>0\), ใช้ Laplace identity
\(\log[(s^2+k^2)/\mu^2]=-2\int_0^\infty (e^{-s a}\cos(ka)-e^{-\mu a})\,da/a\).
จึงได้ kernel ที่รองรับใน causal past โดยให้ cosine propagation ใน **ตำแหน่ง** ณ เวลา source \(t-a\). การใช้ค่าเฉลี่ยบนทรงกลมและหา derivative รัศมีแยกจากเวลา source ให้สำหรับ radial \(V\)
\[
C_a[V]\,(t,r)=\frac{(r+a)V(t-a,r+a)+(r-a)V(t-a,|r-a|)}{2r},\quad
w_1=-\frac1{8\pi^2}\int_0^\infty\frac{C_a[V]\,(t,r)-e^{-\mu a}V(t,r)}{a}\,da+c_wV .
\]
ที่ \(r=0\) ใช้ limit \(V(t-a,a)+a\partial_r V(t-a,a)\). ใช้การหักแบบ local ครั้งเดียว ไม่ cutoff โหมดเชิงพื้นที่; กำจัด numerical tail ที่ arguments ไกลด้วย rational tail integral และ \(E_1\) ของ subtraction. Gaussian shifted arguments ใน tail เล็กกว่า \(e^{-84.5}\); compact bump ไม่มี remainder จาก arguments นั้น. เช็ค kernel ด้วย complex Laplace transform ที่มี damping และเปลี่ยน \(\mu\) ให้ได้ contact term ตรง. สำหรับ retarded continuation และงานจาก cut ดู [Mirzabekian–Vilkovisky](https://doi.org/10.1006/aphy.1998.5860) และ [Vilkovisky](https://arxiv.org/abs/0712.3379).

### ผลที่ตัดกลไกเปิดกรวยอันดับแรก

ให้ \(P_{\mu\nu}=\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box\). ใน Lorentz-invariant incoming vacuum, linear response จาก **scalar** insertion มีแค่ \(\eta_{\mu\nu}\) กับ \(k_\mu k_\nu\); conservation ที่อันดับนี้บังคับให้เป็น \(P_{\mu\nu}F\). จาก trace relation minimal \(T^\mu{}_{\mu}=-\Box\phi^2/2-V\phi^2\) ได้ \(F=w_1/6+c_TV\) เมื่อรวม local term. \(w_0=0\) ทำให้แรงตอบสนองของ \(\chi\) เริ่ม \(O(g^2)\). สำหรับ \(h^{(Gg)}=-8\pi G\eta F\), Einstein linearization ให้ \(G^{(1)}_{\mu\nu}=8\pi GP_{\mu\nu}F\) และ linear Weyl เป็นศูนย์. แบบ retarded ที่ไม่เพิ่ม homogeneous incoming gravity ต่างด้วย pure gauge จากตัวแทนนี้. ดังนั้น

- \(T_{kk}^{(1)}=D_k^2 F\) และ null Ricci อาจติดลบเฉพาะจุด แต่ **เมตริกส่วนควอนตัมเป็น conformal**: null curves ไม่เปลี่ยนที่อันดับนี้. อัตรานาฬิกา/การโฟกัสไม่ได้ถูกสรุปว่าเป็นศูนย์
- ถ้าคำนวณกับ classical pump gravity ที่ \(O(G)\) อยู่แล้ว ผลข้างต้นยังเป็นการสเกล conformal ของเมตริกนั้นถึง \(O(Gg)\); cross term เป็น \(O(G^2g)\). ไม่ใช้การลบ time function จากการ extrapolate ผิดอันดับ
- sign ของ retarded \(h_{kk}\) ในชาร์ตเฉพาะเมื่อมี pure-gauge term ไม่ใช่เครื่องวัดช่องเปิด. ไม่ถือ Weyl เป็นเกณฑ์เพียงอย่างเดียวของการย้อนเวลา: Weyl ใช้ตัดสิน *nonconformal local response* เท่านั้น; สำหรับการรับก่อนส่งต้องมีเส้นทางถึงเหตุการณ์จริงบนสถานีเดิมและออกจากข้อจำกัดของ global time อย่างมีหลักฐาน


### ตรวจเวลาร่วมโดยไม่ตัดหางแรงโน้มถ่วงของปั๊ม

คลื่นขาเข้ามีพลังงานจริง; ไม่บังคับให้ metric แบนก่อนพัลส์ทุกที่. การอินทิเกรต retarded Coulomb รูปคาร์ทีเซียนกับ source ขาเข้าที่อยู่บน past null cone ถึง infinity อาจมี long-range log; รอบนี้ใช้ **bona fide spherical constraints** สำหรับตัวพาแบบคลาสสิกแทนการใส่ flat cap. ชาร์ต regular polar-areal ที่อันดับหนึ่งให้
\[
m_r=4\pi r^2\rho,\quad m_t=-4\pi r^2J,\quad
\nu_r=G(m/r^2+4\pi r p_r),\quad g_{tt}^{\rm cl}=-1-2\nu,\quad g_{rr}^{\rm cl}=1+2Gm/r .
\]
ให้ \(m(t,0)=0,\nu(t,\infty)=0\), \(\rho=p_r=(\dot\chi_0^2+(\chi_0')^2)/2\), \(J=-\dot\chi_0\chi_0'\). ความเข้ากันของ mass derivatives มาจาก flat wave conservation. For Gaussian, \(\chi_0=-A\int_{-1}^1 f_L'(t+r z) dz\), ดังนั้น \(\rho\le\rho_*=2.5 A^2/L^4\). ให้ \(r_*=(3E/(4\pi\rho_*))^{1/3}\); จาก \(m\le\min(E,4\pi\rho_*r^3/3)\) และอินทิเกรต constraint, \(-2\nu\le6GE/r_*\). Bounded density ไม่ใช้ radius ที่เล็กลงเรื่อย ๆ เพื่อทำลาย 1PM.

ที่ \(L=1\), \(V\), \(V_r\), \(V_t\) มี supremum ไม่เกิน \(4\lambda,4\lambda,8\lambda\). เมื่อ \(|t|\ge4\), แยก \(r\ge|t|/2\) (ใช้ wave divided by r) กับ \(r<|t|/2\) (ใช้ decay ของ derivatives); ได้ \(|\chi|\le4|A|/|t|, |\chi_r|\le6|A|/|t|\), จึง \(V+|V_r|\le64\lambda/t^2\). Kirchhoff cosine ให้ \(|C_a|\le\sup|V(t-a)|+a\sup|V_r(t-a)|\); ที่ \(a<1\) bound ของ numerator หลังหักคือ \(20\lambda a\). อินทิเกรตช่วง \(a\ge1\) ใช้ time-integrable envelope \(64\lambda+32\lambda\) และ subtraction \(\le4\lambda/e\). ได้ \(\sup |w_1|\le(116+4/e)|\lambda|/(8\pi^2 L^2)\) สำหรับ matching ที่ระบุ. ที่ fixture \(G/L^2=10^{-6}\), \(g_{tt}\) **ทั้งโดเมนของ metric ที่แสดงเทอม \(O(G)+O(Gg)\)** ไม่เกิน -0.998952463929; spatial block ยัง positive. ดังนั้น \(dt\) เป็น timelike covector และทุก causal path ของ proxy เดินหน้าใน t. ตัว bound นี้ไม่รับรอง remainder ของ Einstein–matter ฉบับเต็มหรือ continuation อื่น.

### บริเวณว่างหลังพัลส์ compact ช่วยแยกหลักฐานอันดับถัดไป

ถ้า dimensional profile \(f_L(s)=f(s/L)\) มี support ใน \(|u|\le L\) และ \(t-r>L\), \(\chi_0=V=0\) รอบจุดและทั่วทรงกลมข้างใน. ใน \(C_a\) เทอมขาเข้าเป็นศูนย์ตลอด sphere. เทอมขาออกแรกแปรตาม \(f(t-r-2a)^2/[a(r+a)]\); เทอมที่สองมีเฉพาะ \(a>r\) และแปรตาม \(-f(t+r-2a)^2/[a(a-r)]\). เลื่อนตัวแปร \(a' = a-r\) ในเทอมสองแล้วหักกันตรง; ที่ศูนย์ใช้ limit หรือ integration by parts. จึงได้ **\(w_1=0\) หลังผ่านจริง** ในบริเวณนี้สำหรับพัลส์รัศมีดังกล่าว ไม่ใช่การปิด kernel ก่อนเวลา. ตรวจ bump ที่ก่อนมาถึง, ช่วงมีพัลส์ และสี่จุดหลังพัลส์; ช่วงกลางมีค่าต่างจากศูนย์. ไม่อนุมานว่า state ขาออกคือ vacuum: พลังงานอนุภาคเริ่มอันดับสอง.

## 3. ปิดงบพลังงานแบบอิสระสองทาง

เขียน \(\lambda=gA^2\). ด้วย \(d\Pi=d^3p/[(2\pi)^3 2p^0]\), quadratic interaction สร้างคู่ในสถานะ Born \(-i\int d\Pi_p d\Pi_q\,\widetilde V(p+q)a_p^\dagger a_q^\dagger|0\rangle/2\). Norm ให้ตัวประกอบ \(1/2\); massless two-body phase space เท่ากับ \(1/(8\pi)\) ที่ future timelike. คูณด้วย \(\omega\) สำหรับพลังงาน (ไม่ใช่ probability):
\[
W_\phi^{(2)}=\tfrac12\int w_1\dot V\,d^4x
=\frac1{16\pi}\int_{\omega>k}\frac{d^4K}{(2\pi)^4}\,\omega|\widetilde V(K)|^2.
\]
วิธีซ้ายใช้ \(\operatorname{Im}\log_R=-\pi\operatorname{sgn}(\omega)\) บน timelike; contact \(c_w\) ตกเป็นขอบเขตอินทิกรัลของ \(V^2\). วิธีขวานับอนุภาคปลายทาง; ไม่ใช้ 1-loop in-out stress แทน in-in stress. ถ้า \(b(p)\) เป็น positive-frequency amplitude ของ radial \(\chi\), ในกรอบคู่ timelike:
\[
\widetilde V(\omega,k)=\frac{g}{8\pi k}\int_{(\omega-k)/2}^{(\omega+k)/2} b(p)b(\omega-p)dp,
\quad b(p)=4\pi i A\widehat f_L(p).
\]
สำหรับ smooth nonzero radial packet จริงที่ integral จำกัด, limit \(k\to0\) คือ \(g b(\omega/2)^2/(8\pi)\); ความต่อเนื่องให้ spectral weight บน open set ไม่ใช่แค่เส้นวัดศูนย์. จึงตัดคำอ้าง “ไม่เสียพลังงานเลย” สำหรับคลาสนี้ที่อันดับสอง แม้จะไม่มีงานจากภายนอก. ไม่ใช้ผลนี้กับ plane-wave limit ที่ normalization เสีย, arbitrary nonradial cancellation, หรือ strong coupling.

คำนวณ **แรงถอยจริง** ที่อันดับเดียวกัน: \(r\delta\chi\) แก้ odd radial retarded equation ด้วย source \(rS\), \(S=g\chi_0 w_1\). เมื่อ \(u=t-r\) ที่ future null infinity, จาก 1+1 Green function (รวม image ที่ศูนย์),
\[
\delta f_{\rm out}'(u)=-\tfrac12\int_0^\infty dr\,r
   [S(u+r,r)-S(u-r,r)],\qquad
\Delta E_\chi=8\pi\int f_{\rm out,0}'(u)\delta f_{\rm out}'(u)du .
\]
ข้อหลังเป็น classical radiation flux variation ที่เก็บ cross term. ประเมินจาก \(w_1\) **ในพิกัดเวลา–รัศมี** ไม่ใส่ค่า spectral work ลงใน source. เทียบสูตรปิดของ Gaussian
\[
E_{\chi,0}=2\pi^{3/2}A^2/L,\qquad W_\phi^{(2)}L/\lambda^2=\tfrac{\sqrt{2\pi}}4\arcsin(1/3),
\]
และ Lorentzian \(W_\phi^{(2)}L/\lambda^2=\pi^2/64\). Gaussian มาจาก \(\int_0^\infty e^{-x^2/2}\operatorname{erf}(x/2)^2dx\) หลังสลับอินทิกรัล \(\omega,k\). เงื่อนไขปั๊มกลับมาเท่าพลังงานเดิมจึงผิดโดยกฎอนุรักษ์สำหรับพัลส์ radiating; ไม่ได้เพิ่มพลังงานจากการลบสุญญากาศ.

## 4. จุดลบและการเฉลี่ยที่ตัวรับ

ที่ศูนย์ของ Gaussian \(\dot\chi_0(t,0)=2A(1-(t/L)^2)e^{-t^2/(2L^2)}/L^2\), ดังนั้น pump \(T_{kk}^{(0)}=0\) ที่ \(t=\pm L\) เมื่อ \(k=(1,\mathbf n)\) normalized กับ observer. ใช้ Gaussian **time sample** ของความกว้าง RMS \(\sigma\) ใน proper time ของ inertial reference observer ที่ \(r=0\), ไม่ smear ตาม null geodesic. ปั๊มเฉลี่ยคำนวณด้วย Gaussian moments, ส่วน vacuum response ด้วย Hermite quadrature และ null derivative finite difference ที่ refine แยก. สังเกตว่าเปลี่ยน \(\mu L=1\) เป็น 2 โดย **ไม่** rematch ค่า local terms อาจเปลี่ยน sign; หากเพียงเปลี่ยน scheme กับระบบเดิมต้อง rematch \(RV,V^2\). หลักฐานเรื่อง conformal cone และ energy exchange สุทธิไม่ขึ้นกับการเลื่อน contact ที่อนุญาตนี้.

ใช้ free Minkowski vacuum เป็น noise **reference** แยกจาก full interacting noise. \(\langle D_k\phi(t)D_k\phi(t')\rangle=\int_0^\infty dp\,p^3e^{-ip(t-t'-i0)}/(3\pi^2)\) จาก angular average \(\langle(1-\cos\theta)^2\rangle=4/3\). Wick theorem ให้ spectrum ของ \(: (D_k\phi)^2:\) covariance ด้วย convolution \(\int_0^\omega p^3(\omega-p)^3dp=\omega^7/140\); normalized Gaussian มี
\[
\operatorname{Var}_{\rm vac}(T_{kk}[s])=\frac1{210\pi^4\sigma^8}.
\]
ไม่อ้างว่านี่เป็น noise law ของอุปกรณ์, QEI ของสนามที่ถูกขับ, หรือ lower bound ของ full noise; ใช้ตรวจสเกลเมื่อเอา mean ใส่ metric deterministic. [Fewster–Ford](https://doi.org/10.1103/PhysRevD.92.105008) อธิบายเหตุที่ต้อง smear และแยก distribution จากค่าเฉลี่ย.

### ผลที่รันและตรวจซ้ำ (\(L=1\) ในหน่วยอ้างอิง)

| การตรวจ | ผล |
|---|---:|
| สัมประสิทธิ์พลังงานคู่ Gaussian: สูตร / phase-space integral | 0.212961201500229 / 0.212961201500229 |
| สูญเสียพลังงานปั๊มจาก retarded recoil: กริดสุดท้าย | 0.212961201498473 |
| Relative defect ของงบพลังงาน | 8.25e-12 |
| ตัวอย่าง \(A=4,\lambda=0.02\): pump ขาเข้ากับพลังงานที่คู่รับ | 178.186496 / 8.51844806e-05 |
| สัดส่วนเสียพลังงาน / leading pair probability ที่ตัวอย่างนี้ | 4.7806e-07 / 4.8601e-05 |
| total sampled mean ที่ \(\sigma/L=0.00140\) และ \(0.00145\) ตามลำดับ | -5.0474412e-06 / +8.3726024e-06 |
| total mean / free vacuum RMS ที่ \(\sigma/L=0.001\) | -1.365257e-14 |

ในตัวอย่าง matching \(\mu L=1,c_w=c_T=0\), total ที่เฉลี่ยหมายถึง positive classical carrier บวก **เฉพาะ** quantum term \(O(g)\); ยังไม่ใช่ stress ที่แก้ครบทุกอันดับ. ใช้ \(\sigma/L=0.001\) ได้ mean -9.545638e-05, free-vacuum RMS 6.9918259e+09. ตัวเลขบอกความไวต่อช่วงเวลาและสเกล fluctuations ไม่ใช่ผลวัด ไม่ประมาณอัตราสำเร็จของ receiver จาก variance นี้. Gaussian weights มีหางไปทั้งสองด้าน จึงไม่ได้ใช้เป็นตัวตัดหน้าต่างก่อนเลือกบิต.

## 5. ด่านที่ยังไม่ตอบ และการทดสอบแบบตัด contact term

จุดถัดไปที่แยกได้ชัด: คำนวณ \(T^\phi_{\mu\nu}\) แบบ retarded **second Born** ในบริเวณ compact \(t-r>L\) ข้างต้น. ต้องเก็บทั้ง \(|\partial\phi_1|^2\) และ \(2\operatorname{Re}\langle\partial\phi_0\partial\phi_2\rangle\), ไม่แทนเพียง particle flux. ตรงบริเวณนี้ตัวขับตั้งต้นและอนุพันธ์เป็นศูนย์บนทรงกลมทั้งใบ; cross stress ของ \(\delta\chi\) และ local \(RV,V^2\) จึงไม่ปนที่ \(O(g^2)\) (มีการส่งพลังงานให้ pump ในบริเวณอื่นแล้ว). ถ้าได้ conserved target stress ที่ converged ให้ตรวจ
\[
C_{\hat\theta\hat\varphi\hat\theta\hat\varphi}^{(1)}
=2Gm/r^3-(8\pi G/3)(\rho-p_r+p_t),\qquad m=4\pi\int_0^r \rho(s)s^2ds
\]
ที่ fixed areal radius. สูตรนี้ให้ศูนย์สำหรับ \(P F\). เริ่มจุดทดสอบที่ \(t=2L,r=0.35L\) และตรวจ local Ward กับพลังงานออกที่วัดจากค่าสัมประสิทธิ์ข้างบน. ใช้ผลตัดสินว่าคุ้มพัฒนาต่อใน causal geometry ที่ใกล้ threshold จริงหรือคัดปั๊มนี้ ไม่ scale 1PM ให้หลุด validity แล้วเรียกการย้อนเวลา. โจทย์บิตยังต้องใช้บันทึกก่อนเลือกบนสถานีเดิมและรวมทุกผลลัพธ์ ไม่ใช่เตรียมคลื่นขาเข้าตามบิต.

[Verification](../../research-mission/closed-scalar-pump-verification/VERIFICATION.txt) · [Data](../../research-mission/closed-scalar-pump-verification/results.json) · [Primary screen](../../research-mission/closed-scalar-pump-verification/PRIMARY_SOURCES.md) · [Council](../../research-mission/closed-scalar-pump-verification/COUNCIL.md) · [PDF manifest](../../PAPER/closed-scalar-pump/MANIFEST.json)
