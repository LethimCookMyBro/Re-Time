# CHRONOS-X · FGM: เวลาเดินทางที่วัดจากสถานีจริงและฐานเทียบขาภายนอก

**ผล:** เรขาคณิต Weyl ของ Emparan–Teo ให้ฐานเทียบภายนอกแบบ exact สำหรับ **classical background** ของ Fu–Grado-White–Marolf (FGM) รวม conical deficits แต่ไม่ใช่เมตริกที่เปิดคอแล้ว. FGM แสดงทางผ่านชั่วคราวของ test ray ที่จับเวลาถูก โดย \(t_{\min}=d+O(\log d)\) ในลิมิตที่กำหนด; ไม่ได้คำนวณอันดับของการมาถึงที่สถานีรัศมีจำกัดเทียบกับทางภายนอกที่เร็วที่สุด และไม่ได้ให้กลไกส่งบิตสู่อดีต

## 1. เมตริกภายนอก exact และแรงค้ำที่ถูกสาขา

แหล่ง: [FGM arXiv:1908.03273v2 PDF §§2–4](https://arxiv.org/pdf/1908.03273v2) ชี้ไปที่ [Emparan–Teo arXiv:hep-th/0104206v3 PDF §§2–4, Eqs. (15)–(23), (27)–(33)](https://arxiv.org/pdf/hep-th/0104206v3); ตัวเลขสมการใน arXiv HTML ไม่ตรงกับ PDF. ใช้ \(c_{\mathrm{light}}=\hbar=1\), และพารามิเตอร์มวล/ประจุของเมตริกในหน่วยความยาว. ตัวแปร \(a,b\) ต่อไปนี้คือ \(\kappa_+,\kappa_-\) **ใน Emparan–Teo** ไม่ใช่ surface gravities \(\kappa_\pm\) ของ FGM. เลือก \(0<b<m<a\) สำหรับคู่ประจุตรงข้ามที่แยกและ nonextremal. Rods ของ event horizons อยู่บน \(\rho=0\) ที่ \(|z-a|\le b\) และ \(|z+a|\le b\); \(2a\) เป็นระยะพิกัดศูนย์กลาง rod ไม่ใช่ระยะ proper. Maxwell duality \(F_{\mathrm{mag}}={}^\star F_{\mathrm{el}}\) เปลี่ยนพาหะเป็นแม่เหล็กโดยไม่เปลี่ยน stress tensor หรือเมตริก; เลือก orientation ให้ฟลักซ์ผ่านสองปากมีเครื่องหมายตรงข้าม.

\[
\begin{aligned}
ds_0^2&=-f\,dt^2+f^{-1}\!\left[e^{2\gamma}(d\rho^2+dz^2)+\rho^2d\phi^2\right],\qquad f\to1,\quad\phi\sim\phi+2\pi,\\
R_\pm&=\sqrt{\rho^2+(z\pm(a+b))^2},\qquad r_\pm=\sqrt{\rho^2+(z\pm(a-b))^2},\\
R_s&=R_++R_-,\quad R_d=R_+-R_-,\quad r_s=r_++r_-,\quad r_d=r_+-r_-,\\
D&=a^2-b^2,\quad E=a^2-m^2,\quad L=(ab)^2,\quad P=\sqrt{E(m^2-b^2)} .
\end{aligned}
\]

\[
\begin{aligned}
\mathcal A={}&-R_d r_d[(a^2+b^2)(m^4+L)-4m^2L]\\
 &-2D(R_+R_-+r_+r_-)(m^4-L)+DR_s r_s(m^4+L),\\
\mathcal B={}&4mDab[(R_s+r_s)ab-(R_s-r_s)m^2],\\
\mathcal C={}&4Pab[(R_d+r_d)Eb-(R_d-r_d)(b^2-m^2)a],\\
\mathcal S={}&\mathcal A^2-\mathcal B^2+\mathcal C^2,\qquad
f=\frac{\mathcal S}{(\mathcal A+\mathcal B)^2},\qquad
e^{2\gamma}=\frac{\mathcal S}{K_0R_+R_-r_+r_-}.
\end{aligned}
\]

Electric seed convention คือ \(A_t=-\mathcal C/(\mathcal A+\mathcal B)\); ด้วย \(\Delta\phi=2\pi\), ค่าขนาดฟลักซ์ประจุแม่เหล็กคือ \(P/(a-m)\), ไม่ใช่ parameter \(q\) ในบทความ. ข้อสังเกต: \(r_\pm(\rho,z)\) ในชุดสมการนี้เป็นระยะยูคลิดถึง rod endpoints **ไม่ใช่** รัศมี RN \(r_\pm^{\rm RN}\).

บนชิ้นแกนที่ไม่ใช่ horizon, opening factor \(\alpha=e^{-\gamma_0}=1-\delta/(2\pi)\) กำหนด deficit. จาก Emparan–Teo (21)–(23),

\[
\alpha_{\rm in}=\frac{\sqrt{K_0}}{8b^2E^2},\qquad
\alpha_{\rm out}=\frac{\sqrt{K_0}}{8a^2b^2D}
=\frac{\alpha_{\rm in}}{\mathcal D},\qquad
\mathcal D=\frac{a^2D}{E^2}>1 .
\]

ให้ \(\sqrt{K_0}=8b^2E^2\alpha_{\rm in}\) และ \(0<\alpha_{\rm in}<1\) เพื่อแทน compact string บน gap และสตริงที่ดึงออกไปอนันต์. ใน ideal zero-width description, \(\delta=8\pi G\mu_{\rm tot}\); จึงมี \(\mu_{\rm out}>\mu_{\rm in}\). ถ้า \(\alpha_{\rm in}=1\) จะเหลือสตริงภายนอกแต่ไม่มี classical deficit ของ compact string. สาขาที่ Emparan–Teo ใช้คำนวณค่าตัวอย่าง (\(\alpha_{\rm out}=1\)) มี **strut** ในช่องกลางและไม่ใช่แรงค้ำแบบ FGM. การเปลี่ยน \(K_0\) ที่ \(\Delta\phi=2\pi\) คง \(f\) แต่เปลี่ยน \(e^\gamma\) และเวลาบินใน meridional plane ด้วย factor เดียว \(s=\mathcal D/\alpha_{\rm in}\) เทียบสาขา strut. พื้นที่ horizon และ inverse Hawking temperature \(\beta\) จึงคูณ \(s\) เช่นกัน; normalized surface gravity คือ

\[
\kappa_H=\frac{2\pi}{\beta}
=\frac{\alpha_{\rm in}b(a-m)^2}{a(a-b)(m+b)^2}.
\]

ณ อนันต์ spatial metric เข้าใกล้ \(s^2(d\rho^2+dz^2)+\rho^2d\phi^2\), หรือเมื่อ rescale \((\rho,z)\) ด้วย \(s\), เหลือ cone factor \(\alpha_{\rm out}=1/s\). จุดที่ใช้เป็นสถานีต้องมี \(f>0\) และอยู่นอกแกนสตริงหรือระบุแบบจำลอง core; ห้ามแทน deficit ทั้งสองด้วย flat chords ในพิกัด Weyl เดิม

## 2. นาฬิกาที่ worldtube และขอบสำหรับทางภายนอก

เลือกผิวปิด \(\Sigma_A,\Sigma_B\) รอบ rods เช่น coordinate spheres ที่สมมาตรซ้ายขวาและไม่ซ้อนกัน; ให้ \(\mathcal W_i=\mathbb R_t\times\Sigma_i\), และตรึง station \(p_i\in\Sigma_i\) ที่ไม่อยู่บนแกน. ไม่ใช้ค่า \(f\) ร่วมทั้งผิว: สำหรับ stationary worldline ที่ \(p_i\) มี \(d\tau_i=\sqrt{f(p_i)}\,dt\). ตรึง epoch และ \(t\) ร่วมจาก Killing time ของ exterior; สำหรับคู่สถานีสะท้อนกัน \(f_A=f_B\). ถ้าเวลาจากนาฬิกาคนละเรือนไม่ได้ calibrate ให้เปรียบเทียบ arrival difference ที่สถานีเดียวหรือ loop บนนาฬิกา A เรือนเดียว. ส่วนต่างเวลาบนนาฬิกาหลังกลับ A คือ \(\sqrt{f(p_A)}\,\Delta t_{\rm loop}\), มีเครื่องหมายเดียวกัน

การแยก \(ds_0^2=f(-dt^2+d\ell_{\rm opt}^2)\) ให้ optical length

\[
d\ell_{\rm opt}^2=f^{-2}[e^{2\gamma}(d\rho^2+dz^2)+\rho^2d\phi^2],\qquad
T_{\rm ext}=\inf_{\Gamma:p_A\to p_B}\int_\Gamma d\ell_{\rm opt}.
\]

infimum นี้ใช้กับ domain แล้วแต่โจทย์ เช่น exterior ทั้งหมดที่ไม่ข้าม horizon หรือ exterior ที่ไม่เข้าไปใน worldtubes หลังปล่อย/ก่อนรับ. ถ้าตัด tubes เพื่อ matching แต่ต้องการ fastest path ใน exterior จริง ต้องตรวจด้วยว่าการตัดไม่ได้ลบทางคู่แข่งที่เร็วกว่า. สำหรับแกนที่ถือเป็น defect singular ให้หาขอบบนจากเส้นที่มี clearance; การใช้ completion ของ ideal cone เป็น relaxation ให้ขอบล่างได้ แต่ ray ผ่า core ไม่ได้เป็นเส้นทางกายภาพที่พิสูจน์แล้ว

ใน domain แกนสมมาตรและปลายที่ \(\phi\) เดียวกัน การลบ angular motion ไม่เพิ่ม length และไม่ชน constraint เชิงมุมใหม่ จึงหา infimum ใน \((\rho,z)\) ด้วยน้ำหนัก \(n=e^\gamma/f\). ช่วงแกนปลอด horizon มี meridional index limit \(1/(\alpha f)\) ไม่ขึ้นกับว่าเราตามเข้าใกล้แกนจากทิศใด; deficit ยังอยู่ใน \(n\) และ angular term. ปลายต่าง azimuth ต้องคง angular term, period จริง และพิจารณา winding/เส้นใกล้แกน ไม่ใช้ meridional value เป็นขอบบน.

- **Upper:** ใช้ quadrature ของเส้นที่ตรวจว่าอยู่ใน domain, \(U_\Gamma=\int_\Gamma n\sqrt{d\rho^2+dz^2}\). ใช้เส้นตรงที่ไม่ตัด tubes/แกน แล้วเปรียบเทียบ polyline หรือเส้นโค้งที่ถอยจาก potential wells. การทดลองเส้นทางให้ upper เท่านั้น.
- **Lower:** ใช้ \(L=\int_{z_A}^{z_B}\inf_{\rho:(\rho,z)\in\mathcal D_{\rm ext}} n(\rho,z)\,dz\) เมื่อ \(z_A<z_B\) เพราะทุก path ต้องข้ามทุก \(z\)-slice (การย้อนแนวไม่ช่วย). หรือสร้าง continuous piecewise Lipschitz \(u\) ให้ \(\|\nabla u\|_{\rm Euclid}\le n\) ทุก cell; \(u(p_B)-u(p_A)\le T_{\rm ext}\). ทวน inequality ด้วย directed interval bounds ของ \(n\); ค่าจาก fast marching หรือ sampling อย่างเดียวไม่ใช่ lower certificate. ใน unbounded domain ใช้ collar ทึบรอบปัญหา: ให้เส้นที่ออกแล้วกลับต้องจ่ายอย่างน้อย \(2w\,\inf_{\rm collar} n\) สำหรับความหนาพิกัด \(w\) และเพิ่ม collar จนค่านี้มากกว่า candidate upper. จากนั้น certify lower ในขอบเขตที่ล้อม โดยปิดช่องตามขอบ/rod/core ทั้งหมด.
- **Near-chord check:** วางสถานีสมมาตร \((\rho_s,\pm Z_s,\phi_0)\) และเปรียบเทียบ \(\rho(z)=\rho_s\) กับ \(\rho(z)=\rho_s+H[1-(z/Z_s)^2]\) สำหรับ \(H\ge0\), ซึ่งใช้ endpoints และเวลาออกเดียวกัน. ทดสอบ \(H\) และ clearance ก่อน refine; คำนวณ bracket \([L,U]\) ที่แคบกว่าผลต่างที่จะตัดสิน. หากต้อง upper แบบรับรองเชิงตัวเลข ให้แทนค่าปริพันธ์ด้วย enclosure ไม่ใช่ค่ากลาง Simpson.

**ทดสอบแล้ว (static optical quadrature เท่านั้น):** ใช้ \((m,a,b,\alpha_{\rm in})=(1,100,0.8,0.999)\), \(\rho_s=1,Z_s=97,\phi_0=0\), วัดในหน่วย \(m\) และใช้เส้นนอก coordinate tubes รัศมี \(\sqrt{10}\) รอบศูนย์ rod. ด้วย Python standard library, composite Simpson ที่ 4096/8192 panels ให้ค่า \(H=0: 212.237659918/212.237659906\), \(H=1: 212.236645930/212.236645917\). ทำซ้ำโดยอินทิเกรต \(n(1+H[1-(z/97)^2],z)\operatorname{hypot}(1,2Hz/97^2)\) ช่วง \([-97,97]\); station lapse \(\sqrt f=0.731752229\). จุดตัวอย่างควรให้ \(f(0,0)=0.9607881580237231\), \(e^{\gamma(0,0)}=1.001001001001001\), และ \(f,e^\gamma\) ต้องคู่ใน \(z\). ตัวเลขชี้ว่าเส้นตรงไม่ใช่คำตอบที่ควรสมมติ แต่ยังไม่ใช่ certified optimum หรือการเปรียบเทียบกับทางผ่านคอจริง.

**Axis calibration ที่ตรวจแยกได้:** กำหนด \(p=(a+b)^2,\ q=(a-b)^2,\ j=D(a+m)/(a-m)\). บน gap \(|z|<a-b\),

\[
f_0(z)=\frac{(p-z^2)(q-z^2)}{(j-z^2)^2},\quad
d\ell_{\rm spatial}=\frac{dz}{\alpha_{\rm in}\sqrt{f_0}},\quad
X(z)=\frac{1}{\alpha_{\rm in}}\left[
z+\frac{(j-q)^2}{p-q}\frac{\operatorname{atanh}(z/(a-b))}{a-b}
-\frac{(j-p)^2}{p-q}\frac{\operatorname{atanh}(z/(a+b))}{a+b}\right].
\]

\(X'=1/(\alpha_{\rm in}f_0)\) ตรงกับ induced conformal tortoise บน classical string segment; FGM (2.1) ใช้ spatial coordinate \(dx=dz/\alpha_{\rm in}\) บนช่วงนี้โดยต่างกันได้ที่ค่าตั้งต้น. ใกล้ inner rod, สัมประสิทธิ์ของ divergence แบบ \(-\ln(a-b-|z|)\) ใน \(|X|\) เท่ากับ \(1/(2\kappa_H)\). ใน fixture, \(X(97)-X(-97)=212.417244298\) เทียบ Simpson \(212.417244300\) (exit 0 พร้อม assertions ของ axis formula, mirror symmetry และ deficit factors). ปลายบนแกนเป็นคนละจุดกับ quadratic/chord ที่ \(\rho_s=1\), จึงไม่นำค่านี้ไปตัดสินว่าเส้นใดเร็วกว่า

## 3. สิ่งที่ FGM คำนวณ และการจับคู่กับการส่ง/รับที่รัศมีจำกัด

[FGM PDF (2.20)–(2.21), (3.3), (3.6)–(3.9), (3.13)–(3.17)](https://arxiv.org/pdf/1908.03273v2#page=12) ใช้ stationary two-fold cover เพื่อคำนวณ quantum state ของ quotient. Classical exterior ด้านเดียวกันคือ metric ข้างต้น; quotient และ backreaction ไม่ให้ stationary Killing symmetry **ทั่ว** geometry. Near-horizon approximation เป็น RN ชั้นนำใน regime \(d\gg r_+\) และ neglects small conical corrections ในการตอบสนองรอบ horizon. Integrated worldsheet null stress ใน normalization ของ paper คือ \(-c_{\rm ws}\kappa e^{-\kappa x_{*0}}/16\), \(c_{\rm ws}=2N\), \(x_{*0}=d/2+\text{logs}\) ใน normalization ที่จับคู่แล้ว. ใน leading horizon perturbation \(\Delta V=-[2g_{UV}(V=0)]^{-1}\int h_{UU}dU<0\); ใส่ \(\Delta V=0\) จะไม่เหลือ ray ที่เข้าแล้วออกอีกปาก. การนำ worldsheet stress ไปใช้เป็น 4D source ต้องระบุ transverse area normalization: \(\delta_{\rm area}=\delta_\Omega/r_+^2\) บน round horizon, หรือใช้ normalized core profile. ไม่ดึงค่า dimensionful opening จาก (3.17) โดยข้ามขั้นนี้; ค่าที่ใช้กับ logarithm คือ \(w=-\kappa\Delta V\) ไม่มีหน่วย.

ใน orientation ไปอนาคตของ exterior ทั้งสองสถานี ให้ \(V_{\rm in}>0\), \(V_{\rm out}=V_{\rm in}+\Delta V<0\); \(V_{\rm in}=\kappa^{-1}e^{\kappa v_{\rm in}}\), \(V_{\rm out}=-\kappa^{-1}e^{-\kappa v_{\rm out}}\). เมื่อ \(\zeta=\kappa V_{\rm in}\) มี \(0<\zeta<w\),

\[
v_{\rm out}-v_{\rm in}=-\kappa^{-1}\ln[\zeta(w-\zeta)],\qquad
\min(v_{\rm out}-v_{\rm in})=-2\kappa^{-1}\ln(w/2).
\]

ภาวะสมมาตรให้ \(V_{\rm in}=-\Delta V/2\) และ \(V_{\rm out}=+\Delta V/2\); ใน PDF (3.9) อาร์กิวเมนต์ของ \(v_{\rm out}\) พิมพ์เครื่องหมายสลับเมื่อเทียบกับประโยคก่อนสมการ แต่ผล logarithm ท้ายสมการถูกตาม (3.3). \(v_{\rm out}-v_{\rm in}\) เป็น EF transit convention ที่ FGM นิยามเทียบกับ reference ultrastatic gluing และ Minkowski distance \(d\), ไม่ใช่ finite-tube clock difference โดยตรง.

ถ้าขา access เป็น radial/axis rays ใน matched static charts และให้ \(s_A,s_B\) เป็นค่าของ outward tortoise ที่ stations ใน normalization **เดียวกัน** กับ \(V,\Delta V\), ใช้ \(v_{\rm in}=t_A+s_A,\ v_{\rm out}=t_B-s_B\). ดังนั้น
\[
T_{\rm wh}^{\rm tube}(\zeta)=s_A+s_B-\kappa^{-1}\ln[\zeta(w-\zeta)].
\]
ค่าคงที่ของ tortoise และ affine scale ต้อง match พร้อมกัน; ห้ามเลื่อน \(s_i\) แยกแล้วถือ \(w\) คงเดิม. สำหรับขาไม่ radial, ใช้ ray endpoint maps จาก \(\mathcal W_i\) ไปยัง surfaces ใกล้ horizon และกลับ แทนการใช้ scalar \(s_i\) ของแกน. ใช้ \(X\) เป็นการตรวจ transport บน string segment ไม่ใช่การอนุมัติยิงสัญญาณที่ core. Source ที่เหมาะกับการนำ opening มาใช้ต้องให้ \(w\) และ error bound ใน normalization เดียวกัน ณ มุมที่สอดคล้องกับ stations

## 4. เกณฑ์แยก shortcut ออกจาก past-bit

- **Classical exterior:** \(t\) เป็น time function ใน static domain \(f>0\), \(T_{\rm ext}>0\) สำหรับสถานีต่างจุด (ยึด physical exterior). สตริง conical ไม่ได้ใส่ time twist. ห้ามสรุปเพียงข้อนี้เป็นข้อพิสูจน์ global causality ของ full perturbed geometry ที่ FGM ไม่ได้แก้.
- **Perturbed one-way comparison:** เทียบ A emission event เดียวกันและสถานี B เรือนเดียวกัน. ให้ \(I_{\rm wh},I_{\rm ext}\) เป็น intervals ที่รวม matching, ray, metric และ clock errors ที่ประกาศแล้ว; จะยืนยันว่าเร็วกว่าเมื่อ \(\sup I_{\rm wh}<\inf I_{\rm ext}\), และตัดเส้นนี้ว่าไม่เร็วกว่าเมื่อ \(\inf I_{\rm wh}>\sup I_{\rm ext}\). ทับกัน = ยังไม่ตัดสิน. ไม่ใช้ \(d\), positive Shapiro delay, axis integral หรือสมมติฐานว่าทางไกลสุดเป็นตัวแทน finite baseline. [FGM §4 fn. 8](https://arxiv.org/pdf/1908.03273v2#page=17) อธิบายว่าการใช้ asymptotic fastest-curve argument ใน \(D=4\) ไม่ให้ local numerical bound เพราะ infrared Shapiro logarithm.
- **Past-bit loop:** ต้องถอดบิตกลับมาที่ station A ก่อนเหตุการณ์ที่ A เลือกบิต: \(\Delta\tau_A<0\) รวม last indispensable feature, processing, actual return path และ receiver delay; การชนะทางภายนอกเที่ยวเดียวหรือ \(\Delta V<0\) ไม่พอ. ใน controlled regime ของ FGM (fixed \(\kappa>0\), large \(d\), access ที่สถานี fixed local radius, matched \(s_i\) bounded, \(w\) เล็กแบบ exponential) ค่า \(T_{\rm wh,min}^{\rm tube}=d+O(\log d)+s_A+s_B>0\) เมื่อ \(d\) ใหญ่พอ, และขากลับ static ใช้เวลาบวก จึงไม่มี past-return ใน stationary/test-ray model นี้. การเร่งปากหรือใส่ clock offset ไม่ได้สร้าง time advance ใน same-geometry front map โดยอัตโนมัติ.
- **ขอบเขตที่จะเปลี่ยนข้อสรุป:** FGM §2 รับ \(\mu r_0^2\gg1\) (จริง ๆ มี log ของการ coarse-grain) และ \(NG\mu\ll1\) พร้อม \(N\) มากพอเทียบ fluctuations; horizon opening ใช้ first order, timed launch และ signal backreaction เล็กกว่าช่องที่เปราะบาง. ใช้ finite-core angular stress/response ก่อนนำ \(\theta=0\) ที่ Green function diverges มา optimize; ใกล้ extremality ที่ backreaction โตห้าม extrapolate linear map. §4 ระบุว่าไม่ได้คำนวณ backreacted metric ทั้งหมด. หากจะเปรียบเทียบที่ระดับผลต่างเล็ก ต้องมี bounds ของ perturbed exterior cones ใน gauge/worldtubes เดียวกัน ไม่ถือว่า classical baseline exact สำหรับ physical return. ขั้นที่ตัดสินต่อได้คือ certify \([L,U]\) จาก optical geometry, match finite-radius \(w\) และ pulse/receiver fronts ใน quantum-perturbed geometry เดียวกัน, แล้ววัดลำดับบน proper clock A จากสอง branches ที่เลือกบิตหลัง common precursor เดียวกัน.

ยังไม่ได้รับรอง global minimum เชิงตัวเลข, source matching ของสตริงที่มี core, หรือ backreaction ของ signal/drive; ตัวเลขตัวอย่างเป็นเครื่องตรวจสูตรและ candidate paths ของ classical geometry เท่านั้น.

