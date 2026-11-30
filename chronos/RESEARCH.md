# CHRONOS — หลักฐานต้นฉบับ กรอบคณิตศาสตร์ และการตรวจความใหม่

วันที่ตรวจแหล่ง: 30 พฤศจิกายน 2026 (JST) · สถานะ: งานวิจัยเชิงวิเคราะห์และต้นแบบคำนวณ ไม่ใช่รายงานการสร้างเครื่องย้อนเวลา  
ฐานเดิม: [Literature Review](../literature_review_time_travel.md) · แฟ้มงานอ่าน: [PAPER manifest](../PAPER/CHRONOS_PDF_MANIFEST.md)

## 1. ข้อค้นพบในรอบนี้

1. **Mathematically Established — ภายใน toy map:** กรณี 0.8c เป็นเวลา 225 s ให้ clock deficit 90 s ถ้า A พักในกรอบภายนอกและ B เคลื่อนที่ด้วย speed คงที่ในช่วงอุดมคติ; เมื่อตรึง delay คอ 2 s และเวลาเดินทางภายนอก 75 s ผลคือ **กลับถึง A ก่อนออก 13 s** ตามนาฬิกา A ในแบบจำลอง ไม่ได้พิสูจน์ว่าปาก B มี trajectory การเร่ง/แรงพยุงตามนี้ หรือว่ามีเมตริกประกบทั้งระบบที่สอดคล้อง
2. **Mathematically Established — benchmark Schwarzschild surgery:** สำหรับคอสถิตสมมาตรสองฝั่ง ค่า shell mass ลบมีขนาดเข้าใกล้ศูนย์เมื่อ $a\downarrow2M$ แต่ตัวชี้วัด affine ที่ normalize ด้วย Killing energy ไม่เข้าใกล้ศูนย์; นอกจากนี้ pressure diverges และ null transit จากสถานีคงที่ diverges logarithmically ไปพร้อมกัน ดังนั้นการลด shell-mass proxy ชนกับ optical delay และ radial null-energy debt แม้ยังไม่ใส่ QFT
3. **Mathematically Established — benchmark เดียวกัน:** เลือก local barotropic slope $0\leq\eta\leq1$ แล้วสมการ radial linearization ไม่ให้จุดสมดุลเสถียรที่ $a>2M$ เลย การจำกัด $\eta$ ในช่วงนี้เป็นตัวกรองที่ตั้งไว้อย่างชัดเจน ไม่ใช่ข้อสรุปว่า EoS ทุกแบบต้องอยู่ในช่วงนี้ และไม่ใช่ข้อห้ามสากล [Poisson & Visser 1995, Eqs. 27–36](https://arxiv.org/html/gr-qc/9506083).
4. **Theoretically Hypothesized — คำถามต่อยอด:** เมื่อบังคับให้ causal return map, throat conservation และสมการสนามใช้เรขาคณิตชุดเดียวกัน ขอบที่ทำให้ time gap เป็นบวกอาจไม่ทับบริเวณที่ lapse, curvature, null energy และเสถียรภาพยังยอมรับได้ แยกการทดสอบเป็นชั้น ไม่ใช่เปลี่ยน parameter อิสระแต่ละตัวแล้วเรียกผลรวมว่า spacetime solution

## 2. Temporal budget ในรูป event map

### 2.1 นาฬิกาปากและเส้นทาง

ใช้ลายเซ็น $(-,+,+,+)$ ให้ $t$ เป็น coordinate time บนโดเมนภายนอก และ $C_A(t),C_B(t)$ เป็นเวลาเฉพาะสะสมของปาก A/B โดย fix ศูนย์นาฬิกาและความสัมพันธ์ของการประกบไว้ก่อน ทั้งคู่เพิ่มตาม $t$ บนสาขาที่พิจารณา เลือกออกจาก **A ผ่านภายนอกไป B แล้วข้ามคอกลับ A**:

- $t_0$ คือเวลาออกจาก A; $E_u(t_0)$ คือเวลาเข้าถึง B ตามเส้นภายนอกที่เลือก
- $H_{BA}(s)$ คือเวลาเฉพาะบน A ณ ตอนออกจากคอถ้าเข้าปาก B ณ เวลาเฉพาะ $s$; ต้องระบุว่าปากเปิดและค่าอยู่ในโดเมนที่นิยามไว้
- $F_u(t_0)=C_A^{-1}(H_{BA}(C_B(E_u(t_0))))$ คือพิกัดเวลากลับถึง A; ผลที่มีความหมายบน **เส้นโลกเดียว** คือ $\mathcal B_A=C_A(t_0)-C_A(F_u(t_0))$ ไม่ใช่การลบนาฬิกาคนละตำแหน่งโดยไม่กำหนดการเทียบ
- แบบจำลองนาฬิกาคู่กำหนด $H_{BA}(s)=s+d_\mathrm{int}$; $d_\mathrm{int}$ เป็น **ความล่าช้าในพารามิเตอร์การจับคู่ของปาก** ไม่ใช่ proper time ของนักเดินทางภายในคอ เว้นแต่จะแสดงความสัมพันธ์ของ lapse หรือ clock rate ออกมา แบบจำลองเต็มต้องได้ $H_{BA}$ จากการวิ่งของเส้น causal ผ่านเมตริกที่ประกบแล้ว [Morris–Thorne–Yurtsever 1988, Fig. 1 and conversion section](https://authors.library.caltech.edu/records/m644f-tbz27), [Novikov 1989, §2](https://www.jetp.ras.ru/cgi-bin/dn/e_068_03_0439.pdf).

หลังเตรียม offset ให้ A,B อยู่นิ่งเทียบกันใน flat exterior ที่ $C_A(t)=t$ และ $C_B(t)=t-\Delta$, ปากห่างกัน $L$ และเดินทางตรงด้วย $0<u<c$ จะได้

$$
E_u=t_0+L/u,\quad F_u=t_0+L/u+d_\mathrm{int}-\Delta,\quad
\mathcal B_A=\Delta-d_\mathrm{int}-L/u .
$$

การบัญชีตามเหตุการณ์หนึ่งชุด ($t_0=300$ s ให้ทั้งการออกเดินทางและการกลับอยู่หลังการเตรียมซึ่งสิ้นสุดที่ $T=225$ s): **A ออก $t=300$ → B ถึง $t=375$, นาฬิกา B อ่าน $285$ → A ออกคอ $t=287$ → รอที่ A ถึง $300$ เพื่อปิดลูป**. การรออนุญาตให้ปิดเส้น timelike ได้ในกรอบที่เส้นข้ามคอเป็น timelike และต่อทิศชี้อนาคตจริง ส่วนเทอม offset กลับเครื่องหมายเมื่อสลับทิศคอใน affine แบบสมมาตร และต้องตรวจว่าช่วงเวลาที่ใช้ทั้ง B เข้าและ A ออกอยู่ในโดเมนของการประกบ

**กรณีฐานให้เพียง $L/u=75$ s ไม่ได้ให้ $L$ และ $u$ แยกกัน** จึงไม่มีค่าขอบ null ที่เป็นเอกลักษณ์จากข้อมูลโจทย์อย่างเดียว ต้นแบบระบุเพิ่ม $u=0.8c$ และ $L/c=60$ s พร้อมแยก delay ผ่านคอของนักเดินทาง 2 s ออกจาก toy null delay 1 s จึงได้ขอบ null แบบจุดปาก $61$ s และ null margin $29$ s; ตัวเลขสองค่านี้เป็นผลจากสมมติฐานเพิ่มเติม ไม่ใช่ผลที่โจทย์เดิมกำหนดโดยลำพัง. หากต้องการให้ B ไปกลับ/หยุดในเวลาจำกัดและจบที่ระยะ $L$ ให้รวมช่วงเร่งและกำหนด worldline จริง ([รายละเอียดการทดลอง](EXPERIMENTS.md)).

### 2.2 ความเร็ว/แรงโน้มถ่วง/การเร่ง

ใน Minkowski $\Delta=C_A(T)-C_B(T)=\int_0^T[1-\sqrt{1-v_B^2(t)/c^2}]dt$ เมื่อ A พักและเริ่มนาฬิกาพร้อมกัน วัดจากเส้นโลก ไม่ใช่ตัวแปร acceleration แยก; หากเร่งแกนเดียวให้ rapidity $\varphi(\tau_B)=\varphi_0+\int a_\mathrm{proper}d\tau_B/c$, $dt/d\tau_B=\cosh\varphi$, $dx/d\tau_B=c\sinh\varphi$, แล้วแก้ constraints ที่จุดเริ่ม/ปลายพร้อมกัน วงเวลาของนาฬิกาเป็นผลของเส้นทางทั้งหมด ไม่ได้เกิดจากการเร่งชั่วขณะโดยตัวมันเอง [Novikov 1989](https://www.jetp.ras.ru/cgi-bin/dn/e_068_03_0439.pdf); เวลาผ่านตามเส้นโลกต่างกันตรวจด้วยนาฬิกาจริงได้ [Hafele–Keating 1972](https://pubmed.ncbi.nlm.nih.gov/17779918/).

โดยทั่วไปใช้ $c=1$ ในสูตรเมตริกต่อไป ให้ $x^\mu_t=dx^\mu/dt$ และเขียน ADM:

$$
\dot C_i=\sqrt{-g_{\mu\nu}x^\mu_t x^\nu_t}
=\sqrt{\alpha^2-\gamma_{jk}(\dot x^j+\beta^j)(\dot x^k+\beta^k)}.
$$

กรณี static และไม่มี shift จะได้ $\dot C_i=N(x_i)\sqrt{1-v_\mathrm{local}^2}$, $N=\sqrt{-g_{tt}}$. ขีดจำกัดสนามอ่อน $g_{tt}\simeq-(1+2\Phi/c^2)$ ให้ $d\tau/dt\simeq1+\Phi/c^2-v^2/(2c^2)$, ไม่ใช่การบวกเทอม strong GR กับ SR ตามอำเภอใจ; ความต่างนาฬิกาที่ต่างศักย์มีหลักฐานตรงจาก [Bothwell et al., Nature 602, 420–424 (2022)](https://www.nature.com/articles/s41586-021-04349-7). ผลดังกล่าวไม่รองรับ handle หรือ CTC ในธรรมชาติ การทำ offset ด้วยแรงโน้มถ่วงต้องคำนวณ delay ภายนอกและภายในใหม่ด้วย [Frolov–Krtouš–Zelnikov 2023](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.108.024034).

### 2.3 เส้นทางเร็วที่สุดและขอบของ toy topology

ใน Minkowski ภายนอกไม่มีสิ่งกีดขวาง first light interception แก้ $c(t_1-t_0)=\|x_B(t_1)-x_A(t_0)\|$ กับ $t_1\ge t_0$. สำหรับ B timelike, ฟังก์ชันด้านซ้ายลบด้านขวาเพิ่มอย่างเคร่งครัด (จาก triangle inequality และ $|\dot x_B|<c$); ถ้าตัดศูนย์ในโดเมนจึงมีคำตอบเดียว อยู่ปลายโดเมนยังต้องเช็กว่าปากเปิด สำหรับ $u<c$ ไม่รับประกันความเป็นเอกลักษณ์ถ้า B มี speed เกิน $u$. เมื่อเริ่มจากลำดับเส้นทางกว้างขึ้น ให้ $F_*(t)=\inf_{\gamma\in\mathcal P(t)}t_\mathrm{return}[\gamma]$ โดย $\mathcal P(t)$ เป็นเซตเส้น causal ที่กำหนดไว้จริง (เปิดทั้งปาก, เลือกทิศคอ, topology และจำนวนรอบตามโจทย์) ถ้าเซตว่างให้สถานะ no reachable route ไม่ใช่ $F_*=0$. การคำนวณทีละ leg แล้วประกอบได้ถ้าโครงสร้าง “มาก่อนรอได้” และจุดเริ่ม leg หลังที่เร็วสุดใช้ได้; กรณีมี time windows หรือเส้นทางอาศัยสถานะ ต้อง optimize เหตุการณ์ร่วมกัน

- $F_*(t)<t$ **ในคลาสที่นิยาม** แปลว่ามีเส้น causal กลับมาถึง A ก่อน; การรอไปหน้าเป็น timelike และ push-up ใน Lorentzian spacetime ที่ต่อได้ดีให้ CTC (หรือใน toy ให้ป้ายกำกับเป็นพยานเชิงแบบจำลอง) ถ้า $F_*=t$ ต้องมีเส้น causal บรรลุค่า infimum จึงเรียก closed causal candidate ได้ และกรณีขอบเส้นเดียวไม่ได้ให้ผิว chronology horizon เต็ม
- $F_*>t$ ปฏิเสธลูปเฉพาะคลาสที่ optimize; การไม่มีลูปสำหรับเส้นที่เลือกหนึ่งเส้นไม่ได้ปฏิเสธทุกเส้น และผลบนเส้นโลก A ไม่สร้าง $H^+(S)$ ให้เอง
- ใน static GR ที่ $N>0$ ไม่มี shift, เวลา null ข้ามเส้นเชิงพื้นที่ $\Gamma$ คือ $t_\mathrm{opt}=\int_\Gamma\sqrt{h_{ij}dx^i dx^j}/(cN)$; ใช้ infimum บนเส้นที่ต่อจุดสิ้นสุดจริง โดย $N$ reference เดียวกันกับนาฬิกาที่นำไปเทียบ สำหรับ dynamic geometry ให้ solve null geodesic/ray shooting; stationary ที่มี shift ต้องใช้ optical functional ที่รวม shift ไม่ใช่ใช้สูตร static ตรง ๆ [Gao & Wald 2000](https://arxiv.org/abs/gr-qc/0007021) เป็นทฤษฎีบท time delay ภายใต้เงื่อนไขของงาน ไม่ใช่คำจำกัดความแทนทุก geometry

**เหตุถึงดัชนี return-map ที่ทดสอบได้:** บน smooth branch ที่บรรลุค่า $F_*$ ถ้า $F_*(t_c)=t_c$ แล้ว $m=F_*'(t_c)$ คงเดิมภายใต้ $t\mapsto h(t)$ ที่ smooth/increasing เนื่องจากอนุพันธ์ของ conjugacy คูณด้วย $h'(F_*)/h'(t_c)=1$. หากเป็น null return orbit จริงที่รับพัลส์นาฬิกา A ต่อเนื่องใน geometric optics จะได้ local frequency gain $1/m$ จากการบีบของ proper interval (บอก frequency ไม่ใช่ค่า $\langle T_{\mu\nu}\rangle$). สำหรับ one-dimensional intercept ไปทางขวา $E'_u=(u-v_A(t))/(u-v_B(E_u))$ เมื่อ denominator ไม่เป็นศูนย์ และ $F'_u=H'_{BA}(C_B(E_u))\,C'_B(E_u)E'_u/C'_A(F_u)$. ถ้าการเกิดรากครั้งแรกใน one-parameter family เป็น interior smooth tangency จริง ต้องมี $F_*=t$ และ $m=1$; $m=1$ ไม่ได้จำเป็นถ้ารากเกิดที่ endpoint, map ไม่เรียบ, เปลี่ยน minimizing branch, หรือมีรากอยู่แล้ว ไม่เสนอว่า return map หรือ loop blueshift เองเป็นของใหม่: [Hawking 1992, §§ III และ V](https://lweb.cfa.harvard.edu/~loeb/Hawking_C.pdf) ใช้ transverse return map และ Lorentz boost ก่อนแล้ว

## 3. โมดูลเมตริกและสมการคอ: อะไรคำนวณร่วมกันได้

### 3.1 คอเรียบและสมการ semiclassical

Morris–Thorne symmetric static metric มี $ds^2=-e^{2\Phi(r)}dt^2+dr^2/(1-b/r)+r^2d\Omega^2$; $b(a)=a,\ b'(a)<1,\ e^{\Phi(a)}>0$ ให้ flare-out และไม่ปิดด้วย lapse horizon. ใน classical Einstein gravity radial NEC ที่คอจึงให้ $\rho+p_r=(b'(a)-1)/(8\pi a^2)<0$; นี่ไม่เหมือนว่า static observer ต้องวัด $\rho<0$ เสมอ ใช้ generalized null congruence และ Raychaudhuri เมื่อตัดสมมาตร [Morris & Thorne 1988](https://doi.org/10.1119/1.15620), [Hochberg & Visser 1998](https://arxiv.org/abs/gr-qc/9802048). Topological censorship ใช้ global hyperbolicity, asymptotic flatness และ null energy condition ตามแบบเฉลี่ยของทฤษฎีบท ไม่ใช่เงื่อนไขปิดทุก topology หลัง chronology violation [Friedman–Schleich–Witt](https://arxiv.org/abs/gr-qc/9305017).

สำหรับ semiclassical model ที่สอดคล้องต้องแก้ $G_{\mu\nu}+\Lambda g_{\mu\nu}+\sum_i c_i H^{(i)}_{\mu\nu}=8\pi G\,(T^\mathrm{cl}_{\mu\nu}+\langle T_{\mu\nu}[g]\rangle_{\Psi,\mathrm{ren}})/c^4$ และ conservation ใน background ที่ได้จริง โดยกำหนด matter, quantum state แบบ Hadamard ในโดเมนเหมาะสม, renormalization prescription และ initial/boundary data; $H^{(i)}$ เป็น local conserved curvature tensors ที่อาจเกิดจากการ renormalize ไม่ใช่พจน์บวกตามสัญญาณของ budget แม้มี metric ansatz กับ QEI inequality ก็ยังขาด stress-tensor response และข้อมูลขอบเขต; โครงการนี้ไม่ได้คำนวณ renormalized stress หรือ solve semiclassical backreaction [Kay–Radzikowski–Wald](https://arxiv.org/abs/gr-qc/9603012), [Fewster–Smith](https://arxiv.org/abs/gr-qc/0702056), [Emparan–Tomašević](https://arxiv.org/abs/2109.03611).

### 3.2 Israel thin-shell benchmark (ไม่ใช่ same-exterior machine)

ตัดและประกบ Schwarzschild exteriors สองชุดที่รัศมี $a(\tau)>2M$ ด้วย induced metric เดียวกัน $ds^2_\Sigma=-d\tau^2+a(\tau)^2d\Omega^2$, หน่วย $G=c=1$, $f=1-2M/a$, จุดหมาย $\tau$ คือ shell proper time ($\dot a=da/d\tau$). ใช้ junction $S^i{}_j=-([K^i{}_j]-\delta^i_j[K])/(8\pi)$ และ convention ของ [Israel 1966](https://link.springer.com/article/10.1007/BF02710419) ตาม [Poisson–Visser Eqs. 11–15](https://arxiv.org/html/gr-qc/9506083):

$$
\sigma=-\frac{\sqrt{f+\dot a^2}}{2\pi a},\qquad
p=\frac{1-M/a+\dot a^2+a\ddot a}{4\pi a\sqrt{f+\dot a^2}},\qquad
\dot\sigma+2\frac{\dot a}{a}(\sigma+p)=0.
$$

ถ้า $p=p(\sigma)$ ให้อนุรักษ์ด้วย $\sigma'=-2(\sigma+p)/a$ และ potential $V=f-(2\pi a\sigma)^2$. ในการ validate trajectory ใช้ constraint residual $r_H=\dot a^2+V$, signed junction residual $r_J=2\pi a\sigma+\sqrt{f+\dot a^2}$ (เพื่อไม่ให้การยกกำลังสองยอมรับ branch $\sigma>0$), conservation residual ข้างบน และ radial residual $r_a=\ddot a+\tfrac12V'$. $r_a=0$ มาจาก differentiate constraint บน nonturning branch และต่อเนื่องเข้า turning point; ที่ static ต้องใช้ทั้ง pressure junction และ $V'=0$ ไม่ได้ infer จาก $\dot a=0$ เพียงอย่างเดียว หากมี flux จาก bulk ให้เปลี่ยน conservation ตาม jump ของ bulk stress projection ไม่ใช่ใช้สมการ vacuum โดยเดา [Montelongo Garcia, Lobo & Visser 2012](https://arxiv.org/abs/1112.2057).

**แยก NEC สามแบบ.** ที่สมดุล $\sigma+p=(3M/a-1)/(4\pi a\sqrt f)$ จึงอาจบวกถ้า $a<3M$; แต่นั่นคือ NEC สำหรับ null ที่อยู่บน shell. ใน 4 มิติให้ $\ell$ เป็น proper normal coordinate และ $k$ เป็น null ทั่วไปใน shell orthonormal frame. จาก $k_{\hat0}^2=k_{\hat\ell}^2+k_{\hat\theta}^2+k_{\hat\phi}^2$ จะได้

$$
(T_{\mu\nu}k^\mu k^\nu)_\Sigma
=\delta(\ell)\{\sigma k_{\hat\ell}^2+(\sigma+p)(k_{\hat\theta}^2+k_{\hat\phi}^2)\}.
$$

สำหรับ radial crossing ค่าเป็นลบเสมอ ($\sigma<0$), แม้ tangent NEC ผ่าน การผ่าน tangent NEC จึงไม่ใช่ spacetime NEC pass. Bulk มี $R_{\mu\nu}=0$ และ Kretschmann $K_\mathrm{bulk}=48M^2/r^6$; ค่า ณ $a^+$ เป็น bulk-only proxy มีขีดจำกัด $3/(4M^4)$ เมื่อ $a\downarrow2M$ แต่ไม่รวม distribution ของ shell และไม่ใช่ bound ความโค้งสะสม/แรงไทดัลเมื่อผ่านผิว ใน shell ที่มี delta curvature ไม่ยกกำลังสอง distribution เพื่อเรียกว่า Kretschmann total.

**Stability benchmark.** สำหรับ $\eta=(dp/d\sigma)_0$ และ $x=M/a_0$, [Poisson–Visser 1995, Eq. 27](https://arxiv.org/html/gr-qc/9506083):

$$
a_0^2 V''(a_0)=-2\left[ 2x+\frac{x^2}{1-2x}+(1+2\eta)(1-3x)\right],\qquad
\omega_\mathrm{rad}^2=\frac12 V''(a_0).
$$

เมื่อ $x\leq1/3$ bracket บวกสำหรับ $\eta\in[0,1]$; เมื่อ $1/3<x<1/2$ bracket ต่ำสุดที่ $\eta=1$ และคูณด้วย $1-2x>0$ ได้ $15x^2-13x+3>0$ เพราะ discriminant $=-11$. ดังนั้น $V''<0$ ตลอดโดเมนตัวกรองดังกล่าว (analytic; ตรวจซ้ำโดย grid 300,003 จุดสำหรับสโลป 0, 0.5, 1). $V''=0$ เป็น marginal; $V''>0$ บอก radial linear mode เท่านั้น ไม่รับประกัน nonlinear, nonradial, finite thickness หรือ semiclassical stability. เลข $\eta$ เป็น local slope ไม่ควรเรียก sound speed โดยไร้ microphysical model; variable EoS $p(a,\sigma)$ เพิ่ม $\partial_a p$ แยกและให้ผลต่าง [Varela 2015](https://doi.org/10.1103/PhysRevD.92.044002); charged exteriors และ dynamic flux เปลี่ยนศักย์และต้องคำนวณใหม่ [Eiroa–Romero](https://arxiv.org/abs/gr-qc/0303093).

### 3.3 ผลคำนวณเชิงวิเคราะห์: ความล่าช้าเชิงแสง vs. shell energy vs. radial ANEC

ให้สถานีอยู่ที่ areal radius $R>a$ ทั้งสองฝั่งของ **static และสมมาตร two-ended benchmark**, Killing time normalizes ไป 1 ที่แต่ละ infinity. radial light เดินจาก $R$ ลง $a$ แล้วขึ้น $R$, ดังนั้น:

$$
\mathcal T_0(a;M,R)=2\int_a^R\frac{dr}{1-2M/r}
=2(R-a)+4M\ln\frac{R-2M}{a-2M},\qquad
\mathcal T_0'(a)=-2/f(a).
$$

angular motion เพิ่ม optical length สำหรับ stations ที่มุมตรงกันและจำกัดการข้ามหนึ่งครั้ง. นิยาม proxy $s=|4\pi a^2\sigma|=2a\sqrt f$, และ $E=-k\cdot\partial_t>0$ เป็น affine Killing normalization ของ radial null ray. ที่คอ $k^{\hat \ell}=\pm E/\sqrt f$, และ $d\ell/d\lambda=k^{\hat\ell}$; ดังนั้น delta integration หนึ่งครั้งให้ $\int T_{kk}\,d\lambda=\sigma E/\sqrt f=-E/(2\pi a)$, ไม่มีเทอมใน bulk vacuum. รายงาน $\int T_{kk}\,d\lambda/E$ เพื่อไม่ให้ arbitrary affine rescaling หลอกตัวชี้วัด; ไม่เหมารวมว่า ray นี้ achronal เมื่อนำไปประกบเข้าภายนอกเดียวกัน

$$
s\to0,\qquad \frac1E\int T_{kk}\,d\lambda\to-\frac{1}{4\pi M},\qquad
p\to+\infty,\qquad \mathcal T_0\to+\infty
\qquad (a\downarrow2M;\ M,R\ \mathrm{fixed}).
$$

ที่ $a=2M$ นอกโดเมน timelike shell; ห้ามนับเป็นกรณีพลังงานศูนย์ผ่านได้. ความขัดแย้งระหว่าง volume-integral cost ที่เล็กลงกับ QEI/geodesic integral ไม่ใช่ไอเดียใหม่ [Visser–Kar–Dadhich 2003](https://arxiv.org/abs/gr-qc/0301003), [Fewster–Roman 2005](https://arxiv.org/abs/gr-qc/0507013); ข้อนี้เป็น benchmark แบบ explicit สำหรับ objective หลายตัว.

**finite-offset lower bound ใน joint toy screen.** หากใช้ clock offset และ external null transit ที่กำหนดเป็นข้อมูลนอก shell, $\Delta_\mathrm{avail}=\Delta-\mathcal T_\mathrm{ext,null}>0$, ให้ $a_*$ เป็นรากเดียวของ $\mathcal T_0(a_*)=\Delta_\mathrm{avail}$ บน $(2M,R)$; ถ้า $\Delta_\mathrm{avail}\leq0$ ไม่มี positive margin. ตั้ง $x_*=a_*-2M$, $d=R-2M$ และจัดใหม่:

$$
\frac{x_*}{2M}\exp\frac{x_*}{2M}=\frac d{2M}\exp\left(\frac d{2M}-\frac{\Delta_\mathrm{avail}}{4M}\right),
\quad a_*=2M+2M W_0\left[\frac d{2M}e^{d/(2M)-\Delta_\mathrm{avail}/(4M)}\right].
$$

เพราะ $\mathcal T_0$ ลด แต่ $s(a)=2\sqrt{a(a-2M)}$ เพิ่ม จึงได้ positive causal margin สำหรับการคัดแบบนี้ก็ต่อเมื่อ $s>s_\mathrm{min}=2\sqrt{a_*(a_*-2M)}$. ตัวนี้ต่ำสุดเชิงแสง ไม่พอให้ timelike traveler ที่กำหนดผ่าน, ไม่รวมความเสถียร และไม่ได้พิสูจน์ว่าคู่ $(\Delta,a)$ ประกบเป็น one-exterior solution; two-ended benchmark เองไม่มี external A→B leg. ที่ fixed $M,R$ ข้อจำกัดชัด: โปรไฟล์เข้าใกล้ horizon เพื่อให้ $s$ เล็ก ไม่ได้ให้ CTC margin ดีขึ้น.

ตรวจซ้ำจริงด้วย Python มาตรฐาน: ป้อน $(M,R,\Delta_\mathrm{avail})=(1,10,20)$; แก้ $w e^w=z$ ด้วย Newton ($w_0=\log(1+z)$, iterate 20 ครั้ง) และ $\mathcal T_0(a)-20=0$ ด้วย bisection จาก $(2M,R)$ (หยุดเมื่อ midpoint เท่าขอบ floating-point). ผลจากสองวิธีได้ $a_*=3.435649024989$, ต่างกัน $8.88\times10^{-16}$, $\mathcal T_0(a_*)=20.000000000000$ และ $s_\mathrm{min}=4.441795210467$. แยกจากกรณี 13 s; หน่วยเป็น geometrized และไม่ได้เลือกสเกลวินาทีจริง:

| $a$ | $s$ | radial $\int T_{kk}d\lambda/E$ | $p$ | $\mathcal T_0$ |
|---:|---:|---:|---:|---:|
| 4.00000 | 5.6568542495 | −0.0397887358 | 0.0211011637 | 17.5451774445 |
| 3.00000 | 3.4641016151 | −0.0530516477 | 0.0306293831 | 22.3177661667 |
| 2.10000 | 0.9165151390 | −0.0757880681 | 0.0909607178 | 33.3281065387 |
| 2.00100 | 0.0894650770 | −0.0795377027 | 0.8899253550 | 51.9467872826 |
| 2.00001 | 0.0089442943 | −0.0795770737 | 8.8970540350 | 70.3694480266 |

## 4. เหตุที่รวมแบบจำลองควอนตัมเป็น “พจน์เวลา” ไม่ได้

| กรอบ | สิ่งที่แหล่งต้นฉบับรองรับ | สิ่งที่ห้าม infer สำหรับ CHRONOS |
|---|---|---|
| **Casimir / Negative energy** | ในแบบจำลอง EM สุญญากาศระหว่างแผ่นตัวนำอุดมคติห่าง $d$, $\rho=-\pi^2\hbar c/(720d^4)$ และ $p_\perp=3\rho$ เป็นค่าพลังงานอ้างอิงแบบ renormalized [Brown–Maclay, Phys. Rev. 184, 1272 (1969)](https://doi.org/10.1103/PhysRev.184.1272); มีการวัดแรง [Lamoreaux 1997](https://doi.org/10.1103/PhysRevLett.78.5). | ไม่ใช่การวัด stress tensor ที่เลี้ยงรูหนอน; ห้ามละแผ่น รองรับ การ renormalize ใกล้ขอบเขต และ global geodesic เมื่อรวมพลังงาน ทั้งไม่แทน $d$ ด้วย $a$ โดยไม่มีเรขาคณิต boundary condition [Graham–Olum 2005](https://arxiv.org/abs/hep-th/0506136). |
| **Ford–Roman / Fewster–Roman QEIs** | สำหรับ free massless minimally coupled scalar ใน Minkowski 4 มิติ ผู้สังเกต timelike geodesic, Lorentzian averaging ให้ $\int d\tau\,\tau_0\langle T_{uu}\rangle_{\rm ren}/[\pi(\tau^2+\tau_0^2)]\geq-3/(32\pi^2\tau_0^4)$ ใน $\hbar=c=1$. Fewster–Roman ยังให้ bound สำหรับ null contraction ที่ smear **ตามเส้น timelike**; ไม่มี state-independent null-worldline finite-sampling bound แบบเดียวกันใน Minkowski 4 มิติ [Ford–Roman 1996](https://arxiv.org/abs/gr-qc/9510071), [Fewster–Roman 2003](https://arxiv.org/abs/gr-qc/0209036). | QEI ไม่ได้วัดสถานะหรือให้ $\langle T\rangle$ เอง; bound สเกลาร์ไม่ใช่ผลสำหรับ EM with conducting boundaries หรือใส่ $\sigma\delta(\ell)$ ลงสูตรเรียบได้ตรง ๆ. ต้องนิยามสมูทชั้นหนา, field/state/sampling กับ scale hierarchy, และแปลงจาก $L^{-4}$ ในหน่วย QFT เป็น geometrized stress; สามารถใช้ curved spacetime QEI ของ field ที่ระบุ [Fewster–Smith](https://arxiv.org/abs/gr-qc/0702056). |
| **Achronal ANEC** | Graham–Olum ศึกษาเงื่อนไข $\int T_{kk}d\lambda\ge0$ บน complete achronal null geodesics ใน self-consistent semiclassical spacetime; ภายใต้เงื่อนไขที่กำหนดเพียงพอหาข้อจำกัด wormholes/CTCs [Phys. Rev. D 76, 064001](https://arxiv.org/abs/0705.3193). | ไม่สรุปจาก local NEC ว่า ANEC ล้มเหลวทุก geodesic หรือว่า ANEC ถูกพิสูจน์สำหรับ QFTCS ทุกชนิด. Long wormholes มีการเปรียบเทียบ travel time กับทางภายนอกที่ต้องตรวจแยก. |
| **Hawking / KRW** | ในกรณี compactly generated future Cauchy horizon จาก noncompact initial surface, Hawking ให้ข้อจำกัดคลาสสิกบน averaged energy และเสนอ backreaction; KRW พิสูจน์ปัญหา F-locality/Hadamard ของ linear scalar ที่ base points ของ horizon [Hawking 1992](https://doi.org/10.1103/PhysRevD.46.603), [KRW 1997](https://arxiv.org/abs/gr-qc/9603012). | ไม่อ่าน $F_*=t$ ใน toy เป็น compactly generated horizon จริง และไม่ตีความ stress ที่นิยามไม่ได้เป็นคำตอบ backreacted metric. Krasnikov [1999](https://arxiv.org/abs/gr-qc/9802008) ตั้งคำถามต่อความหมายของ F-locality ไม่ได้ลบข้อพิสูจน์; [Li–Gott](https://doi.org/10.1103/PhysRevLett.80.2980) ให้ stress ศูนย์นอกขอบฟ้า Misner ของ state ที่เลือก แต่ไม่ได้นิยามที่ขอบฟ้า. |
| **QFTCS / holography** | Negative averaged null energy จาก interaction สองขอบเขตเปิด BTZ bridge ใน [Gao–Jafferis–Wall 2017](https://arxiv.org/abs/1608.05687); ใน 4D Einstein–Maxwell + charged fermions ให้ Casimir-like long wormhole ที่ไม่ให้ ambient causality violations [Maldacena–Milekhin–Popov 2023](https://arxiv.org/abs/1807.04726). [Emparan–Tomašević 2022](https://arxiv.org/abs/2109.03611) สาธิต spacelike singularity จาก backreaction ใน Misner–AdS เฉพาะแบบ. | Coupling/สถานะ/เงื่อนไขขอบของ AdS หรือ long topology ไม่ใช่ source ที่แทน stress ใน Schwarzschild shell หรือสมมติให้ปากในห้องทดลองเชื่อมทันที. [Bertram 2026, accepted](https://journals.aps.org/prresearch/accepted/10.1103/f5rz-q343) ใช้ QFC, quantum extremal surface, recurrence และเงื่อนไข flux; เป็น conditional result ไม่ใช่ quantum-gravity no-go ทั่วไป. |
| **Entanglement / D-CTC / P-CTC** | Deutsch กำหนด fixed point $\sigma=\operatorname{tr}_A[U(\rho\otimes\sigma)U^\dagger]$; P-CTC ใช้ $C\propto\operatorname{tr}_B U$, output $C\rho C^\dagger/\operatorname{tr}(C\rho C^\dagger)$ เมื่อผล postselection มีความน่าจะเป็นบวก [Deutsch 1991](https://doi.org/10.1103/PhysRevD.44.3197), [Lloyd et al. 2011](https://arxiv.org/abs/1007.2615). | โมเดลวงจรไม่กำหนด $g_{\mu\nu}$ หรือ $T_{\mu\nu}$; entanglement ของตัวมันเองไม่ส่งข้อมูลแบบเลือกได้ไปสู่อดีต การคัดผลย้อนหลังไม่ใช่การส่งจากอนาคต. Quantum simulations [Lloyd et al.](https://doi.org/10.1103/PhysRevLett.106.040403) ตรวจผล conditioned ไม่ได้ตรวจ geometry. |
| **Alcubierre / effective FTL** | original ADM metric มี $g^{tt}=-1$ บนโดเมนของฟองเดี่ยว และ Eulerian density ติดลบตรงผนัง; CTC ต้องการ gluing/ดัดแปลงเพิ่มเติม [Alcubierre](https://arxiv.org/abs/gr-qc/0009013), [Everett](https://doi.org/10.1103/PhysRevD.53.7365), [Shoshany–Snodgrass](https://arxiv.org/abs/2309.10072). ผล no-go เรื่อง null energy ใน [Santiago–Schuster–Visser](https://arxiv.org/abs/2105.03079) มีข้อสมมติ geometry/falloff. | ไม่ใส่ warp เป็นทางเลือก FTL แบบไม่มีค่าโดยสารทางเรขาคณิต; [Fuchs et al.](https://arxiv.org/abs/2405.02709) เป็น subluminal constant-velocity shell, [Celmaster–Rubin 2025](https://arxiv.org/abs/2511.18251) เป็น preprint คัดค้าน density บวกของ Lentz. Stability จาก RSET ใน [Finazzi et al.](https://arxiv.org/abs/0904.0141) ใช้ลดรูป $1+1$; transverse escape ใน [Barceló et al.](https://arxiv.org/abs/2207.06458) เป็นคำเตือนต่อการยกไปทุกมิติ. |

## 5. Audit ความใหม่ และสมมติฐานที่ทดสอบได้

**ไม่ใช่ research gap ใหม่:** offset จาก twin paradox แล้วเทียบกับ travel time [Morris–Thorne–Yurtsever](https://doi.org/10.1103/PhysRevLett.61.1446); trajectory ที่เร่งจริงและกลับทิศ [Novikov](https://www.jetp.ras.ru/cgi-bin/dn/e_068_03_0439.pdf); การวิเคราะห์ finite transit และ lapse mismatch [Tomašević 2023, §4](https://doi.org/10.3390/universe9040159); กลไก offset เพิ่มตามเวลาจากสนาม nonpotential ใน ring wormhole ที่ปากอยู่ภายนอกเดียวกัน [Frolov–Krtouš–Zelnikov](https://doi.org/10.1103/PhysRevD.108.024034); shell stability map [Poisson–Visser](https://doi.org/10.1103/PhysRevD.52.7318); ข้อจำกัด QEI ต่อ small exotic matter [Fewster–Roman](https://doi.org/10.1103/PhysRevD.72.044023); loop blueshift/van Vleck/redshift cancellation [Hawking](https://doi.org/10.1103/PhysRevD.46.603), [Visser](https://doi.org/10.1103/PhysRevD.49.3963); และการที่ extension หนึ่งไม่มี CTC ไม่ได้พิสูจน์ว่า extension ทั้งหมดไม่มี [Krasnikov](https://arxiv.org/abs/gr-qc/0111054), [Manchak](https://sites.socsci.uci.edu/~jmanchak/nngarotm.pdf).

**Finite aperture prior art:** [Visser 1993, §III.1, Eqs. (7)–(10)](https://arxiv.org/html/hep-th/9202090) มีการเปลี่ยนจากปากจุดเป็นปากขนาดจำกัดแล้ว แยก synchronous identification กับ time-shift identification และให้ spherical capon กับ flat-faced limit. [Visser 1994, §V.2, Eq. (107)](https://arxiv.org/html/gr-qc/9311026) คำนวณ dependence ของ van Vleck determinant ต่อ radial/grazing incidence และตั้งข้อสังเกตเรื่องการหันปาก โดยใช้ความต่อเนื่องของวิถีผ่านผิว ไม่เท่ากับอิสระทิศทางใน [aperture benchmark](APERTURE.md). ข้อเสนอเฉพาะที่ควรตรวจต่อจึงเป็น bound ของ paired chord ภายใต้ explicit rotation และข้อจำกัดทิศทาง ไม่ใช่ข้ออ้างว่าเป็นคนแรกที่ใช้ finite mouths หรือ orientation.

| อันดับ | สมมติฐาน/คำถามที่ชัด | หลักฐานที่ทำให้หักล้างได้ | ความใหม่ / ความน่าเชื่อถือ / โอกาสทดสอบ |
|---|---|---|---|
| **1: optical–energy–stability crossover** | ถ้า smear คอสมมาตรด้วยครอบครัวพารามิเตอร์ที่ระบุล่วงหน้า และตรึง ADM masses, station radii, asymptotic clock limits กับ upper bound ของ pressure/curvature, คาดว่าบริเวณที่ได้ null loop margin บวกจะไม่ทับบริเวณที่ผ่านทุกเงื่อนไข matter/stability ของครอบครัวนั้น ผล $\mathcal T_0$–$s$ ใน §3.3 เป็น control, ไม่ใช่ผลสากลของ finite thickness. | counterexample หนึ่งตัวที่ได้จาก metric เดียว, คำนวณ $\langle T\rangle$ สำหรับ field/state ที่เลือกจริงและ Einstein/conservation residual ต่ำ, มี $\mathcal B_{A,*}>0$ หลัง uncertainty, มี independent search ของ causal path, ไม่ติด horizon ด้านการเข้าถึง, ผ่าน QEI ที่ใช้ถูกทฤษฎี และไม่มี unstable modes ตามชุดที่ประกาศ. ความไม่เจอใน sweep ไม่หักล้างชั้น model ทั้งหมด. | ปานกลาง (ความใหม่มีแค่ **joint constrained comparison** และต้องตรวจต่อ); สูงเป็นการทดสอบเชิงเงื่อนไข; สูงสำหรับ analytic control ต่ำกว่าสำหรับ QFTCS. |
| **2: moving/lapse tradeoff on one exterior** | ภายใต้ข้อจำกัด trajectory, mass และ station locations เดียวกัน, การเพิ่ม $\Delta$ ผ่าน redshift ไม่ได้เพิ่ม robust null margin เสมอ เพราะ delay และ admissible interval ขยับด้วย; ทดสอบว่ามี range ที่ค่า $\partial\mathcal B_*/\partial M_\mathrm{source}$ กลับเครื่องหมายโดยใช้แมปจริง ไม่ใช้ $\Delta$ อิสระ. | อนุพันธ์จาก independent finite differences และ ray solver ที่ converge ตลอดช่วงที่ preregistered ชี้ทิศเดียวกัน หรือพบว่า branch flip เป็นเพียงผลเลือก coordinates/launch time. กำหนดสิ่งที่ตรึงและนิยาม $\Delta$ บน event pair เดียวกัน. | ต่ำถึงปานกลาง (ring weak-field งานเดิมใกล้มาก); ปานกลาง; ปานกลาง — ต้องมี external/source/handle geometry สอดคล้อง. |
| **3: return-map first crossing robustness** | ใน dynamic geometry ที่มีหลาย rays, first attainable null return localized อาจเปลี่ยน minimizing branch หรือเกิดที่ domain endpoint ก่อนการคาดการณ์ของ smooth unit-gain ($m=1$) onset. จึงคาดว่า sampling ตาม time offset อย่างเดียวตี threshold ผิดได้. | ใช้ continuation ของ ray branch ทั้งหมดใน family ที่ประกาศ; ถ้าทุกจุด onset เป็น interior simple tangency ที่ $m=1$ และ envelope กับ one-branch ตรงกันในความคลาดเคลื่อน ให้ปฏิเสธสมมติฐานสำหรับ family นั้น. หา analytic two-branch synthetic control เป็นอันดับแรก. | ต่ำสำหรับ return map เอง; ปานกลางสำหรับ certified envelope benchmark; สูงใน toy / ปานกลางในตัวแบบเรียบ. |
| **4: quantum regularity before closure** | สนามและ state ที่ระบุอาจทำให้ semiclassical approximation เสียก่อนมี accessible CTC ใน geometry เฉพาะ แม้มี kinematic null root; เปรียบเทียบ $F_*$, singularity of two-point function, curvature/matter scales. | ถ้าวิวัฒน์ metric และ state ได้จริงข้าม onset และ RSET เก็บ Hadamard/renormalization อย่างถูกต้องในโดเมน พร้อม geometry ที่ไม่อยู่ภายใต้ข้อตัดออกของ KRW จึงเป็น counterexample ภายในกรอบนั้น. | ต่ำเป็นคำถามทั่วไป (Hawking/KRW/Emparan มาก่อน); สูงถ้าเลือก solvable subclass ใหม่; ต่ำสำหรับโครงการรอบนี้. |

**เลือกข้อ 1:** ให้ publishable *methodology candidate* เป็น benchmark assembly ไม่ใช่การประกาศการค้นพบกฎฟิสิกส์ใหม่. Control ไม่พอแก้ quantum state หรือ junction แล้วต้องรายงานสถานะ unknown; ใน vacuum Schwarzschild benchmark ไม่มีกรณี radial NEC pass และไม่มีเสถียรภาพในช่วง $\eta\in[0,1]$ ไม่ว่าจะเลือกรูป clock offset อย่างไร. งานสมัยใหม่ที่ต้องอ่านเทียบเมื่อตั้ง ansatz ใหม่ ได้แก่ asymmetric static EDM [Konoplya–Zhidenko 2022](https://doi.org/10.1103/PhysRevLett.128.091104), การตรวจ matching [Danielson et al. 2021](https://arxiv.org/abs/2108.13361), การจำลอง horizon trapping [Kain 2023](https://arxiv.org/abs/2305.11217) และข้อจำกัดใน Einstein–Dirac สำหรับ physically motivated modes [Weinbaum 2026](https://doi.org/10.1103/g89c-gqyf). ผล Weinbaum เป็น numerical search ใน subclass และยังแสดงว่า positive-frequency Dirac field บน fixed backgrounds บางตัวละเมิด ANEC ได้: อย่าแปลงเป็น “Dirac ไม่ให้ negative energy” หรือ universal no-go.

### เกณฑ์ตรวจรอบถัดไป (เสนอ; ยังไม่ถูกนับเป็นผล)

1. **ระบุครอบครัว/โดเมนก่อน:** มวล ขอบเขต $a$, station radii, lapse floor, maximum controlled acceleration, matter fields/EoS และ sampling profile; ตรึง normalization และ SI/geometrized conversion. ไม่ย้ายไป branch อื่นเพื่อให้ผ่านตัวกรองโดยไม่รายงาน.
2. **เทียบ control:** flat worldline / Minkowski null interception; symmetric Schwarzschild shell สูตร §3; limit $\Delta\to0$, $u\to c^-$, approaching $a=2M$, $M\to0$ (optical delay $2(R-a)$; แยกใช้สูตรลิมิต); แบบปากปิดที่ root ไม่มีความหมาย. QEI sandbox ใช้ Minkowski free-field sampling ก่อนใช้ curved correction.
3. **ความคลาดเคลื่อน:** report $r_H,r_J,r_a,r_{\mathrm{cons}}$ แยก observables; normalize residual โดย scale ของแต่ละตัวอย่างน้อยสาม resolutions. ทดสอบ root isolation ด้วย bisection/independent ray solver และระบุ tolerance sign เป็น $\lvert\mathcal B_*\rvert>\epsilon_\mathrm{num}+\epsilon_\mathrm{param}$; ใกล้ equality แสดง boundary/uncertain. ตรวจว่า error ลดในช่วง refinement ก่อน extrapolate; thresholds จริงขึ้นกับ physics/scale และต้อง preregister ไม่ใช่เลือกหลังเห็นผล.
4. **คัดผลหลายแกน:** $\mathcal B_A$ (route), $\mathcal B_{A,*}$ (envelope ในคลาสหลักฐาน), $\int T_{kk}d\lambda/E$ (ทิศและ affine normalization), shell mass proxy, peak pressure, $\omega_\mathrm{rad}^2$, $K_\mathrm{bulk}$, และ field/QEI/Cauchy-horizon status. ห้ามบวกเข้าด้วยกันเป็น “physicality score” ที่ไม่มีที่มา. Pareto front แสดงเฉพาะที่ sample จริงและต้องติดป้าย **model family + sample range**; หาก no feasible ให้ออกสถานะ scoped negative.

## 6. วิธีค้นและระดับหลักฐาน

- ตรวจต้นฉบับหรือ public author manuscript บน Physical Review, arXiv, JETP, Nature และสำนักพิมพ์ที่ให้ DOI; ใช้ backward citation chain: MTY → Novikov → Frolov/Krtouš/Zelnikov; Poisson–Visser → Garcia/Lobo/Visser → Varela/charged cases; Ford–Roman → Fewster–Roman → achronal ANEC; Hawking → KRW → Emparan–Tomašević → Bertram. บันทึกเฉพาะงานที่พอแยกสมมติฐานหรือหักล้างข้ออ้างได้. ชื่อค้นต่อใน arXiv/วารสาร: "Ring wormholes and time machines", "Achronal averaged null energy condition", "On wormholes with arbitrarily small quantities of exotic matter", "Quantum backreaction on chronology horizons", "Obstructions to traversable wormholes in Einstein-Dirac theory".
- Query ที่รันใน OpenAlex วันที่เดียวกัน: endpoint [works](https://api.openalex.org/works), พารามิเตอร์ search ด้านล่าง, per_page=5 และ select=display_name,publication_year,doi. HTTP 200 ทั้ง 5 คำค้น ใช้ index counts เป็นหลักฐานการค้น ไม่ใช่จำนวนงานที่เข้าเกณฑ์; มีหนังสือและผลซ้ำ. Semantic Scholar Graph API query "Ring wormholes and time machines" ตอบ HTTP 429 ในรอบนี้ จึงไม่ใช้ยืนยันผล. มี SciSpace discovery ใน [Lit Review รอบก่อน](../literature_review_time_travel.md); ข้อสรุปเอกสารนี้ยึด primary sources ที่ตรวจต่อโดยตรง.
  - '"wormhole" "time machine" "clock"' → 281
  - '"thin-shell wormholes" "linearization stability"' → 305
  - '"wormhole" "null energy" "arbitrarily small"' → 423
  - '"chronology protection" "Cauchy horizon"' → 241
  - '"wormhole" "optical" "travel time"' → 160
- ขั้นตรวจความใหม่เป็น **targeted prior-art cross-check**, ไม่ใช่ systematic review, ไม่มีการอ้างว่าไม่เคยมีสมการรูป Lambert W นี้ในทุกฐาน. ขอบเขตที่พบคือ analytics/constraint comparison ใน shell benchmark, ไม่ใช่การรับรอง publishability. [PDF manifest](../PAPER/CHRONOS_PDF_MANIFEST.md) แยกเวอร์ชัน/DOI/source และตรวจไฟล์จริงในเครื่อง.
- **Experimentally Verified:** proper-time/rate differences และ Casimir force เท่าที่งานทดลองวัด. **Mathematically Established:** derivations ในโดเมนสมมติ (§2–3), no-go เฉพาะสมมติฐานของ theorem. **Numerically Supported:** sanity grid/check ใน §3 และผลจำลองใน Kain ตามกรณีที่ศึกษา (ไม่ได้ reproduce GR solver ของ Kain). **Theoretically Hypothesized:** งานลำดับ 1–4 ใน §5. **Speculative:** การสร้างรูหนอนเสถียรกับ closed causal loop ที่มนุษย์เข้าถึงได้. **Contradicted by Evidence / Theory in specified regime:** “surface NEC บวก ⇒ 4D NEC บวก” สำหรับ shell นี้, “ผ่าน postselection ⇒ ส่งข้อความสู่อดีตจริง”, และ “near-horizon mass proxy เล็ก ⇒ affine null-energy debt หรือ optical latency เล็ก” ใน control ที่ระบุ. ไม่มีข้อทดสอบหรือความเห็นของโมเดลแทนผลสังเกตจริง.

สรุป: ใช้ event map ให้คำนวณเวลาถึงและทิศ causality ได้แม่น แต่จะพูดถึงการทำให้ย้อนเวลาได้ทางฟิสิกส์ต่อเมื่อ geometry, matter, state และ domain/evolution ผ่านการตรวจร่วมกัน; ตอนนี้มีผลเชิงลบที่ตรวจสอบได้สำหรับ benchmark แคบและยังไม่มีคำตอบ self-consistent ที่ข้ามเงื่อนไขเหล่านั้น.

