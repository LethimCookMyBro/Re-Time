# Compact radial pump: มีความโค้งหลังพัลส์ แต่เส้นทางย้อนเวลายังปิด

## ผลชี้ขาดต่อเส้นทางย้อนเวลา

ให้เมตริกสี่มิติเรียบ time-oriented และสมมาตรทรงกลม มีศูนย์ timelike เรียบหนึ่งแนวและฐานวงโคจร \(B\simeq\mathbb R\times[0,\infty)\). นอกศูนย์เขียน \(g=q+R^2 d\Omega^2\), โดยวงโคจรเป็น \(S^2\) แบบ spacelike และ \(q\) เป็นเมตริก Lorentzian บนฐาน. สมมติว่า \(q\) มี smooth Lorentzian double ข้ามศูนย์ปกติ: ใกล้แกนใน Cartesian coordinates แบบ \(SO(3)\) ให้ \(s=|\mathbf x|^2\); มี \(g_{tt}=A(t,s), g_{ti}=B(t,s)x_i, g_{ij}=C(t,s)\delta_{ij}+D(t,s)x_ix_j\). ดังนั้น \(q_{tt},q_{rr}\) เป็น even และ \(q_{tr}\) เป็น odd ใน signed radius.

1. Double มี topology \(\mathbb R^2\) และ reflection เป็น time-orientation preserving เพราะตรึง tangent timelike บนแกน. [Minguzzi–Sánchez, Thms. 3.55–3.56](https://arxiv.org/pdf/gr-qc/0609119v3#page=38) จึงให้ smooth temporal function \(T\) บน double.
2. \(T_e=(T+T\circ\iota)/2\) ยัง temporal เพราะกรวยของ timelike covectors ที่มี orientation เดียวกันเป็น convex. \(T_e\) เป็น even ใน signed radius จึงยกกลับผ่านศูนย์เป็นฟังก์ชันเรียบของ \(t,|\mathbf x|^2\).
3. นอกศูนย์ \(g^{-1}(dT_e,dT_e)=q^{-1}(dT_e,dT_e)<0\) เพราะ \(T_e\) ไม่ขึ้นกับมุม; ที่ศูนย์อนุพันธ์ตามแนวรัศมีเป็นศูนย์และ norm ยังคงเป็น timelike. ทุกเส้น future metric-causal ทำให้ \(T_e\) เพิ่มอย่างเข้ม. ถ้าเหตุการณ์ \(R,S\) บนสถานี timelike เดียวกันมี \(\tau_R<\tau_S\), เส้นสถานีบังคับ \(T_e(R)<T_e(S)\) และสัญญาณ \(S\to R\) ขัดกับอสมการนี้.

ข้อสรุปนี้เป็น **corollary ของทฤษฎีบทเดิม** ไม่ได้ใช้ Einstein equations, small coupling, NEC หรือค่า Weyl. การคำนวณ stress แม่นขึ้นเปลี่ยนคำตัดสินไม่ได้ ตราบใดที่ **เมตริกรวม** ยังอยู่ในสมมติฐาน. ไม่ครอบคลุมการแตกสมมาตรจากอุปกรณ์จริง การเปลี่ยน topology ศูนย์ที่ไม่เรียบ ขอบนอก chart หรือทฤษฎีที่ให้กรวยสัญญาณต่างจาก \(g\). ไม่ใช่ผลว่ามีหรือไม่มี coupled solution แบบเต็ม. ใช้ [periodic electrovac](COMPACT_HORIZON_STATION.md) เป็นตัวเทียบที่อยู่นอกสมมติฐาน แทนการเพิ่ม cutoff เพื่อไล่หา Weyl.

## การคำนวณที่ทดสอบสมมติฐานหลังพัลส์

ตั้ง \(c=\hbar=L=1\), signature \((-+++)\). ใช้ minimally coupled massless scalar ใน incoming Minkowski vacuum และ
\[
f(s)=\mathbf1_{|s|<1}e^{-1/(1-s^2)},\qquad
V(t,r)=\lambda\,\frac{\big[f(t-r)-f(t+r)\big]^2}{r^2},\qquad \lambda=g A^2 .
\]
ค่าด้านล่างเป็น Born coefficients ไม่ใส่ \(\lambda^2\) ซ้ำ. \(V\) และอนุพันธ์ทุกอันดับหายเมื่อ \(t-r>1\). ใช้ vacuum subtraction และการจับคู่ local counterterms ของ [closed pump](CLOSED_SCALAR_PUMP.md); local terms ที่มี \(V\) ไม่ได้แก้ผลในบริเวณว่าง. ใช้ retarded Born expansion ของ real symmetric covariance \(W\), ไม่แทนด้วย real part ของ in-out Feynman Green function. การมี Hadamard state สำหรับ smooth time cutoff ตาม [Dappiaggi–Drago](https://arxiv.org/abs/1506.09122v3) ไม่ได้พิสูจน์ uniform adiabatic limit สำหรับ incoming null history นี้; ข้ออ้างจำกัดอยู่ที่ coefficients และโดเมนที่คำนวณ.

**อันดับหนึ่งเป็น calibration.** เขียนจุดบน outgoing shell เป็น \(y=(s,\mathbf0)+R\ell\), \(\ell=(1,\hat{\mathbf n})\). ให้ \(X=x-(s,\mathbf0)\), \(D=(t-s)^2-|\mathbf x|^2\), \(A=t-s-\mathbf x\cdot\hat{\mathbf n}>0\). Retarded delta เลือก \(R=D/(2A)\); พจน์ที่ยึดกับปลายอีกข้างเลือก \(R'=D'/(2A')\) และให้ denominator ร่วมแบบ PV \(AD'-DA'\) ด้วยเครื่องหมายตรงข้าม. จึงได้ real \(W_1(x,x')=0\) สำหรับคู่ split ที่ไม่แยกกันแบบ null และปลายทั้งคู่อยู่ใน late ball (ใช้ลิมิตหลังรวม). ใช้ผลนี้ไม่ได้ถ้าจุดหนึ่งอยู่ในปั๊ม. หากบังคับ coincidence ขณะยังใช้ modal damping \(e^{-\epsilon k}\) จะได้ \(-1.04513317563\,10^{-3}\) ที่ \((2,0.35)\). ลำดับ split-first ที่ถูกต้องให้ residual \(-2.25\,10^{-15}\) ใน quadrature. ความต่างขึ้นกับประวัติ \(V\) บนกรวย ไม่ใช่ local counterterm.

**อันดับสองต้องรวม \(11+02+20\).** เขียน \({\cal L}=G_{\mathrm{ret}}(V/\lambda)\), ดังนั้น \(W_2=({\cal L}_x{\cal L}_{x'}+{\cal L}_x^2+{\cal L}_{x'}^2)W_0\). สำหรับปลาย \(x_\pm=(t\pm\delta t/2,(r\pm\delta r/2)\hat z)\) ยึดจุด scatter แรกที่ \(x_+\) ด้วย delay \(a\) และ direction \(\mathbf n\). กำหนด \(A=|a\mathbf n-\delta r\,\hat z|\), \(L_*=\delta t-a+A\); เวลาของจุดที่สองต่างออกไป \(c\ge0\), และ \(b=a+c-\delta t\). ในมุม \(d=1-\hat{\mathbf N}\cdot\mathbf m\), \(\hat{\mathbf N}=(a\mathbf n-\delta r\,\hat z)/A\), พจน์สองกรวยใช้ poles
\[
d_1=\frac{L_*(2c-L_*)}{2bA},\qquad
d_2=\frac{L_*(2A+2c-L_*)}{2cA}.
\]
ลบค่าศักย์ที่วงตัดของกรวยก่อนอินทิเกรตมุม; เมื่อต่างอยู่ใน \([0,2]\) ค่า anchor ทั้งคู่ต้องตรงกัน. PV ส่วนคงที่ต่างกันด้วย \(2\log|(2A+2c-L_*)/(2c-L_*)|\), ซึ่งเหลือ \(2\log(1+a/c)\) ที่ coincidence; ทิ้ง log นี้ไม่ได้. นอกช่วงวงตัดใช้ anchor ที่ clip พร้อมแก้ผลต่างของ log แยกต่างหาก. รวมเทอมแลก \(+\leftrightarrow-\) และใช้ \(1/(1+c)\) ทำ quadrature ของ tail แทนการตัดเวลา. จำกัด split ให้ \((t-|\delta t|/2-|r|-|\delta r|/2-1)/2>\max(|\delta t|,|\delta r|)\). สูตร diagonal อีกตัวแปลจุดปลายทั้งคู่พร้อมกันที่กรวยคงรูป: ใช้ \(\Box(\chi^2)=2(\chi_r^2-\chi_t^2)\), contact log เดียวกัน และอินทิเกรตเฉพาะส่วนต่างของช่วงรัศมีที่ไม่ทับกัน. จึงได้ \(\Box w_2\) โดยไม่ใช้ Hessian จาก noisy finite split.

**ตรวจอิสระที่ศูนย์.** นิยาม \(h_s(t)=2f(s)^2/(t-s)^2\) และ
\[
\begin{aligned}
B_s(t)={}&\int_{-1}^{s} h_a(t)\log\frac{(t-s)(1-a)}{(s-a)(t-1)}\,da
-\int_s^1 h_b(t)\log\frac{t+1}{b+1}\,db\\
&-\int_{-1}^{s}\!\int_{s}^{1}
\frac{2[f(a)-f(b)]^2}{(b-a)(t-a)(t-b)}\,db\,da .
\end{aligned}
\]
ที่ศูนย์แยก \(W_2(t_1,0;t_2,0)=\int_{-1}^1 (h_s(t_1)B_s(t_2)+h_s(t_2)B_s(t_1))\,ds/(16\pi^2)\). ดังนั้น mixed endpoint \(A_{tt}=\int h_s'(t)B_s'(t)\,ds/(8\pi^2)\) คำนวณโดยตรง ไม่ต้อง extrapolate ในตัวแปร split.

## ตัวเลขที่ทำซ้ำได้และที่ยังไม่ตัดสิน

ให้ \(w_2=W_2(x,x)\). ใน free late ball, สมการคลื่นที่ปลายทั้งสองให้ \(\mathrm{tr}\,T_2=-\Box w_2/2\). ให้ \(H_{\mu\nu}=\partial_{\Delta^\mu}\partial_{\Delta^\nu}W_2\) ที่ coincidence; \(\partial^\mu H_{\mu\nu}=0\), \(\mathrm{tr}\,H=-\Box w_2/4\), และ \(T_{\mu\nu}=-H_{\mu\nu}+(\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)w_2/4\).

| จุด \((t/L,r/L)\) | \(L^2 w_2\) | \(L^4\mathrm{tr}\,T_2\) | ตรวจเพิ่ม |
|---|---:|---:|---|
| \((2,0)\) | \(1.11981\times10^{-5}\) | \(3.28677\times10^{-5}\) | \(\rho=1.52183\times10^{-5},\ p=1.60287\times10^{-5}\) ต่อ \(L^{-4}\); flux เป็นศูนย์ด้วยสมมาตร |
| \((2,0.35)\) | \(1.31704\times10^{-5}\) | \(3.86623\times10^{-5}\) | spatial stress ยังเป็น split audit ไม่ใช่ค่าปรับเทียบสมบูรณ์ |

เมื่อใช้ linearized Einstein trace ใน late ball ที่ order \(G\lambda^2\) พจน์นี้ให้ \(R=-8\pi G\lambda^2\mathrm{tr}\,T_2\ne0\). การถอยกลับของ classical pump ที่ลำดับเดียวกันไม่ให้ kinetic cross term ที่จุดนี้เมื่อ \(\chi_0\) และ gradients เป็นศูนย์; ไม่ใช่การคำนวณเมตริกทั้งปริภูมิ. Nonzero Ricci scalar ไม่ได้แปลว่า Weyl ไม่เป็นศูนย์หรือลำดับเหตุการณ์กลับทิศ. [สอง split grids](../../research-mission/late-scalar-stress-verification/VERIFICATION.txt) ให้ angular Weyl coefficient หาร \(8\pi G\lambda^2\) เปลี่ยนจาก \(-4.08\,10^{-10}\) เป็น \(+1.89\,10^{-9}\); Ward residuals ของ \(H\) อยู่ที่ order \(10^{-7}\). **ไม่ระบุเครื่องหมาย Weyl**. เจอ regression เพิ่ม: orthonormal angular second derivative คือ \(w_r/r=(\nabla^2w-w_{rr})/2\), ไม่ใช่ทั้งผลต่าง. แก้ coefficient ใน code และเก็บ raw logs เดิมไว้เป็นหลักฐาน ไม่ใช้ค่าความดันขวางดิบ.

**Work/recoil ของ bump เดียวกัน.** อนุภาคคู่จาก timelike Fourier seed ให้ \(E_{\mathrm{pairs}}=0.0143094894986\,\lambda^2/L\) ที่ cutoff \(\omega L=128\); retarded recoil ที่ Gauss \(20\) ต่อ panel \(u\) และ \(72\) ในรัศมีให้ \(0.0143094920730\,\lambda^2/L\) ต่างสัมพัทธ์ \(1.80\,10^{-7}\). ผล \(\mu L=1\to2\) เปลี่ยนประมาณ \(6.3\,10^{-14}\) ในสัมประสิทธิ์ recoil. เป็น convergence check ของ **งบพลังงานรวม** ไม่ใช่พลังงานเฉพาะ late ball หรือ error bound แบบพิสูจน์ของ tail.

[ผลดิบที่ replay ได้](../../research-mission/late-scalar-stress-verification/results.json) · [แหล่งปฐมภูมิ](../../research-mission/late-scalar-stress-verification/PRIMARY_SOURCES.md) · [รายการ PDF](../../PAPER/late-scalar-stress/MANIFEST.json) · [คำสั่งและผลตรวจ](../../research-mission/late-scalar-stress-verification/VERIFICATION.txt).
