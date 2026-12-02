# Cross-ribbon — แรงไทดัลจากปลายริบบอนและสัญญาณสะท้อนในเขตปฏิสัมพันธ์

**ผลต่อภารกิจ:** วิวัฒน์สมการ Einstein 3+1 เฉพาะช่องสุญญากาศระหว่างริบบอนเยื้องศูนย์จากข้อมูลขาเข้าที่ต่อกันได้แบบ exact. สถานีและตัวสะท้อนอิสระแลกสัญญาณผ่านบริเวณที่สนามของทั้งสองพัลส์ซ้อนกันได้ในคำตอบเชิงตัวเลข. ที่ \(\alpha=1.50\) เวลาเดินทางไป–กลับสั้นกว่าชุดควบคุมแบนประมาณ **0.2165%** แต่รับ **หลังส่ง** บนนาฬิกาสถานี. ทฤษฎีแรงไทดัลอันดับแรกทำนายผลต่างได้ภายใน 1%; ไม่พบการขยายจากความไม่เชิงเส้นที่ทำให้การลดความหนาพัลส์เพิ่มผลต่างนี้. ผลไม่ครอบคลุมแกนสสาร ส่วนต่อภายนอก หรือ CTC.

## 1. ข้อมูลขาเข้า exact โดยไม่ตัดหาง Poisson

ใช้ \(L\) เป็นความยาวตามแกนริบบอน \(z\), ระยะเยื้อง \(d=.1L\), halfwidth \(w=.006L\), taper \(s=.025L\) จาก [Finite Gott](FINITE_GOTT.md). \(\lambda\) คือพลังงานต่อความยาวสูงสุดหลังอินทิเกรตพัลส์; \(c=1\), \(\alpha=4\pi G\lambda\) (SI หาร \(c^4\)). ให้ \(k(y')\ge0\) มีอินทิกรัล 1 ในแถบ \(y'\in[d/2-w,d/2+w]\), \(h(z')\) เป็น plateau 1 กับ taper โมโนโทนิกสองข้าง. เก็บ \(\int f=1\) สำหรับ smooth longitudinal bump \(f(q)\propto\exp[-1/(q(1-q))]\), \(0<q<1\). เปรียบเทียบ \(\ell/L=.01,.005\) โดยไม่เปลี่ยนพลังงานอินทิเกรตต่อความยาว.

พิกัดตัวแก้หารทุกความยาวด้วย \(\ell\) (แกน \(x\) คือทิศวิ่ง, \(y\) คือทิศเยื้อง). ใช้ \(u=t-x,\ v=t+x\), ลายเซ็น \(-+++\), \(g_{uv}=-1/2\). คลื่นบวกขาเข้ามี \(ds^2/\ell^2=-du\,dv+dy^2+dz^2+H\,du^2\) กับ \(H=f(u)\Re\Psi(y+iz)\). จุดนอก support,
\[
\Re\Psi(\zeta)=-\frac{2\alpha}{\pi\ell}
\int k(y')h(z')\log\lvert y'+iz'-\ell\zeta\rvert\,dy'\,dz'+C,
\]
ซึ่งมาจาก \(-\Delta\Phi=16\pi G\Sigma\). อีกคลื่นสลับ \(u,v\) แล้วสะท้อน \(y\). สูตรนี้คงหาง log ไว้ ไม่บังคับภายนอกกล่องให้เป็น Minkowski.

ทำ affine recenter ของแต่ละคลื่นก่อนใช้เป็นข้อมูล: \(y=Y+a(u)\), \(v=V+2a'(u)Y+B(u)\), \(a''=f\,\Psi'(a)/2,\ B'=f\,\Psi(a)+(a')^2\), ค่าการเลื่อนเริ่มศูนย์ในอดีตร่วม. ศักย์ใหม่คือ
\[
\overline H=f(u)\big(\Re\Psi(a+Y+iZ)-\Psi(a)-Y\Psi'(a)\big).
\]
ลบค่าและ gradient ที่ reference geodesic โดย coordinate transformation ไม่ลบความโค้ง. ในคลื่นเดี่ยว \(\sqrt{-\det g}=1\) ในพิกัด \(t,x,Y,Z\); \(\partial_\nu(\sqrt{-g}g^{\mu\nu})=0\) เพราะ profile เป็นอิสระจากพิกัด null คู่ตรงข้าม. บน \(t=0\) สองคลื่นแยกตาม \(x\) และพบกันที่ front ที่มีอนุพันธ์ทุกอันดับเป็นศูนย์. จึงได้ metric และ first jet จากคำตอบก่อนปฏิสัมพันธ์จริง, Hamiltonian/momentum constraints ตาม Gauss–Codazzi. อดีตก่อนเริ่มบนเส้น \(x=y=0\) เป็น Minkowski เปิด; เริ่มนาฬิกาและ mirror แบบ at rest ในบริเวณนั้นต่อเนื่องถึง \(t=0\).

### ขอบเชิงวิเคราะห์ของช่องว่างและ Jacobi ขาเข้า

จาก \(|\Psi'(a)|\le (2\alpha/\pi)\int_{\mathbb R}|b|/(b^2+z'^2)\,dz'=2\alpha\) สำหรับ \(a\) จริงในช่องว่าง, \(0\le a(u)\le\alpha/2\) ตลอด pulse โดย symmetry ของ \(f\) และการ bootstrap ว่ายังไม่ถึงสสาร. ในกล่องรัศมี \(R\ell\) แต่ละแกน จึงมีช่องว่างจาก support อย่างน้อย \(d/2-w-\ell(R+\alpha/2)>0\). อินทิเกรต \(\Psi''\) โดยส่วนตาม \(z'\) (อนุพันธ์ของ \(1/(y'+iz'-\ell\zeta)\)) เหลือเฉพาะ \(h'\) ที่สอง taper. \(\int|h'|=2\) และระยะตาม \(z\) ถึง taper อย่างน้อย \(L/2-s-\ell R\) ให้
\[
M_R=\frac{4\alpha\ell}{\pi(L/2-s-\ell R)}\ge\|D^2_{\perp}\Re\Psi\|_{\rm op},
\qquad -g^{tt}_{\rm in}\ge 1-f_{\max}M_RR^2 .
\]
ใช้ trace-free Hessian ของ \(\Re\Psi\) นอก support ซึ่ง operator norm คือ \(|\Psi''|\). คำนวณ coefficients จาก cap quadrature เพื่อลด cancellation ใกล้แกนและเทียบกับอินทิกรัล log-gradient โดยตรง. แบบดั้งเดิมที่ริบบอนยาวอนันต์และท่อน affine ล้วนมี \(\overline H=0\) ในช่องว่าง: ถ้าข้อมูลที่กำหนด patch มีเพียงส่วนนี้ ทั้งสอง metric เป็น flat ในเกจที่เข้ากัน จึงต้องให้ flat local development โดย uniqueness. นี่ไม่ปฏิเสธ identification ทั่วปริภูมิแบบ Gott.

ขณะยังเป็นคลื่นเดียว probe ที่สวนแนวมี \(u\) affine, \(Y''=\partial_Y\overline H/2\), screen Jacobi \(\mathcal D''=\tfrac12(\nabla_\perp^2\overline H)\mathcal D\) พร้อม \(\mathcal D(0)=I,\ \mathcal D'(0)=0\). Volterra bound ให้ \(\|\mathcal D-I\|_{\rm op}\le\cosh(\sqrt{f_{\max}M_R/2})-1\) ใน \(u\in[0,1]\); launch disk รัศมี 1 อยู่ในกล่องด้วย bound เดียวกันบน relative ray map. สำหรับกล่อง \(R=2.4,\alpha=1.50,\ell=.01L\) ช่องว่างอย่างน้อย \(0.0125L\), Jacobi norm error ต่ำกว่า .028. ขอบนี้กันการพับของ family ขาเข้าตามหลัก bi-Lipschitz สำหรับ disk ดังกล่าว ไม่ใช่ผลของ Jacobi congruence หลังชนหรือ event horizon.

## 2. วิวัฒน์ GR และวัดนาฬิกา

ใช้ vacuum wave gauge ของ [Lindblom et al., Eqs. 3–5](https://arxiv.org/abs/gr-qc/0512093). เก็บ \(g=B+h_{\mathrm{int}}\) โดย \(B=\eta+\overline H_+\,du^2+\overline H_-\,dv^2\) เป็นตัวอ้างอิงเพื่อหาอนุพันธ์เท่านั้น. ตั้ง \(h_{\mathrm{int}}=\partial_t h_{\mathrm{int}}=0\) บนข้อมูล exact และแก้ \(R_{\mu\nu}-\nabla_{(\mu} C_{\nu)}=0,\ C_\mu=g_{\mu a}g^{bc}\Gamma^a_{bc}\) ด้วย nonlinear principal symbol ของ \(g\). ไม่มี stress สองลำที่กำหนดขึ้นหลังชนในช่องว่าง. ใช้ method of lines, RK4, \(dt=dx/4\), อันดับ 4 สำหรับอนุพันธ์แกนเดียวและ stencil อันดับ 2 สำหรับ mixed spatial. ตรวจ \(C_\mu\), spatial SPD, \(g^{tt}<0\), และ sampled characteristic speed ทุก stage. คำนวณ **ทุกองค์ประกอบ Ricci โดยตรง** ที่จุดวัดจาก Riemann ของเมตริกและ time differencing อีกทาง ไม่ใช่ใช้ \(R=0\) หรือใช้ RHS ที่บังคับไปแล้วเป็น residual. ก่อนรับผลตรวจ reflection ของ mixed jets จาก first derivatives ที่ตำแหน่งนอกแกน.

ขอบนอกสองชั้นตรึงเฉพาะ \(h_{\mathrm{int}}\) ไม่ใช่ขอบ Einstein ที่ใช้แทนโลกจริง. ใช้ box r=2 และ r=2.4 ที่ \(dx\) เดียวกันทดสอบผลขอบ; วัดทั้งหมดที่มี |z|<.32 และก่อน t=.72, เก็บ slack \((R-2dx)-(.32+1.6\,t_R)>0\) โดย 1.6 เป็นค่าคัดกรองเหนือความเร็วที่ sample ได้ ไม่ใช่ interval proof. ทดสอบความละเอียด 4 ระดับ, พัลส์เดียวและ Minkowski. ใจกลางมี symmetry \((x,y)\mapsto(-x,-y)\) และ \(z\mapsto-z\), ดังนั้น fixed plane \(x=y=0\) มีเส้น geodesic ที่คงใน plane. สถานี \(z=0\) และ mirror ที่ระยะ proper \(D=.30\ell\) ในอดีตร่วมเริ่มตกอิสระ. ปล่อยเมื่อ \(\tau_S=.12\ell\), ติดตาม null root ขาไปจนตัด mirror และขากลับถึงสถานีเดิม; ไม่กำหนดเวลาเดินทางจากพิกัดข้ามคลื่น.

| \(\alpha\) และ \(\ell/L\) | \((\tau_R-\tau_S)/\ell\) | ส่วนต่างจาก flat ในหน่วย \(\ell\) | ทำนายจาก tidal อันดับแรก |
|---|---:|---:|---:|
| flat control | 0.600000000005 | \(4.65\times10^{-12}\) | 0 |
| 1.08, .01, finest | .599063303744 | \(-.000936696256\) | \(-.000940115944\) |
| 1.50, .01, finest | .598700871983 | \(-.001299128017\) | \(-.001305716589\) |
| 1.50, .005, \(dx=.10\) | .599348752233 | \(-.000651247767\) | \(-.000652858295\) |

ค่าตรงกลาง \(R_{abcd}R^{abcd}\ell^4\) ที่พิกัด \(t=.6\) ประมาณ .0607074 / .117159 สำหรับสอง \(\alpha\) (คลื่นเดียวเป็นศูนย์ถึง roundoff). ค่า invariant ไม่ได้ยืนยัน field equation โดยตัวเอง เพราะ cross-term มีได้ใน linear curvature. ที่ \(z=.4,t=.6,\alpha=1.50\) ค่าสูงสุดขององค์ประกอบ Ricci แบบพิกัดลดลง \(0.01349 \to 0.00649\to0.00315\to0.000827\), ขณะที่เมตริกบวกที่ไม่ได้วิวัฒน์ให้ \(0.00469\). ที่ \(\alpha=1.08\) ค่า finest \(0.000408\) เทียบ additive \(0.00243\). ขยายกล่องโดยคง \(dx=.1333\) ให้ echo ต่างต่ำกว่า \(10^{-9}\ell\) (ไม่ใช่ proof ของ convergence ทุกปริภูมิ). Ricci residual ยังไม่เป็นศูนย์และไม่ได้ตรวจ continuum ทั้งกล่อง; ไม่ใช้จำนวนหลักในตารางเป็น precision bound. ดู [ผลละเอียด](../../research-mission/cross-ribbon-verification/results.json).

## 3. ทำไมเวลาในชุดเปรียบเทียบลดเมื่อพัลส์บางลง

ใน fixed scaled experiment ให้ \(\varepsilon=\ell\Phi_{yy}(0)\), \(\Phi\) คือศักย์หนึ่งคลื่นที่อินทิเกรตตาม pulse และตรงนี้ \(y\) วัดในหน่วยความยาวเดิม. จาก cap expansion และ \(h_{\mathrm{int}}\) ไม่มี forcing ที่อันดับแรกใน \(\ell/L\), บน radar plane \(-g_{tt}=1+\varepsilon f(t)z^2+O((\ell/L)^2)\) ในหน่วยพิกัดที่หารด้วย \(\ell\). ฉะนั้น \(|dz/dt|=1+\varepsilon f(t)z^2/2+\cdots\) สำหรับ null และ mirror มี \(z''=-\varepsilon f(t)D+\cdots\) โดยตอนนี้ \(D=.30,\ s=.12,\ b=s+D,\ r=s+2D\) เป็นค่าที่ไร้มิติทั้งหมด. จากการเปลี่ยนเวลาเข้าพบ mirror และอินทิเกรตขากลับ,
\[
\frac{\delta\tau}{\ell}=-\varepsilon\left[
2D\int_0^b (b-q)f(q)\,dq
+\frac12\int_s^b f(q)(q-s)^2\,dq
+\frac12\int_b^r f(q)(r-q)^2\,dq\right]+O((\ell/L)^2).
\]
clock at \(z=0\) ไม่มี correction อันดับแรก. การลด \(\ell\) ครึ่งหนึ่งที่ \(dx=.10,\alpha=1.50\) ลดส่วนต่าง **ในหน่วยจริง** เหลือประมาณ .2506 เท่า, สอดคล้อง \(\delta\tau=O(\ell^2/L)\) เมื่อย่อระยะ mirror และจังหวะปล่อยตาม \(\ell\). เป็นผลเฉพาะตระกูลการวัดนี้: ไม่ใช่ขอบของ optical path ที่ยาว \(O(L)\) หรือปรับสถานีคงระยะเดิม. Echo ที่จะถึงก่อนส่งต้องทำให้ \(\tau_R-\tau_S<0\), ไม่ใช่แค่ \(\delta\tau<0\).

## 4. ด่านที่เปลี่ยนโจทย์ย้อนอดีตจริง

ไม่เพิ่มความละเอียดของ echo นี้เพื่อหวังให้กลับก่อนส่ง. สำหรับแผ่นเตรียม \(\Sigma\) ที่ achronal ใน **ปริภูมิเวลาที่เสนอทั้งหมด**, หากเหตุการณ์อ่าน \(R\in D^+(\Sigma)\) ต่อให้เส้นทางสัญญาณออกจากแพตช์ไปก็ไม่ย้อนถึงจากการเลือกภายหลัง \(S\) ได้: \(R\ll S\preceq R\) ให้ timelike loop ผ่าน \(R\) ด้วย push-up; วนย้อนหลังโดยไม่เจอ \(\Sigma\) ขัดกับนิยาม \(D^+\). ต่อให้ระบุ extension ที่จุดอ่านอยู่นอก \(D^+\) ได้ ยังต้องแสดงว่าการเลือกบิตทั้งสองแบบไม่ถูกกำหนดโดยเงื่อนไขขอบอนาคตและเปลี่ยนบันทึกก่อนส่งโดยนับทุก outcome.

**ทดลองถัดไปหนึ่งขั้น:** ก่อนวิวัฒน์ทั้งวงหรือเพิ่มเอฟเฟกต์ควอนตัม ให้สร้าง/คัดแผนที่ **ทางออกสู่ภายนอก** ที่ใช้ข้อมูล Einstein–matter ชุดเดียวพร้อมขอบ/asymptotics ที่ระบุได้; วางสถานีและเหตุการณ์อ่าน แล้วพิสูจน์ว่า candidate ไม่ติด \(D^+\) gate หรือไม่. ถ้าคิดจะขยายเฉพาะคลาสริบบอนบวก เลือก finite kinetic null sources โดยมีทางผ่าน caustic ที่อธิบายได้ ([Pretorius–East](https://doi.org/10.1103/PhysRevD.98.084053) เป็นเกณฑ์เทียบชนตรง), ตรวจ layout เยื้องศูนย์และ physical boundary แยกจาก anchor ในช่องว่าง. ยังไม่มีส่วนต่อดังกล่าวในผลปัจจุบัน และการไม่มีหลุมดำในกล่องไม่ใช้เป็นหลักฐานว่ามีช่องทางย้อนเวลา.

[Verification](../../research-mission/cross-ribbon-verification/VERIFICATION.txt) · [Primary sources](../../research-mission/cross-ribbon-verification/PRIMARY_SOURCES.md) · [Council](../../research-mission/cross-ribbon-verification/COUNCIL.md)
