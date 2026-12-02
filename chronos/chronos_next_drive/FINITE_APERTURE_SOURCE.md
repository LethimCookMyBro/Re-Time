# Finite-aperture retarded source: เวลาต่างกันไม่ได้แปลว่าย้อนเวลา

**คำถาม:** พัลส์สองขาที่สร้างจากแหล่งจำกัดและนับแรงถอยครบ ทำให้สถานีเดิมรับก่อนเลือกได้หรือไม่? เปรียบเทียบ ON/OFF บนการเตรียมก่อนเลือกเดียวกัน ไม่สั่งให้ metric เปลี่ยนเครื่องหมายเอง แบบจำลองนี้เป็น Einstein เชิงเส้น (1PM) ของแหล่ง kinetic ไม่ใช่พัลส์ Maxwell ที่คำนวณ coupled กับสสาร

## 1. แหล่งและการอนุรักษ์

ใช้ \(c=1,\ \eta={\rm diag}(-1,1,1,1)\). ให้ \(s=\pm1\) เป็นทิศตามแกน \(x\), พัลส์มี \(k=(E,sE,0,0)\). ตัวปล่อยและตัวรับเริ่มอยู่นิ่ง มวล \(M_e,M_a\). หลังปล่อยและหลังดูดกลืนตามลำดับ:
\[
p_e=(M_e-E,-sE,0,0),\qquad p_a=(M_a+E,sE,0,0).
\]
มีมวลพัก \(\sqrt{M_e^2-2M_eE}\) และ \(\sqrt{M_a^2+2M_aE}\); ใช้ \(0<E<M_e/2\). บนขาเส้นตรง \(T^{\mu\nu}=p^\mu p^\nu\delta^3(\mathbf x-\mathbf z(t))/p^0\) พร้อมช่วงเวลาอายุขา อนุพันธ์ใน distribution ให้ \(p^\nu\delta_4\) ที่ต้นขาและ \(-p^\nu\delta_4\) ที่ปลายขา ผลรวมที่แต่ละจุดเป็นศูนย์ เพราะ \(p_e+k=p_{e,\rm in}\) และ \(p_a=p_{a,\rm in}+k\). โมเมนตัมรวมของกราฟเดียวเป็นศูนย์ในกรอบนี้ตลอด และพลังงานรวมไม่เปลี่ยน ไม่ได้บังคับให้สสารและพัลส์อนุรักษ์แยกกันระหว่างถ่ายโอน

คอนโวลูชัน **ทั้งกราฟ** ด้วยเคอร์เนลผลคูณ \(w\propto\prod_{\alpha}e^{-1/(1-(a_\alpha/d_\alpha)^2)}\) เมื่อ \(|a_\alpha|<d_\alpha\) และศูนย์นอกช่วง ให้ ensemble เรียบที่มี aperture จำกัด, \(\partial_\mu T^{\mu\nu}=0\) และ DEC บน Minkowski โดยยังมีตัวปล่อย/รับก่อน–หลังพัลส์. ใน ON ใช้สองชุดแยกวางที่ \(y=\pm0.55\); ใน OFF มวลเท่าเดิมอยู่ที่ตำแหน่งเดิมก่อนเลือก. ไม่เอา exact plane wave มาคูณหน้าต่าง. ไม่ได้สร้างตัวขับสวิตช์, สถานีกลไกจริง, diffraction หรือการดูดกลืนเชิง Maxwell; เส้นแสงของแหล่งเป็น \(\eta\)-null ที่อันดับศูนย์ ไม่ได้ตรงกับรูปร่างกรวยแสงของ metric ที่แก้แล้วทุกจุด. การเบนของ trajectory และการอนุรักษ์ใน \(g\) ต้องแก้ที่อันดับถัดไป

สำหรับ emission vertex ที่เลื่อน \((t_e+a_t,\mathbf e+\mathbf a)\) ด่านอนุญาตเริ่มที่ \(t_e-d_t-t_S>\|\,|\mathbf e-\mathbf X_S|+\mathbf d\|_2\) ต่อขา. นี่ตรวจ **ทุก** จุดใน support แม้เคอร์เนลสมมาตรรอบเวลา emission. ไม่สมมติว่าข้อมูล Cauchy ครบถ้วนสองชุดเหมือนกันแต่ให้สองอนาคตอัตโนมัติ; การเลือกระหว่าง ON/OFF ยังเป็นสวิตช์ที่กำหนดในแบบจำลอง. สนามต่างของอุปกรณ์จริงอาจเริ่มหลังเลือกแต่ก่อนพัลส์ถ้า controller เองมี stress ต่างกัน

## 2. คำตอบ retarded และเกณฑ์ที่ห้ามย้อนใน proxy

\[
\bar h^{\mu\nu}(t,\mathbf x)
=4G\int\frac{T^{\mu\nu}(t-|\mathbf x-\mathbf y|,\mathbf y)}{|\mathbf x-\mathbf y|}\,d^3y.
\]
เลือกร่วมเฉพาะ retarded solution ไม่มี homogeneous field สาขาใดสาขาหนึ่ง. ที่แต่ละการเลื่อน กรีนให้ denominator \(D=R(1-\mathbf n\cdot\mathbf v)\). สำหรับขามวลตามแกน \(D=\sqrt{d_x^2+(1-v^2)d_\perp^2}\), โดย \(\mathbf d=\mathbf x-\mathbf z_{\rm extrapolated}(t)\). สำหรับขาแสง \(D=t-t_e-s(x-x_e)\) หลังรวม shifts; ประเมินนอก beam slab. หน้าสวิตช์ retarded ที่ต้น/ปลายคือ \(t_e+R_e\), \(t_e+L_b+R_a\). แบ่ง Gauss integration บนเวลาเลื่อนที่หน้าพอดี; ลบ rest term เฉพาะช่วงที่เข้า recoil แล้ว. \(\Delta\bar h=0\) ก่อนหน้าสนามรุ่นนี้: infimum ที่สถานีคือ \(\min_e[t_e-d_t+\mathrm{dist}(\mathbf X_S,\mathbf e+[-\mathbf d,\mathbf d])]\). นี่คือ **ขอบ support ที่อนุญาต** ไม่ใช่การรับประกันว่าตัวตรวจจะอ่านได้ ณ ขอบนั้น

แยกสิ่งที่รู้จากตัวเทียบ: ใน retarded Lorenz chart แต่ละขามีเวต \(w\ge0\) และ \(m^2=-p^2\ge0\). สำหรับ algebraic proxy \(g=\eta+h^{(1)}\), trace reversal ให้
\[
g[Z,Z]=\left(1+\tfrac12\int w m^2\right)\eta[Z,Z]+\int w(p_\mu Z^\mu)^2.
\]
ดังนั้นไม่มีเวกเตอร์ \(\eta\)-spacelike ที่เป็น causal ใน proxy. เทียบได้กับข้อสังเกต NEC อันดับนำ [Visser–Bassett–Liberati](https://doi.org/10.1063/1.1301601); ไม่ใช่ theorem GR แบบ nonlinear หรือ gauge-independent pointwise cone comparison. ในชาร์ตร่วมนี้ตั้ง
\(A=(\bar h^{00}+\bar h^{xx})/2,\ B=\bar h^{0x},\ C=(\bar h^{00}-\bar h^{xx})/2\).
จึง \(h_{00}=h_{xx}=A,\ h_{0x}=-B,\ h_{yy}=h_{zz}=C\), \(|B|\le A\), \(0\le C\le A\) และ
\(g^{-1}(dt,dt)=-(1+A)/(1-A^2+B^2)\). ถ้า \(A<1\) ทุกจุด \(t\) เป็นฟังก์ชันเวลาเดียวทั่ว proxy; future-directed signal ไม่กลับถึงเวลาเดิมหรือต่ำกว่า. แม้ไม่มี global weak bound สำหรับพารามิเตอร์หนึ่ง ในแต่ละส่วนที่ proxy เป็น Lorentzian ที่นิยาม \(t\) ได้ ก็ยังมี common \(t\) ด้วยข้อเปรียบเทียบกรวย. นี่ไม่ตัดส่วนต่อของ spacetime จริงที่ไม่ได้จำลอง

**ขอบทั่วทั้ง proxy:** ให้ \(K_s,K_t\) เป็นเคอร์เนลเรียบ normalized, \(K_s\le\kappa_s, K_t\le\kappa_t\), ใช้เวตบน \([-1,1]\) มี normalization \(>0.42\) จาก lower Riemann sum. สำหรับ \(R_*=(3/(4\pi\kappa_s))^{1/3}\),
\[\sup_X\int K_s(a)/|X-a|\,d^3a\le U_* = 3/(2R_*).\]
แทน density ด้วยบอลรัศมี \(R_*\) เต็มถึง \(\kappa_s\) ทำให้อินทิกรัลไม่ลด: ผลต่างด้านในและนอกมีเครื่องหมายตรงข้าม น้ำหนักเทียบกับ \(1/R_*\) ให้ผลตามนี้. สำหรับมวลใช้ \(D\ge\sqrt{1-v^2}|\mathbf x-\mathbf z_{\rm extrapolated}|\) และนับ rest+recoil แบบ upper bound; สำหรับแสงใช้รูปอินทิกรัลตามขาอายุ \(L_b\) ด้วย \(K_t\le\kappa_t\). ได้
\[
A\le A_* = 2G U_*\sum_b\left[2E_b L_b\kappa_t+
\sum_{j=e,a}\left(M_j+\frac{p_j^0(1+v_j^2)}{\sqrt{1-v_j^2}}\right)\right].
\]
ใช้ได้แม้ใน slab ที่ตัว quadrature ไม่ประเมิน. \(\|h\|_2\le2A_*\); เส้นส่งคำสั่งตรงที่ความเร็วต่ำกว่า \(\sqrt{(1-2A_*)/(1+2A_*)}\) เป็น timelike ใน proxy ถ้า \(2A_*<1\). การขยาย \(G\) จนตัว bound เกิน 1 ไม่ใช่ CTC หรือการสูญเสียความเสถียรของระบบจริง. หาก metric Lorentzian ที่แก้จริงบน manifold เดียวต่างจาก proxy ใน spatial block น้อยกว่า 1 ใน operator norm ทั่วโดเมนที่เกี่ยวข้อง, spatial block ยัง positive definite, ดังนั้น \(dt\) ยัง temporal; **ยังไม่ได้คำนวณ bound ของ remainder นั้น**

## 3. นาฬิกาสถานีกับ transponder ตกอิสระ

สมมติสถานี \(X_S\) และ transponder \(X_M=X_S+L\) เริ่มหยุดนิ่งในชาร์ตร่วมที่ \(t_S\), transponder ตอบทันทีและละเลย backreaction ของโพรบ. null legs อ้างอิง \(k_\pm=(1,\pm1,0,0)\); เวลาสะท้อนและรับอันดับศูนย์ \(t_I=t_S+L, t_R=t_S+2L\). ความเบน transverse ของปลายทางกระทบเวลาถึงที่อันดับสอง. อันดับแรก:
\[
\Delta\tau=2L+\tfrac12\sum_{\pm}\int h(k_\pm,k_\pm)\,d\ell
+2\delta x_M(t_I)-\delta x_S(t_R)-\delta x_S(t_S)
-\tfrac12\int_{t_S}^{t_R}h_{00}(u,X_S)\,du.
\]
ใช้ \(\delta x_S(t_S)=0\) จากการเตรียมร่วม. Geodesic ให้ \(\ddot{\delta x}=\tfrac12\partial_x h_{00}-\partial_t h_{0x}\); อินทิเกรต by parts สำหรับเทอมหลัง. เทอม endpoint กับ lapse สำคัญ: pure gauge \(h=2\partial_{(\mu}\xi_{\nu)}\) ที่ \(\xi,\partial\xi\) หายที่ \(t_S\) เปลี่ยน null integrals ได้ แต่ \(\delta x=-\xi^x\) กับ clock lapse ยกเลิกครบ. ทดสอบด้วย pure gauge ไม่เป็นศูนย์และด้วย constant metric. เงื่อนไขนี้ไม่แทนความจำเป็นของ mirror coupling หรือ noise ในการทดลองจริง

## 4. ผลที่ตรวจซ้ำ

- Fixture หลัก: ตำแหน่งสถานี \((-0.8,0.05,0.95)\), MIRROR \((2.5,0.05,0.95)\), \(t_S=-3.2\), \(L_b=2.4,E=0.22,M_e=1,M_a=1.25,G=2\times10^{-4}\). เวลาประจำสถานี OFF **6.60245102898** และ ON **6.60262710405**; ON–OFF **+0.000176075077**. สองกริดละเอียดสุดต่างกัน 1.2e-08. ในกรอบหน่วยเดิม \(t_{\rm front}\ge 0.658009112\), สี่ sample ก่อนขอบตรงกันทุกบิต; trigger speed ไม่เกิน 0.771582436c ต่ำกว่า timelike certificate 0.829575894c ใน proxy.
- ขอบ \(h_{00}\) ทั่วทั้ง proxy **0.0923482242**; เฉพาะเส้นโพรบจาก exterior bound **0.00729634221**. มี temporal function ทั่วแบบจำลอง ไม่ใช่แค่เส้นที่สแกน. แยก numerical spot-check จาก proof: ค่า residual สูงสุดแบบ stencil ละเอียดบนสี่จุดนอกสสาร \(\partial_\mu\bar h^{\mu\nu}\): 6.19e-12; \(\Box\bar h\): 1.39e-09.
- **พบการสลับเครื่องหมายของผลต่าง ON–OFF ไม่ใช่ threshold ของ CTC:** ที่ baseline คงที่ \(L=8\), \(y=0.55,z=0.35,t_S=-4,G=2\times10^{-6}\), ทดลองตำแหน่งสถานีหลายจุดและยืนยันสี่จุดบนกริดอีกระดับ. ที่ \(x_S=1.1\) ผลต่าง +2.37472e-06; ที่ \(x_S=1.2\) ผลต่าง -0.000244613. ส่วนต่างกริดสูงสุดตามสี่จุด 2.58e-07 (ไม่ใช่ rigorous error bound). ที่ \(x_S=1.60\) ค่า ON **16.00056427430** เทียบ OFF **16.00090369564**, ผลต่าง **-0.000339421334** แม้ผลต่าง null-leg +2.54875e-05; endpoint -0.00036207 เป็นตัวเปลี่ยนเครื่องหมาย. ทั้งคู่รับหลังส่ง. เราเลือก geometry นี้จาก exploratory scan ไม่ได้อ้าง uniqueness ของราก
- เทียบขนาด: contrast หลัก \(\Delta\tau\simeq4.002G_N E_{\rm pulse}/c^5\) เมื่อคงอัตราส่วนไร้มิติเดิม. สำหรับพลังงานพัลส์ 1 kJ ตัวคูณนี้ให้ราว 1.1e-49 s; ไม่ใช่คำพยากรณ์การวัดจริงและไม่ใช่ universal bound เมื่อเปลี่ยน geometry.

ถ้า \(R\) อยู่ก่อน \(S\) บนสถานีจริง (\(R\ll S\)) และสัญญาณ future-causal จาก \(S\) ถึง \(R\), push-up ให้ \(R\ll R\): ตัวรับต้องอยู่ในบริเวณละเมิด chronology เอง ไม่พอแค่พบ CTC ที่อื่น. ใน flat time quotient period \(8\) ให้สถานี \((t\bmod8,0,t/2)\), ส่งที่ \((4,0,2)\), สะท้อนที่ \((6,\sqrt3,1)\) แล้วถึง lift \((8,0,0)\) ของบันทึกที่ \((0,0,0)\). สองขาเป็น future null, สถานีไม่ซ้ำเหตุการณ์ และ \(\tau_R-\tau_S=-\sqrt3\,\mathrm{period}/4\). **ผ่านด้านเรขาคณิตเท่านั้น**: quotient กำหนดวงไว้แต่ต้น ไม่มีการสร้างมันด้วยพัลส์หรือการเลือกบิตจากตัวขับร่วม

ตัวทดสอบช่องข้อมูลที่ไม่อาศัยสัญญาณสมบูรณ์: ในหน้าต่างก่อนเลือก กำหนดผล \(r\) รวม miss/error. ถ้า \(P_b(r)\) จาก open loop ใช้เป็นโมดูลเดิมกับทุกนโยบาย \(b=f(r)\), ต้องมี \(\sum_r P_{f(r)}(r)=1\). ความเบี่ยง normalization สูงสุดเหนือ \(f\) เท่ากับ \(\tfrac12\sum_r|P_1(r)-P_0(r)|\) โดยเลือก \(f=1\) เฉพาะผลที่ \(P_1>P_0\) (หรือกลับการเลือก). ถ้าผลต่างไม่เป็นศูนย์ ต้องตรวจว่ามีการเปลี่ยนช่องตามนโยบายหรือคัด trial; ไม่ใช่ข้อห้ามต่อทุกแบบจำลองที่ไม่ยอมให้ composition นี้. เทียบ [Baumeler–Wolf, one-party consistency](https://arxiv.org/abs/1507.01714)

## 5. ข้อมูลเริ่มต้น exact และด่านถัดไป

บนแผ่นร่วมก่อนเกิดพัลส์ ตั้ง \(K_{ij}=j_i=0\), \(q\ge0\) ผลรวมมวลคอนโวลูชันเชิงพื้นที่. ให้
\[
\psi=1+\frac G2\int q(y)/|x-y|\,d^3y,\quad
\gamma_{ij}=\psi^4\delta_{ij},\quad \rho=q\psi^{-5}.
\]
\(\Delta\psi=-2\pi G q\) ให้ \(R=-8\psi^{-5}\Delta\psi=16\pi G\rho\) แบบ exact, momentum constraint เป็นศูนย์, \(M_{\rm ADM}=\int q=4.5\) พร้อมหางร่วมไม่แบน. \(\gamma_{ij}\) ตรงกับสนาม retarded ก่อนปล่อยที่อันดับแรก (ตรวจ residual \(O(G^2)\)). นี่แก้ **constraints บนแผ่นเดียว** ไม่ใช่คำตอบ nonlinear ที่วิวัฒน์ตามกราฟครบ. อนุรักษ์พลังงานแบบ positive kinetic, common \(t\) และผลต่าง echo ทั้งสองเครื่องหมายจึงบอกให้เลิกไล่ผลต่าง echo เป็นด่าน CTC

ผู้สมัครทดสอบถัดไป: finite-duration quantum source ที่คำนวณจาก action รวมทั้ง pump เช่น scalar mode \(\phi\) ใน incoming vacuum แลกพลังงานกับ dynamical pump \(\chi\) ผ่าน \(g\chi^2\phi^2/2\). เริ่มจาก Ward identity ของ total renormalized stress ที่คำนวณด้วย renormalization เดียวกันและทดสอบว่าทั้งระบบ (ไม่ใช่ \(\Delta T\) หรือ stress ของ \(\phi\) อย่างเดียว) ให้ retarded negative null projection ได้หรือไม่ พร้อมภาระของ pump และ quantum bounds. ผ่านด่านนี้ก็ยังไม่ได้เวลาเป็นลบ: ต้องแสดงเส้นส่งจริงที่ระยะไม่เป็นศูนย์ออกจาก common-time obstruction ก่อนจะอ้างการรับก่อนเลือก. ไม่มีหลักฐานแล็บหรือการรับบิตย้อนหลังในรอบนี้

[Verification](../../research-mission/finite-aperture-source-verification/VERIFICATION.txt) · [Numerical data](../../research-mission/finite-aperture-source-verification/results.json) · [Independent review](../../research-mission/finite-aperture-source-verification/COUNCIL.md) · [Literature screen](../../research-mission/finite-aperture-source-verification/PRIMARY_SOURCES.md) · [PDF manifest](../../PAPER/finite-aperture-source/MANIFEST.json)
