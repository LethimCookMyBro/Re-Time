# CHRONOS-X · สิ่งที่ข้อมูล Li–Yu กำหนดได้สำหรับนาฬิกาภายนอก

**ข้อสรุป:** ข้อมูลปลาย Kerr บนผิวตั้งต้นคำนวณขอบของส่วนที่มาจากปลายนอกเพียงส่วนเดียวได้ทุกละติจูด. การผ่านขอบนี้บอกแค่ว่าข้อมูล **ชิ้นนอก** ไม่พอ ไม่ได้ออกจากการพัฒนาที่ข้อมูลตั้งต้นทั้งผืนกำหนด และไม่ได้เปิดทางกลับอดีต. กฎ first-exit ยังตัดทางอ้อมผ่าน extension ที่รักษาผิวเตรียม achronal เมื่อเหตุการณ์อ่านอยู่ใน Cauchy future เดิม.

[แหล่งปฐมภูมิ](../../research-mission/li-yu-causal-front-verification/PRIMARY_DISCOVERY.md) · [ผลคำนวณ](../../research-mission/li-yu-causal-front-verification/results.json) · [Verification](../../research-mission/li-yu-causal-front-verification/VERIFICATION.txt)

## 1. Initial data จริงและขอบเขตที่ทดสอบ

[Li–Yu (2015), Main Theorem §1.2, construction §5](https://annals.math.princeton.edu/2015/181-2/p06) ให้ vacuum constraints บน \(\Sigma_0\simeq\mathbb R^3\), cap flat, short-pulse region, วงแหวนปรับ constraint และปลาย \(A=\Sigma_K\) ที่เป็น induced \((\bar g,\bar k)\) ของ Boyer–Lindquist (BL) \(t=0,r\ge r_2>r_+(m,a)\) เมื่อ deformation เล็กพอ. ไม่มี trapped surface บน \(\Sigma_0\) และเกิดในอนาคตภายใต้ vacuum evolution. \(m,a\) มาจากการ balance ไม่ใช่สปินที่เลือกตามใจ. ไม่ได้ระบุว่าผิวด้านในหรือภายในขอบฟ้าเป็น analytic Kerr extension. เราคำนวณ \(D^+_{\mathrm{ref}}(A)\) ใน **Kerr exterior ที่ใช้เป็น reference**. ช่วงเปิดก่อน front ฝังใน Li–Yu development โดย local Cauchy uniqueness; หลัง front ไม่มีหลักประกันจาก \(A\) อย่างเดียว แม้ยังอยู่ในโลกที่ข้อมูลทั้ง \(\Sigma_0\) กำหนด.

## 2. Exact outward front จาก finite cut

ให้ \(G=c=1,\ |a|<M,\ r\ge R_0>r_+\), \(R_0=r_2\) ใน Li–Yu setup. เขียน \(S=r^2+a^2\), \(\Delta=S-2Mr\), \(\rho^2=S-a^2\sin^2\theta\), \(\mathcal A=S^2-a^2\Delta\sin^2\theta\), \(\Omega=2Mar/\mathcal A\). Exterior metric เขียนใน ADM form ว่า
\[
 ds^2=-\frac{\rho^2\Delta}{\mathcal A}dt^2
      +\frac{\rho^2}{\Delta}dr^2+\rho^2d\theta^2
      +\frac{\mathcal A\sin^2\theta}{\rho^2}(d\phi-\Omega dt)^2.
\]
ดังนั้น \(dt\ge\sqrt{\mathcal A}\sqrt{dr^2+\Delta\,d\theta^2}/\Delta\) ทุก future causal curve; equality ใช้ \(d\phi=\Omega dt\). สำหรับ cut ที่รวมทุก \(\phi\) นี่คือ 2D optical travel cost จริง ไม่ใช่ radial path ที่บังคับ \(\phi\) คงที่.

null normals ออกจาก cut \(t=0,r=R_0\) มี \(E=1,L_z=0,p_\theta=0\) ตอนเริ่ม, \(Q=-a^2\cos^2 b\) โดย \(b\) คือ launch latitude coordinate \(\theta_0\). ใช้ [Gralla–Lupsasca, Eqs. (7)–(10)](https://arxiv.org/pdf/1910.12881v3), ให้
\[
 D(r,b)=\sqrt{S^2-a^2\Delta\sin^2b},\quad s=|a|\int_{R_0}^r\frac{dx}{D(x,b)},
 \quad Y_{ss}=-\sin Y\cos Y,\quad Y(0,b)=b,\quad Y_s(0,b)=0 .
\]
\(\theta=Y,\ p_\theta=|a|Y_s,\ \mathcal A=D^2+\Delta p_\theta^2\). รัศมีเพิ่มทางอนาคต. เวลาบน generator คือ
\[
 T(r,Y(s,b))=\int_{R_0}^r\left(\frac{D}{\Delta}+\frac{p_\theta^2}{D}\right)dx .
\]
ไม่ใช้ principal rays แทน: principal rays ออกจาก cut ที่มุมนอกแกนมี \(p_\phi\ne0\).

**ทุกละติจูด ไม่มี caustic บน exterior:** \(D^2\ge r^4+a^2r^2+2Ma^2r\ge r^4\), \(\Delta\le r^2\), จึง \(s\le\sigma=|a|/R_0<1\), \(|s_b|\le\sigma^3/6\), \(|Y_s|\le\sigma/2\). ที่ \(s\) คงที่ Jacobi derivative \(U=Y_b\) มี \(U_{ss}+U=(1-\cos 2Y)U\), \(U(0)=1,U_s(0)=0\). ก่อนศูนย์แรก Duhamel kernel \(\sin(s-u)\ge0\) จึง \(U\ge\cos s\); ศูนย์แรกไม่เกิดในช่วง. ที่ \(r\) คงที่
\[
 \frac{\partial\theta}{\partial b}\ge\cos\sigma-\sigma^4/12>0.4569 .
\]
แกนและ equator คงที่ตาม ODE; label อะซิมัท \(\phi_f\) ถูกเลื่อนแบบ \(\phi_f+\Phi(r,b)\). แผนที่บน sphere จึง invert ได้ทั่ว (limit ที่แกน smooth); ไม่สรุปจาก mesh อย่างเดียว.

**global earliest arrival / exact reference domain:** variation ของ null generators รักษา \(p\cdot J=0\) ตั้งแต่ cut, แม้เปลี่ยน parameter ให้หยุดที่รัศมีคงที่ (bump ของ tangent null ไม่เปลี่ยน contraction). เพราะ \(p_t=-1,p_\phi=0\) จึง \(p=-dt+dT\), \(T_r=D/\Delta,\ T_\theta=p_\theta\). จาก eikonal, \(u=t-T(r,\theta)\) ไม่ลดบนเส้น future causal. เส้นที่ออกจาก \(r=R_0\) หลัง \(t=0\) จะมี \(u\ge0\) ที่ทุกจุดต่อจากการข้ามครั้งสุดท้าย นอกจากนี้ Kerr exterior \(r>r_+\) มี \(t=0\) เป็น Cauchy: \(|dr/dt|\le\Delta/\sqrt{\mathcal A}\le\Delta/r^2\), จึงหนีไป infinity หรือถึง \(r_+\) ใน finite \(t\) ไม่ได้; บน compact radial band ความเร็วเชิงมุมตาม round-sphere metric มีขอบเขต. ดังนั้นอดีตของ \(0\le t<T\) ต้องเจอ \(t=0,r>R_0\), ส่วน \(t>T\) มี past null normal ที่ shift ด้วย Killing time ไปตัด \(r=R_0\) ที่ \(t>0\) แล้วต่อไปถึง \(r<R_0\) บน initial slice. กรณี \(t=T\) ใน Kerr reference นับอยู่ใน \(D^+(A)\) เมื่อรวม edge \(r=R_0\): ถ้าจะหลบ \(A\) ต้องตัด \(r=R_0\) ที่ \(t>0\) ซึ่ง \(u=0\) ไม่ยอม. สำหรับ Li–Yu เราใช้ช่วงเปิดเพื่อไม่สมมติ global extension หรือ regularity ของผิวจากข้อมูลชิ้นนอกอย่างเดียว.

**exact latitudinal interval:** \(p_\theta<0\) บนซีกเหนือภายในสำหรับ \(a\ne0,r>R_0\), ดังนั้น \(T_{\rm pole}\ge T(r,\theta)\ge T_{\rm eq}\). ที่ equator \(D=\sqrt{r^4+a^2r^2+2Ma^2r}\); pole มี \(D=S\). ความต่าง clock-coordinate finite แม้ใกล้ horizon:
\[
 \int_{R_0}^r \frac{a^2}{2(x^2+a^2)}\,dx
 \ \le T_{\rm pole}-T_{\rm eq}\
 =\int_{R_0}^r\frac{a^2\,dx}{x^2+a^2+\sqrt{x^4+a^2x^2+2Ma^2x}}
 \ \le \frac{a^2}{2}\left(\frac1{R_0}-\frac1r\right).
\]
เมื่อ \(a=0\), \(T=r-R_0+2M\log[(r-2M)/(R_0-2M)]\). pθ ไม่คงที่ระหว่างแกนและ equator, จึงไม่ใช้การประมาณรัศมีล้วนกับทุกมุม. Engine ใช้ time-reflection ของ atlas ขาเข้าที่ตรวจแล้วตาม [derivation เดิม](INCOMING_KERR_CORNER.md), ส่วน independent oracle ใช้คำตอบ elliptic \(Y=\mathrm{atan2}(\sin b\,{\rm cn}(s|\sin^2b),\cos b)\) และ adaptive quadrature.

## 3. Clock ที่อ่านได้และตัวควบคุมไป–กลับปกติ

สำหรับสถานี \((r,\theta,\phi)\) คงที่นอก ergoregion, นาฬิกาเริ่มที่จุดตัดกับ \(\Sigma_0\) มี \(\tau_*=\sqrt{1-2Mr/\rho^2}\,T\). สำหรับ ZAMO ที่ \(r,\theta\) คงที่, \(d\phi/dt=\Omega\), \(\tau_*=\sqrt{\rho^2\Delta/\mathcal A}\,T\); จึงใช้ได้แม้นาฬิกาที่ตรึง \(\phi\) ไม่เป็น timelike. การข้าม \(\tau_*\) หมายถึงเสีย **provenance จากข้อมูลชิ้นเดียว** ไม่ใช่ \(\Delta\tau<0\) และไม่ใช่เวลาเกิด instability/CTC.

ตัวเลขอ้างอิงที่ \(M=1,a=.05,R_0=3,r=4\) (benchmark ไม่ใช่ค่าที่ Li–Yu ฟิกซ์ไว้): static equator \(\tau_*=1.686766085786M\), pole \(1.686971487206M\); BL time spread \(0.000104146646614M\). ใกล้ extremal ใช้เพื่อ stress-test สูตรเท่านั้น ไม่อ้างว่า Li–Yu gluing ครอบสปินสูง. ใน control ใช้ courier ไปถึง \(r_m=4.2M\) และกลับสถานี \(4M\) ที่ \(\phi\) เดิมบน equator ด้วย \(dt/|dr|=\eta\sqrt{g_{rr}/(-g_{tt})}\), \(\eta=1.1\). Norm ต่อ \(|dr|=1\) คือ \((1-\eta^2)g_{rr}<0\), อนาคตโดย \(dt>0\); มุมเลี้ยวทำให้เรียบได้. \(\Delta\tau_\mathrm{return-send}=+0.607574302293M\), ยังอยู่ก่อน front \(0.404485349178M\) ที่จุดรับ และทั้งเส้นทางอยู่ใน wedge เพราะ \(T_r>0\) ที่ \(\theta\) คงที่. นี่เป็นตัวควบคุม timing ของเส้นทาง ไม่ได้จำลอง transducer, photon emission หรือ payload backreaction.

## 4. เหตุใดการต่อ spacetime ไม่เปิดทางให้เหตุการณ์อ่านเดิม

ให้ \(U\) เป็น old open time-oriented vacuum development, \(U\hookrightarrow N\) isometric เปิดและรักษา time orientation, \(S\subset U\). จากนิยาม domain,
\[
 D_U^+(S)\subseteq D_N^+(S)\cap U.
\]
จริงเพราะ past-inextendible causal curve ใดใน \(N\) จาก \(p\in U\) เมื่อเก็บ connected initial segment ใน \(U\) ก่อนออกครั้งแรก จะเป็น past-inextendible **ใน \(U\)**; ถ้ายังอยู่ใน \(U\) ก็เช่นกัน. ถ้า \(p\in D_U^+(S)\) ส่วนแรกต้องชน \(S\) ก่อนทางอ้อมนอก \(U\). ไม่ใช่การสมมติว่า extension ใหม่ globally hyperbolic ทั้งหมด.

ใน smooth Lorentzian \(N\) ที่รักษาผิวตั้งต้น \(\Sigma_0\) achronal, สมมติ \(R\in D_U^+(\Sigma_0)\setminus\Sigma_0\) เป็น earlier read และ \(R\ll I\) ตามนาฬิกาเดิม. ช่องทาง causal \(I\to R\) จะให้ \(R\ll R\) (push-up). วน timelike loop ไปอดีตซ้ำได้โดยไม่ผ่าน \(\Sigma_0\) (มิฉะนั้นมี loop บนผิว achronal) ซึ่งขัด \(R\in D_N^+(\Sigma_0)\). จึง **ไม่มีทางส่งกลับไปยัง receiver ที่ยังอยู่ใน Cauchy future เดิม** แม้ผู้ส่งหรือบางส่วนของเส้นทางถูกย้ายไป extension. ไม่ต้องสมมติ microstate เหมือนกันทุกบิต; สิ่งที่เปรียบเทียบคือ prep ร่วม, กฎเดียว และบิตที่เปลี่ยนได้จริง. ข้อนี้ใช้กับช่องทางที่ obey metric causality, smooth extension และ achronal prep; metric \(C^0\) อย่างเดียวไม่อนุญาตให้ยืม push-up โดยไม่ตรวจเพิ่ม.

**ตัวเทียบ collapse ที่มี EH จริง:** [Kehle–Unger, §4 Cor. 1](https://arxiv.org/html/2304.08455#S4) สร้าง one-ended vacuum development ที่มี complete future null infinity ปลายเดิมและ late exact slowly rotating Kerr DOC รวม event horizon. สถานี late fixed \(r>2M\) มี proper time เพิ่มได้ไม่จำกัดภายใน development นั้น จึงตัด loophole ว่า read ที่สถานีนี้ต้องรอจนหลุด Cauchy future. ถ้า \(R\) มองเห็น \(\mathcal I^+\) ปลายเดิม ทุก event \(q\) ที่ส่ง causal signal ไป \(R\) ต้องอยู่ใน \(J^-(\mathcal I^+)\); การต่อเฉพาะส่วนที่ถูกซ่อนหลัง EH ใน completion เดียวกันจะช่วยไม่ได้. ไม่ใช้ EH ของ Kehle–Unger ไปสรุป global interior ของ Li–Yu หรือใช้ trapped surface เป็น EH โดยนิยาม.

**เกณฑ์คัดทางวิจัย:** ข้อเสนอที่ยังอาจเปิดเส้นทางต้องชี้ earlier receiver บนสถานีที่ยึดกับปลายเดิม **เลย** full Cauchy domain, มี continuation law ที่รันได้สำหรับทั้งสอง later interventions, มี return path และให้ความต่างของ \(P(Y_{\rm early}\mid do(B=b),\mathcal P)\) เมื่อนับทุกรอบรวม no-click. ภายใน benchmark ที่กำหนดใช้ตอนอ่านเร็วเพื่อคัด false-positive และใช้ช่องทาง forward จริงเป็น control; การตัดทางหนึ่งไม่ใช่การประกาศข้อห้ามสำหรับทุกกลไก.

    python -X utf8 -B research-mission/li-yu-causal-front-verification/replay.py --output replay.json
    uv run --offline --no-project --with numpy==2.2.6 --with scipy==1.15.3 --python 3.11 python -B research-mission/li-yu-causal-front-verification/elliptic_oracle.py
