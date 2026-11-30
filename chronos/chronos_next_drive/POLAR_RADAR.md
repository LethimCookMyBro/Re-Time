# CHRONOS-X · สัญญาณขากลับเร็วกว่าเดิมได้ แต่นาฬิกายังไม่ย้อน

**ผลหลัก:** สร้างตัวควบคุม parity-even ใน GR เชิงเส้นที่เริ่มจากคลังพลังงานบวกร่วม ใช้แหล่งกำเนิดขนาดจำกัดที่อนุรักษ์ stress–energy และให้ผู้ส่งกับกระจกตกอิสระ. ผลบน **proper clock เรือนเดิม** ในกรณีทดสอบหนึ่งกลับเร็วขึ้น \(1.86625\times10^{-7}\) หน่วยเวลาเทียบกับไม่ขับ แม้เทอมตามทางแสงใน Lorenz gauge อย่างเดียวทำนายว่าช้าลง \(7.79870\times10^{-8}\). เวลาเดินทางรวมยังเป็นบวก \(8.038157463\) ที่อันดับที่คำนวณ. ตัวควบคุมนี้บอกว่าการใช้ Shapiro term อย่างเดียวอาจตัดสินผิดแม้แต่เครื่องหมาย แต่ไม่ให้การรับก่อนส่ง. ยังไม่ใช่คำตอบ 4D ที่จับคู่กับ FGM.

## 1. แหล่งที่เปลี่ยนทั้งพลังงาน ทิศทางการไหล และงานภายใน

หน่วย \(G=c=1\), รัศมี source \(a=1\) เป็นหน่วยความยาว ไม่ใช่วินาที. บน Minkowski ที่ใช้ทำ weak-field expansion ใช้ \(U(t,\mathbf x)=F(t)w(r)\), \(Q=\operatorname{diag}(-1/2,-1/2,1)\). \(w=C(1-r^2)^4_+\) มีปริพันธ์พื้นที่สามมิติเท่ากับ 1; \(F=256 [x(1-x)]^4\) บน \(0<x=t/4<1\), ศูนย์นอกช่วง. แหล่งส่วนต่างระหว่างสาขาเป็น
\[
 \delta T^{00}=\epsilon Q_{ij}\partial_i\partial_j U,\quad
 \delta T^{0i}=-\epsilon Q_{ij}\partial_t\partial_jU,\quad
 \delta T^{ij}=\epsilon Q_{ij}\partial_t^2U .
\]
อนุรักษ์ในพื้นหลังแบนด้วย commutation ของอนุพันธ์; mass, momentum, mass dipole และ net angular momentum ของส่วนต่างเป็นศูนย์ ส่วน quadrupole เปลี่ยน \(2\epsilon Q_{ij}\int U\,d^3x\). [Gratus–Pinto–Talaganis, Eq. 91](https://arxiv.org/abs/2005.02688) ใช้โครงสร้างนี้แบบ distributional; การแทน delta ด้วย spatial bump คงการอนุรักษ์. การสมมติ \(\delta T^{00}\) อย่างเดียวจะตัดแรงและกระแสที่ทำให้เป็นคำตอบทิ้ง.

ในสองสาขาใช้คลังร่วม \(T_0^{00}=\rho_0=.003\) บน \(r\le1\), ลดด้วย quintic taper ถึงศูนย์ที่ \(r=1.25\) (มวล \(0.01798702\)). เลือก \(\epsilon=\pm 2\times10^{-5}\). สำหรับ \(v=(1,\mathbf w)\), \(|\mathbf w|\le1\), energy flux มี time component อย่างน้อย \(\rho-|j|\), spatial magnitude ไม่เกิน \(|j|+\|S\|_{\mathrm{op}}\). ดังนั้น \(\rho\ge 2|j|+\|S\|_{\mathrm{op}}\) เพียงพอต่อ DEC. บน active support ได้ upper bound ของ \(|\delta\rho|+2|\delta j|+\|\delta S\|_{\mathrm{op}}\) เป็น \(0.001565848\), margin \(0.001434152\) สำหรับทั้งสองเครื่องหมาย ใน orthonormal frame แบน. ส่วนต่าง \(\delta T\) เองไม่ได้มี DEC. Static rest density เป็นการเตรียมระดับ Minkowski; self-gravitating reservoir ต้องมี supports. ความเค้น tracefree มีทั้งแรงดึงและแรงอัด ไม่ใช่ระบบฝุ่นล้วน.

ให้จุดเลือกคำสั่งอยู่ที่ศูนย์แหล่ง \(t_C=-1.25\); support ของการขับที่ \(t\ge0,r\le1\) อยู่ในอนาคตเชิงเหตุของเหตุการณ์นี้. จึงไม่สมมติว่าสั่งพร้อมกันทันทีในทั้งปริมาตร จุดเลือกยังไม่ได้รวมวงจรจริง. \(\delta T\) เป็นแหล่งขับที่กำหนดและอนุรักษ์ระดับเชิงเส้น ไม่ใช่ constitutive action; ที่อันดับสูงขึ้นต้องรวมงานภายในและพลังงานคลื่นที่ออกไป.

## 2. สนาม retarded และสองวิธีวัดเวลาที่ตรวจไขว้กัน

ใช้ linearized Lorenz Green function \(\bar h_{\mu\nu}=4G\int T_{\mu\nu}(t-|\mathbf x-\mathbf y|,\mathbf y)d^3 y/|\mathbf x-\mathbf y|\); ดู [Gratus–Talaganis, Eqs. 27–28](https://www.mdpi.com/2218-1997/9/12/518#sec4-universe-09-00518). ส่วนต่างได้จากอนุพันธ์ของ \(\Phi=J(t-r)/r\) ที่ \(r>1\), โดยลดปริพันธ์ **exact สำหรับ source ขนาดจำกัด**
\[
 J(u)=\frac{\pi C}{5}\int_{-1}^1 (1-s^2)^5 F(u-s)\,ds .
\]
ไม่มี far-zone approximation สำหรับเวลาเรดาร์. มี regression เทียบ kernel กับ retarded angular integral ดั้งเดิม. \(J\) และอนุพันธ์เป็นศูนย์ถ้า \(u\le-1\).

ผู้ส่งและกระจกเริ่มจาก common rest frames ที่ \(t=-3\); อ้างอิงแขนรัศมีเดียว \(R_A=10,R_B=14,L=4\). อายุการสังเกตจำกัดให้ไม่ extrapolate free drift. \(t_e,t_m=t_e+L,t_r=t_e+2L\) เป็น **labels ของ reference แบบแบน**, ไม่ใช่ proper-time timestamps ของ full metric. ให้ \(q=Q_{ij}e^ie^j=-1/2\) สำหรับแขน equator. การกลับเครื่องหมาย \(\epsilon\) กลับผลต่างเวลา (สาขา common ไม่เปลี่ยน).

1. **Lorenz gauge:** \(h_{00}=2G\epsilon q(J''/r+3J'/r^2+3J/r^3)\); \(h_{0r}\) ใช้เครื่องหมายหลังลดดัชนีเวลา. บวกครึ่ง null integral สองขา, endpoint displacement \(2X_B(t_m)-X_A(t_e)-X_A(t_r)\) จาก \(X''=-\partial_t h_{0r}+\partial_r h_{00}/2\), และ \(-\int_{t_e}^{t_r} h_{00}(t,R_A)dt/2\) จาก clock A. Fixed proper emission ให้ common first-order change ของ \(t_e\) หักในการนับ elapsed. ใช้ [Lee–Zurek, §§II–IV](https://arxiv.org/html/2408.03363#S2); แต่ละเทอมแยกกันขึ้นกับ gauge.
2. **Curvature form:** \(R^{(1)}_{0r0r}=-12G\epsilon q(J''/r^3+3J'/r^4+3J/r^5)\); พจน์ \(1/r\) กับ \(1/r^2\) หายสำหรับแขนรัศมี. ใน synchronous gauge ที่เริ่มจาก clocks เดิม \(\partial_t^2h^{\rm syn}_{rr}=-2R^{(1)}_{0r0r}\). อินทิเกรตสองครั้งจากอดีตที่ผลต่างศูนย์ได้
\[
 \delta\tau
 =12G\epsilon q\sum_{\rm legs}\int
   \left(\frac{J}{r^3}+\frac{3J_1}{r^4}+\frac{3J_2}{r^5}\right)d\ell,\qquad
 J_1(u)=\int_{-\infty}^u J(s)\,ds,\quad
 J_2(u)=\int_{-\infty}^u (u-s)J(s)\,ds .
\]
บนพื้นแบนใช้ linearized Riemann โดยตรงแบบ gauge invariant; ใน curved background ต้องรวมการเปลี่ยน worldline และตำแหน่งที่ evaluate curvature ไม่ยกสูตรนี้ไปตรง ๆ. [Koop–Finn](https://arxiv.org/abs/1310.2871) ให้กรอบเทียบ curvature readout. เพราะ \(w,F\ge0\), เครื่องหมายผลต่างเวลาบนแขนรัศมีนี้ถูกกำหนดโดย \(\epsilon q\) เมื่อ overlap ไม่เป็นศูนย์; เครื่องหมายไม่ใช่ข้อจำกัด NEC สากล.

## 3. ผลตรวจที่แยกการถึงเร็วออกจากการรับก่อนส่ง

| กรณี | ผลลัพธ์ในหน่วยแบบจำลอง |
|---|---|
| ก่อน causal support | สำหรับ \(t_e=-2,0,1\), \(t_r=t_e+8\le9=R_A-a\); ทั้งสองขาและ clocks มีผลต่างศูนย์. นี่คือ front ของ **พัลส์จำลอง** ไม่ใช่ผลจากอุปกรณ์เลือกคำสั่งอย่างอื่นที่ไม่ได้รวม. |
| \(t_e=7.25\) | พัลส์ผ่านระหว่างขากลับ; null term ขากลับเป็น total derivative และทั้งเทอมทางแสงเป็นศูนย์ แต่ \(\delta\tau=-1.45067\times10^{-7}\) เพราะ clocks และปลายทางยังตอบสนอง. |
| \(t_e=10\) | ทางแสงอย่างเดียว \(+7.79870\times10^{-8}\); รวมปลายทาง \(-2.77922\times10^{-7}\) และ clock term \(+1.33101\times10^{-8}\) ได้ \(\delta\tau=-1.86625\times10^{-7}\). Common static spherical reservoir คิด Schwarzschild อันดับแรกและ free drift ที่เหมือนกันให้รอบไม่ขับ \(8.038157650\), ขับ \(8.038157463\). ไม่ได้ใช้การปัดเศษนี้อ้างว่าทราบ nonlinear total elapsed ถึงระดับท้ายทศนิยม. |
| \(t_e=18\) | หลังสนามส่วนต่างหมดบนทั้งสองขา, null term = 0 แต่ free-endpoint memory ยังให้ \(\delta\tau=-4.32825\times10^{-7}\). ไม่ใช่พัลส์เดินทางย้อนกลับ. |

ผล Lorenz กับ curvature ตรงกันภายใน \(8\times10^{-21}\) บน schedule ที่บันทึก; quadrature 32→48 จุดผ่าน regression. อีกวิธีใช้ primitive ของ inward light term \([G\epsilon q(4J'/r+3J/r^2)]\) ที่ปลายทั้งสอง แยกข้อผิดพลาด integration. เทอม leading radiated energy คำนวณจาก finite-source waveform ที่ null infinity ได้ \(7.3554\times10^{-9}\) และเท่ากันทั้งสองเครื่องหมาย; finite spatial filter ให้พลังงาน \(0.5761\) ของ point-source waveform ช่วงเวลาเดียวกัน. อันดับนี้ quadratic ใน drive จึงต้องเติมการสูญเสียในคลังจริง แม้ first-order monopole คงเดิม.

ผลต่างติดลบของสองสาขาที่มีคลังบวกเดียวกันไม่ได้ขัดกับ [Visser–Bassett–Liberati](https://arxiv.org/abs/gr-qc/9908023) ซึ่งเปรียบเทียบกรวยแสงของ **แหล่งรวม** กับ flat reference. ในโดเมน weak-field ที่ \(|h(v,v)|\le\eta[(v^0)^2+|\mathbf v|^2]\), \(\eta<1\), \(t\)-levels ยัง spacelike และ \(t\) เพิ่มบนทุก future causal path ที่อยู่ในโดเมน; การลดช่วงเวลาเรดาร์จากฐานไม่ให้การกลับก่อนปล่อย. ไม่มีการทดลองสร้างเวลาเหลื่อมที่คอ.

## 4. สิ่งที่ต้องแก้ก่อนใช้กับ FGM

ทดสอบการยก stress แบบแบนไปยัง [Emparan–Teo](https://arxiv.org/html/hep-th/0104206v3#S3) โดยรักษา Cartesianized Weyl coordinate density: \(\sqrt{-g}\delta T_g^{\mu\nu}=\delta T_{\rm flat}^{\mu\nu}\). แม้ divergence ธรรมดาหาย แต่ covariant residual ยังมี \(\Gamma^\nu_{\mu\sigma}\delta T_{\rm flat}^{\mu\sigma}/\sqrt{-g}\). ที่ศูนย์ของพัลส์และกึ่งกลางเวลา \(F'=0\), tracefree ทำให้ \(\delta T^{00}=0\) ที่จุดนั้น เหลือ \(\Gamma^i_{jk}Q^{jk}\). ที่ \((\rho,z)=(10,6)\) ของ seed \(m=1,a=6,b=.6,\alpha=.998\) ได้ \((.00744334,0,-.00475453)/m\) ใน frame พิกัดที่กำหนด (รวม \(\partial_y g_{xy}\)); ลด step 2 เท่าไม่ลบ residual. นี่คือความล้มของ **การวางเทนเซอร์ด้วยสูตรเดิมในพิกัดนี้** ไม่ใช่ no-go ต่อการออกแบบ conserved source บน FGM.

Council: สาม subagents ตรวจสมการและตัวเลขแยกกัน, prior art และสมมติฐานของคลัง/clock; outsider และ executor สังเคราะห์ใน main chat ไม่อ้างว่าใช้โมเดลหลายตระกูล. Cross-review โดย subagent เดิมใช้ \(\int_0^T F(v)K(u-v)dv\) ตรงกันที่ \(t_e=7.25,10\) และทวน connection ด้วยเมตริก Cartesian 3×3. แนวทาง far-zone transverse control ให้เครื่องหมายได้ แต่เลือก finite radial control เพราะแสดงทั้ง source-front และการกลับเครื่องหมายจาก endpoint terms. **การทดสอบถัดไป:** ใช้แหล่งที่ \(\nabla_\mu T^{\mu\nu}=0\) บน seed โค้งจริง (เช่น pulse จาก matter action ที่แก้สมการ field และ matching ที่แหล่ง), ยกตาม \(J\), แล้ววัด gauge-invariant null return พร้อม endpoint motion. ห้ามใช้ \(\delta\tau\) ในตัวควบคุมแบนเป็น clock jump ของ FGM.

[โค้ด](polar_radar.py) · [ผลคำนวณ](polar_radar_results.json) · [เทสต์](test_polar_radar.py) · [เอกสารต้นฉบับ](../../PAPER/polar-radar/MANIFEST.json)
