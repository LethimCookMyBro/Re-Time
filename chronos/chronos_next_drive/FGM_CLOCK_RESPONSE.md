# CHRONOS-X · Same-station arrival: preparation, response, and the FGM deficit

**ผลหลัก:** ในตัวควบคุม RN–Vaidya–Israel สองปลายที่เปิดอยู่แล้ว พัลส์พลังงานบวกที่เริ่มเข้าสถานีตั้งแต่จุดปล่อยเป็นต้นไป **ลดเวลา echo ที่อันดับหนึ่งไม่ได้** ภายใต้เงื่อนไขด้านล่าง. พัลส์รูปเดียวกันที่เปลี่ยนสภาวะคอไว้ก่อนปล่อยให้ผลตรงข้าม: ในการแก้ไม่เชิงเส้น เวลาวนลดจาก \(14.973088M\) เป็น \(14.619360M\) แต่ทั้งสองยังกลับหลังส่ง. ส่วน FGM จริง: เปลี่ยนเฉพาะขนาดช่อง \(w\) ในสูตรเวลาที่จับคู่แบบตรึงไว้ไม่พอลดระยะเผื่อลงถึงศูนย์; ต้องคำนวณ source, matching, exterior และนาฬิกาใน metric เดียวกัน. สามผลนี้ไม่ใช่การอ้างข้อห้ามทั่วไป.

## 1. ตัวควบคุมและเวลาอ่านจริง

ใช้สอง EF charts \(A:(v,r)\), \(B:(u,r)\) ที่คอทรงกลมโปร่งใส. ขา A มี incoming neutral Vaidya, ขา B outgoing Vaidya, \(f=1-2m/r+Q^2/r^2\). ที่สาขาฐาน \(Q/M=.99999,R/M=1.15\), สถานี A ที่ \(r_S/M=1.8\), mirror B ที่ \(r_B/M=1.5\), คอใช้ \(p-p_0=\eta(\sigma-\sigma_0)\), \(\eta=.85\). สถานีและกระจกเป็น test apparatus ที่ยึด areal radius (เร่งอยู่); สมการไม่ได้ทำให้มวล/ตัวรองรับของเครื่องมือ backreact. Signal เป็น radial test ray ไม่หน่วงที่ mirror. มีเปลือก exotic ในพื้นหลังอยู่ก่อน, มี **สอง asymptotic ends**, ไม่ใช่ common exterior ของ FGM. เปิดทั้งสองแขนจาก static past ตรงกัน ไม่เลือกค่ามวล B แยก:
\[
m'_{A}(v)\dot v^2 = -m'_B(u)\dot u^2,\qquad
m_A=1+\epsilon P(v),\quad \delta m_B(u)=-P(u).
\]
เครื่องหมายสุดท้ายเกิดเฉพาะอันดับหนึ่งรอบพื้นหลังสมมาตร. พัลส์บวกใช้ \(L=P'\ge0\), ไม่ดู [state junction](FGM_STATE_JUNCTION.md) เป็น source ควอนตัมที่แก้ครบ. แขน signed dust ด้านล่างเป็นเกจวินิจฉัย ไม่ใช่ actuator. ใช้ \(\epsilon=\delta m/M\), เวลาทั้งหมดหน่วย \(GM/c^3\) (เขียน \(M\)); ไม่ใช่วินาทีโดยไม่มีการเลือกมวล.

ให้ \(q(r)=2\int_R^r dr'/f_0(r')\), \(B=q(r_B)\), \(A=q(r_S)\), \(N=\sqrt{f_0(r_S)}\), \(b=\sqrt{f_0(R)}\). ความหมายของ \(L(v)\) ใน proof คือ luminosity บน characteristic ที่ป้าย \(v\) ตรึงใน precursor; เงื่อนไข “หลังส่ง” วัดที่พัลส์ถึงสถานี ไม่อ้างว่า reservoir อยู่ที่สถานี. ปล่อยที่การอ่าน \(\tau_E=Nv_0\) จากเหตุการณ์ anchor เดียวกัน นับระยะ proper time จนรับที่สถานีเดิม. Solver ไม่เชิงเส้นแก้ \(v_E\) ใหม่ให้ตรง \(\tau_E\) ของแต่ละ metric. ในตัวควบคุม static \(\partial(\Delta\tau_0)/\partial v_0=0\) จึงไม่มี first-order contribution จากการเปลี่ยนค่าป้าย launch; ใส่ clock-rate integral ฝั่ง A เพียงครั้งเดียว. ถ้าพื้นหลังพลวัตต้องวัดเทอมนี้ใหม่.

## 2. Response kernel: วิถีแสง + รอยต่อ + นาฬิกา

ให้ \(s\) เป็น proper time คอและ \(s=bv\) ใน comparator. ลิเนียไรซ์ acceleration ของ Israel shell จาก \(\dot v=1/(\sqrt{\dot R^2+f_A}-\dot R)\), \(\dot u=1/(\sqrt{\dot R^2+f_B}+\dot R)\) และ \(p(\sigma)\). พจน์มวลที่ static หักกันระหว่างสองด้าน แต่ shared normal pressure ของพัลส์ไม่หาย. ให้ \(\Omega^2=V''(R)/2>0\) จาก [การคำนวณเสถียรภาพเปลือก](TRANSPARENT_VAIDYA.md) (งานคลาสสิกที่ใกล้เคียง [Poisson–Visser](https://arxiv.org/abs/gr-qc/9506083)). จะได้
\[
\ddot\rho+\Omega^2\rho=-P'(s/b)/(Rb^2),\quad
X(v)=\rho(bv)=-\frac1R\int_{-\infty}^v\frac{\sin(k(v-t))}{k}L(t)\,dt,\quad k=b\Omega.
\]
เขียน \(z=v_0+B\), \(e=z+A\), \(D(v)=\delta(v_\Sigma-u_\Sigma)\) ณ \(s=bv\). การลิเนียไรซ์ lapse ทั้งสองให้
\[
D(z)-D(v_0)=\frac{2}{b^2}\!\left[X(z)-X(v_0)+\frac1R\int_{v_0}^zP(v)dv\right].
\]
สะท้อน B ที่รัศมีตรึง แล้วให้ null ray พบผิวคอที่ radius เปลี่ยน. ผลของจุดตัดย้ายที่ขา B และจุดเริ่มขา A เป็น \(-4X(z)/b^2\). จึงได้
\[
\begin{aligned}
\frac{\delta\Delta\tau}{N}={}&D(z)-D(v_0)-4X(z)/b^2\\
 &-\int_R^{r_B}\frac{4P(z-q(r))}{rf_0(r)^2}dr+
      \int_R^{r_S}\frac{4P(z+q(r))}{rf_0(r)^2}dr
      -\frac1{r_S f_0(r_S)}\int_{v_0}^{e}P(v)dv.
\end{aligned}
\]
แต่ละพจน์ขึ้นกับ chart; เฉพาะผลรวมเท่านั้นที่ตีความเป็น response ของนาฬิกา. ที่ \(v_0=13\), ผลตอบสนอง A/B bulk รวมเพียง \(+20.1104\) แต่ผลรวมครบ \(+1319.0487\) เพราะการขยับคอและการโยงเวลา. ที่ \(v_0=0\) (ก่อนพัลส์เริ่ม \(v=8\)) ได้ \(+394.81845\). ถ้า echo ทั้งหมดมาก่อน pulse (จุดแบ่ง \(v_0=8-A-B=-25.6899744\)) ได้ศูนย์.

**ตรวจ gauge:** ใช้ first variation ของ null action แบบ broken path. ต่อเนื่อง tangential momentum ที่รอยต่อ/กระจก (และ affine scale ตามกฎสะท้อน) ให้
\[
\omega_R\,\delta\tau_R-\omega_E\,\delta\tau_E
 = \tfrac12\sum_\mathrm{leg}\int h_{kk}d\lambda
  +p_R\cdot X_R-p_E\cdot X_E+
    \sum_\Sigma(p_\mathrm{in}\cdot Z^-_\Sigma-p_\mathrm{out}\cdot Z^+_\Sigma).
\]
\(X_{E,R}\) เปลี่ยน worldline ที่ proper-time reading เดิม (ไม่บวก clock-rate integral เพิ่มถ้าใช้ convention นี้). \(Z^\pm_\Sigma\) คือ embedding displacement; หาก transponder สร้างรังสีใหม่ ให้ส่งต่อการมาถึง/เวลาเครื่องตอบเป็น proper clock ไม่ใช้ momentum ต่อข้ามเครื่อง. ภายใต้ \(h\mapsto h+\mathcal L_\xi g\) พจน์ bulk เพิ่ม \([p\cdot\xi]\) ต่อช่วง และ embeddings เปลี่ยนด้วย \(-\xi\) หักกัน. Lie metric component quadrature สำหรับ \(\xi_A,\xi_B\) ต่างกันและมีทั้งเวลา/รัศมี, ใส่การเคลื่อนเชิงพิกัดของ mirror จริง: residual \(4.93\times10^{-16}M\); ตัดเทอมกระจก/รอยต่อ/สถานีเทอมใดเทอมหนึ่งผลไม่เป็นศูนย์. [Lee–Zurek](https://doi.org/10.1103/6q7d-jz26) และ [Karydas–Koloğlu–Sivaramakrishnan](https://arxiv.org/html/2610.40615v1#S2.SS2) มี finite-distance observables และการหัก gauge ก่อนแล้ว; [Le Poncin-Lafitte–Linet–Teyssandier](https://doi.org/10.1088/0264-9381/21/18/012) ให้ world function expansion. ที่เพิ่มในงานนี้คือ explicit impulse response ของ *moving transparent shell* และ class-level sign test ไม่ใช่การคิดหลัก arrival variation ขึ้นใหม่.

## 3. ขอบเครื่องหมายที่ไม่อาศัยการสุ่ม waveform

ให้ \(K(v_0,t)\) เป็น proper echo derivative ต่อ unit mass impulse ใน \(L\) ที่ \(t\). ใช้ \(P(v)=\Theta(v-t)\). สำหรับพัลส์รูปใดค่าสัมประสิทธิ์คือ \(\int K L\,dt\).
- ถ้า \(t\ge e\), \(K=0\). ถ้า \(z\le t<e\), ส่วน B และรอยต่อเป็นศูนย์; A มี lag ที่เหลือ \(e-t\). เนื่องจาก \(d(rf_0)/dr=1-Q^2/r^2>0\) สำหรับ \(r\ge R>|Q|\), optical integrand ต่อ \(dq\) คือ \(2/(rf_0)\ge2/(r_S f_S)\), เหลือ \(K\ge(e-t)/(r_S N)\) หลังหัก clock.
- ถ้า \(v_0\le t<z\), ตั้ง \(d=z-t\). ขา B หักต้นช่วงจาก A ด้วยค่าที่เท่ากันที่ optical lag \(q\le d\), เหลืออินทิกรัล \(q\in[d,A]\), ที่มีค่าต่ำสุด \(2(A-d)/(r_S f_S)\) ก่อนคูณ \(N\). Shell ให้ \(2N[d+\sin(kd)/k]/(R b^2)\), clock เสีย \((A+d)/(r_SN)\). เมื่อ \(\sin(kd)<0\), \(kd\ge\pi\), ดังนั้น \(d+\sin(kd)/k\ge(1-1/\pi)d\) สำหรับทุก \(d\ge0\).
- ถ้า \(r_S\ge r_B\) และ \(2(1-1/\pi)r_S f_S\ge3R b^2\) ได้
\[
K(v_0,t)\ \ge\ \frac{A+d[2(1-1/\pi)r_Sf_S/(Rb^2)-3]}{r_S N}\ >\ 0
\quad(v_0\le t<z).
\]
ดังนั้น **\(\delta\Delta\tau\ge0\) สำหรับทุก \(L\ge0\) ที่ถึงสถานีไม่ก่อน launch** ใน comparator นี้; ไม่ต้องสมมติว่าคออยู่ในครึ่งรอบแรก. ไม่ได้ครอบคลุมพัลส์ค่าจำกัดไม่เชิงเส้น, \(\epsilon\) ใหญ่, source ที่เปลี่ยนสมการสสาร, รูปทรงอื่น, หรืองบแรงงานของ launcher. การหักล้างเงื่อนไขไม่ได้สร้าง CTC.

**ตัวหักล้างสำคัญ:** ถ้า \(t<v_0\) ทั้งสอง seam displacements อยู่ใน memory ของ oscillator. หลัง waveform บวกจบ การตอบสนองเป็น \(C+\mathrm{Im}(e^{ikv_0}Z)\), \(Z\propto\cos(kB/2)\int e^{-ikt}L(t)dt\); minimum ไม่ต้องเดาสุ่ม phase. สำหรับ spline เดิม minimum tangent \(-3738.567836\) ที่ \(v_0=235.711106\) เทียบกับ \(-3738.565806\) จาก centered nonlinear replay ที่ \(\epsilon=\pm10^{-7}\). รันบวกจริง \(\epsilon=10^{-4}\) ได้ \(\Delta\tau=14.619359618M>0\) เทียบกับ \(14.973088004M\), min seam \(f=0.01596639\) ในช่วงคำนวณ; พัลส์เข้าก่อนส่งนานแล้ว. การเตรียมคอให้ echo สั้นลง **ไม่สามารถใช้เป็นตัวเลือกบิตที่เลือกภายหลัง** ในโปรโตคอลนี้. Signed dust branch ให้ \(\delta\Delta\tau=-0.18345253\) ที่ \(v_0=-21.6875\) ทั้งที่ทั้งสอง seam และ B leg ไม่เปลี่ยน; เป็น A exterior+clock หลัง pulse เท่านั้น, ตัวอย่างว่ารับเร็วขึ้นไม่ได้พิสูจน์ว่าคอดีขึ้น.

**ข้อกีดกันที่ไม่ต้องใช้ perturbation ใน domain ของ comparator:** ทั้ง \(v\) ฝั่ง A และ \(u\) ฝั่ง B ไม่ลดตาม future-directed causal tangent ใน EF charts ที่เลือก. บนรอยต่อ \(\dot v,\dot u>0\), จึงสร้างฟังก์ชันต่อเนื่อง \(T=v\) ฝั่ง A และ \(T=v_\Sigma(s(u))\) ฝั่ง B ในช่วงที่ map นิยาม. \(T\) ไม่ลดตามเส้นเหตุ และเพิ่มเคร่งบน station A. จึงไม่มี causal curve กลับถึงสถานีนี้ก่อนส่งใน domain นั้น แม้ echo ที่เตรียมไว้ลดลงหรือ pulse ไม่เล็ก. ไม่อนุมานต่อไปถึง extension ที่ไม่อยู่ในสอง chart หรือ geometry common-exterior ของ FGM.

## 4. FGM: ช่องกว้างขึ้นอย่างเดียวไม่พอใน route ที่ตรึงไว้

[Fu–Grado-White–Marolf §§2–4](https://arxiv.org/html/1908.03273v2) ให้ ANE ของสตริงและ ray transit perturbation; ไม่ใช่ dynamic full 4D exterior/actuator. ใช้ [งบเดิม](FGM_MATCHED_BUDGET.md) เท่านั้น: \(w_0=5.98376\times10^{-21}\), \(\kappa=0.234375/M\), \(N_{\rm station}=0.78641666\), return route deficit \(626.8223M\) (coordinate). ถ้าทั้ง clock, \(\kappa\), cuts, routes คงที่, เปลี่ยนเพียง \(w\) ให้ gain \(2N_{\rm station}\ln(w/w_0)/\kappa\). การล้าง deficit ต้อง \(\ln(w/w_0)\ge73.455738\), คือ normalized \(w\ge4.77\times10^{11}\), นอก normalization/regime เดิม. แม้ **ยืดสมการทางคณิตศาสตร์** ไปถึง \(w=1\) ซึ่งไม่ใช่ค่าที่โมเดลรับรอง ก็เหลือ gap บนนาฬิกา \(+180.45557M\); เพิ่มช่องสองเท่าได้เพียง \(4.65M\). ไม่ใช่ bound ของ geometry หรือทุกเส้นทาง; source จริงอาจเปลี่ยน matching และ lapse. ไม่มีการเอา \(\delta\Delta\tau\) ของ RN มาใส่ใน FGM.

**Next check:** บน open FGM seed ที่ \(w_0>0\) ให้ทดสอบแหล่ง finite-angle หนึ่งชนิดบนสอง finite affine cuts ด้วย stress อนุรักษ์และ induced/extrinsic collar data. สมการ FGM (33) เมื่ออินทิเกรตช่วงจำกัดเก็บ \([\kappa U h_{UU}/r_+ - \partial_U(\gamma^{AB}h_{AB})/(2r_+^2) + D^A h_{UA}/r_+^2]_a^b\) ไว้; full-line simplification (34) ใช้แทนช่วงจำกัดไม่ได้. \(\delta(\nabla_\mu T^{\mu\nu})=0\) ต้องรวม \(\delta\Gamma\,T_0\) สองพจน์และ distributional balance; ยอมให้ไม่ผ่าน, ไม่ใส่ clock offset หรือ independently dial outgoing flux. เครื่องหมายความชันใน comparator เป็น negative control. ถ้ามี global temporal function เพิ่มตลอดทุกช่วงรวม station path, earlier bit ถูกตัดตรงระดับ causal structure อยู่แล้ว. ถ้าหลุดเกณฑ์นี้ยังต้องมี decoder ที่ใช้ได้ทั้งสองการเลือกอิสระโดยไม่ postselect; ตรวจ branch consistency ไม่ใช่แค่ CTC เส้นหนึ่ง ([Friedman et al.](https://doi.org/10.1103/PhysRevD.42.1915)).

**Council:** ห้ามุมมองอิสระ (primary literature, gauge/source, nonlinear oracle, outsider, FGM alternative) และผู้ทบทวนสังเคราะห์แบบนิรนามหนึ่งคนจาก Codex; ไม่ใช่การตรวจภายนอกหรือ LLM คนละผู้ให้บริการ. เห็นตรงกันให้หยุดที่ spherical calibration แล้วทดสอบ matched FGM หนึ่งกรณี. ข้อคัดค้านหลักคือ benchmark อาจแสดงเวลาเดินทางสั้นลงโดยไม่เปลี่ยนคอหรือโครงสร้างเหตุ–ผล. การตัดสินใจจะเปลี่ยนเมื่อระบุแหล่งและ clock worldlines จากสมการเดียวกับสอง collar และ common exterior ได้จริง.

[ซอร์ส](fgm_clock_response.py) · [ผลดิบ](../../research-mission/fgm-clock-response-verification/results.json) · [คำสั่งตรวจ](../../research-mission/fgm-clock-response-verification/VERIFICATION.txt) · [เอกสารฉบับเต็มที่ตรวจแล้ว](../../PAPER/fgm-clock-response/MANIFEST.json).
