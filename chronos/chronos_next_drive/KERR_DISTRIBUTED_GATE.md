# Kerr inner cut: ต้องจ่ายทั้งต้นทุนสร้างและต้นทุนเก็บ axial torsion

**ผล:** ที่ \(a/M=.05,\ r_f/r_-=.999916986663\) การขับด้วย shear ที่มีช่วง affine กว้างและความถี่สูงบน **ฐานที่สมมาตรรอบแกนแต่เปลี่ยนรูปร่างได้** ตาม WKB ansatz ด้านล่างยังประกบเป้าหมายไม่ได้. ขอบวิเคราะห์จาก \(J\) รวมอย่างเดียวคือ \(I_\zeta\ge22.22101\), เทียบเพดานวิเคราะห์ \(6.285279\). หากบังคับให้ signed axial flux ตรงในแถบศูนย์สูตร ขอบเป็น \(343.2553\) แม้อนุญาตให้ shear ย้าย flux ข้ามขอบแถบ. ไม่ได้สมมติว่าพัลส์อยู่ท้ายกรวยหรือว่าช่วงต้นยังไม่มี angular momentum. ผลนี้ไม่ตัด slow nonaxisymmetric base, phase ที่หยุดนิ่ง, family ที่มีหลายสเกลโดยไม่อยู่ในลิมิตนี้ หรือการเตรียมคนละ hypersurface.

## 1. ลิมิตจากสมการ vacuum เดิม ไม่ใส่ฟลักซ์ให้ตรงปลาย

ใช้ \(s=0..1\) affine, regular vertex, \(q=R^2c,\ \det c=1,\ g(L,U)=-2,\ \zeta_A=\tfrac12g(\nabla_A L,U),\ Z=R^2\zeta\), terminal \(R=R_f\) คงที่และ \(\theta_{L,f}>0\). \(z,\phi\) เป็น transported area labels ของผิวปลาย. ใช้ Raychaudhuri และ torsion จาก [Czimek (3.11) และ (3.13)](https://arxiv.org/html/2610.35836v1#S3.SS5) ตาม convention ใน [Kerr null shooting](KERR_NULL_SHOOT.md):
\[
 R''=-Re,\quad e=\frac18\mathrm{tr}[(c^{-1}c_s)^2],
 \qquad Z'=\mathrm{div}_c(R^2c_s/2)+R_s dR-RdR_s .
\]
Cone มี exact flat/preparation neighbourhood ที่ยอด; ไม่ใส่ความบิดความถี่สูงที่ขอบเป็นตัวควบคุมแยก. ปลายเป็น Kerr cut ดีดค่า \(\theta_U<0\), จึงมี cross-focus+mass bound \(I_\zeta=\int |\zeta|_c^2ds\,dz\,d\phi\le 8\pi m_H/R_f\), โดย \(I_\zeta\) นับ **full** torsion. \(J\) คือ Komar charge เฉพาะผิวปลายที่เป็น axial Kerr; ค่า \(\int Z_\phi\) ระหว่างทางเป็น transported flux variable ไม่ใช่การประกาศว่า intermediate cut มี Killing field กายภาพเท่ากัน.

ให้ฐาน \(\bar c=dz^2/h+h(d\phi+b\,dz)^2=M_c^\top M_c\) เปลี่ยนช้าและสมมาตรรอบแกน, \(M_c\) คือ orthonormal coframe matrix. ศึกษา family พารามิเตอร์
\[
 c_\epsilon=M_c^\top\exp[\epsilon B(s,z,\psi)]M_c,\quad
 \psi=m_\epsilon\phi-\Phi(s,z)/\epsilon,\quad
 \epsilon m_\epsilon\to\mu .
\]
\(B\) smooth symmetric trace-free, คาบใน \(\psi\), slow derivatives bounded และใช้ smooth compact pulses นอก poles, ไม่มี uncontrolled fast boundary data; \(|\Omega|=|\Phi_s|\) มีขอบล่างบวกบน support. ฐานปิดที่รูปทรง Kerr \(h_f,b_f=0\) และไม่มี caustic จนถึงปลาย. ใช้ข้อมูลปลาย normalize \(R_\epsilon(1)=R_f\) ผ่าน per-ray scale. นิยาม \(k=(-\Phi_z,\mu)\) เป็น angular phase covector, \(T=\langle\mathrm{tr}(B_\psi^2)\rangle_\psi\). ณ ลิมิต:
\[
e=e_b+e_w,\quad
e_b=[(\partial_s\log h)^2+h^2b_s^2]/4,\quad e_w=\Omega^2T/8,\quad
i_w=|k|_{\bar c^{-1}}^2T/8,\quad g_\phi=\Omega\mu T/4 .
\]
พิสูจน์ย่อ: \(c^{-1}c_s\) ใน frame มี slow term กับ \(-\Omega B_\psi+O(\epsilon)\). Cross term เฉลี่ยศูนย์; Raychaudhuri เป็น ODE ที่มีค่าผันแปรรวดเร็วใน \(s\). Integrate zero-mean part ตาม \(\partial_s\psi=-\Omega/\epsilon\) (integration by parts บน smooth compact support) ให้ phase-dependent \(R_s=O(\epsilon)\), \(R=O(\epsilon^2)\) รอบ angular mean; regular flat prefix และ terminal rescale รักษา order นี้. Mean จาก \(-\tfrac14R^2\mathrm{tr}(c^{-1}c_s c^{-1}c_\phi)\) ให้ \(R^2g_\phi\); mean จาก \(\partial_\phi\) divergence หาย, radial gradient term หลัง azimuth average เป็น \(2\langle R_s R_\phi\rangle=O(\epsilon)\). Torsion oscillation มาจาก leading \(\partial_\psi B_\psi/\epsilon\) ใน divergence แล้ว integrate ด้วย fast phase; leading ใน frame คือการหด \(B_\psi k\) ด้วย factor \(1/2\). สำหรับ symmetric trace-free \(2\times2\), \(|B_\psi v|^2=\frac12\mathrm{tr}(B_\psi^2)|v|^2\). จึงได้ \(i_w\); cross term ระหว่าง mean กับ zero-mean osc หาย. \(h |k|_{\bar c^{-1}}^2=\mu^2+h^2(k_z-b\mu)^2\), จึง
\[
g_\phi^2\le4h e_w i_w,\quad
\partial_s j=\tfrac12\partial_z(R^2h^2b_s)+R^2 g_\phi,\quad
I_\zeta\ge I_m+I_w,\qquad I_m=\int j^2/(R^4h)\,ds\,d\sigma,
\]
โดย \(j=\langle Z_\phi\rangle,\ I_w=\int i_w ds\,d\sigma,\ d\sigma=dz\,d\phi\). Slow polar torsion ทำให้งบจริงมากขึ้นอีก. การมี azimuthal variation จริงใน B จึงไม่เหมือนฐาน axial ล้วน. ลิมิตนี้มาจาก characteristic constraints; ไม่ได้ใช้ [Touati’s wave-gauge construction](https://doi.org/10.1007/s00220-023-04790-x) หรือ [Huneau–Luk’s Burnett limit](https://arxiv.org/abs/2403.03470v1) เป็นทฤษฎีการมีอยู่ของ spacetime นี้.

## 2. ขอบเฉพาะ \(J\) รวม ไม่ต้องสมมติว่าช่วงต้นไม่สร้าง spin

ให้ \(C(s)=\int_{S^2}j\,d\sigma\), \(D_f=\int R_f^4 h_f\,d\sigma\). Pole flux ของ \(R^2 h^2 b_s\) หายเพราะฐานเรียบที่แกน. Raychaudhuri และ positive terminal expansion ให้ \(sR_f\le R(s)\le R_f\) และ
\[
 \int_0^1 s(R/R_f)e\,ds=1-R'_f/R_f\le1,\quad
 \int_0^1 s^2e\,ds\le1,\quad
 h(s)/h_f\le H(s)=\exp[2\sqrt{(1-s)/s}].
\]
ข้อท้ายจาก \(|(\log h)'|\le 2\sqrt{e_b}\) และ Cauchy–Schwarz บน \([s,1]\). ไม่จำกัดว่าฐานช่วงต้นขยายหรือบีบได้เท่าไร.

ใช้ identity \(C_f=\int_{4/5}^1 [5C(s)+(5s-4)C'(s)]ds\). Storage term ≤ \(\sqrt{10D_f I_m}\) จาก \(|C|^2\le H(s)D_f\int j^2/(R^4h)d\sigma\) และ \(25\int_{4/5}^1 H(s)ds\le10\): หาก \(x=1-s\le1/5\), \(H(s)\le e^{\sqrt{5x}}\), substitute \(t=\sqrt{5x}\). Production term ≤ \(\sqrt{4e^{1/7}D_f I_w}\): ใช้ \(g_\phi^2\le4h e_w i_w\), \((R/R_f)^4\le R/R_f\) และ \(\sup(5s-4)^2 H(s)/s\le e^{1/7}\). Log ของ factor ถูกขอบด้วย \(\sqrt{5x}-(35/4)x\le1/7\). ใช้ Cauchy–Schwarz อีกครั้งรวมสอง action:
\[
 I_\zeta\ge\frac{(8\pi J)^2}{(10+4e^{1/7})D_f}.
\]
ที่ \(M=1\), Kerr \(S=r_f^2+a^2,\ \Sigma=r_f^2+a^2x^2,\ A=S^2-a^2\Delta(1-x^2)\), \(D_f=\int A^{3/2}(1-x^2)/\Sigma\,dx\,d\phi\le4\pi S^3\arctan(a/r_f)/(a r_f)\). ขอบวิเคราะห์ \(22.2210105753\) และคำนวณ \(D_f\) ตรงให้ขอบสูงกว่าเล็กน้อย. ใช้ \(A_r\) polynomial integral จาก [KERR_SHOULDER](KERR_SHOULDER.md) เพื่อ bound \(I_\zeta\le6.285278403\) โดยไม่ต้องพึ่ง quadrature. นี่เป็นการตัด **WKB family ในลิมิต** ไม่ใช่การรับประกันค่าตัดความถี่ finite ที่ใช้ได้กับทุก waveform.

## 3. Signed equatorial belt และ quiet tail ที่ไม่ต้องสมมติ WKB

ตรึง belt ด้วย labels \( |x_f|\le r_f/a\), \(D_b=\int_b R_f^4 h_f d\sigma\), \(Q_e=q_{\phi\phi,f}\) ที่ขอบ, \(C_{b,f}=\int_b j_f d\sigma\). ให้ \(s_0=1-\delta,\ H_0=H(s_0)\). เหมือน storage proof จะมี \(s_*\in[s_0,1]\) ที่ \(|C_b(s_*)|\le\sqrt{H_0D_b I_m/\delta}\). Fast torque จากนั้น ≤ \(\sqrt{4H_0D_b I_w/s_0}\). Drift ของสองขอบ ≤ \(4\pi Q_e H_0\sqrt{\delta/s_0}\) จาก \(\int s^2 e_b\le1,\ |h b_s|\le2\sqrt{e_b}\). จึง
\[
 I_\zeta\ge\frac{(|C_{b,f}|-4\pi Q_e H_0\sqrt{\delta/s_0})_+^2}
  {H_0D_b(\delta^{-1}+4/s_0)}.
\]
ใช้ Kerr \(D_b\le\pi^2S^3/(ar_f)\), \(Q_e\le S^2/(2r_f^2)\), \(C_{b,f}=4\pi a[2x+(1-x^2)Sx/\Sigma]_{x=r_f/a}\). ที่ \(\delta=.02\) ต้องอย่างน้อย \(343.2553\) แม้มี meridional shift. ไม่ใช้ net signed cancellation เพื่อซ่อนความต้องการของ belt.

**ผล exact แยกต่างหาก:** ถ้า \(c(s)\) เป็น axisymmetric ทั้งช่วงท้ายและไม่มี rapid forcing ให้ลบ production term \(4/s_0\) ออกจากตัวหาร. จริงแม้ \(R\) ยังมี azimuthal dependence: \(R''=-e(s,z)R\) ทำให้ \(R_s R_\phi-RR_{s\phi}\) คงที่ตาม \(s\), มี azimuthal mean ศูนย์ที่ปลาย \(R_f\) คงที่; axial drift ใช้ \(\langle R^2\rangle\le R_f^2\). ที่ \(\delta=.00011\) ขอบวิเคราะห์ \(6.61923>6.28528\), จึงไม่อาจจบด้วย conformally axisymmetric tail ยาวเท่านี้ แม้ว่าช่วงก่อนหน้าจะไม่สมมาตร. เป็นความยาว **affine fraction** ใน normalization นี้ ไม่ใช่ระยะพิกัดหรือ proper time.

## 4. การตรวจตัวเลขและผลต่อเส้นทางถัดไป

- แบบจำลองเฉลี่ยที่เปลี่ยนทั้ง \(h,b\) และกระจาย pulse: แก้ Raychaudhuri จาก flat vertex, evolve mean \(Z\) พร้อม fast source ที่ได้จากลิมิต, ปรับ chirality coupling ให้ \(J=.05\). ที่ \(768\times768\), \(\min\theta_L=1.79309\), \(I_m\simeq3682.74,\ I_w\simeq238598.23\) กับเพดานเฉพาะ fitted boost \(6.12048\); \(\int\theta_U\) เป็นบวกแทน Kerr \(-12.89179\). Full weighted residual ยังไม่เป็นศูนย์. นี่คือหนึ่งตัวอย่าง ไม่ใช่หลักฐานแทนขอบวิเคราะห์.
- [Finite-frequency comparator](../../research-mission/kerr-distributed-verification/finite_wkb.py) ทดสอบ optical/torsion ที่ไม่เฉลี่ยก่อน บน smooth nonround fixed reference; \(N=4,8,16,32\) ลู่เข้าหาลิมิต, \(I_{\rm osc}\) ที่ \(N=32\) ต่าง \(0.0741\%\), grid doubling ต่าง \(0.000296\%\). ไม่ใช่ exact Kerr endpoint หรือ global solution.
- ที่ half-shoulder \(a/M=.10\) สองเกณฑ์ยังคัด แต่ benchmark \(.20,.40\) **ไม่ถูกคัดด้วยขอบที่คำนวณนี้**; ไม่ใช่ positive construction. ห้ามสรุปว่าทุก Kerr cap ตก.

**ก้าวถัดไป:** ไม่เพิ่มความถี่หรือยืดพัลส์ในตระกูลเดิมเพื่อแก้ผลนี้. ทดสอบการเตรียมที่เปลี่ยนสมมติฐานจริง: เปรียบเทียบ finite-sphere/ingoing fill กับ smooth Kerr–Schild core ที่มีสนามจริงทั้งภายในและช่วง Kerr เดิม แล้วตรวจเงื่อนไขพลังงานและทางกลับของสถานีโดยไม่ใส่ analytic extension ตามบิต. [Burinskii et al.](https://arxiv.org/abs/gr-qc/0109085) ให้ comparator ด้าน regular source; ยังไม่ใช่หลักฐาน stationary-core preparation. หากกลับมา vacuum vertex ต้องมี slow nonaxisymmetric angular transfer หรือ phase dynamics ที่ไม่ใช่ลิมิตข้างบน. ต่อให้ข้ามด่านนี้ได้ ผลอ่านก่อนส่งยังต้องทดสอบสองการเลือกบิตภายใต้ preparation และกฎเดียวแบบ unconditional.

[ตัวเลข](../../research-mission/kerr-distributed-verification/results.json) · [หลักฐานปฐมภูมิ](../../research-mission/kerr-distributed-verification/PRIMARY_DISCOVERY.md) · [Council](../../research-mission/kerr-distributed-verification/COUNCIL.md) · [Verification](../../research-mission/kerr-distributed-verification/VERIFICATION.txt) · [PDFs](../../PAPER/kerr-distributed/MANIFEST.json)
