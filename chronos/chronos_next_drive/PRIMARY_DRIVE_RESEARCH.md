# CHRONOS‑X — แรงขับ redshift จากเปลือกมวลบวกด้านเดียว

**ผล:** เปลือกเป็นแหล่งแรงโน้มถ่วงที่ระบุสมการได้ ไม่ใช่การกำหนดหน้าปัดล่วงหน้า ในแบบจำลอง RN เฉพาะที่พบตัวอย่างเปลือกมวลบวกที่ผ่านการทดสอบเสถียรภาพแนวรัศมี และมีความถี่ต่ำกว่าอัตราเดินทางผ่านคอได้ แต่การสั่นอิสระให้ **ความต่างเฟสนาฬิกาแบบไม่สะสม** เล็กกว่า \(5.0\times10^{-12}\) ของเวลาอ้างอิงครบรอบในตัวอย่างที่ตรวจ ทางแสงภายนอกของเปลือกสถิตมี **delay เพิ่ม** เมื่อวัดด้วยเวลาอนันต์เดียวกัน นี่เป็นผลสำหรับแหล่งขับเฉพาะที่ ไม่ใช่ผลของการแก้ระบบ MMP+เปลือก+สนามเฟอร์มิออนที่จับคู่ครบ และไม่ใช่ทฤษฎีบทห้ามการย้อนเวลา

## 1. แหล่งขับที่มี stress ระบุได้

ให้ \(G=c=1\) และให้ \(m_\pm\) เป็น **พารามิเตอร์มวลเชิงความยาว** ไม่ใช่มวลหน่วยกิโลกรัม (คืนหน่วยด้วย \(m=GM/c^2\) และหารความยาวเชิงเวลาด้วย \(c\)); \(Q\) คือพารามิเตอร์ประจุแม่เหล็กใน metric ซึ่งมีหน่วยความยาว ไม่ใช่จำนวนฟลักซ์ \(q\) ของ MMP. วางเปลือกทรงกลมเป็นกลางที่ระยะ \(r_e\ll R\ll d\) รอบปาก A ใน matching region ที่มองปากและเปลือกแบบแยกจากอีกปากได้ชั่วคราว. ทั้งสองด้านของเปลือกใช้ \(f_\pm(r)=1-2m_\pm/r+Q^2/r^2\) และประจุ \(Q\) เดียวกัน. นี่ไม่ใช่การใช้ RN ที่ \(r=r_e\) แทนคอจริง. ปาก B และระบบพยุงระยะยังไม่มีในคำตอบทรงกลมนี้. [Maldacena–Milekhin–Popov, Eqs. (2.1)–(2.3), §§4–6](https://arxiv.org/html/1807.04726v3).

จาก Israel junction ให้ \(a=\sqrt{f_-(R)}\), \(b=\sqrt{f_+(R)}\), \(\Delta m=m_+-m_->0\). พิจารณากิ่ง ordinary normal และ \(R\) นอก outer RN horizon ของบริเวณ \(+\) หากมี. ที่สมดุล:

\[
\alpha=\frac{dt_-}{dt_+}=\frac{b}{a},\qquad
\sigma=\frac{a-b}{4\pi R},\qquad
p=\frac1{8\pi R}\left(\frac{1-m_+/R}{b}-\frac{1-m_-/R}{a}\right),
\]
\[
\frac p\sigma=\frac14\left(\frac{1-Q^2/R^2}{ab}-1\right).
\]

สมการสุดท้ายใช้ \(1-m_\pm/R=[f_\pm+1-Q^2/R^2]/2\). ดังนั้น \(0<p/\sigma<1/2\) ให้เปลือกที่สร้างความเค้นสัมผัสด้วยการกระจายทิศทางความเร็วในระนาบสัมผัสของอนุภาคมวลบวกที่มีอัตราเร็ว \(v^2=2p/\sigma<1\) ใน shell frame; ไม่มีการใส่ pressure ภายนอกที่ไม่ระบุ. ถ้าทุกอนุภาคมีขนาดโมเมนตัมเชิงมุมต่อมวลพัก \(j\), invariant shell energy \(m_s(R)=4\pi R^2\sigma=\mu\sqrt{1+j^2/R^2}\) และ shell stress obeys \(d(m_s)/dR=-8\pi R p\). ดู [Israel junction](https://doi.org/10.1007/BF02710419) และ [Gleiser–Ramirez, §§II–III](https://arxiv.org/abs/0807.4728) สำหรับ counter‑rotating shell constitutive relation. \(p/\sigma\) ผ่านเงื่อนไขนี้ไม่รับประกันการสร้างเปลือกหรือการอยู่รอดใน binary.

รากของ junction equation \(\sqrt{f_-+\dot R^2}-\sqrt{f_++\dot R^2}=m_s/R\) ให้ \(\dot R^2+V(R)=0\), \(V=f_--W^2\), \(W=\Delta m/m_s+m_s/(2R)\). \(\dot{}\) ใช้ proper time ของเปลือก. ที่ \(V=V'=0\), ความถี่ทางรัศมีใน \(t_+\) คือ \(\omega_+=b\sqrt{V''/2}\); การให้พลังงานแก่โหมดอิสระมีการเปลี่ยน ADM energy อันดับสองใน amplitude ไม่ใช่ขับ \(m_+(t)\) ตามใจ. ให้ \(u=\Delta m/m_s\), \(w=m_s/(2R)\), และ \(s=v^2\). อนุพันธ์ที่ใช้คือ
\[
RW'=s u-(1+s)w,\qquad
R^2W''=3(s^2-s)u+(2+5s-s^2)w,\qquad
V''=f_-''-2\big[(W')^2+WW''\big].
\]

**ขอบการทดสอบนี้:** เช็กเฉพาะ radial breathing ของเปลือกทรงกลมที่แยกจาก binary. ไม่ได้เช็ก particle evaporation, splitting หรือ \(\ell\ge2\) perturbations. [Pitre–Schneider–Poisson, PRD 113 124055 (2026)](https://doi.org/10.1103/ccxt-5ljs) พบ angular instability ใน **barotropic perfect‑fluid** thin shell ที่ตัด Minkowski/Schwarzschild; ไม่ใช่ theorem สำหรับ collisionless RN shell นี้ แต่เป็นเหตุผลที่ห้ามเรียก radial mode ว่า stability 4D. สำหรับคำตอบจริงควรใช้ collisionless layer ที่มีความหนาจำกัดและตรวจ modes แยก ไม่ใช้ผลของ thin shell แทนการทดสอบดังกล่าว.

## 2. แหล่งขับหนึ่งกรณีและขนาดที่คำนวณ

ที่ \((m_-,Q,\Delta m,R,d)=(1,1,0.01,10^{10},10^{12})\) และ \(\eta_R=|\delta R|/R=0.01\), ใช้ RN extremal **annulus proxy** ของปากใกล้ extremal, ไม่ได้วาง horizon จริงบนเส้นทาง. \(p/\sigma=5.0250\times10^{-11}\), \(V''=2.0100\times10^{-30}\,m_-^{-2}>0\), \(\omega_+=1.00250\times10^{-15}\,m_-^{-1}\) และ \(\omega_+(2d)=0.002005\). การตรวจด้วย Decimal 60 digits ให้ \(V(R)=0\) ภายใน \(10^{-40}\), ตรวจ \(V''\) ซ้ำด้วย central finite difference ที่ \(h/R=10^{-4}\) ได้ relative difference \(3.0\times10^{-8}\). สำหรับเกณฑ์ความถี่ให้ใช้ \(\omega_+\ell \ll 1\) และ \(\omega_+\Delta t_{\rm round}\ll 1\) จาก static background ที่เลือกจริง; ที่ \(y=\pi\ell/d\simeq2.35\) ค่า \(\omega_+(1+y)d\simeq0.00336\) เป็นเพียงการเปรียบเทียบสเกล. ค่า \(q,g\) ต้องเลือกให้สอดคล้องกับ Eqs. (2.3), (5.47), (5.49), (6.51) หากนำไปประกอบเป็นตัวเลข MMP ไม่ใช่แทน \(y=2.35\) ทุกกรณี. [MMP](https://arxiv.org/html/1807.04726v3#S5.SS5).

สำหรับ small radial oscillation \(R+\eta_R R\cos\omega_+t_+\),
\[
\delta\ln\alpha = \eta_R R\,\frac12\left(\frac{f_+'}{f_+}-\frac{f_-'}{f_-}\right)\cos\omega_+t_+,
\quad
|\delta\ln\alpha|_{\rm amp}\simeq \eta_R\frac{\Delta m}{R}.
\]
เฟสที่อินทิเกรตจาก **oscillatory component เท่านั้น** มี amplitude ไม่เกิน \(A_\tau=|\delta\ln\alpha|_{\rm amp}/\omega_+\). สำหรับ proper clock ที่รัศมีคงที่ใน annulus ต้องคูณ background \(\alpha\sqrt{f_-(r_A)}\) ซึ่งในตัวอย่างไม่เกิน 1. หน้าต่างเริ่ม–จบใด ๆ ให้ผลต่างเฟสไม่เกิน \(2A_\tau\) ใน linear sinusoidal approximation. ได้ \(|\delta\ln\alpha|_{\rm amp}\simeq10^{-14}\), \(A_\tau=9.97509\,m_-\), \(A_\tau/(2d)=4.98755\times10^{-12}\). ทิศทางสเกล \(A_\tau/(2d)\simeq \eta_R(\Delta m/m_-)\sqrt{m_-R}/(2d)\) เมื่อ \(\Delta m\ll m_-\ll R\). การทำให้สั่นช้าลงด้วยการขยาย R แต่ยังต้อง \(R\ll d\) ไม่ได้เพิ่ม ratio ให้ใกล้หนึ่งใน hierarchy นี้. ถ้าตรึง offset สถิต \(\alpha<1\) ไว้ นาฬิกาคนละเรือนสะสม proper-time difference ได้ แต่ **ไม่ได้** เพิ่ม time advance ของทางผ่านคอ. อย่านำ \(A_\tau\) ไปอ้างเป็นขีดบนของ coupled throat susceptibility; ยังไม่มีการคำนวณชิ้นนั้น. ผลตัวเลขเป็น first order in \(\eta_R\); ไม่ได้กำหนดศูนย์ของ second-order cycle average.

## 3. นาฬิกาสองเรือนไม่ใช่เส้นทางกลับสู่อดีต

แม้ใน shell problem เฉพาะที่ เมื่อเปลือกเคลื่อน การเทียบอัตรา \(t_\pm\) ที่ shell ไม่เท่ากับอัตราที่วัดโดยส่งแสงข้าม. กำหนด outgoing null labels \(u_\pm=t_\pm-\int^r f_\pm^{-1}dr\). จาก induced metric มี
\[
\frac{dt_-}{dt_+}=
\frac{f_+}{f_-}\sqrt{\frac{f_-+\dot R^2}{f_++\dot R^2}},\qquad
\frac{du_+}{du_-}=
\frac{\sqrt{f_-+\dot R^2}+\dot R}{\sqrt{f_++\dot R^2}+\dot R}>0 .
\]
ใน ideal radial crossing, ช่วงเวลาที่ receptor อยู่คงที่นอกเปลือกวัดได้คือ \(d\tau_B=\sqrt{f_+(r_B)}\,du_+\) ส่วนที่ emitter \(d\tau_A=\sqrt{f_-(r_A)}\,du_-\); \(\omega_{\rm rec}/\omega_{\rm emit}=d\tau_A/d\tau_B\). จึงมี Doppler term ที่โจทย์กำหนด clock normalization ตรง ๆ ไม่มี. ทั้งสองอัตราเป็นบวก.

เปรียบเทียบ outgoing light travel ที่ \(r_A<R<r_B\) กับ no-shell RN ที่มี \(m_-\) เดิม และใช้ \(t_+\) normalized ที่ infinity ทั้งคู่. ใน static spherical comparison:

\[
\delta t_{\rm ext}
=(\alpha^{-1}-1)\int_{r_A}^{R}\frac{dr}{f_-(r)}
+\int_R^{r_B}\left(\frac1{f_+(r)}-\frac1{f_-(r)}\right)dr>0 .
\]

สำหรับ \(r_A\gg m_-\), weak fields และ \(\Delta m/R\ll1\), \(\delta t_{\rm ext}\simeq\Delta m[(1-r_A/R)+2\ln(r_B/R)]\). ที่ \(r_B/R=100\) และค่าข้างต้นได้ประมาณ \(+0.10210\,m_-\) ใน standalone shell. ค่านี้เป็น **ส่วนเพิ่ม optical delay ในเวลาอ้างอิงเดียว** ไม่ใช่ค่าที่วัดด้วยนาฬิกาคนละเรือนก่อน–หลังวางเปลือก (clock rate ถูกเปลี่ยน). การแทน exterior RN จนถึง \(r_B\) เป็นตัวควบคุมทรงกลม ไม่ใช่ metric ของ binary; สมการชี้เฉพาะส่วนที่สูญหายไปถ้าเปลี่ยนปากเป็น prescribed clock. ถ้า geometry ที่จับคู่แล้วยังมี global time function \(t\) ร่วม ทุก causal leg ย่อมเพิ่ม \(t\) และไม่เกิดการกลับก่อนส่งบน worldline เดิม; ไม่ได้สมมติว่าทุก evolution ต้องรักษา branch นี้.


### ตัวควบคุมอะเดียแบติก: เพิ่มเวลาเดินทางภายนอกอย่างเดียวทำให้คอยาวขึ้น

เริ่มทำ dc control ได้โดย **ตรึง** \(d,d_0\) และ coefficients อื่นใน static MMP energy; เปลี่ยนเพียง optical length ภายนอกของ field line \(f_\nu\) ใน Eq. (5.47), ที่ \(f_\nu\) วัดด้วยฐาน \(d\). ให้ \(\kappa=d_0/d\ge0\), \(y=\pi\ell/d\), และ \(\langle\cdot\rangle=\int_0^2(\cdot)d\nu/2\). สมการ stationary คือ
\[
F(y;f)=\left\langle\left(\frac{y}{y+f_\nu}\right)^2\right\rangle-\frac14-\frac{3\kappa}{4y}=0,\qquad
F_y=2y\left\langle\frac{f_\nu}{(y+f_\nu)^3}\right\rangle+\frac{3\kappa}{4y^2}>0.
\]
ดังนั้น partial susceptibility
\[
\delta y = \frac{2y^2\left\langle\delta f_\nu/(y+f_\nu)^3\right\rangle}{F_y}
\]
เป็นบวกเมื่อ \(\delta f_\nu\ge0\) และไม่เป็นศูนย์ทุกเส้น. ถ้า \(0\le\delta f_\nu\le\epsilon f_\nu\) ขอบนี้ให้ \(0\le\delta y/y\le\epsilon\) ที่ linear order. มี **finite bracket** ด้วย: \(f_\nu\le f'_\nu\le(1+\epsilon)f_\nu\) ให้ \(y\le y'\le (1+\epsilon)y\). ที่ \(y\) เดิม \(F(y;f')\le0\); ที่ \((1+\epsilon)y\) ทั้งสัดส่วน \(y/(y+f_\nu)\) และพจน์ \(-3\kappa/(4y)\) ไม่เล็กลง จึงมี \(F((1+\epsilon)y;f')\ge0\). สำหรับ boundary condition ที่ตรึงไว้ การเพิ่ม return length ทำให้ Casimir support ที่มีผลกับสมดุลอ่อนลงและคอไม่สั้นลง.

ใน static spherical RN comparison ข้างต้น, optical three‑metric บนพิกัด \((r,\theta,\phi)\) มี radial coefficient \(f^{-2}\) และ angular coefficient \(r^2 f^{-1}\) เทียบเวลาเดียวกัน. ด้านนอกเปลือก \(f_+<f_-\) จึงเพิ่มทั้งสอง coefficients; ด้านใน prefactor \(\alpha^{-2}>1\) คูณ optical metric ทั้งก้อน. ดังนั้น **shell patch contribution บนเส้นทางเชิงพื้นที่เส้นเดิม** เพิ่ม optical length ทุกทิศ. ข้อสรุป susceptibility ใช้กับ contribution นี้โดยลำพัง; **ยังไม่รวมการขยับ field lines, asymmetric throat time matching, changes in d_0/quantum state, หรือ retarded response**. ไม่ใช่การพิสูจน์ว่า total delay ของ binary เพิ่มเสมอ.

ตรวจตัวเลขด้วยฟังก์ชัน stationary_root / line_lengths ที่มีอยู่ใน chronos/mmp_static_gate.py (128 quadrature nodes, ไม่เขียนผลทับ). เมื่อเพิ่ม \(f_\nu\) ทั่วกันขนาดเล็ก \(h=10^{-5}\) partial derivative สำหรับ \(\kappa=0,0.01,1\) คือ \(1.37376688,1.37079140,1.46050499\); central differences ตรงภายใน \(4.2\times10^{-11}\). ทดลอง finite nonuniform increment \(0.001 f_\nu\nu/2\) และตรวจ bracket \(y<y'<1.001y\) ผ่านทั้งสามกรณี. การเพิ่มสมมตินี้ใช้ทวนตัวแก้อนุพันธ์ ไม่ใช่การอ้างว่าเป็น profile ของเปลือกจริง.

## 4. ประตูตัดสินก่อนอ้างว่าเดินหน้าไปถึง past-bit

- **Known source ≠ controlled drive:** [(Sadhukhan, 2609.33511v2)](https://arxiv.org/abs/2609.33511v2) แสดงว่า linearized Bianchi constraints ต้องให้ LLL fermions ตอบสนองและมี induced Hall current พร้อมสมมติฐาน worldsheet lift; ผลที่ให้ไว้สำหรับ \(\ell=2,3,4\) ไม่ได้ปิดโจทย์ asymmetric mouth monopoles ที่ถูกขับ. [2610.09847v2](https://arxiv.org/html/2610.09847v2) ยังแยก parity sector และแสดงว่าความสอดคล้องไม่ได้ตรึง constitutive response ทั้งหมด. [Maeda v1.0](https://doi.org/10.5281/zenodo.23917339) กำหนด redshift ใน JT model; [ผลทวนในโครงการ](../maeda_replication/README.md) ยังกลับมาภายหลังในกรณีที่ตรวจ ไม่ใช่ 4D source response.
- **Quantum state must close the loop:** นิยาม in‑in linear response \(\delta\langle T_{\mu\nu}\rangle_{\rm ren}=K_{\rm ret}^{TT}\delta g+K_{\rm ret}^{TJ}\delta A+\text{local/contact terms}+\delta_{\rho_0}\) (integration ชัดใน actual kernel) และตอบสนองของ \(J\) พร้อมกัน กำหนด initial state, gauge anchoring และ scheme renormalization. เช็ก \(\nabla_\mu T^\mu{}_\nu=F_{\nu\lambda}J^\lambda\) ของ fermion sector ใน convention มาตรฐาน และ conservation ของ total stress (รวม EM + shell + ระบบพยุง). [Anderson–Molina‑París–Mottola, §§II–III](https://arxiv.org/abs/gr-qc/0209075). ต้องใช้ fermion optical path ทั้งคอและ exterior field‑line return ตาม [MMP Eqs. (2.12), (5.44), (5.47)](https://arxiv.org/html/1807.04726v3#S5.SS5). [Freivogel–Fumagalli–Tomašević, §§4.3–5 (v2)](https://arxiv.org/html/2606.12528v2) เป็นตัวควบคุมสำหรับ delayed fermion returns และการส่งผ่านใน background ไม่ได้พยากรณ์ response ของแหล่งค้ำคอ.
- **Decisive falsifier:** ที่ static MMP control \(T_0>0\), ให้ endpoint เป็นเหตุการณ์บน timelike clock W เดียวกันทั้งสองขา; คำนวณ \(B=\min[\tau_W(P_{\rm receive})-\tau_W(P_{\rm emit})]\) จาก causal front ไม่ใช่ packet peak. ใน weak-drive domain ที่ระบุล่วงหน้า หาก bound independent ของ \(|\delta B|\)+uncertainty \(<T_0\), ตัด drive family นี้. ถ้า perturbative/gauge/Ward/stability gate พังก่อน ให้รายงานว่าไม่มีคำตอบในโดเมนที่คุมได้ ไม่ใช่ causal verdict. ถ้าพบ \(B<0\) ที่ไม่ขึ้นกับพิกัดและยังอยู่ในโดเมนควบคุมจึงเริ่มทดสอบ bit-choice และการตรวจรับแยกกัน. \(A_\tau\) ข้างต้นบอกว่าการรวมผลจาก throat ไม่ใช่ correction เล็กที่ตัดทิ้งได้โดยยังเหลือ time advance เพียงพอ.
- **การคำนวณถัดไปที่ตัดสินได้จริง:** ตรึง monopole forcing \(\delta\ln\alpha\) และ optical delay จาก shell นี้ใน boundary condition ของ **closed** magnetic field line; ยกระดับ dc control ที่คำนวณแล้วจาก derivative ของ MMP Eq. (5.47) ด้วย \(d\)-profile ของ field‑line optical lengths ที่รวม shell, และ launch pulse ขนาดเล็กเพื่อแยก adiabatic length adjustment จากเฟสนาฬิกา. ขั้นนี้ทดสอบความจำเป็นของการ match clock + Casimir โดยไม่ต้องหาค่าขับใหญ่ก่อน. หากเจอ response ใหญ่ให้หา pole/unstable mode ใน susceptibility แทนการ extrapolate \(\omega_+\); หากโดเมน source พัง ให้ย้ายไป [Fu–Grado‑White–Marolf](https://arxiv.org/abs/1908.03273) เป็น comparative near‑chord transit ซึ่งมี margin ขาเดียวเล็กกว่า แต่ยังไม่ให้ past return และมีแหล่ง string/ขอบเขตเฉพาะต่างจาก MMP.

## วิธีทวนตัวเลข

แทนพารามิเตอร์ตัวอย่างในสมการส่วน 1–2. ใช้ \(m_s(R)=R(a-b)\) ที่สมดุล และ \(j/R=\sqrt{(2p/\sigma)/(1-2p/\sigma)}\); เก็บ \(\mu=m_s/\sqrt{1+(j/R)^2}\) และ \(\Delta m\) คงที่เมื่อ finite-difference \(V\). ต้องใช้ arithmetic ความละเอียดสูง เพราะแหล่งขับให้ \(f_+(R)-f_-(R)=-2\times10^{-12}\) ขณะที่ \(V''\sim10^{-30}\). ตัวเลขจากการคำนวณอิสระใช้ Python Decimal 60 หลัก ตรวจ \(0<p/\sigma<1/2\), \(0<\alpha<1\), \(V(R)\), \(V''>0\), และการลู่ของ finite difference. ไม่มีการรันโค้ด archive ของผู้เขียน.

