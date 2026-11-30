# CHRONOS-X · ข้อมูลที่ผิวจับคู่ RN ให้ได้จริง

**ผล:** เปลือกทรงกลมเป็นกลางที่เคลื่อนด้านนอกเปลี่ยนเวลาเทียบกับสถานีภายนอกและแผนที่เวลาบิน แต่ไม่เปลี่ยนเรขาคณิตเฉพาะที่หรือส่งฟลักซ์คลาสสิกผ่านผิวรัศมีคงที่ใน annulus แบบ Einstein–Maxwell ที่แยกเดี่ยว ผลนี้ให้ข้อมูลที่สัมพันธ์กันสำหรับ reduced control \((\lambda,h)\) ไม่ได้ปิด \(J_i\) ของระบบสองปากจริง และไม่ได้แสดงการรับบิตก่อนเลือกบิต

## 1. ผิวด้านใน: ข้อมูล exact ใน proper time

ใช้ \(G=c=1\) เว้นแต่ระบุไว้ ให้ \(f_\pm(r)=1-2m_\pm/r+Q^2/r^2\), \(\Delta m=m_+-m_->0\), และ \(a<R(s)<b\) ตลอดหน้าต่างทดลอง ใน branch \(f_\pm>0\) ที่ใช้ ตรึงผิวจับคู่ \(\mathcal W_a=\{r=a\}\) ไม่ใช่ผิวสสารที่ \(R(s)\) ที่กำลังเคลื่อน ใช้ \((-,+,+,+)\), normal \(n=\sqrt{f_-(a)}\,\partial_r\) ชี้ไปทาง \(r\) เพิ่ม และ \(K=e^\mu e^\nu\nabla_\mu n_\nu\); กลับเครื่องหมาย \(K\) และ normal derivative หากด้านที่นำมาเทียบใช้ outward normal ตรงข้ามกัน คำนวณจาก RN ด้านในได้

\[
\begin{aligned}
 d\tau_a&=\sqrt{f_-(a)}\,dT_-,&
 \gamma_{AB}dx^Adx^B&=-d\tau_a^2+a^2d\Omega^2,\\
 K^\tau{}_\tau&=\frac{f'_-(a)}{2\sqrt{f_-(a)}},&
 K^\theta{}_\theta=K^\varphi{}_\varphi&=\frac{\sqrt{f_-(a)}}{a},\\
 \Phi&=r^2\big|_a=a^2,& n(\Phi)&=2a\sqrt{f_-(a)}.
\end{aligned}
\]

\(Q=(4\pi)^{-1}\int F\) ใน normalization เชิงเรขาคณิตที่ใช้เขียน \(f\); สำหรับ \(F=Q\sin\theta\,d\theta\wedge d\varphi\), \(dF=0\), \(n_\mu F^{\mu A}=0\) และ \(T^{\rm EM}_{\mu\nu}n^\mu u^\nu=0\) ที่ผิว เพราะ \(F\) มีแต่ angular legs และพจน์ trace คูณ \(n\cdot u=0\) เมื่อตัดสองปากจากคอเดียวกัน ฟลักซ์ใช้เครื่องหมายตรงข้ามตามทิศผิว แต่ \(|Q|\) ตรงกัน Flux through a sphere ไม่กำหนด angular distribution ของสนาม หรือ Wilson phase รอบ field line ใน binary. ด้านคลาสสิกไม่มี material crossing ที่ \(\mathcal W_a\); ที่ผิว \(R(s)\) ของเปลือกเอง pure magnetic RN ก็ให้ \(T_{ns}^{\rm EM}=0\) ทั้งสองข้าง เทอมอนุรักษ์เปลือกเมื่อไม่มี actuator จึงเป็น \(d(4\pi R^2\sigma)/ds+p\,d(4\pi R^2)/ds=0\). [Israel 1966, §§3–5, 8–9 (ต้นฉบับ)](https://images.shoutwiki.com/gamebm/0/02/Israel1966_Article_SingularHypersurfacesAndThinSh.pdf); [Gleiser–Ramirez, §§II–III](https://arxiv.org/pdf/0807.4728) ให้ stress law ของ counter-rotating shell ในบริบททรงกลมของเขา

ในการลดมิติแบบทรงกลม ให้คืน \(G\) ใน action แต่ใช้ \(Q\) หน่วยความยาวตามเดิม สำหรับ magnetic-flux sector และ Dirichlet ผิวเชิงเรขาคณิต การแทน ansatz เข้า bulk + GHY และรวม total derivative ให้

\[
 I_2=\frac1{4G}\int\sqrt{-g_2}\left[\Phi\mathcal R_2+\frac{(\nabla\Phi)^2}{2\Phi}+2-\frac{2Q^2}{\Phi}\right]
       +\frac1{2G}\int_{\mathcal W_a}\sqrt{-\gamma_1}\,\Phi K_2 .
\]

เขียน \(\Phi=Q^2+\phi\) จะได้ JT term \(\phi(\mathcal R_2+2/Q^2)\) ถึงอันดับหนึ่งและพจน์ topological จากส่วน \(Q^2\); นี้เป็นการอนุมานเฉพาะ magnetic sector ไม่ได้กำหนด variational boundary term ของ Maxwell modes ที่ไม่ใช่ monopole. ข้อมูลที่ต้องเทียบกับคอคือ \((\gamma_1,\Phi,K_2,n\Phi,F)\) และ stress junction ไม่ใช่ตั้ง slope ของ JT เท่ากับ lapse ที่สถานีด้านนอก [Brown et al., §VI และ App. C](https://arxiv.org/pdf/1810.08741); [MMP, §§5.1, 5.3.2](https://arxiv.org/html/1807.04726v3#S5.SS3.SSS2). จุดตัดกับคอจริงต้องอยู่ใน overlap: \(Q^2/\ell\ll a-|Q|\ll |Q|\) ในการเทียบ near-extremal ของ MMP และต้องเช็ก finite-cutoff และ quantum corrections ในคำตอบที่จะใช้ ดังนั้น \(a=100m_-\) ที่ใช้คุม echo เดิม **ไม่ใช่** JT cut เมื่อ \(m_-\simeq|Q|\).

**ข้อจำกัดของ \(J_i=0\).** จาก Codazzi/Brown–York ความลู่ของ surface stress ถูกกำหนดโดย normal–tangent projection ของ bulk stress (เครื่องหมายตาม convention) บวกเงื่อนไขงานจากข้อมูลขอบเมื่อใช้ time flow ที่ไม่ใช่ isometry. ใน control ข้างต้น \(\mathcal W_a\) มี proper-time isometry และไม่มีฟลักซ์คลาสสิก ค่าพลังงาน Brown–York ที่ใช้ flat reference คือ \(E_a=a(1-\sqrt{f_-(a)})/G\) คงที่ จึงตั้ง **ส่วนเพิ่มของ classical source flux เฉพาะที่** เป็นศูนย์ได้ แต่ \(J_i\) ใน [two-mouth contract](TWO_MOUTH_FORCING_CONTRACT.md) เป็น residual หลังหัก flux เฟอร์มิออนที่นับแล้วและแปลง normalization ของ JT; ไม่มีสมการจาก RN เปล่าที่ตรึง residual ของ binary ให้ศูนย์ ถ้าตรึง exact RN เป็น **ข้อมูลเต็ม** ทั้ง induced และ extrinsic ที่อันดับ perturbation แล้วปล่อยให้คอมี \(T_{n\tau}\) หรือ quasilocal charge ที่เปลี่ยนโดยอิสระ จะขัดกับ matching constraint หากไม่มี surface layer หรือการตอบสนองด้านนอกที่ชดเชย [Brown–York, §§IV–V, โดยเฉพาะ Eq. (5.1)](https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevD.47.1407/fulltext). ตัวอย่างความไวของ cut: ถ้ารับ spherical mass perturbation ที่ตรึง \(Q,a\), จะมี \(\delta E_a=\delta m/(G\sqrt{f_-(a)})\) และ \(\delta(n\Phi)=-2\delta m/\sqrt{f_-(a)}\); ที่ cut ซึ่ง \(f_-\ll1\) อย่าตัดทิ้งจากขนาด \(\delta m\) อย่างเดียว

## 2. แรงขับ \(\lambda\) กับเวลาเดินทางขาเดียว \(h\) มาจาก shell map เดียว

ใช้ \(T=T_+\) ที่ normalize ที่อนันต์ของปัญหาทรงกลม กำหนดจุดตัดเวลา \(T_\pm(s)\) บนเปลือก แล้วลาก \(T\)-label เข้า annulus ผ่าน \(T_-(T)=T_-\big(T_+^{-1}(T)\big)\) (ไม่ใช่แผนที่ส่งแสง) First fundamental form ที่เปลือกให้

\[
 \alpha(T)=\frac{dT_-}{dT}=\frac{f_+(R)}{f_-(R)}
      \sqrt{\frac{f_-(R)+\dot R^2}{f_+(R)+\dot R^2}},\qquad
 \frac{d\tau_a}{dT}=\sqrt{f_-(a)}\,\alpha(T).
\]

ให้ \(R=R_0+\xi(T)\), \(\dot R=dR/ds\); linearize ที่ rest โดยตรึง \(m_\pm,Q,a\) ถ้า \(t_i\) เป็น local proper time คูณค่าคงที่ตาม convention ใน reduced model จะได้ \(\lambda_{\rm sh}=\delta\ln(d\tau_a/dT)=k\,\xi\), โดย \(\alpha_0=\sqrt{f_+/f_-}\) และ \(k=\Delta m(1-Q^2/R_0^2)/(R_0^2f_+f_-)\) ที่ \(R_0\); velocity เริ่มที่อันดับสองใน \(\alpha\). ในการประกอบ binary ต้องคูณ \(dT_{+,i}/dT_{\rm bary}\) จาก near/far matching อีกชั้น ไม่ใช่มี infinity normalization สองอันที่ปรับได้อิสระ. การแปลงเวลาเดียวกันเลื่อนทั้ง \(\lambda_i\) และ endpoint labels ของ \(h_{i,l}\); observable ต้องคงเดิมเมื่อเปลี่ยนเพียงพิกัด

สำหรับ **radial one-way control** นิยาม \(I(R)=\int_a^R dr/f_-\), \(E(R)=\int_R^b dr/f_+\), \(T_0\) เป็นเวลา launch บน label เดียวกัน สำหรับขาออก จุดตัดจริง \(T_c\) obeys \(\int_{T_0}^{T_c}\alpha\,dT=I[R(T_c)]\) และ \(T_{\rm arr}=T_c+E[R(T_c)]\); สำหรับขาเข้า \(T_c=T_0+E[R(T_c)]\) และ \(\int_{T_c}^{T_{\rm arr}}\alpha\,dT=I[R(T_c)]\). แปรทั้งจุดตัดและ lapse ให้

\[
  h_{\rm radial}=
  \underbrace{\left(\frac{1}{\alpha_0 f_-}-\frac1{f_+}\right)}_{C=(\alpha_0-1)/f_+}\xi(T_c^{(0)})
  -\int_{\text{inner leg}^{(0)}} \lambda_{\rm sh}(T)\,dT .
\]

ช่วงอินทิกรัลคือ \([T_0,T_c^{(0)}]\) สำหรับขาออก และ \([T_c^{(0)},T_{\rm arr}^{(0)}]\) สำหรับขาเข้า ข้อทดสอบที่เขียนไว้เดิมเป็น [radial echo](MOVING_SHELL_FRONT.md) ไม่ใช่ \(h\) ขาเดียว และไม่ใช่ \(h_{i,l}\) สำหรับ field line เบี่ยงมุม ค่าคลาดรับรองเฉพาะสูตรที่นี่: แก้สมการจุดตัดด้วย bisection และ Simpson 1024 panels, \(m_-=1.2,Q=1,\Delta m=.4,R_0=30,a=15,b=80,T_0=.3,\omega=.17,\xi=\epsilon\cos(\omega T)\). ที่ \(\epsilon=0.001\) central difference ขาออก \(0.0155989221895\) เทียบ analytic \(0.01559892247273\), ขาเข้า \(0.01813605815926\) เทียบ \(0.01813605838133\); error \(2.83\times10^{-10}\) และ \(2.22\times10^{-10}\) ตามลำดับ และลดลงประมาณ 4 เท่าจาก \(\epsilon=0.002\). ใช้ \(\dot R^2=(dR/dT)^2 f_+/(f_+^2-(dR/dT)^2)\) ในการแก้สมการ exact สำหรับ trajectory ที่กำหนดเพื่อทวน kinematics; ไม่ได้ใช้ sinusoid นี้เป็นคำตอบสสาร RN.

## 3. ลำดับขนาดของเทอมที่หายไปใน binary

ค่าด้านล่างเป็น **order estimates ใน buffer/weak field ไม่ใช่ bound** สำหรับ proxy เดิม \(m_-\simeq |Q|=1,\Delta m=.01,R=10^{10},d=10^{12},\eta=|\xi|/R=.01,\omega_+=1.0025\times10^{-15}m_-^{-1}\). มี \(|\lambda_{\rm sh}|\simeq10^{-14}\); radial one-way ของ shell ในลิมิต \(a\ll R\), \(I/\alpha_0\simeq R\), \(\omega_+R\ll1\) ให้แอมพลิจูดประมาณ \(2\eta\Delta m=2\times10^{-4}m_-\) ต่อขา ที่ cut ใกล้ RN horizon ให้ใช้ \(I\) เต็ม ไม่สมมติ \(I\simeq R\) หากไม่ตรวจ. กลุ่มต่อไปนี้เป็นข้อมูลที่ต้องหาเพิ่ม:

| แหล่ง | เทอมแรกและขนาดโดยประมาณ | ผลต่อการทดสอบ |
|---|---|---|
| Companion monopole และการเคลื่อนศูนย์กลาง | ใน barycentric weak-field time, \(dT_{+,i}/dT_{\rm bary}=1-U_{{\rm comp},i}-v_i^2/2+\dots\), \(U_{{\rm comp},i}\sim m_j/d\sim10^{-12}\) และ \(v_i^2\sim m_-/d\sim10^{-12}\) ใน equal-mass circular MMP control. ส่วนที่เปลี่ยนจริงคือ \(-\delta U_{\rm comp}-\mathbf v_i\cdot\delta\mathbf v_i\) เช่น \(O[(m_j/d)\,\delta d/d]\) ที่ตรึงมวล. | ค่าคงที่ร่วมกัน calibrate ใน baseline ได้ ไม่ใช่ forcing. ต้องแก้โลกเส้นของศูนย์กลางและเลือกเวลากลางเดียว จึงแยก time-dependent/common/odd part ได้. |
| แรงค้ำหรือแรง Lorentz และ tidal geometry | ใน frame ที่ตาม worldline, metric dipole จาก **proper acceleration** มีขนาด \(O(|\mathbf a_{\rm proper}|R)\), อาจเป็น \(O(m_-R/d^2)\sim10^{-14}\) ถ้าประคองปากหรือมีแรงแม่เหล็กที่ขนาดนี้ ส่วน gravitoelectric tide \(|\mathcal E|R^2\sim m_jR^2/d^3\sim10^{-16}\); gravitomagnetic tide ต่ำไปอีก \(O(v)\) ในลำดับ PN นี้. ที่ผิว \(a\) ให้แทน \(R\) ด้วย \(a\) ในการกะสเกลของสนามภายนอกก่อน strong-field matching. | Newtonian dipole ความโน้มถ่วงที่ลบใน local free-fall ไม่ใช่ proper acceleration. ค่า tide ที่ shell เป็น \(\ell=2\) ไม่ใช่ monopole lapse โดยตรง; ไม่มีการฉายเป็น monopole ที่ linear order รอบ exact spherical baseline แต่ field-line observables ไม่ได้เฉลี่ยแบบ sphere และ binary ไม่ spherical. |
| Companion Maxwell field และ LLL | \(|B_j|/|B_i|\sim |Q_j/Q_i|(R/d)^2\sim10^{-4}\) ที่ shell และแทน \(R\to a\) ที่ cut; uniform field จากคู่เป็น dipolar บน sphere จึงไม่เพิ่ม net \(Q\). บริเวณขานอกที่ \(r\sim d\) สองสนามอาจขนาดใกล้กัน; rotation ของคู่ยังให้ \(E/B\) scale \(O(\Omega d)\) ก่อน screening. | ต้อง solve induced currents, angular stress และการจับคู่สายสนาม; fixed flux ไม่ตรึงรูปเส้น, holonomy, return distribution หรือ \(\delta\langle T_{n\tau}\rangle\). คำนวณ \(h_l\) จาก extremals/null legs บน worldsheet ที่เปลี่ยน และ \(h_p\) จากหน้าสัญญาณของ probe ของจริงแยกกัน. |
| ขานอกและ endpoint motion | ใน PN far zone มี terms จากตำแหน่ง/ความเร็วปลาย, จาก \(g_{0a}\) และ Shapiro variation \(2\int \delta U\,dl\) ณ อันดับแรกในกรณี static weak-field chart; path ของ field line ยังเปลี่ยนเอง. ระยะเปลี่ยน \(2\times10^{-4}m_-\) ในขา radial ยาว \(\sim d\) เท่ากับ fractional \(2\times10^{-16}\) แล้ว; ไม่ได้บอกว่า \(\delta d\) มีค่านั้นจริง. | ต้องเทียบสอง worldtubes และรังสีใน gauge เดียวกัน; ไม่เอาเวลา echo หรือเฟสนาฬิกามาแทน arrival map. ถ้าขับผิวทรงกลมล้วนโดยยึด ADM mass ของ shell และศูนย์กลาง ใน isolated exterior ไม่มี \(\delta U\) ด้านนอก shell เงื่อนไขนี้ไม่สืบไปถึง binary โดยอัตโนมัติ. |
| Actuation และงาน/รังสี | โหมดอิสระให้ \(\delta m_{\rm osc}\simeq m_s (\omega_+\xi)^2/2\simeq 5.0\times10^{-17}m_-\) ใน weak field (\(m_s\simeq\Delta m\)); restoring force scale \(m_s\omega_+^2|\xi|\sim10^{-24}\) ใน geometrized units. นี่เป็นพลังงานโหมดอันดับสอง ไม่ใช่ bound ของ stress, masses, transmitted power หรือ EM ของอุปกรณ์ขับที่อันดับหนึ่ง. | สอง free phases ที่ตั้งมาก่อนไม่เท่ากับสอง choices จาก precursor เดียวกัน. ถ้าใช้ force ให้มี actuator stress/field และงานใน balance; อย่างน้อยหา retarded source multipoles และ \(T_{n\tau}\), ตรวจการรักษา \(dF=0\) กับ charge/current continuity. |

สำหรับ gravitational scalings ใช้ [Taylor–Poisson §§V–VII](https://arxiv.org/pdf/0806.3052) เป็นการเทียบโครงสร้าง matching ของ **Schwarzschild ไม่ประจุ** ไม่ใช่คำตอบของ binary นี้; ค่าขนาดข้างบนได้จากการขยาย Newtonian companion potential และ Coulomb magnetic field. [MMP §6.1 และ App. G](https://arxiv.org/html/1807.04726v3#S6.SS1) ระบุแรงดึงดูดรวมแม่เหล็ก–ความโน้มถ่วง, screening ของ exterior rotation, orbital and radiative scales. [Sadhukhan polar v2 §§4.4, 7, 10](https://arxiv.org/html/2609.33511v2) และ [axial v2 §§3, 5–6](https://arxiv.org/html/2610.09847v2) แสดงกิ่ง perturbation และ Ward consistency แต่ไม่ให้ retarded constitutive response ของ source สองปากนี้ ค่าคงที่ background, angular perturbation และค่าที่เปลี่ยนตามการเลือกบิตเป็นคนละอย่าง จึงห้ามรวมตัวเลขในตารางเป็น total error bar

**งานคำนวณถัดไปที่ตัดสินได้:** เลือกแบบ orbit/support และ localized actuator ที่มี stress/charge conservation; สร้าง matching worldtubes จาก common precursor สองสาขา; ให้ข้อมูล \(\lambda_i,h_{i,l},h_p\) และ retarded quasilocal/fermion response ใน gauge เดียว แล้วตรวจ momentum constraint ที่ cut ก่อนระบุ \(J_i\). วัดเวลาแรกที่ receiver อ่านความต่างของบิตได้เทียบเหตุการณ์เลือกบน proper clock เรือนเดียว ถ้าขอบบนของ front advance พร้อม uncertainty ต่ำกว่า stationary round-trip margin จึงตัด source family นี้ในโดเมนนั้น หากคำนวณไม่ได้เพราะ EFT หรือ matching ล้ม ให้รายงานว่าไม่ตัดสินผล ไม่ใช่ no-go สากล

## 4. หลักเทียบจากการทดลองจริงนอกเหนือจาก time dilation

- **ใกล้กับโจทย์ “บิตจริง” ที่สุดในงานที่ตรวจ:** Stenner–Gauthier–Neifeld ใช้สอง optical symbols ที่เริ่มแตกต่างภายหลังและวัด BER เทียบ vacuum. ใน fast-light setup ที่มี vacuum flight \(L/c=1.3\) ns พีค Gaussian มาเร็วกว่า \(27.4\pm1.1\) ns แต่เวลาถอดสัญลักษณ์ที่เกณฑ์ BER \(0.1\) ใน medium **ช้ากว่า** vacuum \(3.4\pm1.5\) ns ก่อนชดเชย detection latency; ผลหลังใช้แบบจำลอง latency สอดคล้องกับ causal propagation. นี่เป็น benchmark ของ endpoint timing/decoder ไม่ใช่ wormhole analogue ที่มี geometry จริงหรือการตรวจ past return. [Nature 425, 695–698](https://doi.org/10.1038/nature02016); [วิทยานิพนธ์ Stenner §§4.1.4, 5.2, 6.2](https://webhome.phy.duke.edu/~qelectron/pubs/MStennerThesis.pdf).
- **ใกล้กับการวัดขานอกเชิงแรงโน้มถ่วง:** Cassini วัดอนุพันธ์ของ two-way Shapiro delay ผ่าน Doppler และได้ \(\gamma-1=(2.1\pm2.3)\times10^{-5}\) ไม่ใช่การวัด negative front. [Bertotti–Iess–Tortora, Nature 425, Eq. (1)–(2)](https://doi.org/10.1038/nature01997). กลไกเชิงทฤษฎีที่เวลาเดินทางในคอใกล้ \(d\) กว่า MMP คือ [Fu–Grado-White–Marolf](https://arxiv.org/html/1908.03273), แต่ \(t_{\min}=d+\text{logs}\), มี string support และช่องผ่านชั่วคราว จึงยังไม่ใช่ lab benchmark หรือ past-bit candidate ที่ผ่านเกณฑ์. ส่วน [Angulo et al., PRL 136 (2026)](https://doi.org/10.1103/gjfq-k9dv) วัด weak value ของ atomic excitation โดย condition กับ photon transmission ไม่ได้วัดผลจากตัวเลือกที่ยังไม่เกิดโดยไม่คัดผล

โปรโตคอลควบคุมที่ทำซ้ำได้เมื่อมีชุดทดลองแล้ว: สลับ reference/medium ที่ calibrate ทางกลับบนสถานีเดียว, เลือกบิตหลังช่วง precursor ที่เหมือนกัน, กำหนด BER/ช่วงเวลา/false-positive corrections ล่วงหน้า, เก็บทุก trial (รวม erasure) และแยก timestamp กับ detector latency. ค่าพีคหรือผลที่คัดย่อยเป็นตัวควบคุมลวงได้ ข้อมูลในเอกสารนี้ยังไม่ใช่ผลทดลองของ CHRONOS-X และยังไม่มีคำตอบ 4D แบบปิดสำหรับ binary ที่ถูกขับ
