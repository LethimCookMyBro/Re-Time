# CHRONOS-X · แหล่งขับทรงกลมที่มีบัญชีพลังงานและขอบหน้าสัญญาณ

**ผล:** เปลือกเป็นกลางที่เก็บและปล่อยพลังงานให้ flux ที่ผิวตัดคำนวณได้ โดยมวล ADM ภายนอกคงที่และไม่ต้องเพิ่มกระแส Maxwell. ต่างจากเปลือกที่ขยับใน electrovac การยิงพัลส์มวลเข้าในให้ทั้งฟลักซ์, lapse และข้อมูล extrinsic เปลี่ยนด้วยมวลฟังก์ชันเดียวกัน. ใน annulus ที่ไม่ trapped พัลส์พลังงานบวกนี้ทำให้ radar echo ที่รัศมีตายตัวมาช้าลงทั้งใน advanced time และบน **นาฬิกาจริงเรือนเดียว** เทียบกับ RN ก่อนขับภายใต้การระบุสถานีและจังหวะปล่อยตรงกัน. นี่เป็น negative control ของการรับบิตก่อนเลือกบิต ไม่ใช่คำตอบของคอสองปาก.

ใช้ \(G=c=1\), signature \((-+++)\), \(Q\) คือประจุแม่เหล็กหน่วยความยาวใน metric, \(F=Q\sin\theta\,d\theta\wedge d\varphi\), และ \(n\) ชี้ไปทางรัศมีเพิ่มทุกด้านก่อนหาผลต่าง \([X]=X_+-X_-\).

## 1. ทางควบคุมที่ไม่มีฟลักซ์: เปลือก electrovac

เปลือก timelike รัศมี \(R(s)\) มี proper time \(s\), surface stress \(S^a{}_b=\mathrm{diag}(-\sigma,p,p)\), \(A_R=4\pi R^2\), \(E_s=A_R\sigma\), ด้านละ \(f_\pm=1-2m_\pm/r+Q^2/r^2\). บนกิ่ง ordinary orientation, \(\beta_\pm=\sqrt{f_\pm(R)+\dot R^2}\) และ
\[
 \beta_- - \beta_+=E_s/R,\qquad
 8\pi p=\left[\frac{\ddot R+\tfrac12 f_{\pm,r}}{\beta_\pm}+\frac{\beta_\pm}{R}\right],
 \qquad \dot E_s+p\dot A_R=A_R[T_{nu}]=0.
\]
สมการหลังมาจาก \(D_a S^a{}_b=-[T_{nb}]\); radial Maxwell stress เป็นสัดส่วนกับ metric ใน orbit space จึงให้ \(T_{nu}=0\) แม้เปลือกเคลื่อน. [Israel, ต้นฉบับ §§3–5](https://images.shoutwiki.com/gamebm/0/02/Israel1966_Article_SingularHypersurfacesAndThinSh.pdf).

ตัวอย่าง local pressure law โดยไม่กำหนด \(R(s)\) ตามใจ: surface scalar เป็นกลางที่มี action \(-\int\sqrt{-\gamma}\,[(D\phi)^2/2+V(\phi)]\) ให้ \(\sigma=\dot\phi^2/2+V\), \(p=\dot\phi^2/2-V\), \(\ddot\phi+2(\dot R/R)\dot\phi+V'=0\). เมื่อ \(V\ge0\) มี \(\sigma\ge |p|\); ความดันเปลี่ยนจากการสับเปลี่ยน kinetic/potential energy และงาน \(p\,dA_R\), ไม่ใช่ตั้งพลังงานเปลือกกับแรงดันแยกกัน. ในทางกลับกัน หากวิถีที่เสนอให้ stress เรียบและ \(\sigma>|p|\) และผ่านสมการอนุรักษ์ข้างต้น นิยาม \(\dot\phi=\sqrt{\sigma+p}\), \(V(\phi(s))=(\sigma-p)/2\) ได้ local material model หนึ่งแบบสำหรับ **วิถีนั้น** เท่านั้น. ตัวเลือกที่มีอยู่ในโครงการคือ collisionless tangential shell ซึ่งกำหนด \(E_s(R)\) จาก angular-momentum distribution แทน. [Gleiser–Ramirez, §§II–III](https://arxiv.org/pdf/0807.4728); [แหล่งขับเดิม](PRIMARY_DRIVE_RESEARCH.md). การเปลี่ยนวิถีภายหลังด้วยสัญญาณใหม่ต้องให้แรงกระตุ้นและรวมระบบควบคุมใน stress; ต่าง initial data ที่เตรียมไว้ไม่ใช่การเลือกบิตใหม่.

ตรึงผิวตัด \(a<R(s)\) และไม่มีวัสดุอื่นผ่านผิว: เรขาคณิตเฉพาะที่บริเวณผิวเป็น RN มวล \(m_-\) คงที่; \(\mathcal W_a\) มี **classical source flux = 0**. เปลือกยังเปลี่ยนความสัมพันธ์ระหว่างนาฬิกาที่แยกกันและเส้นเดินทางที่ตัดเปลือก. นั่นคือ clock/transport forcing แบบสัมพันธ์กัน ไม่ใช่ local gravitational radiation. [สูตร clock map และ one-way flight](TUBE_SOURCE_MATCHING.md).

## 2. ทางควบคุมที่มีฟลักซ์: พัลส์ null dust เป็นกลางจากคลังพลังงานบนเปลือก

ให้ฝั่งในเป็น fixed-\(Q\) ingoing RN–Vaidya, ฝั่งนอกเป็น RN มวล \(m_+>m_0\) คงที่:
\[
 ds_-^2=-f(v,r)dv^2+2dv\,dr+r^2d\Omega^2,\quad
 f=1-\frac{2m(v)}r+\frac{Q^2}{r^2},\quad
 T^{N}_{\mu\nu}=\frac{m'(v)}{4\pi r^2}(\partial_\mu v)(\partial_\nu v).
\]
\(m'(v)\ge0\) และเป็นศูนย์ก่อนพัลส์; ส่วนที่มี compact support คือ **luminosity** ไม่ใช่ \(\delta m\), ซึ่งค้างที่ค่าบวกหลังพัลส์. \(-\nabla^\mu v=-\partial_r\) เป็น future-directed affinely parameterized null geodesic และ \(\nabla_\mu(r^{-2}\nabla^\mu v)=0\); จึงรักษา \(T^{N}\) นอกตัวปล่อย. \(dF=d{*F}=0\) ใน annulus เพราะ \({*F}=\pm Q\,dv\wedge dr/r^2\) ใน gauge นี้; ฟลักซ์แม่เหล็กตรงกันที่ผิวและไม่มี sheet charge/current. Einstein tensor ส่วนพัลส์คือ \(G^r{}_v=-f_{,v}/r\) โดยตรง. Maxwell stress ของ monopole เองไม่ใช่รังสีทรงกลม และ null dust นี้ไม่ใช่คำตอบ exact ของ canonical massless scalar ที่มี null gradient. [Sueto–Yoshino, §§2.1 และ D.2](https://arxiv.org/html/2301.10456); [Faraoni–Giusti–Fahim, §2](https://link.springer.com/article/10.1140/epjc/s10052-021-09040-9).

**ปิดบัญชีที่ผู้ปล่อย:** ให้ \(p=w\sigma\), \(0<w<1\) (surface fluid, sound speed squared \(w\)) และกำหนด luminosity ฉีดเข้า \(\mathcal L(s)\ge0\) ใน rest frame ของเปลือก. เขียน \(f_+=f_{\rm RN}(m_+)\), \(f_-=f(v_-,R)\), ทั้งสองฝั่งใช้ advanced labels และ \(V_\pm=\dot v_\pm=(\beta_\pm-\dot R)^{-1}>0\). ใน \((v,r)\), \(u_\pm=(V_\pm,\dot R),\,n_\pm=(V_\pm,\beta_\pm)\) จึงได้
\[
 \dot v_-=V_-,\quad
 m'(v_-)=\mathcal L/V_-^2,\quad
 \frac{d\,m(v_-(s))}{ds}=\mathcal L/V_-,\qquad
 \dot E_s+p\dot A_R=-\mathcal L .
\]
พจน์ความเร่งใน pressure equation ใช้
\[
 K^\theta{}_\theta=\beta_\pm/R,\qquad
 K^s{}_s=\frac{\ddot R+\frac12 f_{\pm,r}-\frac12 f_{\pm,v_\pm}V_\pm^2}{\beta_\pm},
 \qquad 8\pi p=[K^s{}_s+K^\theta{}_\theta].
\]
ดังนั้นใน \(K^s{}_{s,-}\) เทอม recoil คือ \(+\mathcal L/(R\beta_-)\). สัมประสิทธิ์ของ \(\ddot R\) ใน jump คือ \(1/\beta_+-1/\beta_->0\) ตราบที่ \(m_+>m(v_-)\); เริ่มจาก angular constraint และใช้ pressure equation, flux balance, \(p=w\sigma\) เป็น ODE ไม่อัดวาง trajectory ไว้ล่วงหน้า. ตรวจ angular constraint ด้วยการอนุพันธ์จะได้ \(\dot E_s=-8\pi R\dot R p-\mathcal L\). พลังงานที่หลุดจากเปลือกต่อ \(ds\) กับมวลพารามิเตอร์ที่เพิ่มต่อ \(ds\) ต่างกันด้วย \(1/V_-\); มวลนอกคงที่เพราะเป็นการย้ายพลังงานที่มีอยู่ภายใน ไม่ใช่เพิ่มมวล ADM จากภายนอก.

สำหรับ precursor สถิต เลือก \(w\) จาก \(p/\sigma=\tfrac14[(1-Q^2/R_0^2)/\sqrt{f_{-,0}f_{+,0}}-1]\) ที่ \(R_0\) ใหญ่พอและมี \(\sigma>0\). \(\mathcal L=0\) คงคำตอบสถิต; เปิดพัลส์ขนาดเล็กบนหน้าต่างจำกัดให้คำตอบต่อเนื่องโดย \(E_s>0\), \(m(v)<m_+\), \(f_\pm>0\). ตัวปล่อยนี้เป็น effective surface reservoir กับ phenomenological emission law ไม่ใช่อุปกรณ์สร้างจริง. ใน exact spherical toy model การเปิดทั้งเปลือกเป็น symmetric boundary data; จุดควบคุมจุดเดียวบนทรงกลมต้องกระจายสัญญาณก่อนและช่วงกระจายไม่ spherical. ต้องนับเวลานั้นจากเหตุการณ์เลือกบิตจริง; อย่าเริ่มนาฬิกาเฉพาะเมื่อทั้งเปลือกพร้อม. รังสีเลี้ยวกลับหรือการ reset ให้ \(m\) ลดลงต้องเพิ่ม outflow/receiver; การให้ \(m'(v)<0\) ใน ansatz เดิมคือ ingoing negative energy ไม่ใช่การปิดปั๊ม.

## 3. Cut \(r=a\): Brown–York, Misner–Sharp และเทอมที่ต้องส่งต่อ

สำหรับผิว timelike ที่รัศมีคงที่ ให้ \(u=\partial_v/\sqrt f\), \(n=(\partial_v+f\partial_r)/\sqrt f\) และ \(K_{AB}=e^\mu_Ae^\nu_B\nabla_\mu n_\nu\). ที่ \(r=a\), \(d\tau_a=\sqrt f\,dv\), \(\gamma=-d\tau_a^2+a^2d\Omega^2\). ใช้ Brown–York reference แบบ flat sphere และตัวสร้างเวลาที่เป็น proper-time Killing ของ **induced metric**:
\[
 \begin{aligned}
 E_{\rm BY}&=a(1-\sqrt f),&
 E_{\rm MS}&=\frac a2(1-f)=m(v)-\frac{Q^2}{2a},\\
 \frac{dE_{\rm BY}}{d\tau_a}&=A_a T_{nu}=\frac{m'(v)}{f},&
 \frac{dE_{\rm MS}}{d\tau_a}&=\sqrt f\,A_a T_{nu}=\frac{m'(v)}{\sqrt f}.
 \end{aligned}
\]
Codazzi ให้ \(D_A\tau^A{}_B=-T_{nB}\) เมื่อ \(\tau^A{}_B=(K\delta^A_B-K^A{}_B)/(8\pi)+\tau_{\rm ref}{}^A{}_B\); สัญญาณบวกหมายถึงพลังงานเข้า. อีกทางคือ \(E_{\rm MS}=E_{\rm BY}-E_{\rm BY}^2/(2a)\). พลังงานสองนิยามต่างกันด้วย binding/redshift; การเทียบกำลังต้องใช้ตัวสร้างเวลาเดียวกัน. \(T_{nu}=T^N_{nu}\) ที่นี่; อีกสอง projection ของพัลส์คือ \(T^N_{nn}=T^N_{uu}=T^N_{nu}\). สำหรับเวลา \(t\) อื่น ให้ \(N=d\tau_a/dt\): \(dE_{\rm BY}/dt=N A_a T_{nu}\) แต่ charge ของ \(X=N u\) คือ \(N E_{\rm BY}\), จึงมีเทอมเพิ่ม \(E_{\rm BY}\,dN/dt\). [Brown–York, surface Hamiltonian และ charges](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.47.1407); [Hayward, unified first law (2.7), (3.4)](https://arxiv.org/pdf/gr-qc/9710089).

เทอมอันดับหนึ่งที่ **เกิดพร้อมกัน** ที่ fixed cut: \(f_0=f_{\rm RN}(m_0,a)\), \(\Phi=a^2\), \(f_{0,r}=\partial_r f_{\rm RN}(m_0,r)|_a\), \(K_2=K^\tau{}_\tau=(f_{,r}-f_{,v}/f)/(2\sqrt f)\). ที่ common advanced label:
\[
 \begin{aligned}
 \delta E_{\rm BY}&=\delta m/\sqrt{f_0},&
 \delta(n\Phi)&=-2\delta m/\sqrt{f_0},&
 \delta\ln(d\tau_a/dv)&=-\delta m/(a f_0),\\
 \delta K_2&=\frac{\delta m}{a^2\sqrt{f_0}}+
 \frac{f_{0,r}\delta m}{2a f_0^{3/2}}+
 \frac{\delta m'}{a f_0^{3/2}},&
 \delta(A_a T_{nu})&=\delta m'/f_0 .
 \end{aligned}
\]
ที่ \(a\) ใกล้ \(Q\) ต้องรักษา \(|\delta m|\ll a f_0\) สำหรับ linearization; เงื่อนไข \(f(v,a)>0\) คือ \(m(v)<(a+Q^2/a)/2\), ให้ margin \((a-|Q|)^2/(2a)\) เมื่อ \(m_0=|Q|\). สำหรับขาออก radial probe ที่เริ่ม ณ \(v_e\) พิกัดร่วม การแกว่งของ flight time \(h\) ในพิกัดนี้คือ
\[
 \delta v_b=4\int_a^b \frac{\delta m(v_0(r))}{r f_{0}(r)^2}\,dr,\qquad
 v_0(r)=v_e+2\!\int_a^r\!\frac{dx}{f_0(x)} ,
\]
ในขาเข้าที่ \(v=\mathrm{const.}\) ไม่มี \(\delta v\) ที่พิกัดเดียวกัน แต่ต้องแปลงการปล่อยและรับด้วย clock maps จริง. สูตรนี้ให้ \(h\) เฉพาะ probe radial ไม่ใช่ return ของ field line.

**สถานะ \(J_i\).** ใน exact spherical model ปิด **ฟลักซ์คลาสสิก** ได้: \(0\) ใน electrovac และ \(m'/f\) สำหรับพัลส์นี้ ภายใต้ orientation และ proper-time normalization ข้างต้น. แหล่งทรงกลมลดสู่ flux สองมิติด้วย \(\int a^2d\Omega\,T_{nu}\). การระบุเป็น \(J_i\) ใน [two-mouth contract](TWO_MOUTH_FORCING_CONTRACT.md) ต้องใช้ Hamiltonian/JT charge และ clock เดียวกัน แล้วหักเฉพาะ renormalized fermion flux ที่ closure นับแล้ว. การรู้ total flux จาก constraint กับการแยกองค์ประกอบเป็นคนละงาน; การตรึง \(J_i=0\) พร้อมพัลส์จึงลบแหล่งจริงเว้นแต่มีเทอมชดเชยในคำตอบ. หากให้ \(J_i\) ในแบบทรงกลมที่ปิดครบ ต้องระบุ state, finite-cutoff charge/subtraction, stress ของชั้นเปลี่ยนผ่านและงานของเวลาที่เลือก. เทอมลำดับแรกที่ exact spherical model นี้ไม่ได้กำหนดคือ fermion response ต่อ metric และ gauge (\(\delta\langle T_{nu}\rangle,\delta\langle j^\mu\rangle\)), การแปลงไปเวลา barycentric, non-monopole field/stress ของแรงค้ำและ companion, และ \(\delta\) ของ field-line transport/holonomy. ค่าคงที่ \(Q\) กำหนด flux integral ไม่กำหนดเทอมเหล่านั้น; ไม่มี bound เชิงตัวเลขของ residual ของสองปากจากผลนี้.

## 4. ขอบ exact: front ของพัลส์พลังงานบวก

ใน annulus ทดสอบ \(a\le r\le b<R(s)\), \(a>|Q|\), \(f>0\), เปรียบเทียบกับ RN มวลก่อนพัลส์ \(m_0\) ที่ใช้ \(a,b\), จุดปล่อยใน precursor และ turnaround รัศมีเดิม. \(m(v)\ge m_0\) ให้ \(g=g_0+[2\delta m(v)/r]dv^2\): กรวย causal ใน identification นี้อยู่ในกรวย \(g_0\). นิยาม \(\mathcal T=v-\int^r dx/f_0(x)\); มี
\[
 g^{-1}(d\mathcal T,d\mathcal T)=\frac{f-2f_0}{f_0^2}\le-\frac1{f_0}<0 .
\]
เลือก future orientation จาก precursor: \(\mathcal T\) เพิ่มแม้บนขาเข้า \(dv=0\). ดังนั้นทั้งโซ่ causal ที่เก็บอยู่ใน annulus เรียงเวลาเดียวกัน รวม causal directions ที่ไม่ radial. หากรวมเปลือกและ exterior RN ในสองภูมิภาคนี้ ให้ใช้ด้านนอก \(H(t_+)\) โดยกำหนด \(H(t_+(s))=\mathcal T(v_-(s),R(s))\); ทั้งสองฝั่งเพิ่มตาม \(s\), จึงต่อเป็นเวลาที่ต่อเนื่องและเพิ่มตาม causal curves ที่ผ่านผิว (piecewise ไม่ต้องอ้าง differentiability ที่ผิว). ผลจำกัดอยู่ใน branch ที่นิยามนี้ครอบคลุม.

**Echo บนนาฬิกาที่สถานี \(b\):** ขาเข้าเร็วสุดมี \(v=v_e\); ขากลับเร็วสุดมี \(dr/dv=f(v,r)/2\). ระบุ elapsed station time \(\tau_b\) ด้วย \(d\tau_b=\sqrt{f(v,b)}\,dv\) ในช่วง \(v_e\to v_b\). ที่ \(v\) เดียวกัน \(q(r)=f_0(r)/f(v,r)=1+2\delta m(v)/(rf)\) ไม่เพิ่มเมื่อ \(r\) เพิ่ม เพราะ \(\partial_r(rf)=1-Q^2/r^2>0\). ฉะนั้น
\[
 \frac{dr}{d\tau_b}=\frac{f(v,r)}{2\sqrt{f(v,b)}}
 =\frac{f_0(r)}{2\sqrt{f_0(b)}}\,\frac{\sqrt{q(b)}}{q(r)}
 \le\frac{f_0(r)}{2\sqrt{f_0(b)}}.
\]
ผลคือทั้ง \(v_b-v_e\) และ \(\Delta\tau_b\) ไม่น้อยกว่า RN ก่อนพัลส์; strict เมื่อขากลับตัดบริเวณ \(\delta m>0\) เป็นช่วงไม่ศูนย์. การเรียงเทียบ RN มวล \(m_0\) นี้ไม่ได้เทียบกับ stationary massive shell บนสถานีด้านนอกตัวปล่อย; การกระจาย reservoir ที่เปลี่ยนไประหว่างสองรันเป็นอีก reference. การลดอัตราเดินของนาฬิกาปลายทางถูกนับแล้ว. ถ้าหน้าพัลส์มาทีหลัง receipt จะเท่ากันพอดี. ถ้าพัลส์ทำให้มี trapped region สมมติฐานของ echo ที่ออกได้ไม่อยู่ในขอบนี้. ความเร็วของ probe อุดมคติเป็นขีดล่างของเวลา decode ไม่ใช่ผล BER ของเครื่องมือจริง.

**ขยายเครื่องหมายแบบมีเงื่อนไข:** สำหรับ smooth spherical source ที่ \(ds^2=-e^{2\psi}f\,dv^2+2e^\psi dv\,dr+r^2d\Omega^2\), ตั้ง \(\psi(v,b)=0\). สมการ \(rr\) ให้ \(\partial_r\psi=4\pi rT_{rr}\ge0\) เมื่อ NEC; จึง \(\psi\le0\) ด้านใน. ถ้า \(m(v,a)\ge m_0\) และ non-EM matter obeys DEC ใน untrapped annulus, \(\partial_r m=4\pi r^2[T^{\rm mat}_{k l}+(f/2)T^{\rm mat}_{ll}]\ge0\) จาก Misner–Sharp (\(l=-\partial_r\), \(k=e^{-\psi}\partial_v+(f/2)\partial_r\), \(k\cdot l=-1\)), หลังลบ Maxwell work ที่ \(Q\) คงที่. จะได้ \(e^\psi f\le f_0\), \(e^{-\psi}\ge1\); หาร metric ด้วย \(e^\psi\) แล้วเทียบ cone กับ RN เห็น coordinate outgoing bound เดิม. การเรียง **เวลานาฬิกาสถานี** ของสสารทั่วไปยังต้องพิสูจน์เงื่อนไขที่แทน ratio \(q(r)\) ข้างต้นแยกต่างหาก. แม้ไม่เทียบมวล บน compact regular chart ที่ \(e^\psi f\) bounded above, \(\mathcal T_\epsilon=v-\epsilon r\) มี norm \(-2\epsilon e^{-\psi}+\epsilon^2f<0\) สำหรับ \(\epsilon>0\) เล็กพอ. นี่ไม่ใช่ทฤษฎีบทเกี่ยวกับ topology หรือคอที่ต้องจับคู่ด้วย sector อื่น.

## 5. การทวนซ้ำในหน่วยเรขาคณิต

รัน Python standard library แบบ in-memory, RK4 เปรียบเทียบ 400/800/1600 steps. ใช้ \((Q,m_0,m_+,R_0,a,b)=(0.6,1,1.2,12,4,8)\), \(w\) จากสมดุล, \(\mathcal L=.01\sin^2[\pi(s-2)/3]\) เมื่อ \(2<s<5\) และ 0 ภายนอก, วิวัฒน์ \(s\in[0,8]\). เก็บ \(E_s\) จาก conservation ODE และเทียบกับ angular junction โดยไม่บังคับ projection ทุกก้าว. อีกเทสต์ใช้พัลส์โปรไฟล์อิสระ \(\delta m(v)=.07 x^3(10-15x+6x^2)\), \(x=\operatorname{clip}((v-2)/6,0,1)\), เพื่อทวนขอบ echo โดย solve ที่ \(r\) เป็นตัวแปร; ไม่ใช่ profile ที่ได้จาก ODE ของตัวปล่อยแรก.
 
| Steps | max \(\lvert E_s-R(\beta_- -\beta_+)\rvert\) | \(\delta v_b\) | \(\delta\tau_b\) |
|---:|---:|---:|---:|
| 400 | \(6.409\times10^{-14}\) | 0.225054855461 | 0.120895989073 |
| 800 | \(4.968\times10^{-15}\) | 0.225054855471 | 0.120895989080 |
| 1600 | \(3.081\times10^{-15}\) | 0.225054855472 | 0.120895989080 |

ที่ \(s=8\) ได้ \(R=12.283449805424,\ m_-=1.013250292596,\ E_s=0.205460795911\). Assert ทุกก้าวว่า \(E_s>0,\ m_-<m_+,\ R>b,\ f_+(R)>0\) และช่วง echo จากพัลส์เพิ่มทั้งสองเวลา; exit 0. เวลาที่ให้เป็นเลขทวนแบบจำลอง (หารด้วย \(c\) เมื่อแปลงหน่วยความยาวเป็นวินาที) ไม่ใช่ข้อมูลวัดหรือตัวเลขของคอ. สเต็ปทั้งสามเทียบสมการที่กำหนด ไม่ใช่การพิสูจน์เสถียรภาพของอุปกรณ์.


<details><summary>โค้ดทวนผล (Python 3)</summary>

```python
from math import sin, pi, sqrt
Q, m0, mp, R0, a, b = .6, 1., 1.2, 12., 4., 8.
F = lambda m,r: 1-2*m/r+Q*Q/r**2
Fr = lambda m,r: 2*m/r**2-2*Q*Q/r**3
def add(y,k,h): return tuple(x+h*d for x,d in zip(y,k))
def rk(fun,x,y,h):
    k1=fun(x,y); k2=fun(x+h/2,add(y,k1,h/2))
    k3=fun(x+h/2,add(y,k2,h/2)); k4=fun(x+h,add(y,k3,h))
    return tuple(t+h*(p+2*q+2*r+s)/6 for t,p,q,r,s in zip(y,k1,k2,k3,k4))
w=((1-Q*Q/R0**2)/sqrt(F(m0,R0)*F(mp,R0))-1)/4
E0=R0*(sqrt(F(m0,R0))-sqrt(F(mp,R0)))
def source(s,y):
    R,U,m,v,E=y
    Bm,Bp=sqrt(U*U+F(m,R)),sqrt(U*U+F(mp,R))
    V=1/(Bm-U)
    L=.01*sin(pi*(s-2)/3)**2 if 2<s<5 else 0
    p=w*E/(4*pi*R**2)
    acc=(8*pi*p-(Bp-Bm)/R-Fr(mp,R)/(2*Bp)+(Fr(m,R)/2+L/R)/Bm)/(1/Bp-1/Bm)
    return U,acc,L/V,V,-L-8*pi*R*U*p
def mvu(v,A):
    x=min(1,max(0,(v-2)/6))
    return m0+A*x**3*(10-15*x+6*x*x)
def ray(r,y,A):
    v,tau=y
    m=mvu(v,A); D=2/F(m,r)
    return D,D*sqrt(F(m,b))
for N in (400,800,1600):
    h=8/N; y=(R0,0,m0,0,E0); mx=0
    for j in range(N):
        y=rk(source,j*h,y,h)
        R,U,m,v,E=y
        mx=max(mx,abs(E-R*(sqrt(U*U+F(m,R))-sqrt(U*U+F(mp,R)))))
        assert E>0 and m<mp and R>b and F(mp,R)>0
    vals=[]
    for A in (0,.07):
        h=(b-a)/N; z=(0,0)
        for j in range(N): z=rk(lambda r,y:ray(r,y,A),a+j*h,z,h)
        vals.append(z)
    assert mx<1e-10 and all(p>q for p,q in zip(vals[1],vals[0]))
    print(N, 'junction_max',format(mx,'.3e'), 'R,m,E',*(format(x,'.12f') for x in (y[0],y[2],y[4])), 'dv,dtau',*(format(p-q,'.12f') for p,q in zip(vals[1],vals[0])))
```

</details>

**ยังไม่ได้ทดสอบ:** ความทนทานของเปลือกนอก spherical sector, การสร้างและกระจาย trigger จริง, absorption/reset หลังพัลส์, และ quantum/near–far matching. งานถัดไปของแบบจำลองคอคือป้อน cut data จากคำตอบเดียวพร้อมหัก flux ที่นับใน state จริง ไม่ใช้พัลส์เป็นตัวขับ lapse อย่างเดียว.
