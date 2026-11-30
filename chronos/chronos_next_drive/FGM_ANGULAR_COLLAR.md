# CHRONOS-X · Finite angular collars: a compensated trace is not a reset

**คำตอบรอบนี้:** สร้างพัลส์สองแบบที่มีพลังงานบวกทั้งคู่และมีฟลักซ์พลังงานรวมเท่ากันทุกเวลา แต่ปรับการกระจายเชิงมุมให้ข้อมูลพื้นที่และ expansion *ส่วนต่าง* ตรงกันที่ผิวตัดท้าย. แม้ปรับทั้งสองโหมดเพิ่มจน Robinson–Trautman (RT) กลับศูนย์ได้ ตัวอย่างนั้นต้องป้อนคลื่นอิสระขาเข้า. เมื่อใช้ Einstein–Maxwell แบบ retarded โดยไม่ป้อนคลื่นดังกล่าว สนามกาลอวกาศและแม่เหล็กไฟฟ้า **ยังต่างกัน** หลังพัลส์. จึงตัดวิธีประกบตัวอย่างนี้กับ exterior เดิมที่ไม่เปลี่ยน แต่ไม่ตัดการประกบ exterior พลวัตหรือแหล่งแบบอื่น.

## 1. แหล่งจริงในขอบ RN; อะไรตรงกันก่อนเลือก

ใช้ \(M=1,Q=.8,r_+=1.6,r_-=.4,\kappa=.234375\) ซึ่งตรงกับ round-RN collar ของ benchmark [FGM](https://arxiv.org/html/1908.03273v2#S3) ที่อันดับนำ. แนวคิดคือถือ quantum-open reference ของ FGM เป็น target ที่จะจับคู่ภายหลัง; EQ ที่รัน **ขยายรอบ stationary leading RN** ไม่ใช่การรันบน full quantum-open FGM. ปล่อยข้อมูล incoming neutral dust แบบ characteristic ในทั้งสองแขน, ใช้ \(v\) ที่ future advanced ในแต่ละ lift:
\[
8\pi G T_{ab}^{\pm}=\frac{2\epsilon}{r^2}
\left[L_0(v)\pm\alpha L_d(v)P_2(\cos\theta)\right](dv)_a(dv)_b,\qquad\alpha=.6.
\]
\(L_d=\sum_j a_j b(v-c_j)\), \(L_0=\sum_j |a_j|b(v-c_j)\), \(\sum|a_j|=1\), \(b\) เป็น polynomial bump C³ ที่มีหน่วยอินทิกรัล, halfwidth .22, \(c_j=2.4+.8j\); ไม่มี source ก่อน \(v=2.18\). ทั้งสองพัลส์มี area-averaged Killing energy เท่ากันทุก \(v\), ต่างเฉพาะ \(\ell=2\), และ density ไม่ลบเพราะ \(|P_2|\le1\). โปรไฟล์นี้เรียบตามมุมบนทั้งทรงกลม ไม่ใช่ angular delta หรือ beam ที่จำกัดเฉพาะแถบ. \(\epsilon\) คือมวลพัลส์เรขาคณิตต่อ \(M\); ผลส่วนต่างด้านล่างคือ **ครึ่งหนึ่งของผลต่างสองแขนต่อ \(\epsilon\)**. ทั้งสองแขนเริ่มจากข้อมูลเดียวกัน แต่กำหนด pulse schedule หลังเลือก ไม่ใช่เปลี่ยนข้อมูลจากอดีต.

บน RN, \(k^a=-(\partial_r)^a,\ k_a=-(dv)_a,\ \nabla_k k=0\). เนื่องจาก \(\sqrt{-g}=r^2\sin\theta\), \(\nabla_a[(L/r^2)k^a]=0\) แม้ \(L\) ขึ้นกับมุม. กระแสไฟฟ้าเป็นศูนย์; ใน aligned RT \(\sqrt{-g}/r^2\) ยังไม่ขึ้นกับ \(r\). สัญญาณ neutrality ไม่ได้หมายความว่า \(δF=0\). ยังไม่มี launcher/แรงยึดของแหล่งที่รัศมีจำกัด; ถ้าตัด stream ที่ worldtube ต้องเพิ่ม surface flux และปฏิกิริยา.

ใน chart ขวา future horizon \(U=0\) ใช้ \(V=e^{\kappa v}/\kappa\) และ source เป็น \(T_{VV}\). บนตัวแทน future ฝั่งตรงข้ามของ \(V=0\) ใช้ \(U=e^{\kappa v_L}/\kappa>0\) กับ **future-oriented** \(v_L\) (สัญญาณ Killing time กลับกัน). ใช้ source เดียว pull back ด้วย deck isometry บน collars ที่สัมพันธ์กัน; \(P_2\) คงภายใต้การกลับทิศแกน, และ electromagnetic representative เปลี่ยน charge sign ได้ตามคู่ chart โดยสมการขึ้นกับ \(Q^2\) หรือเปลี่ยน \(F\) พร้อมกัน. ไม่มีการป้อน flux สองด้านอิสระหรือเอา conformal inversion Eq. (9) ของ worldsheet มาเป็น affine map ของสอง generator. Local representative ที่แลกได้ด้วย isometry ไม่พิสูจน์ว่าทั้งสองต่อเข้า common exterior พลวัตได้.

## 2. เกณฑ์สองโมเมนต์และเกจที่หน้าตัดไม่เป็นอนันต์

ยึด null pencil กับ common precursor และป้ายมุมบน generator ที่ขนส่งตามเส้นเดิม ไม่ใช้ event horizon ที่เลือกจากข้อมูลอนาคต. ที่สถานี RN ฐานมี \(\Theta_0=\sigma_0=0\), Raychaudhuri ให้ \(δ\Theta'=-8\pi G δT_{UU}\) และ \((δ\log\sqrt{q})'=δ\Theta\), prime คืออนุพันธ์ตาม affine \(U\). ดังนั้นที่ cut \(b_*\) เงื่อนไขให้ **ทั้ง** สอง quantities กลับค่าตั้งต้นคือ
\[
 \int_{a_*}^{b_*}\delta T_{UU}\,dU=0,\qquad
 \int_{a_*}^{b_*} U\,\delta T_{UU}\,dU=0 .
\]
เมื่อ \(U=e^{\kappa v}/\kappa\), โมเมนต์เหล่านี้เท่ากับค่าคงที่คูณ \(\int e^{-\kappa v}L\,dv\) และ \(\int L\,dv/\kappa\). ศูนย์พร้อมกันไม่ขึ้นกับ \(U\to aU+b,a>0\). พัลส์บวกเดี่ยวทำให้พื้นที่และอัตราขยายต่ำลง (monopole \(δ\Theta=-.44519663\) ณ \(v=6\) ต่อ \(\epsilon\), \(δ\log\sqrt q=-4.41783553\)); ตรวจการเปลี่ยนรัศมี \(-3.53426842\) ด้วย nonlinear Vaidya null pencil ที่เตรียมก่อนพัลส์. เหล่านี้ไม่ใช่ apparent/event-horizon identification.

ถ้าจะ reset **พัลส์บวกเดี่ยว** บน pencil เดิม ด้วย compensation ในช่วง affine \([c,d]\) หลังพัลส์, ให้ฟลักซ์เดิม \(P>0\) และ centroid \(\bar U<c\). เขียนส่วนบวก/ลบของ compensation เป็น \(P_+,P_-\) พร้อม centroid \(\mu_+,\mu_-\). สองเงื่อนไขให้ \(P_-=P+P_+\) และ \(P_+(\mu_+-\mu_-)=P(\mu_--\bar U)\). ดังนั้นลบอย่างเดียวไม่พอ, และ \(P_-/P\ge(d-\bar U)/(d-c)\). สำหรับช่วงชดเชย \(v=6\)–8 ได้ **1.953113** เท่าของฟลักซ์ affine บวกเดิม. ขอบคมในลิมิตแหล่งแคบที่ปลายช่วง ไม่ได้แสดงว่า QEI/RSET อนุญาตแหล่งลบนี้. ถ้า source ชดเชยอยู่แต่ใกล้แกนสตริง มันคืนข้อมูลทุก generator ที่อยู่นอก support ของมันไม่ได้ในสมการอันดับหนึ่งบน RN. อย่างไรก็ดี exterior พลวัตอาจ *รับ* ข้อมูลที่เปลี่ยนไปโดยไม่ต้อง reset เป็นค่าพื้นหลัง.

จาก FGM Eq. (33) สำหรับ \(Y=P_2,\mathcal L=6\), \(H=h_{UU}\), \(h_{UA}=jD_A Y\), และ angular trace coefficient \(C=\gamma^{AB}h_{AB}\):
\[
 8\pi G\!\int T_{UU,l}\,dU
 = \left(\kappa/r_+ +\mathcal L/(2r_+^2)\right)\int H\,dU
 + [\,\kappa U H/r_+ - C'/(2r_+^2)-\mathcal L j/r_+^2\,]_{a_*}^{b_*}.
\]
บน null pencil ที่เคลื่อน \(V=\epsilon q\), \(q'=-H/(2g_0)\) และ angular drift \(\eta^{A\prime}=-(\gamma^{AB}h_{UB}+g_0D^Aq)/r_+^2\). Pull-back trace ไปยัง generator เดิมคือ \(C_{\rm phys}=C+4r_+\kappa g_0 Uq+2r_+^2D_A\eta^A\). อนุพันธ์สองครั้งได้ Raychaudhuri ข้างบน (ตรงกับ Eq. 33). การตรวจ pure gauge \(\xi^V=\zeta(U)Y\) ให้ \(H=2g_0\zeta'\), \(j=g_0\zeta\), \(C=4r_+\kappa g_0U\zeta\), ดังนั้นพจน์ขอบหัก bulk โดยครบ รวม angular divergence, numerical residual \(-1.78\times10^{-15}\). Pure axial perturbation ไม่มี scalar \(\ell=2\) flux/projection ที่อันดับหนึ่ง; ไม่ใช้แทน polar test. บน open seed จริงอาจมี \(\Theta_0,\sigma_0,\langle T\rangle_0\) ที่ต้อง linearize และรักษา Ward/junction ทั้งระบบใหม่.

## 3. สองถึงสี่โมเมนต์: สิ่งที่จำลอง RT ช่วยทดสอบและสิ่งที่ซ่อนไว้

สำหรับโหมด \(\ell=2\) ใช้ 4D charged RT จาก [Ortaggio–Podolský–Žofka App. A](https://arxiv.org/abs/0708.4299). แบบแผน ingoing มี angular factor \(r^2 e^{-2\epsilon p(v)Y}\gamma_{AB}\), mass aspect \(2M+\epsilon m(v)Y\) (plus common monopole), \(F_{rv}=Q/r^2\), และ \(F_{vA}=-\epsilon m D_A Y/(4Q)\). ลิเนียไรซ์ได้
\[
 p'=-\mathcal L m/(8Q^2),\qquad m'=6M p'-\tfrac12\mathcal L(\mathcal L-2)p+2\alpha L_d .
\]
ใช้ retarded convolution จาก \(p=m=0\) ก่อน pulse. สเปกตรัม \(\lambda_\pm=+1.62462005,-8.65587005\) ใน \(M^{-1}\). นี่เป็น RT ansatz แบบตัดโหมดสำหรับช่วงจำกัด; ปัญหา ill-posedness ของ charged RT เต็มไม่ได้หายไปเมื่อรันโหมดเดียว ([Kozameh–Kreiss–Reula](https://arxiv.org/abs/0708.1933)). ห้ามใช้ growing mode ของ RT แทน instability ของ RN หรือ FGM.

ถ้า \(a_j\) เป็นสัมประสิทธิ์ของ polynomial ที่ราก \(e^{-\omega\Delta}\), จะหัก \(\int e^{-\omega v}L_d\) แบบ exact สำหรับ bumps รูปเดียวที่เลื่อนด้วย \(\Delta=.8\). ราก \(1,e^{-\kappa\Delta}\) ให้ **สาม taps** หักส่วนต่าง area/expansion แต่ปลาย RT ยังได้ \(p=-5.27850,m=+7.31781\). เพิ่มราก \(e^{-\lambda_+\Delta},e^{-\lambda_-\Delta}\) ให้ **ห้า taps** คืน \(p,m\) ของ RT ด้วย (relative weighted residuals ที่ cut อยู่ระดับอาร์เรย์ floating point); ช่วงกลางยังมี quadrupole expansion สูงสุด \(0.05014836\) ต่อ \(\epsilon\). เปลี่ยน coefficient ตามรูป closed-form ที่กำหนดก่อนการเลือก ไม่ fit คำตอบย้อนหลัง. **โมโนโพลร่วมไม่ได้ reset:** expansion ที่ท้ายของชุดห้าพัลส์ยัง \(-0.31944271\) ต่อ \(\epsilon\) ในทั้งสองแขน.

แต่ \(m(v)\ne0\) ระหว่างพัลส์หมายถึง free incoming EM \(F_{vA}\) ที่ไม่หายที่ \(\mathcal I^-\) ภายใน ansatz นี้ (และมี master boundary ทั้งสองช่อง). ถ้าบังคับไม่ป้อนช่องนี้ตลอด, ใน RT จะได้ \(m=0\), แล้ว \(p'=0\) และ \(L_d=0\) ภายใต้ precursor ที่ตรึง. RT reset จึงเป็น manufactured positive control ไม่ใช่ actuator dust-only ที่ผ่าน gate. การตรวจ Ricci tensor และ Maxwell divergence จาก finite differences ของ metric/2-form โดยตรงที่สี่เหตุการณ์ให้ error ต่อ \(\epsilon\) \(1.59\times10^{-7}\) และ \(1.86\times10^{-10}\); ไม่ได้ใช้สมการ Eq. 33 เป็นสูตร curvature ในการตรวจนี้.

## 4. คำตอบ retarded ที่ไม่มี free incoming modes: สนามยังค้าง

ใช้ gauge-invariant polar master fields \(\Psi=(\psi_g,\psi_e)\) ของ [Burton–Osburn Eqs. (3.20)–(3.26), Appendix B](https://doi.org/10.1103/PhysRevD.102.104030) ใน single RN exterior; โครงสร้าง master ของ RN/EM สอดคล้องกับ [Kodama–Ishibashi](https://doi.org/10.1143/PTP.111.29). กำหนด \(D=r(3M+\Lambda r)-2Q^2,\Lambda=2\). ใน Schwarzschild coordinates แหล่ง neutral null stream มีคู่ \(Q^{tt}=2\alpha L_d/(r^2 f^2),Q^{tr}=-fQ^{tt},Q^{rr}=f^2 Q^{tt}\) ต่อ \(\epsilon\), ส่วนกระแส EM และ angular stress projections เป็นศูนย์. แทนในสอง source equations และใช้ \(\partial_r|_t=\partial_r|_v+f^{-1}\partial_v\) แล้วอนุพันธ์ waveform หักกัน ได้
\[
 S_g/f = \frac{2\alpha L_d\,r(6Mr-8Q^2)}{(\Lambda+1)D^2},\qquad
 S_e/f = \frac{2\alpha L_d\,Q(\Lambda r^2+2Q^2)}{(\Lambda+1)D^2}.
\]
ทั้งสอง regular ที่ horizon; ช่อง EM หายเมื่อ \(Q=0\). วิวัฒน์ \(2\partial_v\partial_r\Psi+\partial_r(f\partial_r\Psi)-(\mathcal V/f)\Psi=S/f\); \(z=1-r_+/r\in[0,1]\) ให้ radial integral ทั้งโดเมน regular. เริ่มจาก \(\Psi=0\) ก่อน pulse และ \(\Psi(v,1)=0\) สำหรับ free incoming master trace. เรขาคณิตนี้ไม่มี non-RN exterior, string หรือเครื่องมืออยู่ใน solver. เทียบ manufactured RT ด้วย analytic master trace จาก (B2)–(B3) ที่ \(\mathcal I^-\); error ลด \(3.66\times10^{-7}\to2.28\times10^{-8}\) เมื่อเพิ่ม 161 → 641 จุด.

**ผลที่ตัด frozen reset:** สำหรับ waveform ห้าพัลส์เดียวกันแต่ไม่ป้อน free incoming waves, \((\psi_g,\psi_e)\) ที่ horizon และ \(v=6\) คือ \((1.86991\times10^{-3},\,7.6588\times10^{-4})\) ต่อ \(\epsilon\); ที่ \(v=9\) ยัง \((3.52529\times10^{-4},\,4.96717\times10^{-5})\). ขนาดท้ายไม่หายตาม grid refinement, ไม่ใช่ pure gauge. ผลนี้ตัดการต่อกับ exterior ที่ประกาศให้ *สนามเชิงมุมไม่เปลี่ยน* ณ cut นี้สำหรับ pulse ตัวอย่าง ไม่ใช่พิสูจน์ว่า waveform ทุกแบบหรือ exterior พลวัตต่อไม่ได้.

**ตรวจ finite Eq. 33 กับคำตอบ retarded:** ใช้ horizon limit ของ (3.17) และ inverse (B2), \(K_{\rm ang}=\partial_v\psi_g+(\Lambda+1)\psi_g/r_+-2r_+^2\alpha L_d/[(\Lambda+1)D_+]\), \(h_{vv}=r_+K_{\rm ang}'(v)+(\Lambda+1)D_+\psi_g/r_+^3-D_+K_{\rm ang}/r_+^2\), จึงไม่หารด้วย \(f(r_+)=0\). ใน gauge ใช้ \(j=0,C=2r_+^2 K_{\rm ang}\). ที่ cut \(v=3.5\), source \(-5.01483610\times10^{-2}\), residual \(5.56\times10^{-9}\) (คำนวณละเอียดสุด); ที่ \(v=6\), source เกือบศูนย์แต่ bulk \(-3.48227543\times10^{-4}\) หัก boundary \(+3.48227555\times10^{-4}\), residual \(1.22\times10^{-11}\). นี่เป็น check ของการประกอบ finite-cut terms ภายใต้ horizon reconstruction, ไม่ใช่หลักฐาน full junction. ภายใต้ source นี้การนำ arXiv v1 Eq. (3.14) มาแทนตรง ๆ ให้ทรานสฟอร์มส่วน EM ไม่ตรงกับ RT control; จึงใช้ (3.17)/(B2) ที่ตรวจผ่านทั้งตัวอย่างและผล retarded. ผู้ตรวจอิสระทวนเส้นทางจาก (2.29),(2.31),(2.33),(2.35) และรัน pulse อื่น; นี่เป็นข้อสังเกตการตรวจสูตร ไม่อ้างว่าตรวจทุกสมการฉบับวารสาร.

## ผลต่อเส้นทาง FGM และเกณฑ์ตัดสินของคณะตรวจ

ห้ามหาร residual ที่มีหน่วยต่างกันด้วย nominal opening \(w_0\simeq6\times10^{-21}\) แล้วเรียกว่า matched error: เราตรวจ numerics เทียบกับ **แหล่ง** ใน round RN เท่านั้น ยังไม่มี optical transfer function จาก master data ที่ปลาย cut ถึง \(w\) หรือถึงนาฬิกาสถานี. คำตอบที่เหมาะกว่าการเพิ่ม taps คือให้ exterior รับข้อมูล polar/shear/EM ที่คำนวณได้, สร้าง induced/extrinsic matching กับ finite-angle source และ state ที่เปลี่ยนบน **open reference** จริง, แล้วนับเวลาเส้นทางกลับใน exterior เดียว. ถ้าไม่มี dynamic boundary รองรับหรือยังมี global causal time function เพิ่มตามเส้นทางทั้งหมด ให้หยุดอ้างเส้นทางส่งบิตย้อนและหากลไกที่เปลี่ยนข้อกำหนดนั้นจริง. Null cut ที่นิยามย้อนหลังจากอนาคตไม่ให้ detector record ณ เวลาก่อน input. เกณฑ์รับยังคงบิตที่เลือกเป็นอิสระและอ่านก่อนเลือกบนเรือนเดียว โดยไม่ condition กับผลหลังเลือก.

Council: independent Codex advisers 5 คน (วรรณกรรม, finite-cut identity, Vaidya/CFT moments, outsider, alternate) + ผู้ประเมิน brief นิรนาม 1 คน; ไม่ใช้ LLM ภายนอก. ความเห็นตรงกันว่า **retarded master tail** มีน้ำหนักกว่า optical reset และไม่ควร optimize RT ตัดเทอมจนดูเหมือนสำเร็จ. ความเห็นต่างคือจะ optimize tail ที่ cut หรือย้ายไป dynamic exterior; signal ที่เป้าหมายต้องเดินทางจริงจึงให้ทดสอบ dynamic matching หนึ่งกรณีก่อน. เปลี่ยนคำตัดสินเมื่อมี source+state+matching ที่ตรวจอิสระได้และช่วยให้เวลาขากลับจริงเข้าใกล้ศูนย์หลังนับ budget ทั้งหมด.

[ผลโมเมนต์/RT](../../research-mission/fgm-angular-collar-verification/results.json) · [ผล retarded](../../research-mission/fgm-angular-collar-verification/retarded.json) · [เช็ก tensor](../../research-mission/fgm-angular-collar-verification/tensor-results.json) · [เปเปอร์](../../PAPER/fgm-angular-collar/MANIFEST.json) · [หลักฐานการตรวจ](../../research-mission/fgm-angular-collar-verification/VERIFICATION.txt).
