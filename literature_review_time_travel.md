# Literature Review: การเดินทางข้ามเวลาและย้อนเวลาในฟิสิกส์ทฤษฎี

**วันที่ทบทวน:** 30 พฤศจิกายน 2026 · **ประเภท:** ทบทวนเชิงบรรยายและเชิงเปรียบเทียบจากงานวิจัยต้นฉบับ

## บทสรุป

การที่นาฬิกาสองเรือนเดินต่างกันเป็นผลที่วัดได้จริง ส่วนการกลับสู่อดีตเป็นปัญหาคนละระดับ: สัมพัทธภาพทั่วไป (GR) มีปริภูมิ-เวลาที่ประกอบด้วยเส้นโลกปิดแบบ timelike แต่การมีคำตอบทั้งปริภูมิไม่ได้แปลว่าสร้างมันจากข้อมูลเริ่มต้นที่ปกติหรือรักษาให้เสถียรได้ รูหนอนที่ผ่านได้และ warp drive ไม่ได้ให้การย้อนเวลาโดยอัตโนมัติ ส่วน D-CTC และ P-CTC เป็นกฎสำหรับแบบจำลองควอนตัม ไม่ใช่ผลทดลองที่สร้างเส้นโลกปิดจริง ทฤษฎีบทเรื่องขอบฟ้า Cauchy และข้อจำกัดด้านพลังงานให้เหตุผลรองรับ chronology protection ภายใต้สมมติฐานเฉพาะ แต่ยังไม่ใช่ข้อพิสูจน์สากล

## ขอบเขตและเกณฑ์คัดเลือก

คัดงานที่ให้คำตอบสมการสนามหรือเกณฑ์เชิงสาเหตุโดยตรง งานที่ทดสอบเสถียรภาพหรือโต้แย้งข้ออ้างเดิม และงานที่กำหนดแบบจำลองควอนตัมหรือทฤษฎีบทจำกัดโดยตรง ตรวจชื่อ ผู้แต่ง ปี และสถานะกับวารสารเจ้าของบทความหรือ arXiv ของผู้เขียน ใช้ปีวารสารเป็นหลักและแยกปีพรีพรินต์เมื่อแตกต่างอย่างมีนัยสำคัญ ไม่รวมสื่อทั่วไป ทฤษฎีที่ใช้คำว่า time reversal เพียงในความหมายสมมาตร หรือการย้อนสถานะควอนตัมที่ไม่ได้เกี่ยวกับเงื่อนไขแบบ CTC รายการเป็นแผนที่งานแกนหลัก ไม่ใช่ข้ออ้างว่าครบทุกผลงานที่ตีพิมพ์

### บันทึกคำค้นและการคัดแหล่ง

- วันที่ค้น: **30 พฤศจิกายน 2026 (JST)** ใช้ [SciSpace](https://scispace.com/) และ [OpenAlex Works](https://help.openalex.org/api/) ค้นหาเบื้องต้น แล้วเปิดบทความต้นฉบับบน [arXiv](https://arxiv.org/search/advanced) และหน้าวารสาร โดยเฉพาะ *Physical Review D*, *Physical Review Letters* และ *Classical and Quantum Gravity* เพื่อแยกปีตีพิมพ์ออกจากปีอัปโหลด preprint หรือปีพิมพ์ซ้ำ ตัวอย่าง: SciSpace คืนระเบียนพิมพ์ซ้ำของ Gödel ปี 2000 แต่ [ฉบับต้นทางของ APS](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.21.447) ตีพิมพ์ปี 1949
- OpenAlex: ใช้ `GET /works?search=<คำค้น>&per_page=6&select=id,doi,title,publication_year` แบบไม่ใช้ API key และดูหน้าแรกแต่ละชุด รายการที่ค้นพบไม่ได้ถูกรับเข้าทั้งหมด ตัวอย่างเพิ่มเติมจาก OpenAlex คือ [Santiago, Schuster & Visser](https://openalex.org/W3162128611) และ [Emparan & Tomašević](https://openalex.org/W3196498889); ตาราง SciSpace แสดง 11 ระเบียนคัดเลือก ส่วนข้อสรุปด้านฟิสิกส์ด้านล่างอิงบทความต้นฉบับ ไม่ใช่คำสรุปจากดัชนี

| คำค้น OpenAlex ที่ใช้จริง | จำนวนผลที่ดัชนีรายงาน |
|---|---:|
| closed timelike curves Gödel Tipler | 200 |
| traversable wormholes Einstein Dirac Maxwell exotic matter | 326 |
| warp drive null energy condition superluminal | 261 |
| postselected teleportation closed timelike curves Deutsch | 52 |
| chronology protection compactly generated Cauchy horizon | 217 |

ตัวเลขเป็น `meta.count` ณ เวลาค้นก่อนคัดกรองและตัดรายการซ้ำ ไม่ใช่จำนวนเปเปอร์ที่อ่านหรือจำนวนงานที่เข้าเกณฑ์ งานที่คัดเข้ามีอย่างน้อยหนึ่งอย่าง: คำตอบเรขาคณิตชัดเจน, กลไกการย้อนเวลา, ข้อจำกัดแบบทฤษฎีบท/การคำนวณ, งานทดสอบสมมติฐาน หรือหลักฐานทดลองอ้างอิงโดยตรง งานนี้เป็น **structured narrative review** ไม่ใช่บรรณานุกรมครบทุกเปเปอร์หรือ systematic review แบบ PRISMA

## สัญลักษณ์และเกณฑ์ร่วม

กำหนดลายเซ็นเมตริก $(-,+,+,+)$; ใช้ $G=c=1$ และใช้ $\hbar=1$ ในตัวอย่างอสมการควอนตัม เว้นแต่ระบุเป็นอย่างอื่น เมตริกบางตัวเขียนด้วยพิกัดหรือเครื่องหมายต่างจากบทความต้นฉบับ แต่สมมูลกัน

- **การไปอนาคตแบบสัมพัทธภาพ:** เวลาเฉพาะตามเส้นโลกคือ $\tau=\int\sqrt{-ds^2}/c$; ในปริภูมิ-เวลาแบน $d\tau=dt\sqrt{1-v^2/c^2}$. ผู้เดินทางอาจมีอายุน้อยกว่าผู้รอเมื่อพบกันอีกครั้ง แต่ไม่ได้กลับสู่อดีต [Hafele & Keating, *Around-the-World Atomic Clocks: Observed Relativistic Time Gains*, Science **177**, 168–170 (1972)](https://pubmed.ncbi.nlm.nih.gov/17779918/); [Bothwell et al., *Resolving the gravitational redshift across a millimetre-scale atomic sample*, Nature **602**, 420–424 (2022)](https://www.nature.com/articles/s41586-021-04349-7) วัดความถี่ที่เปลี่ยนไปตามความสูงภายในตัวอย่างสตรอนเชียมในระดับมิลลิเมตร
- **NEC (null energy condition):** $T_{\mu\nu}k^\mu k^\nu\ge0$ สำหรับเวกเตอร์ null ทุกตัว; **WEC:** $T_{\mu\nu}u^\mu u^\nu\ge0$ สำหรับเวกเตอร์ timelike ทุกตัว จึงตรวจจากผู้สังเกตชุดเดียวไม่ได้ WEC อนุมาน NEC ได้โดยลิมิต timelike→null เมื่อเทนเซอร์มีความสม่ำเสมอ **ANEC:** $\int_\gamma T_{\mu\nu}k^\mu k^\nu\,d\lambda\ge0$ ตาม null geodesic สมบูรณ์ที่ใช้ affine parameter; เงื่อนไขแบบเฉลี่ยบนเส้น achronal หรือบน horizon เป็นข้อสมมติที่ต้องระบุแยก [Friedman, Schleich & Witt](https://arxiv.org/abs/gr-qc/9305017), [Hochberg & Visser](https://arxiv.org/abs/gr-qc/9802048), [Santiago, Schuster & Visser](https://arxiv.org/abs/2105.03079).
- ใน GR สำหรับทิศ null สมการ Einstein ให้ $R_{\mu\nu}k^\mu k^\nu=8\pi T_{\mu\nu}k^\mu k^\nu$ เพราะพจน์ที่แปรตามเมตริก รวมทั้ง $\Lambda g_{\mu\nu}$ หายไปเมื่อหดดัชนีกับ $k^\mu k^\nu$; แต่ใน modified gravity ต้องแยก $T^{\rm matter}$ ออกจาก $T^{\rm eff}$ และแยก **NEC ของสสาร** ออกจาก **null convergence condition ของเรขาคณิต** [Lobo & Oliveira](https://arxiv.org/abs/0909.5539).

## 1. Closed Timelike Curves (CTCs)

CTC คือเส้น $\gamma$ ที่กลับสู่เหตุการณ์เดิม $\gamma(0)=\gamma(1)$ โดย tangent ชี้อนาคตและ $g(\dot\gamma,\dot\gamma)<0$ ตลอดทาง ผู้เดินทางยังมี proper time เดินหน้า หาก $\phi$ มีคาบ $2\pi$ และวงที่ตรึงพิกัดอื่นมี $g_{\phi\phi}<0$ ตลอดวง วงนั้นเป็น CTC ที่เลือกทิศชี้อนาคตได้ เกณฑ์นี้ **เพียงพอ** สำหรับวงเชิงมุม ไม่จำเป็นสำหรับ CTC รูปอื่น [Gödel](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.21.447), [Carter](https://journals.aps.org/pr/abstract/10.1103/PhysRev.174.1559).

### Gödel และ Gödel-type metrics

เขียนภาค hyperbolic ($m^2>0$) ของครอบครัวแบบเนื้อเดียวในพิกัดทรงกระบอกได้เป็น

$$
ds^2=-[dt+H(r)d\phi]^2+dr^2+D^2(r)d\phi^2+dz^2,\qquad
D(r)=\frac{\sinh(mr)}m,\quad H(r)=\frac{2\omega}{m^2}[\cosh(mr)-1].
$$

สัญญาณการหมุนถูกกำหนดด้วยเครื่องหมาย $\omega$. ได้ $g_{\phi\phi}=D^2-H^2$ และ $H/D=(2\omega/m)\tanh(mr/2)$. สำหรับ Gödel เดิม $m^2=2\omega^2$ จึงมีวง timelike ที่ $r>(2/m)\operatorname{arsinh}1$; สำหรับภาค $m^2\ge4\omega^2$ ไม่เกิดวงชนิดนี้และ $t$ เป็น temporal function ที่รัศมีจำกัด เพราะ $g^{tt}=-1+(H/D)^2<0$ (ตีความลิมิตที่แกน) จึงไม่มี CTC ในโดเมนพิกัดที่ขยายอย่างสม่ำเสมอ แบบเดิมใช้ฝุ่นไร้ความดันหมุน ความหนาแน่นบวก และค่าคงที่จักรวาลลบ ซึ่งไม่ได้ทำให้ NEC ล้มเหลวเอง [Gödel 1949](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.21.447), [Rebouças & Tiomno 1983](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.28.1251), [ตัวอย่างงานต้นฉบับที่แสดง $H,D$ ชัดเจน](https://link.springer.com/article/10.1140/epjc/s10052-023-11521-y).

### van Stockum–Tipler cylinder

ใน **ภายในฝุ่น** ของทรงกระบอก van Stockum กำหนดรัศมีผิว $R$ และพารามิเตอร์หมุน $a$:

$$
ds^2=-dt^2+2ar^2dt\,d\phi+r^2(1-a^2r^2)d\phi^2
     +e^{-a^2 r^2}(dr^2+dz^2),\qquad r\le R.
$$

ตรงนี้ $ar>1$ เป็นเกณฑ์สำหรับวงภายในเท่านั้น ต้องไม่สับสนกับเงื่อนไขแขนงหมุนเร็ว $aR>1/2$ ของคำตอบสุญญากาศภายนอกที่ต่อเข้ากับทรงกระบอกอนันต์ ข้อเสนอว่าทรงกระบอกความยาวจำกัดอาจทำงานได้ไม่ใช่ผลพิสูจน์ในบทความ Tipler [van Stockum](https://www.cambridge.org/core/journals/proceedings-of-the-royal-society-of-edinburgh/article/abs/ixthe-gravitational-field-of-a-distribution-of-particles-rotating-about-an-axis-of-symmetry/40E39372658C7031B0C4316A36154F46), [Tipler](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.9.2203).

| งานต้นฉบับ | กรอบคณิตศาสตร์และข้อจำกัด |
|---|---|
| **Kurt Gödel (1949)**, [An Example of a New Type of Cosmological Solutions of Einstein's Field Equations of Gravitation](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.21.447), *Rev. Mod. Phys.* **21**, 447 | จักรวาลเนื้อเดียวแบบหมุน มี CTC ในเรขาคณิตของคำตอบทั้งปริภูมิ ไม่ใช่กระบวนการสร้าง CTC จากบริเวณที่มี causal structure ปกติ |
| **W. J. van Stockum (1938 ตามระเบียนวารสาร)**, [The Gravitational Field of a Distribution of Particles Rotating about an Axis of Symmetry](https://doi.org/10.1017/S0370164600013699), *Proc. R. Soc. Edinburgh* **57**, 135–154 | ฝุ่นหมุนแข็งแบบสมมาตรตามแกนและยาวอนันต์; บรรณานุกรมบางแห่งใช้ 1937 แต่ระเบียน Cambridge ให้ปีเล่ม 1938 |
| **Frank J. Tipler (1974)**, [Rotating cylinders and the possibility of global causality violation](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.9.2203), *Phys. Rev. D* **9**, 2203 | วิเคราะห์ causal structure ของทรงกระบอกหมุนเร็วอนันต์; ผลไม่ยืนยันอุปกรณ์ที่ยาวจำกัด |
| **M. J. Rebouças & J. Tiomno (1983)**, [Homogeneity of Riemannian space-times of Gödel type](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.28.1251), *Phys. Rev. D* **28**, 1251 | จัดกลุ่มเมตริกผ่าน $H'/D=2\omega,\ D''/D=m^2$ และให้ตัวอย่างจักรวาลหมุนที่ไม่ละเมิด causality; การหมุนอย่างเดียวไม่พอ |
| **Brandon Carter (1968)**, [Global Structure of the Kerr Family of Gravitational Fields](https://journals.aps.org/pr/abstract/10.1103/PhysRev.174.1559), *Phys. Rev.* **174**, 1559 | ใน maximal analytic extension ของ Kerr ที่หมุนและไม่เป็นทรงกลม $g_{\phi\phi}=\sin^2\theta[r^2+a^2+2Mar\sin^2\theta/\Sigma]$, $\Sigma=r^2+a^2\cos^2\theta$ สามารถติดลบในบริเวณต่อไปยัง $r<0$ ใกล้ ring singularity; ผลนี้ไม่ได้แสดงว่าหลุมดำที่ก่อตัวจริงให้เส้นทางที่เข้าถึงและกลับสู่อดีตของผู้สังเกตภายนอกคนเดิม |
| **J. Richard Gott III (1991)**, [Closed timelike curves produced by pairs of moving cosmic strings: Exact solutions](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.66.1126), *Phys. Rev. Lett.* **66**, 1126 | เส้นคอสมิกสตริงตรงขนานอนันต์สองเส้นเคลื่อนสวนกัน; ถ้า $\gamma_s>1/\sin(4\pi\mu)$ ในกรณีความหนาแน่นต่อหน่วยความยาวเท่ากัน จะมีวง CTC; ไม่ใช่ผลสำหรับลูปสตริงจำกัด |
| **Carroll, Farhi, Guth & Olum (1994)**, [Energy-momentum restrictions on the creation of Gott time machines](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.50.6190), *Phys. Rev. D* **50**, 6190 | ในทฤษฎีแรงโน้มถ่วง $2+1$ มิติ เริ่มจากข้อมูลบนผิวเปิดที่ momentum รวมเป็น timelike: การสลายของอนุภาคนิ่งให้พลังงานไม่พอทำ Gott pair ตามแบบจำลอง |
| **Friedman, Morris, Novikov, Echeverria, Klinkhammer, Thorne & Yurtsever (1990)**, [Cauchy problem in spacetimes with closed timelike curves](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.42.1915), *Phys. Rev. D* **42**, 1915 | วิเคราะห์เงื่อนไข self-consistency ของสนามคลาสสิกและอนุภาคบนพื้นหลัง CTC; เงื่อนไขความสอดคล้องไม่ใช่กลไกสร้าง CTC และไม่ได้รับประกันความเป็นเอกลักษณ์ในทุกปัญหา |

## 2. รูหนอนที่ผ่านได้ (Traversable Wormholes)

### Morris–Thorne metric และเงื่อนไขผ่านคอ

สำหรับรูหนอนสถิตทรงกลม

$$
ds^2=-e^{2\Phi(r)}dt^2+\frac{dr^2}{1-b(r)/r}+r^2d\Omega_2^2,\qquad
b(r_0)=r_0,\quad b'(r_0)<1.
$$

$\Phi$ คือ redshift function ที่ต้องไม่ทำให้เกิด horizon; $b$ คือ shape function และ $r_0$ คือรัศมีคอ ในพิกัดสองฝั่งใช้ระยะ proper $\ell=\pm\int_{r_0}^r dr'/\sqrt{1-b(r')/r'}$. สำหรับคอเรียบและ $\Phi$ ที่มีพฤติกรรมสม่ำเสมอ สมการ Einstein ในกรอบตั้งฉากให้

$$
T_{\hat\mu\hat\nu}k^{\hat\mu}k^{\hat\nu}\big|_{r_0}
=\rho(r_0)+p_r(r_0)=\frac{b'(r_0)-1}{8\pi r_0^2}<0,
\qquad k^{\hat\mu}=(1,1,0,0).
$$

นี่คือการละเมิด **NEC แนวรัศมี**; ไม่จำเป็นว่า $\rho<0$ สำหรับผู้สังเกตนิ่ง ณ คอ เพราะอาจมาจาก $p_r$ ติดลบมาก (แรงตึงแนวรัศมี) ความผ่านได้ทาง causal ไม่รับประกันว่าแรงไทดัลเหมาะกับมนุษย์หรือตัวแบบคงอยู่เมื่อถูกรบกวน [Morris & Thorne](https://doi.org/10.1119/1.15620), [Hochberg & Visser](https://arxiv.org/abs/gr-qc/9802048).

### เมื่อใดรูหนอนกลายเป็น time machine?

สมมติให้สองปากอยู่ในภายนอกเดียวกัน หลังสร้างความต่างของนาฬิกาปาก (เช่น ให้ปากหนึ่งเดินทางแบบ twin paradox) และยังคงการจับคู่เหตุการณ์ผ่านคอไว้ ให้ $\Delta T>0$ เป็น offset ของการจับคู่นาฬิกาสองปากในทิศย้อนเวลา **ก่อน** หักเวลาเดินทางผ่านคอ เมื่อข้ามจะได้ความต่างเวลาภายนอกประมาณ $t_{\rm throat}-\Delta T$; หลังกลับทางภายนอก ผลต่างรวมประมาณ $t_{\rm throat}+t_{\rm exterior}-\Delta T$ ดังนั้น ถ้า $\Delta T>t_{\rm throat}+t_{\rm exterior}$ สำหรับการเดินทาง timelike ที่ทำได้จริง ผู้เดินทางกลับมาก่อนออกและรอจนบรรจบเหตุการณ์เริ่มต้นได้ โดยเมื่อภายนอกเกือบแบนและปากอยู่นิ่งห่าง $L$ เวลาต่ำสุดสำหรับสัญญาณภายนอกคือ $L/c$. การเปรียบเทียบนี้ต้องอาศัยโครงสร้างภายนอกและสมมติฐานการคงรูหนอนไว้ ไม่ใช่กฎของรูหนอนทุกแบบ [Morris, Thorne & Yurtsever](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.61.1446).

### งานสำคัญและความหมายของ “ไม่ใช้ exotic matter”

| งานต้นฉบับ | กรอบคณิตศาสตร์ ผล และข้อจำกัด |
|---|---|
| **Michael S. Morris & Kip S. Thorne (1988)**, [Wormholes in spacetime and their use for interstellar travel: A tool for teaching general relativity](https://doi.org/10.1119/1.15620), *Am. J. Phys.* **56**, 395–412 | กำหนด $\Phi,b$ และ flare-out; ใน GR สถิตทรงกลม คอแบบนี้ละเมิด radial NEC |
| **Morris, Thorne & Ulvi Yurtsever (1988)**, [Wormholes, Time Machines, and the Weak Energy Condition](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.61.1446), *Phys. Rev. Lett.* **61**, 1446 | ใช้ความเหลื่อมเวลาของสองปากเพื่อสร้าง CTC แบบมีเงื่อนไข; เป็นคนละบทความกับงานเมตริก |
| **John L. Friedman, Kristin Schleich & Donald M. Witt (1993)**, [Topological Censorship](https://arxiv.org/abs/gr-qc/9305017), *Phys. Rev. Lett.* **71**, 1486; erratum 1995 | ภายใต้ global hyperbolicity, asymptotic flatness และ ANEC ตาม Theorem 1 เส้น causal จาก $\mathscr I^-$ ถึง $\mathscr I^+$ homotopic กับเส้นทางที่ไม่ตรวจพบโทโพโลยีไม่สามัญ; ไม่ใช่คำตัดสินรูหนอนทุกขอบเขตหรือทุกทฤษฎี |
| **L. H. Ford & Thomas A. Roman (1996)**, [Quantum Field Theory Constrains Traversable Wormhole Geometries](https://arxiv.org/abs/gr-qc/9510071), *Phys. Rev. D* **53**, 5496–5507 | Quantum inequality จำกัดขนาดและระยะเวลาของความหนาแน่นพลังงานลบสำหรับสนามสเกลาร์อิสระไร้มวล 4 มิติ; เมื่อใช้การประมาณบริเวณแบนเฉพาะที่ รูหนอนสถิตมีแนวโน้มต้องเล็กมากหรือให้ชั้นพลังงานลบบางมาก |
| **David Hochberg & Matt Visser (1998)**, [The null energy condition in dynamic wormholes](https://arxiv.org/abs/gr-qc/9802048), *Phys. Rev. Lett.* **81**, 746–749 | กำหนดคอด้วย null expansion $\theta=0$ และเงื่อนไข flare-out ของแต่ละทิศ; ใช้ Raychaudhuri หาการละเมิด NEC ที่หรือใกล้คอภายใต้คำนิยามของงานโดยไม่ต้องสมมติ asymptotic flatness |
| **Francisco S. N. Lobo & Miguel A. Oliveira (2009)**, [Wormhole geometries in f(R) modified theories of gravity](https://arxiv.org/abs/0909.5539), *Phys. Rev. D* **80**, 104012 | เปลี่ยนแอกชัน Einstein–Hilbert เป็น $f(R)$; เลือก $T^{\rm matter}$ ให้เข้าเงื่อนไขได้ แต่เทอมอนุพันธ์ความโค้งใน $T^{\rm eff}$ ให้การละเมิด NEC ที่จำเป็นต่อเรขาคณิต ไม่ใช่ตัวอย่างใน GR มาตรฐาน |
| **Ping Gao, Daniel Louis Jafferis & Aron C. Wall (2017; arXiv 2016)**, [Traversable Wormholes via a Double Trace Deformation](https://arxiv.org/abs/1608.05687), *JHEP* **12**, 151 | เริ่มจาก eternal BTZ ใน AdS แล้ว coupling สองขอบเขตด้วย $\delta S=\int h(t,x)\mathcal O_R(t,x)\mathcal O_L(-t,x)\,dt\,d^{d-1}x$; one-loop stress ให้ $\int dU\,\langle T_{UU}\rangle<0$ และแรงป้อนกลับเปิดคอ ในกรอบนี้ไม่ละเมิด causality |
| **Juan Maldacena, Alexey Milekhin & Fedor Popov (2023; arXiv 2018)**, [Traversable wormholes in four dimensions](https://arxiv.org/abs/1807.04726), [*Class. Quantum Grav.* **40**, 155016](https://doi.org/10.1088/1361-6382/acde30) | Einstein–Maxwell + เฟอร์มิออนมีประจุไร้มวล ให้พลังงานแบบ Casimir ติดลบจากโหมดเฟอร์มิออนในสนามแม่เหล็ก; ปากใกล้ extremality และเป็น long wormhole ที่ไม่ก่อการละเมิด causality ในภายนอก ไม่ต้องสมมติสสาร phantom คลาสสิก แต่ยังใช้พลังงาน null เชิงควอนตัมที่ติดลบ |
| **Jose Luis Blázquez-Salcedo, Christian Knoll & Eugen Radu (2021)**, [Traversable Wormholes in Einstein-Dirac-Maxwell Theory](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.126.101102), *Phys. Rev. Lett.* **126**, 101102 | เสนอคำตอบสถิตจาก Einstein–Dirac–Maxwell (EDM) มีสปินเนอร์สองตัวใน singlet ไม่ใช้สนาม phantom; ข้ออ้างเดิมต้องอ่านคู่กับงานตรวจเงื่อนไขการต่อที่คอ |
| **Daine L. Danielson, Gautam Satishchandran, Robert M. Wald & Robert J. Weinbaum (2021)**, [Blázquez-Salcedo-Knoll-Radu Wormholes Are Not Solutions to the Einstein-Dirac-Maxwell Equations](https://arxiv.org/abs/2108.13361), *Phys. Rev. D* **104**, 124055 | พิสูจน์ว่าคำตอบประกบแบบ BSKR ไม่เป็นคำตอบ EDM เดิมที่คอ: เงื่อนไข Maxwell และ Dirac matching ไม่ผ่านและต้องมีแหล่งเพิ่ม ผลไม่ตัดแบบอสมมาตรที่เรียบทุกแบบ |
| **R. A. Konoplya & A. Zhidenko (2022; arXiv 2021)**, [Traversable Wormholes in General Relativity](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.128.091104), *Phys. Rev. Lett.* **128**, 091104 | ตัวอย่าง EDM อสมมาตร ทำให้เมตริกและสนามเรียบโดยไม่ต้องต่อด้วยกระจกที่คอ; ไม่ได้ทำให้ NEC ของคำตอบเป็นบวกหรือรับประกันเสถียรภาพ |
| **Ben Kain (2023)**, [Are Einstein-Dirac-Maxwell wormholes traversable?](https://arxiv.org/abs/2305.11217), *Phys. Rev. D* **108**, 044019 | วิวัฒน์ข้อมูลสถิต EDM เชิงตัวเลข: ในทุกกรณีที่จำลอง เกิดหลุมดำและเส้น null ที่ผ่านคอถูกกัก ไม่ถึงผู้สังเกตไกลอีกด้าน ข้อสรุปเชิงตัวเลขไม่ใช่ทฤษฎีบทสำหรับทุกระบบ EDM |
| **Robert J. Weinbaum (2026)**, [Obstructions to traversable wormholes in Einstein-Dirac theory](https://journals.aps.org/prd/abstract/10.1103/g89c-gqyf), *Phys. Rev. D* **114**, 084004 | ตรวจการตีความเฟอร์มิออนเป็น single-particle modes ที่มีความถี่บวกและไม่ให้อนุภาคมี electromagnetic self-interaction แบบคลาสสิก พบตัวอย่างคอที่ไปได้เพียงหนึ่งฝั่งแต่ต่อไปยังปลาย asymptotically flat แห่งที่สองไม่ได้ในกรอบที่ศึกษา ไม่ใช่ no-go สำหรับรูหนอนทุกทฤษฎี |
| **Juan Maldacena & Alexey Milekhin (2021; arXiv 2020)**, [Humanly traversable wormholes](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.103.066007), *Phys. Rev. D* **103**, 066007 | วิเคราะห์ขนาดและความผ่านได้สำหรับมนุษย์ในโมเดล Randall–Sundrum นอก Standard Model; เป็นคำตอบตามสมมติฐานของทฤษฎี ไม่ใช่การสังเกตรูหนอนจริง |
| **Daniel Jafferis และคณะ (2022)**, [Traversable wormhole dynamics on a quantum processor](https://www.nature.com/articles/s41586-022-05424-3), *Nature* **612**, 51–55 | ทำโปรโตคอล teleportation ด้วยวงจรเก้าคิวบิตของ sparsified SYK เพื่อทดสอบพลวัตที่มีคำอธิบายแบบ holographic; ไม่ได้สร้างรูหนอนในปริภูมิ-เวลาของห้องทดลอง การตีความเชิง holography ของแบบจำลองขนาดเล็กถูกทดสอบเพิ่มเติมใน [Kobrin, Schuster & Yao](https://arxiv.org/abs/2302.07897) และ [คำตอบของผู้ทำการทดลอง](https://arxiv.org/abs/2303.15423) |
| **Ben Freivogel, Alessandro Fumagalli & Marija Tomašević (2026, preprint)**, [How traversable is a traversable wormhole?](https://arxiv.org/abs/2606.12528v2) | คำนวณ low-frequency scattering ในเรขาคณิต MMP การส่งผ่านของ scalar probe ถูกกดในช่วงเวลาประมาณ light-crossing time; ผลขึ้นกับชนิดตัวตรวจและช่วงเวลาที่สังเกต จึงต้องแยกการมีเส้นทางเชิงสาเหตุออกจากประสิทธิภาพการส่งสัญญาณ |
| **Haris Mehulić & Tomislav Prokopec (2026)**, [Quantum backreaction and stability of topological wormholes](https://journals.aps.org/prd/abstract/10.1103/rqr3-6w4j), *Phys. Rev. D* **114**, 105012 | ใช้ปริภูมิ $M_2\times S^2$ ที่มี anisotropic fluid รองรับ และคำนวณ one-loop backreaction จาก scalar มีมวลถึงอันดับเชิงเส้นใน $\hbar$; ผลต่อเสถียรภาพขึ้นกับ finite counterterms การผ่านได้ที่คงอยู่ในอันดับนี้ยังไม่ใช่ผลการแก้สมการแบบ self-consistent |

สรุปการอ่านคำว่า **“ไม่ใช้ exotic matter”**: (1) ไม่ใส่สนาม phantom แต่อาจยังมี $T_{\mu\nu}k^\mu k^\nu<0$ เช่น EDM; (2) ใช้สนามควอนตัมที่รู้จักแต่มี $\langle T_{\mu\nu}k^\mu k^\nu\rangle$ ติดลบ เช่น Casimir; (3) สสารจริงอาจผ่าน NEC แต่ภาคเรขาคณิตดัดแปลงทำให้ effective NEC ล้มเหลว เช่น $f(R)$. ทั้งสามอย่างต่างจากการได้คอ Morris–Thorne ใน GR มาตรฐานที่ **total** stress tensor ผ่าน NEC ทุกทิศ [Hochberg & Visser](https://arxiv.org/abs/gr-qc/9802048), [Lobo & Oliveira](https://arxiv.org/abs/0909.5539), [Kain](https://arxiv.org/abs/2305.11217).

## 3. Warp drives และการลดพลังงานติดลบ

### Alcubierre metric และ ADM

$$
ds^2=-dt^2+[dx-v_s(t) f(r_s)dt]^2+dy^2+dz^2,\qquad
r_s=\sqrt{(x-x_s(t))^2+y^2+z^2},\qquad v_s=\frac{dx_s}{dt}.
$$

$f\simeq1$ ในฟองและ $f\simeq0$ ภายนอก; ตัวเลือกดั้งเดิมคือ $f(r)=[\tanh(\sigma(r+R))-\tanh(\sigma(r-R))]/[2\tanh(\sigma R)]$ โดย $R$ คือรัศมีฟองและ $\sigma$ ควบคุมความชันของผนัง สำหรับผู้สังเกต Eulerian ที่ตั้งฉากกับ spatial slice,

$$
\rho_E=T_{\mu\nu}n^\mu n^\nu
=-\frac{v_s^2}{32\pi}\left[(\partial_y f)^2+(\partial_z f)^2\right].
$$

ค่าติดลบที่ผนังบางตำแหน่งแสดงว่า WEC ล้มเหลว; งานหลังวิเคราะห์ NEC โดยตรงด้วย เส้นโลกที่ศูนย์กลางยังมี $ds^2=-dt^2$ แม้ $v_s>1$ ในพิกัดภายนอก ไม่ใช่การแซงแสงในกรอบเฉื่อยเฉพาะที่ และ $g^{tt}=-1$ ทำให้ $t$ เป็น temporal function; **ฟอง Alcubierre เดี่ยวบนโดเมนนี้ไม่มี CTC** หากจะทำลูปต้องเปลี่ยนการประกอบปริภูมิ-เวลา เช่น แบบ Everett [Alcubierre](https://arxiv.org/html/gr-qc/0009013), [Santiago, Schuster & Visser](https://arxiv.org/html/2105.03079), [Everett](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.53.7365).

กรอบ ADM ทั่วไปคือ $ds^2=-\alpha^2dt^2+\gamma_{ij}(dx^i+\beta^i dt)(dx^j+\beta^j dt)$. สมการ constraint ให้ $16\pi\rho_E={}^{(3)}R+K^2-K_{ij}K^{ij}$ เมื่อ $K$ คือ trace ของ extrinsic curvature และ scalar curvature ของ slice เขียนเป็น $R^{(3)}$ การเปลี่ยน lapse $\alpha$, shift $\beta^i$ หรือ spatial metric $\gamma_{ij}$ ไม่เท่ากันทางฟิสิกส์; ตัวอย่างที่ใช้ $\gamma_{ij}=\delta_{ij}$ ต่างจากตัวอย่างที่มี matter shell และความโค้งของ slice การพบ $\rho_E\ge0$ อย่างเดียวไม่รับรอง NEC หรือ WEC [Santiago, Schuster & Visser](https://arxiv.org/html/2105.03079), [Fuchs et al.](https://arxiv.org/html/2405.02709).

| งานต้นฉบับ | กรอบคณิตศาสตร์ ผล และข้อจำกัด |
|---|---|
| **Miguel Alcubierre (1994; ลง arXiv ปี 2000)**, [The warp drive: hyper-fast travel within general relativity](https://arxiv.org/abs/gr-qc/0009013), *Class. Quantum Grav.* **11**, L73–L77 | ใช้ unit lapse + flat slices + shift $\beta^x=-v_s f$; ต้องใช้ stress tensor ที่ละเมิด WEC |
| **Allen E. Everett (1996)**, [Warp drive and causality](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.53.7365), *Phys. Rev. D* **53**, 7365 | ใช้การแก้ปริภูมิแบบ Alcubierre เพื่อให้เกิด causal loop; ไม่ใช่ผลของฟองเดี่ยว และไม่ได้แก้ปัญหาแหล่งพลังงานติดลบ |
| **Michael J. Pfenning & L. H. Ford (1997)**, [The unphysical nature of “Warp Drive”](https://arxiv.org/abs/gr-qc/9702026), *Class. Quantum Grav.* **14**, 1743–1751 | ใช้ quantum inequality บนสเกลเล็กเทียบความโค้ง; สำหรับโปรไฟล์ที่วิเคราะห์ได้ข้อจำกัดผนังบางมากและพลังงานลบรวมสูงมาก ไม่ใช่ขีดจำกัดสากลของ warp ทุกแบบ |
| **Ken D. Olum (1998)**, [Superluminal Travel Requires Negative Energies](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.81.3567), *Phys. Rev. Lett.* **81**, 3567 | นิยามเส้นทางแบบถึงผิวเป้าหมายก่อนเส้นทางใกล้เคียง โดยไม่นับความเร็วเชิงพิกัดล้วน ๆ; เมื่อใช้ generic condition ผลต้องละเมิด WEC ตามนิยามที่กำหนด |
| **Chris Van Den Broeck (1999)**, [A “warp drive” with more reasonable total energy requirements](https://arxiv.org/abs/gr-qc/9905084), *Class. Quantum Grav.* **16**, 3973–3979 | เพิ่ม spatial conformal factor $B^2$ ให้ข้างในกว้างแต่บริเวณฟองภายนอกมีขนาดจิ๋ว; ตัวอย่างรายงานพลังงานลบระดับมวลเทียบเท่าดวงอาทิตย์หลายดวงพร้อมพลังงานบวกใกล้เคียงกัน จึงเป็นการลด ไม่ใช่กำจัดพลังงานลบ |
| **José Natário (2002; arXiv 2001)**, [Warp Drive With Zero Expansion](https://arxiv.org/abs/gr-qc/0110086), *Class. Quantum Grav.* **19**, 1157–1166 | เลือก shift ที่มี divergence เป็นศูนย์; $\theta=0$ ไม่ได้บังคับให้ $K_{ij}=0$ จึงไม่ลบข้อจำกัดด้านพลังงาน และแสดงว่า expansion/contraction ไม่จำเป็นต่อ warp geometry |
| **Stefano Finazzi, Stefano Liberati & Carlos Barceló (2009)**, [Semiclassical instability of dynamical warp drives](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.79.124017), *Phys. Rev. D* **79**, 124017 | ในการวิเคราะห์สนามควอนตัมลดรูป $1+1$ ของฟอง superluminal แบบไดนามิก พบฟลักซ์แบบ Hawking และ stress-energy โตใกล้ white horizon; เป็นข้อจำกัดเสถียรภาพภายใต้แบบจำลอง |
| **Alexey Bobrick & Gianni Martire (2021)**, [Introducing Physical Warp Drives](https://arxiv.org/abs/2102.06824), *Class. Quantum Grav.* **38**, 105009 | จัดกลุ่มด้วย ADM และ shell; ตัวอย่างพลังงานบวกที่ชัดเป็น subluminal; การปรับโปรไฟล์ Alcubierre ลดพลังงานลบประมาณสองอันดับขนาดในตัวอย่าง ไม่ได้พิสูจน์ NEC สำหรับ FTL และ shell ยังต้องมีแรงขับ |
| **Erik W. Lentz (2021; arXiv 2020)**, [Breaking the Warp Barrier: Hyper-Fast Solitons in Einstein-Maxwell-Plasma Theory](https://arxiv.org/abs/2006.07125), *Class. Quantum Grav.* **38**, 075015 | ใช้ shift จากศักย์ $\phi$ ที่มี $\partial_x^2\phi+\partial_y^2\phi-(2/v_h^2)\partial_z^2\phi=s$; รายงานความหนาแน่นบวกจากกรอบ Eulerian และเสนอพลาสมา แต่ไม่ใช่หลักฐานว่าผ่าน NEC ทุกทิศ |
| **Jessica Santiago, Sebastian Schuster & Matt Visser (2022; arXiv 2021)**, [Generic warp drives violate the null energy condition](https://arxiv.org/abs/2105.03079), *Phys. Rev. D* **105**, 064038 | ตรวจ $T_{\mu\nu}k^\mu k^\nu$ โดยตรงแทนการดู $\rho_E$; งานให้ข้อห้ามสำหรับ generic Natário/flat-slice unit-lapse ภายใต้ความเรียบ เงื่อนไข falloff และสมมติฐานที่ระบุ ไม่เหมารวมทุก ADM metric |
| **Jared Fuchs, Christopher Helmerich, Alexey Bobrick, Luke Sellers, Brandon Melcher & Gianni Martire (2024)**, [Constant Velocity Physical Warp Drive Solution](https://arxiv.org/abs/2405.02709), *Class. Quantum Grav.* **41**, 095013 | แบบจำลองเชิงตัวเลข subluminal ความเร็วคงที่ ใช้ positive ADM mass, matter shell, curved spatial metric และ lapse ที่ไม่คงที่; รายงานว่าผ่าน NEC/WEC/SEC/DEC ในตัวอย่าง ไม่ได้แสดงการเร่งจากหยุดนิ่ง การเคลื่อนที่ FTL หรือ CTC |
| **Greg Huey (2024)**, [Membrane models as a means of propulsion in general relativity: super-luminal warp-drive that satisfies the weak energy condition](https://arxiv.org/abs/2311.07193), *Class. Quantum Grav.* **41**, 135007 | ใช้ Israel junction conditions ประกบ bulk ต่างชนิดด้วยเมมเบรนบาง รายงานว่า WEC ผ่านรวมถึงแบบ superluminal แต่เมมเบรนไม่ compact และ stress tensor ที่ชั้นมีลักษณะ distributional จึงอยู่นอกสมมติฐานบับเบิลเรียบ ขอบเขตจำกัด; งานไม่รวมเสถียรภาพหรือผลควอนตัม |
| **Barak Shoshany & Ben Snodgrass (2024; arXiv 2023)**, [Warp drives and closed timelike curves](https://arxiv.org/abs/2309.10072), [*Class. Quantum Grav.*](https://doi.org/10.1088/1361-6382/ad74d1) | ใช้ lapse ที่ไม่จำเป็นต้องเท่ากับ 1 ในการเปลี่ยนกรอบ และเชื่อม warp ที่มี compact support สองชุดให้เกิด closed timelike geodesic; วิเคราะห์การละเมิด WEC ในเรขาคณิตที่ใช้ ไม่ใช่กระบวนการสร้างจริง |
| **Bill Celmaster & Steve Rubin (2025, preprint)**, [Violations of the Weak Energy Condition for Lentz Warp Drives](https://arxiv.org/abs/2511.18251) | คำนวณ stress tensor ของตัวอย่าง Lentz และของแบบแก้ที่ศึกษา พบ $\rho_E<0$ บางบริเวณแม้ในกรอบ Eulerian จึงท้าทายข้ออ้างความหนาแน่นพลังงานไม่ติดลบเดิมโดยตรง |
| **An T. Le (2026)**, [Observer-robust energy condition verification for warp drive spacetimes](https://arxiv.org/abs/2602.18023v6), [*Class. Quantum Grav.*](https://doi.org/10.1088/1361-6382/aeb25a) | ใช้ S-lemma เขียนการทดสอบ NEC/WEC/SEC ที่ต้องครบทิศเชิงสาเหตุเป็นเงื่อนไขเมทริกซ์ $4\times4$ และใช้ interval bounds ยืนยันการละเมิด NEC ที่ผนังบับเบิลในสี่เรขาคณิตที่พารามิเตอร์อ้างอิง เป็นผลสำหรับแบบที่ทดสอบ ไม่ใช่ทฤษฎีบทสำหรับ warp ทุกชนิด |

ตัวอย่างร่วมของข้อจำกัด **ขนาด–ระยะเวลา**: สำหรับสเกลาร์อิสระไร้มวลแบบ minimal coupling บน Minkowski 4 มิติและผู้สังเกตเฉื่อย Ford–Roman ใช้การเฉลี่ย Lorentzian

$$
\frac{\tau_0}{\pi}\int_{-\infty}^{\infty}
\frac{\langle T_{\mu\nu}u^\mu u^\nu\rangle_{\rm ren}}{\tau^2+\tau_0^2}\,d\tau
\ge-\frac{3}{32\pi^2\tau_0^4}.
$$

อสมการนี้ไม่ใช่ NEC และไม่ใช่สูตรสำหรับสนาม/สถานะ/ขอบเขตทุกชนิด การเอาไปใช้กับเรขาคณิตโค้งในงานคลาสสิกต้องอธิบายเหตุผลที่ช่วง sampling สั้นกว่า local curvature/background scales [Ford & Roman](https://arxiv.org/abs/gr-qc/9510071), [Pfenning & Ford](https://arxiv.org/abs/gr-qc/9702026).

## 4. Quantum Time Travel: D-CTCs และ P-CTCs

### Deutsch CTC (D-CTC): สมการจุดตรึง

ให้ $A$ เป็นระบบตามลำดับเวลา (chronology-respecting), $B$ เป็นระบบในวงวน, อินพุต $\rho_A$ และ $\sigma_B$ ไม่พัวพันกันก่อนปฏิสัมพันธ์ในสูตรมาตรฐาน และ $U$ เป็น unitary บน $A\otimes B$:

$$
\sigma_B=\operatorname{Tr}_A[U(\rho_A\otimes\sigma_B)U^\dagger],\qquad
\rho'_A=\operatorname{Tr}_B[U(\rho_A\otimes\sigma_B)U^\dagger].
$$

สำหรับ $\rho_A$ คงที่ แมปทางขวาของสมการแรกเป็น CPTP และในมิติจำกัดมี fixed point อย่างน้อยหนึ่งจุดจากความกะทัดรัดและความนูนของเซต density matrices; อาจมีหลายจุดและกฎ maximum entropy ของ Deutsch เป็นกฎเลือกเพิ่ม เงื่อนไขนี้บังคับความสอดคล้องของ **density matrix บนวงวน** ไม่ใช่สมการ Einstein; $\rho'_A$ โดยทั่วไปขึ้นกับ $\rho_A$ แบบไม่เชิงเส้น [Deutsch](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.44.3197), [Lloyd et al. ฉบับ PRD](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.84.025007).

### Postselected teleportation (P-CTC): ฉายและ normalize

เอา $B$ ไปพัวพันสูงสุดกับ ancillary system $B'$ ในสถานะ $\lvert\Phi_d\rangle=d^{-1/2}\sum_{j=0}^{d-1}\lvert j\rangle_B\lvert j\rangle_{B'}$ และคัดเฉพาะผล Bell projection กลับเข้า $\lvert\Phi_d\rangle$ หลัง $U$:

$$
C=\frac1d\operatorname{Tr}_B U,\qquad
p_{\rm succ}=\operatorname{Tr}(C\rho_A C^\dagger),\qquad
\rho'_A=\frac{C\rho_A C^\dagger}{\operatorname{Tr}(C\rho_A C^\dagger)}\quad(p_{\rm succ}>0).
$$

ตัวประกอบ $1/d$ มาจาก Bell state ที่ normalize แล้วและหายไปจากผลลัพธ์ conditioned; ถ้า $p_{\rm succ}=0$ ไม่มีเคสให้ normalize ในการทดลองปกติต้องคัดจากผลที่วัดได้ จึงบังคับให้สำเร็จทุกครั้งตามต้องการไม่ได้ และการรู้ว่ารอบใดสำเร็จต้องอาศัยผลวัดตามลำดับเวลาปกติ D-CTC กับ P-CTC จึงต่างกันทั้งสมมติฐานและคำทำนาย และทั้งคู่ไม่รับประกันว่ากฎใหม่นี้เกิดขึ้นจริงในธรรมชาติ [Lloyd et al. PRD](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.84.025007), [Lloyd et al. PRL](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.106.040403).

| งานต้นฉบับ | กรอบคณิตศาสตร์ ผล และข้อจำกัด |
|---|---|
| **David Deutsch (1991)**, [Quantum mechanics near closed timelike lines](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.44.3197), *Phys. Rev. D* **44**, 3197 | แบบจำลอง fixed point ของ reduced state; อยู่บนสมมติฐานว่ามีระบบตามวงวนหรือต้องใช้กฎสมมูล ไม่ต้องอาศัย NEC เพื่อคำนวณวงจร |
| **Scott Aaronson & John Watrous (2009; arXiv 2008)**, [Closed Timelike Curves Make Quantum and Classical Computing Equivalent](https://arxiv.org/abs/0808.2669), *Proc. R. Soc. A* **465**, 631–647 | causal consistency แบบ Deutsch ในแบบจำลองวงจรทรัพยากรพหุนามให้ความสามารถระดับ PSPACE ทั้ง classical และ quantum; ไม่ใช่อัลกอริทึม PSPACE ที่มี CTC จริง |
| **Charles H. Bennett, Debbie Leung, Graeme Smith & John A. Smolin (2009)**, [Can closed timelike curves or nonlinear quantum mechanics improve quantum state discrimination or help solve hard problems?](https://arxiv.org/abs/0908.3023), *Phys. Rev. Lett.* **103**, 170502 | ระวังการหา fixed point แยกส่วนแล้วเอาผลมาเฉลี่ยใน nonlinear map; สำหรับ labeled mixture ที่กำหนด งานแสดงว่าการแยกสถานะไม่ได้ประโยชน์แบบที่อ้าง |
| **Seth Lloyd, Lorenzo Maccone, Raul Garcia-Patron, Vittorio Giovannetti & Yutaka Shikano (2011)**, [Quantum mechanics of time travel through post-selected teleportation](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.84.025007), *Phys. Rev. D* **84**, 025007 | สร้างแมป P-CTC, เปรียบเทียบ D-CTC และเชื่อมกับกรอบ path integral ตามที่งานระบุ ไม่ได้สร้างเรขาคณิต CTC |
| **Seth Lloyd, Lorenzo Maccone, Raul Garcia-Patron, Vittorio Giovannetti, Yutaka Shikano, Stefano Pirandola, Lee A. Rozema, Ardavan Darabi, Yasaman Soudagar, Lynden K. Shalm & Aephraim M. Steinberg (2011)**, [Closed Timelike Curves via Postselection: Theory and Experimental Test of Consistency](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.106.040403), *Phys. Rev. Lett.* **106**, 040403 | การทดลองโฟตอนจำลองผลที่ถูก postselect ในตัวอย่าง grandfather paradox; หลักฐานสำหรับวงจรจำลอง ไม่ใช่สำหรับการส่งสัญญาณกลับอดีต |
| **Lachlan G. Bishop, Fabio Costa & Timothy C. Ralph (2021)**, [Time-traveling billiard-ball clocks: A quantum model](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.103.042223), *Phys. Rev. A* **103**, 042223 | ที่ค่าตัวแบบพิจารณา D-CTC ให้ mixed state แทนความเป็นไปได้หลายเส้นทาง ส่วน P-CTC ให้ superposition ของเส้นทาง; เป็นข้อแตกต่างเชิงแบบจำลองที่ตรวจเทียบได้ |
| **David R. M. Arvidsson-Shukur, Aidan G. McConnell & Nicole Yunger Halpern (2023)**, [Nonclassical Advantage in Metrology Established via Quantum Simulations of Hypothetical Closed Timelike Curves](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.131.150202), *Phys. Rev. Lett.* **131**, 150202 | ใช้ P-CTC เชิงจำลองและ quantum Fisher information ในปัญหา metrology; ประโยชน์ตามแบบจำลองและบัญชีต้นทุนที่กำหนดไม่ใช่การย้อนเวลาของนาฬิกาหรือสัญญาณจริง |
| **Kaiyuan Ji, Seth Lloyd & Mark M. Wilde (2026)**, [Retrocausal Capacity of a Quantum Channel: Communicating through Noisy Closed Timelike Curves](https://journals.aps.org/prl/abstract/10.1103/znyd-npk5), *Phys. Rev. Lett.* **136**, 230801 | ให้ขีดความสามารถ one-shot และ asymptotic ผ่าน noisy postselected CTC ด้วยปริมาณ max-information และ Doeblin information; ผลอยู่ภายใต้ทรัพยากร retrocausal ที่แบบจำลองกำหนด ไม่ใช่การสาธิตส่งข้อความย้อนหลัง |

## 5. Chronology Protection Conjecture

### ขอบฟ้า การโฟกัส และ backreaction

สำหรับผิวข้อมูลเริ่มต้น $S$ ให้ $D^+(S)$ เป็น future domain of dependence และ $H^+(S)$ เป็น future Cauchy horizon ที่กั้นขอบเขตการทำนายจากข้อมูลบน $S$; **compactly generated** หมายถึงตามเส้นกำเนิด null ของขอบฟ้าทุกเส้นย้อนอดีตแล้ว ในที่สุดเส้นจะเข้าและคงอยู่ในเซต compact เดียวกัน ไม่ได้แปลเพียงว่าขอบฟ้าหรือเครื่องมีขนาดจำกัด

Raychaudhuri equation สำหรับ congruence ของ null geodesics แบบ affine ใน 4 มิติ ซึ่งตั้งฉากกับผิว null จึงมี twist เป็นศูนย์:

$$
\frac{d\theta}{d\lambda}=-\frac12\theta^2-\sigma_{\mu\nu}\sigma^{\mu\nu}-R_{\mu\nu}k^\mu k^\nu.
$$

ใน GR เทอมสุดท้ายเชื่อมกับ NEC ถ้าเงื่อนไขพลังงานเข้าเกณฑ์ การโฟกัสและเรขาคณิตของตัวกำเนิดจำกัดการเกิดขอบฟ้าแบบที่ Hawking พิจารณา สำหรับผิวเริ่มต้น noncompact และสมมติฐาน compact generation ผลคลาสสิกของเขาต้องการการละเมิดเงื่อนไขที่บทความเรียก averaged weak energy condition บนขอบฟ้า (ใช้การหดกับทิศ null ในข้อโต้แย้ง) ไม่ใช่ no-go สำหรับ Gödel, Kerr extension หรือ horizon ที่ไม่เข้าเกณฑ์ทั้งหมด [Hawking ฉบับเต็ม](https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevD.46.603/fulltext).

ข้อเสนอแบบกึ่งคลาสสิกมีโครงสร้าง $G_{\mu\nu}+\Lambda g_{\mu\nu}=8\pi\big[T_{\mu\nu}^{\rm classical}+\langle T_{\mu\nu}\rangle_{\rm ren}\big]$ (เขียนแบบย่อโดยละพจน์ geometric counterterms ที่อาจต้องเพิ่ม) เมื่อเส้นเกือบปิด สัญญาณและความผันผวนของสนามอาจกลับผ่านบริเวณเดิมโดยมี cumulative blueshift; ค่าความเค้นอาจสูงขึ้นมากจนการตรึงเมตริกเดิมไม่สอดคล้อง Hawking จึงเสนอว่า backreaction จะกีดกัน CTC แต่การคำนวณบนเมตริกพื้นหลังหรือการที่ $\langle T_{\mu\nu}\rangle_{\rm ren}$ นิยามไม่ได้ไม่ใช่การแก้สมการวิวัฒน์เต็มหรือข้อพิสูจน์ว่าเรขาคณิตต้องถูกทำลาย [Hawking](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.46.603), [Kay, Radzikowski & Wald](https://arxiv.org/abs/gr-qc/9603012).

### ตัวอย่าง Misner space และเงื่อนไข Hadamard

เริ่มจาก $ds^2=-2\,dU\,dV$ แล้วระบุจุดด้วย Lorentz boost แบบไม่ต่อเนื่อง $(U,V)\sim(e^bU,e^{-b}V)$, $b>0$. เวกเตอร์กำเนิด boost คือ $\xi=U\partial_U-V\partial_V$ และ $g(\xi,\xi)=2UV$: ในโดเมน quotient ที่เหมาะสม orbit ปิดเป็น timelike เมื่อ $UV<0$ และเป็น null ที่ $UV=0$ (ไม่นับจุดคงที่ของ boost) เรขาคณิตนี้แยกให้เห็นว่าความผิดปกติมาจากการระบุจุดเชิงโกลบอลแม้ curvature เฉพาะที่เป็นศูนย์ [Li & Gott](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.80.2980), [Cramer & Kay](https://arxiv.org/abs/gr-qc/9708028).

การทำ point splitting สำหรับสนามอิสระมีรูปเชิงสัญลักษณ์ $\langle T_{\mu\nu}(x)\rangle_{\rm ren}=\lim_{x'\to x}D_{\mu\nu}[W_2(x,x')-H_{\rm loc}(x,x')]+$ พจน์ local geometry; $W_2$ คือ two-point distribution และ $H_{\rm loc}$ คือ local Hadamard subtraction ทฤษฎีบท Kay–Radzikowski–Wald แสดงว่า Hadamard form ล้มเหลวที่ base points ที่ระบุของ compactly generated Cauchy horizon เมื่อขยายจาก initial globally hyperbolic region เป็น distributional bisolution ของ Klein–Gordon ดังนั้นค่า stress tensor อาจ singular หรือไม่มีนิยามที่จุดเหล่านั้น แม้บางแบบจำลองมีลิมิตของค่าคาดหมายตามเส้นทางเฉพาะที่ไม่โต [Kay, Radzikowski & Wald](https://arxiv.org/abs/gr-qc/9603012).

| งานต้นฉบับ | กรอบคณิตศาสตร์ ผล และข้อจำกัด |
|---|---|
| **Sung-Won Kim & Kip S. Thorne (1991)**, [Do vacuum fluctuations prevent the creation of closed timelike curves?](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.43.3929), *Phys. Rev. D* **43**, 3929 | คำนวณ vacuum polarization สำหรับ conformally coupled massless scalar ในตัวอย่างรูหนอน; stress tensor โตใกล้ขอบฟ้า แต่การประมาณขนาดของผลต่อเมตริกและตำแหน่งที่ semiclassical approximation ใช้ไม่ได้เป็นประเด็นสำคัญ |
| **Stephen W. Hawking (1992)**, [Chronology protection conjecture](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.46.603), *Phys. Rev. D* **46**, 603 | แยกข้อจำกัดคลาสสิกของ compactly generated horizon ออกจากข้อคาดการณ์ backreaction; งานไม่ได้พิสูจน์ข้อคาดการณ์ใน quantum gravity ทุกทฤษฎี |
| **Gunnar Klinkhammer (1992)**, [Vacuum polarization of scalar and spinor fields near closed null geodesics](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.46.3388), *Phys. Rev. D* **46**, 3388 | ในกรณี generic ที่ศึกษา stress-energy ของ conformal scalar/spinor ใกล้ closed null geodesic มีเทอมนำ $\propto(\delta\tau)^{-3}$ ตามเวลาส่วนตัวที่เหลือก่อนผ่านเส้นนั้น; ไม่อ้างว่าทุกสถานะและทุกขอบฟ้าลู่ออกแบบเดียวกัน |
| **Bernard S. Kay, Marek J. Radzikowski & Robert M. Wald (1997; arXiv 1996)**, [Quantum Field Theory on Spacetimes with a Compactly Generated Cauchy Horizon](https://arxiv.org/abs/gr-qc/9603012), *Commun. Math. Phys.* **183**, 533–556 | สองทฤษฎีบท: ขยาย algebra แบบ F-local ไม่ได้ที่ base points และ $W_2$ ไม่เป็น Hadamard ที่จุดเหล่านั้นสำหรับสนามสเกลาร์เชิงเส้น; พิสูจน์ข้อขัดข้องของ QFT บนพื้นหลัง ไม่ได้คำนวณเรขาคณิตหลัง backreaction |
| **Li-Xin Li & J. Richard Gott III (1998)**, [Self-Consistent Vacuum for Misner Space and the Chronology Protection Conjecture](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.80.2980), *Phys. Rev. Lett.* **80**, 2980 | adapted Rindler vacuum ที่เลือกให้ renormalized stress tensor เป็นศูนย์นอกขอบฟ้า แต่บทความวารสารระบุว่าที่ขอบฟ้ายังไม่มีนิยามทางการ จึงไม่หักล้าง KRW เพียงจากค่าที่อยู่นอกขอบฟ้า |
| **Claes R. Cramer & Bernard S. Kay (1998; arXiv 1997)**, [The thermal and two-particle stress-energy must be ill-defined on the 2-d Misner space chronology horizon](https://arxiv.org/abs/gr-qc/9708028), *Phys. Rev. D* **57**, 1052–1056 | ใช้ image sum ตรวจ two-point functions; แม้ค่าความเค้นของบางสถานะบน initial globally hyperbolic region เป็นศูนย์ แต่ความผิดปกติของสองจุดยังเกิดใกล้ขอบฟ้า |
| **Amos Ori (2005)**, [A Class of Time-Machine Solutions with a Compact Vacuum Core](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.95.021101), *Phys. Rev. Lett.* **95**, 021101; **Ori (2007)**, [Formation of closed timelike curves in a composite vacuum/dust asymptotically flat spacetime](https://arxiv.org/abs/gr-qc/0701024), *Phys. Rev. D* **76**, 044002 | เสนอแกนสุญญากาศทรง torus และกรณี vacuum/dust ความหนาแน่นบวก; “compact construction” ของ Ori ต่างจาก “compact generation” ของ Hawking จึงไม่เป็นข้อโต้แย้งทฤษฎีบทแบบตรงเงื่อนไข ยังมีคำถามเรื่องเสถียรภาพและการเข้าถึงจาก exterior |
| **Roberto Emparan & Marija Tomašević (2022; arXiv 2021)**, [Quantum Backreaction on Chronology Horizons](https://arxiv.org/abs/2109.03611), *JHEP* **02**, 182 | ใน Misner–AdS และทฤษฎี holographic ที่กำหนด bulk แยกส่วนที่มี/ไม่มี CTC; เมื่อคำนวณ backreaction ใน Misner–AdS$_3$ ได้ spacelike curvature singularity แทน null chronology horizon เป็นตัวอย่างควบคุมได้ ไม่ใช่ทฤษฎีบททั่วไป |
| **Erik Bertram (รับตีพิมพ์ 16 พ.ย. 2026)**, [Entropic chronology protection from local generalized entropy dynamics](https://journals.aps.org/prresearch/accepted/10.1103/f5rz-q343), *Phys. Rev. Research* (accepted paper) | ใช้ quantum focusing conjecture กับ generator ของ compactly generated chronology horizon ที่เริ่มบน quantum extremal surface และการกลับซ้ำของ generalized expansion $\Theta$; ได้ $\Theta=0$ บนเส้นภายใต้สมมติฐาน และพบเงื่อนไขสมดุลเพิ่มถ้าสมมติ averaged quantum null energy และ flux bounds ตามงาน ไม่ใช่ no-go ทั่วไป |

## ตารางเปรียบเทียบและประเด็นวิจัยที่ยังเปิด

| กรอบ | ผลที่มีในงานต้นฉบับ | ข้อพิสูจน์ที่ยังแยกออกมาต่างหาก |
|---|---|---|
| Gödel / van Stockum–Tipler / Kerr extension / Gott | CTC ในคำตอบคลาสสิกที่กำหนดโครงสร้างทั่วทั้งปริภูมิ-เวลา | สร้างจากข้อมูลเริ่มต้นและทรัพยากรจำกัด และเส้นทางไป–กลับที่เข้าถึงได้จริง |
| Morris–Thorne / รูหนอนยุคใหม่ | เมตริกและข้อจำกัด local flaring; การผ่านได้ในบางแบบจำลองควอนตัมหรือ AdS | แหล่งกำเนิดที่สอดคล้องและเสถียร; การผ่านจากภายนอกหนึ่งถึงอีกด้าน; clock offset ที่ทำให้เกิด causal loop |
| Alcubierre / warp drives | แบบจำลอง FTL ที่ละเมิดเงื่อนไขพลังงานและแบบ subluminal ที่พยายามรักษาเงื่อนไข; บางการประกอบให้ causal loop ทางคณิตศาสตร์ | แยก $\rho_E$ ออกจาก NEC/WEC ทุกทิศ; พิสูจน์แหล่งกำเนิด พลวัต การเร่ง และการทำงานในโลกจริง |
| D-CTC / P-CTC | กฎวงจรที่ต่างกัน; สถิติ postselection บางส่วนจำลองได้ | พิสูจน์ว่ากฎสมมตินำไปสู่การส่งสัญญาณสู่อดีตทางกายภาพได้จริง |
| Chronology protection | ข้อห้ามแบบมีเงื่อนไขและตัวอย่าง backreaction ที่ควบคุมได้บางกรณี | กลไกที่เป็นสากลเมื่อขอบฟ้าไม่เข้าเงื่อนไข หรือเมื่อ semiclassical gravity ไม่เพียงพอ |

แนวอ่านต่อแบบสั้น: **Gödel → Tipler → Morris–Thorne และ Morris–Thorne–Yurtsever → Alcubierre และ Santiago–Schuster–Visser → Deutsch เทียบ Lloyd → Hawking เทียบ Kay–Radzikowski–Wald**. สำหรับโจทย์วิจัยที่ต้องลงมือคำนวณ จุดเริ่มต้นที่เทียบระหว่างหมวดได้คือ (1) ตรวจ sign ของ $g_{\phi\phi}$ หรือหา temporal function (2) ตรวจ $T_{\mu\nu}k^\mu k^\nu$ ทุกทิศ และแยก local/averaged (3) วิเคราะห์ global causal accessibility และความเสถียรจาก perturbation (4) ในวงจรควอนตัม ให้เปรียบเทียบ output แบบ conditioned กับ probability of success และข้อมูลที่วัดได้โดยไม่คัดผล
