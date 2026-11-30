# CHRONOS-X · Zero mean stress does not let the helical vacuum cross a null identification

**ผลที่เปลี่ยนคำถาม:** มีครอบครัวคำตอบ *ค่าเฉลี่ย* แบบแบนที่จูน Casimir stress ทั้งเทนเซอร์ให้เป็นศูนย์ได้แม้ first return เข้าใกล้ศูนย์มาก และความแปรปรวนของตัวอ่านแบบหนึ่งบนสถานีเดิมยังมีลิมิตจำกัด แต่ **ไม่มี locally Hadamard Klein–Gordon bisolution ที่เรขาคณิต null endpoint ของครอบครัวนี้**. ค่าเฉลี่ยและมอนิเตอร์เวลาคงที่จึงไม่พอรับรองการต่อผ่านขอบ ไม่ได้สร้าง time machine หรือแก้พลวัตการก่อตัว

## 1. ตัวอย่างที่จูนค่าเฉลี่ยได้จริงภายในแบบจำลอง

ใช้หน่วย $\hbar=c=1$ บน Minkowski cover โดยระบุ $(t,x,y,z)\sim(t+\Delta,x+L,y,z)$, $0\le\Delta<L$. ตั้ง $v=\Delta/L$, $\delta=L-\Delta$, $\ell=\sqrt{L^2-\Delta^2}$, $\gamma=L/\ell$. ในกรอบพักของวง compact เป็น $\mathbb R^{1,2}\times S^1_\ell$ มีเวลาทั่วทั้ง quotient. สถานีบนเส้น $x=y=z=0$ มี proper time $t$ ตาม lift และไม่วนกลับทับตัวเองเมื่อ $\ell>0$. การลด $\delta$ ที่ $L$ คงที่คือเทียบ **คนละ geometry/state** ไม่ใช่ขับสวิตช์จริงใน spacetime เดียว. [Visser 1993 §III.A](https://arxiv.org/pdf/hep-th/9202090v2) ใช้การระบุแบบนี้และคำนวณ mean stress ไว้แล้ว

ให้มี real minimally coupled Klein–Gordon fields อิสระไร้มวล 15 สนาม: periodic 7 สนามและ antiperiodic 8 สนาม (real line-bundle holonomies $\pm1$). Minkowski subtraction ให้ $\rho=-\pi^2/(90\ell^4)$ หรือ $+(7/8)\pi^2/(90\ell^4)$ ต่อสนาม และ diagonal พัก $(\rho,3\rho,-\rho,-\rho)$. ดังนั้น $\langle T_{ab}\rangle_\mathrm{ren}=0$ ทั้งเทนเซอร์เมื่อรวมทุกสนาม; ไม่มี stress คงเหลือหลัง boost ด้วย. เมื่อ $\Lambda_\mathrm{ren}=0$ นี่เป็น mean semiclassical flat solution ในแบบจำลองอิสระที่กำหนด topology แล้วสำหรับทุก $\delta>0$. ไม่ใช่การสร้างวงจากข้อมูลเตรียมในห้องทดลอง. Wick square ซึ่งเป็นคนละ observable ยังมี $\sum\langle:\phi^2:\rangle=1/(4\ell^2)$ จาก image sums (รายสนาม $+1/(12\ell^2),-1/(24\ell^2)$). ดู [รายงานค้นแหล่งหลักและงานที่ใกล้ที่สุด](../../research-mission/helical-vacuum-verification/PRIOR_ART.md)

**ความไวต่อมวล:** เมื่อทุกสนามได้มวลร่วม $m>0$ ใช้ determinant ที่ตัด Minkowski ออก:

$$F(z)=\ell^4\rho={1\over2\pi^2}\int_0^\infty y^2\left[7\log(1-e^{-\sqrt{y^2+z^2}})+8\log(1+e^{-\sqrt{y^2+z^2}})\right]dy,\quad z=m\ell.$$

ใช้ $p_x=\ell^{-4}(3F-zF')$ และ $\rho_\mathrm{lab}=\gamma^2(\rho+v^2p_x)$; ลบ mixture ไร้มวลที่เป็นศูนย์ exact ก่อน quadrature เพื่อไม่ให้ความคลาดเคลื่อนของผลต่างระหว่างตัวเลขใหญ่ปลอมเป็น backreaction. \(\partial_{m^2}\rho|_0=\tfrac12\sum\langle:\phi^2:\rangle\), จึงได้ $\rho\sim p_x\sim m^2/(8\ell^2)$ และ $\rho_\mathrm{lab}\sim m^2/(16\delta^2)$ ที่ $L$ คงที่. กรณี $L=1,m=.12,\delta=10^{-6}$ ตรวจค่าสัมประสิทธิ์นี้แยกจาก noise. ผลหมายถึง flat mean solution เดิมใช้ต่อไม่ได้ถ้ามี detuning นี้ ไม่ใช่ threshold การพังของ geometry; พลังงานที่ boost สูงไม่ใช่ curvature invariant. [Tanaka–Hiscock](https://arxiv.org/abs/gr-qc/9504021)

## 2. ตัวอ่านความผันผวนที่ผูกกับ proper time ของสถานี

ที่ compact momentum $q=2\pi(n+\alpha)/\ell$ ($\alpha=0,1/2$) และ transverse momentum $k$, ความถี่สถานีคือ $\Omega=\gamma(\sqrt{q^2+k^2}+vq)$ และ $p_x=v\Omega+2\pi(n+\alpha)/L$. อินทิเกรตมุมและรัศมี transverse ให้ spectral derivative covariance:

$$A(\Omega)={1\over4\pi L}\sum_{|p_x|\le\Omega}
\left[\begin{pmatrix}\Omega^2&-\Omega p_x\\-\Omega p_x&p_x^2\end{pmatrix}
\ \oplus\ {\,\Omega^2-p_x^2\over 2}I_2\right].$$

สังเกตการหัก $\ell\gamma=L$; โหมด $n+\alpha>0$ มี threshold $2\pi(n+\alpha)/\delta$, ส่วนโหมดลบมี $2\pi|n+\alpha|/(2L-\delta)$. ผลรวม moment ใช้จำนวนและผลรวมกำลังสองของช่วงจำนวนเต็ม จึงไม่ต้องตัดโหมดใกล้วงวิกฤตแบบไม่มีเหตุผล. สำหรับ canonical $T_{\hat0\hat0}=\tfrac12\sum_\mu(\partial_\mu\phi)^2$ และ Gaussian เวลา \(\sigma\), Wick ให้ connected variance ต่อสนาม

$$V_\alpha={1\over2}\int_0^\infty d\Omega\,d\Omega'\ e^{-\sigma^2(\Omega+\Omega')^2}\operatorname{tr}(A(\Omega)A(\Omega')) .$$

Covariances ของ 15 สนามบวกกัน ไม่หักด้วยเครื่องหมาย Casimir. เทียบ Minkowski **ที่มี 15 สนามและตัวอ่านเดียวกัน**, ต่อสนาม $\sigma^8V_M=1/(1120\pi^4)$. [Langlois](https://arxiv.org/abs/gr-qc/0510049) คำนวณ linear detector บน quotient นี้; [Phillips–Hu](https://arxiv.org/abs/gr-qc/0005133) คำนวณ Casimir stress fluctuations ด้วยการ smear/point separation คนละแบบ. ที่นี่ smear ตัวดำเนินการกำลังสองตาม proper time; Gaussian ไม่ใช่ causal switching ของตัวส่งบิต

1. **นาฬิกาสถานีเดิม, หน้าต่างคงที่:** เมื่อ $\delta\to0^+$ จำนวนโหมดที่ยอมรับโตไม่เร็วกว่า $L\Omega/\pi+2$, integrand ถูกครอบด้วยพหุนามคูณ Gaussian. ดังนั้นลิมิตจำกัด: $V/(15V_M)=2.18857165734$ ที่ $\sigma/L=.25$ และ $21.4991232307$ ที่ $\sigma/L=1$ (direct 32-point กับ mode-pair simplex ที่ $\delta/L=10^{-12}$ ต่างกัน $4.3\times10^{-11}$). ไม่ใช่ศูนย์ ไม่ใช่อนันต์ และไม่ใช่เกณฑ์พังของ GR.
2. **ลดหน้าต่างตาม gap:** ใน $y=\sigma\Omega$, ฟังก์ชันบนตาข่ายโมเมนตัมที่มี spacing $d=2\pi\sigma/L$ มีช่วง $p\in[-y,y]$. ความคลาดเคลื่อนระหว่างผลรวมกับอินทิกรัลถูกจำกัดด้วย $d\operatorname{TV}(F)$ (ขยายเซตสอดรับเป็นศูนย์นอกช่วง). Frobenius bound ของ covariance difference คือ $\sqrt{54}\,d\,y^2/(8\pi^2)$; อินทิเกรต inequality นี้เทียบกับ Minkowski ได้ขอบแบบ uniform ใน $v$. ที่ \(\sigma/L=10^{-9}\), \(|V/(15V_M)-1|\le5.16784\times10^{-8}\). ดังนั้นเมื่อ $\sigma\propto\delta$ อัตราส่วนเข้า 1: การระเบิดของ variance แบบ $\sigma^{-8}$ ไม่ใช่หลักฐานเฉพาะ chronology; flat control ก็มี. ที่ $\delta/L=.005$ วัด ratio $0.999902,1.000154,1.004557$ สำหรับ $\sigma/\delta=.25,.5,1$ ตามลำดับ ส่วนเกินเปลี่ยนเครื่องหมายกับ sampler.
3. **ผู้สังเกตพักกับวงหดตัว** เป็นเส้นโลกคนละชุด ไม่ใช่นาฬิกาสถานีเดิม. ที่ proper $\sigma$ คงที่ เมื่อ $\ell\to0$ periodic zero mode ให้ $\operatorname{Var}\sim 7/(640\pi^2\ell^2\sigma^6)$, ขณะที่ anti ถูกกด. จึงห้ามสรุปว่า finite station limit แปลว่า regularity แบบไม่ขึ้นกับผู้สังเกต

การตรวจ Gauss แบ่งช่วงที่ thresholds, tail bound จาก Gaussian และ BV envelope; ใช้ independent mode-pair simplex quadrature, periodic zero-mode และ Minkowski analytic coefficient เป็นตัวควบคุม. [การคำนวณตรวจอิสระ](../../research-mission/helical-vacuum-verification/NOISE_CROSSCHECK.md)

## 3. ขอบ Hadamard และสัญญาณที่กลับถึงนาฬิกา

แยกลิมิตตัวอ่านหนึ่งตัวออกจาก state ทั้งสนาม. บนสถานีให้ $z=\tau-\tau'-i0$. ใน one-sided fixed-$L$ limit โหมดบวกหาย:

$$W_{\rm per}^{\lim}(z)={1\over4\pi iLz(1-e^{-i\pi z/L})}
=-{1\over4\pi^2z^2}+{1\over8\pi iLz}+O(1).$$

antiperiodic scalar restriction คูณ $e^{-i\pi z/(2L)}$ ทำให้ pole ลำดับรองนี้หาย แต่ transverse derivative มี \(W_{yy}^{\lim}=1/(2\pi^2z^4)-1/(48L^2z^2)+O(1)\). ตรวจทั้งสอง coefficient บน imaginary regulator ก่อนเอา regulator ออก. ที่ gap บวกคงที่ไม่มี pole ส่วนเกินแบบนี้ที่ coincidence (ลำดับการเอาลิมิตสำคัญ).

**ข้อกีดกันที่เรขาคณิต null เอง:** ให้ \(a=(L,L,0,0)\) เป็น generator และ \(s=(\sqrt{L^2+\epsilon^2}-L,0,\epsilon,0)\) ซึ่งเป็น spacelike ใน patch เล็ก แต่ \(s+a\) เป็น null บน cover. ใน locally Hadamard bisolution เริ่มจาก singular covectors ที่ diagonal แล้วใช้ propagation of singularities ของ KG ในตัวแปรหนึ่งตาม null line จากจุดฐานไปถึง lift ที่ต่างกันหนึ่ง winding. Singular covector จึงกลับเข้ามาที่คู่จุดใกล้กันซึ่ง **spacelike ใน patch นั้น** ขัดกับ Hadamard form ใน patch. Twist $\pm1$ ไม่ลบ wavefront ของสนามอิสระแต่ละสนาม. ใช้ข้อกำหนด locally Hadamard + distributional homogeneous KG ทั่ว exact quotient; ไม่ได้นำ compactly generated horizon theorem มาครอบ parameter family และไม่ปฏิเสธ algebra คนละแบบบน timelike cylinder ที่ให้มาตั้งแต่ต้น. [Cramer–Kay ใน Misner ซึ่งเป็นคนละ quotient](https://arxiv.org/abs/gr-qc/9606027) · [Fewster–Higuchi บน timelike cylinder](https://arxiv.org/abs/gr-qc/9508051)

**สัญญาณจริงในเรขาคณิตที่ทดสอบ:** ตัวส่ง scalar ที่เปิดพัลส์เรียบ ณ สถานีให้ image-only retarded returns ที่ \(n\delta,n(2L-\delta), n=1,2,\ldots\), น้ำหนัก \((\pm1)^n/(4\pi nL)\). ลบ direct coincident field เดียวกับ Minkowski; first winding front อยู่ที่ **+\(\delta\)** เสมอ. ที่เวลา \(0<t<L\) ระหว่างพัลส์ periodic, แยก \(J(t)\sum1/n\) ออกจากผลต่าง \(J(t-n\delta)-J(t)\) ซึ่งรวมเป็น finite Riemann integral. จึงเกิด pile-up \(J(t)\log(1/\delta)/(4\pi L)\) ขณะเปิดส่ง แต่เมื่อปิดส่งพจน์ log หาย; anti ให้ลิมิต \(-J(t)\log2/(4\pi L)\) ในช่วงเดียวกัน. ผลนี้เป็น self-return ของ probe ที่กำหนดไว้ ไม่ใช่ amplification ของสัญญาณถึงก่อนส่งหรือคำตอบของ source+metric feedback

**ทำซ้ำ:** [ซอร์ส](helical_vacuum.py) · [ผลดิบ](../../research-mission/helical-vacuum-verification/helical_results.json) · [verification](../../research-mission/helical-vacuum-verification/VERIFICATION.txt) · [PDF](../../PAPER/helical-vacuum/MANIFEST.json). ทางลัด “จูน mean แล้วข้าม null translation เดิม” ใช้ไม่ได้ใน semiclassical theory ที่ต้องการสถานะ locally Hadamard. ขั้นถัดไปให้กลับไปพิจารณา geometry ที่มีแหล่งและรอยต่อจริง เช่น retarded two-mouth model ที่สภาวะควอนตัมถูกขับพร้อมผนัง/ตัวส่ง ต้องวัด front บนนาฬิกาเดิมและแยก Hadamard viability จากความผันผวนของตัวอ่าน. ยังไม่ได้คำนวณ Einstein–Langevin หรือการก่อตัวแบบพลวัต จึงไม่มีการเสนอข้อห้ามสากล
