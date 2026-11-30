# CHRONOS-X · ความเค้นเฟอร์มิออนจากเส้นทางแสงที่เปลือกขยับจริง

**ผลสำหรับแรงขับเดิม:** ในวงเฟอร์มิออน conformal 2 มิติที่ให้เปลือก RN เปลี่ยนเส้นทางรัศมีหนึ่งขา และตรึงเรขาคณิตส่วนที่เหลือ การวนซ้ำไม่ขยายแรงขับนี้เป็นความเค้นอันดับหนึ่งขนาดใหญ่ ขอบตลอดเวลาที่พิสูจน์ได้คือ \(|\delta T_{\rm chiral}|/|T_{\rm NS,0}|\le4.051\times10^{-16}\) ภายใต้ ramp และ carrier ที่กำหนด. ขอบนี้เป็นของสัมประสิทธิ์เชิงเส้นและของ **ค่าความเค้นตามสถานะ** ไม่ใช่ผลของสมการ Einstein–Maxwell–fermion แบบป้อนกลับครบระบบหรือความเค้นรวม 4 มิติ.

## 1. แผนที่เดินทางจากสมการ junction

ให้ \(t\) เป็นเวลา exterior RN เดิม ใส่ตัวตรวจที่ \(r_B=2\times10^{10}\), ระหว่างเปลือกกับบริเวณ binary ที่ไม่ได้จำลอง. ด้านในใช้ normalization เดียวกับ [moving shell](MOVING_SHELL_FRONT.md). ที่รัศมีสถิต \(R_0\) นิยาม
\[
 \alpha_0=\sqrt{f_+(R_0)/f_-(R_0)},\quad
 L=\int_{r_A}^{R_0}dr/(\alpha_0 f_-),\quad X=\int_{R_0}^{r_B}dr/f_+,
\]
\[
 C=(\alpha_0-1)/f_+(R_0),\qquad
 k=\partial_R\log\alpha_0
 =\frac{\Delta m(1-Q^2/R_0^2)}{R_0^2 f_+(R_0) f_-(R_0)}.
\]
เพิ่มขาส่วนที่ตรึงเวลา \(S=P-L-X>0\) ปิดวงในแบบจำลอง. แผนที่ขาออก–กลับเริ่มที่ตัวตรวจเดียวกันทั้งสองทิศ. ขาเข้าเปลือกก่อนใช้จุดตัด \(t+X\); ขาออกเปลือกหลังใช้จุดตัด \(t+S+L\). เมื่อ \(R=R_0+\xi(t)\), การเลื่อนจุดตัดและ lapse ให้ **สอง kernel ต่างเฟส**
\[
 \delta g_{\rm in}(t)= C\xi(t+X)-k\int_{t+X}^{t+X+L}\xi(v)dv,\qquad
 \delta g_{\rm out}(t)= C\xi(t+S+L)-k\int_{t+S}^{t+S+L}\xi(v)dv.
\]
อนุพันธ์นี้มาจากการดิฟเฟอเรนเชียลเงื่อนไข \(\int\alpha,dt=I_-(R_{\rm cross})\) และเวลาแสงขาภายนอก ไม่ได้เอาเฟสนาฬิกาที่สะสมมาบวกเป็น offset. เทสต์เทียบอนุพันธ์กับการแก้จุดตัดเคลื่อนจริงทั้งสองทิศในกรณีควบคุม. คาบ \(P=3.35\times10^{12}\) เป็นคาบอ้างอิงของวงที่ตรึง ไม่ได้คำนวณจาก magnetic field-line matching ใหม่. ค่า \(r_A=100\) เป็น inner matching proxy ไม่ใช่ขอบฟ้าหรือ relay ที่สร้างจริง.

## 2. วิวัฒน์สถานะจากอดีต ไม่กำหนดสุญญากาศใหม่ทุกเวลา

ใน sector NS massless และใช้ chiral coordinate ที่ตรึง normalization ภายนอก ให้ \(Q_0=2\pi^2/P^2\), \(T_0=-qQ_0/(24\pi)\). กฎ Schwarzian ของ [Maeda §§II, IV](https://doi.org/10.5281/zenodo.23917339) และ [Fewster–Hollands](https://arxiv.org/abs/math-ph/0412028) คือ \(Q(g)g'^2+\{g,t\}=Q(t)\). จาก \(g=t+P+\delta g\) ได้
\[
 \delta Q(t+P)-\delta Q(t)=-\left[\partial_t^3+(2\pi/P)^2\partial_t\right]\delta g(t).
\]
เลือก NS vacuum ก่อนขับ. เมื่อ \(x=t/P\), \(\eta(x)=\delta g(Px)/P\), \(b=(2\pi)^2\), ผลในนาฬิกาภายนอกคือ
\[
 \frac{\delta T(x)}{|T_0|}=\frac{1}{2\pi^2}\sum_{n\ge1}
             \left(\eta'''+b\eta'\right)(x-n).
\]
ทุกเทอมมีจุดบนเส้นทางที่เกิดก่อนเวลาตรวจ. การเปลี่ยนเวลาบินของสัญญาณที่ออกก่อนเริ่มขับแต่ยังเดินทางไม่เสร็จไม่ใช่การส่งผลย้อนอดีต. ไม่มีเทอม \(n=0\). ตรวจสูตรด้วย central finite difference จาก recurrence Schwarzian เต็มในอีกแผนที่หนึ่งโดยไม่ใช้สูตรผลรวมเชิงเส้นในการหาค่า exact. แนว recurrent projective transport และ phase locking มี prior art เช่น [Petrov, Eqs. 18–22](https://arxiv.org/html/quant-ph/0408010#S4.SS2) และ [Lapierre–Moosavi, Eq. 14](https://arxiv.org/html/2010.11268#S3.SS1). [บันทึกเปรียบเทียบ](FERMION_RETARDED_PRIOR_ART.md) แยกงานเดิมจากการใส่แรงขับด้วย shell kernel ที่นี่.

ที่จุดตรวจ local RN metric ไม่เปลี่ยน เพราะตรึง exterior mass และ charge. ใน null coordinates ของ RN การเปลี่ยนเฉพาะ state มี \(\delta T_{uu}=F(u)\), \(\delta T_{vv}=G(v)\), \(\delta T_{uv}=0\); จึง traceless และ \(\nabla^a\delta T_{ab}=0\) **เฉพาะ worldsheet ส่วนที่ metric คงที่**. มีผลต่างระหว่างสองทิศ จึงทิ้ง flux โดยสมมติว่ารัฐสมมาตรไม่ได้. ใน probe เลือก zero longitudinal gauge field/holonomy และ charge-symmetric NS state จึงไม่มี vector current 2D จาก metric-only source นี้. ไม่ได้กำหนดให้ \(\delta J_a\) ทั้งระบบสี่มิติเป็นศูนย์. [Sadhukhan v2 §§3–5, 7](https://arxiv.org/abs/2609.33511v2) อธิบายว่าใน sector ที่ศึกษา การตอบสนองของ stress, metric variation ใน Ward identity และ Hall current มีความสำคัญต่อการปิดสมการ. ผลของเขาไม่สร้าง matching ทั้งวงสำหรับแรงขับนี้.

## 3. ขอบจากข้อมูลก่อนเริ่มขับและการทดสอบที่พยายามหักล้าง

ขับ \(\xi=a\,w(x)\cos\Omega x\), \(w(x)=S_7(x/R_s)\), \(S_7(z)=35z^4-84z^5+70z^6-20z^7\) บน \([0,1]\) และต่อด้วย 0 และ 1. เลือกเวลาขึ้นหนึ่งคาบแรงขับ \(R_s=2\pi/\Omega\), \(\Omega=\omega P\). ตัวคูณของ \(e^{i\Omega x}\) หลังใช้ \(\partial_x^3+b\partial_x\) คือ
\[
 F=w'''+3i\Omega w''+(b-3\Omega^2)w'+i\Omega(b-\Omega^2)w.
\]
เมื่อ \(\Omega\notin2\pi\mathbb Z\), partial sums ของ \(e^{-in\Omega}\) มีขนาดไม่เกิน \(1/|\sin(\Omega/2)|\). Summation by parts กับ zero history ให้ขอบของผลรวมที่เลื่อนจุดเริ่มใด ๆ ไม่เกิน \(\operatorname{TV}(F)/|\sin(\Omega/2)|\). ขอบ norm ของ leg คือ \(K=|aC|/P+|ak|L/P\), จึงได้
\[
 \left|\frac{\delta T}{|T_0|}\right|
 \le \frac{K}{2\pi^2|\sin(\Omega/2)|}
    \left[\frac{1680}{R_s^3}+\frac{504|\Omega|}{R_s^2}
    +\frac{35|b-3\Omega^2|}{8R_s}+|\Omega(b-\Omega^2)|\right].
\]
ที่มาค่าคงที่: \(S_7'=140z^3(1-z)^3\), \(\int|S_7'|=1\), \(\int|S_7''|=2\max S_7'=35/8\); หา upper bound ของ \(\int|S_7'''|\), \(\int|S_7''''|\) ด้วย triangle inequality และ beta integrals ได้ 168 และ 1680. เมื่อชะลอ carrier โดยยังขึ้นหนึ่งคาบ นิพจน์ในวงเล็บและตัวหารต่างสเกล \(O(\Omega)\). ผลเชิงเส้นจึงไม่มีการขยายแบบ \(1/\omega\) เพียงเพราะปล่อยให้เปลือกสั่นช้าลง.

| การตรวจ | ผล |
|---|---:|
| \(\Omega\), ช่วง ramp | 0.003358375, 1870.90045 รอบแสง |
| ขอบ fractional delay จาก geometry \(K\) | \(5.97015\times10^{-17}\) |
| ขอบตลอดเวลาของ stress อันดับหนึ่งต่อ \(|T_0|\), แต่ละทิศ | \(4.05089\times10^{-16}\) |
| ค่าสูงสุดใน 49 ตัวอย่างต่อทิศ จนถึง ~14,967 รอบ | \(1.19403\times10^{-16}\) |
| ผลต่างสอง chirality สูงสุดในตัวอย่าง | \(3.50487\times10^{-19}\) |
| ความต่าง quadrature 8/16 จุดสำหรับตัวอย่างเดียวกัน | \(2.35\times10^{-31}\) |

คำนวณ perturbation แยกจากค่าฐานเพื่อไม่หักเลขขนาดหนึ่งแล้วทิ้งส่วนต่างระดับ \(10^{-16}\). ขอบเป็น analytic ไม่ได้อนุมานจาก 49 จุด. ตัวเลขความต่าง quadrature ไม่ใช่ error bar ของ model mismatch. ที่ resonance สังเคราะห์ \(\Omega=2\pi\) ตัวขับหลัง ramp อยู่ใน projective stabilizer ที่อันดับหนึ่ง แต่ stress จากช่วงเริ่มยังเหลืออยู่และไม่เพิ่มต่อรอบ. ที่ \(4\pi\) เทสต์ได้การเพิ่มแบบมีเครื่องหมายต่อรอบเท่ากับ forcing ในเฟสเดียวกัน ไม่อ้างว่าเปลือกจริงขับได้ที่ความถี่สังเคราะห์นั้น.

**ข้อโต้แย้งต่อการใช้ขอบเชิงเส้นกับคำตอบเต็ม:** ใช้แผนที่ทดสอบ \(g=x+1+\epsilon S_7(x/0.2)\sin[\pi(x-1/4)]\) โดย \(\epsilon=0.04\). ทุกเที่ยวเดินหน้า \(g-x\ge0.96\), \(g'>0\), แต่วงโคจร \(1/4+n\) มีอนุพันธ์สลับ \(1\pm a_*\), \(a_*=\pi\epsilon\). สองเที่ยวรวมมีตัวคูณ \(A=1-a_*^2<1\) และ Schwarzian \(S_*=\pi^2a_*^2(4+3a_*+a_*^2)/(1-a_*^2)\). การต่อสองแผนที่ผ่าน Schwarzian chain rule ให้ \(Q_{2n}=Q_*+(Q_0-Q_*)A^{-2n}\), \(Q_*=S_* /(1-A^2)>Q_0\). ที่ 800 เที่ยวได้ \(\delta T/|T_0|\simeq4.23\times10^4\) ใน recurrence เต็ม แม้ \(\Omega=\pi\) อยู่นอก resonance อันดับหนึ่ง. การเพิ่มเป็น stress **บวก** บนวงโคจรนี้ ไม่ให้เวลาเป็นลบ. นี่เป็นตัวอย่างเชิงคณิตศาสตร์ที่ผู้ตรวจอิสระเสนอและเทสต์ด้วยการ iterate สองค่าอนุพันธ์ ไม่ใช่การทำนายว่า RN shell กรณีจริงจะเข้า subharmonic หรือยังอยู่ในโดเมน backreaction ต่ำเมื่อ stress โต.

## 4. ขั้นที่เชื่อมไปยังคอจริง

ผลนี้คัดกรณี **แรงขับช้าใน probe** ว่าไม่ได้ให้ first-order enhancement ที่ใหญ่เอง. ถ้ากลไกยังทำงาน ต้องมาจาก response ร่วมของคอหรือ mode/path ที่ไม่มีใน probe. ผู้ตรวจสองปากได้ [สมการปิดแบบลดรูปที่ทดสอบได้](TWO_MOUTH_FORCING_CONTRACT.md) ซึ่งแยกคลื่นเข้าออกสองทิศ, ปรับ lapse กับ optical delay จากแหล่งเดียวกัน และตรึง readout นอกเปลือก. ขั้นถัดไปคือคำนวณการตอบสนองพร้อมเงื่อนไขพลังงานที่ปากและประจุ constraint แล้ววัด \(\tau_{\rm receive}-\tau_{\rm choose}\). จะรายงานก่อนว่าคำตอบออกจากโดเมน EFT/เสถียรภาพหรือไม่ แทนการเรียก stress ที่โตว่า CTC.

ทำซ้ำ: `python chronos/chronos_next_drive/fermion_forcing.py --output chronos/chronos_next_drive/fermion_forcing_results.json` และ `python -m unittest discover -s chronos/chronos_next_drive -p test_fermion_forcing.py -v`. [ผลดิบ](fermion_forcing_results.json) · [ฉบับเต็มที่เปิดได้](../../PAPER/fermion-forcing/README.md)
