# CHRONOS-X · FGM ระหว่างเรขาคณิตขากลับกับช่องผ่านที่เปราะ

**ผล:** รูหนอน FGM ซึ่งผ่านได้ชั่วคราวเป็นตัวเทียบของกลไก MMP ที่คอเดินทางนานกว่า แต่การคำนวณนี้ยังไม่ให้เส้นทางส่งบิตสู่อดีต. ที่ระยะศูนย์กลาง Weyl \(200m\), ขากลับแบบโค้งที่สั้นที่สุดในชุดเส้นทางที่ลองใช้เวลา \(209.735940m\); เมื่อประกอบกับช่อง FGM อันดับหนึ่งตาม normalization ด้านล่างและเผื่อการส่งบิต–ถอดรหัส กรณีนี้ต้องมีการเลื่อนเวลาประมาณ **\(626.82m\)** หรือ **\(492.94m\)** บนนาฬิกาสถานีสถิต. นี่เป็นค่าเป้าหมายของเส้นทางที่ระบุ ไม่ใช่ minimum ที่พิสูจน์สำหรับเรขาคณิตหลังแรงขับ และไม่ใช่วินาทีจนกว่าจะกำหนดมวล. [ข้อมูลดิบ](fgm_budget_results.json)

## 1. ขากลับใช้เมตริกคลาสสิกจริง ไม่ตั้งให้เท่าระยะพิกัด

ใช้ [Fu–Grado-White–Marolf, §§2–4](https://arxiv.org/html/1908.03273v2) สำหรับช่องผ่านและ [Emparan–Teo, §§3–4](https://arxiv.org/html/hep-th/0104206v3) สำหรับ exterior แบบ exact. Magnetic duality ไม่เปลี่ยน optical metric. เขียนมวลแต่ละปาก \(m\), ศูนย์กลาง rods ที่ \(\pm a\), ครึ่งความยาว \(b\), \(0<b\le m<a\). \(a,b\) ไม่ใช่ surface gravities. กำหนด central cone factor \(\alpha_i\le1\); outer factor \(\alpha_o=\alpha_i(a^2-m^2)^2/[a^2(a^2-b^2)]<\alpha_i\) ตรงกับ branch ที่สตริงนอกมี tension สูงกว่า. ไม่ใช้ branch ที่มี strut มวลติดลบระหว่างปากแทนโดยเงียบ.

เวลาของ ray ที่ \(\phi\) คงที่คือ \(\int n\sqrt{d\rho^2+dz^2}\), \(n=e^\gamma/f\), และ \(d\tau_{\rm station}=\sqrt{f_{\rm station}}\,dt\). ใน gap บนแกนตั้ง \(p=(a+b)^2,\ q=(a-b)^2,\ C=(a^2-b^2)(a+m)/(a-m)\). สูตร Weyl ลดรูปเป็น
\[
 f(0,z)=\frac{(p-z^2)(q-z^2)}{(C-z^2)^2},\qquad
 n(0,z)=\frac1{\alpha_i}\left[1+
 \frac{(C-q)^2}{(p-q)(q-z^2)}-
 \frac{(C-p)^2}{(p-q)(p-z^2)}\right].
\]
อินทิเกรตด้วย \(\operatorname{artanh}(z/\sqrt q)/\sqrt q\) และเทอม \(p\). สัมประสิทธิ์ log ที่ rod ตรงกับ \(1/(2\kappa_H)\) โดย \(\kappa_H=\alpha_i b(a-m)^2/[a(a-b)(m+b)^2]\). ทวนทั้งสูตรเต็ม, neutral limit และ conical factor. [การทวนอิสระและข้อจำกัดการหา optimum](FGM_EXTERIOR_PRIMARY.md)

กรณี \(m=1,a=100,b=.6,\alpha_i=.998\), วางสถานีสองแห่งที่ปลายเดียวกันของทุก trial \((\rho,z)=(1.54005,\pm96.31576)\). ขากลับตรงใช้ **209.739659**, โค้งที่ \(\rho(z)=\rho_0+0.5\cos[\pi z/(2z_0)]\) ใช้ **209.735940**. การเพิ่ม quadrature 32 เป็น 64 จุดเปลี่ยนไม่เกิน \(5.69\times10^{-14}\); ไม่ใช่ขอบของ path optimization หรือ metric uncertainty. ใช้ตัวอย่างนี้หักสมมติฐานว่าเส้นตรงให้เวลาต่ำสุด. ยังไม่ได้หา global minimum หรือคำนวณมุมระหว่าง ray ที่ออกจากคอกับตัว relay.

## 2. แยกค่าที่ exact ออกจากการประมาณช่อง FGM

ให้ \(w=-\kappa\Delta V\) เป็นช่องเปิดไร้มิติใน affine normalization ที่ตรึง. ที่ปลาย radius จำกัด ใช้ \(v_{\rm in}=t_A+x_{*A}\) และ \(v_{\rm out}=t_B-x_{*B}\) ในความหมาย advanced และ outgoing labels ของนาฬิกานอกสองฝั่ง. ดังนั้น
\[
 T_{\rm wh,min}=x_{*A}+x_{*B}-\frac2\kappa\ln(w/2).
\]
เมื่อเลื่อน tortoise origin ทั้งคู่ \(x_*\to x_*+s\), ต้องเลื่อน \(w\to e^{\kappa s}w\); เวลารับ–ส่งไม่เปลี่ยน. สำหรับทางกลับบนแกนเดียวกับ string และยึด midpoint matching เดิม, \(T_{\rm ext}=2x_{*0}-x_{*A}-x_{*B}\). ผลรวมจึงเป็น \(2x_{*0}-2\ln(w/2)/\kappa\), ไม่ได้ดีขึ้นเพียงเพราะย้ายผิวตัด. การหักล้างนี้เฉพาะ axial shared optical path ไม่ใช้กับเส้นโค้งอื่นโดยอัตโนมัติ.

ต่อ \(x_{*0}\) จาก exact axis integral กับ tortoise RN ใน buffer. ใช้ **round RN** \(r_+=m+b,r_-=m-b,\kappa=b/r_+^2\) สำหรับการคำนวณ response ของคอ ไม่ใช้ค่าจาก Weyl full metric แทนเฉพาะบางพจน์: ตัวอย่าง \(\kappa_{\rm round}=.234375\) เทียบกับ \(\kappa_H=.2306353\). เลื่อนจุดจับคู่จาก \(r/m=4\) ถึง 9 เปลี่ยน \(x_{*0}/m\) จาก 110.7662 ถึง 110.6681; เป็น sensitivity ของการจับคู่ ไม่ใช่ uncertainty ครบระบบ. 

ในการยก stress ของสตริงจาก 2D ใช้ \(I_{4D}=I_{2D}\delta_A\) โดย \(\int\delta_A dA=1\). เมื่อใช้ unit-sphere Green function \(G_\beta\) กับ \(\beta=2\kappa r_+\), ได้ \(H=2r_+^2G_\beta\); การใส่ area measure ใน Eqs. 20, 28, 34–38 ของ FGM ให้ปัจจัย \(H/r_+^2\) เมื่อ amplitude ที่ป้อนเป็น **stress ของสตริงต่อ 2D worldsheet**. เทสต์ \(w\) ไม่เปลี่ยนเมื่อ rescale ความยาวทุกตัวพร้อม \(Gc_{\rm ws}\to L^2Gc_{\rm ws}\). นี่เป็นการประกาศ convention ของการคำนวณ ไม่ใช่การระบุ distribution ที่แกนของ exact distorted horizon.

ที่ \(Gc_{\rm ws}/m^2=10^{-8},\ \theta=.4\), ได้ \(w\simeq5.98\times10^{-21}\), \(T_{\rm wh,min}\simeq415.84m\) บนปลาย finite ที่ระบุใน RN approximation. เส้นทาง FGM ในลิมิต \(d\to\infty\) เข้าใกล้ \(d\) ได้ แต่ที่ coupling และระยะนี้ term \(-\ln(Gc_{\rm ws}/m^2)\) มีผลใหญ่. เมื่อขยายระยะ ช่องเปิดกลับยิ่งเล็ก. ผลรวมที่รายงานใช้ feature budget \(1m\) และ decoder \(.25m\) เป็นตัวกำหนดโปรโตคอล ไม่ใช่ขีดฟิสิกส์สากล. ผลขากลับ exact ใช้เมตริก **ก่อน** quantum backreaction; ยังไม่ใช่การวัดเส้นทางจริงในเมตริก perturbation เดียวกัน.

## 3. ฟลักซ์บวกปิดช่องใน response model ที่ระบุ

บน round horizon, \(L=-\Delta_{S^2}+\beta\) และ \(\beta>0\). ถ้า positive actuator/backscatter ให้ integrated affine \(I_+(\Omega)\ge0\) ทุกมุม, maximum principle ให้ \(L^{-1}I_+\ge0\). ตามเครื่องหมายใน FGM ลงแรงชนิดนี้จะลด \(w\), ไม่เพิ่ม. ไม่สมมติว่า actuator ทุกรูปแบบต้องให้ \(I_+\) ที่ horizon หรือไม่มี negative quantum response เพิ่ม. สำหรับพัลส์ที่กระจายสม่ำเสมอ โดย \(p_+=\int I_+d\Omega/|\int I_{\rm string}d\Omega|\),
\[
 \frac{w_{\rm with}}{w_0}=1-\frac{p_+}{p_{\rm crit}(\theta)},\qquad
 p_{\rm crit}(\theta)=4\pi\beta G_\beta(\theta).
\]
ใช้ Green function แบบ hypergeometric จริงและทดสอบสมการ Helmholtz นอก source. ได้ \(p_{\rm crit}(.4)=2.32105\), ที่เส้นศูนย์สูตร .80094, ที่ขั้วตรงข้าม .50513. นี่คือจุดปิดของ **ช่องที่มุมนั้น** ในเชิงเส้น ไม่ใช่ collapse ของระบบ 4D ทั้งหมด. ถ้าพัลส์สวนแคบรอบ \(|U_c|\), ใช้ \(|E_{\xi}|\simeq\kappa|U_c|\int I_{4D,+}\,dA\) ใน normalization เดียวกัน. ตัวอย่าง \(\kappa|U_c|=1\) เทียบกับ \(e^{\kappa x_{*0}}\): geometrized mass leakage ที่เท่ากับเกณฑ์ปิดคือ \(1.82\times10^{-21}m\) เทียบกับ \(3.40\times10^{-10}m\). จึงต้องคำนวณเวลาที่รั่วและการกระจายเชิงมุม ไม่ใช่เทียบมวลเปลือกทั้งหมดกับช่องโดยตรง.

[ตัวควบคุมแบบมีแหล่งและอนุรักษ์พลังงาน](LOCAL_ACTUATOR_FLUX.md) แสดงจาก RN–Vaidya + Israel ว่าพัลส์เป็นกลางที่ผู้ปล่อยจ่ายจาก reservoir มีฟลักซ์บนผิวตัดจริง \(dE_{\rm BY}/d\tau=m'(v)/f\); ใน annulus ของแบบจำลองนี้ทำให้ proper radar echo ช้าลง. ไม่มีสิทธิ์ตั้งผลนี้เป็น \(J\) ของคอสองปากโดยไม่จับคู่ JT charge และหัก stress ที่นับแล้ว. และไม่มีสิทธิ์ยกเครื่องหมายของ positive affine pulse เป็นคำตัดสินสำหรับ quantum actuator ทั้งหมด.

## 4. ตัวเลือกที่ดูเหมือนย้อนเวลา แต่ใช้สถานะเดิมไม่ได้

ถ้ายึด **เหตุการณ์ซิงก์จริง** ที่ \(T=-T_p\) และให้เวลาฝั่งส่งเป็น \(t_A=q_AT-(1-q_A)T_p\) ในช่วงถือขับ, แบบจำลองตรึง \(w\) ให้ dwell threshold ที่จำกัด. ในกรณีนี้ positive RN shell \(\Delta m=.01m,R=10m\) ให้ \(q_A=.99875915\), และแบบจำลองที่ตรึงเปิดร้องขอ \(T_p\gtrsim5.04737\times10^5m\). นี่ไม่ใช่การ reset ตัวเลขนาฬิกา แต่เป็น counterfactual ที่รอให้ **relative time map** เปลี่ยนจริง แล้วสมมติว่าสถานะสนามไม่เปลี่ยน.

สมมติฐานหลังไม่ใช้ได้สำหรับ **stationary Hartle–Hawking บน connected massless conformal worldsheet ที่ regular ทั้ง past และ future horizons สองฝั่ง** เมื่อยึด intrinsic \(\kappa\) ไว้แต่ทำ lapse ต่างกัน. Surface gravities บนเวลาร่วมกลายเป็น \(q_A\kappa\) กับ \(\kappa\). ใน 2D static chiral constants ต้องมี \(C_{u,v}=c_{\rm ws}\kappa_i^2/(48\pi)\) ที่แต่ละขอบฟ้า: ถ้าไม่หักกัน เทอม affine \(T_{UU}\) มี divergence \([C_u-c_{\rm ws}\kappa_i^2/(48\pi)]/(\kappa_i U)^2\). ค่าคงที่ชุดเดียวผ่านสองเงื่อนไขไม่ได้เมื่อ \(q_A\ne1\). กรณีตัวอย่าง mismatch สัมพัทธ์ \(1-q_A^2\simeq.00248016\). [Kay–Wald, ขอบเขตของ stationary regular states](https://doi.org/10.1016/0370-1573(91)90015-E) ให้บริบท; ข้อสรุปข้างบนมาจาก 2D stress โดยตรง ไม่อ้างว่าตัด finite-time Hadamard state ออก.

**การทดสอบต่อที่อาจเปลี่ยนข้อสรุป:** เริ่มเปลือกและสถานะสองปากแบบสมมาตร ขยับ A ชั่วคราวแล้วคืนสมมาตร. คำนวณ null map ของ string จาก trajectory ที่รักษา stress balance แล้วส่ง state เดิมไปตาม ray จริง. ต้องคำนวณทั้ง Schwarzian และ image/Casimir พร้อมตรวจว่าคลื่นและตัวรับไม่ปิดช่องก่อนอ่านบิต. ตัวตรวจแยกสำหรับชิ้น Schwarzian ของ affine vacuum: ถ้า \((\ln p')'\) หายที่ขอบ, \(\int\delta T_{UU}=c_{\rm ws}/(48\pi)\int[(\ln p')']^2\ge0\); ห้ามเอาผลชิ้นนี้ไปแทน image term หรือสมมติว่า \(p'=q_A\) ก่อน derive ray map. [Fulling–Davies](https://doi.org/10.1098/rspa.1976.0045)

ทำซ้ำ: `python chronos/chronos_next_drive/fgm_budget.py --output chronos/chronos_next_drive/fgm_budget_results.json`; `python -m unittest discover -s chronos/chronos_next_drive -p test_fgm_budget.py -v`. [เอกสารฉบับเต็ม](../../PAPER/fgm-budget/README.md)
