# CHRONOS-X · ท่อ Krasnikov คู่: เส้นทางคำนวณย้อนเวลาและขอบพลังงานของผนัง

**เปลี่ยนกลไกจริง:** สองท่อวางสวนทิศใน exterior เดียว ไม่ใช้ปากรูหนอนหรือการตั้ง clock offset. ในเมตริกที่กำหนดและตั้งสมมติฐานว่า **ก่อตัวเสร็จแล้ว** พบช่วงเดินทาง future-timelike ที่กลับถึงสถานีเดิมก่อนปล่อยโดยมีส่วนเผื่อ แม้รวมระยะข้ามท่อและฝาปิด. ผนังของเมตริกเดียวกันละเมิดทั้ง NEC และ WEC. ตัวอย่างนี้ยังไม่มีสสารหรือกระบวนการก่อตัวที่ทำให้เมตริกเกิดขึ้น. [Everett–Roman (1997), §§3–6](https://arxiv.org/pdf/gr-qc/9702049v1).

## เส้นทาง finite และเวลาเรือนเดิม

ในแต่ละท่อใช้ \(ds^2=-(dt-dX)(dt+k\,dX)+d\rho^2+\rho^2d\phi^2\); \(X\) ชี้คนละทิศของสองท่อ, \(k=\delta-1\) ที่แกนช่วงกลาง, \(k=1\) นอกท่อ, \(\delta>0\). ใช้ compact smooth ramp ทั้งแนวรัศมีและฝาปิด, ให้ ramp ที่ฝายาว \(b\) มีค่าเฉลี่ย \(1/2\), ความยาวแกน \(L\), ระยะระหว่างแกน \(d>2R_1\). บนแกนกลาง \(\int_0^L k\,dX=L+(\delta-2)(L-b)\). ขาลัดเดิน \(dX/ds=-1\). เลือก \(dt/ds=k+\eta,\ \eta>0\), ได้ norm \(-\eta(1+k+\eta)<0\) และ \(g(K,\dot x)=-(1+k)/2-\eta<0\), \(K=\partial_t\) เป็น future timelike ทั่ว geometry. ขาเชื่อมขวางอยู่ที่ \(X=0,L\) และ \(|dt/dy|=s>1\) (เลือกเครื่องหมายไปอนาคต); ที่ปลายฝาเมตริก Minkowski. อนุญาตให้เปลี่ยนทิศแบบ piecewise; เพราะ strict margin ทำให้มุมสามารถทำให้เรียบได้โดยคงเครื่องหมาย. ที่สถานีหยุดนิ่ง \(d\tau=dt\); \(\tau_R-\tau_S<0\) ไม่ได้หมายความว่าผู้เดินทางมี proper time ติดลบ.

เมื่อ \(L=12,b=1,d=3,\delta=.25,\eta=.1,s=1.1,\ (R_0,R_1)=(.5,1)\) (หน่วยเรขาคณิต \(G=c=1\)) เส้นทาง null อุดมคติให้ \(\Delta\tau=-8.5\), เส้นที่ strict future-timelike ให้ \(-5.5\). ถ้าแทน metric ด้วย \(k=1\) แต่ใช้เวลาขาเดิม ขาหลักไม่ future-causal. ในคลาสโปรไฟล์นี้เงื่อนไขของเส้นทางดังกล่าวที่ null limit คือ \(\delta<2-(L+d)/(L-b)=7/11\); ไม่ใช่ผลเรื่องทุกเส้นทางหรือกลไกก่อตัว. หากเพิ่ม relay dwell หรือยืนยันช่วงก่อตัวให้รวมใน budget จริงก่อนใช้เกณฑ์.

## ขอบของผนังโดยไม่เลือกทรงฟังก์ชันให้ได้คำตอบ

พิจารณา plateau ตามแกนที่อยู่นอกฝาและสถิต. ให้ \(p=\ln(1+k)\), \(\rho\) เป็นรัศมีขวางที่วัดได้. \(K=\partial_t\) มี norm \(-1\) ตลอดและเป็น geodesic ในช่วงสถิต. ด้วย \(u=t-X,\ ds^2=-du^2-2f\,du\,dX+d\rho^2+\rho^2d\phi^2,\ f=(1+k)/2\), เลือก \(N=2\partial_u-f^{-1}\partial_X\), null และ \(-g(K,N)=1\). ตรวจ Einstein projections:
\[
 8\pi T(K,K)=-\big(p''+p'/\rho\big)-\frac14(p')^2,\qquad
 8\pi T(N,N)=-2\big(p''+p'/\rho\big).
\]
สมการแรกเขียนใหม่จาก Eq. (14) ของต้นฉบับ; สมการที่สองแยกจาก tensor check. เมื่อไล่จาก flat core \(1+k=\delta\) ไป flat outside \(1+k=2\), \(\rho p'\) ต้องเริ่มที่ศูนย์และเพิ่มที่ไหนสักแห่ง. จึงมี \(T(N,N)<0\) แม้ให้ผนัง compact, smooth และไม่มี tanh tail; สสารคลาสสิกที่รวมกันรักษา NEC ตกสำหรับ **ansatz นี้**.

อินทิเกรตความหนาแน่นของ **ผู้สังเกตสถิตในหน้าตัดขวาง** (ไม่ใช่ ADM mass, พลังงานรวมบน Cauchy slice หรือ ANEC):
\[
 \mathcal E_\perp=\int_{R_0}^{R_1} 2\pi \rho\,T(K,K)\,d\rho
   =-\frac1{16}\int_{R_0}^{R_1}\rho(p')^2\,d\rho
   \ \le\ -\frac{\ln^2(2/\delta)}{16\ln(R_1/R_0)}.
\]
เทอมอนุพันธ์รวมตกเพราะ \(p'\) หายที่ขอบ, ส่วนขอบสุดท้ายใช้ Cauchy–Schwarz กับ \(1/\rho\). เมื่อ \(R_0,R_1\) ตรึง, เพิ่มความเหลื่อมของกรวยโดยลด \(\delta\) จะเพิ่มขั้นต่ำของภาระลบโดยไม่ขึ้นรูป interpolation. แบบ smooth compact ที่คำนวณ \(\mathcal E_\perp=-0.79557930\) ต่อหน้าตัด เทียบเพดาน \(-0.38989529\); quadrature ของรูปสองแบบตรงกัน. ในตัวควบคุม Minkowski \(p'=0\) แล้วหาย. ไม่อ้างว่าความเค้นที่นิยามจาก \(G_{\mu\nu}\) เป็นสสารที่ทำได้: Bianchi ให้ conservation เท่านั้น ไม่ได้ให้สมการสถานะ, quantum state หรือ causal actuation.

**ขั้นทดสอบต่อที่หักล้างได้:** เลือก free minimally coupled scalar Hadamard หนึ่ง class ก่อน chronology horizon. ยืนยัน \(C^\infty\) sampler ตาม timelike geodesic ในผนังที่เกิดแล้วเฉพาะที่แต่ยังไม่มีวง และระบุ globally hyperbolic sampling domain. ใช้ absolute curved-spacetime QEI กับ normalization/renormalization เดียวกับ Einstein source; เทียบ \(\int g^2(T_{\rm required}-T_{\rm classical})(K,K)\,d\tau\) กับ lower bound พร้อม curvature และ numerical error. ผลต่ำกว่าขอบเกินความคลาดเคลื่อนตัด **profile–source pair**; ผ่านไม่สร้างคำตอบ. Everett–Roman §6 มี short-sampling estimate ของสถานะสถิตอยู่แล้ว; เป้าหมายถัดไปคือ curved bound ในช่วงก่อตัวที่กำหนดจริง ไม่ใช้ขอบล่างทั่วไปของ finite null-line average. [Fewster–Smith](https://arxiv.org/abs/gr-qc/0702056v3) · [Fewster–Roman](https://arxiv.org/abs/gr-qc/0209036v2). ไม่ใช้ QEI พิสูจน์ข้อห้ามนอก class หรือแทนการทดสอบการเลือกบิตทั้งสองโดยไม่คัดผล.

[ตัวตรวจ](../../research-mission/current-drive-verification/krasnikov_gate.py) · [ข้อมูลตัวเลข](../../research-mission/current-drive-verification/krasnikov-results.json) · [Research notes](../../research-mission/current-drive-verification/PRIMARY_SOURCES.md).
