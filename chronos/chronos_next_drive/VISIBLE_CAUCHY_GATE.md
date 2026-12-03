# CHRONOS-X · สิ่งที่ด่าน Cauchy horizon มองเห็นจากปลายเดิมให้จริง

**ผลที่แยกได้:** จากข้อมูลตั้งต้นเรียบหนึ่งปลายใน Einstein–null-dust มีนาฬิกาภายนอกข้ามขอบ \(D^+\) ของผิวเต็มใน proper time จำกัดจริง. ใน continuation มาตรฐานไม่เกิดการย้อนนาฬิกา. แต่การระบุผิวสองชุดแบบ Deutsch–Politzer *หลังขอบนี้* ใน exact Schwarzschild patch ให้เส้นทาง timelike กลับถึงนาฬิกาเดิมก่อนออกทั้งที่คงผิวเตรียม achronal เดิมและ local equations ทั้งสอง continuation. สิ่งที่เพิ่มมาคือ **การเลือก topology และการตัดขอบออก** ไม่ใช่ผลที่ Einstein evolution เลือกหรือสวิตช์ที่ควบคุมได้.

[แหล่งปฐมภูมิ](../../research-mission/visible-cauchy-gate-verification/PRIMARY_DISCOVERY.md) · [ผล](../../research-mission/visible-cauchy-gate-verification/results.json) · [Verification](../../research-mission/visible-cauchy-gate-verification/VERIFICATION.txt)

## 1. One-ended smooth preparation และ actual loss of domain

ใช้ ingoing Vaidya \(ds^2=-F\,dv^2+2dv\,dr+r^2d\omega^2,\ F=1-2m(v)/r\), หน่วย \(G=c=L=1\), \(L\) คือช่วง intake ใน \(v\). กำหนด \(m(v)=M S(v)\) โดย \(S\) เป็น smooth step \(e^{-1/v}/[e^{-1/v}+e^{-1/(1-v)}]\) สำหรับ \(0<v<1\), ต่อด้วย 0 และ 1; \(M=.025L\) ใน benchmark. การแทนสมการ Einstein ให้ \(T_{vv}=m'(v)/(4\pi r^2)\) และองค์ประกอบอื่นศูนย์ใน regular chart (symbolic check ใช้ warped-product Ricci). \(m'\ge0\) และ null-dust stress ผ่าน NEC. ไม่ใช่ QEI หรือสสาร exotic.

เวลา \(T=v-r\) มี \(g^{-1}(dT,dT)=F-2=-1-2m/r<0\). ที่ \(T=T_0<0\) ใกล้ศูนย์กลาง \(v<0\) จึงเติม Minkowski center ได้เรียบ; metric อวกาศ \(h_{rr}=1+2m(T_0+r)/r\) และ Schwarzschild ที่ปลาย \(r\to\infty\) ให้ผิว complete, AF หนึ่งปลาย. ฝุ่นมี support บนผิวนี้ใน annulus finite. จุด \(r=v=0\) ไม่อยู่ใน standard regular continuation; \(48m^2/r^6\) ไม่จำกัดเมื่อเข้าใกล้จากทาง \(v>0,r\ll m^{1/3}\), **แต่ไม่อ้าง curvature blow-up ตามรังสีขอบ**. กลไก naked Vaidya สืบจากงาน [Joshi–Dwivedi](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.45.2147); ที่นี่ใช้ smooth onset และตัดสินที่สถานี finite โดยนิยาม \(D^+\) ของ continuation ที่กำหนด.

**รังสีจากปลายยุบตัว:** \(dr/dv=.5-m(v)/r\) สำหรับ outgoing null. ตั้ง \(c=1/4,\ \mu=2M<1/16\) ในหน่วย \(L\). สำหรับ \(v<.5\), เขียน \(y=(1-v)/v\ge1\), \(y-1/y\ge\log y\), จึง \(S(v)\le v\); สำหรับ \(v\ge.5\), \(S\le1\le2v\). ดังนั้น \(m(v)\le\mu v\). เริ่ม regular ray \(r_\rho(0)=\rho>0\). เส้น \(cv\) เป็น subsolution แบบ strict เพราะ \(.5-\mu/c>c\), ส่วน \(\rho+v/2\) เป็น upper. จาก scalar ODE comparison และ derivative bound ได้ limit \(r_H(v)=\lim_{\rho\downarrow0}r_\rho(v)\) สม่ำเสมอบนช่วง compact, \(cv\le r_H(v)\le v/2\). \(r_H>2m\) และเพิ่มตลอดจนถึง \(\mathcal I^+\) ปลายเดิม. รังสีนี้เริ่มที่ missing tip ในอดีต; ไม่สมมติว่าทุกทิศที่เข้าใกล้ tip เป็น regular.

**ทำไมสถานีข้าม \(H^+(\Sigma_0)\) จริงใน continuation นี้:** ทุก future causal path มี \(dv\ge0\); เมื่อ \(dv>0\) มี \(dr/dv\le .5-m/r\) (การเลี้ยวมุมทำให้ช้าลง), เมื่อ \(dv=0\) รัศมีไม่เพิ่ม. สำหรับ event \(v>0,r>r_H(v)\) มี outgoing solution ย้อนถึง \(r=\rho>0\) ณ \(v=0\), จาก monotone continuous shooting และ range \((r_H,\infty)\). เส้นอดีตอื่นจะอยู่ที่รัศมีไม่น้อยกว่าที่ \(v\) เดียวกัน. ถ้าไม่ชน \(\Sigma_0\), เส้นถูกจำกัดใน compact regular region โดย \(T\ge T_0\), \(v\le v_{\rm event}\), \(r\) ไม่ถึง singular axis เมื่อ \(v\ge0\); การที่ \(dT\) timelike ทำให้ past-inextendibility เป็นไปไม่ได้ใน region นั้น. ที่ \(r=r_H\) มี past-inextendible curve ถึง missing tip หลบ \(\Sigma_0\); ด้าน \(r<r_H\) ใช้ curve พยานเดิมแล้วตาม ingoing \(v=\mathrm{const}\). จึง \(r_H\) เป็นขอบ \(D^+\) ของข้อมูล **เต็มผิว** ใน standard continuation ไม่ใช่ขอบข้อมูลชิ้นนอกและไม่ใช่ event horizon. Station \(R>.5L\) ข้ามที่ \(v>1\) ขณะ \(F_R=1-2M/R>0\) และเป็น regular worldline, พร้อมอยู่ใน causal past ของ \(\mathcal I^+\) ปลายเดิม.

**ควบคุมลิมิตที่ tip:** สำหรับ \(v\le1/2\), \(m(v)\le M e^{2-1/v}\). ดังนั้น
\[
 0\le \epsilon/2-r_H(\epsilon)
 \le 4M e^2\int_0^\epsilon e^{-1/v}\frac{dv}{v}
 \le4M\,\epsilon e^{2-1/\epsilon}.
\]
ความต่างของรังสีขั้นแรกถูก amplify ไม่เกิน \(\exp(\int_0^1 m/(cv)^2\,dv)\le\exp(32M)\). แทนการเริ่มที่ singular point ด้วยสอง positive seeds; bound นี้รับรอง **initial-cut truncation** ต่างหากจาก RK4 discretization. Oracle อิสระเริ่มที่ศูนย์เวลาจริงด้วย \(r_\rho(0)>0\); \(r_\rho-r_H\) มี lower \(\rho\) และ upper \(\rho e^{32M}\). สำหรับ \(r_1=r_H(1)\) และ \(R>.5\),
\[
 v_H(R)=1+2(R-r_1)+4M\log[(R-2M)/(r_1-2M)],\qquad
 \tau_H=\int_{T_0+R}^{v_H(R)}\sqrt{F(v,R)}\,dv .
\]
ได้ \(r_1=.460106958148L,\ v_H(1)=2.163790482243L,\ \tau_H(1)=3.121692981849L\) ที่ \(T_0=-2L,R=L\).

## 2. ผลต่างระหว่าง loss of predictability และการย้อนถึงผู้รับ

**Continuation A (ไม่ตัด):** \(T=v-r\) temporal ทั่ว regular manifold. ต่อให้เครื่องรับออกจาก \(D^+(\Sigma_0)\) แล้ว ก็ไม่มี earlier same-clock causal return. Control: หลังออกจาก \(D^+\) ส่ง ingoing null จาก \(R=1\) ไป mirror \(r=.8\) ที่ \(v\) คงที่ แล้ว outgoing null กลับปลายเดิม; ตัดกันอีกทีภายหลัง \(\Delta\tau=+.412912101845L\). เส้นทั้งคู่ไม่แซง \(r_H\), จึงอยู่หลัง full-domain loss ตลอด. ไม่ได้จำลองกำลังส่ง/แอมพลิจูดรับ.

**Continuation B (กำหนด topology ภายนอก):** ใช้ \(x=r_*(r)=r+2M\log(r/(2M)-1)\), \(t=v-x\), late radial metric \(F(-dt^2+dx^2)\). ให้ \(u_H=v_H(R)-2x_R\), เลือก open bank \((A,B)\times S^2\) ที่ \(A<B<x_R\) บนผิว \(t=t_1,t_2=t_1+D\); ทั้งสองอยู่ใน \(v>1,u=t-x>u_H\). ตัดขอบ 2-sphere ทั้งสี่ออก. Cross-glue \(t_2^-\to t_1^+\) และ \(t_1^-\to t_2^+\) ด้วย Killing translation ที่ \(x,\theta,\phi\) คงที่. Regular points ยังใช้สมการเดิม: ผิวอยู่ใน vacuum และ map เป็น isometry ของสอง collar (ไม่มี surface layer บน bank ที่ใส่). การก่อรูปเชื่อมนี้ **ไม่ได้** ซ่อม excised edges หรืออธิบายโดย field law. ผิวตั้งต้นเดิมและหนึ่ง AF end คงอยู่; path จากผิว \(\Sigma_0\) ไม่ย้อนถึงผิวนั้น เพราะ \(T\) เพิ่มระหว่าง jumps และทั้งสอง bank มียอดค่าต่ำสุด \(T>T_0\). พยานอดีตของ earlier read ที่ \(x_R>B\) ลงตาม station ถึง \(r_H\) แล้วเข้า missing tip โดยไม่ตัด bank จึงยังอยู่นอก \(D^+\) ใน B ด้วย.

ส่งที่ \(t_I=t_2-\eta(x_R-x_m)\), \(x_m\in(A,B)\), \(\eta>1\). ขาไปเข้า bank บนที่ \(x_m\) แล้วโผล่ bank ล่างและกลับมาที่ \(t_R=t_1+\eta(x_R-x_m)\). ทั้งสองขามี tangent norm \(F(1-\eta^2)<0\) ใน parametrization \(|dx|=1\); มุมกลับทำให้เรียบได้เมื่อมี margin. ดังนั้น
\[
 \tau_R-\tau_I=\sqrt{F_R}\,[\,2\eta(x_R-x_m)-D\,] .
\]
ที่ \(x_R-x_m=.25L,\ \eta=1.2,\ D=1L\) ให้ **\(-.389871773792L\)**, อ่านที่ \(\tau_H+.584807660689L\); ทั้งส่งและรับอยู่หลัง \(D^+\). แขนออกไป \(\mathcal I^+\) จาก station ที่เพิ่มรัศมีหลบ banks ได้. Geometry นี้ไม่ใช่ compact device ที่สร้าง CTC จาก well-posed past, แม้ control ที่รันมีผิวเตรียม achronal.

**ขอบคมของ station ไม่ใช่ขอบการมี CTC ทั้ง manifold:** ให้ \(d=x_R-B>0\). ถ้าเส้น causal จาก station late ไปถึง station เดิมจะย้อนเวลา ต้องมี negative jump อย่างน้อยหนึ่งครั้ง. ก่อน negative jump แรก \(t\) ต้องถึง \(t_2^-\) ที่ \(x<B\), จึงออกไม่ช้ากว่า \(t_2-d\); positive jump ก่อนหน้าจะข้ามเป็น \(t_2^+\) แล้วไปไม่ถึง bank บนด้านล่างโดยไม่มี negative jump. หลัง negative jump สุดท้ายอยู่ที่ \(t_1^+,x<B\), กลับไม่ได้ก่อน \(t_1+d\). ทางกลับจาก \(r\le2M\) ไป banks/clock ที่ \(r>2M\) ใน late regular part เป็นไปไม่ได้; จึงใช้ \(dt\ge|dx|\) ได้กับทางที่กลับจริง. ทั้ง inequality เป็น strict เพราะผิวปลายที่ \(B\) ถูกตัด. แม้แทรกหลาย loops ก็ได้ infimum \(\sqrt{F_R}(2d-D)\); เข้าใกล้ได้จากหนึ่ง crossing เลือก \(x_m\to B\) และ \(\eta\to1^+\). เกณฑ์ **มี earlier return ที่สถานีคือ \(D>2d\)** ใน splice นี้; ภายใน bank อาจมี CTC แม้สถานีภายนอกยังกลับก่อนไม่ได้. ตัวอย่าง \(d=.15L\) ให้ infimum \(-.682275604137L\), ไม่ได้ใช้เป็นค่าที่มาถึงจริง.

นี่ไม่ขัดข้อจำกัดที่ quotient ทรงกลม \(g=g_2+r^2d\omega^2\): projected timelike loop ยัง timelike ใน \(g_2\); วงที่หดได้จะ lift เป็นวงใน simply connected time-oriented Lorentz surface ซึ่งเป็นไปไม่ได้ [Minguzzi–Sánchez, Theorem 3.55](https://arxiv.org/pdf/gr-qc/0609119#page=38). หลบ regular center ได้ด้วย perturbation ของ timelike path. จึงต้องให้ quotient loop มี topology ไม่หด; ปลายเดียวของข้อมูลไม่บังคับ topology ของ post-\(D^+\) surgery. Non-spherical region อาจไม่เข้าข้อพิสูจน์นี้แต่ยังต้องได้ \(\Delta\tau<0\) จริง.

## 3. ลองปรับ pulse โดยไม่เปลี่ยน ADM mass

ใช้เดียวกันทั้งกฎและมวลปลาย แต่ทดสอบ \(m_\pm=M S(v\pm .02B((v-.65)/.10))\), \(B(z)=e^{1-1/(1-z^2)}\) บน \(|z|<1\), อื่นเป็น 0. \(|B'|\le8/e<3\) จึง inner map เพิ่ม, \(m'\ge0\) และ \(m_\pm\le2Mv\) ยังจริง. \(m_+\ge m_-\) ให้ \(r_{H,+}\le r_{H,-}\); จากสมการ difference มี \(-\Delta r_1\ge2\int_0^1\Delta m\,dv\) และ \(\Delta v_H\ge4\int\Delta m\,dv\) ในหน่วย \(L=1\). Clock drag ระหว่าง intake ไม่เกิน \(\int\Delta m\,dv/(R\sqrt{F_R})\), จึง \(\Delta\tau_H\ge(4\sqrt{F_R}-1/(R\sqrt{F_R}))\int\Delta m\,dv>0\) สำหรับ \(R>.5\) ในหน่วยนี้. ที่ \(R=1\): ทดลองได้ \(\Delta\tau_H=.001367376117L\) เทียบขอบ \(.000594372714L\).

**ไม่ใช่การเลือกทีหลัง:** \(m\) คือ invariant Misner–Sharp mass, บน initial slice ความต่างอยู่ระหว่าง \(r=2.55L\) และ \(2.75L\) จาก \(v=T_0+r\); \(\delta h_{rr}=2\delta m/r\). จึงเปลี่ยนการเตรียมแล้ว แม้ต้นศูนย์กลางและ ADM mass ตรงกัน. การปรับนี้ไม่ได้เลือก continuation B และไม่ให้ผู้ส่งควบคุมผลอ่านย้อนหลัง.

## 4. คอขวดที่เหลือ

A/B เป็น **คนละ global continuation** แม้ข้อมูลตั้งต้นและ local field equation เดิมและการกลิ้งนาฬิกาภายนอกเหมือนกัน. ห้ามตีความการเลือก A/B เป็นบิตของผู้ส่ง. การอ้างผ่านต้องให้กฎทางกายภาพที่เลือกและทำให้โครงสร้างต่อมีเสถียรภาพจาก prep เดิม (ไม่ตัดขอบออกเอง), และทำนาย \(P(Y_\mathrm{early}\mid do(B=0),\mathcal P)\ne P(Y_\mathrm{early}\mid do(B=1),\mathcal P)\) บน **หนึ่ง** continuation โดยเก็บทุก trial. งาน nonspherical ที่ให้ trace ถึง horizon ยังไม่รับรองทั้งสองข้อ; ดู source matrix. ขั้นถัดไปคือหา candidate matching/exterior data ที่กำหนดมากกว่าการเลือก bank แล้วทดสอบแบบหนึ่งนาฬิกาและแยก topology, field regularity และ control law.

    python -X utf8 -B research-mission/visible-cauchy-gate-verification/replay.py --output replay.json
    uv run --offline --no-project --with numpy==2.2.6 --with scipy==1.15.3 --python 3.11 python -B research-mission/visible-cauchy-gate-verification/independent.py
