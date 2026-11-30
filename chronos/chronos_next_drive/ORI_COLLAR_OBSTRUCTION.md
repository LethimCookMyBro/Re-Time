# Ori: ทำไมเปลี่ยนเป็นปลอก FLRW ความโค้งลบแล้วยังกักแสง

**ผลเชิงคณิตศาสตร์สำหรับรอยต่อที่ระบุ:** ต่อแกนเดิมของ [Ori 2007](https://doi.org/10.1103/PhysRevD.76.044002) ผ่านท่อทอรัสแบบวงกลมไปยัง FLRW แบบเปิดและกำลังยุบตัว ด้วยฝุ่นไม่ติดลบและ \(K=Hh\) ไม่ให้ทรงกลมครอบท่อที่หลุดจาก trapping ตั้งแต่ต้น การผ่อน \(K\) ให้ diagonal และแปรตามรัศมีเท่านั้นก็ยังไม่เปิดทางภายใต้ DEC. ต่างจาก [ผล LTB รอบก่อน](ORI_LTB_SHIELD.md) นี่เป็นข้อจำกัดตั้งแต่ขั้นแก้ **ข้อมูลตั้งต้น** ไม่ได้ใช้การวิวัฒน์แบบทรงกลมหรืออาศัยผลลัพธ์จากการสุ่มพารามิเตอร์

## 1. อสมการรอยต่อ

สมมติ \(G=c=1\), ใช้ convention ของ Ori ว่า \(K=Hh\) มี \(H>0\) ในการยุบตัว. บน \(T^2\times[s_0,s_1]\) ให้
\[
h=ds^2+F(s)^2d\varphi^2+L(s,\varphi)^2d\phi^2,\quad F,L>0.
\]
\(s\) เป็นระยะทางจริง; อนุญาตให้ค่าศูนย์พิกัดฝั่งปลายเลื่อนได้ แต่ first และ second fundamental forms ของรอยต่อต้องตรงกันโดยไม่มี thin shell. ที่ขอบแกน \(r_0=3\mu,\ H=1/(\sqrt3r_0),\ F=r_0\sinh(s/r_0), L=L_0,\ s_0/r_0>\operatorname{arcosh}2\) ตามเกณฑ์ protected core ใน [§III.3](https://arxiv.org/html/gr-qc/0701024v3#S3.SS3).

Hamiltonian constraint สำหรับฝุ่นที่พักบนผิวตั้งต้นให้ \(16\pi\rho={}^{(3)}R+6H^2\ge0\). สำหรับ metric ข้างต้น
\[
{}^{(3)}R=-2\left[\frac{F''}{F}+\frac{L_{ss}+(F'/F)L_s+L_{\varphi\varphi}/F^2}{L}\right].
\]
คูณด้วย \(L\) แล้วอินทิเกรตรอบ \(\varphi\) ตัดอนุพันธ์เชิงมุมได้พอดี กำหนด \(a=F'/F,\ b=\bar L'/\bar L,\ p=(\ln F\bar L)'=a+b\), ซึ่ง \(p\) เป็น mean curvature เฉลี่ยตามพื้นที่ของใบทอรัส. ได้
\[
p'+\frac34p^2+\frac14(a-b)^2\le3H^2.
\]
ที่แกน \(p_0=\coth(s_0/r_0)/r_0<2H\); คูณอสมการของ \(p-2H\) ด้วย integrating factor ให้ \(p<2H\) ตลอดความกว้างจำกัด ไม่ขึ้นกับรูปของ \(L(s,\varphi)\) หรือการปรับ \(L_0\).

## 2. รูปทรงของปลอกทำให้เงื่อนไขสองข้อขัดกัน

สมมติรอยต่อฝั่ง FLRW เป็นท่อวงกลมรัศมีจีโอเดสิก \(u\) ในอวกาศความโค้ง \(-\kappa^2\), \(\kappa^2=H^2(1-\alpha)\), \(\alpha=\rho/\rho_{\rm flat}\), โดยศูนย์ใน meridional plane ห่างแกนหมุน \(\ell>u\) เพื่อคงท่อฝังตัวไม่ชนแกน. ใน polar chart ของ plane นี้ \(F=\sinh(\kappa u)/\kappa\) และ
\[
L=\kappa^{-1}\big[\sinh(\kappa\ell)\cosh(\kappa u)
   +\cosh(\kappa\ell)\sinh(\kappa u)\cos\varphi\big].
\]
ดังนั้น \(p_{\rm seam}=2\kappa\coth(2\kappa u)\); การ match ต้องมี \(\alpha>\operatorname{sech}^2(2\kappa u)\). ทรงกลมกลมใดที่ครอบท่อมีรัศมีจีโอเดสิก \(d\ge\ell+u>2u\) เพราะบนวงนอกสุดมีจุด antipodal ห่างกัน \(2(\ell+u)\), ใช้ได้แม้ศูนย์กลางทรงกลมไม่อยู่บนแกน. ดังนั้น areal radius \(R_{\rm sph}\ge\sinh[\kappa(\ell+u)]/\kappa\). เงื่อนไข untrapped ต้องการ \(\alpha<\operatorname{sech}^2(\kappa d)\) ซึ่ง **ขัดกัน**. เขียนอีกแบบได้
\[
\frac{2M}{R_{\rm sph}}>
\left[\frac{\sinh(\kappa(\ell+u))}{\sinh(2\kappa u)}\right]^2>1.
\]
ตัวอย่าง \(\kappa u=1,\ \ell/u=1.25\) ต้องให้ \(\alpha>0.07065\) เพื่อ match แต่ \(\alpha<0.04347\) เพื่อ untrap; \(2M/R_{\rm sph}>1.6730\). ลิมิตปลอกแบนให้ \(p_{\rm seam}=1/u<2H\) และ \(d>2u>1/H\), จึงกักแสงเช่นกัน. ปลอกสุญญากาศ \(\kappa=H\) ตกเงื่อนไขที่รอยต่อเลย; อีกทางหนึ่ง หากมี germ \(H^3_{-H^2}\) เรียบบนทรงกลมที่ครอบทั้งหมดและเติม exact AH end มวลศูนย์ได้ ความแข็งตัวของ [Chruściel–Herzlich](https://arxiv.org/abs/math/0110035) ขัดกับ sectional curvatures \((-3H^2,0,0)\) ของแกน (ใช้ theorem เฉพาะสมมติฐาน complete spin และ scalar bound). ไม่ใช้ PMT เพื่อตั้งค่าขอบล่างมวลกรณี \(\rho>0\)

**ผ่อน \(K\) ตามรัศมียังไม่พอ:** ในกรอบ orthonormal ของท่อให้ \(K=\mathrm{diag}(k_n(s),k_1(s),k_2(s))\), \(t=k_1+k_2,\ \delta=p-t\). Momentum constraint ให้ค่าเฉลี่ย \(8\pi J_n=-t'+k_np-ak_1-bk_2\) (sign ของ \(J\) ไม่กระทบ DEC). Hamiltonian constraint ให้ \(\langle16\pi\rho\rangle=-2(p'+a^2+b^2+ab)+2k_nt+2k_1k_2\). ใช้ \(\rho\ge|J_n|\), Jensen, และ \(-|x|\le-x\) ได้
\[
\delta'\le-\operatorname{tr}K\,\delta-
\big[(a-k_1)^2+(b-k_2)^2+(a-k_1)(b-k_2)\big].
\]
วงเล็บไม่ติดลบ ดังนั้น \(\delta_0<0\) คง \(\delta<0\). ที่ FLRW seam \(t=2H_{\rm out}\) และข้อสรุปใช้กับ \(H_{\rm out}\) แม้ต่างจากในแกน. นี่ไม่ได้ครอบคลุม \(K\) แบบขึ้นกับมุมหรือมีองค์ประกอบนอกแนวทแยง

## 3. ข้อจำกัดไม่ใช่ข้อห้ามทั่วไป และมีตัวแยกสำหรับแนวถัดไป

ใน Gaussian torus foliation ทั่วไป \(h=ds^2+g_s\), ให้ \(m=\operatorname{tr}II,\ \sigma=II-(m/2)g_s,\ p=\langle m\rangle\). Gauss–Bonnet และอนุพันธ์ของค่าเฉลี่ยพื้นที่ให้เอกลักษณ์ (กรณี \(K=Hh\))
\[
p'=3H^2-\tfrac34p^2+\tfrac14\operatorname{Var}(m)
-\tfrac12\langle|\sigma|^2\rangle-\tfrac12\langle{}^{(3)}R+6H^2\rangle .
\]
การข้าม \(p=2H\) ต้องมีความแปรผันตามมุมชนะ shear และ density term เมื่อสะสมตามระยะทาง. นี่ไม่ใช่ช่องสมมติลอย ๆ: local \(g_s=e^{2u}\delta_{T^2}\), \(u=s v+\frac{s^2}{2}[\frac32(H^2-v^2)-\epsilon^2/8]\), \(v=H+\epsilon\cos\varphi\), ให้ที่ \(s=0\) มี \({}^{(3)}R+6H^2=\epsilon^2/2>0\) และ \(p'=\epsilon^2/4>0\) จาก \(p=2H\). ความต่อเนื่องให้ local positive-dust band แต่ไม่ใช่ global match หรือทอรัสหลุดกักทุกจุด. ผลทอรัส pointwise ยังถูกจำกัดด้วย [Räde Thm. 2.15](https://arxiv.org/html/2104.10120v4): torical band ที่มี scalar bound นี้และขอบตรงข้าม mean-curvature barriers แตะค่าขีดจะบังคับ rigid horospherical case; ไม่ใช้ theorem นี้แทนเกณฑ์ทรงกลม. หากได้ทรงกลมนอกที่ไม่ trapped ใน ansatz อื่น ให้ตรวจ MOTS จาก [Andersson–Metzger](https://doi.org/10.1007/s00220-008-0723-y) และตามแสงจริง แทนการนับ \(2M/R<1\) เป็นหลักฐานการหนี

ตัวเทียบอิสระ: open dust FLRW ล้วนที่ต่อทรงกลมนอกกับ Schwarzschild มี \(\dot a^2=H^2(1-\alpha+\alpha/a)\), \(a=1\) เริ่มต้น. ที่ผิวนอกพิกัด \(\chi_o\) ตัด \(R=2M\) เมื่อ \(a_H=\alpha\sinh^2\chi_o/(1-\alpha)\); conformal time ที่เหลือคือ \(2[\operatorname{arcosh}(1/\sqrt\alpha)-\chi_o]\). ต้องมากกว่าระยะ \(\chi_o-\chi_i\) ต่อให้ยิงแสงตั้งแต่เริ่ม. ตัวอย่าง \(\alpha=.10, \chi_i=.5,\chi_o=1.5\) เริ่ม untrapped แต่เหลือเพียง \(0.637\) สำหรับเที่ยว \(1.0\). นี่ไม่ใช่แบบจำลองต่อแกน Ori สำเร็จ

ขอบของผล: ใช้กับข้อมูลตั้งต้นของสถาปัตยกรรมวงกลมนี้ ไม่บอก event horizon ของทุก extension. การลองถัดไปต้องเลิกสมมติอย่างน้อยหนึ่งข้อที่ใช้พิสูจน์ และผ่าน scalar/Einstein constraints พร้อมเงื่อนไขรอยต่อและเส้นทางถึงผู้รับเดิม.

[ซอร์ส](ori_collar.py) · [ผลดิบ](fermi_null_results.json) · [คลังเปเปอร์](../../PAPER/chronos-exit/README.md)

