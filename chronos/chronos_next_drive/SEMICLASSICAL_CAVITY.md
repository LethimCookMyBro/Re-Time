# CHRONOS-X · คอ Casimir สองปลายที่แก้ backreaction และเงื่อนไขผนังพร้อมกัน

**ผลบวกแบบมีเงื่อนไข:** มีคำตอบสถิตแบบสองปลายใน Einstein–Maxwell ทรงกลมที่เพิ่ม CFT สองมิติจริงในโพรงสะท้อน. แก้ตำแหน่งผนังจากความยาวเชิงแสงที่กำหนด Casimir เอง และจับคู่ทั้งสองผนังกับ RN ภายนอก. ที่ตัวอย่าง \(g/Q^2=.8\), ความเค้น **รวม** ของผนังผ่าน DEC (\(P/\sigma=.939014\)), พยานรังสีเดินทางข้ามทั้งสองผนังและให้ echo กลับถึงนาฬิกาเดิมหลัง \(56.7697634 Q\). นี่เป็นคำตอบของแบบจำลองลดมิติที่มีขอบเขตอุดมคติ ไม่ใช่การสร้างอุปกรณ์หรือการย้อนเวลา.

**ผลลบที่ชี้ทางวิจัย:** พิสูจน์ว่าผนังนิ่งเป็นกลางซึ่งจับคู่ RN ในชั้นนี้ผ่าน DEC ไม่ได้ถ้าครึ่งคอทั้งหมดอยู่ใน \(r\le2|Q|/\sqrt3\) และ \(r^2>g\). ฉะนั้นการย่อไปยังคอใกล้สุดขั้วใน weak-coupling limit แบบที่ระบุไม่คงตัวรับทางกายภาพ แม้สมการให้ flare-out อยู่.

## 1. แบบจำลองแหล่งและการปิดโพรง

ใช้ \(c_{\rm light}=\hbar=1\), ถือ \(Q\) เป็นความยาวประจุแบบ geometrized และ \(g=G c_\mathrm{CFT}/(12\pi)\) เป็นความยาวกำลังสอง. เนื้อในมาจาก spherical Einstein–Maxwell action ที่ fixed flux
\[
 S_{\rm loc}=\frac{1}{4G}\int\sqrt{-g_2}\,[r^2R_2+2(\nabla r)^2+2-2Q^2/r^2]\,d^2x+W_{\rm CFT}[g_2].
\]
เติม 2D CFT ที่ **ไม่ขึ้นกับ dilaton \(r\)** จึงให้ \(T_{ab}^{4D}=T_{ab}^{2D}/(4\pi r^2)\) และ \(p_\perp=0\) ใน bulk; tensor นี้อนุรักษ์ใน spherical bulk. ไม่ใช่การอ้างว่า 4D scalar s-wave จริงไม่มี dilaton coupling หรือ scattering potential. เทียบ [Arrechea et al. 2021](https://arxiv.org/abs/2102.03544), ซึ่งใช้ regularized Polyakov ใน Boulware state และพบคอที่ต่อไปยังปลาย singular ในกิ่ง subextremal ไม่ใช่โพรงมีผนังสองข้าง. [Maldacena–Milekhin–Popov](https://arxiv.org/html/1807.04726v3#S5.SS5) ใช้ fermions มีประจุใน 4D จาก Landau modes ตามวงเส้นสนาม ไม่ใช้กระจกชนิดนี้.

ให้ \(ds^2=-N(\ell)^2dt^2+d\ell^2+r(\ell)^2d\Omega^2,\ a=N'/N,\ b=r'\), เครื่องหมาย prime คือ proper distance ออกจากกลางคอในแต่ละครึ่ง. สนาม support อยู่เฉพาะ **โพรง** และ reflect แบบ Dirichlet ทั้งสองผนังในสถานะ ground state. ใน conformal coordinate \(dx=d\ell/N\), optical width จริงคือ \(D=2\int_0^{\ell_w}d\ell/N\). [Cardy](https://doi.org/10.1016/0550-3213(89)90521-X) ให้ strip spectrum; เมื่อ ground weight เป็นศูนย์จึงได้ \(t_+=t_-=-\pi c_\mathrm{CFT}/(48D^2)\). นี่เป็นความยาว strip ไม่ใช่สมการ Casimir ของวงกลมที่มีคาบ \(D\). นิยาม \(k=\pi/D,\ z=k/N\). รวม trace anomaly ของ conformal vacuum แล้ว
\[
 2Gp_2=-g(a^2+z^2),\qquad
 2G\rho_2=-g(a^2+z^2)+2g(a'+a^2).
\]
ผลไม่ได้กำหนดความดันตามรัศมีจากค่า flat Casimir อย่างเดียว.

ที่ \(\ell=0\) ตั้ง \(N_0=1,\ a=b=0\) ด้วย symmetry. ข้อจำกัด \(\ell\ell\) และสมการวิวัฒน์ตาม \(\ell\) เป็น
\[
 b^2+2rab+g(a^2+z^2)=1-Q^2/r^2,\qquad
 (r^2-g)a'=Q^2/r^2-2rab-r^2a^2-gz^2,\quad
 b'=ab+\frac gr(z^2-a'),\quad z'=-az.
\]
สมการเชิงมุมที่ใช้คือ \(a'+a^2+b'/r+ab/r=Q^2/r^4\). ข้อมูลกลางให้ \(g k^2=1-Q^2/r_0^2\), และเงื่อนไข \(b'_0>0\) เมื่อ \(r_0^2>g\) คือ
\[
 r_0>r_*=\sqrt{\frac{Q^2+\sqrt{Q^4+4gQ^2}}2}.
\]
ที่เท่ากันได้ exact constant-radius product \(r=r_*,N=\cosh(k\ell)\), \(k=|Q|/r_*^2\), ถึง phase ผนังเฉพาะ \(\ell\to\infty\). สำหรับกิ่ง flaring หา \(\ell_w\) จาก \(\int_0^{\ell_w}z\,d\ell=\pi/2\), ไม่ได้เลือก \(k\) กับ \(\ell_w\) อิสระเพื่อให้ DEC ผ่าน.

## 2. จับคู่ RN ทั้งสองด้านและขอบสำหรับผนังใกล้คอ

ที่ \(R=r(\ell_w)\), ให้ \(X=\sqrt{f_{\rm out}(R)}\), \(f_{\rm out}=1-2M_{\rm out}/r+Q^2/r^2\), \(S=1-Q^2/R^2\), \(a_o=(S-X^2)/(2RX)\). ตรง \(Q\) ในท้องถิ่นเพื่อไม่ต้องมีประจุบนผนัง (ประจุวัดด้วย normal ออกที่สองอนันต์ตรงข้ามกัน). ใช้ normal จากโพรงไปภายนอก; เรขาคณิตสมมาตรจึงได้สองผนังเหมือนกัน. [Israel](https://doi.org/10.1007/BF02710419) ให้
\[
 8\pi G\sigma=2(b-X)/R,\qquad 8\pi GP=a_o-a+(X-b)/R.
\]
เมื่อ \(0<X\le b\), \(R>Q\), และเลือก retained region ของ RN subextremal ภายนอกขอบฟ้า (จึง \(X\le1-|Q|/R\)), constraint ภายในให้ \(a_o(X=b)>a\), ดังนั้นเงื่อนไขล่าง \(P\ge-\sigma\) เป็นอัตโนมัติ. เงื่อนไขบน \(P\le\sigma\) ลดเป็น
\[
 \frac{S}{2X}+\frac52X\le R a+3b.
\]
ระบบหา maximum margin โดยเลือก \(X=\min(\sqrt{S/5},b,1-|Q|/R)\); แยกช่วงที่เป็นไปได้จากรากของ quadratic. ถ้า \(X=b\), \(\sigma=0\) แต่ stress jump ยังไม่เป็นศูนย์ จึงไม่รับเป็น DEC match. ตรวจ normal-force balance เพิ่ม คือ \([T_{\ell\ell}]=-\bar a\,\sigma + 2\bar b P/R\), โดย \([T_{\ell\ell}]\) มาจากความดัน CFT ที่สิ้นสุดที่ผนัง (Maxwell ด้าน normal หักกัน).

**ข้อห้ามในแถบรัศมีใกล้:** ตั้ง \(H=ra-2b\). ถ้า \(H\ge0\), constraint ให้ \(S\ge5b^2+g(a^2+z^2)\). ทางซ้ายของ DEC inequality ลดลงบน \(0<X\le b\), แต่ที่ \(X=b\) ก็ยังสูงกว่า \(Ra+3b\) ด้วย \(g(a^2+z^2)/(2b)>0\). หาก \(b\le0\) ก็ไม่สามารถมี \(\sigma\ge0\) ได้เลย. จาก ODE บนเซต \(H=0\) ได้
\[
 rH'=\frac{r^2+2g}{r^2-g}\left(2Q^2/r^2-1+(ra)^2/4\right)-2(1-Q^2/r^2)+(ra)^2 .
\]
สมการนี้เป็นบวกเมื่อ \(g>0,\ g<r^2\le4Q^2/3\): ตัวคูณหน้า \(>1\), วงเล็บแรก \(\ge1/2\), เทอมลบ \(\ge-1/2\). ที่ศูนย์กลาง \(H=0\), ดังนั้น \(H>0\) และกลับลงข้ามศูนย์ไม่ได้ตราบใดที่ geometry ยังอยู่ในแถบนี้. นี่คือข้อห้ามต่อ **ครึ่งคอที่อยู่ในแถบตลอด** และผนังนิ่งแบบที่ระบุ ไม่ใช่ข้อห้าม general weak gravity, ผนังมีประจุ หรือระบบไม่สมมาตรทั้งหมด.

**ลิมิต weak near-extremal ที่ทวนได้:** ตั้ง \(Q=1\), \(g\to0\) ที่ \(k>1\) คงที่. เขียน \(r=1+g u+\cdots\), และ \(x\) เป็น optical coordinate ในหน่วย \(Q\). ที่อันดับนำ \(N=\sec x\), \(a=\sin x\), ผนังอยู่ \(\theta=\pi/(2k)\), และ constraint ให้
\[
 u(x)=\tfrac12[k^2+(k^2-1)x\tan x],\qquad b=g u_x\cos x+O(g^2).
\]
ได้ \(R/|Q|\to1<2/\sqrt3\), \(Ra=O(1)\) แต่ \(b=O(g)\). ที่ \(k=1.2,\ g=10^{-5}\), ตัวเลข \((R-1)/g=1.79476\) เทียบกับ 1.79475 จากสมการนำ. ไม่ extrapolate ไปสู่ simultaneous cut \(\theta\to\pi/2\) โดยใช้อนุกรมนี้; ข้อห้ามแถบรัศมี exact ใช้ได้ถ้าคำตอบยังอยู่ในแถบจริง.

## 3. พยานสองปลายและรังสีแบบ operational

ที่ \(g=.8Q^2,\ r_0=1.24278543747|Q|\) (ตั้ง \(r_0=r_*+.01g/|Q|\)), ได้:

| ตัววัด | ค่าที่ตรวจ |
|---|---:|
| รัศมีผนัง \(R/|Q|\) | 1.95048359869 |
| \(X\) ที่เลือก (ในช่วง DEC [.33745,.43689]) | .38396497582 |
| \(M_{\rm out}/|Q|\), รัศมีขอบฟ้า RN ที่ถูกตัดทิ้ง / \(|Q|\) | 1.08780945860, 1.51597930600 |
| \(8\pi G|Q|\sigma,\ 8\pi G|Q|P\) | .13473890336, .12652174081 |
| เวลาข้ามโพรง บนนาฬิกาผนัง / \(|Q|\) | 14.4391787984 |
| round-trip echo ณ สถานีรัศมี \(3|Q|\), proper time / \(|Q|\) | 56.7697633990 |

ยึด \(t_\infty\) จาก RN clock at infinity; ต่อ lapse ทั้งสองผนังโดย \(dt_\infty=(N_w/X)dt\) และไม่มี time offset ทางกายภาพ. Test ray เป็น spectator ที่ไม่คัปปลิงกับ reflecting sector; สมมติผนังไม่สะท้อน spectator. เวลา one-way เป็น optical crossing \(D N_w/X=\pi/(z_w X)\) บวก \(2\int_R^{3|Q|}dr/f_{\rm out}\). Instantaneous reflection อีกปลายและกลับให้ echo ที่สถานีเดิมตามตัวเลขข้างต้น. การเดินทางผ่านจริงใน metric ของตัวแบบ แต่ทั้งสองปลายมีเวลาร่วม timelike \((g^{tt}<0)\); จุดรับอยู่ในอนาคต ไม่ใช่ past bit.

ตรวจสมการครบด้วย radial Raychaudhuri สำหรับ complete geodesic, normalize Killing energy \(E=1\):
\[
 \int T_{kk}d\lambda=-\frac1{4\pi G}\int (r_\lambda/r)^2d\lambda.
\]
รวม jumps ของผนังซึ่งแต่ละชั้นให้ \(+\sigma/X\), และ RN exterior Maxwell ให้ \(T_{kk}=0\) แต่ยังมี geometric term \(1/R\) ต่อข้าง. ในหน่วย \(8\pi G|Q|\), ANE จากโพรง \(-3.88393828546\), ผนังบวก \(+.70182913468\), รวม \(-3.18210915078\); คำนวณจาก geometry ตรงกันภายใน \(3.0\times10^{-12}\) ที่ proper step .0025. Normal-balance residual \(1.2\times10^{-15}\); constraint drift \(3.4\times10^{-14}\). ลด proper step .01→.005→.0025 และตรวจด้วยการแก้ใน optical phase 3,200 steps ได้ echo ตรงกันในหลักทศนิยมที่รายงาน. การแบ่งครึ่งช่วงพบ DEC sign change ที่ \(g/Q^2\simeq.74773\) เมื่อ \((r_0-r_*)|Q|/g=.01\); เป็น crossing ของ family นี้ ไม่ใช่ global minimum. การกวาด 63 จุดไม่ใช่หลักฐานว่าช่องที่ไม่กวาดไม่มีคำตอบ.

## 4. ช่องทางไปสู่กลไกจริงและเกณฑ์หยุด

กิ่งที่ได้เป็น strong backreaction ในโมเดลนี้: \(g/r_0^2=.518\). การเลือก \(c_\mathrm{CFT}\) ใหญ่โดยคง \(G c_\mathrm{CFT}\) อาจควบคุม loops บางส่วนของทฤษฎี 2D แต่ยังไม่ได้ให้ 4D material sector, scale separation, state fluctuations หรือ radial stability. Wall tensor ที่ผ่าน DEC คือ **renormalized total wall stress** ที่ Einstein junction ต้องการ. [Herzog–Huang–Jensen Eq. (5)](https://arxiv.org/abs/1510.00021) แสดง boundary Weyl anomaly; ยังไม่ได้แยก boundary quantum terms ออกจาก stress ของวัสดุหรือระบุ EOS ของมัน. ไม่มีคำอ้างว่ากระจกจริงให้ค่าที่ต้องการ.

ขั้นถัดไปให้แทน ideal mirror ด้วย scattering แบบ causal มี cutoff proper ที่ wall ตาม [Jaekel–Reynaud](https://doi.org/10.1051/jp1%3A1991216). คำนวณ vacuum pressure ใหม่ รวม outside polarization เมื่อสะท้อนไม่เต็ม และนับ surface self-energy ก่อนใช้ DEC ซ้ำ. หาก branch ที่ใช้งานได้ยังอยู่ ค่อยทดสอบเสถียรภาพและตัวขับเฉพาะจุดบนผนังหนึ่ง (รวมงานและแรง) ก่อนแก้นาฬิกากลับ; **ห้ามเลื่อนจุดศูนย์นาฬิกาแทนการขับทางกายภาพ**. โครงสร้างที่ตรวจได้ตอนนี้มีสอง asymptotic ends ไม่ใช่สองปากที่ยึดปลายไว้ใน exterior เดียวกัน.

Council: มุมอิสระสามด้านตรวจสมการและพยานคนละชุด, ข้อห้ามเชิงวิเคราะห์, และแหล่งงานเดิม/สมบัติผนัง; outsider/executor มาจาก main chat. ผู้ตรวจ anonymized อีกหนึ่งคนทวน factor จาก Dirichlet, inequality ทั้งสองด้าน และข้อจำกัดเรื่องผนังกับสถานะ; \(8\pi G|Q|(\sigma-P)\) ที่พยานนี้เหลือเพียง .008217. ไม่มีการอ้างโมเดลหลายตระกูลหรือความใหม่สมบูรณ์.

[โค้ด](semiclassical_cavity.py) · [ผลดิบ](semiclassical_cavity_results.json) · [เทสต์](test_semiclassical_cavity.py) · [PDF ต้นฉบับ](../../PAPER/semiclassical-cavity/manifest.json)
