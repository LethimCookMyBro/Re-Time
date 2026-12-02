# CHRONOS-X · แรงถอยของปากประจุแม่เหล็ก: แหล่งจริง ขอบมวล และรอยต่อที่ยังขาด

**ข้อสรุป:** เมตริก Bonnor–Vaidya ที่ยังใช้มวลทรงกลมตามพิกัดเร่ง **ไม่ใช่** ปากประจุแม่เหล็กที่ขับด้วยไอเสียเป็นกลาง แม้ฟลักซ์รวมคงที่. เมตริกที่แก้แล้วของ Gürses–Sarıoğlu มีคำตอบ Einstein–Maxwell + ฝุ่นนัลล์ขาออกที่ไม่มีกระแสประจุและรักษา NEC ได้ แต่จ่ายมวล, ต้องส่งข้อมูล Maxwell แบบไดโพลเข้ารอยต่อ, และให้ความต่างอายุจากการเคลื่อนที่น้อยกว่าที่ต้องใช้ในขอบเขตคอใกล้ extremal ที่ทดสอบมาก. ผลเป็น **exact local exterior** + ขอบของกลไก recoil ในตัวควบคุมแบน ไม่ใช่การสร้างคอสองปากที่กำลังเร่ง.

## 1. ที่มาของแรงและการปิดสมการ

ใช้ \(G=c=1\), \(z=\cos\theta\), \(s^2=1-z^2\), \(u\) ป้ายเวลานัลล์ขาออก, \(A(u)\) ความเร่งแบบมีเครื่องหมายของเส้นโลกยอดกรวยใน auxiliary Minkowski metric. เขียน mass aspect เป็น \(m(u)+p(u)z\):
$$
ds^2=-H\,du^2-2\,du\,dr
 + r^2\left[\frac{(dz-A(1-z^2)du)^2}{1-z^2}
 +(1-z^2)d\phi^2\right],\qquad
H=1-2Arz-\frac{2(m+pz)}r+\frac{Q^2}{r^2}.
$$
ใน electric frame ใช้ \(F_e=(Q/r^2)du\wedge dr\) ก่อน. เนื่องจาก \(\sqrt{-g}=r^2\), \(g^{ur}=-1\), \(g^{rz}=-A(1-z^2)\), จึงได้ \(\nabla_\mu F_e^{\mu r}=2QAz/r^2\). เป็นกระแสที่ไม่เป็นศูนย์ตามมุม, แม้อินทิกรัลรอบทรงกลมเป็นศูนย์. การ dualize สนามแบบนี้ไปเป็นกรณีแม่เหล็กจะต้องใส่แหล่งใน \(dF\); การลดมวลอย่างเดียวลบเทอม Maxwell นี้ไม่ได้. [Hogan–Puetzfeld, Eqs. (3)–(7)](https://doi.org/10.1103/PhysRevD.103.044039).

เพิ่ม \(QA\,du\wedge dz\) ให้ \(F_e\). เทอมนี้ยกเลิก \(F_e^{zr}\) ที่ก่อ divergence, ไม่เปลี่ยน \(dF_e=0\). ตรวจทั้งสี่ Maxwell components และทุก Einstein component จาก metric โดยตรง. ใน \(G-8\pi T_{\mathrm{EM}}\), เทอม \(uz\) เหลือ \((p-2Q^2 A)/r^2\); pure outgoing null dust ต้องมี \(p=2Q^2A\). เมื่อใช้ค่านี้เทอมอื่นหายทั้งหมดนอกจาก \(uu\):
$$
F_m=-\star F_e=Q\,dz\wedge d\phi,\qquad
T^{\mathrm{dust}}=\rho\,du\otimes du,\qquad
4\pi r^2\rho=-m'+Bz+3Q^2 A^2(3z^2-1),\quad
B=3m A-2Q^2 A'.
$$
เลือก orientation ให้ \(F_m\) มีฟลักซ์ \(4\pi Q\); duality ใช้เฉพาะภาค Maxwell ที่ไม่มีแหล่ง ไม่ได้ dualize เฟอร์มิออนในคอ. ความหนาแน่น \(\propto r^{-2}\) อนุรักษ์ตาม affine outgoing generators \(\partial_r\); Maxwell และฝุ่นนัลล์แต่ละส่วนอยู่ในสมการอนุรักษ์นอกแกน. ส่วน \(m(u)\) เป็น mass aspect ของคำตอบนี้ ไม่ได้ใช้มวล Bondi รวมระบบสองปากแทน. ตรงตระกูล exact ที่ทราบแล้ว ไม่อ้างค้นพบเมตริกใหม่. [Gürses–Sarıoğlu (2002), Theorem 6 และ §5](https://doi.org/10.1088/0264-9381/19/16/302) · [ตัวตรวจเทนเซอร์](../../research-mission/recoil-drive-verification/derive_bv.py).

**ทำไมแก้สนามอย่างเดียวไม่ได้:** ถ้าคง \(p=0\), สนามที่ปิดแล้วเปลี่ยน transverse mixed stress. เมื่อหัก Maxwell ออก แหล่งสสารที่ต้องเติมมีรูป \(\mu\ell^2+2j\ell e_1\), \(j\ne0\) นอกแกนสำหรับ \(QA\ne0\), ใน coframe \(ds^2=-2\ell n+e_1^2+e_2^2\) ที่ \(\ell=du\). ทดสอบ null \(K\) โดยตั้ง \(\ell(K)=1,\ e_1(K)=x,\ e_2(K)=0,\ n(K)=x^2/2\); ได้ \(T(K,K)=\mu+2jx\) จึงติดลบได้ไม่ว่าจะเพิ่ม \(-m'\) เท่าใด. ยิ่งกว่านั้น ใน metric เดิม \(G_{rr}=0\); ถ้า Maxwell และสสารแยกกันรักษา NEC, Maxwell ต้อง aligned กับ \(\partial_r\). เขียนสนาม aligned เป็น \(E\ell\wedge n+B_m e_1\wedge e_2+\ell\wedge(P e_1+Y e_2)\). สัมประสิทธิ์ของ \(x^2+y^2\) ใน NEC ที่เหลือมีเครื่องหมายของ \(Q^2/r^4-(E^2+B_m^2)\). ข้อกำหนดฟลักซ์ \(4\pi Q\) จึงอิ่มตัวกับ \(|B_m|\le |Q|/r^2\), บังคับ \(B_m=Q/r^2,\ E=0\). เทอมเชิงเส้นบังคับ \(P=Y=0\), ย้อนกลับไปยังสนาม aligned ที่ต้องมีกระแสแม่เหล็ก. ตัดเฉพาะ **metric เดิม + flux เดิม + แหล่ง NEC แยกกัน** ไม่ใช่การตัดแบบมี dipole metric หรือภาคควอนตัม.

## 2. ขอบพลังงานของไอเสียบวก

ให้ \(L=-m'\), \(c=Q^2A^2\). ต้องให้ \(L+Bz+9cz^2-3c\ge0\) สำหรับทุก \(z\). จุดแย่สุดคือ \(z_*=\operatorname{clip}[-B/(18c),-1,1]\) เมื่อ \(c>0\). ดังนั้น
$$
L_{\min}=
\begin{cases}
3c+B^2/(36c),& |B|<18c,\\
|B|-6c,& |B|\ge18c .
\end{cases}
$$
ที่ \(Q=0\) ได้ \(L_{\min}=3m|A|\) ของ [Podolský (2011)](https://doi.org/10.1142/S0218271811018846); เมื่อ \(A=0\) แต่ \(A'\ne0\), ยังมีค่า \(2Q^2|A'|\). ปรับ \(A'\) ให้หัก dipole ที่เวลาหนึ่งได้ แต่ปลายพัลส์ก็ต้องจ่ายค่าปิด.

**ขอบสะสม:** ประเมินที่ \(z=-\mathrm{sgn}(A)/\sqrt3\) เพื่อตัด quadrupole. ได้ \(L/m\ge\sqrt3\,|A|-(2Q^2/\sqrt3)(|A|)'/m\). สำหรับพัลส์ที่ \(A=0\) ก่อนและหลัง, \(\int (|A|)'/m\,du=\int |A|m'/m^2\,du\le0\). การประเมินที่ \(z=-\mathrm{sgn}(A)\) ให้อีกขอบจาก \(6Q^2 A^2\). รวมกัน:
$$
\ln\frac{m_i}{m_f}\ \ge\
\max\!\left(\sqrt3,\ 3-6Q^2\frac{\max|A|}{m_f}\right)\!
 \int |A|\,du .
$$
การเร่งแล้วกลับตำแหน่งเดิม **ไม่** ทำให้ metric กลับสาขามวลเดิมอัตโนมัติ; ถ้าต้องการ \(m_f=m_i\) ทุกพัลส์ที่ไม่เป็นศูนย์ถูกตัดในตระกูลนี้. การนำพลังงานเข้าใหม่มีแหล่งอีกชุด ต้องแก้ต่างหาก.

## 3. ขอบของการพา clock lag มาทำเวลาวน

ใน **auxiliary flat** comparator, ให้ \(\mathbf w=\gamma\mathbf v/(\gamma+1)\). สำหรับปลายหยุดนิ่งและตำแหน่งอยู่ในลูกบอลรัศมี \(R_{\rm exc}\),
$$
\Delta_{\rm kin}=T-\tau=\int\mathbf w\cdot d\mathbf x
=-\int(\mathbf x-\mathbf x_c)\cdot d\mathbf w
\le \frac{R_{\rm exc}}2\int |A|\,du.
$$
บรรทัดท้ายตาม metric ของ velocity hyperboloid: \(|d\mathbf w|=(1-|\mathbf w|^2)d\mathcal A/2\). จึงใช้กับ repeated shuttles ได้ ไม่ได้ถือว่าการกลับตัวหนึ่งครั้งดีที่สุด. แยกขอบทั่วไปของ recoil แบบ point-body ใน flat frame (\(-m'\ge m|A|\) ถ้าแรงทั้งหมดมาจาก 4-momentum ขาออก future causal) ออกจากสัมประสิทธิ์เข้มกว่าของ exact charged dipole ansatz. แรงจากอีกปากหรือเครื่องภายนอกไม่อยู่ในขอบมวลท้องถิ่นนี้.

ที่ round cut คง \(r_c>|Q|\), \(\nabla_\mu r\nabla^\mu r=H\). ต้องมี \(H>0\) ทุกมุมจึงเป็น timelike. เมื่อ \(A=0\), \(m_i<(r_c^2+Q^2)/(2r_c)\). ที่ \(m\simeq |Q|\) และ \(\delta=r_c/|Q|-1\ll1\), ต้อง \(|A||Q|<\delta^2/6+O(\delta^3)\). หากกำหนด \(m_f\ge m_\star\), ใช้ค่าสูงสุดของ \(|A|\) ที่ \(m_\star\) และขอบ log จาก \(m_i\) เพื่อหาขอบ clock lag ของทั้งคลาส.

**ตัวเลข:** ใช้ \(Q=1,\ d/Q=10^4,\ \ell/d=8/\pi,\ r_c/Q=1.0063,\ R_{\rm exc}/d=1/4\), ตามลำดับขนาดของ [การจับคู่ RN–BR เดิม](RN_DIRAC_PORT.md). ใช้ \(m_\star=1-1/(2\ell^2)\) เป็น *เงื่อนไขการอยู่ในสาขาเป้าหมาย* จากการ matching ลำดับนำ [MMP, Eqs. (5.39)–(5.42)](https://arxiv.org/html/1807.04726v3#S5.SS3.SSS2), ไม่ใช้ทฤษฎีบทมวลล่างของพลวัตทั้งหมด. งบ \(\ln(m_i/m_f)\) ไม่เกิน \(1.97214\times10^{-5}\), จึงได้ \(\Delta_{\rm kin}/d < 8.218\times10^{-7}\). แม้ให้ clock lag นี้กลายเป็น shift ทั้งหมด และตั้งเวลาผ่านคอเป็นศูนย์ ก็ยังน้อยกว่าขาภายนอก \(0.96403\,d/c\) ใน **ตัวควบคุม flat เดิม** ประมาณ \(1.17\times10^6\) เท่า. นี่คัดทิ้งการใช้ **เฉพาะ** ความต่างอายุจากการเคลื่อนที่แบบจำกัดระยะในสาขานี้; ไม่ได้ตั้ง shift ให้ metric จริง, ไม่ได้จำกัด phase จาก gravitational redshift สะสมเมื่อใช้เวลานาน, และไม่ใช่ขอบของ reservoir ภายนอก.

สองตัวอย่างใช้ \(\eta(u)\propto\sin(2\pi u/U)\sin^4(\pi u/U)\), \(A=d\eta/du\), จัดระยะขาไป \(d/2\) และกลับจุดเดิม. แก้ \(m'=-(1+10^{-6})L_{\min}\). เคส \(|\eta|_{\max}=5\times10^{-7}\) ใช้ log มวล \(6.000006\times10^{-6}\) และมี lag \(1.867064\times10^{-7}d/c\); เคส \(10^{-6}\) ผ่าน mass floor ที่ \(u/U\simeq0.712736\), **ไม่ใช่** หลักฐานที่ว่าคอพัง ณ เวลานั้น. ทั้งคู่มี \(H>1.95\times10^{-5}\) ที่ cut ตลอดตามขอบ analytic. เวลาของพัลส์ใน auxiliary model ยาวมาก; การคงระยะและทรงคอระหว่างพัลส์ต่อแรงดึงจริงของอีกปากไม่ได้สมมติว่าเกิดขึ้น. [ผลดิบ](../../research-mission/recoil-drive-verification/drive-results.json).

## 4. สิ่งที่ต้องส่งให้คอจริง

ที่ cut คง \(r\) เลือกผู้สังเกต \(U=(\partial_u+A(1-z^2)\partial_z)/\sqrt H\), normal ชี้ออก \(N=g^{\mu r}\partial_\mu/\sqrt H\). ฝุ่นให้ \(T_{UN}=-\rho/H\); Maxwell wave เพิ่ม \(-Q^2 A^2(1-z^2)/(4\pi r^2H)\). Null projection \(T(U+N,U+N)=0\), อีกทิศเท่ากับ \(-4T_{UN}\ge0\). ดังนั้นแรงขับนี้ไม่ได้เพิ่ม negative radial opening; ไม่เอาค่าเฉลี่ยมุมไปใช้ในสมการ spherical focusing แทนเรขาคณิต dipole. อีกข้อที่ชี้ขาดคือ pullback \(\iota^*\star F_m=QA\,du\wedge dz\) ไม่เป็นศูนย์ที่ cut ขณะเร่ง แต่ด้านคอเก่าที่ตรึง monopole ให้ศูนย์. การเปลี่ยนชื่อเวลาหรือหมุนมุมไม่แก้ tensor mismatch; ต้องมี field/metric response หรือ surface source ที่นับแรงและพลังงานครบ.

**ลองเปลี่ยนรูปจุดตัดจริง:** บน \(r=R(u,z)\), เทอมไฟฟ้าที่ pullback มีสัมประสิทธิ์ \(Q(R_z/R^2+A)\). แก้ให้ศูนย์ได้ด้วย \(1/R=C(u)+A(u)z,\ C>|A|\) และพจน์ \(h_{uz}\) ก็หาย. หน้าตัด \(u\) คงที่มี Gaussian curvature \(C^2-A^2\) คงทั่วทั้งทรงกลม (เลือก \(C=\sqrt{R_0^{-2}+A^2}\) ให้พื้นที่คง \(4\pi R_0^2\)). แต่ฟลักซ์ต่อพื้นที่จริงคือ \(Q/R^2=Q(C+Az)^2\), ไม่สม่ำเสมอเมื่อ \(QA\ne0\). สำหรับ cut ที่ timelike ตรงนี้เป็น invariant ของสองฟอร์มที่ดึงกลับและเมตริกผิว ไม่ใช่เพียง \(\cos\theta\) ในพิกัดผิด. จึงลบความไม่ต่อเนื่องของ electric pullback ตัวเดียวได้ แต่ยังต่อกับ **คอ monopole ทรงกลมที่ไม่ได้ตอบสนอง** ไม่ได้. นี่เป็นตัวเลือกสำหรับ perturbation/deformed join, ไม่ได้ตัด cut อื่นที่แก้ทั้งสองฝั่ง.

**Next falsifier:** ใช้ dipole data นี้เป็น control ที่ปิด Maxwell และ Einstein แล้วด้านนอก; แก้ retarded \(l=1\) Maxwell/metric พร้อม \(l=0\) มวลที่เปลี่ยน จาก precursor เดียวกันผ่านทั้งสอง cut. ให้ [Burton–Osburn, App. C.1](https://arxiv.org/abs/2010.12984) เป็น RN benchmark; [Sadhukhan v2 §2.2](https://arxiv.org/html/2609.33511v2) แยก \(l=1\) ออกจากการแก้ \(l\ge2\). จากนั้นทดสอบตัวขับภายนอกขนาดจำกัดซึ่งไม่เสียมวลจากปากแบบเดียวกัน. วัด earliest arrival จากทั้งเส้นทางจริงที่นาฬิกาสถานีเดิมและให้ผลผิดพลาด; หากไม่มี geometry/state ที่ผ่านการจับคู่ ให้รายงานว่ายังไม่ทดสอบเวลาวนเต็ม ไม่ใช้ lag เป็นข้อยืนยันการรับบิต.

[แหล่งต้นฉบับ](../../research-mission/recoil-drive-verification/PRIMARY_SOURCES.md) · [คลัง PDF](../../PAPER/recoil-drive/MANIFEST.json) · [คำสั่ง/ผลตรวจ](../../research-mission/recoil-drive-verification/VERIFICATION.txt).
