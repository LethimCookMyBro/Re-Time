# FKZ finite core: ข้อจำกัดของแหล่งกำเนิดและการทดสอบพัลส์

**สถานะ:** ผลคณิตศาสตร์ในคลาสที่ระบุ + การคำนวณซ้ำได้ ยังไม่มีสสารที่สร้างเรขาคณิตนี้จริงหรือการส่งบิตย้อนอดีต กรณี **+13 s** เดิมเป็น temporal budget ของอีกแบบจำลอง ไม่ใช่ค่าจาก FKZ

## 1 · ข้อห้ามที่ไม่ขึ้นกับโปรไฟล์

ให้ \(D\) เป็นหน้าตัดรูปดิสก์เรียบ มีเมตริก \(h\) และพิกัดตามวงแหวน \(\phi\) คาบ \(2\pi\) สมมติว่าเมตริก static และ orthogonal มีรูป \(g=-N^2d(ct)^2+h+B^2d\phi^2\) โดย \(B,N>0\) ต่อเข้ากับ FKZ ที่ยังไม่ถูกขับแบบเรียบ ไม่มี thin shell บนขอบ ปลอกด้านนอกเป็น \(h=dR^2+4R^2d\theta^2\), \(B=a+R\cos(2\theta)\), \(N=1\), \(\theta\) คาบ \(2\pi\), \(0<R<a\) ใช้ Einstein GR สี่มิติ, \(\Lambda=0\) และ \(U=c^4/(8\pi G)\) นิยาม \(\rho=T_{\hat0\hat0}\)

Gauss–Bonnet ให้ \(\int_D K_h\,dA=2\pi-4\pi=-2\pi\) Hamiltonian constraint บน static slice ให้ \(\rho/U=K_h-\Delta_hB/B\) สำหรับ null vector ตามแนววงแหวน \(k=e_{\hat0}+e_{\hat\phi}\), การหักล้างของ gradient cross term ใน Ricci ของ warped metric ให้ \(T(k,k)/U=\Delta_h N/N-\Delta_h B/B\) จึงได้

\[
\int_D NB\,T(k,k)/U\,dA=\oint_{\partial D}(B\partial_nN-N\partial_nB)\,d\ell=0.
\]

ฟลักซ์ของ \(B\) เป็นศูนย์เพราะ \(\partial_n B=\cos(2\theta)\) และ \(d\ell=2R\,d\theta\) ถ้า WEC เป็นจริงทุกจุด จะได้ \(T(k,k)\ge0\) และอินทิกรัลข้างบนบังคับให้ \(T(k,k)=0\) ทุกจุด ดังนั้น

\[
\int_D\rho/U\,dA=-2\pi-\int_D\Delta_hN/N\,dA=-2\pi-\int_D|\nabla\ln N|^2\,dA<0,
\]

ขัดกับ WEC สำหรับ **ทุก \(0<R<a\)** ในคลาส static ที่ต่อกับ lapse คงที่นี้ ถ้า \(N=1\) สมมติ NEC เพียงอย่างเดียวก็ทำให้ \(\Delta B=0\); ค่าเฉลี่ยของ null Ricci สองทิศในระนาบหน้าตัดจึงเท่ากับ \(K_h\) และติดลบที่บางจุด ดังนั้นในคลาส **ultrastatic** แม้แต่ full NEC ก็ผ่านไม่ได้สำหรับทุก \(0<R<a\) ข้อห้ามนี้ไม่ใช่การประยุกต์กับ lapse ที่ถูกขับแล้ว; ฟลักซ์ขอบของ lapse ในกรณีนั้นไม่จำเป็นต้องเป็นศูนย์

**ตัวกรองสำหรับทางออกแบบพลวัต:** ถ้าคง spatial disk model เดิมไว้บน slice แต่อนุญาต extrinsic curvature \(\mathcal K\), constraint เพิ่ม \(\frac12[(\mathrm{tr}\,\mathcal K)^2-|\mathcal K|^2]\) ใน \(\rho/U\) ข้างต้น ใช้ \(|\mathcal K|^2\ge(\mathrm{tr}\,\mathcal K)^2/3\) และ
\(\oint\partial_n\ln B\,d\ell=4\pi(1-a/\sqrt{a^2-R^2})\) จะได้เงื่อนไขจำเป็นสำหรับ \(\rho\ge0\):

\[
\frac{1}{3}\int_D(\mathrm{tr}\,\mathcal K)^2\,dA\ge 2\pi+4\pi\left(1-\frac{a}{\sqrt{a^2-R^2}}\right)+\int_D|\nabla\ln B|^2\,dA.
\]

ดังนั้น maximal slice ไปไม่รอดที่ \(R/a\le\sqrt{5}/3\) สำหรับขอบเดิม และมี lower bound บน \(\sup_D|\mathrm{tr}\,\mathcal K|\) โดยหารด้วยพื้นที่หน้าตัด ผลนี้ไม่แก้ momentum constraint และไม่ใช่การวัดอายุเสถียรภาพ ไม่ตีความ \(\mathrm{tr}\,\mathcal K\) เป็น Hubble rate ของเครื่องมือหรือ scalar ที่ไม่ขึ้นกับ slicing

## 2 · แกนเรียบตัวอย่างและพลังงานที่ต้องจ่าย

ใช้ proper radius \(r=bx\), \(h=dr^2+f(r)^2d\theta^2\), \(f=b u(x)\) และให้ \(S\) เป็น smooth step \(e^{-1/t}/(e^{-1/t}+e^{-1/(1-t)})\) บน \((0,1)\) ต่อค่าคงที่ด้านนอก ใช้ \(\zeta=S(5(x-.2))S(5(.8-x))\), \(u''=\kappa^2\zeta u,\ u(0)=0,\ u'(0)=1\), เลือก \(\kappa>0\) ให้ \(u'(1)=2\) มีรากเดียว: Volterra integral equation มี kernel บวกบนช่วงขับ ทำให้ \(u'(1)\) เพิ่มเคร่งครัดจาก 1 ถึงอนันต์เมื่อเพิ่ม \(\kappa\) ใช้ \(B=a+\tfrac12 f S(5(x-.7))\cos 2\theta\) เมื่อ \(b<a\) จะได้ \(B>0\) เพราะ \(f\le 2r\)

ที่แกน \(f=r,B=a\) จึงเรียบในพิกัด Cartesian ของหน้าตัด ที่ปลอก \(f'=2\) ให้ \(R=f/2=r-\mathrm{const}\), \(B=a+R\cos 2\theta\) ตรงกับ FKZ ทุกอนุพันธ์ ใน orthonormal frame ให้ \(Q=\mathrm{Hess}_h B/B\), \(K_h=-f''/f\); ได้ \(G_{\hat0\hat0}=K_h-\mathrm{tr}Q,\ G_{ab}=(\mathrm{tr}Q)\delta_{ab}-Q_{ab},\ G_{\hat\phi\hat\phi}=-K_h\) และ \(\mathrm{Riem}^2=4K_h^2+4\lVert Q\rVert^2\) นิยามแหล่งย้อนจาก Einstein tensor ทำให้อนุรักษ์ตาม Bianchi แต่ไม่ได้ระบุ action หรือ state

\[
E=\int\rho\,dV=-4\pi^2Ua=-\frac{\pi a c^4}{2G}.
\]

เพราะ angular mean ของ \(B\) เท่ากับ \(a\), \(\int_D\Delta B=0\) และ \(\int K_h\,dA=-2\pi\) ที่ \(a=1\) m, \(b=1\) cm ได้ประมาณ **\(-1.9011\times10^{44}\) J** ซึ่งเป็น proper-volume integral ไม่ใช่ ADM mass การลด \(b\) ไม่ลดพลังงานรวมของตระกูลนี้ สำหรับ seed สองปลาย เลือก radial null geodesic ผ่านแกนในทิศ \(\theta=\pi/4,5\pi/4\), \(\phi\) คงที่ เลียบเส้นที่ \(B=a\) และ \(Q_{rr}=0\); \(d(ct)/d\lambda=1\) ได้ \(\int T(k,k)d\lambda=-2U\kappa^2\int_0^1\zeta(x)dx/b<0\) โดยไม่ต้องสมมติว่า geodesic นี้ achronal

### QEI เฉพาะสนามและสถานะที่ระบุ

แถบ \(.4<x<.6\) มี \(B=a,K_h=-k^2,\ k=\kappa/b\) จึง **locally** isometric กับ \(\mathbb R^{1,1}\times H_k^2\) ที่นาฬิกา \(x=.5\) ใช้ causal diamond ครึ่งความยาวเวลา \(\beta b=.09b\): จนถึงขอบแถบต้องเดินทาง \(.1b\), distance ในทิศ \(\theta\) สำหรับการวนรอบยาวกว่า \(2\pi(.4b)\), และวง \(\phi\) ยาว \(2\pi a\) จึงเลือกลับ common diamond อยู่ใน chart ที่ไม่พันวงได้ สถานะอ้างอิงเป็น **ground state ของ product** ที่จำกัดใน diamond ไม่ใช่การตั้ง ground state ทั้ง cap

สำหรับ minimally coupled massless free scalar, density ของ \(H_k^2\) คือ \(q\tanh(\pi q/k)\,dq/(2\pi)\), mode frequency \(\omega^2=p^2+q^2+k^2/4\) โดย \(p\) ตามแนววงแหวนที่ unwrap ใน product ความเป็นเนื้อเดียวทำให้ผลรวมของอนุพันธ์เชิงพื้นที่ใน point-split energy มี spectral weight ตาม eigenvalue การแทน \(\tanh\) ด้วย 1 ให้ cost ไม่เกิน massive Minkowski (\(m=k/2\)); ที่ความถี่เท่ากัน \(\omega^2\sqrt{\omega^2-m^2}\mathbf1_{\omega\ge m}\le\omega^3\) จึงเทียบกับ massless Minkowski difference cost ได้ ตาม [Camporesi–Higuchi](https://doi.org/10.1063/1.530850), [Fewster](https://arxiv.org/abs/gr-qc/9910060) และ [Fewster–Pfenning](https://arxiv.org/abs/math-ph/0602042)

เขียน \(E_{\rm ref}=\langle T_{\hat0\hat0}\rangle_{\rm product,ren}\) ใน convention เดียวกับสมการโน้มถ่วง แล้ว \(\langle\rho\rangle_{g^2}\ge E_{\rm ref}-Q_{\rm flat}\), \(Q_{\rm flat}=(\hbar c/16\pi^2)\|g''\|^2/\|g\|^2\), อนุพันธ์ตาม \(ct\) ใช้ \(g=(1-(ct/(\beta b))^2)^3_+\) (ลิมิตใน \(H^2\) ของ smooth compact samplers ภายในแถบ) ได้ ratio \(42.9/(\beta b)^4\) ที่ \(b=1\) cm ต้องการ \(\rho\simeq-2.183\times10^{47}\) J/m³ เทียบกับ **difference** cost ไม่เกิน \(1.309\times10^{-14}\) J/m³ ถ้าตั้งเงื่อนไข \(E_{\rm ref}\ge -C_{\rm ref}\hbar c k^4\) ต่อสนาม จะได้ \(N\ge Uk^2/(Q_{\rm flat}+C_{\rm ref}\hbar c k^4)\); ค่าตัวอย่างใน JSON ใช้ \(C_{\rm ref}=1\) เป็นสมมติฐาน ไม่ใช่ผล renormalization หรือการรับรอง many-species EFT การตัดสิน semiclassical ใช้ \(E_{\rm ref}\) ที่คำนวณจากสเกลและ counterterms ที่ระบุ หรือ [absolute QEI ของ Fewster–Smith](https://arxiv.org/abs/gr-qc/0702056) ไม่แทนค่าพลังงาน curved vacuum ด้วย 0

## 3 · สองการทดสอบที่ยังต่อเข้าด้วยกันไม่ได้

**พัลส์ Maxwell retarded บน seed ที่ยังไม่ shifted:** ใช้ \(a=c=\mu_0=1\) เปิดพัลส์จากแหล่งรัศมี \(b_s=1/32\) ห่างจานด้าน A \(1/8\) ในพิกัดที่แกะรอยต่อให้แบน ให้ \(u\) เป็น radial scalar wave ที่มี \(u(0)=0,u_t(0)=g(r)\) เป็น smooth compact bump; หลังพ้นแหล่ง \(u=F(r-t)/r\) โดย \(F(s)=\tfrac12\int_{|s|}^{b_s}\sigma g(\sigma)d\sigma\) ตั้ง \(\mathbf A=\nabla u\times\mathbf p\) (\(\mathbf p\) ตั้งฉากกับแกน), \(\Phi=0\), เปิดแบบ retarded โดยคูณ \(u\) ด้วย smooth switch \(\chi\) จาก 0 ถึง 1 ระหว่าง \(-1/32\) ถึง 0 แหล่ง \(\mathbf J=\mu_0^{-1}\nabla\times[(\chi''u+2\chi'u_t)\mathbf p]\) จึงอนุรักษ์กับ \(\rho_{\rm charge}=0\), และรองรับจำกัดในเวลาและอวกาศ

ฝารับบน B รัศมี \(1/4\), มุม \(\pi/6\) มี causal domain ที่รัศมีฉายไม่เกิน \(7a/16\) ไม่แตะ core ในกรณีที่ทดสอบ และอยู่ใน flat matched collar เมื่อขาปากมีระยะพอ เทียบกรณีไม่เปิดแหล่งให้สนามเป็นศูนย์กับเปิดให้ \(E_y=-g(0)/(2D)\) ที่แกนเมื่อ front ถึง อินทิเกรต Poynting radial flux ตลอดพัลส์: พจน์ near field หักกันด้วย integration by parts เหลือ \(dE/d\Omega=\mu_0^{-1}|\mathbf n\times\mathbf p|^2\int (F'')^2 ds\); cap fraction \(=(32-15\sqrt3)/64=9.405059\%\) ของ post-source packet นี่เป็นฟลักซ์บน geometry ที่กำหนด ไม่ใช่ประสิทธิภาพ detector หรือค่าที่วัดจากฮาร์ดแวร์

**ลูปตามทางที่กำหนดบน one-end metric อีกตัว:** ให้ \(\omega\) เป็น closed 1-form period \(P\ne0\) รอบ handle ซึ่งเลือกให้เป็นศูนย์ใน exterior (ตัด exact part ใน exterior ที่ simply connected) และ \(g=-(d\sigma-\sigma\omega)^2+h_3\) โดย \(h_3\) คือเมตริกเชิงพื้นที่สามมิติ \(\sigma/c\) เป็น proper time บนนาฬิกาฐานที่อยู่ภายนอก สำหรับ loop parameter \(s\) เป็น arc length และ pace \(q>1\), \(\sigma'-\omega(C')\sigma=q\) ให้ \(\sigma_f=e^P(\sigma_i+qJ)\) โดย \(J=\int e^{-\int_0^s\omega(C')ds'}ds\) เมื่อ \(P<0\), \(\sigma_i>qJ/(e^{-P}-1)\) สามารถปิด CTC ด้วยการรอบนนาฬิกาฐานในทิศอนาคต ตัวอย่าง \(P=-0.1,L=100\) m, \(q=1.25\) ได้ \(\Delta\tau=-15.63\) ns ที่ \(\sigma_i=1300\) m; control \(P=0\) ได้ \(+416.96\) ns ไม่ใช่ free Maxwell geodesic หรือผลจาก actuator การเลือก cohomology ใน metric ล่วงหน้าไม่ได้กำหนดผลการทดลองหลังการเลือกบิต

## 4 · Prior Art, Council และการตัดสินใจ

| งานต้นฉบับ | สิ่งที่มีแล้ว | สิ่งที่รอบนี้แยกหรือเพิ่ม |
|---|---|---|
| [Gibbons–Volkov 2016](https://doi.org/10.1016/j.physletb.2016.07.012), [Frolov–Krtouš–Zelnikov 2023 §§II.D, IV](https://doi.org/10.1103/PhysRevD.108.024034) | negative-tension ring และ weak-field time shift, เสนอ smear ของขอบ | \(C^\infty\) collar matching, energy integral และข้อห้าม WEC/NEC ในคลาสที่ระบุ ซึ่งเข้มกว่า threshold ของ narrow static tube ใน [รายงานเดิม](PHYSICAL_ROUTE_GATES.md) |
| [Volkov 2026 v3 §IV](https://arxiv.org/html/2605.27600v3#S4), [Sarmiento-Alvarado–Bixano–Matos 2026 v2](https://arxiv.org/html/2602.19975v2) | regular phantom-scalar solution ในอีกตระกูล / ตัดขอบด้วย thin shell ในอีก geometry | ไม่ใช่แหล่งสสารที่ไม่ต้องใช้ phantom หรือ shell สำหรับ smooth FKZ collar; preprint finite-width [2609.26901](https://arxiv.org/abs/2609.26901) ถูกถอน ไม่นับเป็นหลักฐาน |
| [Maldacena–Milekhin–Popov](https://arxiv.org/html/1807.04726v3), [Kay–Radzikowski–Wald](https://arxiv.org/abs/gr-qc/9603012) | มี semiclassical long wormhole ที่ไม่ละเมิด causality / ข้อจำกัดของ scalar Hadamard state ที่ compactly generated Cauchy horizon | ไม่ย้าย stress ของ MMP ลง cap นี้ และไม่ถือว่าพบ compact generation หรือ shutdown จริงของ FKZ |

Council รอบนี้: 3 การวิเคราะห์อิสระ (เรขาคณิต/แหล่งสสาร/การส่งพัลส์) และ 1 ผู้ทวนอิสระที่ได้รับข้อโต้แย้งแบบไม่ลงชื่อ ไม่ได้ทดสอบความหลากหลายผู้ผลิตโมเดล ผู้ทวนขยายผลจากแค่ collar แคบเป็น **ทุก** \(R<a\) โดยใช้ azimuthal NEC; ฝ่าย QFT ย้ำว่าขาด \(E_{\rm ref}\) และฝ่าย transmission คัดค้านการเอาพัลส์จาก seed ไปนับร่วมกับลูปบน metric ที่ต่างกัน

| เส้นทาง | ความใหม่เบื้องต้น | ความสมเหตุสมผล | ทดสอบหักล้าง/โอกาสทำซ้ำ |
|---|---|---|---|
| Constraint ของแหล่งใน FKZ และช่องหนีแบบพลวัต | สูงสุดสำหรับโจทย์ย่อยนี้ ยังไม่อ้าง first | ทฤษฎีบทในคลาสจำกัด; สารจริงยังเปิด | สูง: หักล้างด้วย counterexample ที่ตรงทุกสมมติฐาน |
| Curved QEI พร้อมระบุ gravitational renormalization | ปานกลาง | ยังต้องคำนวณ absolute stress และเสถียรภาพ | ปานกลาง: ตั้งได้ทั้ง product benchmark และ absolute cross-check |
| เพิ่ม loop/ปรับ pulse บน geometry ที่สั่งไว้ | ต่ำในแง่การย้อนเวลาจริง | ผ่านเฉพาะ kinematics หรือ forward test-field | สูงสำหรับ replication แต่ไม่ตอบ physical realizability |

**การทดสอบที่เปลี่ยนข้อสรุป:** ตรวจ geometry แบบ dynamical ที่มีแรงขับและสมการสสารกำหนดเอง ตรวจทั้ง Hamiltonian และ momentum constraint ก่อนแล้วจึง trace front กลับนาฬิกาเดิม ถ้าเลือกทำทาง semiclassical ก่อน ให้คำนวณ \(E_{\rm ref}\) ใน renormalization ที่ระบุและเทียบทั้งทิศความดัน/ความผันผวนกับสิ่งที่แกนต้องรับ ไม่ปรับ time shift เพื่อกลบช่องว่างนั้น

ผลคำนวณ: [FKZ result JSON](results/fkz_finite_core.json). ทำซ้ำจากรากโปรเจกต์:

~~~powershell
python .\chronos\chronos_next_drive\fkz_finite_core.py --output .\chronos\results\fkz_finite_core.json
python -m unittest discover -s chronos/chronos_next_drive -p test_*.py
~~~

ใช้ RK4 1,000/2,000 ช่วงกับ analytic collar และ integral checks; ไม่มีการ evolve Einstein–matter แบบ coupled. ในรายงานนี้ validation หยุดตรง necessary conditions ไม่ใช่ failure time \(t_{\rm break}\) ของรูหนอน
