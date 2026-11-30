# CHRONOS-X · แหล่งสเกลาร์สองสนามที่แลกพลังงานกันเองบนภายนอก FGM

**คำถาม:** ผลต่างของเฟสที่ตัวรับยังอยู่หรือไม่ เมื่อเลิกป้อนสนามด้วย Dirichlet port ที่ซ่อนแรงตอบสนอง และให้ทั้งแหล่งกับคลื่นอ้างอิงวิวัฒน์จาก action เดียวกัน? การวัดในรอบนี้เป็น stress ของสสารที่สถานีจำกัด ไม่ใช่ timeshift ของแสง และไม่ได้คำนวณทางผ่านคอ

## 1. Action, reaction และการยกขึ้น cover

บน exact static electrovac dihole ของ [Emparan–Teo §3](https://arxiv.org/html/hep-th/0104206v3#S3) ที่เป็น seed สำหรับ [FGM](https://arxiv.org/html/1908.03273v2), เมตริกคือ
\(ds^2=-fdt^2+fn^2(d\rho^2+dz^2)+(\rho^2/f)d\varphi^2\).
ใช้สเกลาร์จริงเป็นกลางสองสนาม ไม่ขึ้นกับมุม \(\varphi\):
\[
S=-\int\sqrt{-g}\,[((\nabla\phi)^2+(\nabla\chi)^2)/2+V],\qquad
V=\tfrac12 m_\phi^2\phi^2+\tfrac12\mu^2(\chi+\gamma\phi^2)^2.
\]
\(m_\phi=.3,\mu=.8\) ในหน่วยมวล seed \(m=1\). ศักย์ไม่ติดลบและไม่มีค่าคัปปลิงขึ้นกับพิกัด; บริเวณปฏิสัมพันธ์เกิดจากการที่ข้อมูลสนามซ้อนกัน ไม่ใช้หน้าต่าง \(\gamma(x)\) ที่ทำให้เกิดแรงภายนอกที่ขาดบัญชี. รูปพจน์ cubic กับ quartic นี้ลดจาก singlet portal ของ [Jiang et al. (2019), Eq. (2.1)](https://doi.org/10.1007/JHEP02%282019%29031) ได้โดยเลือก coefficients ให้เป็นกำลังสอง; ไม่ได้เสนอศักย์ใหม่หรือระบุว่าเครื่องนี้ผลิตด้วย Higgs จริง.

ให้ \(W=\rho n^2,w=f W\). แต่ละสนาม \(u\) แก้
\[
 W u_{tt}=\partial_\rho(\rho u_\rho)+\partial_z(\rho u_z)-w V_u,\qquad
 V_\phi=m_\phi^2\phi+2\mu^2\gamma\phi(\chi+\gamma\phi^2),\
 V_\chi=\mu^2(\chi+\gamma\phi^2).
\]
ดังนั้น
\[
 \nabla_\mu T^{\mu\nu}
 =(\Box\phi-V_\phi)\nabla^\nu\phi+(\Box\chi-V_\chi)\nabla^\nu\chi=0,
 \qquad T_{kk}=(k\phi)^2+(k\chi)^2\ge0.
\]
นี่คือการอนุรักษ์ covariant ของ **เทนเซอร์เต็ม** บน seed ไม่ใช่แค่ energy ledger; ถ้าตรึง \(\chi\) หรือ \(\phi\) หลังเกิด overlap โดยไม่คิดแหล่งภายนอก เทอม Ward ของสนามที่ตรึงจะไม่หายโดยทั่วไป. สำหรับสเกลาร์ canonical และ \(V\ge0\), static observer เห็นพลังงานบวกและแต่ละสนามพร้อมส่วนศักย์ผ่าน DEC; เทอม cross ที่เป็นลบในบางสภาวะไม่ใช่พลังงานลบของเทนเซอร์รวม.

พลังงาน Killing ในกล่องภายนอกหนึ่งใบ:
\[
 E_K=2\pi\int\left[W(\phi_t^2+\chi_t^2)/2+
            \rho(|D\phi|^2+|D\chi|^2)/2+w V\right]\,d\rho\,dz .
\]
ให้ \(E_\phi\) รวมส่วน kinetic, spatial gradient และ \(m_\phi^2\phi^2/2\) เท่านั้น; ให้ \(E_{\chi+\mathrm{int}}=E_K-E_\phi\) รวมกำลังสองทั้งก้อน. แล้ว
\[
 \frac{dE_\phi}{dt}=-2\pi\int w\,2\mu^2\gamma\phi(\chi+\gamma\phi^2)\phi_t\,d\rho\,dz
                 =-\frac{dE_{\chi+\mathrm{int}}}{dt}.
\]
ที่ขอบกล่องสะท้อน สนามคงศูนย์จึงไม่มีงานผ่านขอบ แต่แรงที่ขอบสมมติไม่ได้กลายเป็น stress ของเครื่องจริง. ทั้งสองสนามในกล่องไม่มี wall/port ณ ตำแหน่งแหล่ง และ pressure/normal reaction ของปฏิสัมพันธ์อยู่ในเทนเซอร์แล้ว. ผลที่สถานีนำไปเทียบกล่องขยาย ไม่ใช้กับเวลาที่ reflection มีผลนอกช่วงที่ตรวจ.

ถ้า \(\gamma\) เป็น scalar คงที่ การยกไปยัง deck \(J\) ของ FGM ต้องให้ \(\chi\) **even**; \(\phi\) อาจเป็น even หรือ twisted-odd เพราะ \(\phi^2\) ไม่เปลี่ยน. ทั้งสองเครื่องหมายของ code เป็นคนละสาขาการทดลอง ไม่ใช่สองสำเนา \(J\) ของสาขาเดียวกัน. กฎแปลงนี้จำเป็นให้ \(V,T\) descend; โค้ดแก้เพียง exterior ตัวแทน ยังไม่ได้ต่อ collar หรือวิวัฒน์ field บน cover เต็ม. \(E_K>0\) เป็นงบของ exterior นี้ ไม่ใช่ผลรวม positive ของ Killing generator ที่ถูกกลับทิศบนสองแผ่น.

## 2. ข้อมูลตั้งต้น การวัด และสิ่งที่อาจหักล้าง

ห่อข้อมูลด้วย \(B=(1-[(\rho-10)/1.6]^2-[(z-z_0)/.95]^2)_+^4\). คลื่นอ้างอิง \(\phi=\epsilon B\) centered \(z_0=-4.8\) ตั้ง \(\dot\phi=-\phi_z/n\) ให้มุ่งไปทาง \(+z\); \(\chi=\pm\epsilon B\) centered \(z_0=-1.6\) และ \(\dot\chi=0\). \(\epsilon=.003,\gamma=18\) ใน run หลัก. Stress ตั้งต้นเหมือนกันทุกองค์ประกอบเพราะ support ของข้อมูลเต็มทั้งสองแยกกัน; แต่เครื่องหมาย \(\chi\) อยู่ในข้อมูลตั้งต้นอยู่แล้ว. ไม่มีการอ้างว่าทั้งสองสาขามีสถานะเต็มเดียวกันก่อนการตัดสินใจในอนาคต. เครื่องกำเนิดและการเตรียมเฟสในโลกจริงไม่อยู่ใน model นี้.

สถานีสถิต \((10,1.6)\) วัด \(\Delta\phi\) และ \(\Delta(T_{\mu\nu}u^\mu u^\nu)\) จากสนามสองตัวพร้อม gradient และศักย์เต็ม. รายงานแยก peak และ \(\int \sin^4[\pi(t-8)/4]\Delta\rho_{\rm obs}\,d\tau\) บน \(8<t<12\), \(d\tau=\sqrt f\,dt\). เกตนี้เป็นตัววัดเชิงตัวเลขของ waveform ในช่วงปลาย ไม่ใช่การทดสอบถอดบิตในห้องแล็บ. การอ่าน \(\phi\) ไม่ใช่ตัววัดแรงโน้มถ่วง เพราะมวลยังผลเปลี่ยนได้แม้ \(g\) ตรึง.

**แนวหน้า:** สมการผลต่างมี principal part \(\Box_g\) และเทอมอันดับศูนย์เป็น Hessian เฉลี่ยของ \(V\) ตามเส้นเชื่อมสองคำตอบ. Domain of dependence จึงตามกรวยแสง seed ไม่ตาม group delay ของพัลส์. นอกอนาคตของ code ข้อมูลเต็มตรงกัน; นอกอนาคตของ reference มี \(\phi=0\) และ \(\chi\) สองสาขาต่างกันได้เพียงเครื่องหมาย จึงให้ \(T\) เท่ากัน. ความต่าง stress เกิดได้ใน **ส่วนตัด** ของสองอนาคตเท่านั้น. เทสต์ zero บนขอบก่อนหน้าที่คำนวณจาก stencil เป็นการตรวจ implementation ไม่ใช่การวัด null front ของ continuum. ในภายนอกสถิตนี้ \(t\) เป็น time function อยู่แล้ว.

**อิสระจาก nonlinear run:** เขียน \(\phi_\pm=\phi_0\pm\gamma\phi_1+\cdots\), \(\chi_\pm=\pm\chi_0+\gamma\chi_1+\cdots\) และแก้ทั้ง tangent equations โดยให้ response initial data เป็นศูนย์:
\[
 (\Box_g-m_\phi^2)\phi_1=2\mu^2\phi_0\chi_0,\qquad
 (\Box_g-\mu^2)\chi_1=\mu^2\phi_0^2.
\]
อนุพันธ์ตัววัด stress รวม \(\mu^2\chi_0(\chi_1+\phi_0^2)\), ไม่ทิ้ง pump response หรือ mixed potential. สลับ \(\chi\mapsto-\chi,\ \gamma\mapsto-\gamma\) ทำให้ความต่างของตัววัดเป็นฟังก์ชันคี่ของ \(\gamma\); ที่ weak coupling \(\Delta\phi=O(\gamma\epsilon^2)\) และ \(\Delta T=O(\gamma\epsilon^3)\), แต่ positive added background load โดยทั่วไป \(O(\epsilon^2)\). ดังนั้นการลดความแรงเพื่อเก็บช่องเปิด FGM อาจทำให้สัดส่วน contrast ต่อโหลดลดลงด้วย. นี่คือ scaling ของ data family นี้ ไม่ใช่ bound สากลต่อทุก actuator.

## 3. หลักฐานเชิงตัวเลข

ที่กริด \(h=.025m\), พลังงานตั้งต้นทั้งสองสาขา \(0.003331200422m\). ตัวรับให้ peak \(|\Delta\phi|=1.80423877\times10^{-6}\), peak \(|\Delta\rho_{\rm obs}|=1.07399978\times10^{-8}\) และเกต proper-time แบบมีเครื่องหมาย \(-1.53638272\times10^{-9}\) ในหน่วยสนาม geometrized. เครื่องหมายลบหมายถึง **สาขา + มีค่าถ่วงน้ำหนักต่ำกว่า −** ไม่ใช่พลังงานจริงติดลบ.

| \(h/m\) | Proper-time gate \(\int g\,\Delta\rho_{\rm obs}\,d\tau\) | Max drift \(E_K/E_K(0)\) จากค่าเริ่มต้น | Max ตัวเศษ residual ในสมดุล **ผลต่าง** งาน–พลังงานของ \(\phi\) |
|---:|---:|---:|---:|
| .2 | \(-1.37574344\times10^{-9}\) | \(3.48\times10^{-3}\) | \(2.48\times10^{-8}\) |
| .1 | \(-1.49045780\times10^{-9}\) | \(9.10\times10^{-4}\) | \(7.73\times10^{-9}\) |
| .05 | \(-1.52039650\times10^{-9}\) | \(2.87\times10^{-4}\) | \(1.98\times10^{-9}\) |
| .025 | \(-1.53638272\times10^{-9}\) | \(7.22\times10^{-5}\) | \(4.99\times10^{-10}\) |

ใช้ symmetric spatial flux กับ velocity Verlet. ผลต่างงานสะสมของ \(\phi\) มากสุด \(9.4409\times10^{-7}m\) ที่เวลาที่ sample และเกี่ยวข้องกับการแลกพลังงานกับ sector \(\chi+\mathrm{int}\); residual ของ **ผลต่าง** ต่ำกว่าขนาดนั้น แต่ absolute energy drift ใหญ่กว่า net exchange เมื่อถึงเวลาสุดท้าย จึงไม่ใช้ผลต่างเล็กของ absolute energies เป็นหลักฐานแยก. ค่า diagonal \(V_{\phi\phi}\) ต่ำสุดที่ sample เท่ากับ \(.02088m^{-2}>0\); ไม่ใช่หลักฐานเสถียรภาพของ Hessian เต็ม หรือนอกช่วงที่รัน.

เกตขยับ 1.04% เมื่อเพิ่มความละเอียดจาก .05 เป็น .025 และ 0.0091% เมื่อขยายกล่อง .8 ที่กริด .1. แต่ pointwise \(\Delta\rho_{\rm obs}\) trace ยังเปลี่ยน 10.75% เทียบกับ peak fine trace ระหว่างสองกริดละเอียด ไม่อ้างว่า waveform ลู่เข้าแบบมี error bound. ที่ \(\gamma=1,h=.1\), nonlinear trace เทียบ tangent ที่ sample ให้ความคลาดเคลื่อนสูงสุดสัมพัทธ์ \(4.20\times10^{-6}\) สำหรับ \(\phi\) และ \(3.72\times10^{-6}\) สำหรับ \(\rho_{\rm obs}\). ปิด coupling หรือไม่ให้ reference ได้ zero contrast ทั้งคู่. ลด \(\epsilon\) ครึ่งหนึ่งให้พลังงานตั้งต้นประมาณ 1/4 และ gated contrast 0.12506 เท่า สอดคล้องกับ scaling กำลังสาม.

## 4. ตัดตัวเลือกควอนตัมหนึ่งแบบ: ปรับ stiffness สเกลาร์แล้วหวังผลอันดับหนึ่ง

ทดสอบกลไกที่เจาะจงได้ก่อนลงมือแก้ระบบเต็ม. ใน worldsheet approximation ของ [FGM §2, Eqs. (3), (8)–(18)](https://arxiv.org/html/1908.03273v2#S2) ให้ transverse modes \(X^I\) เป็น free massless fields บน cylinder vacuum ของ **bundle เดิม**. ใช้เฉพาะอนุพันธ์ใน sector ที่ chiral currents factorize และไม่มี zero-mode momentum/winding. บน worldsheet metric คงที่ สมมติการเปลี่ยนค่าสัมประสิทธิ์ kinetic แบบ isotropic และเล็ก \(s(\tau,\sigma)\) มี support เฉพาะที่. พจน์ควบคู่เชิงเส้นใน interaction picture เป็น
\[
 \delta S \ \propto\  \int s(x)\mathcal O(x)\,d^2x,
 \qquad \mathcal O(x)=\sum_I :J^I_+(x^+)J^I_-(x^-):,\quad J_\pm=\partial_\pm X.
\]
รูป current–current ของ Gaussian model เป็นงานเดิม ([Friedan–Konechny, App. A](https://doi.org/10.1007/JHEP09%282012%29113)). การคูณ kinetic term ทั้งก้อนไม่เหมือนเปลี่ยนเฉพาะ spatial stiffness ซึ่งเพิ่มพจน์ chiral กำลังสอง. นี่เป็น **test input** ของ worldsheet; ยังไม่มี action ของเครื่องเปลี่ยน stiffness หรือการรักษาสมดุลแรงของสตริง. ที่เหตุการณ์รับ \(y\) นอก support ของ \(s\), linear retarded response ของ \(T_{++}(y)\) มาจาก commutator. ใน cylinder free vacuum, \(T_{++}\) เป็นตัวดำเนินการ chiral และส่วน anomaly สำหรับ metric ตรึงเป็น c-number. ดังนั้น
\[
 \big\langle[T_{++}(y),\mathcal O(x)]\big\rangle
  =\sum_I\big\langle[T_{++}(y),J^I_+(x^+)]\big\rangle_+
                         \big\langle J^I_-(x^-)\big\rangle_-=0 .
\]
เหตุผลเดียวกันให้ศูนย์สำหรับ \(T_{--}\). ตรวจแบบ Wick ได้เช่นกัน: correlator มี current ฝั่งตรงข้ามเพียงหนึ่งตัว จึงไม่มี contraction. การทวีคูณด้วย Weyl/affine weights ภายนอก support ไม่ทำให้ nonlocal response ที่เป็นศูนย์กลายเป็นบวกหรือลบ. ดังนั้น **stiffness pulse แบบ isotropic นี้ไม่ให้ nonlocal first-order quantum null response** ภายใต้สมมติฐานข้างต้น; ใช้เป็น kill test ก่อนลงทุนแก้ metric. ข้อนี้ไม่ตัดอันดับสอง, state ที่มี chiral excitation/correlation, การคัปปลิงกับ \(T_{++}\) โดยตรง, geometric/Ward contact terms ใน support, หรือ metric/backreaction ที่เปลี่ยนเอง. หาก actuation สัมผัส generator ต้องคำนวณเทอมท้องถิ่นด้วย และยังสรุป ANE ทั้งเส้นไม่ได้จาก identity นี้. ผู้ตรวจเรขาคณิตทวนโดยอิสระว่า Casimir/anomaly คงที่ commute; shared zero mode ที่ผันผวน, การย้ายเหตุการณ์รับ, หรือ affine calibration ที่เปลี่ยนอยู่นอกข้อสรุป.

## 5. คำตัดสินและประตูถัดไป

แยกสามระดับ: (1) มีแหล่งสสารที่ปิดสมการและแสดง phase transfer หลังแนวหน้าได้ (2) จะเกิด metric หรือช่องเปิดต่างกันเท่าใด **ยังไม่ได้แก้** และ (3) การส่งบิตสู่อดีต **ยังไม่พบ**. ใน fixed-state leading FGM angular response, positive classical loading ไม่สามารถเพิ่มช่องเปิดเหนือกรณีไม่เติมแหล่ง. ความต่างของสองสาขาไม่ควรแทน negative RSET. การเพิ่มแอมพลิจูด canonical อย่างเดียวจึงไม่ใช่กลไกสร้างช่องใหม่.

ทางเลือกที่มีหลักฐานกายภาพกว่า เช่น [three-wave optical mixing (Armstrong et al., 1962)](https://doi.org/10.1103/PhysRev.127.1918), ใช้เป็นตัวเทียบการถ่ายเฟสได้ แต่เมื่อใช้เป็นแหล่งแรงโน้มถ่วงต้องนับตัวกลางและแรงปฏิกิริยาของอุปกรณ์ทั้งชุด. Council มีการวิเคราะห์อิสระสามมุม (เรขาคณิตและ Ward, literature/ทางเลือก, falsifiers) กับ outsider และ executor จาก main chat; ไม่ได้ใช้โมเดลต่างตระกูล. ประเด็นที่เห็นร่วมกันคือ **ความเค้นตั้งต้นเท่ากันไม่ใช่อดีตเต็มเหมือนกัน** และไม่ควรเปลี่ยน waveform ของแหล่งเป็นนาฬิกาที่เดินเร็วขึ้น. การตรวจแบบ anonymized โดย subagent อีกหนึ่งตัว (อ่านซอร์ส ไม่รัน) คัดค้านการเริ่มจาก stress–stress kernel อย่างเดียว: มันตอบต่อ metric ไม่ได้กำหนดปุ่มบิต จึงต้องระบุ state, boundary conditions และ operator ที่ปุ่มควบคู่ก่อน. ตัวตรวจยังพบว่าแหล่ง neutral axisymmetric นี้ไม่มี \(T_{a\varphi}\) หรือ EM current จึงป้อน axial torque solver เดิมตรง ๆ ไม่ได้.

ขั้นถัดไปให้หยุดปรับ canonical amplitude เป็นตัวแก้ chronology. ทดสอบ **การตอบสนองควอนตัมแบบ retarded บน state และ bundle FGM เดิม** ต่อ perturbation แบบ local ที่ระบุ Hamiltonian/operator ของตัวสั่งก่อน โดยเริ่มจาก string worldsheet ที่ใส่ image terms, anchor affine กับเหตุการณ์จริงทั้งสองด้าน และตรวจ Ward/contact terms; ใช้ retarded stress response ตาม [Anderson–Molina-París–Mottola, Eqs. (3.6), (3.9)](https://doi.org/10.1103/PhysRevD.67.024026). เทียบว่าการตอบสนองมาทันและลดโหลดรวมได้หรือไม่ก่อนคำนวณปากทั้งสองต่อ. การเปลี่ยน periodicity ทั้งระบบหรือใส่ lapse shift ด้วยมือไม่ใช่ local actuator. หากจะทดสอบ phase source โดยลำพัง ให้ใช้โพรบ metric-only และคำนวณ backreaction กับการจับคู่ collar ก่อนตีความเวลาถึง.

[โค้ด](fgm_dynamical_source.py) · [ผลตัวเลข](fgm_dynamical_source_results.json) · [เทสต์](test_fgm_dynamical_source.py) · [รายการ PDF](../../PAPER/fgm-dynamical-source/manifest.json)
