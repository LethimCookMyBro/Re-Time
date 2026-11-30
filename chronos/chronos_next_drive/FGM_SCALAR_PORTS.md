# CHRONOS-X · เปลี่ยนเฟสที่งานเท่ากัน ลดการโฟกัสได้โดยไม่สร้างพลังงานลบ

**ผล:** บนภายนอก FGM คลาสสิก แทนแหล่ง stress ที่ยกมาจากพื้นแบนด้วยสนามสเกลาร์เป็นกลางที่แก้สมการ Klein–Gordon บนเมตริกจริง. ป้อนสนามจากสองขอบจำกัดและวัดงานที่ขอบทุกด้าน; การเลือกเฟส 0 หรือ \(\pi\) ให้งานแบบ Killing เท่ากันในตัวควบคุม. สำหรับรังสีแนวรัศมีบนระนาบสมมาตร \(z=0\) เฟสตรงให้ \(\int T_{kk}\,d\lambda=2.7103\times10^{-7}\) และเฟสกลับให้ **ศูนย์จากสมมาตร** แม้ตัวรับยังวัดพลังงานเฉพาะที่ไม่เป็นศูนย์. ใช้เป็นกลไกลดฟลักซ์บวกบนช่องสัญญาณที่เลือก ไม่ใช่พลังงานลบหรือผลการเปิดคอ FGM.

## 1. แหล่งโค้งที่อนุรักษ์ใน bulk และสิ่งที่ยังขาดที่ขอบ

เริ่มจากข้อบกพร่องของแหล่งแบนใน [Polar Radar](POLAR_RADAR.md). เลือก \(S=-\frac12\int\sqrt{-g}\,(\nabla\phi)^2\) สำหรับ real minimally coupled massless scalar; ไม่ใช้ charged scalar ที่จะแลกพลังงานกับ Maxwell background. บน exact static dihole ของ [Emparan–Teo §3](https://arxiv.org/html/hep-th/0104206v3#S3) ที่ใช้เชิงกรวยตาม [FGM](https://arxiv.org/html/1908.03273v2), ให้ \(ds^2=-fdt^2+fn^2(d\rho^2+dz^2)+(\rho^2/f)d\varphi^2\), \(\sqrt{-g}=\rho f n^2\). สำหรับ field ที่ไม่ขึ้นกับ \(\varphi\):
\[
 \rho n^2\partial_t^2\phi=\partial_\rho(\rho\partial_\rho\phi)
                       +\partial_z(\rho\partial_z\phi).
\]
ตรงกับ \(\Box_g\phi=0\) ไม่ใช่การปรับเวลาในสูตรแบน. เทนเซอร์ \(T_{\mu\nu}=\partial_\mu\phi\,\partial_\nu\phi-\frac12g_{\mu\nu}(\nabla\phi)^2\) มี \(\nabla_\mu T^{\mu\nu}=(\Box_g\phi)\nabla^\nu\phi=0\) ใน field domain และมี \(T_{kk}=(k\cdot\nabla\phi)^2\ge0\). ในทุก orthonormal frame \(\rho_\mathrm{obs}=(\dot\phi^2+|D\phi|^2)/2\ge|\dot\phi|\,|D\phi|\) จึงผ่าน DEC ใน bulk.

ให้ \(\psi\) เป็น retarded response จากพอร์ตอ้างอิงเหนือและ \(\tilde\psi=P^*\psi,\ P:z\mapsto-z\), มาจากพอร์ตใต้คนละ **physical port** ใน exterior ตัวแทน. คำสั่งทำให้ \(\phi_{\rm even}=\psi+\tilde\psi,\ \phi_{\rm odd}=\psi-\tilde\psi\). การเปลี่ยนเครื่องหมายคลื่นเดี่ยวบนสนามว่างไม่ได้เปลี่ยน stress; ที่นี่ใช้การทับซ้อนของสองคำตอบ. Odd/even ใช้ \(P\) ภายใน exterior ไม่ใช่การสลับ periodic/antiperiodic quantum bundle ของ FGM. ถ้าจะยกไป cover ให้ยกแต่ละพอร์ตและสนามตาม deck \(J\) ที่สลับแผ่น **และ** ปาก; พอร์ตกับ \(J\)-image เป็นคำสั่งเดียวกัน ไม่ใช่ปุ่มอิสระอีกปุ่ม. ยังไม่ได้แก้ PDE ผ่านรอยต่อบน cover.

ใช้ FGM seed \(m=1,a=6,b=.6,\alpha=.998\). พอร์ตเป็นขอบสี่เหลี่ยมแกนตรงใน \((\rho,z)\) centered \((10,\pm6)m\), ครึ่งความกว้าง \(.8m\), ซึ่งหมุนรอบแกนเป็น toroidal fixture. ขับเฉพาะด้านหันเข้าระนาบกลางด้วย smooth local trace \(\epsilon(1-[(\rho-10)/.8]^2)^4\sin^4(\pi t/3.2)\) ภายในช่วงและหน้าพอร์ตที่กำหนด, \(\epsilon=.001\); มุมและผิวด้านอื่นมี trace ศูนย์. \(t=0\) คือ gate epoch ที่ทุกจุดในพอร์ตพร้อมรับคำสั่ง. โปรแกรมไม่ได้ทำให้คำสั่งจากเหตุการณ์จุดเดียวมาถึงวงแหวนพร้อมกันทันที. ต้องรวมเวลาแพร่ของตัวควบคุมจริงก่อน gate.

พลังงานอ้างอิง \(\partial_t\) ที่ชี้อนาคตบน exterior นี้ คือ
\[
 E_K=\pi\int[\rho n^2\phi_t^2+\rho|\partial_i\phi|^2]\,d\rho dz,\qquad
 \dot E_K=2\pi\int_{\partial D}\rho\,\phi_t\,\partial_{\hat n}\phi\,ds_{\rm Weyl}.
\]
normal ชี้ออกจาก **field domain**; คิดงานเข้า bulk จริง ไม่เทียบเพียง trace amplitude. ขอบกล่อง trace ศูนย์จึงไม่มีงานที่กล่อง แต่สะท้อนคลื่น; ตรวจ sensitivity ด้วยขยายกล่อง. ใน continuum การเท่ากันของงานสุทธิจากสองเฟสต้องให้ cross normal response เป็นศูนย์ระหว่างป้อนหรือคิด cross-work ทั้งหมด. ในกริดที่ใช้ ระยะ stencil ระหว่างพอร์ตให้ขอบล่างเวลา cross-port \(4.14m\) ที่กริดละเอียด มากกว่าช่วงจ่ายงาน \(3.2m\). เทียบงานที่ตรวจบน oriented finite-volume edges ทุกพอร์ต, ไม่ใช่การใช้อันตรกิริยาเฉพาะที่ Dirichlet เป็นคำตอบ.

**ชิ้นที่ยังไม่ปิด:** \(\dot\phi=0\) ที่พอร์ตหลังขับทำให้งานของ boundary field เป็นศูนย์ แต่ normal gradients และแรงที่ตัวค้ำต้องรับไม่เป็นศูนย์. ค่าฟลักซ์ที่คำนวณเป็น Killing energy ของสนามบน patch ไม่ใช่ proper battery energy หรือค่าใช้จ่ายรวมของอุปกรณ์; redshift ต้องถ่วง \(N=\sqrt f\) ตามตำแหน่ง. ไม่มี global positive Killing energy จากการบวก signed \(\partial_t\) บนสองแผ่น เพราะ FGM deck กลับทิศ generator. ต่อแบบ thin layer ต้องนับทั้ง tangential exchange และ normal traction ใน stress ของพอร์ต. ตัวควบคุมนี้จึงปิด \(\nabla T=0\) ของ **สนามนอกพอร์ต**, ไม่ได้ปิด stress ที่เครื่องปล่อยหรือ Einstein–Maxwell backreaction. [Dafermos–Rodnianski §§4–5](https://arxiv.org/abs/gr-qc/0512119) เป็นหลักเทียบ energy current; ไม่ใช้ผล Schwarzschild ของเขาแทน FGM boundary solution.

## 2. วัดการโฟกัสบนรังสีเดียวกันเทียบกับการวัดพลังงานเฉพาะที่

ใน \(z=0\) มี reflection symmetry ของ metric จึงใช้ radial \(L_z=0\) null geodesic จาก \(\rho=10\) ถึง 14, เริ่ม \(t=8m\). ค่า \(e=-g(k,\partial_t)=\sqrt{f(10,0)}\) กำหนดให้ \(k^{\hat t}=1\) ตอนเริ่ม. มี \(dt=n\,d\rho\), \(d\lambda=fn\,d\rho/e\), ดังนั้น
\[
 I=\int T_{kk}\,d\lambda
 =e\int\frac{n}{f}\left(\partial_t\phi+n^{-1}\partial_\rho\phi\right)^2d\rho .
\]
ที่ระนาบ \(P\)-fixed, \(\phi_{\rm odd}=\partial_t\phi_{\rm odd}
=\partial_\rho\phi_{\rm odd}=0\) แต่ \(\partial_z\phi_{\rm odd}\) อาจไม่เป็นศูนย์. จึงได้ \(I_{\rm odd}=0\) และ \(I_{\rm even}=4I_\mathrm{ref}\) โดยสมมาตร, ไม่ใช่จากการปัดค่ากริด. ที่จุดอื่น \(I_\pm=I_R+I_S\pm2C\), \(|C|\le\sqrt{I_RI_S}\); สามารถหักล้างฟลักซ์ในช่อง แต่ \(I_\pm\) ทั้งสองไม่ติดลบ. งาน [Palenzuela et al., App. B](https://arxiv.org/abs/gr-qc/0612067) ใช้ cross stress แบบนี้ใน boson-star dynamics อยู่แล้ว; ไม่อ้างว่า interference เป็นของใหม่.

**ขอบสำหรับข้อมูลในช่องที่ไม่รับโหลดเลย:** ถ้าสัญญาณจะอ่านค่าของสนามตาม *generator เดียวกัน* ที่ normalized แล้ว, และเริ่มจากสนามเดียวกันบน generator, จาก Cauchy–Schwarz
\[
 |\phi_+(\lambda_f)-\phi_-(\lambda_f)|
 \le \sqrt{\Delta\lambda}\big(\sqrt{I_+}+\sqrt{I_-}\big).
\]
ถ้าไม่เริ่มจากค่าเดียวกัน ขอบนี้ใช้กับการเปลี่ยนของผลต่างระหว่างปลาย ไม่ใช่ค่า absolute. สาขา dark ที่ \(I=0\) ไม่มีการเปลี่ยนสนามตามเส้นนั้น; ความต่างของแรงในทิศขวางยังอ่านได้ในหลักการด้วย detector แบบอื่น. ขอบนี้ไม่ใช่ข้อจำกัด BER หรือสูตรวัดทุกชนิด และไม่รวมการที่สองสาขาใช้เส้นทางจริงคนละเส้น.

## 3. การตรวจเชิงตัวเลข

Finite volume ใช้ spatial conductance \(\rho\) และ kinetic weight \(\rho n^2\). Edge operator สมมาตร; leapfrog รับรอง homogeneous stability ด้วย \(\Delta t\sqrt{\lambda_{\max}}<2\) จาก row-sum bound. บันทึก staggered energy และงานจาก reaction ทั้งหมดบน held degrees of freedom; ระหว่างขับ cross-time energy เป็นตัวตรวจดุลเชิงตัวเลข ไม่ใช่ material energy.

| การทดสอบ | ผลลัพธ์ |
|---|---|
| กริด \(h=.05m\) | งานป้อน \(\simeq1.00664\times10^{-4}\) เท่ากันทั้งสองเฟส. Relative discrete work residual \(<2.8\times10^{-15}\). |
| รังสีระนาบกลาง | \(I_{\rm even}=2.71032\times10^{-7}\), \(I_{\rm odd}=0\); ไปถึงปลายช่วงที่ \(t=13.60667m\) ตามเมตริกตรึงเดิม. ไม่วิวัฒน์ \(g\) และไม่ได้ทำนายเวลาเปลี่ยน. |
| แยกทิศจากพลังงานเฉพาะที่ | Static gate \(\int_{5<t<15}T_{uu}\,d\tau\) ที่ \((10,0)\) ให้ \(1.87524\times10^{-7}\) vs \(1.83581\times10^{-7}\): ทั้งสองสาขามีพลังงานเฉพาะที่ แต่ **ผลต่างของสองเกตยังไม่ลู่เข้า** จึงไม่ใช้เป็น decoder margin. ก่อน \(t=1.5m\) readouts เป็นศูนย์บนกริด; นี่เป็น pre-support diagnostic ไม่ใช่ผลวัด first front ของ continuum. |
| กริดและขอบ | \(h=.1\to .05\): งานเปลี่ยน ~1.3%, even ray integral ~6.3%. ผลคำนวณตรงระหว่าง reflection shortcut กับ direct ± runs และเมื่อ pad กล่อง \(1.6m\) ที่ \(h=.2\). สาขาศูนย์จากสมมาตรแม่นกว่า magnitude ของสาขาสว่าง. |

เทสต์แยกใช้ exact head-on \(1+1\) massless waves: พัลส์อาจซ้อนกันแต่ \(T_{uu}\) ของ static observer และสัญญาณบน longitudinal null directions ไม่ต่างตามเฟส; บน transverse null direction ความต่างมีจริง. จึงต้องวัด observable และทิศที่ต้องการ ไม่ใช่แค่มี field overlap แล้วสรุปทันที.

## 4. ข้อสรุปต่อช่อง FGM และงานถัดไป

ใน RN large-separation horizon response ของ [FGM §3.2](https://arxiv.org/html/1908.03273v2#S3.SS2) ที่ตรึง quantum state และเงื่อนไขขอบเดิม, ตัวผกผันของ angular operator มี Green function บวก; การเติม classical \(T_{kk}\ge0\) จึงไม่ทำให้ช่องเปิดเพิ่มเหนือกรณีไม่เติมสนามนี้ในอันดับนั้น. การเลือกเฟสลดผลต้านได้เทียบอีกสาขา; **ไม่ได้เพิ่ม negative quantum term**. \(I\) ที่คำนวณในระนาบกลางไม่ใช่ horizon integral และไม่ได้แปลงเป็น \(V\)-shift. ต้องยกข้อมูลผ่าน collar จริงด้วย chart ที่ขอบฟ้า regular, ภาระรับแรงของพอร์ต, Maxwell response และ state evolution ก่อนคำนวณ aperture จริง.

Council: สาม subagents ตรวจ conservation, prior art และ falsifiers แยกกัน; outsider/executor สังเคราะห์ใน main chat โดยไม่อ้างโมเดลคนละตระกูล. Cross-review โดย subagent เดิมทวน staggered work และ affine normalization และอินทิเกรตเวลาบินฐานแยกได้ \(5.60666936m\). Force proxy ดิบของกริดไม่ลู่เข้าเป็นแรงทางกายภาพ; ต้องแปลงเป็น integral บนผิว proper และใส่ material support. ฝ่าย prior art ชี้ทาง two-port interference และโหมด \(1+1\) ที่มองไม่เห็นผล; ฝ่าย skeptical ยืนยันว่าต้องคำนวณงานทุกขอบและไม่รายงาน metric signal จาก fixed background; ฝ่าย geometry กำหนด null normalization และ phase visibility bound. **ขั้นถัดไป:** ให้แหล่ง finite มี material action และคำนวณ metric response แบบคู่ทั้งสอง collar ในพิกัด regular; ใช้ binding power และ normal traction เป็น acceptance checks. จึงค่อยเปรียบเทียบเวลาผ่านจริงพร้อม quantum opening และบิตบน proper clock เรือนเดียว.

[โค้ด](fgm_scalar_ports.py) · [ผลคำนวณ](fgm_scalar_ports_results.json) · [เทสต์](test_fgm_scalar_ports.py) · [ต้นฉบับที่เก็บไว้](../../PAPER/fgm-scalar-ports/MANIFEST.json)
