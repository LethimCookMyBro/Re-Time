# CHRONOS-X · พัลส์แรงบิดส่งการหมุนได้ แต่ไม่ได้ส่งเวลาเหลื่อม

**ผลหลัก:** บน exterior คลาสสิกของ FGM ใช้แหล่งแรงบิดเฉพาะที่ซึ่งมีโมเมนตัมเชิงมุมรวมเป็นศูนย์ แล้วแก้คลื่น Einstein–Maxwell แบบ retarded ในภาค axial อันดับหนึ่ง. ตัวรับอีกฝั่งของ exterior วัดได้ทั้งความโค้งของการลากกรอบและสนามแม่เหล็กไฟฟ้า; ลำแสงนำทางสองขาให้มุมต่างที่คำนวณจาก curvature จริง. แต่ในภาคนี้ไม่มีการเลื่อนเวลาถึงอันดับหนึ่งของรังสี \(L_z=0\). จึงแยกช่องส่งผลของแรงบิดออกจากกลไกเลื่อนเวลาระหว่างปาก FGM แทนการตั้งให้เป็นค่าชดเชยเดียวกัน.

## 1. สมการที่แก้บน dihole จริง

ใช้ [Emparan–Teo §3](https://arxiv.org/html/hep-th/0104206v3#S3) กับสาขา conical support ของ [FGM](https://arxiv.org/html/1908.03273v2), เหมือน [ข้อมูลคู่รอบก่อน](FGM_PAIRED_CONSTRAINT.md). ใช้ electric representative (ทวิภาคกับ magnetic sector ที่สอดคล้องกัน) ในหน่วย \(S_{\rm EM+G}=\int(R-F^2)\sqrt{-g}/16\pi G\). เขียน \(g_4=h_{ab}dx^a dx^b+\lambda^2(d\phi+\omega)^2\), \(h=f[-dt^2+n^2(d\rho^2+dz^2)]\), \(\lambda=\rho/\sqrt f\). \(\phi\) คือมุมแกนจริง ไม่ใช่มุม cylinder ของ worldsheet FGM. \(A=A^{(0)}+p(d\phi+\omega)\), \(W=d\omega\).

ภายใต้ \(\phi\to-\phi\) พื้นหลังไฟฟ้าสถิตเป็น even. ที่อันดับหนึ่ง odd sector แยกจากการเปลี่ยน \(h,\lambda\); สนาม EM คู่กับ frame twist โดยไม่ต้องใส่ clock lapse ใหม่. จาก \(-\lambda^3W^2/4-2\lambda p F_0^{ab}W_{ab}-2\lambda^{-1}(dp)^2\) ใน reduced action และเลือก orientation \(dt\wedge d\rho\wedge dz\), นิยาม
\[
 dE=\lambda\, *_hF_0=\frac{\rho}{f}(\partial_\rho A_t\,dz-\partial_z A_t\,d\rho),\quad
 \lambda^3 *_h W+4p\,dE=d\chi+\beta,\quad q=2p,\quad
 Z=d\chi-2q\,dE+\beta .
\]
ได้ \(W=-\lambda^{-3}*_h Z\), \(\nabla_a(\lambda^{-3}Z^a)=0\) และ
\[
 \nabla_a(\lambda^{-1}\nabla^a q)+2\lambda^{-3}dE\cdot Z=0.
\]
อนุมานจาก dual quadratic action \(-\frac12\lambda^{-3}|Z|_h^2-\frac12\lambda^{-1}|dq|_h^2\). ดู [Moncrief–Gudapati, App. C–D](https://arxiv.org/pdf/2105.12632#page=64) สำหรับ axial wave-map reduction; รักษา normalization Maxwell ของ Emparan–Teo ในการใช้สูตรด้านบน. พจน์ผสมเป็น lower order จึงไม่ขยายกรวยลักษณะออกจาก \(h\). หลังแหล่งปิด พลังงานแบบ coordinate เป็นผลรวมบวกของ \(\dot\chi,\dot q,Z_i,\partial_i q\), นอกแกนใน static patch นี้. เทียบเครื่องหมายด้วย slow Kerr–Newman: \(\lambda^3*W+4p\,dE\) ให้ \(d\chi=6Ma_{\rm spin}\sin^3\theta\,d\theta\); พจน์ \(Q^2/r\) หักล้าง.

**แหล่งและขอบเขตของความเป็นจริง:** ให้ \(\beta=s(t)b(\rho,z)dz\), \(s=\epsilon\sin^4(\pi t/4)\) บน \(0<t<4m\) และศูนย์นอกช่วง; \(b\) เป็น smooth compact cross-section ของ torus ใกล้ \((10,6)m\), รัศมีพิกัด \(.8m\). Angular current ที่ป้อน obeys \(d\beta=16\pi G *_h(\lambda j)^\flat\). ดังนั้น \(\sqrt{-h}\lambda j^t=s\,\partial_\rho b/(16\pi G)\), \(\sqrt{-h}\lambda j^\rho=-\dot s\,b/(16\pi G)\), \(j^z=0\). ชั้น shear เป็นส่วนจำเป็นของการอนุรักษ์ \(\nabla_a(\lambda j^a)=0\); การรวม angular charge ใน finite patch เป็นศูนย์จาก compact radial support. แหล่งคือ prescribed conserved first-order stress บนพื้นหลัง ไม่ใช่ constitutive model ของคลังสสารจริง หรือวงควบคุมที่ได้รับคำสั่งจากจุดเดียวพร้อมกัน. ต้องส่งคำสั่งถึงส่วนต่าง ๆ ของ ring ก่อน gate epoch หรือรวมโหมดไม่สมมาตรและเวลาส่งคำสั่งจริง. Full cover จะต้องยกเทนเซอร์ทั้งตัวตาม \(J\) พร้อมคู่แหล่ง; การคำนวณนี้อยู่ใน **exterior ตัวแทนที่ห่างแกน** ไม่วิวัฒน์ผ่าน bifurcation rods หรือ inner horizons.

## 2. ผล retarded ที่ตรวจได้

Finite-volume spatial operator มาจาก edge energy เดียวกับ force; leapfrog อนุรักษ์ staggered energy เมื่อหัก source work ออก. ใช้ initial \(\chi=q=\dot\chi=\dot q=0\), ภายนอก Dirichlet บน off-axis box และทำ pad run เพื่อตรวจความไวต่อ boundary. ค่าที่รายงานเป็นสัญญาณจำลอง ไม่ใช่ sensitivity ของเครื่องมือจริง.

| การตรวจ | ผล |
|---|---|
| ที่ \((\rho,z)=(10,-6)m\), \(h=.1m\) | \(W_{\rho z}\) peak \(6.26835\times10^{-8}\) ที่ \(t=19.83m\) (ประมาณ \(16.836m\) บน proper clock สถิตที่ตั้งศูนย์ตรง gate epoch). \(F_{\hat t\hat\phi}\) peak \(1.85401\times10^{-9}\) ที่ \(19.11m\). |
| Front/เวลา | 1% ของ peak twist ที่ \(16.71m\), ไม่ใช่ earliest wavefront. ก่อน \(t=10m\) มี finite-difference tail \(2.1\times10^{-43}\) ที่ \(h=.1\), ลดจาก \(1.5\times10^{-27}\) ที่ \(h=.2\). Chord จากศูนย์แหล่งใช้ \(17.44700m\); แหล่งมีขนาดจำกัดและ chord ไม่ใช่ fastest-path lower bound. |
| ตรวจ convergence | Twist peak เปลี่ยน ~3.2% จาก \(h=.2\to.1\) แต่ EM peak เปลี่ยน ~15%; ความละเอียดสุดท้ายยังไม่ใช่ error certificate. Pad ขอบ 1.6m ที่ \(h=.2\) คงค่า peaks และ ribbon ภายใน roundoff ที่รายงาน. Relative discrete energy-work residual ที่ \(h=.1\) \(1.13\times10^{-15}\), ไม่ใช่ PDE truncation error. |
| Negative controls | ไม่มีแหล่งให้ฟิลด์ศูนย์; กลับเครื่องหมายแรงบิดให้สัญญาณและ holonomy สลับเครื่องหมายโดยพลังงานเท่าเดิม; เมื่อเลือก neutral dihole, สาขา EM แยกและคงศูนย์. |

**วัดมุมแทนการวัดเวลา:** ใช้ two guided horizontal probes ที่ \(\rho=10m\) ตามเส้น chord \(z:6\to-6\), เริ่มห่าง \(3m\). ต่อขารอแบบ horizontal ที่ปลายเพื่อเปรียบเทียบสองเส้นทางที่มี **เหตุการณ์ฐาน** เริ่มและจบเดียวกัน; เครื่องหมายของ Stokes integral ขึ้นกับ orientation ของ ribbon. ได้ \(\int_\Sigma W_{tz}\,dt\,dz \simeq5.4055\times10^{-8}\) rad ที่ \(h=.1\), จาก \(5.6586\times10^{-8}\) ที่ \(h=.2\). ค่ามุมของ horizontal lift มีเครื่องหมายตรงข้ามกับอินทิกรัล connection บนขอบที่กำหนด. ทั้งสอง probe ใช้เวลาบินตามฐานเท่ากัน \(17.44700m\); event ร่วมในฐานหลังรอคือ \(20.44700m\). นี่เป็นผลของการขนส่งมุม, ไม่ใช่ผู้รับสี่มิติเดียวกันที่สองเส้นทางมาถึงพร้อมกันโดยไม่ต่อขารอ, และไม่ใช่ Sagnac time readout ของเครื่องมือจริง.

## 3. ทำไมผลมุมนี้ไม่แก้เวลาของรังสี meridional

ใน metric \(g_4=h+\lambda^2(d\phi+\omega)^2\), ทุก future causal curve ฉายลงเป็น \(h\)-causal; \(g_4^{-1}(dT,dT)=h^{-1}(dT,dT)\) สำหรับ \(T\) ไม่ขึ้นกับ \(\phi\). สำหรับ null ray \(L_z=g(k,\partial_\phi)=0\), \(d\phi=-\omega_a dx^a\) และ projection เป็น null geodesic ของ \(h\) ในกรณี ray อิสระ, หรือคงฐานเดิมสำหรับ probe นำทาง. ฉะนั้น pure connection เปลี่ยนทิศอะซิมัทแต่ไม่เปลี่ยนเวลาวิ่งบนฐานเมื่อ \(h\) คงที่. ที่อันดับหนึ่ง \(\delta g_{\mu\nu}k^\mu k^\nu=0\) บน reference ray meridional; worldline shifts ที่มีแต่ทิศ \(\phi\) ไม่ให้ endpoint timing term. สำหรับสถานีเดิมแบบ timelike และ ray continuation ที่ regular จึงได้ \(\delta\tau_{L_z=0}=0\). ตัวรับมุมจำกัดอาจเสียสัญญาณถ้ารังสีเบนออก ไม่ได้แปลว่ารับเร็วขึ้น. รังสี winding/nonzero \(L_z\) อาจมี Sagnac differential แต่ต้องกำหนด worldlines และปลายทางจริง; การหมุนพิกัดแบบ pure gauge ต้องไม่เปลี่ยนการอ่าน proper clock ของเครื่องเดิม. [Perlick](https://arxiv.org/abs/gr-qc/0508029)

FGM classical horizon ไม่เปิดจาก \(\omega\) ล้วนถ้า \(h\) เหมือนเดิม; null projection ยังถูกจำกัดด้วยฐาน. ไม่อ้างว่า static \(t\) เป็น global time บน FGM geometry ทั้งหมด. บน cover \(J_*\xi=-\xi\), ดังนั้นการเติม offset เดียว \(J_c=\Phi_c J=\Phi_{c/2}J\Phi_{-c/2}\) เป็นการ conjugate ด้วย Killing flow ใน geometry สถิตที่ยังไม่ตรึง worldlines. ไม่ได้สร้างสอง clock offsets ที่อิสระ. งาน [Manko–Rabadán–Sanabria-Gómez](https://arxiv.org/abs/1311.2326) และ [Dubeibe–Sanabria-Gómez](https://doi.org/10.1103/PhysRevD.94.044058) มี stationary counterrotating dihole และการแยก \(L_z=0\) อยู่แล้ว; ไม่ใช่ finite retarded driven state หรือ matching กรวยและ string ของ FGM.

## 4. ตัดสินใจวิจัย

แยก axial sector เป็น **ตัวควบคุมการส่งและการอ่านค่ามุม**, ไม่ใช้เป็นตัวขับเวลาเหลื่อมอันดับหนึ่ง. สัญญาณสุทธิที่เป็นศูนย์ของแหล่งไม่รับรองว่า perturbation จะถูกกักที่แหล่ง, ตามผลคลื่นข้างต้น. ทางที่ยังต้องทดสอบคือผลจริงของ **แหล่งชนิด even ที่อนุรักษ์พลังงานจากคลังเดิม** หรือการเปลี่ยนฐาน \(h\) ที่อันดับสองร่วมกับ stress สตริง/ควอนตัม. ใน Einstein frame \(h_E=\lambda^2 h\), kinetic null contraction ของภาค axial ที่ดึงออกต่างหากมีรูปบวก \(\lambda^{-4}(k\cdot Z)^2+\lambda^{-2}(k\cdot dq)^2\) ถึงตัวคูณบวก; จึงไม่ใช่ negative null energy โดยตรง. ผลนี้ยังไม่ตัด backreaction เต็มหรือการตอบสนองของ state และไม่ได้แทนสมการจับคู่ทั้งสองคอ.

Council: สาม subagents ตรวจสมการ, prior art และการควบคุม/นาฬิกาอย่างอิสระ; outsider และ executor สังเคราะห์ใน main chat โดยไม่อ้างความหลากหลายของโมเดล. Cross-review โดย subagent เดิมตรวจ normalization, Stokes และพลังงาน: สร้าง \(\omega_z\) ใน temporal gauge แล้วอินทิเกรตขอบ ribbon แยก ได้ \(5.40549091\times10^{-8}\) ที่ \(h=.1\), ต่างจากวิธีพื้นที่ \(3.85\times10^{-7}\) แบบสัมพัทธ์; bound ของ integrator \(\Delta t\sqrt{\lambda_{\max}}\le.708<2\) ในกริดละเอียดและกรณี pad. จุดเห็นต่างคือควรเริ่มจาก rotating exact seed หรือ driven pulse; ใช้ pulse เพื่อแยกการแพร่จริงใน exterior ออกจาก stationary synchronization และใช้ stationary literature เป็นตัวเทียบ. **ทดสอบถัดไป:** ใช้ paired finite-volume reservoir ที่มีอยู่แล้วเป็น common precursor, ระบุ parity-even conserved pulse และ response ของ \(h\) บนทั้งสอง collar ก่อนฉายรังสีกลับมาที่ proper clock เดิม.

[โค้ด](fgm_axial_retarded.py) · [ผลคำนวณ](fgm_axial_retarded_results.json) · [เทสต์](test_fgm_axial_retarded.py) · [บทความฉบับเต็ม](../../PAPER/fgm-axial-retarded/MANIFEST.json)
