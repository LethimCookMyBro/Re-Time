# แยกแรงไทดัลผิดเครื่องหมายและติดตามลำที่มีสสารจริง

ทำต่อจาก [Annular feedback](ANNULAR_FEEDBACK.md) ซึ่งวัดผลป้อนกลับของ constraint แล้ว แต่ยังเห็นแรงไทดัลโดยตรงกลับเครื่องหมายจากค่าคาดหมาย การทดลองนี้แยกสามคำถาม: ค่าอ้างอิงตามแนวแกนจริงคืออะไร, การแยกพจน์ของ solver ปิดงบได้หรือไม่, และลำสสารที่ถูกพาไปตามเมตริกชนกันมีสัญญาณสูญเสีย rank หรือไม่

## 1. คำตอบ retarded ตามแนวแกนแบบอิสระ

คำนวณจากสมการ wave ของเมตริกตามยาวที่อันดับ 2PM ไม่แทน Ricci ด้วย stress tensor ที่ผู้สังเกต ภายใต้ no-incoming mixed perturbation ให้ $W=\partial_t^2-\Delta$, $\rho=-\Delta_\perp P/(16\pi)$, $D=\nabla_\perp\cdot(\rho\nabla_\perp P)$, $G=|\nabla_\perp P|^2$. แหล่งของ $E_L$ ในพิกัด $u,v$ เป็น

$$WE_L=32\pi D f(u)f(v)+(8G-64\pi\rho P)f'(u)f'(v)-8P^2 f''(u)f''(v).$$

เอกลักษณ์ของ Hessian ให้แหล่งนี้เท่ากับ $W[G f(u)f(v)-2P^2 f'(u)f'(v)]-2[(\Delta_\perp P)^2-\operatorname{Hess}P:\operatorname{Hess}P] f(u)f(v)$. สำหรับผลต่าง $P_+-P_-$ พจน์ในวงเล็บของ $W$ มี support จำกัดและเป็นศูนย์บนแกน การอินทิเกรต retarded จึงเหลือแหล่งเดียวกับวิธีความโค้งขวางที่แกน โดยไม่มีการอ้างสมการ Einstein มาปิด Ricci ที่ผู้รับ ตรวจแยกทั้งสามพจน์ด้วย quadrature บน 187 stamps: ที่ $t=2.8$ ได้ $-0.006881713891662$ เทียบกับ $-0.006881713891674$ และผลต่างสูงสุด $1.62\times10^{-13}$. พจน์แต่ละตัวใหญ่กว่าผลรวมมาก จึงเป็นกรณีไวต่อ numerical dispersion. [ที่มาครบและขอบเขต](../../research-mission/annular-ricci-verification/direct_ref.md) · [Reduced Ricci ของ Lindblom et al.](https://doi.org/10.1088/0264-9381/23/16/S09)

## 2. ปิดงบ Ricci ใน solver และทดสอบ stencil ที่สอดคล้องกัน

อาศัยสมมาตรสะท้อนที่แกน ให้ $E_D$ เป็นตัวอ่านตรงของเส้นคำตอบ semidiscrete, $E_J$ เป็นตัวอ่านตรงจาก jet ของ reduced Einstein RHS (ตัด KO จาก $\partial_t g$ และ $\partial_t^2g$), $E_G$ เป็น Gauss proxy เดิม. เมื่อ $C_a=g^{bc}\Gamma_{abc}$, jet ที่ใช้อนุพันธ์เดียวกับ principal diagonal derivatives ให้

$$E_J-E_G=R_J=\frac12\left(\frac{\widehat\nabla_t C_t}{\alpha^2}-\frac{\widehat\nabla_z C_z}{g_{zz}}+\frac{\widehat\nabla_x C_x}{g_{xx}}+\frac{\widehat\nabla_y C_y}{g_{yy}}+\gamma\frac{C_t}{\alpha}\right).$$

เครื่องหมายบวกของ damping มาจาก $R-8\pi T=\nabla C-\gamma d$ และพจน์ $g_{ab}n^cC_c$ หักล้างกันในกรอบ orthonormal. สำหรับ $R_J$ หาอนุพันธ์ของ $C$ ด้วย chain rule จาก first/second metric jet ที่จุดเดียว. สำหรับ $R_h$ ใช้ $G_i C_i$ จากค่า $C_i$ จริงที่โหนด และอนุพันธ์เวลาจริงของ $C_t$ จาก RHS; connection term และ frame factors เหมือนกัน. จึงทดสอบการแยกจริงว่า

$$E_D-E_G=(E_D-E_J)+(R_J-R_h)+R_h+\delta_{\rm identity}.$$

วงเล็บแรกเป็นผลจาก KO ในตัวอ่าน (ไม่ใช่การรันใหม่ปิด KO); วงเล็บที่สองเป็นความไม่ลงรอยของการสร้างอนุพันธ์/chain rule ใน stencil รวมผลของ time jet ต่างกัน. การปิดงบเชิงพีชคณิตไม่ได้รับรองว่า constraint เล็กพอทางฟิสิกส์. กรณี Fourier pure time-gauge ทดสอบอิสระ: ตัวอ่านเดิมสร้าง $(G_z^2-L_z)\dot\xi_0=0.58628610837$ ที่ $kh=.75$ โดย oracle analytic ได้เท่ากัน; ใช้ composed derivative แล้วเป็นศูนย์

โหมด `--ricci-audit compatible` ใช้ $G_i^2$ สำหรับอนุพันธ์ทแยงและ $G_iG_j$ สำหรับอนุพันธ์ผสมทั้งในการวิวัฒน์และตำแหน่งอ่านของตัวตรวจหลัก. นี่เป็น **การทดสอบทางเลือก** ไม่เปลี่ยนค่าเริ่มต้น: มี Nyquist zero ของ centered gradient, ขอบเดิมไม่ใช่ขอบรักษา constraint, และยังไม่มี product rule แบบ exact ในระบบไม่เชิงเส้น. การสลับอนุพันธ์เป็นส่วนที่ตรวจได้ ไม่ใช่หลักฐานว่าทั้ง Einstein–matter scheme เป็น mimetic. [Di Bartolo et al.](https://doi.org/10.1063/1.1841483) · [Meier](https://doi.org/10.1086/377166) · [Guo–Hu–Lin, preprint](https://arxiv.org/abs/2508.04560)

## 3. ลำทดสอบจริงบน geometry สองลำ

ใช้ passive rays ที่เริ่มจากฉลากมีสสารและมีเพื่อนบ้าน $\pm\delta x_0,\pm\delta y_0$ วิวัฒน์ด้วย stage velocity จริงของ FCT บนเมตริกชนกัน (ไม่ใช่เมตริกหนึ่งลำ). ที่แต่ละ snapshot ใช้ spatial metric และ covector $p$ ของ stream เพื่อฉาย label derivatives ลง screen ตั้งฉากกับ $\gamma^{-1}p$. วัด singular value ต่ำสุดของแผนที่สองมิติจาก screen Gram และเก็บ signed orientation. รัน flat, แผ่นบีบตัวเชิงเส้น, stream swap ที่ $z=0$ และ manufactured rank loss เป็น controls แยกก่อนอ่านผลจริง [Harte–Drivas](https://doi.org/10.1103/PhysRevD.85.124039).

นี่คือการตรวจ 24 ฉลากตัวแทน ไม่ใช่การรับรองทุกฉลากทั่ว annulus. Trilinear interpolation, ความละเอียดเวลาและขอบตรึงอาจกลบ caustic; orientation ที่ไม่กลับเครื่องหมายไม่ทดแทน minimum singular value. หากพบ rank loss ต้องหยุดตีความ single-stream dust และตรวจ parallelly propagated curvature แยกจากการสูญเสีย chart. หากจะอ้างการรับบิตก่อนส่ง เหตุการณ์รับบนสถานีเดิมต้องอยู่นอก $D^+(S)$ ของการเตรียมที่ acausal และมีเส้น causal ที่ออกจากเหตุการณ์ส่งภายหลังกลับถึงผู้รับ; การจำลอง GH ปัจจุบันยังไม่มีส่วนต่อดังกล่าว

## 4. การวัดถัดไปที่แยกการผลิต constraint error ออกจากการแพร่

ในสมการสัมประสิทธิ์อันดับสอง เลือกบริเวณที่ stencil เป็น translation-invariant และให้ $B_b$ เป็นส่วน quadratic ของ $C_b$ จากเมตริกขาเข้าที่ทราบ หากนิยาม $C_b^{(2)}=D^a\bar h^{(2)}_{ab}+B_b$ และ $W_h\bar h^{(2)}_{ab}=S_{ab}$ (trace-reversed) ด้วย operators ที่สลับลำดับกันได้ จะได้

$$W_h C_b^{(2)}=D^a S_{ab}+W_h B_b.$$

นี่ให้การทดสอบแบบหักล้างได้: วัดแหล่งด้านขวาจาก stress และเมตริกขาเข้าจริง แยก stage/ขอบออกจากแหล่งภายใน และตรวจการแพร่ของ constraint จากผลที่วัดก่อนแก้ stress. ถ้ารวม KO ใน semidiscrete test ให้ใช้ time operator เดียวกับวิวัฒน์ตัวแปรที่อ่าน; ห้ามสรุปจากเอกลักษณ์แบบ interior ไปถึงขอบตรึงหรืออนุกรมไม่เชิงเส้น. การทำให้แหล่งปิดงบต้องรักษาอนุรักษ์และ limit ของข้อมูลเดิม ไม่ใช่เลือก stress เพื่อบังคับให้ผลตรงค่าอ้างอิง

ทำการวัดแหล่งภายในแบบไม่มีขอบ ไม่มี damping และไม่เดินเวลาเมตริกแล้ว: สร้างทั้ง 10 องค์ประกอบของ $\bar S$ จาก stress อันดับสองและ reduced Ricci ของ exact incoming metric; ใช้ time FD ละเอียดคงที่ $0.0005$, สลับ spatial stencil ตามจริง. ที่ 4 จุด shell/overlap และทั้งสอง polarity residual เทียบ norm ของ divergence near-continuum เท่ากับ $9.00\times10^{-10}$ เมื่อทำอนุพันธ์เล็กทั้งเวลาและอวกาศ. แต่เมื่อใช้ $h=.084$ residual เป็น **14.9%** (native) และ **9.58%** (composed); ที่ $h=.021$ เหลือ **0.250%** และ **0.0863%** ตามลำดับ. นี่แสดงแหล่งกำเนิด constraint error ได้ก่อนการแพร่หรือขอบ แต่ไม่ระบุส่วนของแหล่งนี้ที่เดินทางถึงแกน. [สคริปต์และค่าที่วัด](../../research-mission/annular-ricci-verification/source_defect.json)

การทดลองแก้สาเหตุที่เจาะจง: ใน order-by-order solver ให้คง $S_{ij}$ ที่มาจาก continuum แล้วประกอบ temporal components จาก $\partial_tS_{0i}=G^j S_{ji}+W_hB_i$, ต่อด้วย $\partial_t S_{00}=G^i S_{i0}+W_hB_0$ พร้อม no-incoming data และทดสอบให้ spatial/temporal operator ตรงกับที่ใช้วัด. นี่เป็นการประกอบ **reduced metric source** ชั้น 2PM ใหม่โดยอาศัยเอกลักษณ์ของ constraint ไม่ใช่การเลือก stress จริงแบบพลการ; ต้องตรวจว่า correction หายเมื่อ refine และอ่านทั้ง longitudinal/transverse waveform ได้พร้อมกัน ก่อนนำกลับระบบไม่เชิงเส้น.

## 5. ผลการติดตามลำมีสสาร

รันแบบคู่ลำจริงใช้ 24 ฉลากที่เริ่มในบริเวณความหนาแน่นบวก: ที่ $\varepsilon=.006$ ทั้งตาข่ายหยาบและละเอียดถึง $t=2.86$ โดยไม่พบการกลับทิศของพื้นที่ screen. ค่าต่ำสุดลดจาก $0.7720121$ เป็น $0.6851572$ เมื่อเปลี่ยนความละเอียดและขนาดกล่อง จึงยังไม่ใช่การพิสูจน์การลู่เข้า. ที่ตาข่ายหยาบ $\varepsilon=.012,.018$ ได้ $0.5783199,0.4208906$ ตามลำดับ ภายใต้ขอบเขตฉลาก/ช่วงเดียวกัน.

ที่ $\varepsilon=.03$ ตัวแก้หยุดด้วย `positivity baseline failed its outgoing CFL or mass test`. ลด CFL จาก $.32$ เป็น $.16$ ไปได้ถึง snapshot $t=.4543925234$ แล้วหยุดด้วยข้อผิดพลาดเดิม; $\sigma_{\min}=.9708231$ และไม่มี orientation bracket ก่อนหยุด. นี่เป็นขีดจำกัดของ solver ที่ตรวจได้ ไม่ใช่ optical fold. ไม่แยกได้จากข้อความเดียวว่าเป็น summed outgoing CFL หรือมวลของ low-order update; สองเงื่อนไขควรถูกบันทึกแยกเมื่อแก้ numerical gate. [คำสั่งทุกกรณีและหลักฐาน](../../research-mission/annular-ricci-verification/screen-notes.md)


## 6. Measured Ricci closure and stencil decision

The 18 weak cases use the same analytic longitudinal benchmark evaluated at every native coordinate-time sample. A 5% relative L2 target on both readings is a numerical qualification test over this window, not a fundamental threshold or a strong-field certificate.

| Case (h=.084) | Direct at t=2.8 | Gauss at t=2.8 | Direct full-wave L2 | Gauss full-wave L2 |
|---|---:|---:|---:|---:|
| fine-fct0-native | +0.001249002 | -0.006649865 | 83.19% | 41.54% |
| fine-fct0-compatible | -0.001800587 | -0.006148180 | 65.22% | 48.96% |
| fine-fct1-native | -0.002781583 | -0.002784806 | 68.29% | 44.84% |
| fine-fct1-compatible | -0.003284382 | -0.004732876 | 62.90% | 44.64% |
| fine-pm20-native | -0.002711963 | -0.006738017 | 47.16% | 41.33% |
| fine-pm20-compatible | -0.003529270 | -0.006205814 | 56.41% | 48.73% |
| fine-pm21-native | -0.003077856 | -0.006219962 | 66.45% | 16.14% |
| fine-pm21-compatible | -0.003500072 | -0.006047103 | 65.24% | 40.40% |

- At fine native FCT with damping disabled, the late direct-minus-Gauss gap is +0.007898867 (paired, divided by epsilon squared). Its components are grid constraint +0.010300173, jet-minus-grid -0.002444148, KO readout +0.000042842. The sum closes; the grid constraint term is dominant at this stamp, not the KO observer adjustment. The maximum **unnormalized** algebraic identity error across all cases is 3.522e-19. This is a geometric decomposition on the computed states, not a small constraint warrant.
- The compatible operator corrects the late direct sign in the fine FCT zero-damping case (-0.001800587), but the full-wave L2 error stays 65.22%. It moves the corresponding Gauss error from 41.54% to 48.96%. It fails the prescribed source controls too: the coarse compatible PM2 undamped direct error exceeds 500%, despite passing the pure-gauge Fourier check. Compatibility alone is not a substitute solver.
- The coarse compatible PM2 larger box changes the late direct reading by 9.962e-05; it does not remove the discrepancy. In the composed PM2 sequence of three grids the direct L2 drops from 504.6% to 184.6% to 56.4%, but active-box and temporal discretization also change and the target is not met.
- The default replay is byte-identical; all 8 archived native observable histories agree. The flat case produces zero in every new curvature/constraint column.

The weak-field reference passes two independent projections, while neither tested solver operator passes both waveform tests. The next change must enforce the discrete second-order source balance and distinguish outgoing CFL from low-order mass failure; it cannot promote a locally convenient sign or treat the .03 stop as chronology protection. This turn establishes no regular continuation or independent earlier receipt. [Verification](../../research-mission/annular-ricci-verification/VERIFICATION.txt).
