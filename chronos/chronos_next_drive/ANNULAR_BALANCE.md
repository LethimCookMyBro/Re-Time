# รักษาสมดุลของแหล่งกำเนิด 2PM ก่อนทดสอบเรขาคณิตสนามแรง

ทำต่อจาก [Annular Ricci](ANNULAR_RICCI.md): บนตาข่ายเดิมคำตอบ retarded ตามยาวและขวางตรงกันใน continuum แต่ solver อ่านต่างกัน. การทดลองนี้เปลี่ยน **สมการวิวัฒน์ของสัมประสิทธิ์** ไม่ได้ปรับค่าตัวอ่านให้ตรงเฉพาะบางเวลา. สองแกนของการทดสอบคือความถูกต้องของสนามอ่อน และสิ่งที่หยุดตัวแก้สสารก่อนจะเห็น fold.

## 1. สมการที่ใช้จริง

ให้ $q_{ab}=\bar h^{(2)}_{ab,+}-\bar h^{(2)}_{ab,-}$ เป็นผลต่างสัมประสิทธิ์เมตริกอันดับสองแบบ trace-reversed (ไม่มีตัวคูณ $\varepsilon^2$ ใน CSV), $p_{ab}$ เป็นตัวแปรความเร็ว, $G_i$ เป็น fourth-order odd centered gradient, $L_h$ เป็น Laplacian ทแยง, $T=\partial_t-Q_h$ เมื่อเปิด KO. สร้าง $S_{ab}$ แบบ trace-reversed จากเมตริกขาเข้า exact และ optical $T^{(2)}$ ที่หาไว้เดิม; $B_b$ คือพจน์ quadratic ของ $C_b$ ที่ทราบจาก metric อันดับหนึ่ง. ไม่เพิ่ม stress ให้ controlled fit, ไม่เปลี่ยน seed. `raw` วิวัฒน์ครบสิบช่องด้วย $Tq=p,\ Tp=L_hq+S$.

`balanced` คง $S_{ij}$ ทุกช่องและเดินหกสมการเชิงพื้นที่เหมือนเดิม แต่ที่ **ทุก SSPRK3 RHS state** คำนวณใหม่จาก state นั้นว่า

$$p_{0i}=\sum_jG_j q_{ji}+B_i,\qquad p_{00}=\sum_iG_iq_{i0}+B_0,\qquad Tq_{0a}=p_{0a}.$$

จึงไม่เอาผลวิวัฒน์แล้วมา project เฉพาะปลายก้าว. เทียบเท่าการประกอบส่วนเวลาของ reduced source ใน semidiscrete interior: $TS_{0a}=G_iS_{ia}+(T^2-L_h)B_a$ เมื่อ operators สลับลำดับกันและใช้ boundary ที่เหมาะ. วิธีนี้ไม่ต้อง approximate $B'_a$ ในตัวเดินเวลา; ใช้ค่า analytic ของมันเพื่อ **ประเมิน** $p'_{0a}=G_iq'_{ia}+B'_a$ และแหล่งที่เกิดขึ้นจริง $S_{0a}^{\rm implied}=p'_{0a}-L_hq_{0a}-Q_hp_{0a}$. วัด correction ต่างจาก analytic $S_{0a}$ ในนอร์มของแหล่งเชิงเวลาใกล้ $t=.75$ โดยเว้นบริเวณใกล้ขอบ เป็นการทดสอบว่า correction ลดลงเมื่อ refine ไม่ใช่เรื่อง constraint เป็นศูนย์โดยนิยามเพียงอย่างเดียว.

แก้ trace reversal ก่อนหา Riemann. ตัวอ่านตรงใช้ $\partial_t G_z h_{0z}-(L_z h_{00}+\partial_t^2h_{zz})/2$ จาก RHS ของเมตริก ไม่ใช้ $-R_{xyxy}$ แทน. ตัวอ่านขวางคำนวณ $-R_{xyxy}$ จากอนุพันธ์เชิงพื้นที่ต่างหาก. เมื่อเปิด KO ตัวอ่านใช้อนุพันธ์เวลาจริงรวม dissipation และรายงานทั้ง $C_T=-p_{0a}+G_iq_{ia}+B_a$ และ $C_{\rm geom}=-\dot q_{0a}+G_iq_{ia}+B_a$. ทั้งสองจะตรงกันเมื่อ $Q_h=0$ เท่านั้น.

ใช้ `native` diagonal Laplacian เดิมหรือ `square` ที่คูณ $G_i^2$; ทั้งสองใช้ $G_xG_y$ สำหรับ transverse mixed derivative. `square` มี centered Nyquist zero; ทั้งสองมีขอบตรึงและไม่ได้รักษาสมการ boundary Bianchi โดยอัตโนมัติ. ทดสอบกล่องใหญ่และความละเอียดเวลาแยกจากการเปลี่ยนวิธี. ก่อนประเมิน waveforms ทดสอบสูตร C++ ทั้งสิบแหล่งด้วย general tensor contraction คนละ implementation: ที่หกจุด $\max|\Delta S|=2.437\times10^{-9}$, $\max|\Delta B|=8.527\times10^{-14}$. แนวคิด derivative compatibility มีตัวอย่างในงาน linearized gravity ไม่รับประกัน scheme ไม่เชิงเส้นนี้ [Di Bartolo et al.](https://doi.org/10.1063/1.1841483) · [Lindblom et al.](https://doi.org/10.1088/0264-9381/23/16/S09).

ทดลอง stencil ที่สาม `staggered`: ให้ index $i$ สลับกริดครึ่งเซลล์ตามแกน $i$; $q_{ab}$ และ $S_{ab}$ อยู่บน lattice $w_a\oplus w_b$, $B_a$ อยู่บน $w_a$. ใช้ $D_+=[27(f_{j+1}-f_j)-(f_{j+2}-f_{j-1})]/(24h)$ และ $D_-=-D_+^*$ ทั้งในวิวัฒน์และการอ่านค่า. $D_-D_+$ มี Fourier symbol $-[2\sin(kh/2)(1+\sin^2(kh/2)/6)/h]^2$ จึงไม่มี Nyquist zero แบบ centered square. ประเมิน analytic source ณ ตำแหน่งครึ่งเซลล์จริง ไม่ interpolate จากค่าอ้างอิง. แยกทดสอบการสะท้อนและ Fourier symbol ที่ $kh=.75,\pi$ ได้ความต่างสูงสุด $5.68\times10^{-14}$ ใน manufactured check. ขอบตรึงยังไม่เป็นขอบรักษา constraint และต้องทดสอบกรณี matched-box แยก.

## 2. สาเหตุที่สสารกรณี $\varepsilon=.03$ หยุดจริง

แยก diagnostics ของ summed outgoing CFL ออกจาก low-order cell mass โดยรักษาการอัปเดตเดิม. ที่ CFL .32 หยุดใน SSP2 ด้วย CFL เกินสี่จุดและมวลไม่ติดลบ. ที่ CFL .16 มี CFL เกินสี่จุดและมวลติดลบหนึ่งจุดในหางเชิงตัวเลขของเซลล์ที่ background เป็นสุญญากาศ: margin $-1.48491$, base mass $2.39387\times10^{-38}$ และ low-order mass $-1.32382\times10^{-38}$. เมื่อใช้ CFL .08 ค่า margin ที่ checkpoint สุดท้ายเป็นบวก แต่ไปต่อถึงได้เพียง $t=.46995305$ ก่อนชนตัวตรวจ `non-Lorentzian or invalid optical state` ซึ่งยังรวมหลายเงื่อนไข.

ทดสอบ 24 ฉลากเดิมแยกจาก solver log: ก่อนหยุดที่ .08 ค่าต่ำสุดของ screen singular value $.9653160$ และไม่พบการกลับ orientation. นี่ไม่ใช่สัญญาณ fold และยังไม่ได้แยกเงื่อนไขย่อยของ geometry, eikonal และ density ที่ทำให้หยุดครั้งหลัง. กรณี flat และ weak สอง seed รวมถึง accepted prefixes ของ .32/.16 ตรงกับไบนารีเดิมทุกไบต์. [หลักฐาน optical](../../research-mission/annular-balance-verification/optical-notes.md)

## 3. เกณฑ์คัดเส้นกำเนิดขอบฟ้าที่ใช้ได้โดยไม่ต้องเชื่อ solver สนามแรง

บนเส้นแสง achronal ใน 4 มิติ ให้ taper $f=1$ บนช่วงที่ตรวจและลดเชิงเส้นเป็นศูนย์ในระยะ affine สองด้าน $L_-,L_+$. Trace ของ null index form ให้ $\int R_{kk}\,d\lambda\le2(1/L_-+1/L_+)$ บนช่วงกลางเมื่อ null convergence เป็นบวกหรือศูนย์ที่ส่วนขนาบ. จะส่ง $L_-\to\infty$ ได้เฉพาะเมื่อรู้ past affine completeness ไม่ใช่คาดจาก chart. ถ้าใช้ screen direction แยกกัน เกณฑ์ตรวจ focusing จาก Weyl ได้แม้ trace Ricci เป็นศูนย์ [Fewster–Kontou](https://doi.org/10.1088/1361-6382/ab685b).

ตรวจบน exact one-arm pp โดยเปรียบเทียบกับ **point-Jacobi** ที่เริ่มจากจุด (ต่างจาก bundle ขนานในรอบก่อน): หนึ่ง probe ผ่าน annulus ที่ $\varepsilon=.006$ ให้ index รวม $-.0497881$ และพบ point-conjugate ที่ $v=15.2962691$. แกนสุญญากาศของเมตริกเดียวกันให้ directional index $-.0004$ แม้ $R_{kk}=0$. เส้นตัวอย่างนั้นจึงไม่คง achronality ตลอดช่วงที่ตรวจ. กรณีแบนควบคุมไม่พบ root. เกณฑ์นี้คัดเส้นที่เป็นไปได้ ไม่ได้สร้างส่วนต่อ ไม่รับประกัน compact generation และไม่ได้ตัดทุกเส้นในการชนสองลำ. [ที่มา ผลวัด และกรณี stationary shell](../../research-mission/annular-balance-verification/index_gate.md) · [Minguzzi](https://doi.org/10.1063/1.4893877)

เมื่อใดที่ได้เมตริกชนสองลำที่เชื่อถือได้ มีขอบล่างแบบไม่ต้องเลือกทิศ screen ก่อน: ตั้ง $a=\sqrt{\rho_1}k_1$, $b=\sqrt{\rho_2}k_2$ สำหรับลำบวกไม่ขนาน, $A=-a\cdot b>0$, $U=(a+b)/\sqrt{2A}$. สำหรับตัวกำเนิด null candidate $\ell$, จาก $x^2+y^2\ge(x+y)^2/2$ ได้ $R_{\ell\ell}\ge8\pi A(-U\cdot\ell)^2$ เมื่อ stress มีเฉพาะสองลำนี้. ขอบนี้ไม่เปลี่ยนเมื่อ rescale พารามิเตอร์ของ dust แต่ต้องอินทิเกรตด้วย affine parameter ของ $\ell$ จริง. ถ้าขอบล่างที่อินทิเกรตแล้วยังเกินเพดาน index แม้รวมความคลาด ก็ปฏิเสธ achronality ของเส้นนั้นได้โดยไม่ต้องสันนิษฐานว่าความโค้งเฉพาะทิศใดครอบงำ. ยังไม่ได้นำไปใช้กับตัวกำเนิดในส่วนต่อจริง.


## 4. Observed weak-field convergence (independent direct benchmark)

The L2 error is measured against the analytic retarded longitudinal benchmark at every native time stamp over 0 ≤ t ≤ 2.86, separately for each curvature readout. The 5% joint target is the same numerical threshold as the previous turn. Refinement below uses fixed CFL .32.

| dx | Base-grid edge | Direct L2 error | Transverse L2 error | Temporal source correction at t≈.75 |
|---:|---:|---:|---:|---:|
| 0.168 | 4.200 | 123.449% | 123.449% | 143.134% |
| 0.105 | 4.200 | 37.543% | 37.543% | 84.704% |
| 0.084 | 4.200 | 21.758% | 21.758% | 55.166% |
| 0.056 | 4.032 | 7.310% | 7.310% | 26.880% |
| 0.042 | 4.032 | 2.868% | 2.868% | 13.022% |

- At h=.042, both readouts give -0.006789012057 at t=2.8 (independent reference -0.006881713892) with maximum inter-readout difference 5.282e-16 over all snapshots. The maximum prearrival signal is 1.129e-09 of the reference peak, a numerical tail not a causal detection. The common agreement at h=.042 is more informative than the zero enforced constraint: balanced centered-square also closes the readouts to machine accuracy but retains 53.77% error at h=.056.
- At h=.084 and h=.056, the enlarged/reduced-box staggered controls give exactly the same two curvature histories in the saved CSVs. In the last refinement pair h=.056 to .042 the base-grid extent is held at 4.032. This tests the chosen observation window, not a general boundary condition for long or strong evolutions.
- On h=.042 the reconstructed temporal source still differs by 13.02% in the sampled source norm; the correction shrinks across refinement but is not negligible everywhere. The completion changes a reduced source on the mesh, not the physical continuum stress tensor. With KO=.012 on the native comparison lattice the adjusted constraint remains zero while the geometric one rises to 0.0742. The passing primary experiment has KO=0.

Fixed-mesh time check at h=.042: halving CFL from .32 to .16 yielded 2.723% and 2.723% waveform error. The change in either waveform on the common time grid is 0.990799% of the reference L2 norm. The late direct reading is -0.006680453813 and the direct/transverse gap over all 427 snapshots is 4.553e-15. Thus the 5% criterion passes at two time steps on this lattice. This qualifies the specified weak-coefficient experiment, not the fully coupled spacetime, a horizon, or a return to an earlier receiver event.
