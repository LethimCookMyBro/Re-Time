# Annular GH: แยก optical transport ออกจาก constraint feedback

คำถามของชุดนี้คือความคลาดของแรงไทดัลหลังขอบวงแหวนมาถึง เกิดจากการขนส่ง null dust หรือจากการที่ constraint error ป้อนกลับเข้าเมตริก การทดลองใช้คู่ข้อมูลวงแหวนเดิมและนาฬิกากลางเดิม แทนที่จะเปลี่ยนรูปชีพจรหรือใช้ผลการย้อนเวลาเป็นสมมติฐาน

## แหล่งสสารอันดับสองจากสมการขนส่ง

ใช้ $u=t-z$, $v=t+z$, $g=\eta+\varepsilon h_1+O(\varepsilon^2)$, $h_1=P f(u)du^2+P f(v)dv^2$, $q=-\Delta_\perp P/(16\pi)$. ให้ $F(s)=\int_{-\infty}^s f(a)\,da$ และ $J(s)=\int_{-\infty}^s F(a)\,da$. สูตรต่อไปนี้ใช้กับแต่ละ annulus แยกกัน ดูการตั้งข้อมูลใน [ANNULAR_2PM](ANNULAR_2PM.md).

สำหรับลำ $u$ เขียนเฟส $\phi=u+\varepsilon\phi_1$, $\phi_1=-P F(v)$. จาก eikonal ใช้ $k=-g^{-1}d\phi$ ได้ $k_0=2\partial_v$, $k_1=2P f(v)\partial_u+F(v)\nabla_\perp P$. เนื่องจาก $\operatorname{tr}_\eta h_1=0$ ความต่อเนื่องที่อันดับสองให้

$$2\partial_v\rho_2=-2q P f'(u) f(v)-f(u)F(v)\nabla_\perp\cdot(q\nabla_\perp P).$$

บังคับให้ correction หายก่อนอีกลำมาถึง จึงได้

$$\rho_2=-qP f'(u)F(v)-\tfrac12 f(u)J(v)\nabla_\perp\cdot(q\nabla_\perp P),$$

$$T_{2,u}=\rho_2\,du\otimes du+q f(u)\bigl(d\phi_1\otimes du+du\otimes d\phi_1\bigr).$$

สลับ $u,v$ สำหรับอีกลำ ทั้งสองให้ $T_{2,ij}=0$ เมื่อ $i,j=x,y$ และ $\operatorname{tr}_\eta T_2=h_1^{ab}T_{1,ab}$ ไม่ใช่ $\operatorname{tr}_\eta T_2=0$. แม้ฝั่งตรงข้ามสิ้นสุดแล้ว $F$ ยังเป็นค่าคงที่และ $J$ ยังเพิ่มเชิงเส้น จึงห้ามบังคับให้ $T_2$ รองรับเฉพาะช่วงที่พัลส์ซ้อนกัน. บนสไลซ์ $t=0$ correction ของ stress เป็นศูนย์เมื่อ $u,v$ มีเครื่องหมายตรงข้าม แม้ analytic phase ในบริเวณที่ไม่มีสสารอาจต่างจาก phase เริ่มต้นของ solver.

โหมด `pm2` ใช้ $\varepsilon T_1+\varepsilon^2T_2$ โดยประเมิน divergence ขวางแบบ analytic จาก seed; primitive $F,J$ ใช้ตาราง piecewise linear เดียวกัน. ใช้ตัววิวัฒน์เมตริกไม่เชิงเส้น SSPRK3, KO, ขอบ และตัวอ่านความโค้งเดิม แต่ไม่เดิน optical phase หรือ density. ช่องสถิติการขนส่งใน JSON เป็น `null` (ค่า placeholder ใน raw CSV จาก format เดิมไม่ใช่หลักฐานความเป็นบวกหรือสมดุลมวล). Stress ที่ตัดอนุกรมนี้สอดคล้องกับ Bianchi ถึงอันดับสองเท่านั้น; `pm2` ไม่ใช่คำตอบ Einstein–matter แบบเต็มที่แอมพลิจูดจำกัด. โหมด `fct` ยังคงใช้การขนส่งเดิมและ damping เริ่มต้นที่ 1.

## ทำไมการเปลี่ยน damping จึงช่วยแยกสาเหตุ

ให้ $C_a=g^{bc}\Gamma_{abc}$ และ $\kappa_d$ ปรับ damping เท่านั้น (ไม่ใช่ surface gravity). ในสมการ GH ของ $h_{2,ij}$ พจน์ damping เพิ่ม $-\kappa_d\delta_{ij}C_t^{(2)}$ ทางขวาของ $\Box h_{2,ij}$ ที่อันดับสอง ใช้ $\mathcal L(h)=\partial_{xy}h_{xy}-(\partial_{yy}h_{xx}+\partial_{xx}h_{yy})/2$ จะได้

$$\Box\mathcal L(h_2)=-2D+\tfrac12\kappa_d\Delta_\perp C_t^{(2)},$$

โดย $D=(\Delta H)(\Delta K)-\mathrm{Hess}(H):\mathrm{Hess}(K)$ จากคำตอบ retarded เดิม. สสารอันดับสองไม่เข้าแหล่งขวางโดยตรง แต่อาจเปลี่ยน $C_t$ ที่ตาข่ายคำนวณ แล้ว damping ป้อนผลนั้นกลับ. ในคำตอบ continuum ที่รักษา constraint พจน์นี้หาย. การปิด damping จึงเป็น **การควบคุมเพื่อแยกสาเหตุ ไม่ใช่การแก้ solver สนามแรง**. [Lindblom et al., Eq. (4), (17)](https://doi.org/10.1088/0264-9381/23/16/S09) · [Gundlach et al.](https://doi.org/10.1088/0264-9381/22/17/025)

## ขอบเขตทางฟิสิกส์และวรรณกรรม

- การอนุรักษ์ลำ geodesic แยกกันก่อน caustic ใช้สมการเดียวกับ [Touati, Eq. (1.4)](https://doi.org/10.1007/s40818-025-00213-3) แต่ไม่ได้รับรองการต่อลำผ่าน fold. Caustic คือการเสีย rank ของ congruence ไม่เท่ากับ curvature singularity โดยอัตโนมัติ ดังตัวอย่างใน [Harte–Drivas](https://doi.org/10.1103/PhysRevD.85.124039).
- [Rinne–Lindblom–Scheel](https://doi.org/10.1088/0264-9381/24/16/006) ใช้ large-radius reference แยกผลของ boundary condition. ขอบตรึงของโครงการยังไม่ผ่านการรับรองแบบนั้น. [Blackstad–Raj–Venugopalan (2026)](https://arxiv.org/abs/2608.27585) มีการคำนวณ null-geodesic stress และ tidal response แต่เป็นช็อกอิมพัลส์พลังงานต่างกันและอ่านรังสี ไม่ใช่วงแหวนเรียบคู่พลังงานเท่ากัน. สองฉบับนี้เก็บใน [PAPER manifest](../../PAPER/annular-pm-control/MANIFEST.json).
- Solver ยอมรับเฉพาะ $g^{00}<0$ จึงมี $\nabla t$ แบบ timelike: ทุกเส้นเหตุอนาคตมี $t$ เพิ่มอย่างเคร่งครัดใน chart ที่ยอมรับ เลยปิดลูปในโดเมนที่คำนวณไม่ได้. การหยุดของ chart เองไม่พิสูจน์ horizon หรือความเสียหายทางกายภาพ. เป้าหมายยังเป็นการทดสอบการต่อเรขาคณิตที่ regular และเข้าถึงได้จากสถานีภายนอก ไม่ใช่การให้ solver แสดง CTC ใน chart ซึ่งห้ามไว้ตั้งแต่สมมติฐาน.


## Measured paired runs

The quantity in the table is the same-clock contrast $\Delta E_{zz}/\varepsilon^2$ at $\tau=2.8$, with retarded reference -0.006881714. The interaction is (FCT1-PM1) - (FCT0-PM0) on the same grid and amplitude.

| dx | eps | FCT damping=0 | FCT damping=1 | Prescribed damping=0 | Prescribed damping=1 | Stress x damping interaction |
|---:|---:|---:|---:|---:|---:|---:|
| 0.168 | 0.00075 | -0.003784326 | -0.002931945 | -0.003820249 | -0.007280697 | +0.004312829 |
| 0.084 | 0.00075 | -0.006649833 | -0.002784764 | -0.006737985 | -0.006219905 | +0.003346988 |
| 0.168 | 0.006 | -0.003576052 | -0.001166690 | -0.003855913 | -0.006466986 | +0.005020435 |

- Finest weak case: the FCT/prescribed difference is 8.81525e-05 with damping off and 0.00343514 with damping on (ratio 39.0). The corresponding late FCT reference errors are 3.37% and 59.53%. These are not global waveform error percentages. In the same finest undamped FCT run the maximum absolute discrepancy over eight stamps is 0.0021835; at 2.65 it reads +.001330 vs +.003513, so late agreement alone does not certify the waveform. Smaller GH core maxima with damping (1.194e-06 to 1.026e-06 for FCT) did not improve this late curvature metric. The finite grid interaction decreased under refinement but remained large; the exact mode/amplitude split beyond the tested pairs is open.
- Independent transverse tensor control with identical SSPRK3, KO and default projector gives -.006759797 on the finest grid, 1.77% late error. This isolates the old RK4 vs SSPRK3 choice from the large FCT/PM by damping interaction. The default new binary vs archived solver reproduces both coarse CSVs and report byte-for-byte.
- There is a distinct observer failure mode: for a manufactured pure gauge $h_{ij}=G_i\xi_j+G_j\xi_i$ with the fourth-order centered gradient $G_i$, the default projector uses $G_xG_y$ but not $G_i^2$ on the diagonal terms. It gives apparent curvature -.348050739 at $dx=.084$ per unit gauge scale while a fully composed projector gives $1.421\times10^{-13}$. This does not measure leakage on the actual GH history. The composed projector worsened the exact-tensor late benchmark at that same grid from 1.77% error to 16.08%; it has not replaced the default.
- A prescribed-source C++ harness verifies coefficient mixed trace, covariant divergence, absence of $T_{2,ij}$ and the initial correction, and a nonzero tail after the opposite wave. Production regression keeps the default source and damping unchanged. See the saved raw runs and [verification](../../research-mission/annular-pm-control-verification/VERIFICATION.txt).

**Decision:** the tested solver's paired curvature is sensitive to a coupling of optical stress discretization and GH constraint damping. The data reject an explanation based only on the time integrator, and do not support simply disabling damping. Next isolate the measured constraint feedback by driving a separate scalar with the actual paired $\Delta_\perp(C_{t,+}-C_{t,-})$ history, compare to an independent direct central tetrad $R_{0z0z}$ and require agreement over the full waveform with matched boundaries. Monitor optical Jacobians before lifting the caustic cutoff. NOT_QUALIFIED_FOR_STRONG_FIELD; no physical earlier bit was demonstrated.
