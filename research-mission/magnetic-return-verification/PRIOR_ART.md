# การคืนกลับในสนามแม่เหล็กสองศูนย์: งานเดิม ข้อจำกัด และตัวตรวจ exact

**คำถาม:** มีคำตอบ Dirac สองศูนย์ที่ใส่แทน return matrix จากปากหนึ่งไปอีกปากของ MMP ได้แล้วหรือไม่? **จากแหล่งปฐมภูมิที่ตรวจ พบคำตอบ exact ของปัญหาข้างเคียง แต่ไม่พบคำตอบของ boundary-value problem นี้**: ใช้ pure magnetic, massless Weyl operator, เปิดทางสู่อนันต์และใช้ช่องปากคอกำหนด incoming/outgoing flux. ไม่มีข้อสรุป priority จากการค้นแบบเจาะจงนี้. ด้านล่างมี exact transverse check สำหรับทดสอบ solver โดยไม่สมมติว่าโหมดเดินตามเส้นสนามได้สมบูรณ์.

## สิ่งที่แหล่งต้นฉบับยืนยัน

- [Maldacena, Milekhin & Popov, §§2–3, Appendix E](https://arxiv.org/html/1807.04726v3#A5): บนปากทรงกลม isolated magnetic flux ให้ angular chiral zero modes จำนวน q; Eq. (3.13) ให้ two-centre Aφ ใน exterior ระดับนำ. สำหรับภายนอก Appendix E เริ่มจาก squared Dirac operator ที่มี spin term แล้วประมาณ *scalar part* ใกล้เส้นสนาม; spin cancellation เป็นเหตุผลในภาพ Landau. Eq. (E.27) เปรียบเทียบ transverse oscillator scale กับ barrier height และแยก bulk νq≫1 ออกจาก fringe νq=O(1). นี่คือผลของผู้เขียน ไม่ใช่การค้นพบใหม่ของโครงการ และไม่ได้ให้ scattering phase, finite-energy leakage matrix หรือ control แบบ uniform ทั้ง q ช่อง.
- [MMP §6.1 และ Appendix G](https://arxiv.org/html/1807.04726v3#S6.SS1): ปากคู่ที่ดึงดูดกันใน flat space ไม่มี static two-body equilibrium ตามสมมติฐานนี้. สำหรับวงโคจร Ω=2√(r_e/d³), ต้อง Ωℓ≪1 เพื่อแช่รูปทรงระหว่างเวลาคอ; q^(5/3)ℓ_P≪d≪q^(5/2)ℓ_P เป็น *parametric window* ในการประมาณของผู้เขียนที่ตรึง gauge coupling ไม่ใช่ขอบตัวเลขสากล. หากตรวจ orbit label ที่ใช้เวลารวม L_j=πℓ+b_j ต้องประเมิน ΩL_j แยก โดยเฉพาะปลายสนามยาว; เงื่อนไขสำหรับ detector/dwell time ยิ่งต่างออกไป. §6.1.1 ระบุว่าการหมุนทำลาย m conservation แต่ fermion screening ลด drift จาก leading induced electric field. การเก็บภาพถ่าย frozen magnetic ไม่ได้เป็นการแก้ co-rotating Maxwell–Dirac.
- [Freivogel, Fumagalli & Tomašević §4.3.1](https://arxiv.org/html/2606.12528v2#S4.SS3.SSS1): ใน spherical throat reduction, gauge field ทำให้ flavor singlet มี effective mass และปล่อย q−1 relative combinations ไม่ถูก barrier นี้. นับ **คนละสิ่ง** กับ q−1 square-integrable zero modes บน magnetic plane และกับ coherent return fraction: ไม่ได้บอกว่า transverse channels ณ จุดระหว่างปากเชื่อมกับ physical receiver โดยไม่มี loss. Efficiency ของ real fermion probe ไม่เท่ากับ sign/magnitude ของ vacuum Casimir force.
- [Aharonov & Casher (1979)](https://doi.org/10.1103/PhysRevA.19.2461), [Erdős & Vougalter, Theorem 3.1](https://arxiv.org/abs/math-ph/0109015v1): planar Pauli/Dirac zero modes แก้โดย holomorphic function คูณ magnetic envelope; สำหรับ smooth dipole middle plane มี flux q quanta เป็นจำนวนเต็มบวก และ decay ที่ใช้ในการนับนี้ จำนวนปกติใน L²(R²) คือ q−1 ไม่ใช่ q. Polynomial ที่ขอบมี logarithmically divergent norm. ต่างจาก compact flux sphere และต่างจาก 3D scattering threshold.
- [Erdős & Solovej (2001)](https://arxiv.org/abs/math-ph/0001036v1) สร้าง exact 3D Dirac kernels ด้วย spin geometry/conformal transformation สำหรับกลุ่ม magnetic fields เฉพาะ. ผล existence/degeneracy ไม่ใช่ flux-count universal บน R³. [van Baal (2002)](https://arxiv.org/html/hep-th/0202182) สร้าง normalizable zero-energy chiral state ของ **Abelian BPS dipole**: มี temporal component/Higgs field จากเงื่อนไข self-dual. ตัด A₀ ออกแล้วไม่ใช่สมการเดียวกัน. แม้จะมี L² zero eigenfunction จริงก็ยังต่างจาก unit-flux incoming state ที่ E>0.
- [Vento & Traini (2020), Eqs. (14)–(25)](https://doi.org/10.1140/epjc/s10052-020-7618-2): คำนวณ charged plane-beam scattering off monopole–antimonopole; finite separation integral ที่ทำ exactly เป็นส่วนของ **Born approximation**, ไม่ใช่ exact two-port Dirac S-matrix. Spin-independent component equation (25) ของการประมาณนั้นก็ไม่แทน full Pauli spin coupling ที่สำคัญต่อ LLL. ผล dσ/dΩ จากภายนอกไม่ใช่ mouth-to-mouth T.

[คลังต้นฉบับ 5 ฉบับ](../../PAPER/magnetic-return/MANIFEST.json): ตรวจชื่อ/metadata, first-page text เมื่อมี, identifiers และ SHA-256 เทียบ PDF 285 ไฟล์ที่มีอยู่ก่อน; เปิด PDF ที่เก็บกลับทุกไฟล์. Aharonov–Casher เป็นภาพสแกนจากหน้า publications ของผู้เขียน ตรวจภาพหัวกระดาษชื่อเรื่อง ผู้เขียน วารสาร และเดือน/ปีโดยตรง. MMP และ 2606.12528 มีในคลังก่อนแล้ว; ไม่ทำสำเนาเพิ่ม.

## ตัวตรวจ exact ที่ได้จาก potential ของ MMP ไม่ใช่ค่า transmission

ให้ระยะระหว่าง monopole คือ d และใช้ bispherical coordinates (τ,η,φ),

    D=cosh τ−cos η,   h=(d/2)/D,
    ρ=h sin η,   z=h sinh τ,
    dl²=h²(dτ²+dη²+sin²η dφ²).

τ ไม่ใช่เวลา. สำหรับ spin frames ที่ identify ด้วย Weyl map, ψ_flat=h⁻¹χ (ในสามมิติเชิงพื้นที่), และ D_flatψ=Eψ เท่ากับ D_cyl χ=E h χ. Flux ผ่านใบ τ คงที่คำนวณในทั้งสอง frame ตรงกัน: h² จากพื้นที่หัก h⁻² จาก current. At E=0 geometric weight หาย แต่ spatial infinity ของ scattering problem คือ puncture (τ,η)=(0,0); ปิดจุดนี้โดยไม่กำหนดเงื่อนไข asymptotic จะเปลี่ยนปัญหา. ใบ τ≠0 เป็น compact two-sphere รอบปากด้านใดด้านหนึ่ง; normal ที่ใช้เป็น +∂τ ตลอด ไม่ใช่ outward normal ของทรงกลมทั้งสองพร้อมกัน.

ตั้ง t=sin(η/2), c=cos(η/2), b=sinh(τ/2), a=cosh(τ/2), x=√(b²+t²). ใช้ charge convention −i∂φ−Aφ และเลือก orientation ของ Eq. (3.13) ซึ่งให้

    Aφ=−q a t²/x,     ∫ Aφ dη/sinη = −q atanh(x/a) + const(τ).

ตรวจ flux: Aφ→0 ที่เหนือ และ Aφ→−q ที่ใต้. Switching gauge at the south axis shifts m by an integer q; spectrum, norms และ flux ต้องไม่เปลี่ยน. บนใบ regular นี้ angular Dirac kernel ใน rotating spin frame มี chirality เดียว ใช้ m=−j−1/2, j=0,…,q−1. Nonzero spinor component คือ

    f_j=C_j(τ) e^(imφ) [sinη]^(-1/2)
                   tan(η/2)^(j+1/2) exp[−q atanh(x/a)].

ตรวจโดยตรงจาก (∂η+cotη/2+(m−Aφ)/sinη)f_j=0; เหลือ polar powers η^j และ (π−η)^(q−1−j), และมี q ช่องบน compact leaf. เมื่อ |τ|→∞ หลัง normalize แล้วได้สูตร monopole บน round sphere. Half-integer m เป็น spin-frame convention; ไม่ต้องใส่ minus sign เป็น Wilson loop โดยอัตโนมัติ. ที่ τ≠0 angular scalar probability อยู่ใน measure dΩ ของ cylinder ตามที่นิยาม χ.

สำหรับ P(τ) โปรเจกเตอร์บน transverse kernel ใน fixed cylinder Hilbert space, ทุก j ต่าง m จึงไม่ผสมกันภายใต้การเลื่อน τ ด้วย axial symmetry. เลือก C_j จริงและ phase คงที่ได้ แล้ว ⟨f_j,∂τ f_j⟩=0. อย่างไรก็ดี transverse profile เปลี่ยนเข้า complement: จาก ∂τ atanh(x/a)=b/(2x) ได้

    ||(1−P) ∂τ f_j||² = (q²/4) Var_j[b/x].

นี่คือ squared derivative norm ต่อ coordinate τ *ไม่ใช่* leakage probability, transition rate หรือ error bound ของ adiabatic approximation. สนามไม่จำเป็นต้องตั้งฉากกับ bispherical leaves; Eh และ nonzero angular modes ยังอยู่ใน 3D equation. การเลือก section/gauge อื่นต้องแปลง spin/gauge connection พร้อมกัน.

ตรวจ numerical ของ identity โดย Gauss–Legendre บน η∈[0,π], สอง grid (128 และ 256 nodes), คำนวณ normalization ด้วย log[(a+x)/c] แทน atanh(x/a), ทวน finite-difference ของ *normalized* f_j ที่ τ±2×10⁻⁵:

| q,j,τ | variance formula | squared difference-quotient norm (256 nodes) |
|---|---:|---:|
| 8,0,0.4 | 0.370672540755 | 0.370672540746 |
| 8,3,0.4 | 0.152034452550 | 0.152034452404 |
| 8,7,0.4 | 0.008901064226 | 0.008901064220 |
| 32,15,1 | 0.489337911288 | 0.489337911153 |

สุดท้าย ณ τ=0, h∼d/η² และ f_j∼η^j เมื่อเข้า puncture. สำหรับ spherical spinor ที่จำกัดบน plane ด้วย **2D** conformal law h^(-1/2)f_j, flat planar norm จึงเท่ากับ ∫h|f_j|²dΩ∼∫η^(2j−1)dη. ช่อง j=0 เป็น marginal logarithmic resonance (ไม่ normalizable), j=1,…,q−1 มี finite norm. สำหรับ frequency term ของ **3D** cylinder equation, ||hf_j||²∼∫η^(2j−3)dη จึงมี log เพิ่มที่ j=1 (และ power divergence ที่ j=0). การมี finite first expectation อย่างเดียวไม่รับรอง second moment. ข้อสรุปนี้ไม่ประกาศว่า j=1 หายจาก actual scattering; มันระบุว่าห้ามใช้ finite-matrix perturbation ซึ่งต้องการ ||h f_j||<∞ กับช่องนั้นโดยไม่ตรวจ continuum.

**เกณฑ์ตัดสิน:** ภาพ fixed geometry ที่มี m conservation ใช้ยืนยัน flux, gauge patch, เข็มขัด bulk/edge และ convergence ที่ infinity ได้ แต่ต้องแยก transmission ขาเดียว, spin phase เมื่อปิดวง, และ vacuum determinant ที่รวมช่องอื่น. การรั่วจาก projected subspace ไม่ใช่การสูญเสีย norm ของ full scattering operator; การแทนผลต่างของ open/closed continuum determinant ด้วยเลข |T|² ตัวเดียวไม่มีเหตุผล. เมื่ออยู่ในช่วงวงโคจรที่ใช้ไม่ได้หรือเวลาที่นานกว่า stationarity window ควรรายงานว่าแบบจำลองนั้นยังไม่ตัดสินแรงพยุง ไม่ใช่ว่าคอปิดหรือมีสัญญาณย้อนเวลา.
