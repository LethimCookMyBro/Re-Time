# ตรวจแหล่งปฐมภูมิ: vacuum stress ที่จุดสะท้อนของคอ

**ข้อสรุป.** เราแยกผลจากการเปลี่ยน Weyl factor ออกจากผลของสถานะบน optical geometry ได้แน่นอน *ที่กึ่งกลาง* โดยไม่สมมติว่าคอมีสุญญากาศเดียวกับ Einstein static universe (ESU). สำหรับ trace shoot ที่ตรึงไว้ สุญญากาศบน optical geometry จะต้องให้ radial-null stress เท่ากับ **−0.0004916027822** เพื่อพยุงคอ ขณะที่ค่า ESU รัศมีหนึ่งคือ **+0.0002814477323**. สองค่านี้ไม่ใช่ความเค้นที่วัดได้บนคอ: ค่าแรกเป็นความต้องการของสนาม Einstein และค่าหลังเป็นตัวตรวจเครื่องหมาย; การตัดสินใช้ mode sum จริงบนคอ. ปริมาณความเค้นในบันทึกนี้เป็นต่อสเกลาร์จริงหนึ่งชนิด หน่วย ℏ/a⁴ ยกเว้นที่ระบุเป็นอย่างอื่น.

## แหล่งใดใช้ทำอะไรได้

- [Arrechea, Breen, Ottewill, Pisani & Taylor (2025), §§ II–V](https://arxiv.org/html/2409.04528v2): mode sum ศูนย์อุณหภูมิและค่า RSET บน ERN. Eq. (7) ไม่ใช่ Eq. (8) เป็นสมการ parametrix; ข้อความใต้ Eq. (82) ระบุ **ℓ=M** สำหรับสเกลาร์ไร้มวล. Eqs. (84)–(86) แยกการเปลี่ยน prescription ออกจากการเปลี่ยนสัมประสิทธิ์โน้มถ่วงจริง. ข้อมูลรูปบน ERN เป็นตัวเทียบผ่าน complete conformal image เท่านั้น; Eq. (2) ใช้ radial chart ของ black hole ไม่ใช่ chart ทั่วไปที่ lapse กับ radial metric เป็นอิสระ. [Brown & Ottewill (1985)](https://doi.org/10.1103/PhysRevD.31.2514) ให้กรอบ finite Weyl action; ห้ามใช้กฎ classical rescaling เพียงตัวเดียว.
- [Décanini & Folacci (2008), §§ III.3, IV.1.3](https://arxiv.org/html/gr-qc/0512118#S3.SS3): สัมประสิทธิ์ Hadamard แบบ covariant และความกำกวมจาก local conserved tensors. ใช้ Eqs. (107)–(109) ด้านล่าง. Conservation-restoring term ที่เป็นสัดส่วนกับ metric หายจาก null projection ไม่ได้แปลว่าจะตัดมันทิ้งจาก trace หรือ diagonal component ได้.
- [Moretti (1997), closed ESU §1](https://arxiv.org/html/hep-th/9706191#S1) และ [Herdeiro, Ribeiro & Sampaio (2008)](https://arxiv.org/abs/0711.4564v2): การหาค่า local stress ด้วย zeta/Abel–Plana และผลของ gravitational counterterms. ใน subtraction ที่ใช้ที่นี่และไม่มี finite curvature stress เพิ่มเติม สเปกตรัมบน round three-sphere คือ λ_j=j/b, multiplicity j², j≥1, จึงได้ E=ζ(−3)/(2b)=1/(240b). หารด้วยปริมาตร 2π²b³ ให้ ρ=1/(480π²b⁴), p=ρ/3. ค่า ESU ไม่คงเดิมหากเปลี่ยน physical R² coupling. นี่ไม่ใช่ thermal Casimir หรือ cyclic spatial dimension บน actual shoot.
- [Ottewill & Taylor, BR Green function](https://arxiv.org/abs/1209.6080) และ [Butcher (2014), long ultrastatic throat](https://arxiv.org/abs/1405.1283): เป็นรูปทรง/สถานะมาตรฐานที่ต่างกัน; symmetry ให้ zero radial null ใน product limit ไม่ได้ให้ค่าในคอสองปลายที่โค้งไม่คงที่.
- [Hochberg, Popov & Sushkov (1997), Eq. (4)](https://arxiv.org/html/gr-qc/9701064): รายงาน numerical wormhole ที่มี shape และ lapse สองฟังก์ชัน แต่สิ่งที่นำไปแก้สมการคือ *analytic approximation* ของ RSET. ไม่ใช่ค่า RSET ของ ground state จริงสำหรับ prescribed charged geometry นี้; Planck-scale oscillations ก็ไม่ใช่เสถียรภาพของคอ. การค้นแบบมุ่งเป้าครั้งนี้ไม่ใช่การยืนยันว่าไม่มีงานก่อนหน้าอื่น.

[PDF manifest](../../PAPER/throat-source/MANIFEST.json): ตรวจ SHA-256 ของ PDF เดิม 281 ไฟล์ ฉบับใหม่ตรวจ arXiv ID กับหน้าแรก/metadata แล้วเปิดกลับและตรวจจำนวนหน้า/bytes/hash. เก็บใหม่สามฉบับ (Moretti ESU 22 หน้า, Herdeiro et al. 37 หน้า, Hochberg et al. 12 หน้า); Arrechea, Décanini–Folacci, BR และ Butcher ใช้ไฟล์เดิม. Moretti ESU (hep-th/9706191) เป็นคนละ preprint กับงาน formalism hep-th/9705060 ที่มีอยู่แล้ว.

## 1. Null projection บน ultrastatic optical geometry

ให้ dŝ²=−dt²+dX²+s²dΩ², s′(0)=0, P=−s″/s, Q=(1−s′²)/s²; prime ในส่วนนี้คือ d/dX. สำหรับ ground state ที่ไม่มี thermal occupation ประเมิน decaying canonical mode ที่ปลายขวา m=−u′/u, W=ζ²+V_j, V_j=j(j+1)/s²+s″/s+Ŕ/6. ความสมมาตรให้ Green function ที่กึ่งกลางต่อ partial wave เท่ากับ 1/(2s²m). สำหรับ k=e_t+e_X และการแยกตามเวลา imaginary δ ที่ระยะจริงไม่เป็นศูนย์ ตัวคูณใน integrand ของ bare radial-null stress คือ

    −[ζ²+(1−2ξ)m²+2ξW] / (2s²m),     ξ=1/6.

ใส่ measure (2j+1)/(4π) dζ/π และ cos(ζδ) สำหรับ ζ≥0. สูตรนี้มาจาก (∂_kφ)²−ξ∇_k∇_k(φ²)+ξR_kk φ²; mixed spatial derivative ของ two-sided Green kernel เป็น −m² เท่าของ kernel (ไม่นับ coincidence contact ที่ δ≠0); diagonal spatial derivative² เป็น 2(W−m²−s″/s) เท่า. Ricci term R_kk=−2s″/s จึงหัก s″/s จาก improvement ได้พอดี. Fourier integral ของส่วนที่เป็น contact ต้องตีความเป็น distribution; ห้ามสลับลิมิต ผลรวม และอินทิกรัลที่ยังไม่ได้ regularize.

ให้ H=(U/σ+V log(σ/L²))/(8π²), 2σ=δ² บนเส้นเวลา geodesic ที่กึ่งกลาง. ถ้า x,x′ อยู่ในทิศ radial เดียวกัน ให้ h=x−x′ และ c=(x+x′)/2. ที่ศูนย์ radial-null operator เขียนเป็น ∂δ²−∂h²+(1/4−ξ)∂c²+ξR_XX (อนุพันธ์กำลังสอง). ใน ultrastatic product 2σ=δ²+h² และ U=1+R_XX h²/12+O(h³). สำหรับ conformal scalar เทอม δ⁻² จึงหักล้าง. Eq. (108) ให้ v_{0XX}=−P″/180 ที่ศูนย์: R_XX=2P, R_AA=P+Q ใน orthonormal basis, Q″=−2P(P−Q), □R_XX=2P″. Eq. (109) ให้ [v₁]=[4P″+2(Q²−P²)]/720. อนุพันธ์ของ σ log σ จำเป็นแม้ trace จะไม่ปรากฏใน null projection. รวมแล้ว

    8π² D_kk H = 16/δ⁴ + (P″/180) log[δ²/(2L²)]
                        + (2P″+Q²−P²)/180 + o(1).

ESU: P=Q=1/b², P″=0 จึงเหลือเฉพาะ pole แบบ Minkowski. Optical RN bridge: P=−1/2,Q=1,P″=3/4 ทำให้มี logarithm จริง. บน trace shoot ก็มี P″≠0: การลบ bare ESU ไม่ทำให้เหลือ integral ของ stress ที่ converge.

## 2. Weyl correction ที่ center และ subtraction scale

เมตริกจริง g=−N(y)²dt²+dy²+R(y)²dΩ². กำหนด ĥ=(N₀/N)²g, T=N₀t และ dX=N₀dy/N. ค่านี้ทำให้ conformal factor Ω=N/N₀ มี Ω=1, Ω′=0 ที่ center. เมื่อกระจายทั้งสองจุดตามเวลาและอยู่ที่ y=0, G_g=(ΩΩ′_point)⁻¹G_ĥ. อนุพันธ์ cross term ของ Ω หาย และผลจาก −ξ∇kk ของ diagonal φ² ถูกยกเลิกพอดีด้วย ξR_kk สำหรับทั้ง k แนว radial และ angular. ดังนั้น *bare projections ที่ split อยู่* ของสองเมตริกเท่ากันในหน่วยกึ่งกลาง; ผลต่างเมื่อ renormalize จึงมาจาก D H_ĥ−D H_g ไม่ใช่ความเท่ากันระหว่าง state บนสอง optical geometries ที่ไม่ isometric.

ให้ n=N″/N,r=R″/R,n₄=N⁽⁴⁾/N,r₄=R⁽⁴⁾/R โดย prime ในสมการนี้คือ *physical proper distance y*. Hat spatial jets ที่กึ่งกลางเป็น r̂=r−n และ r̂₄=r₄−n₄+2n²−2nr. แทนใน local singular terms ข้างต้นกับ [covariant temporal transport](hadamard_jets.py); log coefficients ตรง เพราะ Weyl factor เท่าหนึ่งที่จุด. เมื่อใช้ physical subtraction length เดียวกันและไม่เพิ่ม finite curvature tensors ได้ผลต่อชนิดสนามที่ center:

    (ρ+p_r)_g − (ρ+p_r)_ĥ = (n₄−5n²+8nr)/(1440π²),
    (ρ+p_t)_g − (ρ+p_t)_ĥ = (4nr−4n²)/(1440π²).

ตัวตรวจ global BR รัศมีหนึ่งกับ fast falloff: n=n₄=1,r=0; offset ทั้งคู่คือ −1/(360π²) ซึ่งหัก ESU null ได้ศูนย์. BR ไม่ได้ force actual state ให้เป็น ESU. ค่า diagonal BR ที่เข้ากันคือ Tᵃ_b=δᵃ_b/(2880π²) สำหรับ unit radii (p_r>0, ρ<0).

**สำคัญเรื่อง factor 2:** [Arrechea Eq. (7)](https://arxiv.org/html/2409.04528v2#S2.E7) ใช้ log(2σ/ℓ²), ไม่ใช่ log(σ/ℓ²). ใน convention ข้างต้นต้อง L=ℓ/√2 จึงให้ log(δ²/ℓ²). สำหรับ original ERN และ conformal images ที่ใช้ค่าอ้างอิงเดิมให้ ℓ=M; เมื่อใช้หน่วย throat a=2·2^(1/4)M ของ p=4 bridge ต้องใช้ ℓ/a=2^(−5/4). สำหรับ trace shoot a=M=1 ใช้ ℓ/a=1. หากเดิมนำ L=ℓ มาใช้ การแก้ไขทำให้ *renormalized stress* เปลี่ยน −c log 2/(8π²), c คือ log coefficient ของ 8π²D H. บน p=4 bridge c_r=1/240,c_t=1/96 จาก optical ERN geometry ข้างต้น ดังนั้นผลแก้คือ −3.658×10⁻⁵ และ −9.144×10⁻⁵ ตามลำดับ (ในหน่วย throat). นี่เป็นการทำให้ prescription ตรงกัน ไม่ใช่ free parameter สำหรับ fit.

## 3. เป้าที่ตรวจย้อนกลับจาก geometry และ finite physical response

ด้วย a=M=1, ε=n_species Gℏ/a²=π/1000, η=1/32768, δ_Q=1/360000, d=−1.91853712143×10⁻⁵ บน [fixed trace shoot](../optical-rn-gate-verification/TRACE_SHOOT.md), เขียน S=R₄(curvature scalar) เพื่อไม่สับสนกับ radial fourth jet. ได้ n=0.999944520060245, r=η, n₄=0.999644939146726, r₄=0.000030501830205715. คำนวณจาก r₄=η F_RR/2 และ n₄=n²−2r₄−4nr−2r−S″/2 โดย S″=3.39015816760×10⁻⁹. Two exact local Weyl offsets: **−0.0002814165021793** (radial), **−0.0002814079151730** (angular). การแทน ESU ในที่ที่ไม่ใช่ ESU จะทำนาย +3.1230×10⁻⁸ สำหรับ radial null; ค่านี้เป็น *negative control* ไม่ใช่ผล numerical vacuum บนคอ.

| ปริมาณที่ Einstein minus classical Maxwell ต้องการ | หน่วย 8πGa² (รวมชนิดสนาม) | ต่อ scalar, หน่วย ℏ/a⁴ |
|---|---:|---:|
| p_r | +0.00000277777777778 | +0.0000351809665425 |
| ρ+p_r | −0.00006103515625 | −0.000773019284381 |
| ρ | −0.000063812934028 | −0.000808200250923 |

ดังนั้น required optical radial null = −0.0004916027822013 คิดเป็น **−1.746693** เท่าของ round ESU null (ไม่ใช่อัตราส่วนของ stress ที่คำนวณจริง). หากคำนวณ on-shell vacuum แล้วได้ค่าประมาณศูนย์ในหน่วยเหล่านี้ การเปลี่ยนชื่อ subtraction scheme พร้อม matching gravitational couplings จะไม่ขจัด gap.

วัด sensitivity โดยนิยามการเพิ่มเทอมบน **ด้านความเค้น** เป็น `ΔT/ℏ=c_C H^(1)+c_R E_(R²)` โดย H^(1) คือ Arrechea Eq. (85) และ E_(R²)=−H^(2)=2S R_ab−g_ab S²/2+2(g_ab□−∇_a∇_b)S. ที่ศูนย์ H^(1)_kk=−4P″/3 ประเมินบน ĥ ได้เพราะเป็น conformally covariant และ Ω=1. รูปทรงนี้มี P″=−0.0002746049506701 จึง H^(1)_kk=+0.0003661399342268. สำหรับ E_(R²)_kk=−4ηS−2S″ ได้ −5.42406231×10⁻⁹. หากค่าคำนวณอยู่ที่ +2.8×10⁻⁸ แล้วจะเติม null deficit เพียงสมการเดียวโดย *เปลี่ยน physical model* ต้องเลือก c_C≈−2.11 เมื่อ c_R=0 หรือ c_R≈+1.43×10⁵ เมื่อ c_C=0. เทียบกับการเลื่อน ℓ โดยไม่จับคู่ couplings: ∂T_kk/∂logℓ=−H^(1)_kk/(960π²)=−3.86435×10⁻⁸. การ fit หนึ่ง projection ไม่ได้ตรวจ pressure, trace และ global equations; E_(R²) เป็นศูนย์ที่ ERN จริงจึงไม่มีทาง calibrate c_R จาก RN เพียงอย่างเดียว.

## 4. Independent ERN optical load control ที่ไม่ได้ยืมค่า stress

[bridge_modes.py](bridge_modes.py) และ [ผล](bridge-mode-results.json). ที่ normalized center optical radius 1 ให้ v=log z, X=(sinh v+v)/2, s=(1+cosh v)/2=dX/dv. จาก s_X²=1−1/s, s_XX=1/(2s²) ได้ V_j=j(j+1)/s²+1/(2s³). Exact Liouville rescaling u=√s w ทำให้

    w_vv=[(j+1/2)²+q²s²]w,       D=−u_X/u=−w_v/w at v=0.

Static branch จึง D(j,0)=j+1/2 ทุก j. เมื่อตรวจ 42 จุด (j=0..45 แบบ sampling, q=0..48) ใช้ nested graded grid 256–4096, Richardson และเงื่อนไขขอบปลาย N/D. ผลต่างสอง mesh สุดท้ายและการเปลี่ยนปลายมากสุด 1.43×10⁻¹⁴. ตรวจหกคู่กับ independent RK4 บน original u equation ไม่มี Liouville reduction ผลต่างมากสุด 1.43×10⁻¹⁴. ตรวจ coefficient ของ D=k+Σ d_j/k^j ถึง j=7 ด้วย rational Riccati recurrence บนสมการ w; static limit correction หายทุกอันดับ. บนชุดตัวอย่าง k≥16 error ของอันดับเจ็ดไม่เกิน 6.27×10⁻¹¹; **ไม่ใช่ uniform tail bound**. สคริปต์ให้ numerical loads เท่านั้น ไม่ให้ standalone renormalized RSET. การเทียบ stress กับ complete p=4 conformal image ต้องใช้ local subtraction และ scale ที่ระบุข้างต้นทั้งสอง projection.

สิ่งที่บันทึกนี้ไม่ทดสอบ: ความเสถียรของเมตริก, การจัดปากคอใน exterior เดียว, การขับเคลื่อน และการรับบิตก่อนเลือกด้วยนาฬิกาเรือนเดียว. ตัวตรวจหลักฐานเป็นสมการและ numerical controls ไม่ใช่การสังเกต wormhole จริง.


## Independent global AdS2 spectral control

[Higuchi, Schmieding & Serrano Blanco, J. Math. Phys. 63, 122301 (2022)](https://doi.org/10.1063/5.0117631), verified arXiv 2107.08754v3. PDF pp. 8, 12–15 give the Jacobi modes and boundary/spectrum choices; use the fast-falloff family. The new local normalized PDF was deduplicated by title, DOI, arXiv ID and SHA-256 against 284 prior PDFs. The crossing-window quadratic operator and excited-state bounds are derived here, not asserted by that paper. This adds one PDF to the three above.
