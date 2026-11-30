# FGM: สถานะ quotient บน horizon และข้อจำกัดของการขับด้วย ray map

**ผล:** ในแบบจำลอง massless chiral CFT บน worldsheet เดิม การขับที่เท่ากับนำสถานะ quotient vacuum เดิมผ่าน smooth ray map ที่ลงบน quotient ได้ **ไม่ทำให้ complete affine null energy เป็นลบมากขึ้น**. Flux เฉพาะช่วงยังมีได้ทั้งสองเครื่องหมาย; ไม่ใช่หลักฐานว่า `ΔV` ณ เหตุการณ์รับดีขึ้นหรือส่งบิตถึงอดีตได้. ข้อสรุปนี้ไม่ครอบคลุมการเปลี่ยนเรขาคณิตหรือการขับที่ไม่ใช่ chiral CFT transport.

## 1. ค่าและโดเมนที่อ่านได้จาก FGM v2

ใช้หน่วย `ℏ=1`, ให้ `κ=κ₊>0`, `L=e^{κx*₀}/κ` มีมิติความยาว และ `c=c_ws=2N` สำหรับ `N` เส้นสตริงพร้อมสอง transverse polarizations ต่อเส้น. [FGM, arXiv:1908.03273v2, §2, Fig. 4, Eqs. (2.7)–(2.20)](https://arxiv.org/html/1908.03273v2#S2) กำหนด:

- พิกัดบน cover cylinder: `q=u_c=4 arctan(U/L)`, `v_c=4 arctan(V/L)`, โดย `φ` มีคาบ `4π`. Deck action คือ `(q,v_c)→(q−2π,v_c+2π)` และ `(U,V)→(−L²/U,−L²/V)`. ดังนั้น `J` ส่ง **lift `V=0` ไปยัง lift `V=∞`** (ใช้พิกัด cylinder ที่จุดอินฟินิตี); ไม่ได้พับ `U<0` และ `U>0` ของ geodesic เดียวบน `V=0` เข้าหากัน.
- Equation (2.10) ใช้ `Ū=U/(κL)` ซึ่งยังมีมิติความยาว. ตัวไร้มิติคือ `U/L=κŪ`; อย่าใช้แทนกันใน `T` หรืออินทิกรัล.
- บน `V=0`, `dU/dq=L/[4 cos²(q/4)]`. Eq. (2.7) จึงให้ `Ω∝sec(q/4)`, `Ω⁻¹∝cos(q/4)` ภายใน chart. ข้อความก่อน (2.17) พิมพ์ `cos²(q/4)` สำหรับ `Ω⁻¹` แต่แทนลงไปจะไม่ให้ (2.17); รูป `cos(q/4)` ให้ `−Ω(Ω⁻¹)″=1/16` ตามสมการ.
- Vacuum stress บน flat `2π` quotient cylinder คือ `−c/(48π)` ต่อ chirality; Weyl term บน horizon เท่ากับ `+c/(192π)`, จึงได้ `T_qq=−c/(64π)`. บน flat `4π` cover cylinder ค่า `−c/(192π)` หักกับ Weyl term เดียวกันพอดี. ดังนั้น stress บน quotient ลบ cover เป็น **finite image term**; ไม่ควรบวก Casimir, image และ Weyl เป็นสามแหล่งอิสระ.

โปรไฟล์ exact ของ null component ภายใต้สมมติฐาน §2 (ไม่ใช่ solution 4 มิติ exact):

```text
Q(U) ≡ ⟨T_UU(U,0)⟩_quot = −c L²/[4π(U²+L²)²]
Q̄(Ū) = −c κ²/[4π(1+κ² Ū²)²]
∫₀^∞ Q(U)dU = −c/(16L) = −e^(−κx*₀)cκ/16         [Eq. (2.20)]
∫₋∞^∞ Q(U)dU = −c/(8L)                            [same profile, full lift]
```

**ความคลาดเคลื่อนครึ่งเส้น/เต็มเส้นในต้นฉบับ:** (2.19) พิมพ์ขอบ `0≤q≤2π` ชัดเจน จึงเป็น `0≤U<∞`. แต่ [FGM §3, Eqs. (3.6), (3.7), (3.13)–(3.17)](https://arxiv.org/html/1908.03273v2#S3) ติดตาม `V=0` จาก `U=−∞` ถึง `+∞` แล้วใช้ (2.20). บน fixed lift นี้ `q∈(−2π,2π)`, โปรไฟล์เป็น even, และครึ่งลบไม่ได้ถูกตัดด้วย deck identification. จึงแยก **ค่าที่ตีพิมพ์สำหรับครึ่งเส้น** ออกจาก **ค่าจากโปรไฟล์เต็มเส้น**; ยังไม่แก้ค่าทดแทนใน angular/source matching 4 มิติย้อนหลัง. เมื่อใช้เป็น baseline ให้ติดชื่อ domain และ affine normalization กับทุกตัวเลข. การทวีคูณไม่เปลี่ยน `e^(−κx*₀)` scaling และไม่ให้ chronology margin เอง.

## 2. เริ่มจากสถานะ quotient เดิม ไม่ใช่ affine vacuum

สำหรับ scalar หนึ่ง polarization ให้ `j(U)=∂_Uφ`. แยก derivative two-point function ลงบน `V=0`; [FGM, arXiv:1807.07917v3, Eqs. (2.1), (2.4)–(2.5)](https://arxiv.org/pdf/1807.07917v3#page=7) ให้ normalization ของ image sum และการหัก direct cover term. จาก flat-cylinder chiral kernel คาบ `P`, `D_P(q,q′)=−[π/(4P²)] csc²[π(q−q′−i0)/P]`. Identity `csc²a+sec²a=4csc²(2a)` ให้ `D_2π=D_4π+D_image`; เมื่อดึงกลับด้วย `q(U)`:

```text
D_cover(U,U′) = −1/[4π(U−U′−i0)²]
D_img(U,U′)   = −L²/[4π(L²+UU′)²]  (away from image-null poles)
D_Q           = D_cover + D_img                      (periodic scalar)
```

ใช้ cylinder `i0` สำหรับ kernel ตลอดโดเมน; ไม่ตัดข้าม pole โดยแทนสูตรจริงอย่างเดียว. Image term smooth ใกล้ coincidence และ `c D_img(U,U)=Q(U)`. นิพจน์นี้อยู่ใน derivative algebra จึงไม่ต้องเลือก additive zero-mode constant ของ undifferentiated massless Wightman function. ใน antiperiodic sector เครื่องหมายของ image กลับเป็นบวก แต่ direct subtraction และ Schwarzian แบบเดิมไม่เปลี่ยน ([FGM §1](https://arxiv.org/html/1908.03273v2#S1)). การสลับ sector เป็นการเปลี่ยน boundary condition/holonomy ของทฤษฎี ไม่ใช่ knob ของ ray map ในสถานะเดิม.

ให้ `p: U_out→U_in` เป็น optical map ที่สัมพันธ์กับ ray จริงใน affine charts ที่ normalize ไว้คงเดิม, smooth, `p′>0`, ไม่เกิด extra branch/mode conversion และ transport ใช้ state เดิม. การ pullback ของ chiral two-point kernel ให้ `D_p(U,U′)=p′(U)p′(U′)D_Q(p(U),p(U′))`. การหัก local Hadamard pole ของ direct term และการเอา coincidence limit ให้:

```text
K ≡ c/(24π),       S[p] ≡ {p,U} = p‴/p′ − (3/2)(p″/p′)²
T_p(U) = p′² Q(p(U)) − K S[p](U)
ΔT(U)  = [p′² Q(p(U)) − Q(U)] − K S[p](U) .
```

ตรวจได้อีกทางด้วย `r(U)=tan(q(U)/2)=2LU/(L²−U²)` ใน projective charts: `{r,U}=6L²/(U²+L²)²` และ `T_p=−K{r∘p,U}`. เป็นการตรวจ chain rule ไม่ใช่การเปลี่ยน FGM ไปเป็น line vacuum. [Fewster–Hollands, §§3.2–3.3, (3.29), (3.41)–(3.44)](https://arxiv.org/pdf/math-ph/0412028v2#page=14) รองรับ convention สำหรับ conformal state transport และแยกกรณี moving mirror ที่เลือก zero input stress. ตัด image term ได้เฉพาะเมื่อเปลี่ยน incoming state เป็น cover affine vacuum; ตัด Schwarzian ได้เฉพาะเมื่อ map เป็น Möbius ใน affine chart. ถ้าเพียงเปลี่ยน coordinate ของ state เดิม `T` เป็น tensor; Schwarzian ข้างต้นเป็นผลของ state transport เทียบกับ fixed output geometry และ subtraction ไม่ใช่ physical flux จากการเปลี่ยนชื่อพิกัด.

### เครื่องหมายของแต่ละเทอม

ให้ `g=ln p′`. Anomaly คือ `−K g″+K(g′)²/2`: เทอมแรกมีได้ทั้งสองเครื่องหมาย; เทอมที่สองไม่ลบ. `p′²Q(p)` เป็นลบทุกจุด แต่ **ผลต่าง** image จาก baseline มีได้ทั้งสองเครื่องหมาย. สำหรับช่วง `[a,b]` และ weight จริงไม่ลบ `w`:

```text
∫ₐᵇ w ΔT = ∫ₐᵇ w[p′²Q(p)−Q] + (K/2)∫ₐᵇ w(g′)²
             + K∫ₐᵇ w′g′ − K[w g′]ₐᵇ .
```

เทอมขอบและเทอม `w′g′` มีได้ทั้งสองเครื่องหมาย. เมื่อ `w>0` และขอบหาย การ complete square ให้ขอบล่างของ **anomaly piece** `−(K/2)∫(w′)²/w`; ไม่ใช่ขอบล่างของ total โดยไม่ใส่ image. สำหรับ constant `w=1` และ smooth switch/tails ที่ `g′` หาย ส่วน anomaly รวมไม่ลบ. ถ้า `p=U+ε f(U)` และ `f` compact ภายในครึ่งบวก, `δT=ε(2f′Q+fQ′−Kf‴)` และ `δI₊=−ε∫₀∞ fQ′`. เนื่องจาก `Q′>0` บน `U>0`, ถ้า input/output มี baseline identity และเป็น common causal time ที่ทำให้ **delay** หมายถึง `ε f≤0`, การขับแบบ delay ทำให้ `I₊` ลบน้อยลงที่ลำดับหนึ่ง. อย่าอนุมาน `p≤U` จากการเรียกพิกัดว่า affine อย่างเดียว: ต้องเทียบตำแหน่ง/ณ เวลารับจริง.

## 3. เงื่อนไข deck และข้อห้ามสำหรับ complete affine ANE

1. Map แบบ **ฟังก์ชันเดียว** บน cover null circle จะลง quotient ได้เมื่อ `p∘J=J∘p` (`J(U)=−L²/U`). ในพิกัด `q` ให้ `h=q∘p∘q⁻¹` เป็น lift ที่ `h(q+2π)=h(q)+2π`. สำหรับ diffeomorphism ของ affine line ที่ไม่มี pole ใหม่และตรึง infinity, equivariance บังคับ `p(0)=0` และรักษาเครื่องหมาย. บน `U<0` ต้องใช้ `p(U)=−L²/p(−L²/U)`; ถ้าเปลี่ยนเฉพาะ `U∈[a,b]⊂(0,∞)` ที่ cover ครึ่งบวก จะมีคู่ support `[−L²/a,−L²/b]`. ฟังก์ชัน global affine `p(U)=AU+B` พร้อม `A>0` ที่ commute กับ `J` มีเพียง identity. ไม่สามารถให้ map ฟังก์ชันเดียวคง identity บนทั้งครึ่งลบแล้วเปลี่ยนเฉพาะครึ่งบวก.
2. สำหรับ **คนละ chart หรือคนละ physical propagation leg** บน cover ต้องใช้ `p_{Jin←Jout}=J_in∘p_{in←out}∘J_out⁻¹`. นี่เป็น constraint เรื่องการ lift ไม่ใช่หลักฐานว่า actuator ทางกายภาพตอบสนองก่อนสั่ง. ตรวจ retarded support ใน quotient ตาม domain of dependence ของ emission/control; อย่าอ่าน chronology จากเครื่องหมายของพิกัดคนละ lift. และอย่ากำหนด `p_A,p_B` อิสระหากทั้งสองเป็น lift ของการกระทำเดียวกัน.
3. สำหรับ fixed geometry และ map ฟังก์ชันเดียวที่ส่ง **สถานะ chiral ทั้ง quotient cylinder** ไปเป็นสถานะใหม่ได้:

```text
δt(q) = −(K/2)(h′²−1) − K{h,q},      δt(q+2π)=δt(q)
ΔT(U) = (dq/dU)² δt(q(U)),            dq/dU = (4/L) cos²(q/4)
ΔI_full = (4/L) ∫₋₂π²π cos²(q/4) δt(q)dq
        = (4/L) ∫₀²π δt(q)dq
        = (4/L) Δ⟨H_R⟩ ≥ 0 .
```

ขั้นที่สองเกิดจาก `cos²(q/4)+cos²((q−2π)/4)=1`. `H_R` เป็น chiral cylinder Hamiltonian; vacuum เป็น ground state ใน unitary positive-energy CFT ([Fewster–Hollands §3](https://arxiv.org/pdf/math-ph/0412028v2#page=11)). ดังนั้นนี่เป็นผล exact ใน model ไม่ใช่การสมมติว่า image term ไม่ลบ. เท่ากันถ้า state chiral ยังเป็น vacuum; ตัวอย่างคือ quotient Möbius ที่อนุญาต. Smooth map ที่เท่า identity บน open arc และเปลี่ยน vacuum จริงให้ผลบวก. ตรวจอีกทางสำหรับ `h=q+εb(q)` ด้วย periodic `b`:

```text
ΔI_full = (2K ε²/L) ∫₀²π [(b″)²−(b′)²]dq + O(ε³) .
```

เทอมลำดับหนึ่งหาย และเทอมลำดับสองไม่ลบด้วย Fourier modes `n²(n²−1)`. ข้อสรุป exact ยังใช้กับ **สถานะหลังเตรียมทั่วไป** ของ free conformal cylinder เดิมที่มี finite chiral energy และไม่มี source ระหว่างวิวัฒน์บน complete generator: renormalized state differences เป็น chiral, `2π`-periodic, และ common geometrical anomaly หักกัน. ไม่ใช้กับ stress ระหว่าง local nonconformal interaction, geometry/affine measure ที่เปลี่ยน, partial/weighted segment หรือ state transport ที่ไม่ใช่ global chiral evolution แบบที่สมมติไว้. ใน chirality อีกด้านต้องทำ decomposition แยก; การเพิ่ม conformal map อิสระของ chirality ตรงข้ามอย่างเดียวไม่หลบ bound บน `T_UU`. Total 4D shift ไม่เท่ากับอินทิกรัล chiral นี้ใน geometry ที่ขับโดยทั่วไป.

## 4. กลไกที่ทดสอบต่อได้โดยไม่อ้างว่าแก้ chronology

- **เป้าหมายใกล้สุด:** คำนวณ retarded, finite-endpoint opening/closing บน FGM โดยเลือกนิยาม affine และขอบจาก physical emitter/receiver. Complete ANE no-enhancement ไม่ได้ตัดการย้ายตำแหน่งพลังงานที่อาจเปลี่ยน window นั้น. แต่ FGM (3.6) อินทิเกรต `h_UU` ไม่ใช่ `T_UU` โดยตรง; จาก (3.12)–(3.13) เห็นว่าขอบและ angular terms หายได้ภายใต้ full-integral boundary conditions เท่านั้น. ใช้ equation/Green function แบบ retarded, รวมหาง positive flux และ `T_source`, `T_actuator` และ `T_signal`, ไม่ใช้ `∫₀∞` หรือเลือก `w` ที่ให้ผลสวยแทน.
- **ถ้าต้องเปลี่ยน complete source:** ทดสอบ local perturbation ของ wave operator `P_ε=P₀+εM(x)` ที่ไม่เป็นเพียง chiral reparametrization (เช่น smooth, finite, real scattering term บน worldsheet) และรักษา deck symmetry ของ lift. บน fixed globally hyperbolic test geometry เริ่มจาก quotient state เดิมและคำนวณเป็น Cauchy problem. เมื่อ `G_R` เป็น retarded inverse ของ `P₀`, ที่ลำดับหนึ่งได้ `δW=−ε[(G_R M)ₓ+(G_R M)ₓ′] W_Q` โดยแต่ละ operator ทำงานกับ argument ของตน. แยก direct/image ใน `W_Q`, หัก Hadamard singularity ของ operator ที่ใช้จริง, รวม stress ของตัวขับและแรงแลกเปลี่ยนก่อนทดสอบ metric; สภาวะหลัง pulse ที่กลับสู่ทฤษฎีเดิมยังมี bound ข้างต้นถ้าใช้เป็น state เดียวบน complete conformal cylinder. วิธีนี้ทำให้ finite source และ retarded support ตรวจได้ ไม่รับประกันเครื่องหมาย. สำหรับ metric driver ใช้การเปลี่ยนสองจุดและ geometric subtraction ที่สอดคล้องกัน; [Brunetti–Fredenhagen–Verch, §4.2, Theorem 4.3](https://arxiv.org/pdf/math-ph/0112041#page=27) ให้ stress-tensor generator ของ relative Cauchy evolution ภายใต้เงื่อนไขของงาน.
- **เกณฑ์รับบิต:** วาง detector และแหล่งบิตบน worldlines เดียวกันทั้งสองทางเลือกของ command, ระบุเหตุการณ์ผ่าน proper clocks และ causal return/reference, คำนวณ `P(out|bit=1)−P(out|bit=0)` กับทุก control. Wightman image correlation ไม่ใช่ช่อง signaling; ตัวส่งแบบ local เปลี่ยนค่าตัวรับผ่าน causal propagator ([Kasprzak–Tjoa, arXiv:2408.00518v4](https://arxiv.org/abs/2408.00518v4)). บน fixed globally hyperbolic background การทดสอบนี้เป็น null เมื่อ readout อยู่นอก causal future ของ command. ถ้าจะอ้างการย้อนเวลา ต้องแสดงเปลี่ยน global causal structure ผ่าน source+signal backreaction โดยไม่สมมติ chronology violation ไว้ตั้งต้น; ต้องตรวจเงื่อนไขด้าน quantum state ที่ Cauchy horizon โดยเฉพาะกรณี compactly generated ที่ [Kay–Radzikowski–Wald](https://arxiv.org/abs/gr-qc/9603012v2) พิสูจน์ข้อจำกัดให้ linear scalar field. **สถานะปัจจุบัน: ยังไม่มี chronology margin หรือการรับบิตในอดีตที่พิสูจน์แล้ว.**

## 5. การตรวจอิสระเชิงตัวเลข

รัน `python -` ด้วย script ผ่าน stdin โดยไม่ลง dependency: ใช้ Simpson quadrature 4,096 ช่องและอนุพันธ์ analytic (tolerance `rtol=2×10⁻¹⁰, atol=10⁻¹²`). INPUT: `L=1.7, c=2`; finite map `h(q)=q+0.07 sin(2q)`, ตรวจ chain rule/deck ที่ `U=0.4,1.5,5,−4`; small delay `h(q)=q−εsin⁶(q/2)`. ผล stdout, exit 0:

```text
Normalization half/full, image kernel, deck commutation, chain rule: PASS
Finite deck harmonic: full change = circle formula = 0.00587957181057
Positive-half delay linear coefficient = 0.0213989839451
```

Closed form ที่ใช้ cross-check ใน finite test: ให้ `h=q+(a/n)sin(nq)`, `|a|<1`; ได้ `ΔI_full=(2πK/L)[2n²((1−a²)^(−1/2)−1)−a²]`. ตัวเลขเป็น verification ของ derivation บน fixed worldsheet เท่านั้น; ยังไม่ได้คำนวณ 4D driven geometry หรือ detector readout.