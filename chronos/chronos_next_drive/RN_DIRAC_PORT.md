# CHRONOS-X · พอร์ต Dirac ที่คำนวณจาก RN–BR และเงื่อนไขแหล่งขับสองปาก

**ผล:** การแทน frozen ports ด้วยพอร์ตทรงกลมของ RN–BR ในแบบจำลองลำดับนำไม่ได้แก้การสูญเสียขอบสนาม และไม่ได้ลดเวลาถึงก่อนส่ง ช่องสูงผ่าน *ภายใน* คอน้อยมากในย่านที่ตรวจ แต่ความไม่แน่นอนใหญ่กว่ามาจาก exterior โดยเฉพาะช่องริม โมเดลนี้เป็น test field บนเรขาคณิตสถิตที่ต่อแบบนำ ไม่ใช่คำตอบทั้งระบบของ Einstein–Maxwell–Dirac

## 1. แบบจำลองและการจับคู่

ให้ `d=1` เป็นระยะ monopole, `a=r_e`, และ `ell` เป็นพารามิเตอร์เวลาในคอ `t=ell*tau`. ในแต่ละส่วนทรงกลม เขียน `ds²=N²(-dt²+dx²)+R²dΩ²`. เมื่อ rescale spinor เป็น `sqrt(N)*R*psi` กระแสรัศมีในช่องที่แยกได้คือ `|u|²-|v|²`. ใน flux basis ที่หมุนเฟสคงที่แล้ว
$$
\frac{d}{dx}\begin{pmatrix}u\\v\end{pmatrix}
=\left[iE\sigma_3+\lambda\frac{N}{R}\sigma_1\right]\begin{pmatrix}u\\v\end{pmatrix},
\qquad
\lambda_n=\sqrt{n(n+|q|)},\quad n=0,1,\ldots.
$$
สำหรับ `q` หน่วย flux และ `m` ในช่วง LLL มีโหมด `n=0` หนึ่งโหมดต่อ `m` ของ Weyl chirality ที่เลือก. พอร์ตไม่ใส่ `A_t` หรือฮอไรซอน; ใช้ RN สองช่วง *ระยะจำกัด* และคอ BR global ที่มีปลายสองด้านจริงในแบบจำลอง. ความโปร่งของ LLL ทรงกลมเป็นผลเดิม ไม่ใช่ข้อค้นพบใหม่. [MMP](https://arxiv.org/html/1807.04726v3#S5.SS3) · [Freivogel–Fumagalli–Tomašević §4.3](https://arxiv.org/html/2606.12528v2#S4.SS3) · [Kazama–Yang–Goldhaber](https://doi.org/10.1103/PhysRevD.15.2287).

**จุดต่อนอก.** ที่ `x_bisph=±b` ทรงกลมมี `r_b=d/(2 sinh b)` และระยะสั้นสุดระหว่างขอบ `D=d tanh(b/2)`. เทียบด้วย RN ทรงกลมที่มี areal radius เดียวกันในเวลาลำดับนำของ exterior. ใช้ `N_b=1-a/r_b`, `N_RN=(1-a/r)/N_b` ทำให้ lapse ของทั้งสองด้านเท่ากับหนึ่งที่พอร์ต. สำหรับมุมจริงของทรงกลม `vartheta=2 atan2(sin(theta/2), tanh(b/2) cos(theta/2))`, กำหนด `A_phi=q(1-cos(vartheta))/2` และใช้ Jacobian ใน angular flux norm. ใช้ SVD ของตัวดำเนินการตาข่ายทรงกลมเทียบกับดัชนีเชิงมุม exact; ที่สองปลายใช้กรอบตามการไหลที่เข้ากัน ไม่ใช่ normals ชี้ออกสองอันพร้อมกัน สลับ gauge ต้องเปลี่ยน `m-A_phi` ให้คงเดิม. ไม่มีการอ้างว่าได้ spin/Wilson holonomy ของเรขาคณิตจริงทั้งวง.

**จุดต่อใน.** ให้ `rho=(r-a)/a` ใน RN, `z=ln(rho)`. แล้ว `dx/dz=N_b*a*(rho+2+1/rho)` และ `W dx=lambda dz`. ใน BR ใช้ `s=asinh(rho_BR)`, `x=ell*atan(sinh(s))`, `N=a*cosh(s)/ell`, จึง `W dx=lambda ds`. ที่ `rho_BR=rho0` เลือก `rho_m/(1+rho_m)=N_b*(a/ell)*sqrt(1+rho0²)` ให้ lapse เท่ากัน. `rho0 = overlap*sqrt(ell/a)` อยู่ระหว่าง 1 กับ `ell/a`. รัศมี BR คง `a` ส่วน RN ด้านในเป็น `a*(1+rho_m)`; ไม่ได้อ้าง metric smooth, Israel matching หรือแหล่งความเค้นของการประมาณนี้. การเลื่อน inner cut ตรวจ sensitivity ภายในแบบจำลอง; การเลื่อน outer cut เปลี่ยนการประมาณทั้ง geometry และ basis จึง **ไม่ใช่** exact cut invariance ในเรขาคณิตเดียวกัน. การต่อแม่นกว่านี้ต้องใช้ metric/field ที่แก้ร่วมกัน รวม local higher-Landau terms; [Sadhukhan v2 §§7.5, 9](https://arxiv.org/html/2609.33511v2).

## 2. ขอบผ่านคอสำหรับช่องสูงและวิธีทดสอบ

เขียน `ds= (N/R)dx` ตามทิศผ่านคอ, `h=dx/ds>0`, `S=∫ds=2[ln((r_b-a)/(a rho_m))+asinh(rho0)]`. สัมประสิทธิ์ผ่านของบล็อกรัศมี `t=1/M22` จาก transfer matrix `M` ที่มี det 1. ที่ `E=0`, `|t|=sech(lambda*S)` พอดี. สำหรับพลังงานจริงที่ `K=|E| max(h)<lambda` ได้ขอบโดยไม่ใช้ WKB:
$$
|t(E)|\le \operatorname{sech}\!\left(S\sqrt{\lambda^2-K^2}\right).
$$
พิสูจน์โดยเดินคอลัมน์สองของ `M` จาก `(u,v)=(0,1)`. กระแสคง −1 จึงหารด้วย `v` ได้. ให้ `w=u/v=p+iq` (q ตรงนี้คือส่วนจินตภาพ ไม่ใช่ monopole flux). สมการ `w' = lambda(1-w²)+2iEh w` ให้
$$
p'=\lambda(1-p^2)+\lambda(q-Eh/\lambda)^2-(Eh)^2/\lambda
\ge \lambda(1-p^2)-K^2/\lambda.
$$
เปรียบเทียบ ODE จาก `p(0)=0` แล้วอินทิเกรต `(ln|v|)'=lambda*p`. สำหรับ `E=i*kappa`, `kappa>=0` ใช้ `u+v,v-u` ซึ่งมี off-diagonal `kappa*h>=0` และ initial data (1,1); ทั้งสองจึงไม่น้อยกว่าค่า `exp(+lambda*s), exp(-lambda*s)` ตามลำดับ. ดังนั้น `|t(i*kappa)|<=sech(lambda*S)`. ขอบเหล่านี้เป็นของ **บล็อกในคอ** ไม่ใช่ขอบ leakage ที่อนันต์, นอกย่าน subgap, การสะท้อนหลายรอบที่ขาบินนอก, หรือ local renormalized stress ของช่องสูง.

ตัวแก้ [rn_dirac_port.py](rn_dirac_port.py) เดิน Riccati ของ `w` และ log ของ `M22` ด้วย exact rescaled transfer ของค่าเฉลี่ยแต่ละเซลล์ ผลคูณไม่ overflow. เชื่อมเข้าตัวแก้ [magnetic_return.py](magnetic_return.py) แบบเลือกใช้: วางทิศผ่านคอจาก cut ขวาไปซ้าย ให้ `u_L=r v_L+t u_R, v_R=-r u_R+t v_L` ในช่องสูง. LLL ยังเปิดวงสำหรับใส่คลื่นทดสอบ จึงไม่มี global loop boundary condition แอบแฝง. ตรวจ flux ทั้งใน exterior และ collar และตรวจ reciprocity แบบ bilinear โดยลบเทอม reinjection `t[(u_R)^2+(v_L)^2]` ออกจาก midplane identity. บล็อกคอสังเคราะห์สั้นที่มี `|t|>0.99` ตรวจแขนงนี้แยกจากเคสหลักที่ `t` เล็กมาก.

## 3. ผลคำนวณที่เปลี่ยนการตัดสิน

44 จุดที่ `a/d=10^-4, ell/d=8/pi, b=3,4,5` และ probe `q=16,64`; ไม่ได้บังคับให้พารามิเตอร์นี้เป็นสมดุล self-consistent. [ตัวเลขดิบ](../../research-mission/rn-port-verification/exterior-results.json).

- ใน 24 จุดพลังงานจริงและ 20 จุดยุคลิด **อย่าใช้จำนวนจุดแทน convergence**: ความต่างกำลังส่งผ่านเมื่อเปลี่ยนจาก frozen เป็น matched ที่กริดเดียวกันมากสุด `4.88e-8` (จริง) และ `6.17e-6` (ยุคลิด); residual กระแส `5.67e-10` และ reciprocity `2.52e-10`. ขอบ `|t|` ของโหมดสูงผ่านคอในแถวที่ตรวจทั้งหมดต่ำกว่า `10^-48`.
- `q=16,m=8.5` ผ่านแทบทั้งหมดที่ `Ed=.35,.7`; `m=3.5` ที่ `.7` ได้ `0.311269→0.315479` เมื่อเพิ่มตาข่ายและเลื่อน far cap ที่ `b=4`. ช่องริม `m=.5` ที่ `.35` จาก `0.002849→0.001438`. จึงยังตีความ CAP ว่าเป็น leakage จริงของ continuum หรือให้ขอบทุกช่องไม่ได้ การปรับ load ทรงกลมไม่แก้ข้อจำกัดนี้.
- LLL ในส่วนทรงกลมมีเฟสเพียง `exp(i E L_opt)`. เมื่อต่อการเดินทางผ่านคอเข้ากับขานอกเพียงครั้งเดียว ขอบเวลาของหน้าสัญญาณสำหรับหนึ่งรอบผ่านสองส่วนคือ `(D+L_opt)/c= (9.00315–9.00887)d/c` ตาม cut ที่ตรวจ. นี่เป็น **ขอบทางเรขาคณิต** ไม่ใช่ group delay หรือเวลาที่วัดจริง. ทุกช่วงใช้เวลา exterior เดียวกันที่รอยต่อโดยไม่มีการเลื่อน t, และ lapse เป็นบวก จึงเป็นฟังก์ชันเวลาเพิ่มขึ้นตลอดเส้นทางในโมเดลสถิตนี้. ไม่ชี้ขาดโมเดลที่เปลี่ยนรอยต่อ สถานะ หรือ causal structure จริง.
- ที่ inner cut คูณ `rho0` ด้วย `.5,1,2` ทำให้ `L_opt/d` อยู่ใน `8.03985–8.04041` รวมความคลาดการต่อแบบนำ; reflection ที่ `Ed=.7` เมื่อเพิ่ม 128 เป็น 256 steps ต่อช่วง เทียบต่างไม่เกิน `1.03e-5`. ตัวเลขเหล่านี้ไม่ใช่ error certificate ของ metric สี่มิติ.

## 4. เงื่อนไขการขับจริงบน worldtube

กำหนด `u,n` เป็น tangent ตาม proper clock และ outward normal ของผิวทรงกลม, `U=u(R), Γ=n(R), a_n=n·∇_u u`. ให้ `A=∇²R(u,u)+∇²R(n,n)`, `B=∇²R(u,n)=dΓ/dτ−a_n U`. จาก warped-product Einstein tensor ส่วนที่ไม่คูณ radial metric คือ `-2∇²R/R`, ดังนั้น
$$
B=-4\pi G R\,j,\qquad
A\pm 2B=-4\pi G R\,T(u\pm n,u\pm n),\qquad j=T(u,n).
$$
ถ้า `v` คือ RSET ที่คำนวณอิสระในสภาวะ retarded เดียว และสสารเพิ่ม obeys radial NEC ต้องมี
$$
A+4\pi GR(\rho_v+p_v)+2|B+4\pi GR j_v|\le 0.
$$
เป็นเงื่อนไขจำเป็น ไม่ใช่ full Einstein solver; ถ้าระบุ driver แล้วต้องตรวจ residual both projections เป็นศูนย์ด้วย. ที่ fixed areal cut การให้ฟลักซ์จริงต้องเปลี่ยน `Γ` ตาม `ΔΓ=−4πGR∫j dτ`. การขยับ cut ใน electrovac เฉย ๆ ไม่ได้ฉีดฟลักซ์. [Hayward](https://doi.org/10.1088/0264-9381/15/10/017) · [การจับคู่เปลือกในโครงการ](TUBE_SOURCE_MATCHING.md).

ให้รังสีผ่านคอแบบ radial ไม่มี caustic, normalize affine tangent `k` ให้ `-u_A·k=1`. ถ้า `g(τ_A)=τ_B` เป็น proper-clock map ที่เพิ่มขึ้น ความถี่ขาออกคือ `1/g'` (เทียบหน้าคลื่นติดกันหรือดิฟเฟอเรนเชียลของ null family). Raychaudhuri ให้ `R''=−4πGR T_kk`; ที่ปาก untrapped ทั้งสองจึงมี
$$
\frac{U_B+\Gamma_B}{g'}
=(U_A-\Gamma_A)-4\pi G\int_A^B R T_{kk}\,d\lambda.
$$
สำหรับสสารขับที่ obeys NEC ส่วนขวาไม่เกิน `H=(U_A−Γ_A)−4πG∫R T^v_kk dλ`. ถ้า `H<=0` ไม่มีรังสีแบบนี้ไปถึงอีกปากที่ untrapped; ถ้า `H>0` ต้อง `g'>=(U_B+Γ_B)/H`. เช่น ถ้าคง slopes ไว้ที่ `-.8,+.8`, ลด `g'` จาก 1 เป็น .5 ต้องเพิ่ม integrated opening ที่ normalize แล้วจาก 1.6 เป็น 2.4. นี่เป็นเงื่อนไขต่อ **คงที่ทางเรขาคณิตที่ระบุ** ไม่ใช่การสร้างฟลักซ์ลบขึ้นจากการตั้ง (g').

เมื่อสถานีอยู่ที่ A นาฬิกาเรือนเดียวต้องประกอบกับแผนที่ขานอกจริง `e`, `F=e∘g`. ถ้า `e'>=α>0`, ในช่วงเดียวที่แผนที่ regular และสืบจาก precursor เดียวกัน
$$
F(s)-s\ge F(s_0)-s_0+
\int_{s_0}^{s}\!\left[\alpha(x)\frac{U_B(x)+\Gamma_B(x)}{H(x)}-1\right]\,dx.
$$
ต้องใช้ค่าจากเหตุการณ์จริงที่ปลายรังสีและทดสอบทั้งสองทิศ. สมการ slope ไม่กำหนด offset; การข้ามจุดที่แผนที่หยุดใช้เป็นผลยังไม่ชี้ขาด. หากรับก่อนส่งบน worldline timelike เดียวกัน เส้นทางสัญญาณกับช่วงเวลาบน worldline จะสร้าง causal loop; การมี loop ยังไม่แสดงว่าทั้งสองบิตเลือกได้โดยใช้การเตรียมเดียวและอ่านแบบไม่คัดผล.

### ตัวควบคุมพลวัตที่มีแหล่งจริง

[RN–Vaidya](https://doi.org/10.1103/PhysRevD.53.R1759) ที่ประจุคงที่และ `M'(v)>=0` มี `T_vv(dust)=M'(v)/(4π G R²)` เมื่อ M เป็นความยาวเชิงมวล. แก้ขาออก `dR/dv=f/2`, `d k^v/dv=−(∂_R f)k^v/2` แล้วสะท้อนขาเข้าที่ `v=constant` กลับสถานีเดิม. `Q=1,R_A=3,R_B=4.2`, `M:1→1.1`; จากนาฬิกาสถานีเดียว echo **3.103343** เมื่อไม่มีพัลส์ และ **3.161513–3.220166** เมื่อมีพัลส์ที่จุดเริ่มที่ตรวจ, ทั้งหมดเป็นหน่วยความยาว `c=1`. เทียบอนุพันธ์จากนาฬิกาสองเรือนกับ affine normalization คลาดสูงสุด `1.12e-8`; focusing balance คลาด `6.62e-11`. ที่ cut `R_A` ได้ `ΔΓ=-0.052030369513808` ตรงอินทิกรัลฟลักซ์; ผิวที่ตรึง `Γ` แต่ใส่พัลส์เดียวกันผิดเท่านี้. [ผลดิบ](../../research-mission/rn-port-verification/vaidya-results.json). เป็น Einstein–Maxwell + neutral null dust ที่ใช้ทวนสมการ ไม่ใช่แหล่งจับคู่กับคอ ไม่ใช่การทดลองจริง.

**เกณฑ์ถัดไป:** เลือกประวัติตัวขับแบบ asymmetric ที่ระบุ material stress/Maxwell current และงานจากข้อมูลตั้งต้น แล้วทดสอบ mixed, null ทั้งสองทิศ + wall matching + earliest same-clock echo. อย่าให้ offset สมมาตรเป็นอิสระ หรือใช้ fixed-background winding เป็น RSET ทันที. [Fredriksen v0.1.0](https://doi.org/10.5281/zenodo.23323433) เป็น preprint ที่ทบทวนการนับโหมดสมมาตรใน fixed-flux spherical sector ไม่ได้แก้ sourced causal clock map นี้. หากความคลาดคร่อมศูนย์ให้รายงานว่าไม่ชี้ขาด ถ้าขอบล่างเป็นบวกให้ตัดเฉพาะประวัติที่ทดสอบ ก่อนลงทุนคำนวณ detector transfer.

## Replay

จาก root ใช้ `OPENBLAS_NUM_THREADS=1` ใน shell; ตัวเทียบใช้ SciPy 1.15.3 และ NumPy 2.2.6 ใน Python 3.11:
```powershell
$env:OPENBLAS_NUM_THREADS='1'
uv run --offline --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/rn-port-verification/verify_model.py exterior --output exterior-replay.json
uv run --offline --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/rn-port-verification/verify_model.py vaidya --output vaidya-replay.json
```
[Verification](../../research-mission/rn-port-verification/VERIFICATION.txt) · [Primary sources](../../research-mission/rn-port-verification/PRIMARY_SOURCES.md) · [คลัง PDF](../../PAPER/rn-port/MANIFEST.json).
