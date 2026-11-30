# ลิมิตสนามอ่อนของ solver สองลำ, แผ่นข้อมูลขาเข้าใหม่ และเกณฑ์กลับถึงสถานี

ทำต่อจาก [Annular balance](ANNULAR_BALANCE.md) ซึ่งผ่านการสอบเทียบที่อันดับ 2PM แบบแยกจาก solver ไม่เชิงเส้น. แยกสามคำถามที่ใช้แทนกันไม่ได้: ลิมิตสนามอ่อนของ solver สองลำ, สาเหตุที่การคำนวณสนามแรงหยุด, และเงื่อนไขการกลับถึงเหตุการณ์ก่อนส่งบนสถานีจริง.

## 1. วิธีเปรียบเทียบลิมิตแบบเปลี่ยนทีละตัวแปร

ใช้ $Q_{h,\varepsilon}(t)=[E_+(t)-E_-(t)]/\varepsilon^2$ ทั้งตัวอ่าน Riemann ตามยาวและตัวอ่าน Gauss ขวาง. เทียบคำตอบ retarded ที่คำนวณจากแหล่งตามยาวอิสระบนจุดเวลาเดียวกัน $0\le t\le2.8$ และวัดอีกครั้งที่เวลาจำเพาะของแต่ละ polarity; ห้ามดูแค่ค่า $t=2.8$. เลือกปลายกล่อง active $(n-3)h=4.032$, CFL .32, diagnostic $\gamma=0$ และเก็บผลแกน $h$ แยกจากแกน $\varepsilon$. เมื่อมีสามแอมพลิจูด ทดสอบทั้งสอง secant และผลต่างไขว้ $h/\varepsilon$ ก่อนตีความ $2Q_h(\varepsilon/2)-Q_h(\varepsilon)$; ค่า extrapolation เป็น diagnostic ไม่ใช่ค่าที่ปรับตัวอ่านไปหา benchmark.

เทียบ `fct` (ขั้นตอนขนส่งจริงใน solver) กับ `pm2` (จ่าย analytic $T_1,T_2$ และงด transport) บน operator เดียวกัน จากนั้นเทียบทั้งคู่กับ `raw-native` สัมประสิทธิ์อันดับสองที่ใช้ diagonal stencil เดิม, KO .012, ขอบ และ SSPRK clocks เดียวกัน. ที่ $\gamma=0$ เมื่อ $g=\eta+\varepsilon H+\varepsilon^2 h_2+\cdots$, สมการลดรูปให้ $S=16\pi T_2-2Q(H)-H^{ab}\partial_{ab}H$: อนุพันธ์ของ $H$ เป็น analytic, $D_hh_2$ ไม่คูณกับ $H$ จนถึงอันดับสาม. Trace reversal คงที่จึงสลับกับ operator เชิงเส้น ณ อันดับสอง. นี่ทำนาย **ลิมิตที่ตาข่ายเดิมของ prescribed source** ไม่ใช่การทำนายว่าแก้สมการ continuum ถูกแล้ว. [Lindblom et al., Eq. 4](https://arxiv.org/pdf/gr-qc/0512093)

ผลต่าง waveform แตกได้ตรงเป็น $(Q_{\rm FCT}-Q_{\rm PM2})+(Q_{\rm PM2}-Q_{\rm raw,h})+(Q_{\rm raw,h}-Q_{\rm retarded})$. รายงาน norm แยกกัน ไม่บวกเปอร์เซ็นต์เสมือนเป็นตัวเลขมีเครื่องหมาย. `balanced staggered` ที่ผ่านเกณฑ์เป็น **อีกการ discretize** ไม่ใช่ลิมิต $\varepsilon\to0$ ของตาข่าย nonlinear เดิม. การคงอยู่ของช่องว่าง FCT–PM2 เมื่อกดแอมพลิจูดลงที่ $h$ คงที่ระบุความต่างของขั้นตอน transport/constraint บนตาข่าย ไม่ใช่แรง nonlinear ที่คงอยู่ใน continuum โดยอัตโนมัติ.

## 2. จุดหยุดของ solver สนามแรงเป็นคนละเรื่องกับการสูญเสีย Lorentz signature

เพิ่มเฉพาะ diagnostic ที่แยก pivot, determinant, time normal, optical norm และมวล. ที่ $\varepsilon=.03$ และ CFL .08 กับ .04 ตัวแก้ปฏิเสธที่ $t_s=.48338028169014086$, SSP2, โหนด `(21,21,1)` ในทั้งสองรัน. Inertia ของ trial metric ยังเป็น $(1-,3+)$ แต่ $g^{tt}=+2.42888$ และ $+5.12210$ ตามลำดับ; แผ่น $t$ ของตัวแก้ไม่ใช่ spacelike. ค่าทั้งสองต่างกันมาก จึงไม่ใช่ความลู่เข้าของ trial metric. ขยายกล่องและ refine ที่รัศมีเท่าเดิมยังหยุด โดย trial metric ที่มุมภายนอกมี inertia $(2-,2+)$. ที่โหนดแรกในรันเดิม analytic superposition ยังให้ $g^{tt}<0$ จึงไม่ควรอธิบายความล้มเหลวเดิมด้วย superposition เพียงอย่างเดียว. ทุกโหนดแรกที่ถูกปฏิเสธไม่มีความหนาแน่นขาเข้าที่โหนดนั้น. นี่จำแนก **trial values** ไม่ใช่ caustic, ขอบฟ้า หรือ singularity ในคำตอบ continuum. [คำสั่ง ผล eigenvalue และหลักฐานรันซ้ำ](../../research-mission/annular-limit-verification/geom-notes.md)

## 3. สร้างแผ่นข้อมูลขาเข้าที่ spacelike แม้นอกขอบของเวลา t เดิม

ก่อนลำซ้อนกัน ใช้ $ds^2=dx^2+dy^2-du\,dv+\varepsilon P[f(u)du^2+f(v)dv^2]$ เฉพาะที่อย่างน้อยหนึ่งใน $u,v\le0$. เนื่องจาก $f=0$ บน negative half-line แต่ละจุดเป็น vacuum หรือ exact pp หนึ่งลำ. นิยาม $F_0'=f$ โดย $F_0=0$ สำหรับ $s\le0$ และ $F_0=1$ สำหรับ $s\ge1$. ตั้ง

$$F_\lambda(s)=s+\lambda(r)F_0(s),\quad T=F_\lambda(u)+F_\lambda(v),\quad Z=F_\lambda(v)-F_\lambda(u).$$

ถ้า $\lambda\ge\varepsilon\max(-P,0)$ และ $\lvert\nabla\lambda\rvert\le 1/2$, แผ่น $T=0$ ไม่ตัดบริเวณที่ $u,v>0$ เพราะ $F_\lambda$ เพิ่มและรักษาเครื่องหมาย. ณ $u>0,v\le0$ คำนวณด้วย inverse metric ของ pp ได้

$$g^{-1}(dT,dT)=\lvert\nabla\lambda\rvert^2 F_0(u)^2-4[1+(\lambda+\varepsilon P)f(u)]\le-3.75.$$

กรณีอีกลำสลับ $u,v$. ขอบนี้เป็น analytic และใช้กับบริเวณ $T\le0$ ทั้งหมด ไม่ใช่ sampling criterion. สำหรับ seed จริง กำหนด $I_* = e^{-4}[(R+w)^2-R^2]/2$, $A=16\pi m_0 I_*$, $B=4\pi m_2 I_*+|\eta|e^{-8}$. จาก integral ของ Poisson potential ได้ $-P\le A\log^+(r/R)+B$: monopole มี $\log(r/s)$ โดย $s\ge R$; integral สองส่วนของ quadrupole ถูกจำกัดด้วย $I_*$ เพราะ $s^3/r^2\le s$ ด้านในและ $r^2/s\le s$ ด้านนอก; compact bump squared ไม่เกิน $e^{-8}$. ภายในโพรงใช้ quadrupole $\kappa r^2$ ที่ต่อกันที่ $R$. ดังนั้นเลือก $L=\max(R,\varepsilon A)$ และ

$$\lambda(r)=\varepsilon[A\log(L/R)+B]+\tfrac{\varepsilon A}{2}\log(1+r^2/L^2).$$

ได้ทั้ง lower bound ต่อ $-\varepsilon P$ และ $\lvert\nabla\lambda\rvert\le\varepsilon A/(2L)\le1/2$. ต่างจากการเอาแผ่น $t=0$ ที่อาจเอียงผิดมาฝืนเรียกชื่อใหม่: แผ่นข้อมูลนี้ฝังคนละแบบในเรขาคณิตขาเข้าที่ทราบ, ไม่มีการแก้หรือ clamp stress. ในโค้ด invert $F_\lambda$ แยกกัน, pull back metric และ stress ด้วย Jacobian, ตรวจ $g^{TT}$ เทียบสูตร analytic แล้วหา normal projections ของ Einstein–dust residual ด้วยอนุพันธ์เชิงตัวเลขคนละทาง. $\Box_g T$ และ $\Box_g Z$ ไม่จำเป็นต้องเป็นศูนย์; การใช้เป็นข้อมูลจริงจึงต้องสร้าง GH gauge sources และ boundary treatment ที่สอดคล้องกัน. **ยังไม่ได้วิวัฒน์แผ่นนี้ผ่านช่วงซ้อนกัน และไม่เรียกมันว่าขอบฟ้าหรืออ้างกลไกย้อนเวลา.**

ผลที่ $\varepsilon=.03$: จาก 24 ตัวอย่างของข้อมูล exact ทั้งสอง polarity และทิศลำ บริเวณตั้งแต่แกนถึง $r\sim10^4$ มี 12 จุดที่ normal ของเวลาเดิมไม่ timelike แต่ normal ใหม่ผ่านทุกจุด ($\max g^{TT}=-5.87289$ ในชุดตัวอย่าง). ที่สามจุดซึ่งตรวจ constraint แยกสองจุดใน shell และหนึ่งจุด vacuum, residual สูงสุดที่ขั้นอนุพันธ์ .003 คือ $7.60\times10^{-9}$; ใน vacuum อยู่ใกล้ numerical floor จึงไม่อ้างลำดับลู่เข้าจากจุดนั้น. คำนวณ first metric derivatives ด้วย inverse-map Hessian, คำนวณ $H_a=-\Gamma_a$ สำหรับ reduced GH initial constraint, และบันทึก active optical covectors ที่ทดสอบ null แล้ว. ผล derivative และ gauge ที่จุดตัวอย่างตรงกับ finite differences ไม่เกิน $1.16\times10^{-10}$ และ $3.53\times10^{-11}$ ตามลำดับ. [สคริปต์และจุดข้อมูล](../../research-mission/annular-limit-verification/incoming_slice.py) · [ตัวอย่าง seed](../../research-mission/annular-limit-verification/incoming_slice.json)

แผ่นใหม่แก้ข้อจำกัดของ normal ขาเข้าเท่านั้น. มันไม่ตัด log tail เพื่อสร้าง exterior แบนแบบ finite: จาก $\Delta_\perp P=-16\pi q$ กับ $q\ge0$ ไม่เป็นศูนย์และมี support จำกัด, flux ของ $\nabla P$ ผ่านวงกลมที่ล้อมแหล่งคงเป็น $-16\pi\int q$ ไม่เป็นศูนย์. ค่าเฉลี่ยเชิงมุมของ $P$ จึงมี log tail และตั้ง $P$ เป็นศูนย์นอกกล่องใน ansatz เดิมไม่ได้โดยไม่เพิ่มแหล่งหรือเปลี่ยนเรขาคณิต. การเข้าคู่ exterior จริงยังเป็นข้อกำหนดแยก และตำแหน่งที่ metric coordinate eigenvalue เล็กอาจทำให้ solver แข็งแม้ normal พิสูจน์ว่า timelike.

## 4. เงื่อนไขทดสอบเส้นกลับถึงนาฬิกาสถานี

ถ้า phase จริง $\Phi$ ที่ calibrate ทั้งสถานีและขาภายนอกเป็นฟังก์ชันค่าเดียวและไม่ลดตามเส้นเหตุอนาคตทั้งลูป การรับก่อนส่งบน worldline เดิมเป็นไปไม่ได้: ขา timelike ของสถานีเพิ่ม phase อย่างเคร่งครัด แม้ขา null บางช่วงมี phase คงที่. สำหรับส่วนเชื่อมที่ยังไม่มีเรขาคณิต การส่งจาก $E$ ไปยังพอร์ต $A$ แล้วรับจาก $B$ กลับที่ $R$ ต้องมี $\Phi(A)-\Phi(B)$ อย่างน้อยเท่ากับผลรวม phase increases ของขาภายนอกและช่วงสถานี $R\to E$. จะเปลี่ยน normalization แบบบวกก็ได้ แต่เปลี่ยนจุดอ้างอิงทีละแขนเพื่อสร้าง time advance ไม่ได้. [Minguzzi](https://arxiv.org/abs/0909.0890)

บน exact one-arm pp ที่ $\varepsilon=.03$ ใช้การยิง geodesic สะท้อนกลับระหว่างจุดภายนอก: echo ถึงเร็วกว่า flat reference แต่ยังถึง **หลังส่ง .629109540801 หน่วยเวลาประจำสถานี**. ถ้าตั้งเป้ารับก่อนส่ง .05 หน่วย ต้องมี phase regression **.675712891425** ในส่วนเชื่อมสมมุติ ภายใต้ calibration เดียวกัน; หาขารับโดย backtrace จากเหตุการณ์ก่อนส่งที่ระบุ ไม่ยืมขากลับของ echo ปกติ. Exact unquotiented one-arm model มี subquadratic tail และ complete transverse space จึงเข้าทฤษฎีบท globally hyperbolic ของ [Flores–Sánchez](https://doi.org/10.1088/0264-9381/20/11/322); ผลนี้ไม่บอก coupled extension. [สมการ งานคำนวณ และขอบเขตของ phase gate](../../research-mission/annular-limit-verification/causal_phase_gate.md)

## 5. ผลแยก amplitude, mesh และ constraint ในสนามอ่อน

คำนวณครบ 20 คู่ polarity กับ 4 กรณี raw. ตารางนี้คง $\varepsilon=.00075$ และขนาดกล่องเดิม ทุกช่องเป็นเปอร์เซ็นต์ของ $\|Q_\mathrm{retarded}\|_2$ ตลอด waveform; ตัวเลขในคู่คือ **ตามยาว / ขวาง**.

| $h$ | FCT − PM2 | raw − continuum | FCT − continuum | PM2 − continuum |
|---:|---:|---:|---:|---:|
| .168 | 291.564 / .716 | 446.875 / 133.095 | 234.913 / 132.570 | 432.431 / 132.834 |
| .112 | 148.350 / 1.132 | 90.380 / 110.803 | 149.078 / 109.641 | 65.476 / 110.055 |
| .084 | 64.276 / 1.449 | 61.468 / 80.077 | 107.016 / 78.236 | 55.007 / 78.821 |
| .056 | 28.523 / 1.784 | 33.938 / 37.578 | 63.919 / 34.779 | 83.332 / 35.599 |

ช่องว่าง FCT–PM2 ตามยาวลดต่อเนื่องเมื่อเพิ่มความละเอียดที่แอมพลิจูดคงที่ แต่ที่ตาข่ายละเอียดสุดทั้งคู่ยังห่าง continuum มาก และ PM2 ตามยาวกลับแย่ลงเทียบตาข่ายก่อนหน้า. ไม่ใช้ผลจากแอมพลิจูดเดียวบนตาข่ายละเอียดสุดสรุปว่าลิมิตคู่ $h,\varepsilon\to0$ สลับลำดับกันได้. [ข้อมูล waveform และ provenance](annular_limit_results.json) · [สรุปรันและคำสั่ง](../../research-mission/annular-limit-verification/VERIFICATION.txt)

ที่ $h=.084$ เมื่อลด $\varepsilon$ ตาม $.00075\to.000375\to.0001875$ ช่องว่าง PM2–raw ตามยาวลด **66.2771% → 33.1150% → 16.5514%** ของ $\|Q_\mathrm{retarded}\|_2$; สอดคล้องกับการแก้ลำดับสูงกว่าสำหรับ source ที่กำหนดบนตาข่ายเดิม. สำหรับ FCT อัตราส่วนของผลต่างระหว่างคู่แอมพลิจูดติดกันในช่องตามยาวเป็น **2.483** ไม่ใช่ .5. ที่ $\varepsilon$ ต่ำสุด FCT–PM2 ยังต่าง **118.011% ตามยาว** แต่เพียง **.362% ขวาง**. การเปลี่ยนจาก $t$ เป็นเวลาประจำสถานีให้การเปลี่ยน waveform ในกรณีเหล่านี้ไม่เกิน .0013% ของ reference; clock reparameterization ที่ศูนย์กลางไม่อธิบายผลต่างนี้.

ในแต่ละคู่ยังตรวจการปิด decomposition $E_\mathrm{dir}=E_{zz}+R_\mathrm{grid}+(R_\mathrm{jet}-R_\mathrm{grid})+(E_\mathrm{dir}-E_\mathrm{jet})$ ที่มี normalizations เดียวกัน. ที่ $h=.084,\ \varepsilon=.0001875$ ผลต่าง FCT–PM2 มี norm สี่พจน์ **.362%, 115.383%, 1.842%, 3.242%** ตามลำดับ. พจน์ $R_\mathrm{grid}$ เป็นส่วนของ local GH constraint-curvature budget; มันระบุตำแหน่งที่ต้องตรวจ stage source balance ก่อน ไม่ใช่หลักฐานว่า discretization ส่วนใดส่วนหนึ่งเป็นต้นเหตุเพียงอย่างเดียว. Norm ไม่บวกกันเชิงสเกลาร์. ลิมิต $\varepsilon\to0$ ที่ตาข่ายเดิมของ FCT ยังไม่ได้รับการยืนยัน และตัวอ่านขวางอย่างเดียวไม่พอรับรอง solver.

## ขั้นถัดไปที่มีผลต่อความเป็นไปได้จริง

1. เริ่ม GH จาก $T=0$ ใหม่: ใช้ $H_a=-\Gamma_a$ จากคำตอบ exact **เป็นข้อมูลขาเข้า** แล้วใช้ gauge source ที่กำหนดอย่างสอดคล้องหรือ driver ที่วิวัฒน์แยก ไม่กำหนด $H_a$ จากอนุพันธ์เมตริกที่กำลังแก้ให้หักล้าง constraint เอง. ตรวจ exact one-arm control และผลของ outer boundary ก่อนอ้างว่าผ่านช่วงซ้อน. คง active eikonal เฉพาะที่มีสสาร และหยุดเมื่อสมมติฐาน dust หรือความถูกต้องของ evolution ใช้ต่อไม่ได้.
2. เทียบ paired-stage density, optical momentum และ GH source divergence บน support ของสสารเพื่อแยก FCT defect จากผลของ finite-domain boundary. ต้องให้ observable ทั้งสองช่องลู่เข้าและทดสอบขาด้วยเวลา station ก่อนใช้แบบจำลองทำนาย strong-field propagation. การทำให้แผ่นขาเข้า spacelike ไม่ได้สร้างหรือปิด causal loop.
3. เฉพาะเมื่อมี regular matched exterior และ connector จริง ให้ตรวจ phase gate บนเส้นที่ยิงได้และหาเหตุการณ์รับก่อนส่งบน worldline เดิมพร้อมทดสอบ payload ที่เลือกอิสระ. ถ้าองค์ประกอบนี้ไม่มี ผลยังเป็น numerical qualification ไม่ใช่ chronology violation.
