# Finite cosmic-string loop shock: ตรวจแหล่งปฐมภูมิ

สถานะ: ตรวจสมการในต้นฉบับและแยกผลอนุมานของโครงการออกจากผลที่ผู้เขียนต้นฉบับรายงาน ใช้ \(c=1\), \(\mu\) เป็น rest energy ต่อความยาวและ \(E\) เป็นพลังงานของ **คลื่นเดียว** ในกรอบ CM

## 1. Gott: เงื่อนไขเส้นตรง ไม่ใช่เงื่อนไขวงปิด

- [Gott, Phys. Rev. Lett. 66, 1126 (1991)](https://doi.org/10.1103/PhysRevLett.66.1126) สร้าง exact solutions สำหรับสตริงเส้นตรงไม่ตัดกัน กรณีสมมาตรเป็นสตริงยาวอนันต์ขนานกันและวิ่งสวนทางกัน เงื่อนไขคือ \(\gamma_s\sin(4\pi G\mu)>1\) สำหรับ \(\gamma_s\) ของ **แต่ละเส้น** ในกรอบสมมาตร ไม่ใช่ relative Lorentz factor ของคู่ บทความตั้งข้อสังเกตว่าการก่อตัวของหลุมดำอาจขัดขวางกรณีวงขนาดจำกัด แต่ไม่ได้ให้ผล trapped surface ของวงคู่ที่บูสต์
- [Carroll, Farhi, Guth & Olum, arXiv:gr-qc/9404065](https://arxiv.org/pdf/gr-qc/9404065), §II: ด้วย rest deficit \(\alpha=8\pi G\mu\) และ rapidities \(\pm\xi\), ตัวแปรเทียบเกณฑ์คือ \(\cosh\xi\,\sin(\alpha/2)\); holonomy รวมของ Gott regime เป็น spacelike แบบ \(2+1\). ข้อห้ามการสร้างจาก timelike total momentum ของงานนี้อยู่ใน **open \(2+1\)** และไม่ใช่ข้อพิสูจน์แทน initial-value problem ของ finite loops ใน \(3+1\).
- [van de Meent, Phys. Rev. D 87, 025020 (2013), Eqs. (13)–(20)](https://arxiv.org/pdf/1211.4365) หา exact orthogonal ultraboost ของ **สตริงตรงอนันต์** โดยตรึง \(\Lambda=\gamma_s\mu\); มี null-rotation holonomy และ curvature support เฉพาะตัวสตริง แม้ metric ใน impulsive coordinates จะมี \(\delta(u)\) ทั้งระนาบ ผลนี้ไม่หักล้าง ring pp-wave: profile ของเส้นตรงเป็นเชิงเส้นแต่ละฝั่งและ Hessian นอกเส้นเป็นศูนย์ ขณะที่ profile วงใน \(D=4\) เป็นลอการิทึมนอกวง จึงมี vacuum Weyl impulse ที่นั่น
- อนุมาน: เมื่อ \(G\mu\to0\) ที่ตรึง \(G\Lambda\), Gott comparator เข้าใกล้ \(\kappa_G=4\pi G\Lambda>1\). เลขนี้เป็นตัวเทียบจากเส้นตรงเท่านั้น; ไม่มีการนำ holonomy เส้นตรงไปสวมให้วง finite. [Shlaer & Tye, arXiv:hep-th/0502242](https://arxiv.org/abs/hep-th/0502242) เสนอ instability ต่อ perturbing photons/gravitons สำหรับระบบ Gott เส้นตรง ไม่ใช่ simulation ของวงคู่

## 2. Shock และ marginal matching ที่ทำซ้ำได้ใน 4D

[Eardley & Giddings, arXiv:gr-qc/0201034](https://arxiv.org/pdf/gr-qc/0201034), Eqs. (5)–(7), (17)–(24), (28)–(43) และ [Kohlprath & Veneziano, arXiv:gr-qc/0203093](https://arxiv.org/pdf/gr-qc/0203093), Eqs. (2.1)–(2.2), (2.23)–(2.25):

- เมื่อ \(u=t-z,\ v=t+z\), พจน์พื้นหลังคือ \(-du\,dv\) และ \(T_{uu}=\rho(x,y)\delta(u)\). สมการ shock คือ \(\Delta_\perp\Phi=-16\pi G\rho\). สำหรับ point shock \(E\), \(\Phi=-8GE\log(r/r_0)\). สัญลักษณ์ \(\mu\) ใน Eardley–Giddings คือพลังงานอนุภาค **หนึ่งตัว** ไม่ใช่ความตึงสตริง
- แต่ละแผ่นของผิวอยู่ที่ \(u=0,v=-\Psi_+\le0\) หรือ \(v=0,u=-\Psi_-\le0\). ให้ \(\Omega\) เป็นโดเมนในระนาบ transverse และ \(C=\partial\Omega\): \(\Delta(\Psi_\pm-\Phi_\pm)=0\) ใน \(\Omega\), \(\Psi_\pm>0\) ภายใน, \(\Psi_\pm|_C=0\), และ \(\nabla\Psi_+\!\cdot\!\nabla\Psi_-=4\) บน \(C\). ทั้งสองแผ่นอยู่บน incoming characteristic data ไม่ได้ใช้หรือแก้ spacetime ใน \(u>0,v>0\)
- Point benchmark พลังงานเท่ากัน: แผนที่จาก unit disk \(w\) ไปโดเมนจริง
  \[
  f_a(w)=\frac{2GE(1-a^2)}{a}\log\frac{1+aw}{1-aw},\quad 0<a<1,\qquad
  b=2f_a(a),\quad f_a(-a)=-f_a(a).
  \]
  กิ่งที่ต่อเนื่องจาก \(b=0\) มี \(f_0(w)=4GE\,w\). ใช้ Eqs. (36)–(43): อนุพันธ์ \(f'_a(w)=4GE(1-a^2)/(1-a^2w^2)\). คำนวณจุดสูงสุดสมการ (43) จาก \(\log[(1+a^2)/(1-a^2)]=4a^2/(1+a^2)^2\) ได้ \(a\simeq0.6152920480\), \(b_\mathrm{EG}/(4GE)\simeq0.8047423425\); นี่คือ cutoff ของการสร้างผิวบน slice/ansatz นี้ ไม่ใช่ cutoff สากลของการก่อตัวของหลุมดำ. [Yoshino & Rychkov, arXiv:hep-th/0503171](https://arxiv.org/abs/hep-th/0503171) ใช้ slice หลังจาก slice ของ Eardley–Giddings เพื่อทดสอบ apparent horizon ของ **point shocks**
- Kohlprath–Veneziano §III วิเคราะห์ finite homogeneous beams และบางกรณี \(b\ne 0\); §IV วิเคราะห์ profile axisymmetric ทั่วไปที่ \(b=0\). คืนปัจจัย \(8\pi G\) ที่ผู้เขียนตั้งเป็น 1: \(r_c=4G\sqrt{E_1(<r_c)E_2(<r_c)}\) ใน \(D=4\). นี่เป็นงานต้นฉบับที่ใกล้ที่สุดสำหรับกลไก extended-beam matching. ผลเฉพาะวงและ offset ด้านล่างเป็นอนุมาน ไม่ใช่ผล ring-pair ที่รายงานในบทความนั้น

### อนุมานสำหรับวง NEC และวงหนา

สำหรับวงรัศมี \(R\) และพลังงาน \(E\), \(\rho= E\,\delta(r-R)/(2\pi R)\), ดังนั้น \(\Phi=-8GE\log(\max(r,R)/R)\). หน่วย normalize ด้วย \(\int\rho\,d^2x=E\); เมื่อ \(E>0\), \(T(k,k)=\rho\,\delta(u)\,(du(k))^2\ge0\) ในเชิง distribution สำหรับ null \(k\). สำหรับสองวงเหมือนกันที่ \(b=0\), ผิว outer มี \(r_c=4GE\) เมื่อ \(4GE>R\), และ \(\Psi_\pm=8GE\log[r_c/\max(r,R)]\); ที่ \(r_c=R\) อนุพันธ์มี jump จึงไม่ใช้เป็น smooth-edge certificate. สำหรับวงที่ตรึงอยู่ในระนาบ transverse ณ turning point, \(E=2\pi R\Lambda\), ทำให้ \(4GE/R=2\kappa_G\). ดังนั้นช่วง straight comparator \(\kappa_G>1\) อยู่ในช่วงที่มี outer marginal surface ของ **วงแสงที่ชนตรงแกน**; ทั้งสองข้อความไม่ได้สร้าง CTC ของวง

สำหรับ \(b>0\), หากดิสก์ support รอบ **แต่ละ** ศูนย์อยู่ใน \(\Omega=f_a(\{|w|<1\})\) แบบมี clearance, Poisson kernel \(P_\Omega(x,y)=-\partial_{n_x}G_\Omega(x,y)\) เป็นฮาร์มอนิกใน \(y\) บนดิสก์นั้นสำหรับ \(x\in C\). ค่าเฉลี่ยบนวงและบน radial mixture ที่ normalize เท่ากันจึงเป็น \(P_\Omega(x,y_\mathrm{center})\). สร้าง \(\Psi_\pm\) ด้วย Dirichlet Green functions ของ **profile จริง**; ความเป็นบวกตาม Green function positivity และ normal derivatives ที่ขอบเท่ากับ comparator แบบจุดทุกตำแหน่ง. การนำ \(\Psi\) ของจุดมาวางตรง ๆ ภายในวงไม่ถูกต้อง. ผลคงอยู่สำหรับ annulus หนาแบบ radial ใด ๆ ที่ support อยู่ภายในทั้งหมด แต่ข้อพิสูจน์นี้ไม่ตัดกรณี support ตัด \(C\), โปรไฟล์ไม่สมมาตร หรือผิว topology/slice อื่น. \(b\) ในที่นี้วัดระยะระหว่างศูนย์วง ไม่ใช่ระยะระหว่างแกนสตริงคู่ใน Gott

ตัวตรวจแบบ conservative ที่ไม่ต้อง minimize เชิงตัวเลข: ถ้า \(q=a^2w^2\) ใน unit disk แล้ว \(\operatorname{Re}(1/(1-q))\geq1/(1+a^2)\); integrate \(f'_a\) ตามเส้นตรงจาก \(\pm a\) ไป \(w\in\partial\mathbb{D}\). ได้ clearance อย่างน้อย \(4GE(1-a^2)(1-a)/(1+a^2)\). ขอบเขตนี้เพียงพอ แต่ไม่จำเป็นสำหรับ containment

## 3. ความสัมพันธ์กับวง Abelian–Higgs จริง

- [Helfer, Aurrekoetxea & Lim, Phys. Rev. D 99, 104028 (2019), Eqs. (8)–(10), App. A & C](https://arxiv.org/pdf/1808.06678) แก้ Einstein–Abelian–Higgs แบบ \(3+1\) สำหรับ **วงเดี่ยว** เริ่มนิ่งและปล่อยให้ตึงหดเอง พบทั้ง unwinding/radiation และ apparent-horizon formation; เปรียบเทียบ Nambu–Goto \(r(\tau)=R\cos(\tau/R)\) ได้ดีจนรัศมีใกล้ core width. \(2GM_\mathrm{loop}>\delta\) เป็นตัวทำนายจาก hoop estimate ที่งานเทียบกับตัวเลข ไม่ใช่ทฤษฎีบทของการชนวงคู่ และความเร็วหดตามรัศมีไม่ใช่ axial CM boost. [Aurrekoetxea, Helfer & Lim, arXiv:2002.05177](https://arxiv.org/abs/2002.05177) วิเคราะห์ waveform ของการหดแบบวงเดี่ยว ไม่ตอบผลของวงคู่เช่นกัน
- [Ortaggio, Krtouš & Podolský, arXiv:gr-qc/0503026](https://arxiv.org/pdf/gr-qc/0503026), §IV–V ได้ impulsive ring/rod หลังบูสต์ black ring ตามทิศต่างกันใน **5D**; กรณี orthogonal boost ของ static ring มี disk-shaped remnant. [งานต่อยอดใช้ spinning black rings](https://arxiv.org/abs/gr-qc/0506064) ยังเป็น **5D**. ทั้งสองไม่ใช่ seed ของ 4D Abelian–Higgs หรือหลักฐาน NEC ของวงที่ใช้ที่นี่
- [Verbiest & Achúcarro, arXiv:1106.4666](https://arxiv.org/abs/1106.4666) พบ reconnection หลายครั้งและผลของแกนสตริงใน flat-space simulations ของ Abelian–Higgs high-speed string crossings; เป็นหลักฐานว่าปฏิสัมพันธ์แกนสำคัญเมื่อพบกัน ไม่ใช่คำทำนายผล black hole/CTC ของวงคู่แบบ self-gravitating

### สเกลที่ต้องแยกจากผลวรรณกรรม

ใน flat Nambu–Goto approximation ให้ \(R_0\) เป็นรัศมีที่จุดกลับตัวของวงใน \(z'=0\). บูสต์ตามแนวตั้งฉากระนาบด้วย \(V\); บน worldsheet, \(z=Vt,\ t'=t/\gamma\), และ \(\delta(z')=\delta(z-Vt)/\gamma\). สำหรับ fixed lab-time windows เมื่อตรึง \(\gamma\mu\), \(T^{tt},T^{tz},T^{zz}\) ลู่สู่ null dust ที่วง \(R_0\); tangential stress มี prefactor \(\mu/\gamma\) และหายไป. การประมาณนี้อธิบาย **weak flat-stress limit** ไม่ใช่การพิสูจน์ convergence ของ family คำตอบ Einstein–Abelian–Higgs. ถ้าเริ่มที่ phase ที่วงมี radial motion พลังงานของวงใน rest frame ยังเป็น \(2\pi R_0\mu\) ไม่ใช่ \(2\pi r(\tau)\mu\)

สำหรับ finite core, บน lab slice \(t\) ส่วนต่าง \(z'\) ให้ \(t'=t/\gamma-Vz'\); profile ที่ลิมิตต้อง integrate null-projected stress \(T'^{tt}+2T'^{tz}+T'^{zz}\) บน cut นี้ ไม่ใช่แค่ boost ค่า \(\mu\) ของสตริงนิ่ง. ที่ coupling คงที่ Helfer et al. ให้ \(\delta=1/(\eta\sqrt{\lambda_\mathrm{AH}})\) และ \(\mu\propto\eta^2\): ถ้าลด \(\mu\) ผ่าน \(\eta\) ที่ \(G,\lambda_\mathrm{AH},R\) คงที่ แกนจะกว้างขึ้น ไม่ได้แคบลง. จึงต้องระบุการควบคุม \(\delta/R\), วิธีแก้ Hamiltonian/momentum/Gauss constraints และวิธีวัดความคลาดเคลื่อนจาก characteristic shock ก่อนเทียบกับวงจริง. ยังไม่มีหลักฐานตรงจากแหล่งที่ตรวจว่ามี family ของคู่ finite loops ที่ผ่านทั้งหมดนี้และจัดส่งข้อมูลย้อนเวลาได้

## 4. เกณฑ์สรุปผล

- **Quasi-local:** ผิวปิดที่ matching สำเร็จเป็น marginal trapped-surface certificate บนข้อมูลคลื่นเข้าของแบบจำลองที่ระบุ ไม่ใช่ event horizon หรือ chronology horizon. เมื่อหาผิวด้วยวิธีนี้ไม่เจอ ไม่ได้ยืนยันว่าไม่มี black hole. [Eardley–Giddings, discussion หลัง Eq. (44)](https://arxiv.org/pdf/gr-qc/0201034) แยกผิวที่สร้างจาก outermost apparent horizon โดยตรง
- **ข้อห้ามแยกต่างหาก:** [Hawking, Phys. Rev. D 46, 603 (1992), §II/V](https://doi.org/10.1103/PhysRevD.46.603) ([ฉบับเต็ม](https://lweb.cfa.harvard.edu/~loeb/Hawking_C.pdf)) จำกัดการสร้าง compactly generated future Cauchy horizon จาก noncompact initial slice ภายใต้สมมติฐานด้านพลังงาน/ความสม่ำเสมอของทฤษฎีบท; ไม่อนุมานข้อห้ามสากลจากการเจอผิว marginal และไม่อ้างว่า distributional wavefront ได้ผ่านสมมติฐานของทฤษฎีบทโดยอัตโนมัติ
- **Same-clock bit:** ต้องแสดงเหตุส่ง \(p_S\) และรับ \(p_R\) บนนาฬิกาอ้างอิงที่กำหนด โดย \(\tau_R<\tau_S\) และ signal path เป็น future-directed causal ตั้งแต่ \(p_S\) ถึง \(p_R\), พร้อม payload ที่ผู้รับไม่ได้รู้ก่อนการส่ง. เนื่องจาก \(p_R\ll p_S\) ตามนาฬิกาเดียวกัน การมี \(p_S\preceq p_R\) จริงปิด causal loop ที่มีช่วง timelike. พิกัดกระโดดจากการแปลง shock chart, advance ของ echo, หรือผิว marginal ไม่ได้ตรวจเงื่อนไขนี้. แบบจำลอง incoming shocks ยังไม่คำนวณ signal path ดังกล่าว
