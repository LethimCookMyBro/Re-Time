# Finite Gott screen: สิ่งที่แผ่นคลื่นขาเข้าตัดได้ และสิ่งที่ยังต้องวิวัฒน์

**ผล:** มีค่าที่คู่สตริง **อนันต์** ผ่านเกณฑ์ Gott แต่คู่ริบบอน null ขนาดจำกัดไม่มีผิวมาร์จินัลแบบ Penrose ในคลาสขอบปิดที่ระบุ การไม่พบผิวนั้นไม่ใช่หน้าต่างใช้งาน: ที่พารามิเตอร์เดียวกันแรงเบี่ยงของริบบอนจำกัด ณ รัศมีจากเส้นทางอนันต์เหลือไม่ถึงครึ่งของแบบอนันต์ จึงไม่มีหลักฐานว่าเส้นทางจากแบบอนันต์ยังใช้ได้ ผลเป็นตัวคัดทิ้งแบบจำลองที่ยืมเส้นทางเดิม ไม่ได้ตัดสิทธิ์เส้นทางอื่นหรือ finite Gott spacetime ทั่วไป

ใช้ \(c=1\) (ถ้า \(\lambda\) เป็นพลังงานต่อความยาวใน SI ให้ใช้ \(\alpha=4\pi G\lambda/c^4\)) แยกชัดเจนสามโมเดล: (i) สตริงอนันต์แบบกรวยตัดของ Gott–Ori, (ii) Nambu–Goto (NG) ปิดใน Minkowski สำหรับควบคุมการอนุรักษ์ของแหล่ง และ (iii) สองแผ่น null dust ขาเข้าใน GR ที่แต่ละแผ่นมีแหล่งรองรับขนาดจำกัด ไม่มีการระบุสามเมตริกว่าเท่ากัน หรือกำหนดเมตริกในบริเวณปฏิสัมพันธ์หลังชน

## 1. แหล่ง: จากวงปิดที่อนุรักษ์สู่ตัวเปรียบเทียบแผ่นคลื่น

ที่ \(t=0\) ใช้ลูปสี่เหลี่ยมในระนาบ \(X=0\): ด้านตาม \(z\) แต่ละด้านยาว \(L\) อยู่ที่ \(y=\pm d/2\) วิ่งด้วย \(\pm\beta\hat X\); ด้านปิดตาม \(y\) ยาว \(d\) หยุดเริ่มต้น กำหนด temporal conformal lengths \((\gamma L,d,\gamma L,d)\) ให้ \(\lvert\mathbf X'\pm\dot{\mathbf X}\rvert=1\). คำตอบ exact แบบมี kink คือ \(\mathbf X(t,\sigma)=[A(\sigma-t)+B(\sigma+t)]/2\), \(A'=\mathbf X'_0-\dot{\mathbf X}_0\), \(B'=\mathbf X'_0+\dot{\mathbf X}_0\); primitives เป็นคาบเพราะผลรวมเส้นสัมผัสและโมเมนตัมเป็นศูนย์. สเปกตรัม source เชิงคลาสสิกมาจาก
\[
T^{ab}(t,\mathbf x)=\mu\int(\dot X^a\dot X^b-X'^aX'^b)\delta^3(\mathbf x-\mathbf X)\,d\sigma,\quad X^0=t .
\]
เวฟสมการและ periodicity ทำให้ \(\partial_aT^{ab}=0\) แบบ distribution; ไม่มีแรงภายนอกที่เกิดจากตัดปลาย. เมื่อ \(|t|<\gamma L/2\) สัดส่วนพลังงานของฝาปิดรวม kink strips เป็น \((d+2|t|)/(\gamma L+d)\); พลังงานรวม \(2\mu(\gamma L+d)\), โมเมนตัมรวมศูนย์. ความดันตาม \(z\) ของด้านเร็วคือ \(-\lambda/\gamma^2\) ต่อความยาว โดย \(\lambda=\mu\gamma\) คงที่ในลิมิต

อย่าสลับ null load บนคนละสไลซ์: สำหรับด้านวิ่ง \(+X\), \(u=t-X,\ v=t+X\), ตัวคูณ \(T_{uu}\) บน \(t\) คงที่คือ \((1+\beta)^2/4\), แต่หลังอินทิเกรต \(u\) ที่ \(v\) คงที่คือ \((1+\beta)/2\) เพราะ Jacobian \(2/(1+\beta)\). บนการตัดผ่าน cap แบบ transverse, น้ำหนักต่อ \(d\sigma\) คือ \(\mu[(1+\dot X)-(X')^2/(1+\dot X)]/2\) สำหรับองค์ประกอบ \(X\), อยู่ใน \([0,\mu]\) จาก gauge constraints; บน encounter window ที่มีขอบเขต ช่วงที่ไม่อยู่บนท่อนเร็วมีขนาด \(O(d+|t|)\). จึงมีการลดทอน cap stress เชิงอ่อนใน limit นี้ **ของ matter แบบแบนเท่านั้น** ไม่ใช่ convergence ของเมตริก GR

ใน Einstein–Abelian–Higgs (EAH) boost ตาม \(X\) ไม่หด core ตาม \(y\). สำหรับ vortex ตรงที่สถานะหยุดนิ่ง integrand ของ null projection หลัง Lorentz boost เป็น \(\gamma(1+\beta)(\rho+p_X)/2\) ใต้ \(\int dX'\); virial แบบ transverse ให้ \(\int p_X\,dX'\,dy=0\) สำหรับ vortex คงที่ที่ลดทอนที่อินฟินิตี้ (ไม่บังคับให้เป็นศูนย์ตามแต่ละ \(y\)). ที่ coupling คงที่ \(\mu\propto\eta^2\) และ \(w_\mathrm{EAH}\sim (e_{\rm g}\eta)^{-1}\) จึงโตเป็น \(\sqrt\gamma\) ในหน่วยความยาวเดิมถ้าทำ \(\mu\gamma\) คงที่; ลิมิต smooth ที่ต้องการ \(w_\mathrm{EAH}\ll d,L\) ต้องขยายสเกลมิติ \(d,L\) หรือมี derivation ใหม่ของ coupling. ยังไม่มีการ match metric/constraints ของ EAH ในการทดลองนี้. เทียบ [Shlaer–Tye §§3–5](https://arxiv.org/pdf/hep-th/0502242v2#page=10) (ลูป NG และ estimate) กับ [Helfer–Aurrekoetxea–Lim](https://arxiv.org/abs/1808.06678) (EAH ลูปกลมเดี่ยว)

## 2. Exact: อสมการจำเป็นสำหรับขอบ Penrose จำกัดบนแผ่นขาเข้า

pp wave ด้านหนึ่งใช้ \(ds^2=-du\,dv+dy^2+dz^2+\Phi(y,z)\delta(u)du^2,\ T_{uu}=\rho(y,z)\delta(u),\ -\Delta\Phi=16\pi G\rho\). อีกด้านสลับ \(u,v\). \(\rho_+\) และ \(\rho_-\) ไม่ติดลบ, รองรับคนละแถบในแกน \(y\) ห่างอย่างน้อย \(g>0\), และอินทิเกรตตาม \(y\) ได้ line density \(\le\lambda\) ที่ทุก \(z\), พลังงานรวมของแต่ละ pulse \(\le\lambda L_e\). ค่าคงที่ของ \(\Phi\) ไม่ใช่เวลาเดินทาง; ถ้า \(E>0\), \(\oint\partial_n\Phi=-16\pi GE\) นอกแหล่ง และค่าเฉลี่ยตามวงกลมมีหาง \(-8GE\log r+\mathrm{const}\), ฉะนั้นห้าม clip เมตริกเป็น flat ที่ขอบ source. เหล่านี้เป็น incoming models ไม่ใช่ข้อมูลยุคปลายที่ต่อเป็น EAH asymptotically flat แล้ว

[Eardley–Giddings §§II–IV](https://arxiv.org/pdf/gr-qc/0201034v2#page=6) ให้ \(-\Delta\psi_i=16\pi G\rho_i\) ใน \(\Omega,\ \psi_i|_C=0,\ a_1a_2=4\) บน \(C=\partial\Omega,\ a_i=-\partial_n\psi_i>0\). พิจารณาขอบเรียบ regular compact ที่ล้อมโดเมนเชื่อมต่อ; กรณีหลาย component ต้องใช้กับแต่ละโดเมนแยกกัน ไม่รวมช่วงพิกัดของผิวหลายชิ้น. เลือก \(m=\sqrt{E_1E_2}/\lambda\) กับ \(E_i=\int_\Omega\rho_i>0\), และ \(Z,H\) เป็นช่วง \(z,y\) ของขอบ. จาก marginal per unit \(z\), \(m\le\min(Z,L_e)\); ไม่ต้องให้ขอบล้อมแหล่งทั้งก้อน

จาก Gauss \(p_i=a_i/(16\pi GE_i)\) เป็น density มีอินทิกรัลหนึ่งบน \(C\). Green identity ด้วยฟังก์ชัน harmonic \(y\) ให้ค่าเฉลี่ยของ \(y\) ที่ขอบเท่าค่าเฉลี่ยของแหล่งภายใน, แยกอย่างน้อย \(g\); ดังนั้น \(\mathrm{TV}\ge g/H\). Cauchy–Schwarz ของ \((\sqrt{p_1}-\sqrt{p_2})(\sqrt{p_1}+\sqrt{p_2})\) ให้ \(\mathrm{TV}\le\sqrt{1-\mathcal A^2}\), \(\mathcal A=\int\sqrt{p_1p_2}=P/(8\pi G\sqrt{E_1 E_2})\) จาก \(a_1a_2=4\). แล้ว
\[
P=\oint ds>2\sqrt{Z^2+H^2}\ge2\sqrt{m^2+H^2},\qquad
\alpha^2>\frac{H^2(m^2+H^2)}{m^2(H^2-g^2)}.
\]
อสมการแรกใช้ \(\int|dz|\ge2Z,\ \int|dy|\ge2H\) และ triangle inequality ของ Euclidean norm; equality จะต้องให้ absolute tangent ratio คงที่ ซึ่งเป็นไปไม่ได้ที่ extrema ทั้งสองแกนสำหรับขอบเรียบ nondegenerate. ความเป็นบวกของ flux ให้ \(H>g\). ทำ minimum ที่ \(H^2=g^2+g\sqrt{g^2+m^2}\) และใช้ \(m\le L_e\) จึงได้
\[
\boxed{\quad \alpha>\sqrt{1+(g/L_e)^2}+g/L_e\quad}
\qquad \Longleftrightarrow\qquad L_e>\frac{2\alpha g}{\alpha^2-1}\quad(\alpha>1).
\]
จึงตัดอสมการตรงข้ามรวม equality ในคลาส smooth นี้. สำหรับ exact delta-line ให้ใช้เฉพาะคลาสที่มี Green identity และ normal traces ตามสมมติฐาน; การส่ง limit จาก smooth อย่างเดียวไม่ได้พิสูจน์ exclusion ที่ equality ของขอบ singular. แบบ noncompact control: คู่ line อนันต์ห่าง \(d\) ให้ slab กว้าง \(W=d/\sqrt{1-\alpha^{-2}}\), ผลคูณ flux ที่ขอบ \(4\alpha^2(1-d^2/W^2)\), เท่ากับ 4 ได้แต่ไม่ใช่ผิวปิด

## 3. Exact comparator: เส้นทางอนันต์หลุดจากสเกลที่ยืมแรงเบี่ยงเดิมได้

สำหรับคู่อนันต์สมมาตร ใช้ \(s=4\pi G\mu\in(0,\pi/2)\), \(\kappa=\gamma\sin s>1\) ตาม [Gott (1991)](https://doi.org/10.1103/PhysRevLett.66.1126). เลือก witness แบบสมมาตรที่ \(t=0\) ของ [Ori (1991), Eqs. (1)–(2), Fig. 2](https://doi.org/10.1103/PhysRevD.44.R2214) โดยแทน \(d\) เป็นระยะสองเส้นเต็ม: ใน rest wedge \(w_0=x_0\cos s+(d/2)\sin s,\ \beta>w_0/x_0,\ x_1=x_0/\gamma\). จาก \((\beta-\cos s)(\beta+\cos s)=(\kappa^2-1)/\gamma^2\) ได้
\[
x_{1,\inf}=\frac{d\kappa(\beta+\cos s)}{2(\kappa^2-1)}.
\]
พิกัด unwrapped ที่ seam ห่างข้ามแนวเฉพาะ route นี้ \(r=\kappa x_1-(d/2)\cos s\) จากการหมุน wedge ใน rest frame. เส้นตรงที่ unfold วิ่งบน \(z=0\) และตัดแกน seam; หมุน seam กลับสู่ rest chart ข้างหนึ่งให้พิกัดขวาง \(r\cos s\) จากแกนสตริง และ boost ตาม \(X\) ไม่เปลี่ยน \(y,z\). ใน limit \(\gamma\to\infty\), \(4\pi G\mu\gamma=\alpha>1\) คงที่ ได้ \(x_\inf=d\alpha/(\alpha^2-1)\) และระยะตั้งฉากขวางบน null comparator \(r_\inf=d(\alpha^2+1)/(2(\alpha^2-1))\ge x_\inf\). เป็น infimum **เฉพาะครอบครัว witness** ไม่ใช่ความยาวขั้นต่ำของ CTC ทุกเส้น

สำหรับ uniform line จำกัดใน \(z\) ที่ \(z'= -L/2\) ถึง \(L/2\), ให้ \(r>0\) เป็นระยะจากเส้น ณ ระนาบ \(z=0\). อัตราส่วนแรงเบี่ยงเทียบเส้นอนันต์คือ
\[
F_{\rm kick}(L,r)=\frac{1}{\pi}\int_{-L/2}^{L/2}\frac{r}{r^2+z'^2}dz'=\frac{2}{\pi}\arctan\frac{L}{2r}.
\]
อนุพันธ์ tidal ที่จุดเดียวกันเป็น \(\Phi_{yy}=16G\lambda(L/2)/(r^2+(L/2)^2)=-\Phi_{zz}\) จาก potential logarithmic; ใช้อนุพันธ์ ไม่ใช้ additive coordinate time shift. ใน thin/uniform comparison \(g=d,\ L_e=L\), ช่วง \(L\le2\alpha d/(\alpha^2-1)\) ทำให้ \(r_\inf\ge L/2\), อัตราส่วนไม่เกิน \(1/2\). อีกวิธีบอกความไว: แม้แค่ให้ **local comparator** \(\alpha F_{\rm kick}(L,r_\inf)>1\) ยังต้อง
\[
\frac{d}{L}<\frac{\alpha^2-1}{\alpha^2+1}\tan\!\left(\frac{\pi(\alpha-1)}{2\alpha}\right)
\sim \frac{\pi}{2}(\alpha-1)^2 .
\]
จึงต้องการลำดับสเกลเข้มกว่าแค่ \(r_\inf\ll L\) เมื่ออยากรักษาส่วนเกินเล็ก ๆ เหนือค่าหนึ่ง. นี่ไม่ใช่การนิยาม holonomy ของ finite source ด้วยแรงเบี่ยงจากจุดเดียว

สำหรับ smooth ribbon ที่มี halfwidth \(w\), taper ข้างละ \(s_t\), แกนกลางเป็น plateau และ \(r>w\), integration เหนือ transverse fibers ให้ \(F_{\rm kick}(L-2s_t,r+w)\le F_{\rm smooth}\le F_{\rm kick}(L,r-w)\). ในโจทย์ \(L=1,\ d=.1,\ w=.006,\ s_t=.025\), \(g=.088,\ L_e=.975\), จึงได้ \(\alpha_\mathrm{bound}=1.09432125856\). ที่ \(\alpha=1.08,\gamma=64\) ค่า \(\kappa=1.07994874292,\ 2x_\inf=1.29807692308,\ F_{\rm kick}=0.416974104467\). ค่าขอบ smooth คือ \([0.398532131931,0.419825280642]\); local thin comparator เกินหนึ่งต้องการ \(d/L<.00897773753534\) เทียบกับ \(d/L=.1\) ของเคส. ดู [results.json](../../research-mission/finite-gott-verification/results.json)

## 4. Positive controls, หลักฐานเชิงตัวเลข, และสิ่งที่ไม่อนุมาน

1. **Exact finite-support control:** point-pair map ของ EG มี \(F'(w)=R(1-a^2)/(1-a^2w^2)\) สำหรับ disk preimages \(\pm a\) และ \(R=4GE\). ถ้าแทนจุดด้วย disk positive ที่สมมาตรเชิงรัศมี, มีพลังงานเท่าเดิมและอยู่ใน \(\Omega\) ทั้งก้อน, harmonic mean-value ในตัวแปรตำแหน่งแหล่งทำให้ Poisson boundary flux เท่าเดิมทุกจุด. ทดสอบทั้ง EG pair และ finite disk replacement; ไม่ใช่ proxy สำหรับริบบอนเรียวโดยอัตโนมัติ

2. **Exact ample-density existence:** ให้ \(R=4G\sqrt{E_1E_2}\) จากพลังงานเต็มของแต่ละแผ่น; สมมติรองรับของทั้งคู่ใน disk ร่วมรัศมี \(R/16\). Normalize \(R=1\). บนลูกบอล analytic derivatives \(\|f'-1\|_\infty\le1/4,\ f(0)=0\), \(\Re f'>0\) ให้ univalence และ disk รัศมี \(3/4\) อยู่ใน image; preimages ของแหล่งจึงมี \(|a|\le1/12\). ถ้า \(\delta=\|f'-g'\|_\infty\), การเทียบ inverse ให้ \(\lvert a_f-a_g\rvert\le\delta/9\). Poisson kernel เฉลี่ยต่อพลังงาน \(P_{i,f}\) มี Wiener norm \(\|P_{i,f}-1\|\le2/11\) จากอนุกรม \(2\sum_{n>0}|a|^n\), และ Lipschitz \(\|P_{i,f}-P_{i,g}\|\le(32/121)\delta\). Log มี norm \(\le\log(11/9)\) และ Lipschitz ตัวคูณ \(11/9\). ใช้ outer analytic lift ของ \(\tfrac12(\log P_1+\log P_2)\): real constant คงเดิมและ positive Fourier modes คูณสอง (real input จึงไม่เพิ่ม norm). Exponential ให้ derivative map ซึ่งห่างจาก 1 ไม่เกิน \(2/9<1/4\) และ contraction \(32/81<1\). Fixed point สร้างขอบที่ \(|F'|=4G\sqrt{E_1E_2P_1P_2}\) เมื่อคืนหน่วย จึงตรง EG; kernel มี analytic band จาก preimages ที่อยู่ลึก, ขอบ regular. เป็น sufficient bound แบบห่าง threshold ไม่ได้ใช้รับรอง candidates ใกล้ \(1.45\)

3. **Numerical candidates:** คู่ริบบอน smooth ของข้อ 3 ใช้ conformal map, FFT ของ \(\log\sqrt{P_1P_2}\) และ warm-start; ทดสอบ degree \(63,111,239\) แล้ววัดซ้ำบนมุมเลื่อน 2100 จุดและ quadrature แหล่งอิสระ \(118\times18\) ต่อช่วง \(z\) (มีสามช่วง), ไม่ใช่ point-grid ที่ใช้ fit. ที่ degree 239, \(\alpha=1.45\) ให้ residual สูงสุดที่ sample \(2.64317436\times10^{-6}\), \(\alpha=1.50\) ให้ \(1.88643911\times10^{-7}\). Margins ของ full support box ประมาณ .03483/.04912; คุม angular distance ระหว่าง sample ด้วย \(\sum_n n|c_n|\), และ lower bound ของ \(\Re F'\) ด้วย \(\sum_n n(n-1)|c_n|\) (arithmetic ปกติ, ไม่ใช่ interval arithmetic). นี่คือ **สอง numerical candidates** ไม่ใช่ existence certification ที่จุดนั้น และไม่ใช่ bracket ของ transition. Pilot ค่าต่ำกว่านั้นไม่ converge หรือ residual ใหญ่ จึงไม่ใช้เป็นหลักฐาน exclusion. Exact exclusion ที่ \(\alpha=1.08\) มาจากอสมการ ไม่ได้มาจาก solver

**Causal gate:** บริเวณที่นำมาใช้จริง \(U=\{u<0\}\cup\{v<0\}\). ใน \(v<0\) field \(\partial_v\) เป็น future null และ \(du\ge0\) สำหรับ causal tangent; เส้นที่ออกจากอดีตร่วมเข้า \(u>0\) จึงย้อนกลับผ่านอดีตร่วมไม่ได้. ถ้าอยู่ใน single-wave domain ทั้งเส้น การวนแบบ causal จะต้องให้ \(u\) คงที่และวิ่งเพียงตาม nonperiodic generators; อีกแผ่นสมมาตรกัน. ข้ออ้างส่งกลับโดยต่อการเลื่อนพิกัดสองฝั่งจึงต้องแตะบริเวณปฏิสัมพันธ์ที่ยังไม่ทราบ metric. เทียบ [Shore §4](https://arxiv.org/abs/gr-qc/0210048). ผิวบน incoming sheets ไม่ใช่ event horizon, การพิสูจน์ caustic ไม่ใช่ event horizon เช่นกัน, และการวิวัฒน์ maximal globally hyperbolic development เพียงอย่างเดียวมี no-CTC โดยนิยาม; ถ้าเสนอ extension ต้องบอกสมการและกลไกเลือก continuation เพิ่มเติม

**ด่านถัดไป:** เลือก incoming profiles สองเคสยึดผลนี้ (\(\alpha=1.08\) ถูกคัดในคลาสนี้; \(\alpha=1.50\) มี candidate). สร้าง characteristic data หนาจำกัดโดยแก้ null constraints รวม corner; ห้ามบวก kick สองคำตอบ. ใช้ matching invariants ของ [Jezierski §4](https://arxiv.org/abs/gr-qc/0406084) เป็น check ใน impulsive limit ไม่ใช่แทน PDE; local double-null evolution ให้ตรวจ constraint convergence, จุดที่ \(\det D\) ของ optical Jacobi map หาย, และ first returned/escaping front ต่อ observer ที่กำหนด. Caustic ของ chart ต้องแยกจาก curvature blowup หรือ horizon. ผลของ surrogate ที่ไม่ถึงซ้ำให้ตัด route อนันต์ ไม่ตัดทุก finite EAH. ผลสำเร็จของ shortcut จะยังไม่ผ่านเป้าหมาย: e.g. ต้องมี fixed prep, เลือกบิตอิสระที่ \(\tau_S\), แยก record ทั้งหมดที่ \(\tau_R<\tau_S\) บน station เดิม โดยไม่นับ no-click ทิ้ง

[หลักฐานการรันและกู้คืน](../../research-mission/finite-gott-verification/VERIFICATION.txt) · [primary-source gap memo](../../research-mission/finite-gott-verification/PRIMARY_SOURCES.md) · [บันทึกข้อโต้แย้ง](../../research-mission/finite-gott-verification/COUNCIL.md) · [ดัชนี PDF](../../PAPER/finite-gott/MANIFEST.json)
