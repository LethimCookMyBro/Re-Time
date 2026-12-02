# CHRONOS-X · กระแสที่รับแรงครบในอันดับหนึ่ง และขอบตอบสนองของพอร์ต ERN

**คำตัดสิน:** พอร์ตไดโพลของแขน extremal Reissner–Nordström (ERN) ตอบสนองจริงเมื่อรวมแรงปฏิกิริยา. สำหรับผิวตัด passive ผล **สถิต** ลดเป็นกำลังสองเมื่อเข้าใกล้ \(r=a\); พัลส์ finite-frequency ที่รันไม่ลดตามขอบนี้ แต่หน้าสัญญาณเดินตามกรวยนัลล์. แอมพลิจูดและเวลาที่ลดลงจากค่าฐานไม่เปลี่ยนลำดับเหตุ. ใช้ชุดนี้เป็น calibration; สำหรับเส้นทางย้อนอดีตแยกไปตรวจ [Krasnikov pair ที่ไม่ใช้รอยต่อรูหนอน](KRASNIKOV_WALL.md).

## 1. แหล่งที่รวมแรงปฏิกิริยา

ใช้ \(G=c=a=|Q|=1\) ในตัวเลข; \(a=M_{\rm inner}\), \(Q=+a\) ใน convention \(F_0=Q\,dz\wedge d\phi,\ z=Y=\cos\theta\). บน \(ds^2=-fdt^2+dr^2/f+r^2d\Omega^2,\ f=(1-a/r)^2\) ใช้ perturbation \(T^\mu{}_\nu=Y\,{\rm diag}(0,k,P,P)\), \(J^\phi=P/Q\). ไม่ใช้ dust หรือ material current ข้าม cut. Maxwell current เรียบที่แกนเพราะ \(\partial_\phi\) หายที่ขั้ว. ตรวจทั้งสี่สมการ \(\nabla_\mu T^\mu{}_\nu=F_{\nu\alpha}J^\alpha\) และ \(\nabla_\mu J^\mu=0\). สมดุลแนวรัศมีให้
\[
 P=\frac r2\left[k'+\left(\frac2r+\frac{f'}{2f}\right)k\right],
 \quad [r(r-a)k]'=2(r-a)P.
\]
เมื่อ \(k\) เรียบและ compact จึง \(\int(r-a)J^\phi dr=0\). กระแสแนวโทโรอิดัลที่ไม่เป็นศูนย์ต้องกลับทิศตามรัศมีใน **ansatz นี้**; ใส่แรง traction, dipole density, shear หรือ momentum จะเปลี่ยนสมดุล. โปรไฟล์ใช้ทั้งทรงกลมเชิงมุมในฮาร์มอนิก \(\ell=1\), ไม่ใช่วงลวดที่จำกัดเฉพาะละติจูด. ความหนาแน่นศูนย์ของ dipole ล้วนทำให้ NEC ติดลบที่ซีกหนึ่ง และ radial null Maxwell stress ของพื้นหลังเป็นศูนย์; จึงใช้เป็น perturbation ไม่ใช่สสารตัวรองรับทั้งหมด.

**Preload ที่ไม่ต้องสมมติ lapse:** ชั้นทรงกลมเป็นกลางมี \(\rho_0>0,\ p_{r0}=0,\ p_{t0}=\rho_0 r\Phi'/2\) และแก้
\[
 H=1-2m(r)/r+Q^2/r^2,\quad m'=4\pi r^2\rho_0,\quad
 \Phi'=(m/r^2-Q^2/r^3)/H,
 \quad ds^2=-e^{2\Phi} dt^2+dr^2/H+r^2d\Omega^2.
\]
ตรงกับสมดุลของ Einstein cluster ในกรอบ radial pressure ศูนย์. ด้วย normalization ถึงอนันต์ \(\Phi-\tfrac12\ln H=-\int_r^\infty 4\pi s\rho_0/H\,ds\). ชั้น \(5a<r<8a\) เพิ่มมวล \(10^{-3}a\) ไม่เปลี่ยน \(m\) ฝั่งใน แต่ให้ lapse multiplier \(0.9997865637\). เลือก \(q=4u(1-u)\), \(u=(r-5a)/(3a)\), \(\rho_0\propto q^2\), \(k=0.02\,\rho_0 q\,g(t)\), \(|g|\le1\). บน exact spherical scaffold ใช้ \(\Phi'\) แทน \(f'/2f\) ใน \(P\). ขอบอนุรักษนิยมให้แรงดันรวมทุกทิศไม่เกิน \(0.500\rho_0\) จึงมี DEC slack. ในตัวแก้ \(\ell=1\) ใช้ \(f_{\mathrm{ERN}}\) เป็น background ของ expansion ร่วมในมวลเล็ก: ผลของ \(O(\rho_0)\) metric บน \(O(k)\) source เป็นอันดับสอง. **ยังไม่ได้แก้สมการสถานะ/ตัวควบคุมของตัวพากระแสหรือทำบัญชีงาน \(J\cdot\delta E\) ที่อันดับสอง.** โปรไฟล์เวลาใช้หลังเตรียม trigger ให้ถึงแหล่งโดยเหตุ–ผล ไม่ได้อ้างว่าเปิดทุกส่วนจากจุดเลือกพร้อมกันได้. [Böhmer–Harko](https://arxiv.org/pdf/0705.1756v2).

## 2. สัญญาณที่ไม่ใช่การเลื่อนผิว

ในเกจ \(h_{aA}=h_{AB}=0\), นิยาม \(h_{tt}=-f A Y,\ h_{rr}=B Y/f,\ h_{tr}=C Y,\ \delta\mathcal A_\phi=b(1-z^2)\). ให้ \(U=6a/r-4a^2/r^2\). Einstein \(tr\) ให้ \(C=-r\partial_t B\); แก้ข้อจำกัดเชิงรัศมีและใส่ใน Maxwell ได้ตัวแปร
\[
 Z=b+Q fB/U,\qquad
 [-f^{-1}\partial_t^2+\partial_r(f\partial_r)-V]Z
 =-\frac{4\pi}{Q}(r^2P-2Q^2 k/U).
\]
ใน \(a=1\), \(V=2(9r^4-18r^2+16r-4)/(r^4(3r-2)^2)>0\). ส่วนผสม \(Z\) คงที่ภายใต้ residual gauge \(\delta b=QL,\ \delta B=-UL/f,\ L'=-L/(rf)\) ใน active sign. ตรวจสมการเทนเซอร์และ Ward โดยตรงและเทียบกับ [Pereñiguez, App. B.2 (149)–(166)](https://arxiv.org/html/2302.10942v4#A2.SS2) และ [Dotti–Fernández Tío (65)–(72)](https://arxiv.org/html/1911.04562v2). ตัวแปรของ Pereñiguez ในสาขานี้เป็นสัดส่วนกับ \(\partial_t Z\) เมื่อ constraints ถูกใช้ จึงห้ามตีความ DC ของตัวแปรอนุพันธ์เป็นการหายของสนามสถิต.

ผิวสถิตที่ \(r+\zeta Y\) ให้ \(\mathcal B_1=-2b/r^2-2Q\zeta/r^3\) สำหรับฟลักซ์หารพื้นที่ และ \(\kappa_1=-\sqrt f\, B/r+U\zeta/(r^2\sqrt f)\) สำหรับ angular extrinsic trace. ดังนั้น \(Z=-r^2\mathcal B_1/2-Qr\sqrt f\,\kappa_1/U\), ตัดการเลื่อนผิวออก. ข้อนี้วัด combination ของ geometry และสนาม ไม่ใช่การบอกว่าข้อมูลรอยต่อทั้งสองปากผ่านแล้ว.

## 3. สถิต: ขอบการผ่านและจุดเสียเสถียรภาพของเงื่อนไขขอบ

ในสูตรต่อไปให้ \(a=Q=1\), \(x=r-1\), เขียน \(W=-Z/(4\pi)\). ฐานของ \((f W')'-VW=0\) ที่ regular horizon และที่ decay กลางไกลคือ
\[
 u=\frac{r x^2}{3r-2},\quad v=\frac{r(30r^2-45r+17)}{30x^3(3r-2)},\qquad f(uv'-u'v)=-1/3.
\]
Forcing \(F_s=r^2P-2k/U\) ให้ Green moment
\[
 \mathcal M=\int v F_s\,dr
 =\int\frac{r^3(25r-17)}{60(r-1)^4}k(r)\,dr>0
\]
ถ้า \(k\ge0\) ไม่เป็นศูนย์; ใช้ integration by parts และ \(k=0\) ที่ขอบ. \(W_{\rm reg}=-3\mathcal M u\) ด้านในชั้น. สำหรับ finite cut เลือกเงื่อนไข **scalar** \(\sqrt f W'_c=Z_L W_c\), where \(Z_L\) เป็น load ไม่ใช่ field:
\[
 W_c=\frac{\mathcal M}{\sqrt f_c\,v_c[Z_* - Z_L]},\qquad
 Z_*=\sqrt f_c\,v'_c/v_c.
\]
ทำ square completion ด้วย \(v\) ของ quadratic energy บน \([r_c,\infty)\) ได้ boundary residue \(\sqrt f_c(Z_L-Z_*)|W_c|^2\) นอกเหนือจากพจน์ไม่ลบใน bulk. \(Z_L=Z_*\) มี static normalizable zero mode \(v\); \(Z_L<Z_*\) ทำให้ quadratic form ติดลบและมี exponentially growing mode สำหรับ time-independent Robin นี้. ใช้เฉพาะ passive \(Z_L\ge0\) ถ้าไม่มีแบบจำลองแรงปฏิกิริยาของขอบสำหรับค่าลบ. กลาง near-cut limit \(Z_*\to-3\), \(|W_c|\le (5+o(1))\mathcal M x_c^2\) สำหรับ passive ทุกค่า; maximum \(Z_L=0\) เทียบ regular horizon \(Z_L\to2\) ใกล้ \(5/3\) เท่า. นี่เป็นขอบ **zero-frequency** ที่ \(k\) และ support ตรึง ไม่ใช่ bound ยอดพัลส์หรือทฤษฎีบทเรื่องทุกวัสดุ. ไม่มีการตั้ง Robin นี้เป็น r.h.s. จาก throat semiclassical.

ที่ \(r_c/a=1.0063\), ค่า \(Z_*\simeq-2.94749/a\); ตั้ง load สูงกว่าจุดศูนย์เพียง \(0.01/a\) ให้ DC gain ประมาณ \(295\) เทียบ Neumann แต่โหลดติดลบและเข้าใกล้ zero stiffness ไม่ใช่ front advance. \(\mathcal M=2.34430\times10^{-8}\) ใน sample normalization; การละทิ้งความเค้นรองรับให้ moment สูงเกินจริง (ค่าสมบูรณ์ลดลง \(19.66\%\) เทียบการใส่กระแสล้วนที่ผิด Ward). Passive physical \(Z\) ที่ cut นี้ \(5.786\times10^{-11}\) ใน normalization \(a=1\).

## 4. Retarded signal กับนาฬิกา

\(r_*=x+2\ln x-1/x\) (หน่วย \(a\)), principal part \(-\partial_t^2+\partial_{r_*}^2\). Zero history และ local Neumann ที่ปลายรับให้ analytic lower bound \(t_{\rm front}=r_*(5)-r_*(r_c)\) จากเริ่ม pulse ณ แหล่ง, ไม่ใช่จากการเลือกที่สถานีก่อน trigger. ใช้ \(g(t)=\sin^4(\pi t/6)\) บน \(0<t<6\). Time-domain weak form กับ independent continuum Laplace solutions ที่สอง cut ให้

| \(r_c/a\) | front \(a/c\) | peak ของ \(|Z|\) (normalized) | peak \(a/c\) จากเริ่ม pulse |
|---:|---:|---:|---:|
| 1.0500 | 32.4641 | \(3.2731\times10^{-5}\) | 39.1619 |
| 1.0063 | 175.3809 | \(3.1244\times10^{-5}\) | 182.0016 |

จึงเห็นว่า **พัลส์ไม่ได้อ่อนตามกำลังสองของขอบสถิต**; proper rate ของ field combination ที่ปลายเพิ่มจาก \(6.57\times10^{-4}\) เป็น \(5.13\times10^{-3}\) ในหน่วยที่ใช้ ไม่ใช่การคำนวณพลังงาน backreaction. ค่า relative Laplace difference สูงสุด \(1.543\times10^{-4}\) และ energy/work residual ต่ำกว่า \(9\times10^{-14}\) บนสอง mesh ละเอียดสุด. Boundary ภายนอกอยู่ไกลพอที่ reflection ตาม continuum ไม่เข้าหน้าต่าง. บาง mesh มี numerical precursor เล็ก; พิสูจน์ front ด้วย finite propagation ไม่ได้ใช้ threshold ของยอด. ไม่อ้าง dynamic horizon limit หรือ robustness ของ apparatus ที่ blueshift สูง.

**เวลาบนเรือนเดียวในแขนที่ไร้แหล่ง (static):** regular \(Z\) จับคู่ได้ในอันดับหนึ่งกับ local magnetic Majumdar–Papapetrou \(H_{\rm MP}=1+1/\rho+\lambda\rho Y,\ \rho=r-1\), \(g=-H_{\rm MP}^{-2}dt^2+H_{\rm MP}^2d\vec x^2,\ F=\star_{\rm flat}dH_{\rm MP}\) ใน orientation เดียว. จาก invariant cut ได้ \(Z=(3/2)\lambda u\) จึง \(\lambda=8\pi\mathcal M\). ตรึงสถานีและกระจกที่ค่าของ \(H_{\rm MP}\) เดิม (\(21,2\)) บนแกน เพื่อให้การเปรียบเทียบเป็น relational. \(\Delta\tau=2\int_{\rho_s(\lambda)}^{\rho_m(\lambda)}H_{\rm MP}^2d\rho/H_s\); อนุพันธ์รวม endpoint motion ให้ \(\delta\Delta\tau=\pm2\lambda(r_m^3-r_s^3)/H_s\). จากฐาน \(2.4706156712\,a/c\) ได้ผลต่าง \(\pm3.83946\times10^{-7}\,a/c\); ทั้งคู่ยังเป็นบวก. MP เป็นคำตอบ exact **เฉพาะที่**, ความสัมพันธ์กับกระแสเป็นอันดับหนึ่ง ไม่ใช้ส่วนปลายของ \(H_{\rm MP}\) แทนภายนอกจริง. [González–Vera](https://arxiv.org/pdf/1011.0678v1).

**ตัวเทียบสองรอยต่อในเวลาเดียวกัน:** ใช้คนละเรขาคณิตกับ active ERN: สองแขนที่ \(r=a\) มี RN inner mass \(m/a=.995\), \(f_{\rm tip}=.01\) (ผิว timelike), BR core รัศมี \(a\). กำหนด lapse \(N=N_0\sec x\) ใน core, \(N_0=.01\); ผิวสองข้าง \(x=-X_A,+X_B\) โดย \(\cos X_i=N_0/N_i\), \(N_i\) เป็น lapse แขนที่ผิว (ด้าน A มี preload). ทั้งสอง pullback ใช้ \(t\) เดียวและ induced sphere เท่ากัน. Maxwell ไม่มี surface current; Israel ให้ \(\sigma_i=-\sqrt{f_{\rm tip}}/(4\pi a)\) และ \(p_i=(\sqrt{f_{\rm tip}}/2-\sin X_i)/(8\pi a)\). ค่านี้เป็น explicit exotic layer ไม่ใช่สสารที่สร้างได้. Core null transit \(a(X_A+X_B)/N_0\), proper echo ของสถานี A \(58.81220\,a/c\)>0, เวลาสากลใน control มี \(g^{-1}(dt,dt)<0\). สอง asymptotic ends แยกกัน; ไม่มีขากลับใน common exterior จริงหรือ dynamic layer law. ถ้าเรขาคณิตเต็มที่ประกบด้วย \(T\) เดียวมี relative cone bound \(|\delta g(v,v)|\le \epsilon[N_0^2dT(v)^2+h_0(v_{\rm sp},v_{\rm sp})]\), \(\epsilon<1\), จะได้ \(dT\ge\sqrt{(1-\epsilon)/(1+\epsilon)}\,d\ell_{\rm opt,0}\) ตาม causal orientation. ยังไม่ได้ตรวจ bound นี้ใน active matching; การหา \(T\) ไม่พบไม่ใช่การพบ CTC. [Bernal–Sánchez](https://arxiv.org/abs/gr-qc/0401112v3).

[ผลดิบ](../../research-mission/current-drive-verification/current-results.json) · [Symbolic check](../../research-mission/current-drive-verification/symbolic.py) · [Primary source screen](../../research-mission/current-drive-verification/PRIMARY_SOURCES.md) · [Verification](../../research-mission/current-drive-verification/VERIFICATION.txt).
