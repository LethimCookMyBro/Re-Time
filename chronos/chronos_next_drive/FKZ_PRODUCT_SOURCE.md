# CHRONOS-X · ข้อจำกัดของแหล่งสร้างแกน FKZ: จากข้อมูลตั้งต้นถึงสนามควอนตัม

**สถานะ:** ผลคณิตศาสตร์ภายใต้สมมติฐานที่ระบุ และตัวเลขทำซ้ำได้ ไม่ใช่การแก้ evolution ทั้งกาลอวกาศหรือการส่งข้อมูลย้อนอดีต เป้าทางฟิสิกส์คือหาว่ามีวิธีสร้างและรักษาทางผ่านได้หรือไม่ **ก่อน** เสนอการขับให้เกิด clock shift

## 1 · การใส่ extrinsic curvature ไม่ช่วยถ้ายังยึดปลอกเดิมทั้งคู่

เริ่มจาก [FKZ §§II.D, IV](https://doi.org/10.1103/PhysRevD.108.024034) และ [finite core รอบก่อน](../FKZ_FINITE_CORE.md). ให้ข้อมูลตั้งต้น \((\Sigma,\gamma,\mathcal K)\) มีแกนเรียบ มีปลอกรูปทอรัสเปิดที่ต่อกับเมตริกภายนอก FKZ ที่ยังไม่ถูกขับ **ทั้ง** induced metric และ extrinsic curvature:

\[
\gamma=dR^2+4R^2 d\theta^2+(a+R\cos 2\theta)^2d\phi^2,\qquad \mathcal K=0,\qquad 0<R<a .
\]

ไม่สมมติสมมาตรหรือ maximal slicing ภายใน เลือก \(R_*\) ในปลอก ตัดออกด้านนอกแล้วต่อกลับด้วยภายนอกอุดมคติของ FKZ: ในระนาบ meridian ใช้ \((\varrho-a,z)=(R\cos2\theta,R\sin2\theta)\); มุม \(2\theta\) กาง \(4\pi\) เพราะมาจากอวกาศ Euclidean สองสำเนาที่ผ่าที่ดิสก์และต่อข้ามฝั่ง ตัดท่อเล็ก \(R<R_*\) ออกจาก exterior นี้ แล้วติดกับแกนเดิมบนปลอกซ้อน ไม่เกิด junction layer เพราะข้อมูลตรงกันบนช่วงเปิด

ผลเป็นข้อมูลตั้งต้นครบถ้วน ไม่มีขอบภายใน มีอย่างน้อยสองปลาย asymptotically Euclidean ที่ \(\gamma=\delta,\mathcal K=0\) นอกรัศมีจำกัด จึงมี ADM \(E=P=0\) ที่แต่ละปลาย ส่วนที่ต่อเข้ามาเป็น vacuum. ถ้า \( \mu\ge |J|_\gamma\) (initial-data DEC) ทุกจุดในแกน จะผ่านสมมติฐานของ [Hirsch–Zhang, Corollary 2.2](https://arxiv.org/html/2203.01984#S2) และต้องได้ \(\Sigma\simeq\mathbb R^3\), ขัดกับการมีสองปลาย ดังนั้นแกนใด ๆ ที่ตรงกับ **ข้อมูลเต็มบนปลอกนี้** ต้องมีอย่างน้อยหนึ่งจุด \(\mu<|J|_\gamma\). ไม่ได้พิสูจน์ว่าความหนาแน่น \(\mu\) ติดลบ ณ จุดนั้นเสมอ

ข้อสรุปยังใช้ถ้าอุปกรณ์จริงอยู่นอกท่อที่ตัดได้ เช่น ต่อมวลไว้ไกล ๆ แต่ไม่เปลี่ยนปลอกเดิม; เงื่อนไขเป็นเรื่องการมี zero-ADM extension ที่ต่อได้ ไม่ใช่ ADM ของอุปกรณ์เดิม Canonical classical scalar ที่ \(V\ge0\), Maxwell และ dust/Vlasov เป็นตัวอย่างแหล่งที่ผ่าน DEC และใช้ลำพังไม่ได้ในกรณีนี้ ถ้าเปลี่ยน \(\mathcal K\) ที่ขอบจนไม่มี extension ดังกล่าว หรือเปลี่ยนเรขาคณิตปลอก ก็พ้นสมมติฐาน ไม่ได้แปลว่าผ่าน momentum constraint, traversability หรือ causal control

ตัวอย่างตรวจ sign (\(8\pi G=c=1\)): สำหรับ \(\mathcal K=\kappa\gamma\) บนส่วนที่ \(\gamma\) แบน ได้ \(\mu=3\kappa^2,|J|=2|\nabla\kappa|\). DEC บังคับ \(2|\nabla\kappa|\le3\kappa^2\); \(\kappa=0\) ที่จุดหนึ่งจึงบังคับให้เป็นศูนย์ตลอดปลอกเชื่อมถึงกัน (ตาม Grönwall บนเส้นที่พารามิเตอร์ด้วย arc length และ \(\kappa\) bounded) การเพิ่ม expansion แล้ว taper เป็นศูนย์บนปลอกแบนจึงไม่ใช่ตัวหลบข้อห้าม

### เปลี่ยนข้อมูลเต็มของปลอกแล้วสร้างแหล่งจริงในสมการได้: แต่มีราคาที่วัดได้

คง spatial metric \(\gamma\) ของ cap เดิมแล้วเลือก \(\mathcal K=\kappa_{\rm CMC}\gamma\) โดย \(\mathcal K=+\mathcal L_n\gamma/2\), \(\kappa_{\rm CMC}\) คงที่และไม่เป็นศูนย์. สำหรับ canonical **classical** massless scalar ให้ \(\varphi=0,\ \pi=n(\varphi)=\sqrt{R_\gamma+6\kappa_{\rm CMC}^2}\) ในหน่วย \(8\pi G=c=1\). Hamiltonian constraint \(R_\gamma+(\mathrm{tr}\mathcal K)^2-|\mathcal K|^2=2\mu\) ได้ \(2\mu=\pi^2\); momentum constraint ให้ \(J=0\) ทั้งโดย \(\nabla\mathcal K=0\) และโดย \(\nabla\varphi=0\). นี่เป็น exact Einstein–scalar initial data ไม่ใช่การนิยามสสารย้อนหลังจาก metric evolution ที่กำหนดเต็ม

ตัวเลือกที่ยืนยัน \(\pi^2>0\) โดยไม่พึ่งการหาค่าต่ำสุดจากกริด: ใช้ \(|S'|\le8, |S''|\le120\) สำหรับ smooth step ตามพารามิเตอร์ \(t\in[0,1]\). จากสมมาตรใช้เพียง \(t\le1/2\), เขียน \(u=1/t\ge2\) และ \(S(1-S)\le e^{2-u}\), \(\ell'\le u^2+4,\ |\ell''|\le 2(u^3+8)\) สำหรับ logit \(\ell\). การคร่อมแยกแต่ละโมโนเมียลให้สองค่าข้างต้น. จาก \(r\le f\le2r,\ 1\le f'\le2,\ f''\le2(kb)^2/b\), angular warp รองรับที่ \(r\ge.7b\) จึงได้ \(|\Delta B/B|\le[(kb)^2+3200]/[b(a-b)]\). ใช้ \(R_\gamma=2(K_h-\Delta B/B)\). เลือก \(|\kappa_{\rm CMC}|=1.01\sqrt{[k^2+((kb)^2+3200)/(b(a-b))]/3}\) เช่น \(354.2323~\mathrm{m}^{-1}\) สำหรับ \(a=1\) m, \(b=.01\) m. ตัวเลขนี้เป็นตัวอย่างรับประกัน ไม่ใช่ค่าต่ำสุด

**การส่งไปข้างหน้าที่คำนวณจาก evolution ของสสาร:** ใกล้แกนกลางจาน (ไม่ใช่ใกล้ริมวงแหวน) ข้อมูลเป็น Euclidean, \(\mathcal K=\kappa_{\rm CMC}\gamma,\pi=\sqrt6|\kappa_{\rm CMC}|\); uniqueness ของ Einstein–scalar ใน domain of dependence จึงให้ stiff FLRW ภายใน chart ที่ผ่าดิสก์แล้วต่อสองฝั่ง. กำหนด \(s=c\tau\), scale factor \(A(s)=(1+3\kappa_{\rm CMC}s)^{1/3}\), radial null comoving range \(\eta(s)=\int_0^s ds'/A(s')\). วางสองนาฬิกา comoving \(z=\pm a/8\); แกน light path \(d=a/4\) อยู่ใน chart ถ้า \(3a/8<(a-b)/2\), โดยลูกบอลข้อมูลตั้งต้นก่อนรับอยู่ไม่เกิน \(a/8+d=3a/8\) จากศูนย์จาน. กรณีขยาย ข้ามได้ใน proper time หลังส่ง **7.45834 ns**, \(\nu_{\rm recv}/\nu_{\rm emit}=0.07493\), จาก \(A=\sqrt{1+2\kappa_{\rm CMC}d}\) ที่รับ. นี่เป็น null/test-light transfer ไปอนาคตบน metric ใน domain ที่ derive จากแหล่ง ไม่ใช่การคงเทนเซอร์เดิมแล้วยัด time shift. กรณีหด เวลาถึง crunch ของนาฬิกานี้ **3.139 ps**, comoving reach ทั้งหมด **1.412 mm** น้อยกว่า \(d=0.25\) m จึงไปไม่ถึง detector เดียวกันใน chart นี้

ผิวปิดจากจานทั้งสองเชื่อมข้าม cap เป็น fixed sphere ของ reflection \(z\mapsto-z\) พร้อมสลับแผ่น (\(\theta\mapsto\pi-\theta\)); ดังนั้น \(H=0\), และ future null expansions \(2\kappa_{\rm CMC}\) ทั้งคู่. [Penrose](https://doi.org/10.1103/PhysRevLett.14.57) ให้ null incompleteness ใน MGHD ทิศอนาคตเมื่อหด (ทิศอดีตเมื่อขยาย) จาก scalar NEC และ noncompact Cauchy slice; ไม่ได้หาตำแหน่ง event horizon จาก trapped surface เพียงอย่างเดียว

**ตัดสสารให้กะทัดรัดและให้ asymptotically flat ได้ แต่ไม่ได้ exterior ที่เข้าถึงได้ในขาหด:** ในปลายทั้งสองที่รัศมี areal \(r\ge r_0=2a\) ใส่ \(\gamma=dr^2/f+r^2d\Omega^2,\ f=1-2m(r)/r+v(r)^2,\ \mathcal K^i{}_j=\mathrm{diag}(v',v/r,v/r)\). เงื่อนไขให้ \(\mathcal K\) ตามนี้ทำให้ \(J=0\), ส่วน \(R_\gamma=2(1-f-rf')/r^2\) ให้ \(\mu=2m'/r^2\) หลังหักล้างเทอม \(v\) ใน Hamiltonian constraint. เลือก \(m(r_0)=\kappa_{\rm CMC}^2r_0^3/2\),
\(m'=(3/2)\kappa_{\rm CMC}^2 r^2\chi^2\), \(\chi=1-S((r-r_0)/(r_1-r_0)),\ r_1=3a\).
ให้ \(\varphi=0,\pi=\sqrt6|\kappa_{\rm CMC}|\chi,\ v=\mathrm{sgn}(\kappa_{\rm CMC})\sqrt{2m/r}\) จนถึง \(r_2=\max(2r_1,4m_\infty)\), แล้วค่อย taper \(v\) ไปศูนย์นอก \(r_2\). ได้ \(f=1\) ช่วงแรก (และตรงทุกอนุพันธ์ที่ \(r_0\)), นอก \(r_2\) มี \(1-2m_\infty/r\ge1/2\) ทำให้ \(f>0\) ตลอด transition. ปลายสุดคือ time-symmetric Schwarzschild มี ADM \(c^2m_\infty/G\). ในตัวอย่าง **\(1.1873\times10^{33}\) kg ต่อปลาย** และ \(2m_\infty=1.7635\times10^6\) m; ทั้งค่าความกะทัดรัดและหางสสารเป็นส่วนของคำตอบที่ต้องรับ ไม่ใช่ design target. ขยายยังคงผล forward ใน axial diamond เพราะการตัดไกลกว่าขอบ diamond แต่ไม่ได้พิสูจน์การสื่อสารกับผู้รับภายนอกสองทาง

ในขาหด เลือก \(r_1<r_*<2m_\infty\) ในส่วนข้อมูล vacuum ที่เป็น ingoing Schwarzschild slice. ที่ \(r_*\) พื้นผิว \(r=\mathrm{const}\) spacelike และทุก future causal direction ชี้ไป \(r\) เล็กลง; จึงไม่มีขาออกจากแกนผ่าน separator นี้ใน **predictable shared vacuum exterior**. ส่วนนอกปลายที่เปลี่ยน slicings อยู่บน Schwarzschild ก้อนเดียวกัน: \(F=1-2m_\infty/r\), สำหรับ \(r>2m_\infty\) ใช้กราฟ \(T'=v/(F\sqrt{F+v^2})\), และใกล้/ผ่านขอบฟ้าใช้ ingoing PG ที่ regular แทน \(T\). Backwards causal paths จากผู้รับภายนอกที่เวลาจำกัดใน reference exterior หันข้าม \(r_*\) เข้าด้านในไม่ได้ จึงตัดข้อมูลตั้งต้นส่วน vacuum; ใช้ domain-of-dependence uniqueness ไม่ใช้ trapped sphere อย่างเดียว. ไม่อ้าง extension ใด ๆ นอก MGHD และไม่ใช้ข้อสรุปนี้ย้อนมาห้ามขาขยายทั้งหมด

## 2 · ตัวชี้วัดควอนตัมที่ไม่ขึ้นกับ curvature-squared counterterms

บนแถบเรียบ \(.4<r/b<.6\) ของแกนตัวอย่าง ได้ exact local \(\mathbb R^{1,1}\times H_k^2\) (\(k=\kappa/b,\ B=a\)). ใน orthonormal frame ให้ indices \(2,3\) เป็นระนาบ \(H_k^2\) และให้ \(z\) ตามแนววงแหวน กำหนด

\[
D=T_{\hat0\hat0}-\tfrac12(T_{\hat2\hat2}+T_{\hat3\hat3}),\qquad U=\frac{c^4}{8\pi G}.
\]

กำหนด Newton \(G\) ที่สเกลโน้มถ่วงที่เทียบแล้ว, \(\Lambda=0\), และเทอมแรงโน้มถ่วงถึงลำดับ curvature-squared. Einstein tensor ต้องการ \(D_{\rm geom}=-Uk^2\) (ความดันสองทิศใน \(H^2\) เท่ากับศูนย์) บน product นี้ \(\nabla\mathrm{Riem}=0\), tensor จากความแปรผัน \(R^2\) เป็น \(-2k^4 g_{\rm flat}\) บน block แบนและ \(+2k^4 h_H\) บน block โค้ง (ใช้ variation ตาม \(g^{ab}\)); tensor จาก \(\mathrm{Ric}^2\) เป็นครึ่งหนึ่ง ส่วน \(\mathrm{Riem}^2\) ลดได้ด้วย Gauss–Bonnet สี่มิติ จึงได้ \(\delta T_{\hat0\hat0}=\delta T_{\hat2\hat2}=\delta T_{\hat3\hat3}\) สำหรับเทอมเหล่านี้ และ **หักล้างใน \(D\)**. เรื่องนี้ไม่หักล้าง \(\Lambda g\) หรือการเปลี่ยน Newton \(G\) จึงต้องตรึงสองค่านี้อย่างอิสระ. อ้างอิงโครงสร้างความกำกวมของ stress: [Décanini–Folacci, 2008](https://doi.org/10.1103/PhysRevD.78.044025).

### คำนวณ reference แบบเปิดเผยทั้งสเกลและตัวแปร

สำหรับ real minimally coupled massless free scalar, ใช้ [Camporesi–Higuchi](https://doi.org/10.1063/1.530850) และ integral เหนือ momentum สองมิติหลัง Wick rotation. เขียน \(v=1/4\) และหน่วยธรรมชาติในสมการ determinant:

\[
Z_\mu(s)=\frac{k^4(\mu/k)^{2s}}{8\pi^2(s-1)}
\left[\frac{v^{2-s}}{2(s-2)}-2\int_0^\infty\frac{u(u^2+v)^{1-s}}{e^{2\pi u}+1}\,du\right].
\]

นี่เป็น density ต่อ proper four-volume; ใช้ \(\tanh(\pi u)=1-2/(e^{2\pi u}+1)\) เพื่อแยกส่วนที่ต่อเชิงวิเคราะห์ได้ ส่วน bracket ที่ 0 เท่ากับ \(-1/30\). ตรวจ \(Z_\mu(0)=k^4/(240\pi^2)\) แยกจาก heat coefficient: \(R=-2k^2,\,\mathrm{Ric}^2=2k^4,\,\mathrm{Riem}^2=4k^4\); \((5R^2-2\mathrm{Ric}^2+2\mathrm{Riem}^2)/(360(4\pi)^2)=k^4/(240\pi^2)\).

\[
\rho_0=-\hbar c\,Z'_\mu(0)/2
=\hbar c k^4\left[-0.0004801270188281+\frac{\log(k/\mu)}{240\pi^2}+C_{\rm loc}\right].
\]

\(C_{\rm loc}\) คือ finite local shift ใน convention นี้ ไม่ได้ตั้งเป็นศูนย์ในข้อจำกัดของ \(D\). Boost invariance ให้ \(p_z=-\rho_0\); vary \(H^2\) ที่ \(\mu,C_{\rm loc}\) คงที่เพื่อได้ \(p_H=-\rho_0+(k/2)\partial_k\rho_0\). จึงได้ \(p_H=\rho_0+\hbar c k^4/(480\pi^2)\) และ \(D_0=-\hbar c k^4/(480\pi^2)\) เหมือนกันทุกสเกลและทุก \(C_{\rm loc}\). การทวนอิสระใช้ trace anomaly และ \(\Box\langle\phi^2\rangle=0\) ใน homogeneous reference; อีกการทวนใช้ proper-time Mellin subtraction ได้ coefficient \(-0.00048012701882809144\). [Moretti 1997](https://doi.org/10.1103/PhysRevD.56.7797) ให้ stress จาก Euclidean ζ action; [Karabali–Kürkçüoğlu–Nair 2019 §IV.A](https://doi.org/10.1103/PhysRevD.100.065005) วาง determinant geometry เดียวกันแล้วสำหรับ pair production จึงไม่อ้างว่า geometry หรือเครื่องมือ ζ นี้ใหม่

### ขอบ state-independent สำหรับ patch ที่อยู่ได้นานจำกัด

ส่วนต่างของ \(D\) ระหว่างสอง states คือ normal ordering ของ \((\partial_z\phi)^2+\frac12|\nabla_H\phi|^2\): point-split kernel เป็น positive-type แต่ละพจน์ จึงใช้วิธี [Fewster](https://arxiv.org/abs/gr-qc/9910060) ของ worldline difference QEI. ใช้ spectral variables \(p\) ตามแกนและ \(q=k\sqrt{u^2+1/4}\) ตามระนาบโค้ง. เมื่อเขียน \(d\nu_H=(q/2\pi)\tanh(\pi\sqrt{q^2/k^2-1/4})\mathbf 1_{q\ge k/2}\,dq\), ถูกคร่อมด้วย transverse flat measure โดยไม่ต้องเปรียบเทียบ mode ที่ความถี่คนละค่า. ความถี่ \(\omega=\sqrt{p^2+q^2}\); น้ำหนัก \(D\) คือ \((p^2+q^2/2)/(2\omega)\). ตัดตัวคูณ \(\tanh\) และเปิดโดเมนถึง \(q=0\) ให้ upper bound; เฉลี่ยมุมใน momentum sphere จะลดเหลือ \(2/3\) ของ flat energy cost. ดังนั้น

\[
\frac{\int g^2 D\,d(ct)}{\int g^2\,d(ct)}
 \ \ge\ D_0-\frac{\hbar c}{24\pi^2}\frac{\int|g''|^2\,d(ct)}{\int g^2\,d(ct)}.
\]

อาศัย [Fewster–Pfenning](https://arxiv.org/abs/math-ph/0602042) เพื่อจำกัด ground state มาใน **common causally convex diamond** ไม่สมมติ global ground state ของ cap. สำหรับ unshifted ultrastatic seed ใช้ \(L<.1b\) ที่ \(r=.5b\); causal curve จากยอดหนึ่งผ่านจุดใดแล้วไปยอดอีกด้านใช้ระยะทางจากจุดกลางได้ไม่เกิน \(L\) โดย global ultrastatic time. ออกถึงขอบแถบต้องเดินอย่างน้อย \(.1b\), อ้อมถึง angular cut ต้องเดินอย่างน้อย \(\pi(.4b)\) ใน \(\theta\) หรือ \(\pi a\) ใน \(\phi\); chart ที่ unwrap จึงไม่เสียทางลัดไปนอกบริเวณตรงนี้. ถ้าคง product เพียงช่วงสั้นในเรขาคณิตที่ถูกขับ ต้องพิสูจน์ common causally convex diamond ใหม่ (หรือระบุ global time ที่ทำให้ bound ถึงขอบ chart ยังจริง), ไม่อ้างว่า local coordinate window เพียงอย่างเดียวรับรองได้

เลือก sample ที่ได้ ratio ต่ำสุดบน \(H^2_0[-L,L]\) ด้วย clamped beam: \(\lambda=2.3650203724\) เป็นรากต่ำสุดของ even mode \(\tan\lambda=-\tanh\lambda\); odd branch รากแรกใหญ่กว่า (สมการ \(\tan\lambda=\tanh\lambda\) ใน \((\pi,3\pi/2)\) โดยราก 0 ไม่ให้ eigenmode). \(g(x)\) แปรตาม \(\cos(\lambda x)-[\cos\lambda/\cosh\lambda]\cosh(\lambda x)\), \(x=ct/L\). นอกช่วงเป็นศูนย์และ \(g=g'=0\) ที่ปลาย จึงประมาณด้วย smooth compact sample ใน \(H^2\) โดยใช้ causal slack. Ratio เท่ากับ \(\lambda^4/L^4\) ไม่ได้อ้างว่าเป็น optimum ของ product QEI ที่ยังไม่ relax

สสาร classical เพิ่มเติมที่ obey DEC ไม่ลด \(D\): สำหรับ \(i=2,3\) ทดสอบสอง future null vectors \(e_{\hat0}+e_{\hat i}\), \(e_{\hat0}-e_{\hat i}\), DEC ให้ \(T_{\hat0\hat0}-T_{\hat i\hat i}\ge0\). ดังนั้นจำนวน \(N\) ของสนามอิสระที่มีสมบัติดังกล่าว ต้องเป็นไปตาม

\[
N\left(\frac{\hbar c k^4}{480\pi^2}+\frac{\hbar c\,\lambda^4}{24\pi^2L^4}\right)\ge Uk^2 .
\]

| ตัวอย่าง \(a=1\) m, \(b=1\) cm, \(L=.09b\) | ค่า |
|---|---:|
| \(D_{\rm geom}\) | \(-2.18304\times10^{47}\) J/m³ |
| \(D_0\) ต่อสนาม | \(-1.37153\times10^{-20}\) J/m³ |
| Difference cost ไม่เกินต่อสนาม | \(6.36437\times10^{-15}\) J/m³ |
| \(N\) ขั้นต่ำตาม inequality (ไม่ใช่ใบรับรอง EFT หรือ sufficient condition) | \(3.43009\times10^{61}\) |
| หนึ่งสนาม: critical **half** sampling window (proper time) | \(1.24050\times10^{-27}\) s |

ถ้าสมการต้องการ \(D_{\rm geom}\) ตลอด common diamond ที่มี half-width มากกว่าค่าวิกฤตและยังอยู่ใน exact patch, หนึ่งสนามไม่ผ่านแม้จะไม่ใช่ vacuum. ไม่ใช่อายุของรูหนอน ไม่ใช้กับการเปิดตามเวลาที่ทำให้ curvature เปลี่ยนอย่างมีนัยสำคัญ และไม่ใช้กับ warped patch ที่แค่ใกล้ product หาก curvature-squared couplings ไม่ทราบ หรือกับ nonminimal/other fields, boundaries, higher-curvature action จากสมมติฐานชุดนี้อย่างเดียว

## 3 · ทางเลือกที่ยังมีเหตุให้ทดสอบ

Council: สามบทวิเคราะห์อิสระ แยก constraint, vacuum determinant, QEI และการทวนเชิงค้านอีกหนึ่งรอบ. DEC proof ทำให้การ fit โปรไฟล์ \(\mathcal K\) ภายในปลอกเดิมไม่ใช่การค้นหาเชิงกายภาพที่คุ้ม; การเปลี่ยนข้อมูลเต็มของปลอกมี exact canonical precedent ที่ทดสอบได้ข้างบน แต่ไม่ผ่านการเข้าใช้จากภายนอกในขาหด. ฝ่าย QFT แยก \(\rho_0\) ซึ่งเปลี่ยนตาม renormalization จาก \(D_0\) ซึ่งไม่เปลี่ยนบน product นี้. ไม่อ้างความใหม่โดยอาศัยความเห็นตรงกันหรือการค้นไม่พบงาน

**ขั้นตัดสินถัดไป:** เปรียบเทียบกับ [Mironov–Rubakov–Volkova: In hot pursuit of a stable wormhole in beyond Horndeski theory](https://arxiv.org/html/2212.05969#S4), ซึ่งมี action ระบุและเผยแพร่ angular characteristic เร็วกว่า light cone ของ metric บางแห่ง แต่ยังไม่ใช่สัญญาณจากอดีต. ก่อนทำ time shift ให้คำนวณ full kinetic normalization และ cutoff ของโหมดทางไกลทั้งสองปลาย รวม scalar–metric mixing และสิ่งที่ตัวส่ง/รับวัด. ถ้าได้ perturbative channels ที่ต่อถึงห้องทดลองจริง ค่อย trace complete fastest causal path and ordinary exterior return จากพารามิเตอร์ action เดียวกัน. คู่เปรียบเทียบคือ wormhole ที่มีแหล่ง semiclassical ระบุ เช่น [MMP](https://arxiv.org/abs/1807.04726) ซึ่งเป็น long throat ไม่ใช่ทางลัดในผลเดิม. การเปลี่ยนโคนบางทิศหรือ clock offset ที่กำหนดล่วงหน้าไม่ผ่านเกณฑ์บิตบน proper clock เดียว

### ทำซ้ำ

~~~powershell
python chronos/chronos_next_drive/fkz_product_source.py --output chronos/chronos_next_drive/fkz_product_source_results.json
python -m unittest discover -s chronos/chronos_next_drive -p test_fkz_product_source.py -v
~~~

[JSON](fkz_product_source_results.json) · [เอกสารต้นฉบับและ hash](../../PAPER/fkz-product-source/MANIFEST.json).
