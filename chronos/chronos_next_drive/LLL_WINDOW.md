# CHRONOS-X · อ่านบิตจากกระแส flavor ใน MMP แล้วคำนวณการตอบสนองของคอ

**ผล:** ในแบบจำลอง first-pass ของคอ MMP ระดับ 2D สัญญาณกระแสผลต่างชนิดที่สร้างจากเฟอร์มิออนมีประจุสองชนิดสามารถแยกบิตได้ด้วยหน้าต่างอ่านครึ่งพัลส์ที่ BER อุดมคติไม่เกิน 1%. พลังงานที่ใช้ได้ถูกป้อนกลับเข้าในสมการคอ ไม่ถือว่าเป็นโพรบไร้น้ำหนัก. เมื่อคำนวณระยะห่างปากแบบ finite separation ค่า $q=4096$ ที่ดูผ่านเกณฑ์คุมผิวตัดใน short-separation limit **ไม่ผ่านเกณฑ์เพียงพอนั้นแล้ว**. กรณี charge สูงกว่ามี margin ในแบบจำลองย่อ แต่ไม่ทำให้หน้าคลื่นมาเร็วขึ้น. นี่ไม่ใช่การประกอบรูหนอนหรือการทดลองส่งบิตกายภาพ.

## 1. สัญญาณที่ไม่จ่าย Maxwell monopole แต่ยังจ่ายพลังงานให้แรงโน้มถ่วง

ใช้ [Freivogel–Fumagalli–Tomašević §4.3, Eqs. (134)–(143)](https://arxiv.org/html/2606.12528v2#S4.SS3): ใน 2D Schwinger model ที่ลดจาก charged lowest Landau level (LLL), สนามไฟฟ้าจับกับโหมดรวม $\sum_i\varphi_i/\sqrt{N}$ เท่านั้น. สมมติ Dirac species สองชนิดที่มวลเป็นศูนย์ ประจุเท่ากัน และ coupling เหมือนกัน ให้ $N=2|q|$ zero-mode channels ตาม [Maldacena–Milekhin–Popov §7](https://arxiv.org/html/1807.04726v3#S7); ไม่ได้ยืนยันว่ามี doublet ที่ตรงเงื่อนไขนี้ในโลกจริง. เลือกโหมดที่ normalize แล้ว
$$
\chi=\frac{1}{\sqrt{2|q|}}\sum_m(\varphi_{1m}-\varphi_{2m}).
$$
บน projected round collar ที่ factor เป็น species $\otimes$ orbit และการเตรียม diagonal กับวงโคจร, mean electric currents หักกันแม้แยกมุม และ mean flux เป็นทรงกลมจาก $\sum_m|\eta_m(\Omega)|^2=|q|/(4\pi)$. ตัวสร้าง $T_{\rm flavor}\otimes I_q$ คอมมิวต์ทั้ง matrix part และ central term กับ projected electromagnetic currents $I_2\otimes M_{\ell m}$ เพราะ $\operatorname{Tr}T_{\rm flavor}=0$. การปล่อยวงโคจรเดียวไม่ให้ข้อรับรองนี้; แรงเค้นกระจุกมุมได้. Exact species exchange ส่งสองบิตเข้าหากันและทำให้การกระจายของ flavor-even observable เท่ากัน *ระหว่างสองบิต* ไม่ได้บอกว่า metric หรือ stress ไม่เปลี่ยนจากก่อนส่ง. ไม่มีการสรุปว่าการคัปเปิลทุกมุมใน exterior 4D หักกันจริง.

ใช้พิกัดเวลาไม่มีมิติ $\tau=t/\ell$, chiral label $u=\tau-\sigma$. กำหนด $f(u)=\sin^2(\pi u/T)$ บน $0\le u\le T$ ต่อด้วยศูนย์; $T$ ในสมการคือ duration ในหน่วย $\ell$. ใช้ oscillator sector ไม่มีการเปลี่ยน net charge. สองบิตเป็น local Weyl displacements $\pm a f(u)$ ภายใต้ chirality-selective source:
$$
J=\partial_u\chi,\qquad [J(u),J(v)]=\frac{i}{2}\delta'_P(u-v),\qquad
U_b=\exp[-2ib a J(f)],\quad b=\pm1,\qquad
\langle J(u)\rangle_b=b a f'(u).
$$
ใช้แนวทาง Weyl local algebra จาก [Adamo–Giorgetti–Tanimoto §6.2](https://doi.org/10.1007/s00220-023-04835-1); โปรไฟล์ต่อศูนย์นี้เป็น $C^1$, finite-energy และ approximate ด้วย smooth compact source ได้. Mean excess $T_{uu}=a^2 f'^2$ **เหมือนกันและเป็นบวก** ทั้งสองบิต, มีพลังงานรวม $\mathcal E=E\ell=a^2 C/T$, $C=\pi^2/2$ (ใช้ $\hbar=c=1$). โปรโตคอลต้องเปิดแหล่ง **ตามเวลาแบบ retarded**: image commutator ที่เวลา $D+kP$ ใช้ได้เฉพาะเมื่อ delay ไปข้างหน้า. การใช้ unitary ของทั้งพัลส์ย้อนหลังกับสนามบน cylinder จะสร้างสัญญาณลวงที่ $D-P$; source ที่เริ่มจาก common precursor ให้ผลต่างศูนย์ก่อนหน้าคลื่นที่ $D$. ไม่ใช้ hard Fourier filter ตัด high modes เพราะจะทำลาย compact causal support.

## 2. ตัวรับที่อ่านภายในหน้าต่าง ไม่ใช่ Helstrom ที่อ่านทุกโหมด

วัด observable เดียว $J(g)=\int gJ\,du$ ด้วย ideal Gaussian current meter. ฟังก์ชัน $g$ รองรับใน $[0,W]$ หลังหน้าคลื่น, $W=d_{\rm read} T$; ใช้ฐาน sine 8 ตัว $g_j=\sin(j\pi u/W)$ ต่อด้วยศูนย์. วัดบน cut ด้วย smearing ที่ปรับ $u$ ไปตามนาฬิกา proper time และชั่ง one-form $J(u)du$. ตัวรับอุดมคติอ่านค่าแล้วตัดที่ศูนย์ทุก trial. ถ้าใช้ meter จริงแบบ coupler เชิงเส้นกับ pointer, time-ordering ของ current นี้เพิ่มเฟส pointer ที่ไม่ขึ้นกับบิตเพราะ commutator เป็น c-number; instrument noise และงานของ coupler ไม่รวมในแบบจำลอง.

บนเส้นวงคาบ $P$ ให้ $\omega_n=2\pi n/P$ และ Fourier แบบ forward ไม่ใส่ $2\pi$. Gaussian covariance ของ vacuum และทั้งสองสถานะ displaced คือ
$$
V_{ij}(P)=\frac{1}{2P}\sum_{n\ge1}\omega_n \,\Re\!\left(\widehat g_i^*(\omega_n)\widehat g_j(\omega_n)\right),\quad
b_j=\frac{\pi d_{\rm read}}2[\operatorname{sinc}(j-2d_{\rm read})-\operatorname{sinc}(j+2d_{\rm read})].
$$
$\operatorname{sinc}$ ใช้นิยาม $\sin(\pi x)/(\pi x)$, และ $b_j=\int g_j f'du$. สำหรับ weight $\mathbf w$, $\mu_b=b a \mathbf b^\top\mathbf w$ และ $\sigma_m^2=\mathbf w^\top V\mathbf w$, ดังนั้น BER เท่ากับ $\Phi_{\rm Normal}(-|\mu_b|/\sigma_m)$. เมื่อ truncate ที่ $m$ Fourier modes, tail เป็น PSD และ trace ไม่เกิน $2P^2\sum_{j=1}^8 j^2/(9\pi W^2m^2)$ หาก $2\pi(m+1)W/P\ge2j_{\max}\pi$. จากนั้นใช้ covariance upper bound $\bar V$ ใน $\mathbf w=\bar V^{-1}\mathbf b$, ให้ sufficient $ET/\hbar$ โดย $T$ ในผลคูณคือ duration ที่แปลงกลับหน่วยเดียวกับ $E$; ในโค้ดคือ $(E\ell)T$ เมื่อ $\hbar=1$.

MMP จริงมี $P_j=\pi+(d/\ell)f_{\rm line}(\nu_j)$ ต่างกัน. ภายใต้สมมติฐานว่า oscillator sectors อิสระและ first-pass pulses มาถึง cut ตรงกัน, เพิ่มขอบ uniformly สำหรับทุก $P_j\ge P_{\min}$. ใช้ image covariance $C_P-C_\infty=-(4\pi)^{-1}\sum_{n\ne0}(\Delta+nP)^{-2}$, ดังนั้นบน $|\Delta|\le W$ ความต่างระหว่างคาบสองค่ามีขนาดไม่เกิน $\pi/[12(P_{\min}-W)^2]$. จาก $\|g\|_1^2\le W^2\|\mathbf w\|_2^2/2$ เพิ่ม term $\pi W^2 I/[24(P_{\min}-W)^2]$ ใน $\bar V$. ขอบนี้แก้เฉพาะ loop vacuum noise ไม่แก้การมาถึงต่างเวลา การสูญเสีย หรือ mode mixing.

| $T=.5,\ P_{\min}=\pi+.15$, equal prior, BER 1% | $(E\ell)T$ ที่เพียงพอ |
|---|---:|
| อ่าน 12.5% ของ envelope เดิม, reference period | 731.586 |
| อ่าน 25% | 61.530 |
| อ่านครึ่งแรก | 12.80470 |
| อ่าน 75% | 11.30469 |
| อ่านเต็ม | 7.60114 |
| อ่านครึ่งแรก + covariance envelope ของ period ต่างกัน | **12.84321** |

พัลส์เดียวกันในทุกแถว; ไม่ใช่ขอบสากลหากเปลี่ยนรูปร่าง source หรือ observable. ตัวเลือกครึ่งแรกใช้ $E\ell=25.68643$. โปรไฟล์เป็น compact แต่ไม่ band-limited; เทียบ spectral energy ที่สูงกว่า throat-center angular gap $\ell\omega_{\rm LL}\simeq\sqrt{|q|+1}$ ([Arciniaga–Peterson](https://doi.org/10.1103/PhysRevB.94.035105)) เป็น **diagnostic บน reference cylinder** ไม่ใช่โอกาสสูญเสียในเครื่องจริง. Schwinger gap โหมดรวม $g\sqrt{N}/(2\pi\ell)$ คนละช่องกับ angular gap และไม่ใช่ cutoff ของโหมด neutral นี้.

## 3. Retarded mean stress และนาฬิกาสองผิวตัด

ใช้ global $AdS_2$ throat $ds^2=r_e^2\sec^2\sigma(-d\tau^2+d\sigma^2)$ ใน leading JT, $\Phi=r^2-r_e^2$, วาง static cuts ที่ $\sigma=\pm s$, $s=1.2$. ให้ $C_0=r_e^3/(G\ell)$, $D=4GC_0/\pi$, $\Phi_0=D H(\sigma)$, $H=1+\sigma\tan\sigma$. ลิมิตระยะปากสั้นให้ $C_0=|E_{\rm bind}|\ell=N/16$ และ $\Phi_0$ ตรงกับ [MMP Eqs. (5.37)–(5.42)](https://arxiv.org/html/1807.04726v3#S5.SS3). ลำดับนำของ spherical null constraint คือ $\delta\Phi_{,uu}+\tan\sigma\,\delta\Phi_{,u}=-2G T_{uu}^{2D}$ (จาก $R_{uu}=-2r^{-1}\nabla_u\nabla_u r$, กับ $T_{uu}^{4D}=T_{uu}^{2D}/(4\pi r^2)$). ใช้ common precursor, ไม่มี homogeneous pulse เพิ่ม. ให้ $A(u),B(u),C(u)$ เป็น integral ของ **normalized positive flux** $\rho(u)=[1-\cos(4\pi u/T)]/T$ ใน $[0,T]$ กับ kernels $1-\cos(u-u')$, $\sin(u-u')$, $\cos(u-u')$ ตามลำดับ. ได้
$$
\delta\Phi=2G E\ell\,[\tan\sigma\,A(u)-B(u)] .
$$
ใช้ $A'=B$, $B'=C$, $C'=\rho-B$ ตรวจ null constraints สองทิศและ $\delta\Phi_{,uv}+\delta\Phi/(2\cos^2\sigma)=0$. สมการกำหนด area และ matched-cut trajectories ใน patch นี้ ไม่เปลี่ยน $AdS_2$ causal cones โดยอิสระ. Casimir/support excitations หลังจาก dose นี้ไม่ถูก evolve; ไม่ใช่ full semiclassical 4D.

เขียน $k=(\pi/2)E\ell/C_0$; fixed area ให้ $H(\sigma)+k[\tan\sigma A-B]=H(s)$. Proper cut clock คือ $ds_{\rm clock}/du=r_e\sec\sigma\sqrt{1+2\sigma'}$ เพราะ $\tau=u+\sigma(u)$. ในแถบ $\sigma=\pm s\pm\delta$ ให้ $m=H'(s-\delta)$, $b_c=\tan(s+\delta)$. เงื่อนไขเพียงพอ $k(2b_c+1)<m\delta$ และ $k[2(b_c+1)+2(1+b_c^2)]<m$ รับประกันรากสองฝั่งและยัง timelike. ที่ $\delta=.1$ ให้ $E\ell/C_0<0.05673153$. การเกินค่า **ไม่พิสูจน์ collapse**; เป็นขอบเพียงพอสำหรับผิวตัดชุดนี้เท่านั้น.

มีผล **ไม่เร่งการข้าม** ภายใน mean JT นี้: สำหรับ $0\le u\le\pi$ มี $B\ge0$. ให้ $x=\sigma_R>0,y=-\sigma_L>0,C_*=s\tan s+kB$. สมการรากให้ $F(x)=kA,F(y)=-kA$ สำหรับ $F(x)=C_*\cot x-x$, ซึ่งลดลงและ convex; inverse ยัง convex. จึง $x+y\ge2F^{-1}(0)\ge2s$. นี่เป็นเวลาข้ามของ ray ป้าย $u$ เดียวกันใน common global time, แยกจาก proper หน้าปัดสองเรือน. ที่หน้าแรก $u=0$ คอและ cut ยังเหมือนเดิม; ข้อสรุปไม่ต้อง linearize การแก้รากของ **ระบบ JT ที่ระบุ**, แต่ JT เองยังเป็น leading approximation. ไม่มีการรับก่อนเลือกบิต.

## 4. เกณฑ์เปลี่ยนเมื่อคำนวณระยะปากและต้นทุนรวบรวมผล

ไม่ยกสูตร $N/16$ ไปใช้ที่ $d/\ell=.15$ โดยไม่ทดสอบ. จาก [MMP Eq. (5.44) และ Appendix D](https://arxiv.org/html/1807.04726v3#S5.SS5) ที่ stationarity ณ $d$ ตายตัว ให้ $v_\nu=(1+(d/\ell)f_{\rm line}(\nu)/\pi)^{-1}$:
$$
C_0/N=(\langle v_\nu^2\rangle-1/4)/12,\qquad
|E_{\rm bind}|\ell/N=\langle v_\nu\rangle/6-1/24-C_0/N.
$$
ใช้ field-line quadrature ที่โครงการตรวจไว้. ได้ $C_0/N=0.03960071546$, $|E_{\rm bind}|\ell/N=0.05776945459$; 96/192 nodes ต่างต่ำกว่า $10^{-13}$. รูปกลมใช้ angle average ตามลำดับนำ ไม่แทน angular Casimir profile เต็ม.

| $q$ | $E\ell/C_0$ ถ้าใช้สูตรระยะสั้น | finite separation | ผลต่อเกณฑ์ผิวตัด |
|---|---:|---:|---|
| 4096 | .050169 | **.079179** | ค่าเฉลี่ยที่ดูผ่านกลายเป็นนอกขอบเพียงพอ |
| 8192 | .025084 | .039590 | ค่าเฉลี่ยผ่าน; fluctuation budget ยังกว้าง |
| 32768 | .006271 | .009897 | ค่าเฉลี่ยผ่าน |
| 65536 | .003136 | .004949 | margin ใน mean model |

Coherent pulse มี energy fluctuations. สำหรับ independent oscillator modes $\operatorname{Var}(\mathcal E)=2a^2/P\sum_n\omega_n^3|\widehat f(\omega_n)|^2$, เท่ากับ $4a^2\operatorname{Var}J(f')$ จึงใช้ image-kernel bound และ $\|f'\|_1=2$ ขยายไปยังคาบที่ยาวกว่าได้. ที่ $q=65536$ ขอบ Cantelli ของการวัด **พลังงาน oscillator รวม** เกิน budget ของ cut คือ **0.404%**; ไม่ใช่ collapse probability และไม่ใช่การวัด metric fluctuation. การรวม budget นี้กับ 1% BER เป็นอัตราผิดพลาดของระบบจริงยังไม่ได้ทำ.

ที่ $q=65536$ ray แรกข้ามจาก cut ถึง cut ใน $2.4\ell$; ray ที่ขอบหน้าต่างอ่านช้ากว่าฐาน $8.27\times10^{-5}\ell$. หากใช้ array รอบทรงกลมและ route ส่งคำสั่ง/รวบรวมผลบนผิวตัดตาม great circle ยาวไม่เกิน $\pi r_{\rm cut}$ ต่อข้าง ใน clock model นี้ record สุดท้ายอยู่ประมาณ **$4.927\ell$ หลังเลือกบิต**, ก่อน chiral recurrence ใน label ของกิ่งที่ใช้ แต่ยังอยู่ด้านอนาคต. เป็นตารางเวลาอุดมคติของ route ที่ระบุ ไม่ใช่เส้นทางภายนอกเร็วสุด หรือตัด energy/reaction ของอุปกรณ์ได้จริง. ที่ $q=65536$ reference spectral tail เหนือ center angular gap ต่ำกว่า $8.1\times10^{-6}$ ของพลังงาน; ไม่ใช่ transmission coefficient ของปาก.

**การตัดสินรอบต่อไป:** โมเดลนี้ผ่านได้เพียงเกณฑ์ส่งบิตไปข้างหน้าภายใต้เงื่อนไขที่ระบุ และยังไม่ชี้กลไกย้อนอดีต. ใช้ packet และ observable เดิมวัดว่าการจับคู่กับปากจริงทำให้ lost/late fraction มากแค่ไหน: คำนวณ retarded transfer สำหรับกลุ่ม LLL มีประจุที่ระบุ transverse support พร้อม stress ของ source, detector และ angular Maxwell reaction. เปรียบเทียบ aperture แบบเลือก $K$ orbitals กับแบบทั้งทรงกลม (ความเค้นเฉพาะมุมกับ latency รวมผล); ถ้าไม่มี budget เหลือหลังรวมอุปกรณ์ ให้ตก candidate นี้ ไม่ใช้ unit transmission ใน fixed geometry แทนการทดสอบ. ส่วนการเปลี่ยน causal order ต้องคำนวณทั้งขากลับและ global formation/support แยกจากการเพิ่มประสิทธิภาพ carrier.

ทำซ้ำจากโฟลเดอร์โปรเจกต์: `python chronos/chronos_next_drive/lll_window.py --output chronos/chronos_next_drive/lll_window_results.json` · [ข้อมูลดิบ](lll_window_results.json) · [ผลตรวจ](../../research-mission/lll-window-verification/VERIFICATION.txt) · [PDF/DOI](../../PAPER/lll-window/README.md).

