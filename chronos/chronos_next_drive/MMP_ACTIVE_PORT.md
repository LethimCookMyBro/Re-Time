# Local Maxwell–fermion drive: propagation, work, and a coherent-state exclusion

**ผลที่ตรวจได้:** ตัวขับ polarization แบบ local ส่งกระแส Schwinger singlet ข้ามช่วงคอ MMP ได้ในแบบจำลองลดรูปที่ตรึงเมตริก. Screening เปลี่ยนหางของสัญญาณ ไม่เลื่อนหน้าสัญญาณ. ที่ชี้ขาดต่อการลัดเวลา: การขับเชิงเส้นบนระบบกำลังสองสร้างเพียง coherent displacement; ความเค้นส่วนเพิ่มตามแนว null นอกแหล่งเป็นบวกหรือศูนย์ และบิต \(+1,-1\) ให้ความเค้นส่วนเพิ่ม **เท่ากัน**, แม้กระแสที่เครื่องรับกลับเครื่องหมาย. จึงไม่ใช่แหล่งพลังงานลบเพิ่มเพื่อพยุงคอที่เปิดอยู่. การเปลี่ยนเวลาเดินทางจากเมตริกที่ตอบสนอง และเส้นทางกลับภายนอก ยังไม่ได้คำนวณ.

## 1. From a conserved electric source to a causal two-field action

บน product throat ใช้พิกัดไร้มิติ \(t=t_\infty/\ell,\ x=\arctan\rho\), \(g_2=C\eta\), \(C=r_e^2\sec^2 x\). ในหน่วยธรรมชาติและ normalization ที่กำหนด \(E=F_{tx}\), \(H=4\pi R^2/(g_4^2 C)\), \(\alpha=\sqrt{N/\pi}\), โดย \(R\simeq r_e\). [MMP App. A](https://arxiv.org/html/1807.04726v3#A1) และ [Freivogel–Fumagalli–Tomašević Eqs. (134)–(143)](https://arxiv.org/html/2606.12528v2#S4.SS3.SSS1) ให้กุญแจว่าโหมดรวม \(\phi\) เท่านั้นที่คัปเปิล Maxwell; flavor-traceless อิสระยังมีหน้าสัญญาณ massless แต่ไม่ใช่กระแสไฟฟ้ารวม. การส่งผ่านของ fermion หนึ่งตัวไม่ใช่การวัด transmission ของกระแสรวม.

กำหนด polarization \(p=\alpha\beta(x)\chi\) โดย \(\chi\) เป็นสนามกลางที่มี kinetic และ mass ของตัวเอง ไม่ใช่กำหนดฟลักซ์ที่ปลายโดยอิสระ. ข้อตกลงเครื่องหมายคือ \(J_f^t=-\alpha\phi_x,\ J_f^x=\alpha\phi_t\); \(pE\) ให้ polarization current \((-p_x,p_t)\), อนุรักษ์โดยอัตลักษณ์. มีตัวอย่างของ coupling จาก action: ถ้าเพิ่ม pseudoscalar \(a\) กับ \(g_a\int a\mathcal F\wedge\mathcal F\), magnetic flux บน \(S^2\) ให้ \(8\pi g_aQ_m a E\) ใน reduction [Wilczek 1987](https://doi.org/10.1103/PhysRevLett.58.1799). ที่ \(R\) คงที่ \(\chi=\sqrt{4\pi}R a\) มี canonical kinetic; ถ้า \(R\) ขยับ เทอมจริงใช้ \(\partial\chi-\chi\partial\log R\). กรณี \(\beta\) คงที่ตรงกับ coupling นี้ใน product limit; กรณี \(\beta(x)\) จำกัดช่วงเป็น comparator ที่ต้องมีวัสดุรองรับ. ไม่มีการสมมติว่า axion ที่ต้องการมีอยู่จริง หรือว่าคอ MMP เดิมมี stress เท่าเดิมเมื่อใส่สนามนี้.

เริ่มจาก Maxwell density \(HE^2/2+(\alpha\phi+p)E\). สมการ Maxwell ทั้งสองให้ electric displacement \(HE+\alpha\phi+p\) คงที่; ยึดค่าศูนย์จาก precursor เดียวกัน (ไม่มี net electric flux เพิ่มจากอนันต์). ตัด \(E\) แล้วได้
\[
\begin{aligned}
V(x)&=\alpha^2/H=\mu^2\sec^2 x,\quad \mu=g_4\sqrt N/(2\pi),\quad \Pi=\phi+\beta\chi,\\
\mathcal L_{\rm red}&=\tfrac12(\phi_t^2-\phi_x^2+\chi_t^2-\chi_x^2)
-\tfrac12 V\Pi^2-\tfrac12 m_\chi^2\sec^2 x\,\chi^2+bF\chi,
\qquad b=\pm1 .
\end{aligned}
\]

ตัวขับ \(F=B(x)\sin^4[\pi(t-x+x_0)/T_d]\) รองรับเฉพาะ \(0<t-x+x_0<T_d=.4\) และ \(B(x)=[1-((x+.55)/.08)^2]_+^4\). การเลือกบิตเริ่มที่ \(x_0=-.65,t=0\); ทั้งพอร์ตอยู่ด้านขวาและเริ่มเปิดไม่เร็วกว่ารังสีจากจุดเลือก ไม่สั่งทั้งช่วงให้สลับสถานะทันที. คำตอบของสองบิตต่างกันด้วยเครื่องหมาย, จึงตรวจ current ที่ \(x_B=.50\) โดย \(J^x/\alpha=\phi_t\), ที่หน้าสัญญาณเร็วสุด \(t=x_B-x_0=1.15\). เป็น **สองตำแหน่งภายใน throat** ไม่ใช่เวลาวนกลับสถานีเดียวหรือเส้นทางภายนอก.

### Work and reaction

ให้ \(\psi=(\phi,\chi)\), \(U=V\Pi^2/2+m_\chi^2\sec^2 x\chi^2/2\), \(s=bF\), \(h_0=\tfrac12(\psi_t^2+\psi_x^2)+U\). สมการให้ \(\partial_t h_0+\partial_x(-\psi_t\cdot\psi_x)=s\chi_t\). ดังนั้น work ที่นับจริงในโมเดลคือ \(\int s\chi_t\,dxdt\), รวมพลังงาน kinetic ของ \(\chi\) และพลังงาน Maxwell หลัง Gauss ไม่ใช่ตัวสัญญาณเท่านั้น. สำหรับ momentum \(P=-\psi_t\cdot\psi_x\), \(\Pi_0=\tfrac12(\psi_t^2+\psi_x^2)-U\), ได้ \(\partial_tP+\partial_x(\Pi_0+s\chi)=\chi s_x-(\partial_x U)_{\psi}\). พจน์ของ \(\beta'\) คือ \(-V\beta'\chi(\phi+\beta\chi)\) ต่อสนาม; ตัวรองรับรับทิศตรงข้าม. พจน์จาก \(H'\) รวม geometry/dilaton และไม่ใช่แรงของวัสดุรองรับทั้งหมด. หากยกสู่ 4D, \(T_{ab}^{2D}=4\pi R^2T_{ab}^{4D}\) และ dilaton variation ให้แรงดันมุม (เช่น radial electric field ให้ \(T_{kk}=0\) แต่ \(P_\Omega=\rho_E\)); ห้ามละพจน์นี้เมื่อแก้ Einstein cross/angular equations. ยังไม่ได้ evolve แหล่งที่สร้าง \(F\) และวัสดุที่ตรึง \(\beta\) ใน 4D.

## 2. Exact local front, and what screening actually changes

สำหรับ scalar operator \(L=\partial_t^2-\partial_x^2+\mu^2\sec^2 x\), ให้ \(d=|x_B-x_A|\), \(Z=(\cos\Delta t-\sin x_A\sin x_B)/(\cos x_A\cos x_B)\). บน direct causal diamond ก่อนแตะเงื่อนไขขอบ,
\[
G_R=\tfrac12\Theta(\Delta t-d)\,\mathsf P_\nu(Z),\quad \nu(\nu+1)=\mu^2 .
\]
ตัวดำเนินการบนฟังก์ชัน \(Z\) ให้ \(\sec^2 x_B[(1-Z^2)\partial_Z^2-2Z\partial_Z+\mu^2]\). ใช้ Ferrers branch \(\mathsf P_\nu(1)=1\); ค่าบน null axes เป็นค่าคงที่จึงได้ delta normalization \(1/2\) จาก \(4\partial_u\partial_v\), ตรงกับ massless wave kernel. เครื่องหมายต่างจาก [Engelhardt–Penington–Shahbazi-Moghaddam App. A](https://scoap3-prod-backend.s3.cern.ch/media/files/82593/10.1007/JHEP01%282024%29033_a.pdf#page=30) เพราะที่นั่นใช้ \(\Box-m^2\). ในช่วง \((x_L,x_R)\) ที่ potential ตรงกับ product ใช้ได้ก่อน \(\min(x_A+x_B-2x_L,2x_R-x_A-x_B)\); ไม่ใช่ boundary-to-boundary propagator ของ whole wormhole. ผลนี้ตรวจแยกด้วย finite-difference wave solution และ characteristic rectangle.

เมื่อ \(\Delta t=d+s\), expansion ของ \(G_R\) คือ \(\Theta(s)[1/2-Is/4+O(s^2)]\), \(I=\int_{x_A}^{x_B}Vdx\) สำหรับจุดเรียงซ้ายไปขวา. หากใส่ Hamiltonian \(+\int h J^t\) เป็น probe, linear density kernel \(-\alpha^2\partial_B\partial_A G_R\) มีส่วน singular
\[
\frac{\alpha^2}{2}\delta'(s)-\frac{\alpha^2I}{4}\delta(s).
\]
traceless reference (แทน \(\alpha\) ด้วย normalization ของกระแสอ้างอิง) มี \(I=0\); same-shape input/readout รอบหน้าสัญญาณทำให้ \(\int h h'=0\) จึงแยก coefficient จาก screening ได้ *ถ้าควบคุม regular tail และ band ของช่องได้*. ผลรวมของหางและ coefficient ไม่ใช่ gain ของเครื่องรับจริง. Scalar unit forcing วัด \(J^x\) มี \(\delta(s)\) จุดเดียวแทน \(\delta'(s)\); ต้องไม่สลับนิยามตัวขับ. การขยายเฉพาะ front ยังใช้กับ \(V(x)\) เรียบผ่าน integral \(I\), แต่คำตอบ Legendre เต็มใช้ได้กับ product เท่านั้น.

สำหรับตัวขับ polarization, principal part เป็น identity ในสอง-field system. Off-diagonal \(G_{\phi\chi}\) จึงไม่มี step นำที่หน้าสัญญาณ และเริ่มที่ \(-s\int V\beta dx/4\). ด้วย \(F\sim B(x)(\pi/T_d)^4\eta^4\) ณ local launch \(\eta=t'-x+x_0\), ได้
\[
\phi_B\sim -b\,\frac{(\pi/T_d)^4}{120}(t-1.15)^6
\int B(x)\int_x^{x_B} V(z)\beta(z)\,dz\,dx .
\]
จึงมี actual front เดิมแต่ current เปิดเป็นกำลังห้า; threshold หรือ peak อาจช้ากว่ามาก. ที่ \(\mu=.9\) coefficient ของ \(\phi_B\) เท่ากับ \(-.05146352\); ที่ offset .05 ค่าหารด้วย offset ยกกำลังหกจากกริด 960 เป็น \(-.05333950\) (จุด finite offset ที่ใช้ตรวจ ไม่ใช่การวัดลิมิต). Special-case uniform \(\beta\) ทำให้ matrix mass เป็นค่าคงที่คูณ \(\sec^2 x\); การ diagonalize และคอนโวลฟ์ exact kernel สองช่องตรวจทั้ง mixing และ normalization แยกจาก time solver.

## 3. Causal numerical validation and mean stress

ใช้ local implicit mass กับ centered wave stencil \(\Delta t=\Delta x=h\); ทุกขั้นติดต่อเฉพาะเพื่อนบ้านในกรวย CFL-1. สมการ update \((I+h^2 M_j/2)(Y_j^{n+1}+Y_j^{n-1})=Y_{j+1}^n+Y_{j-1}^n+h^2s_j^n e_\chi\) ให้ discrete Hamiltonian-work identity เมื่อคูณ \((Y^{n+1}-Y^{n-1})/(2h)\). Dirichlet ที่ \(x=\pm1.2\) ไม่มีงานขอบ; ใช้ receiver/tube window ก่อนคลื่นสะท้อนถึงจุดตรวจ. พัลส์ compact ใช้ Fourier-tail estimate ไม่ hard-filter; bound ของ **สัดส่วน squared force spectrum** เหนือ center LLL gap \(\sqrt{q+1}\) คือ \(2.93\times10^{-5}\) ที่ \(q=4096\) และ \(1.12\times10^{-10}\) ที่ \(q=65536\). ไม่เท่ากับ transmission/loss เมื่อรวม angular matching. การทดสอบสองโหมด exact เป็น finite-bandwidth-in-practice controls ไม่ใช้ความถี่อนันต์เป็นหลักฐานทางกายภาพ.

| ผลที่ \(\mu=.9\) | ค่าที่ตรวจ |
|--|--:|
| \(\max\lvert\phi_B\rvert\) ก่อน \(t=1.15\) | 0 ทุกกริด |
| \(\max\lvert J_B^x/\alpha\rvert\), 960 cells | \(1.108950895\times10^{-4}\) |
| งานรวม, residual สัมพัทธ์ | \(2.040062772\times10^{-4}\), \(8.57\times10^{-14}\) |
| ค่าสูงสุดของขนาดแรงที่ตัวรองรับ \(\beta\) ต้องรับ | \(1.11195\times10^{-6}\) |
| Scalar exact-convolution error (240→480→960) | \(8.70058\times10^{-7}\to2.20684\times10^{-7}\to5.53668\times10^{-8}\) |
| Uniform coupling, exact matrix-decoupling max error ที่ 960 | \(1.2649972\times10^{-8}\) |
| \(\int d\lambda\,\Delta T^{2D}_{kk}\) ด้านนอกแหล่งบนรังสีสวนพัลส์ (ใช้ \(r_e=1\) ตั้ง affine scale) | \(+6.9409022\times10^{-5}\); เฉพาะ singlet \(+8.90590\times10^{-9}\) |

การเปลี่ยน \(\mu\) ใน active port เปลี่ยนทั้ง screening และ strength ของ conversion \(V\beta\); จึงไม่ใช้ peak ต่างกันเป็นหลักฐานผลของ screening เพียงอย่างเดียว กรณี scalar forcing อิสระที่ตรึง profile และ varying \(V\) ใช้ทดสอบเหตุนี้แยกต่างหาก.

ใน centered quantum reference ที่ **เปิด coupling เดิมไว้แล้ว** และไม่มีแหล่ง \(F\), c-number drive ของระบบ quadratic เปลี่ยนค่าเฉลี่ยแต่ไม่เปลี่ยน covariance. สำหรับ minimal completion นอกแหล่ง
\[
\Delta\langle T^{2D}_{kk}\rangle = (k\cdot\partial\phi_{\rm cl})^2+(k\cdot\partial\chi_{\rm cl})^2\ge0.
\]
ค่าของสองบิตเท่ากันตลอด เพราะ field difference คือ sign reversal (ตรวจได้ถึง arithmetic ของตัวแก้), และเวลา/แรงของ coherent stress ไม่เป็นตัวอ่าน sign แม้ current เป็นตัวอ่านได้. ไม่ใช่คำกล่าวว่า Casimir เดิมเป็นบวก, วัสดุพิเศษทุกแบบละเมิด NEC ไม่ได้, หรือการติดตั้ง coupler ไม่เปลี่ยน vacuum. ผลนี้ตัด **การเพิ่มแรงพยุงติดลบด้วยการขับเชิงเส้นอย่างเดียว** ใน class นี้. แม้ใช้ Raychaudhuri \(a''=-(4\pi G T_{kk}+\sigma^2/2)a\), เครื่องหมายของ excess บนช่วงหนึ่งคุม focusing ไม่ได้ให้เครื่องหมายของเวลาเดินทางจากสองปลายโดยลำพัง. การเปรียบเทียบต้อง match affine scale และค่า area/expansion ที่ cut เริ่มต้น. ตัวอย่างนี้ไม่ได้สร้าง support stress แบบ conserved รวมในสี่มิติ.

## 4. Falsifiable gate for real geometry; where an active search can continue

ให้ \(g_0=-N^2dt^2+\gamma\) เป็น baseline สถิต และ perturbation จริง \(h\) หลังแก้ constrained equations รวมแหล่งทั้งหมด. หากตรวจได้ตลอดสองเส้นทางว่า \(|h(v,v)|\le\epsilon[N^2dt(v)^2+\gamma(v_{sp},v_{sp})]\) สำหรับทุก tangent, \(\epsilon<1\), จะได้ \(dt>0\) บน future causal curve และ \(\Delta t\ge \chi L_{\rm opt}\), \(\chi=\sqrt{(1-\epsilon)/(1+\epsilon)}\). เส้นทางภายนอกที่มี optical length \(L_{\rm ext}\) ให้ trial causal time \(\le L_{\rm ext}/\chi\). ดังนั้นเมื่อใช้ endpoints ที่ตรงกัน จะตัดทางลัดได้ถ้า \(\epsilon<(L_{\rm wh}-L_{\rm ext})/(L_{\rm wh}+L_{\rm ext})\); ต้องใช้ bound ของเส้นทางที่อาจเร็วสุด ไม่เลือกเฉพาะ central ray ที่สะดวก. **ค่า work หรือ null integral ที่คำนวณข้างบนไม่ใช่ค่า \(\epsilon\)**. ถ้าเลยขอบนี้ก็ยังไม่แปลว่ามีทางลัดหรือ CTC; ต้องหา metric solution และวัดสองเส้นทางในคำตอบเดียวกัน. ที่ปลายทางจริงต้องเทียบ proper clock พร้อม motion ของ worldline; first-order line integral \(-\int h_{kk}d\lambda/(2 k\cdot u_{\rm rec})\) ยังมี endpoint terms ถ้า source/receiver ขยับ.

ตัวเลือกที่ต่างจริงจาก coherent drive คือ local **covariance-changing pump**, เช่นสนาม \(X\) ที่มี action และปรับมวล \(\delta m^2(X)\chi^2/2\) โดยรวมพลังงาน/แรงของปั๊มและยึด total potential ให้เสถียร ความเค้น squeezed packet มี interference term ที่อาจติดลบในหน้าต่างจำกัด. สำหรับ sampling บวก \(w\) ของโหมดเดียวให้ \(A=\int w|f|^2, B=\int wf^2\), \(f=k\cdot\partial u\); เมื่อ \(|m|\le\sqrt{n(n+1)}\), \(I=2nA+2\Re(mB)\) ต่ำสุด \(\sqrt{A^2-|B|^2}-A\) ก่อนจำกัดพลังงาน (optimize \(n\), โดย \(n\hbar\omega\ge0\)). นี่เป็น diagnostic ของ covariance ไม่ใช่ local state ที่สร้างสำเร็จในคอ; ต้องคำนวณ Bogoliubov map ของ pump จริง, พลังงานชดเชย, noise และเกณฑ์ QEI ซึ่งตรงกับสนาม/smearing [Fliss–Freivogel–Kontou](https://arxiv.org/abs/2111.05772). [Wilson et al.](https://doi.org/10.1038/nature10561) วัด pair production/squeezing ในวงจรได้แล้ว **ไม่ได้วัดแรงโน้มถ่วงหรือการเดินทางข้ามเวลา**. สำหรับ comparator แหล่งจริงต่าง topology ใช้ [FGM](https://arxiv.org/abs/1908.03273) เป็น benchmark การผ่านคอที่เปิดชั่วคราว ไม่ยกมาเป็นผล shortcut ของ MMP.

Council: ตรวจอิสระ 3 ทาง (exact Green/characteristics, Ward/covariant Maxwell, และ geometry/optical margin); อีกสองมุมสังเคราะห์ใน main chat และไม่ได้เป็นอิสระเพิ่ม. ฝ่าย geometry คัดค้านการใช้เครื่องหมายของ \(T_{kk}\) สรุปเวลามาถึง; ฝ่าย Ward คัดค้านการถือว่าตัวรองรับไม่จ่าย stress; ฝ่าย kernel แยก impulse source จาก current-to-current. ขั้นเดียวที่ควรทำก่อนเพิ่มรายละเอียดคือหา **ปั๊มที่เปลี่ยน covariance โดยนับงานและ stress ได้** แล้ววัดว่าผ่านขอบจำเป็นต่อ geometry หรือไม่. เกณฑ์ย้อนหลังยังเป็นผลต่างของบันทึกสถานีเดิมที่ปิดผนึกก่อนการเลือกบิตอิสระ โดยไม่ใช้การคัดผลย้อนหลัง.

[ซอร์ส](mmp_active_port.py) · [ผล 480 cells](../../research-mission/mmp-active-port-verification/port-final.json) · [960 cells](../../research-mission/mmp-active-port-verification/port-refined.json) · [หลักฐานและคำสั่ง](../../research-mission/mmp-active-port-verification/VERIFICATION.txt) · [เปเปอร์](../../PAPER/mmp-active-port/MANIFEST.json).
