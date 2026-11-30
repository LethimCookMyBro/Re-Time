# Local mass pump: negative sampled expectation, but no controlled classical actuator

**ผลที่คัดแยกได้:** ตัวขับที่เปลี่ยน covariance ให้ความเค้นส่วนเพิ่มเฉลี่ยติดลบในหน้าต่างจำกัดได้ แม้บวกความเค้นบวกของสนามปั๊มที่วิวัฒน์ย้อนกลับกับสนามเป้าหมายในแบบจำลองเดียวกัน. แต่ปั๊มที่ได้มี occupation สูงสุดเพียง **0.001406** ในกรณีหลัก; ถ้าเตรียมเป็น coherent state ความผันผวนสุญญากาศยังกินค่า displacement ทุก linear quadrature. ผลลบของค่าเฉลี่ยในตัวแก้แบบ classical pump จึง **ยังไม่ใช่แหล่งความเค้นที่ควบคุมได้สำหรับสมการเรขาคณิต**. ไม่ได้คำนวณเวลามาถึงในเมตริกที่ตอบสนองหรือสัญญาณย้อนหลัง.

## 1. One local interaction, not a prescribed squeezed state

ต่อจาก [Maxwell port](MMP_ACTIVE_PORT.md) ซึ่งปิดทาง coherent *linear* drive สำหรับเพิ่ม negative null support. ใช้กรอบเวลาเชิงแสงไร้มิติ \(t=t_\infty/\ell\), \(x=\arctan\rho\), static conformal patch \(C\propto\sec^2x\) ตาม [MMP §§5.1, 5.5](https://arxiv.org/html/1807.04726v3). ใน **สเกลาร์หนึ่งช่องทดลอง** ให้ \(a\) quantized Gaussian, \(X\) dynamical classical pump มี \(m_X=6,\lambda_X=.5\), และ
\[
K(X)=-\partial_x^2+\sec^2x\,[\mu+g\beta(x)X]^2,\qquad \mu=.9,\quad g=4.
\]
นี่เป็น effective mass source ของสเกลาร์เพิ่ม ไม่ใช่การดัดแปลงสมการมวลของเฟอร์มิออน MMP โดยตรง. ถ้าใช้เป็น Schwinger proxy จาก gauge kinetic term จริง การเปลี่ยน inverse Maxwell coefficient จะเปลี่ยนพลังงานสนามแม่เหล็กพื้นหลังและ angular/dilaton stress ด้วย; ไม่ได้รวมตรงนี้. ไม่มีการคูณผลช่องเดียวด้วยจำนวน Landau modes. โปรไฟล์ \(\beta(x)=B(x)=[1-((x+.55)/.08)^2]_+^4\) อยู่กับที่และต้องมีตัวรองรับ.

ให้ \(X=0\) และ vacuum ของ \(K_0\) เป็นอดีตร่วม. แหล่งจ่ายภายนอก \(F=A B(x)\sin^4(\pi\eta/.9)\cos(5.5\eta)\) เปิดเมื่อ \(0<\eta=t-x+x_0<.9,\ x_0=-.65\). สาขา \(+A,-A\) เริ่มจากอดีตเดียวกัน; หน้าสัญญาณสั่งพอร์ตเดินทางจากจุดเลือก \((0,x_0)\) ไม่ใช่สั่งทุกจุดพร้อมกัน. เทอมมวลกำลังสองทำลาย exact sign symmetry ที่อันดับสูงกว่า; ไม่ถือว่าสองสาขามี work เท่ากันแน่นอน. ใช้ Dirichlet box \(x=\pm1.3\) เพื่อกำหนด reference; ผลใช้ที่จุดรับก่อนคลื่นสะท้อนจากผนังกลับถึง (อย่างเร็วสุด 2.31 ใน receiver tube); wall **ยังมีผลต่อ vacuum correlator** ตั้งแต่ก่อนเปิดปั๊ม ไม่ใช่ขอบเขตจริงของวง MMP.

### Same subtraction in the force and in the work integral

บน spatial lattice \(Q_j=\sqrt h\,a_j\), ให้ \(C_0=K_0^{-1/2}/2\), \(P_0=K_0^{1/2}/2\). Gaussian energy มี subtraction แบบเดียวตลอด
\[
E_a=\tfrac12\operatorname{Tr}[C_{PP}-P_0+K(X)(C_{QQ}-C_0)],\quad
E_X=h\sum_j\left[\tfrac12\dot X_j^2+\tfrac12 X_j(K_X X)_j+\tfrac{\lambda_X}{4}X_j^4\right].
\]
แรงจากสนามกลับไปยัง \(X\) คือ \(-\tfrac{1}{2h}(\partial_X K_{jj})(C_{QQ}-C_0)_{jj}\); จึงได้ \(d(E_X+E_a)/dt=h\sum_jF_j\dot X_j\) ก่อนเพิ่มงานขอบอื่น. การหักเพียง zero-point ที่เริ่มต้นจะทิ้ง vacuum tadpole ที่ \(X=0\); ต้องหัก \(K(X)C_0\) สอดคล้องในแรงและพลังงาน. โค้ดคิด free target energy จาก \(\sum_i\omega_i\sum_j|\mathcal B_{ij}|^2\) แล้วบวก interaction subtraction; free target energy ณ เวลาสุดท้าย **ไม่ได้แปลว่า** พลังงาน out ที่คงตัวแล้ว เพราะ \(X\) อาจยังอยู่. วิธี classical background + quantum covariance และสอดคล้อง counterterm เป็นที่รู้จักใน [Baacke–Heitmann–Pätzold](https://doi.org/10.1103/PhysRevD.55.2320); เราใช้ขีดจำกัด spatially local และ finite reference ของโจทย์นี้.

ตรึง \(\beta\) ไม่มีงานใน time-translation budget แต่ให้แรงกับตัวรองรับ: reaction integrated จาก \(\partial_x\beta\) คือ \(h\sum_j\sec^2x_j\,g\beta'_j X_j(\mu+g\beta_j X_j)\langle:a_j^2:\rangle\), ตรวจขนาดสูงสุดไว้. โปรไฟล์อ้างอิง \(C_0\) และตัวรองรับที่ตรึงยังมี momentum terms; ไม่อ้างว่ามี \(T^{4D}_{ab}\) อนุรักษ์ครบ. [Fulling–Settlemyre–Milton](https://doi.org/10.3390/sym10030054) แยก covariant counterterms และ finite terms ของ field-potential system ซึ่งต้องจับคู่กับ action ที่ทำจริง. ผลนี้เป็น subtraction ของ vacuum ในกล่อง **ไม่ใช่ absolute renormalized stress** ที่ใส่เข้า Einstein tensor ได้โดยตรง. Positive local squared mass ทำให้ \(K(X)>0\) แต่ไม่รับประกันความเสถียรของ normal-ordered Hamiltonian ทั่วทุก X; มี quartic บวก และตรวจ Hessian ของ static vacuum + pump ที่จุดเริ่มอย่างอิสระ. ตามทิศ perturbation \(Y\) เทอมแก้ Hessian คือ \(-\tfrac14\sum_{ij}|A_{ij}|^2/[\omega_i\omega_j(\omega_i+\omega_j)]\), \(A=\partial_Y K\); ค่า eigen ต่ำสุดของผลรวมที่ 239 sites เป็น 42.51745 หลังหารด้วย \(h\). ไม่ใช่ full 4D stability proof.

## 2. Retarded Gaussian evolution and measurable stress gate

เริ่ม mode functions จาก stationary vacuum โดยแก้ static drift แบบ exact harmonic rotation. ใช้ symmetric split drift–kick–drift; interaction kick freeze ตำแหน่ง \(X,Q\) เพื่อ update scalar momenta กับ quantum backreaction ด้วย source เดียวกัน. ตรวจ canonical identities \(\mathcal A\mathcal A^\dagger-\mathcal B\mathcal B^\dagger=I\), \(\mathcal A\mathcal B^T-\mathcal B\mathcal A^T=0\). Work residual ลดลงเมื่อหาร dt ครึ่ง ไม่ได้สร้างศูนย์โดย subtract จาก output. เมื่อ \(F\) compact และ operator local แบบ hyperbolic, continuum response เป็นศูนย์นอก causal future ของจุดเลือก. ที่ \(x_B=.45\) กึ่งความกว้าง .13, earliest tube support infimum = .97. Spectral drift บน lattice ไม่ compact แบบ continuum; pre-cone test เว้น .08 ก่อนขอบและใช้เป็น numerical-error diagnostic เท่านั้น.

ตรวจ Born pair ใน interaction picture โดยใช้ **trajectory \(X\) ที่ตัวแก้วิวัฒน์แล้ว**: \(\mathcal B^{(1)}_{ij}=-i\int dt\,e^{i(\omega_i+\omega_j)t}(U^T\delta K U)_{ij}/(2\sqrt{\omega_i\omega_j})\). สำหรับการรันอ่อนลงครึ่งหนึ่ง residual ระหว่าง Born8 กับ exact ลดประมาณสี่เท่า; test quench ค่าคงที่ตรวจ phase แยก. การเทียบ Born อย่างเดียวไม่ได้ตรวจสมการ feedback ของ X; oracle อีกตัว integrate สมการ linearized \(\delta X,\delta Q\) ด้วย RK4 และ Gaussian tadpole response แล้วเทียบอนุพันธ์ของการจำลอง ±.02. ในกริด 63/103 sites ความต่างสูงสุดของ normalized tube derivative ต่ำกว่า \(5\times10^{-7}\). เป็นการตรวจอันดับหนึ่ง ไม่ยืนยัน finite amplitude ทุกกรณี.

ตัวอ่านเฉลี่ยบน tube ด้วยน้ำหนักบวก compact \(w_x w_t\), spatial quartic halfwidth .13, temporal quartic halfwidth .135, normalize ทั้งสอง. ใช้ \(D=\partial_t-\partial_x\) และ \(\cos^2x\) ตาม affine weighting ใน product chart (ตั้ง overall radius = 1); ไม่ได้วัด stress ที่จุดเดียว. กำหนด observable \(O_a=\int w\cos^2x\,:(Da)^2:\), และ \(O_X\) แบบเดียวกับ X คลาสสิก. สำหรับ field-only Gaussian variance, นิยาม mode row \(d_z\) ของ \(Da\) แล้ว
\[
\operatorname{Var} O_a= 2\left\|\sum_z w_z\cos^2 x_z\ d_z d_z^T\right\|_F^2.
\]
ใน Wick รูปตำแหน่งคือ \(2\Re W(z,z')^2\), ไม่ใช่ \(2|W|^2\) และไม่ใช่ยกกำลังสองของผลต่างจาก vacuum. รายงาน RMS absolute ของสาขาที่ขับ; **ไม่รวม quantum pump หรือ connected correlation ระหว่างปั๊มกับสนาม**, และไม่เท่ากับ noise ของนาฬิกาในเมตริกจริง.

ตรวจขอบตัวดำเนินการใน lattice เดียวกันแบบไม่ยึด state: เขียน \(O_a=\hat R^T A\hat R-c_0\), \(A\succeq0\), \(R\) เป็น canonical initial quadratures. Infimum เป็น \(\tfrac12\operatorname{Tr}|i\sqrt A J\sqrt A|-c_0\) (Williamson form; singular case ใช้ลิมิต \(A+\epsilon I\)). มันเป็นขอบของ **operator ที่จับ trajectory X นี้คงที่**; เปลี่ยน state แล้ว X ของ coupled problem อาจเปลี่ยน จึงไม่ใช่ขอบของทั้งระบบ และไม่ใช่ continuum QEI. ไม่ยก [Kontou–Olum](https://arxiv.org/abs/1404.6541) (timelike Minkowski variable mass) หรือ [Fliss–Freivogel–Kontou](https://arxiv.org/abs/2111.05772) (free-field worldvolume bound) มาใช้แทน.

## 3. Results and the physical actuator screen

ล็อกหน้าต่างที่ \(t=1.52\) หลังรอบ pilot, และใช้ **จุดเดิม** สำหรับ amplitude scan และ grid refinement. กรณีเปรียบเทียบตั้ง \(A=-8\); amplitude scan ใช้ 15 ค่าใน \([-16,16]\) ไม่ได้ optimize ทุก waveform. หน่วยของทุกค่าคือ dimensionless product calibration.

| 239 sites / 621 steps | ค่า |
|---|---:|
| \(O_a\) เทียบ vacuum ในกล่อง | −0.007692491388 |
| \(O_X\) | +0.004041669581 |
| ผลรวมสองสนาม ในหน้าต่างเดียวกัน | **−0.003650821807** |
| ผลรวมสูงสุดในหน้าต่างภายหลังที่ไม่ทับกัน (เฉพาะเวลาที่ทดสอบ) | +0.04423580165 |
| RMS ของสนามเป้าหมายในหน้าต่างลบ | 30.93542020 |
| ค่าต่ำสุดของ target operator บน finite lattice ที่ตรึง X | −6.79209513 |
| งานรวม; residual สูงสุดของสมดุลพลังงาน | 0.01204142399; \(5.36\times10^{-9}\) |
| reaction ต่อ profile สูงสุด; canonical residual | \(1.62\times10^{-5}\); \(1.49\times10^{-13}\) |
| peak free-mode coherent occupation ของปั๊ม | **0.001405640312** |

79→119→159→239 sites ให้ผลรวม −.00415664→−.00383535→−.00372681→−.00365082; สัญญาณลบยังอยู่เมื่อ refine (ไม่ใช่ numerical interval certificate). ที่ 159 sites การลด time step ครึ่งให้ −.00372840. Late positive lobe ไม่ใช่การอินทิเกรตครบ null ray หรือ proof of compensation; ไม่มีการสรุป complete ANEC จากช่วงจำกัด [Ford–Roman](https://arxiv.org/abs/gr-qc/9901074). พลังงาน quanta อ้างอิงตอนท้ายบวก \(2.81270\times10^{-5}\), ขณะที่ coupling energy สุดท้ายยังไม่เป็นศูนย์.

**ตัวคัดปั๊ม:** ถ้าจะใช้ classical trajectory นี้แทน free-mode coherent pump ที่มี amplitudes \(\alpha_i\), \(N_X=\sum|\alpha_i|^2\) ดังนั้นสำหรับ linear quadrature ใด ๆ \(L=c\cdot a+\bar c\cdot a^\dagger\), \(|\langle L\rangle|/\sigma_{\rm vac}(L)\le 2\sqrt{N_X}\) จาก Cauchy–Schwarz. ขอบสูงสุดตาม trajectory หลักคือ **0.07498** และทั้ง amplitude scan มี \(N_X\le0.005646\) หรือ ratio ไม่ถึง 0.151. จึงไม่มี coherent-state classical-control limit ที่พิสูจน์ได้สำหรับรันเหล่านี้. การใช้ c-number drive ที่จ่ายจากอุปกรณ์ภายนอกอาจเป็นโมเดลอื่น แต่ต้องนับ stress/phase reference ของเครื่องจริง; และปั๊มควอนตัมที่มี covariance ถูกบีบเฉพาะ quadrature เป็นผู้สมัครแยกต่างหาก. ไม่ extrapolate แอมพลิจูดจน mass change ออกนอกระบอบ.

เฉพาะสนามเป้าหมาย \(|\langle O_a+O_X\rangle|/\sigma_a\simeq1.18\times10^{-4}\), และยังไม่ได้ propagate noise ผ่าน metric. ไม่ใช้ค่าเฉลี่ยลบเป็น deterministic geometric source หรือเรียกจำนวน independent trials จาก Gaussian CLT ว่า detector ที่สร้างได้. ขาเร็วสุดของ MMP static ยังต้องแพ้ทางภายนอก [MMP §5.5](https://arxiv.org/html/1807.04726v3#S5.SS5) และยังไม่มีผลจำลอง optically matched สำหรับปั๊มนี้. การผ่านเกณฑ์เดิมต้องปิด Ward/source และวัดเส้นผ่านคอกับเส้นภายนอกในเมตริกเดียวกัน แล้วบันทึกบน proper clock สถานีเดิมก่อน choice โดยไม่คัดผลย้อนหลัง.

## 4. Literature cross-check and next experiment

| งานต้นฉบับ | ตรวจเทียบและช่องที่เหลือ |
|---|---|
| [Baacke–Heitmann–Pätzold (1997)](https://doi.org/10.1103/PhysRevD.55.2320), [Fulling–Settlemyre–Milton (2018)](https://doi.org/10.3390/sym10030054) | วิธี quantum fluctuations + dynamical potential/renormalization มีอยู่แล้ว. ที่นี่ใช้ local causal source และใส่ pump-null load ร่วมกับ target fluctuation ใน gate เดียว ไม่อ้างการสร้างทฤษฎี renormalization ใหม่. |
| [Fosco–Guntsche (2026)](https://doi.org/10.1103/vn2g-ryw1), [Lopez-Raven–Mann–Louko](https://arxiv.org/html/2506.07172v2) | ตัวเทียบ pair creation จาก mass background และ finite negative pulse หลัง quench; ไม่ได้ปิดปั๊มเฉพาะที่/เรขาคณิต/นาฬิกาใน MMP. [Wilson et al.](https://doi.org/10.1038/nature10561) วัดการสร้างคู่และ squeezing ในวงจรจริง แต่ไม่ได้วัด gravitational null stress. |
| [MMP](https://arxiv.org/html/1807.04726v3), [FGM](https://arxiv.org/html/1908.03273) | แหล่งพยุงควอนตัมสี่มิติจริงในทฤษฎีต่างชนิดจากสเกลาร์ทดลอง. FGM ข้ามคอในช่วงเปิดจำกัดและเวลาเข้าใกล้ขาทางนอก ไม่ได้ส่งบิตกลับก่อนส่ง. การค้นนี้เจาะจง ไม่ได้พิสูจน์ว่าไม่มีงานใดทำ pump แบบนี้. |

Council: ผู้ตรวจ 3 ทางอิสระ (Hamiltonian/Ward, prior art, covariance/RK4); อีกสองมุมสังเคราะห์ใน main chat. จุดคัดค้านสำคัญคือ **work closure ไม่ใช่ Ward closure สี่มิติ** และ **negative mean ไม่ใช่แหล่งที่ปั๊มควบคุมได้**. ก้าวถัดไปคือ quantize pump ที่จ่ายมวลจริงบน reduced model ขนาดเล็กที่เก็บ pump–target correlations และ work จาก source เดียวกัน แล้วเทียบสัญญาณรวมกับ classical surrogate ภายใต้ occupation ที่เท่ากัน. ถ้าไฟฟ้าหรือวัสดุภายนอกเป็นวิธีเพิ่ม occupation ให้ระบุ action และแรงของมันก่อนคุยเรื่อง metric. ไม่ขยายไฟล์กริดเพียงเพื่อให้ negative lobe ดูคมขึ้น.

[ซอร์ส](mmp_squeezed_pump.py) · [ผลและ amplitude scan](../../research-mission/mmp-squeezed-pump-verification/pump-results.json) · [Linearized RK4 oracle](../../research-mission/mmp-squeezed-pump-verification/linear_oracle.py) · [หลักฐาน](../../research-mission/mmp-squeezed-pump-verification/VERIFICATION.txt) · [ต้นฉบับ](../../PAPER/mmp-squeezed-pump/MANIFEST.json).
