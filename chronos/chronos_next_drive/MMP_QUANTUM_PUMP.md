# CHRONOS-X: quantized mass pump, post-pulse readout and locality gate

**คำตอบรอบนี้:** การควอนไทซ์ปั๊มไม่จำเป็นต้องลบค่าเฉลี่ยเชิงลบ *เทียบกับสถานะไม่มีพัลส์* ในแบบจำลองโหมดจำกัด แต่ผลไม่ผ่านเกณฑ์ locality และไม่ได้ให้ความเค้นสัมบูรณ์ติดลบ รุ่นโหมดจำกัดจึงเป็นตัวทดสอบกลไก ไม่ใช่แหล่งพยุงรูหนอนหรืออุปกรณ์ส่งบิต

## คำถามที่หักล้างได้และหลักฐานเดิม

ทดสอบว่าเมื่อปั๊มเป็นระบบควอนตัมจริง ค่าเฉลี่ยของส่วน target + pump ในหน้าต่างเดิมจะยังต่ำกว่าตัวควบคุมไม่มีพัลส์หรือไม่ ตัวแปรคือแอมพลิจูด \(A\), จำนวนโหมดทั้งสองสนาม, Fock cutoff, และเวลาแบ่งขั้น เทียบแบบคลาสสิกที่กำหนดโหมด รูปพัลส์ และ detector เดียวกัน แยกชุดสัญญาณเดิม \(A=-8\) จาก probe เบา \(A=-2\) (เลือกจาก pilot ในรอบนี้ ไม่ใช่ blind prediction) รวม \(+A\), \(A=0\), และ \(g=\lambda=0\) เป็นตัวควบคุม เจาะจงหน้าต่าง \(1.52\pm0.135\) เดิมทั้งสองแบบและหน้าต่างบวกภายหลัง \(1.88\pm0.135\).

[Benchmark เดิม](MMP_SQUEEZED_PUMP.md) ได้ค่า \(-0.003650821807\) หลังรวมปั๊มคลาสสิกที่ 239 จุด แต่ free-mode \(N_X\ll1\). การควอนไทซ์ปั๊มมีงานเดิมชัดเจนใน parametric amplification เช่น [Chinni–Quesada (2024)](https://doi.org/10.1103/PhysRevA.110.013712) และ [Wadood et al. (2026 preprint)](https://arxiv.org/abs/2611.03943). งานนั้นไม่ใช่แหล่ง stress สำหรับแรงโน้มถ่วง ดู [เมทริกซ์เทียบงานและช่องว่าง](../../research-mission/mmp-quantum-pump-verification/PRIOR_ART.md) และ [ฉบับเต็มที่เก็บไว้](../../PAPER/mmp-quantum-pump/MANIFEST.json). ไม่อ้างผลเป็นทฤษฎีบทใหม่ที่ครอบคลุม chronology protection.

## Hamiltonian, projection และงบพลังงาน

ให้ \(a,X\) เป็น real scalars ใน 1+1 มิติ บนแผ่นกล่อง Dirichlet ที่มี \(ds^2=\sec^2x(-dt^2+dx^2)\), \(x\in(-1.3,1.3)\). ใช้ lattice 79 จุดและโหมดอิสระของ \(-\partial_x^2+m^2\sec^2 x\) เดิม. โหมด \(f_i(x)\) ปรับให้ \(h\sum_x f_i f_j=\delta_{ij}\). แบบจำลองคือ
\[
H(t)=H_0+\int dx\left\{\tfrac12\sec^2x\big[(\mu+g(x)X)^2-\mu^2\big]:a^2:_0
 +\tfrac{\lambda}{4}X^4-J(t,x)X\right\},
\quad H_0=\sum_i\omega_i n_i+\sum_j\nu_j m_j.
\]
\(:a^2:_0\) ลบ free-target vacuum tadpole ที่จำนวนโหมดเดียวกัน; ไม่ Wick-order \(X^4\). \(\mu=0.9,m_X=6,\lambda=0.5\); \(g\) เป็นโปรไฟล์ท้องถิ่นเดิม. การรวมกับมวลอิสระทำให้ mass square ไม่ติดลบ; target gradient term คุม \(a\) และ \(\lambda X^4\) คุมพจน์ลดทอนเชิงเส้น/กำลังสองของ \(X\) ที่มาจาก tadpole. ทั้ง \(+J\) และ \(-J\) เริ่มด้วย dressed ground \(|G\rangle\) ของ static \(H_{\mathrm s}\) ตัวเดียวกัน (target parity คู่); free joint vacuum ไม่ใช่สถานะนิ่ง. เช็ค baseline \(J=0\) แยกจากการลบ tadpole ใน Hamiltonian. ฝั่งคลาสสิกใช้ \(X=0\), target free vacuum ณ equilibrium; ดังนั้นผลต่างสองวิธีรวม vacuum dressing ของปั๊ม ไม่ได้แยกผล entanglement เพียงอย่างเดียว.

ฉายพหุนามหลังยกกำลัง \(PH_{\mathrm s}P\), \(P(D\phi)^2P\) ไม่ใช้ \((PD\phi P)^2\) ซึ่งขาดการยกเกิน cutoff แล้วลดกลับ. Target basis เก็บ even states ที่จำนวนควอนตัมรวม \(\le d_a\) และใช้ odd intermediates จนถึง \(d_a+1\) สำหรับ quadratic operators. Pump แต่ละโหมดเก็บ \(d_X\) ระดับ พร้อมชั้นเสริมเพื่อฉาย \(X^4\) จริง. เดินเวลาด้วย Strang splitting ของ static Hamiltonian และ source ตรง midpoint; ใช้
\[
\frac{d}{dt}\langle H(t)\rangle=-\sum_j\dot J_j(t)\langle Q_{X,j}\rangle.
\]
เมื่อจบพัลส์ \(W=\langle H_{\mathrm s}\rangle_J-E_G\ge0\). ใช้ projected kinematic momentum ใน stress ไม่แทนด้วย finite-matrix \(i[PH_{\mathrm s}P,PQP]\) ซึ่งต่างที่ขอบ. ตรวจ Fock ทั้ง state tail และ observable-vector tail; การลู่เข้าตามเวลาไม่แก้การตัดโหมดเชิงพื้นที่.

## ความเค้นและ variance ต้องใช้สองเวลาจริง

อ่าน \(K_s=\sum_x w_x\cos^2x[(\partial_t-\partial_x)s]^2\) ของ \(s=a,X\). จุดเริ่มและโพรไฟล์ทั้งหมดเหมือนก่อนกดพัลส์. คำนวณ the Hermitian operator \(B_s=\sum_k w_k U_k^\dagger K_s U_k\) แล้วลบ baseline ของ \(|G\rangle\) ในการรายงาน contrast. เวกเตอร์ \(\eta_s=(B_s-\langle B_s\rangle)|G\rangle\) ให้
\[
\mathrm{Var}(B_a+B_X)=\|\eta_a\|^2+\|\eta_X\|^2+
2\,\operatorname{Re}\langle\eta_a|\eta_X\rangle.
\]
นี่เป็น variance ของ stress ที่ smear แล้ว ไม่ใช่ค่าเฉลี่ยของ variance รายเฟรมหรือ metric noise; เทียบ [Fewster–Ford (2020)](https://doi.org/10.1103/PhysRevD.101.025006) สำหรับบทบาท spacetime smearing ของ operator คนละระบบ. โค้ด forward-accumulate เวกเตอร์โดยใช้ propagator เดียวกับ state; oracle ใช้ backward recursion อิสระ. [Oracle](../../research-mission/mmp-quantum-pump-verification/perturbation_oracle.py) ตรวจ retarded commutator (linear response แบบ [Kubo](https://doi.org/10.1143/JPSJ.12.570)), เครื่องหมายและประจุพลังงานใน 1+1 modes: slopes สำหรับ \(a,X\) คือ \(-1.10536169\times10^{-5},-1.94937018\times10^{-8}\). เมื่อเอาพจน์ \(X:a^2:\) ออกโดยคง even terms ผลตอบสนองเชิงเส้นหายตาม pump parity.

## ขอบเขตข้อมูลหลังพัลส์จาก gap — ไม่ใช่ขอบเขต chronology

พัลส์สิ้นสุดไม่เกิน \(T=1.08\) ก่อนหน้าต่างเริ่ม \(1.385\). ณ \(T\) ทั้งสองแขนจึงใช้ตัวดำเนินการหลังพัลส์ตัวเดียวกัน \(B\) (evolve ด้วย \(H_{\mathrm s}\)). ให้ \(\Delta>0\) เป็น gap เหนือ ground เดี่ยวใน parity sector และ \(p=1-|\langle G|\psi_J(T)\rangle|^2\). เนื่องจาก \(H_{\mathrm s}-E_G\ge\Delta(1-|G\rangle\langle G|)\), ได้ \(p\le W/\Delta\). เลือกเฟสให้ overlap \(s=\sqrt{1-p}\) เป็นจำนวนจริง. ใช้เอกลักษณ์
\[
s(\mu_J-\mu_0)=\langle G|(B-\mu_0)|\psi_J\rangle-
\langle G|(B-\mu_J)|\psi_J\rangle
\]
แล้วฉายเวกเตอร์ในแต่ละพจน์ตั้งฉากกับสถานะที่ลบ mean ของมัน; Cauchy–Schwarz ให้
\[
\frac{|\mu_J-\mu_0|}{\sigma_J+\sigma_0}\le\sqrt{\frac{p}{1-p}}
\le\sqrt{\frac{W}{\Delta-W}} \quad (W<\Delta).
\]
สำหรับระบุ single-shot ว่าเปิดพัลส์หรือไม่โดย prior เท่ากัน operator \(\rho_J-\rho_0\) มี eigenvalues \(\pm\sqrt p\) บน span ของสองสถานะ: projection ไป positive eigenspace ให้ success สูงสุด \((1+\sqrt p)/2\). จึงใช้ \((1+\sqrt{W/\Delta})/2\) เป็น upper bound แม้ผู้วัดเข้าถึงทุกโหมด ไม่ใช่คาดการณ์อัตราตรวจจับของ detector จริง. ใช้ได้กับ ground ที่เตรียมร่วมกัน หน้าต่างหลังพัลส์ และ gap ที่ระบุเท่านั้น; ไม่ตัด ensemble averaging, gapless bath, การเปลี่ยน Hamiltonian/geometry หรือ actuator ที่เก็บสถานะ choice เอง.

## ผลและเกณฑ์ตัดสิน

- **Probe อ่อน, 4 target/2 pump, \(A=-2\):** ที่ target cap 4, pump 5 ระดับ ผลต่างรวมควอนตัมประมาณ \(-8.1871\times10^{-5}\), เทียบ \(-9.0496\times10^{-5}\) ในคลาสสิกโหมดเดียวกัน. Target \(\approx-2.302\times10^{-4}\), pump \(\approx+1.483\times10^{-4}\). แบบหัก bare free vacuum เดียวกันยังเป็น **บวก** \(\approx+0.005570\), ขณะที่ RMS รวม \(7.34536\) และ covariance \(\approx-3.94\times10^{-4}\). ผลต่างต่ำไม่เกี่ยวกับการทำให้ RMS รวมหาย.
- **ทดสอบความไว:** ที่ 4/2 การลด dt ครึ่งหนึ่งเปลี่ยน gate mean \(1.01\times10^{-12}\); เปลี่ยน Fock cut \((2,6)\to(4,5)\) เปลี่ยน \(\approx2.36\times10^{-7}\) แบบเปลี่ยน cutoff สองแกนพร้อมกัน ไม่ใช่ certified tail bound. ที่ 5/2 ได้ \(-3.03138\times10^{-4}\) และ bare-reference ยังบวก, แต่ pre-front residual ยังค้าง \(6.54\times10^{-5}\) และ covariance ไม่คงเมื่อเพิ่ม physical modes. ดังนั้นเครื่องหมายของ probe อ่อนอยู่ได้ในหลาย truncation ส่วนขนาดและ noise ยังไม่มี spatial convergence.
- **Work/readout:** \(W\approx2.3974\times10^{-4}\), \(p=3.2882\times10^{-5}\); bound จาก energy gap ให้ best equal-prior discrimination \(\le50.4321\%\) แบบทั้งระบบ. ความต่างก่อน causal front ที่คาดจาก local continuum \(\approx1.11\times10^{-4}\) **ใหญ่กว่าค่าเฉลี่ยลบที่สนใจ**. ที่ free field หนึ่งโหมด \([X(t,x),X(s,y)]\propto f(x)f(y)\sin[\nu(t-s)]\) ก็ไม่หายที่ spacelike separation. นี่คือความผิดของ model reduction ไม่ใช่ superluminal observation.
- **สัญญาณเดิม \(A=-8\):** ทั้งสองวิธีให้บวกที่ 4 target/2 pump. Classical mode sweep ให้ \(+0.001006\) ที่ 12/2, \(-0.001136\) ที่ 16/4 และ \(-0.004165\) ที่ 79/79. Residual ก่อนกรวยแสงจาก \(3.62\times10^{-4}\) ที่ 16/4 เหลือ \(3.99\times10^{-10}\) ที่ 79/79. การพลิกเครื่องหมายเมื่อขยายโหมดชี้ว่า exact quantum 4/2–8/2 ยังตอบไม่ได้ว่าสัญญาณเดิมยืนหรือหาย. 16/4 เป็น **คู่แรกที่พบ** ใน grid นี้ ไม่ใช่ critical mode count ที่พิสูจน์แล้ว.
- **ปั๊มแรง 1/1 control:** กวาดจนได้ peak free-mode \(N_X\approx2.06,8.23\). Quantum/classical สอดคล้องว่า mean รวมเป็นบวกและโตตามพลังงานปั๊ม; ไม่ใช่การแสดงว่าขีดจำกัดคลาสสิกทั่วไปมีจริง หรือว่าไม่มีการออกแบบอื่นที่รักษาค่าเฉลี่ยลบได้.

**Council:** มุมมองอิสระห้าบทจาก Codex subagents (กลไกวรรณกรรม, observable/ข้อคัดค้าน, oracle/การทำจริง, First Principles และ Outsider) และผู้ทบทวนใหม่หนึ่งคนจาก brief นิรนาม; ไม่ได้ใช้ LLM ภายนอก. เห็นตรงกันว่าควอนไทซ์เพื่อแยกกลไกได้ แต่ไม่ใช่เหตุให้ขยาย cavity. จุดต่างคือให้น้ำหนักความคมของ work/gap bound เทียบกับ no-signal ที่แรงกว่า: ใน geometry เดินหน้าปกติ ถ้าล็อกผล \(r\) ก่อนเลือก \(b\), trace-preserving later operation ให้ \(\operatorname{Tr}\mathcal{E}_b(\rho_r)=\operatorname{Tr}\rho_r\) ทุก \(b\). Postselection เปลี่ยน conditional distribution ไม่ใช่ผลที่อ่านได้ก่อน (ดู [Fewster–Verch §3.3](https://doi.org/10.1007/s00220-020-03800-6) สำหรับ local measurement และความต่าง selective/nonselective). ข้อเสนอจะเปลี่ยนเมื่อมีแหล่งอนุรักษ์และ backreacted geometry ที่ให้ return path บนนาฬิกาเดียวจริง ไม่ใช่เพียงปรับหน้าต่างให้สัญญาณใหญ่ขึ้น.

**ผลต่อโจทย์จริง:** ไม่เริ่ม Einstein backreaction จากแผ่น cavity นี้ ให้เทียบการตอบสนองของ clock ใน FGM sourced geometry ที่มีทางผ่านจริงในทฤษฎีก่อน. จะกลับมาที่ pump ต่อเมื่อมี local canonical lattice หรือ excitation-adaptive propagation ที่คืน causal response, กู้ matched classical negative \(A=-8\) และระบุการประกอบกับแหล่งสี่มิติรวม actuator และ holding stress. ไม่มีการวัด earlier bit จริงในรอบนี้.

[ซอร์ส](mmp_quantum_pump.py) · [ตาราง JSON](../../research-mission/mmp-quantum-pump-verification/quantum-pump-results.json) · [คำสั่งและหลักฐาน](../../research-mission/mmp-quantum-pump-verification/VERIFICATION.txt).
