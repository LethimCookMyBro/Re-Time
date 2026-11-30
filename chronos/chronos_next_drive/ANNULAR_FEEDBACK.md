# แยก constraint feedback, แรงไทดัลตรง และ caustic ของลำทดสอบ

## 1. แยกผลเชิงเหตุของพจน์ damping บนตาข่ายเดิม

ดำเนินการต่อจาก [prescribed-stress factorial](ANNULAR_PM_CONTROL.md) ด้วยข้อมูลและนาฬิกาเดิม ให้ $C_t=g^{ab}\Gamma_{tab}$ และ $\gamma$ เป็น GH constraint damping (ไม่ใช่ surface gravity) ในสมการ ${\partial_t^2-\Delta} h_{ij}$ พจน์ damping ส่วนขวางที่อันดับนำคือ $+\gamma\delta_{ij}C_t$ สำหรับ $i,j=x,y$ ตามเครื่องหมายของ implementation; ในคำตอบ continuum ที่รักษา constraint พจน์นี้หาย [Lindblom et al., Eq. (4), (17)](https://doi.org/10.1088/0264-9381/23/16/S09).

โหมด audit อ่าน $C_t$ จากทุกโหนดที่วิวัฒน์จริงในทั้งสาม stage และเดินตัวแปรพาสซีฟ $b,p$ ด้วย Laplacian และ KO ชุดเดียวกัน:

$$\dot b=p+Q_h b,\qquad \dot p=\Delta_h b+Q_h p+\gamma C_t.$$

ค่าเริ่มต้นและสองชั้นนอกเป็นศูนย์ ใช้สมมาตรสะท้อนและ SSPRK3 เหมือนเมตริกจริง สำหรับ $A=I+\Delta t L_h$ และแรงขับ $s_j$ ตาม stage time $(0,1,1/2)$ การก้าวหนึ่งครั้งให้

$$z_{n+1}=(I/3+A/2+A^3/6)z_n+\Delta t(A^2s_0/6+As_1/6+2s_2/3).$$

จึงใช้ $C_t$ ณ SSP stage จริง ไม่แทนด้วย interpolation จาก snapshot ปลายก้าว อ่านผลฉาย $B=(D_{xx}+D_{yy})b/2$ ที่แกน **หลัง** วิวัฒน์ ไม่สมมติว่า Laplacian ขวางสลับกับตัวป้อนที่ขอบตรึงได้ ตัวแปรพาสซีฟไม่ป้อนกลับเข้า metric, optical phase หรือ FCT; เก็บเส้นอ่าน $B(t)$ และค่าสูงสุด $|C_t|$ ทั่วตาข่าย ณ snapshot โดยไม่เขียน snapshot 3D ทุก stage ลงดิสก์

เทียบผลต่าง $P_+-P_-$ หารด้วย $\varepsilon^2$ ในแต่ละโหมด แล้วสร้างผลต่างไขว้ $I=(FCT_1-FCT_0)-(PM_1-PM_0)$ และ shadow analogue $B_\times$. ประเมินบนตาข่ายเวลา $t$ เดียวกันตลอดการรันก่อน แล้วค่อยตรวจที่เวลากลาง $\tau$ แยกกัน ค่า $I-B_\times$ รวม finite-amplitude, discretization และ roundoff; การตรงกันเป็นหลักฐานของที่มาในสมการเชิงตัวเลข ไม่ใช่การรับรองว่า $C_a=0$ หรือคำตอบเต็มถูกต้อง

## 2. อ่านแรงไทดัลตรงโดยไม่แทน Ricci ด้วย stress

ที่จุดกลางซึ่งคงที่ใต้สมมาตรสะท้อน เมตริกและ tetrad เป็นแนวทแยง ตัวอ่านตรงใช้

$$E^{\mathrm{direct}}_{zz}=\frac{g_{0z,tz}-(g_{00,zz}+g_{zz,tt})/2+g_{zz,t}^2/(4g_{zz})-g_{00,t}(2g_{0z,z}-g_{zz,t})/(4g_{00})}{(-g_{00})g_{zz}}.$$

อนุพันธ์เวลาใช้ RHS ที่ snapshot จริง รวม KO: ถ้า $\dot q=K_q$ แล้ว $\ddot q=K_p+Q_h K_q$ บวกอนุพันธ์ของ exact reference ใช้ RHS stage แรก ณ เวลานั้น ไม่ใช้ RHS stage สุดท้ายแทน endpoint ตรวจสูตรด้วยเมตริก Minkowski ที่แปลงพิกัดให้มี shift และด้วย $g_{zz}=a^2(t)$ ซึ่งต้องได้ $-a''/a$.

Gauss proxy เดิมใช้สมการ Einstein เพื่อแทน Ricci ด้วย stress ใน continuum ผลต่างตัวอ่านคือ $(R_{00}-R_{zz}+R_{xx}+R_{yy})/2-8\pi(T_{00}-T_{zz})$ ในกรอบ orthonormal; บนตาข่ายยังรวมความต่างของ stencil และ dissipation ด้วย ตัวอ่านตรงไม่ใช่คำตอบจริงโดยอัตโนมัติถ้า solver ยังไม่ผ่านเกณฑ์ และ scalar shadow นี้ไม่ได้จำลองผล damping ต่อ $g_{0z}$ ที่ขับด้วย $C_z$ จึงห้ามนำมาลบจากตัวอ่านตรงเป็นตัวแก้ฟิสิกส์

## 3. ตัวควบคุม caustic บนเมตริกหนึ่งลำแบบ exact

ใน $ds^2=-du\,dv+dX^2+\varepsilon f(v)P(X)dv^2$ ใช้ $v$ เป็น affine parameter ของลำ probe ที่วิ่งสวนทาง จากสมการ geodesic และ null condition ได้

$$X''=\frac{\varepsilon}{2}f(v)\nabla P(X),\quad J''=\frac{\varepsilon}{2}f(v)\operatorname{Hess}P(X)J,\quad u'=|X'|^2+\varepsilon f(v)P(X),$$

โดย $J=\partial X/\partial X_0$, $J(0)=I$, $J'(0)=0$. พ้น $v=1$ เมตริกกลับเป็น Minkowski และ $J(v)=J(1)+(v-1)J'(1)$ ตรงตัว จึงสร้างได้ทั้ง control ที่ไม่พับในหน้าต่าง และ control ที่พับในบริเวณความโค้งเป็นศูนย์ การเสื่อม rank เป็นคุณสมบัติของ congruence ไม่ใช่ curvature singularity หรือ Cauchy horizon [Harte–Drivas](https://doi.org/10.1103/PhysRevD.85.124039).

สำหรับ one-arm input จริงยังหาขอบบนแบบทั่ว transverse labels ได้ ให้ $\sigma=\exp[-1/(s(1-s))]$, $w=0.8$, $R=2$, $M=\int_R^{R+w}\sigma(r)dr/r$, $N=\int_0^1\sigma(s)ds$. ผลรวมปลายช่วงบนสองครึ่ง monotone ให้ $M>0.002346,N<0.007035$. ส่วน monopole ของ Hessian แยก density กับ enclosed moment ได้ขอบ $16\pi m_0 e^{-4}+16\pi m_0 w(R+w/2)N/R^2$. ส่วน quadrupole นอกพจน์ density มี norm ไม่เกิน $4\pi m_2(6A+2B)\le6\kappa$ โดย $A=\int_R^r(s/r)^4\sigma(s)ds/s$, $B=\int_r^{R+w}\sigma(s)ds/s$ (ตัด integration ที่ support). รวมพจน์ density ได้ $16\pi(m_0+m_2)e^{-4}$. ส่วน radial contrast $g=\sigma^2$ มี $|g''|\le192e^{-9}/w^2$ และ $|g'|/r$ เล็กกว่าขอบนี้; ใช้ $d=1/[s(1-s)]\ge4$ และขอบของ $(d-4)e^{-(d-4)}$ เพื่อจำกัดพจน์บวกของ $g''$. รวมทั้งหมดได้ $\|\operatorname{Hess}P_\pm\|<31.657$.

จากสมการ Volterra ของ $J$ และ waveform สมมาตรที่ normalize แล้ว ให้ $K=\varepsilon H(5.72-0.5)/2<1/2$ ที่ $\varepsilon=0.006$, $H=31.657$. ดังนั้น $\sup\|J-I\|\le K/(1-K)<1$ บน $0\le v\le5.72$; singular value ต่ำสุดมากกว่า $0.0168$. เส้นตรงระหว่าง transverse labels และ Lipschitz bound เดียวกันทำให้แผนที่ $X_0\mapsto X(v)$ เป็น injective ด้วย; พิกัด $u=u_0+F_v(X_0)$ ไม่มีปัญหา crossover เพิ่ม. นี่เป็นขอบแบบ analytic สำหรับ **probe บนเมตริกหนึ่งลำ** เท่านั้น ไม่ใช้แทนผลชนสองลำหรือการจำกัดช่วง $t$ ของ solver.

## 4. เกณฑ์ทางกายภาพที่สถานีผู้รับต้องผ่าน

ให้ $S$ เป็นแผ่นข้อมูลเตรียมที่ acausal ใน extension ที่พิจารณา สถานีเริ่มจาก $p\in S$, รับที่ $R=\gamma(\tau_r)$ และส่งภายหลังจาก $E=\gamma(\tau_e)$, $\tau_e>\tau_r$. ถ้ามีเส้นเหตุอนาคต $E\to R$, รวมกับช่วง timelike ของสถานี $R\to E$ จะได้ลูป ลูปนี้พบ $S$ ไม่ได้เพราะ $p\ll R$ ทำให้จุดที่ลูปตัด $S$ อยู่ในอนาคต timelike ของ $p$ ขัดกับ acausality. เดินลูปย้อนหลังซ้ำจะได้เส้น past-inextendible ผ่าน $R$ ที่ไม่พบ $S$. ดังนั้น **$R\notin D^+(S)$ เป็นเงื่อนไขจำเป็น** ไม่ใช่พอแค่พบ CTC หรือ horizon ในส่วนในของ spacetime. ทั้งสอง polarity ของงานนี้ใช้ initial data คนละแบบ ไม่ใช่สองคำสั่งส่งที่เลือกได้ในภายหลังภายใต้การเตรียมเดียวกัน [Lesourd–Minguzzi](https://doi.org/10.1088/1361-6382/ac5009).

ถ้าต่อให้เป็น spacetime ที่รักษา null convergence และ $S$ เป็น noncompact connected partial Cauchy hypersurface, [Minguzzi, Theorem 19](https://doi.org/10.1007/s00220-015-2415-8) ตัด $H^+(S)$ แบบ compactly generated ออก. ใน classical positive null dust มี $R_{ab}\ell^a\ell^b=8\pi\sum_i\rho_i(k_i\cdot\ell)^2\ge0$ แต่การรันในกล่องตรึงขอบยังไม่พิสูจน์สมมติฐานของ global completion หรือประเภทของ horizon. ตัว solver ยอมรับเฉพาะ chart ที่ $dt$ เป็น timelike; ยังไม่มี regular extension ที่เชื่อมกลับถึงสถานี หรือการทดสอบบิตที่เลือกได้โดยไม่ postselect. [เปเปอร์ที่บันทึก](../../PAPER/annular-feedback/MANIFEST.json)


## 5. Actual measurements

All reads are plus-minus divided by eps squared. The residual is computed over all common coordinate-time snapshots, not at one favorable stamp.

| Group | dx | eps | I at t=2.8 | Shadow at t=2.8 | I minus shadow | Full-wave relative L2 residual |
|---|---:|---:|---:|---:|---:|---:|
| coarse | 0.168 | 0.00075 | +0.004312808 | +0.004307047 | +5.761e-06 | 0.1136% |
| fine | 0.084 | 0.00075 | +0.003347003 | +0.003336228 | +1.078e-05 | 0.3233% |
| tiny | 0.168 | 0.0001875 | +0.005129000 | +0.005127555 | +1.445e-06 | 0.0245% |
| box | 0.168 | 0.00075 | +0.004312796 | +0.004307031 | +5.765e-06 | 0.1136% |

The coarse case with epsilon four times smaller has a full-wave relative residual 4.64 times smaller on the same grid. The larger box changed the coarse late interaction by 1.274e-08; the fine late coordinate/proper-time difference is 1.434e-08. Both are much smaller than the observed interaction. These controls do not certify the frozen outer boundary in a strong geometry. The audit left all prior observable histories unchanged in eight matching paired runs; the audit-off replay matched both CSVs and summary byte-for-byte. Flat and zero-damping shadows were exactly zero.

**Independent curvature verdict:** at fine, weak, FCT and zero damping, the same-clock Gauss proxy is -0.006649833, near the benchmark -0.006881714, but the direct tetrad read is +0.001249026, the opposite sign. At fine FCT damping=1 the two reads -0.002784764 and -0.002781570 nearly agree at that stamp but both disagree with the benchmark. Neither disabling damping nor subtracting the transverse shadow qualifies the metric. The required next check uses the spatial/time derivatives of the actual constraint fields (including C_z) and a convergent independent curvature operator and/or order-by-order metric solution. It is not enough to match an eliminated Ricci component.

**Physical control:** on the selected test ray (X0,Y0)=(2.394,0), the exact one-arm background at epsilon=.03 gives post-pulse folds at v=3.3176391621 and 3.3251656861 for the two polarities (coordinate t=1.9392185351 and 1.9429751744 with u evolved). The background Riemann vanishes there. The two time resolutions agree on each reported fold to about 1.1e-9 in v; off-axis Jacobi vs finite differences differs by 1.206e-10. The uniform one-arm no-fold result applies at epsilon=.006 for 0<=v<=5.72 only. Neither control is a coupled-fold census or a singularity test.

Decision: numerical origin of the measured transverse interaction is identified to below 0.33% relative full-wave L2 in the tested weak cases, but direct tidal validation still fails. The local simulation remains NOT_QUALIFIED_FOR_STRONG_FIELD. No regular exterior-accessible return or earlier same-clock bit has been demonstrated. See [verification](../../research-mission/annular-feedback-verification/VERIFICATION.txt).
