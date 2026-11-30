# CHRONOS-X · สมการตอบสนองสองปากที่ต้องปิดด้วยแหล่งจริง

นี่คือ **reduced linear closure** ที่ได้จาก Maeda/JT + conformal transport เมื่อเพิ่ม perturbation ของเส้นทางภายนอก ไม่ใช่ solver สี่มิติหรือคำยืนยันว่า source ครบ. [Maeda v1.0 §§II, IV และภาคผนวก](https://doi.org/10.5281/zenodo.23917339), [การทวนหลายความยาววงในโครงการ](FIXED_LOOP_CONTINUUM.md), [เรขาคณิตและเส้นสนาม MMP §§5–6 และภาคผนวก](https://arxiv.org/html/1807.04726v3).

ใช้เวลา AdS₂ ที่ throat crossing มีระยะ \(\pi\) และ rescale เวลาภายนอกให้ตรงกันในพื้นหลังสมดุล. ช่อง \(l\) มี \(P_l=\pi+\Delta_l\), \(b_l=(2\pi/P_l)^2\). สำหรับ \(j\ne i\), \(h_{i,l}\) คือเวลาบินขานอกส่วนเพิ่มจาก \(j\to i\) ประเมินตอนปล่อยจาก \(j\); \(R_{i,l}\) คือ perturbation ของ projective connection เมื่อ chirality นั้นเข้า throat ที่ปาก \(i\). \(a_i\) เป็น perturbation ของ JT slope ที่หารด้วยค่าเฉลี่ย slope เดิม; \(D_i\) คือ slope เดิมที่ normalize แบบเดียวกัน, \(v_i\) เป็น perturbation ของ inverse composite map ไปถึงเวลาภายนอก, \(\lambda_i=\delta\ln(dt_i/dT)\). จาก inverse map \(C_i^{-1}\circ f_i^{-1}\) ได้ \(v_i'=-a_i/D_i-\lambda_i\).

ประกอบแผนที่สองขาแล้วใช้ Schwarzian chain rule กับ null constraint:
\[
\begin{aligned}
v_i' &= -a_i/D_i-\lambda_i,\\
R_{i,l}(t)&=R_{i,l}(t-P_l)
 -(\partial_t^3+b_l\partial_t)[v_j(t-\Delta_l)-v_i(t)+h_{i,l}(t-\Delta_l)],\\
\pi(a_i'''+a_i')&+\sum_l k_l[-R_{i,l}(t)+R_{j,l}(t-\pi)]=J_i(t).
\end{aligned}
\]
\(k_l=2q_l/\sum_j q_j(b_j-1)\) ใน normalization ที่ใช้ใน [closure คงที่](FIXED_LOOP_CONTINUUM.md). \(J_i\) เป็น **ช่องสำหรับ source/flux ที่ต้อง derive** ไม่ใช่ stress ใหม่. การตั้ง \(J_i=\lambda_i=0\) ใช้ทดสอบการขับด้วยเวลาบินอย่างเดียว ไม่ใช่ผลจาก RN. ทุกเทอมอ่านได้ด้วย method of steps; current-time derivative ใน \(R\) ไม่เกิน \(a''\) และสมการ JT หา \(a'''\). ต้องยึด zero histories ในการทดสอบ และเก็บค่าคงที่ที่มากับข้อจำกัด JT ไม่เอาคำตอบ stationary มาป้อนตั้งแต่ก่อนขับ.

## สิ่งที่วัดและตัวอย่างหักล้าง

ตัวตรวจต้องประเมินสองทิศที่ **ปากเดียวกัน**. หากเริ่มที่ปาก 1 ในเวลา \(u\) และส่ง R ผ่านคอก่อน, ใส่ \(h_{p,R}\) ของ **probe** ขานอกจริง (ไม่จำเป็นต้องตรงกับเฟอร์มิออน):
\[
\delta P^{(1)}_R(u)=v_2(u+\pi)-v_1(u)+h_{p,R}(u+\pi).
\]
สำหรับ L ที่ออกทางนอกก่อน แล้วเข้าคอที่ปาก 2:
\[
\delta P^{(1)}_L(u)=h_{p,L}(u)+v_1(u+\Delta_p+\pi)-v_2(u+\Delta_p).
\]
Pure common AdS₂ boost ให้ \(v_i=-\xi_i\), \(\xi_j(t+\pi)=\xi_i(t)\) และไม่มี physical \(h_p\), จึงหักล้างทั้งสอง flux-time observables. แต่อย่าทิ้งรากทุกตัวที่ \(s=\pm i\): สำหรับตัวควบคุมสังเคราะห์ \(P=\pi,D_1=D_2=1,k=2/3\), \(J=\lambda=0\), harmonic even forcing ให้
\[
\beta_e/H_e=-\frac{k(s^2+4)}{\pi(s^2+1)},\qquad
G_e=e^{\pi s}+(1-e^{\pi s})\frac{\beta_e}{sH_e}.
\]
มี \(\lim_{\varepsilon\downarrow0}\varepsilon G_e(i+\varepsilon)=2/\pi\) แม้ pure odd boost ณ ความถี่เดียวกันจะตรวจไม่เห็น. ตัวตรวจอิสระคำนวณลิมิตได้ 0.636620 ที่ \(\varepsilon=10^{-5}\) สำหรับส่วนจริงและตรวจการหักล้าง boost ในตัวเลข; **กรณี R1 นี้ไม่มีขาภายนอกจริง** จึงทดสอบสมการและการแยก gauge เท่านั้น. [Maldacena–Qi §2](https://arxiv.org/pdf/1804.00491#page=7) และ [Lin–Maldacena–Zhao Eq. 2.15](https://arxiv.org/html/1904.12820v2#S2.SS2) ให้บริบทของข้อจำกัดประจุร่วม ไม่ใช่หลักฐานว่าเอาออกได้เพียงดูค่าความถี่.

ตัวควบคุม DC สำหรับพื้นหลังสมมาตรและ stationary affine endpoint ในการขับด้วย \(h\) เท่านั้น: ให้ \(h_{e,o,l}=(h_{R,l}\pm h_{L,l})/2\), \(w=v_2(0)-v_1(0)\), \(\beta\) เป็น fractional slope เท่ากันทั้งสองปาก. Abel ให้ \(p_{e,l}=-(b_l/P_l)(\beta\Delta_l+h_{e,l})\), \(p_{o,l}=-(b_l/P_l)(w+h_{o,l})\). JT ที่ตรึงค่าคงที่จากประวัติให้ \(\beta=\sum k_l p_{e,l}\) และ \(\sum k_l p_{o,l}=0\). จึงได้
\[
\beta=-\frac{\sum(k_lb_l/P_l)h_{e,l}}{1+\sum(k_lb_l/P_l)\Delta_l},
\quad w=-\frac{\sum(k_lb_l/P_l)h_{o,l}}{\sum(k_lb_l/P_l)}.
\]
single identical probe/fermion path หักล้าง odd static difference; common positive delay ทำให้เวลาวน probe เพิ่ม. หลายทางให้แค่ weighted cancellation ของ state ไม่ใช่แต่ละ probe; และ stationary endpoint ไม่รับประกันว่า evolution จะ settle.

## ข้อมูลที่ยังเป็นข้อกำหนดในการจับคู่

- ใช้ areal worldtubes, time normalization และ magnetic flux ที่ร่วมกันทั้ง binary. คำนวณ \(\lambda,h_{i,l},h_p,J_i\) จาก **คำตอบเดียว** ไม่เอาเวลา radar echo ของเปลือกหรือการเปลี่ยน phase นาฬิกาไปเท่ากับทั้งหมด.
- บัญชี stress/energy รวมงานของแหล่งขับ แรงค้ำ และรังสี, Maxwell/induced current และ JT charge. คำนวณ state จาก precursor เดียวกัน. [Sadhukhan v2](https://arxiv.org/abs/2609.33511v2) ให้ตัวอย่างข้อจำกัด Ward ใน sector ที่ต่างออกไป.
- เปรียบเทียบกับ stationary gain, สัญญาณสองทิศของเปลือกทรงกลม, geometric gauge และเคส even pole ก่อน sweep. หาก perturbation ออกนอกโดเมน linear/EFT ให้จัดเป็น method failure ไม่ใช่ negative causal interval.
- ตัวพิสูจน์ past-bit ยังเป็น \(\tau_{\rm first\ distinct}-\tau_{\rm choice}<0\) บนสถานีเดียว เทียบสองการเลือกจาก precursor ที่กำหนดล่วงหน้าและไม่มีการคัดผล ไม่ใช่ค่ารบกวนเวลาวนที่ติดลบจาก baseline.
