# MMP · การกระจายเส้นสนามช่วยลบ divergence ของสถานะแช่แข็งหรือไม่?

**คำตอบเฉพาะตัวควบคุม:** ไม่ลบในลิมิต continuum — ลดจากกำลัง \(1/B_*^2\) ของลูปเดียวเป็น \(1/B_*\) ในผลรวม s-wave เมื่อยึด geometry และใส่ common advance ล่วงหน้า. นี่ไม่ใช่ระบบที่วิวัฒน์ร่วมกับแรงขับ และไม่ได้พยากรณ์ divergence จริงบนขอบ chronology.

## เรขาคณิตและ derivation

ใช้ [MMP v3, §§2–3, Eqs. (3.15)–(3.17), (5.44), Apps. D–E](https://arxiv.org/html/1807.04726v3). ระยะปาก \(d\), ใช้ \(x\in[0,1]\) ตามแกนระหว่างจุดประจุ, \(\rho/d=R(x)\), \(h=2-\nu\), โดย \(\nu=2\) คือเส้นแกนสั้นสุด. ให้ \(w=(R/[x(1-x)])^2\), \(\varphi(s)=1-(1+s)^{-1/2}\). จาก \(\cos\theta_1-\cos\theta_2=\nu\),
\[
 h=\varphi(w(1-x)^2)+\varphi(w x^2).
\]
ที่ \(h=0\) อนุพันธ์ตาม \(w\) คือ \(\frac12[x^2+(1-x)^2]\ge1/4\) ทั้งช่วง. ดังนั้น implicit expansion ทำแบบ uniform รวมแกนใกล้ปลายได้ และ \(R(x)=\sqrt h\,g(x)+O_{C^1}(h^{3/2})\) โดย \(g(x)=\sqrt2\,x(1-x)/\sqrt{x^2+(1-x)^2}\). ขยาย arclength ให้
\[
 f(2-h)=1+ch+O(h^2),\qquad c=\frac12\int_0^1 (g')^2 dx=\frac{3\pi}{16}.
\]
อินทิเกรตโดยใช้ \(t=2x-1\), ยุบ integrand เป็น \(1+3/(1+t^2)-4/(1+t^2)^3\). ห่างจากแกนมีช่องว่างจริง: ที่ระนาบกึ่งกลาง \(\rho_m/d=\sqrt{\nu^{-2}-1/4}\); ผลรวมคอร์ดจากสองปลายถึงจุดนี้ให้ \(f(\nu)\ge2/\nu\).

## ตัวควบคุม Casimir แบบกำหนด clock advance เอง

สมมติ common advance ที่ไม่มาจากสมการแรงโน้มถ่วงเพื่อ isolate geometric endpoint, ใช้ stationary affine ground state ที่ antiperiodic (NS) แยก chirality, และเรียกคาบสั้นสุดที่ยังบวก \(B_*\). สำหรับขาเดียวที่ทำให้สั้นลง \(P_-(\nu)=B_*+d[f(\nu)-1]\). ใน continuum measure ของ MMP \(d\nu/2\), ส่วนที่คูณ \(-q\pi/12\) ในผลรวม chiral affine stress คือ
\[
 I(B_*)=\frac12\int_0^2\frac{d\nu}{[B_*+d(f(\nu)-1)]^2}
 \sim\frac{1}{2dc B_*}=\frac{8}{3\pi d B_*}.
\]
สเกล \(h\sim B_*/d\); ตั้ง \(h=B_*z/(dc)\) แล้วใช้ chord bound ครอบ integrand. ตัวแก้ stable ใช้อนุพันธ์ของ implicit equation และประเมิน \(\sqrt{1+R'^2}-1\) โดยไม่ลบเลขใกล้กัน. ผล \( (f-1)/h=0.5890489382 \) ที่ \(h=10^{-6}\), สอดคล้อง \(c=0.5890486225\). เทียบกับ quadrature พิกัดมุมใน MMP ต่างสูงสุด \(1.99\times10^{-13}\) ใน 4 จุด. ที่ \(B_*/d=10^{-6}\) ได้ \(2dcB_*I=0.9999787504\); ตัวเลขไม่ได้แทน integrand ด้วย asymptotic ที่ต้องการตรวจ. [ข้อมูลดิบ](frozen_endpoint_results.json).

## เหตุที่ยังไม่ใช่คำตอบ 4 มิติ

1. สอง chirality ที่มี \(P_-\ne P_+\) มี \(T_{tx}=T_{vv}-T_{uu}\ne0\). นำเฉพาะค่า negative average ไปใส่ static **diagonal**, purely magnetic throat ของ MMP ไม่ใช่การแก้ Einstein–Maxwell ที่ครบ component. ความต่างของ momentum flux ต้องปรากฏใน evolution/support.
2. ไม่บวกค่าความเค้นสูงสุดจากขอบ Abel ของคนละลูปที่อาจเกิด **คนละเหตุการณ์**. สูตรนี้บวกค่าคงที่ในตัวควบคุม affine เท่านั้น. สถานะที่ไม่ใช่ NS affine ground state มี local Weyl/anomaly และ dynamical mode mixing, เปลี่ยน coefficient/sign ได้.
3. ในช่วงลักษณะ \(h\sim B_*/d\) มีเพียง \(O(qB_*/d)\) โหมดของ LLL. การใช้ continuum ต้อง \(d/q\ll B_*\). ภายใต้ WKB derivation เดิม \(E\ll \sqrt q/d\), โหมดสเกล \(E\sim1/B_*\) ยังต้องตรวจเงื่อนไขที่แรงกว่า \(B_*\gg d/\sqrt q\) ถ้าใช้การระบุพลังงานนี้. ค่า \(10^{-6}\) ข้างบนเป็น numerical convergence ไม่ใช่การเข้าถึงช่วงนั้นจริง. ที่ finite \(q\) โหมดใกล้แกนมีความกว้าง ไม่แทนด้วย ray แกนพอดีและไม่สรุปอะไร ณ \(B_*=0\).
4. ผลรวมนี้เป็น s-wave/normalized loop average ไม่ใช่ความเค้นจุดเดียวทั่ว \(S^2\); near-axis contribution กระจุกตัว. และทางกลับเร็วที่สุดสำหรับข้อมูลอาจไม่ใช่เส้นสนามของเฟอร์มิออนที่สร้าง Casimir. ต้องตรวจสองแผนที่แยกกัน.
5. [KRW](https://arxiv.org/abs/gr-qc/9603012) ไม่ใช่ที่มาของ power law นี้และไม่ได้บอกผลของระบบ Dirac–Maxwell ที่ถูกขับ.

ทำซ้ำ: python chronos/chronos_next_drive/frozen_endpoint.py --output chronos/chronos_next_drive/frozen_endpoint_results.json; python -m unittest discover -s chronos/chronos_next_drive -p "test_frozen_endpoint.py" -v. Python 3.11.9, NumPy 2.4.6. การตรวจอิสระยืนยัน endpoint expansion, continuum scope และข้อจำกัดเชิง state; ไม่อ้าง novelty หรืออนุมานว่า closed null horizon เกิด.

