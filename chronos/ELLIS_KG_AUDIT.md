# ตรวจอิสระ Eq. (53) ของ Senjaya (2026): Ellis test-field

**ผล:** กิ่ง \(\ell=0,\omega_-^2=\mu^2-4/b_0^2\) ที่บทความได้จากการตัด Frobenius series ไม่ให้ polynomial ที่แก้ Eq. (41) จริง นอกจากนี้คำอธิบาย “โหมด growing ย่อมมี inward current” ใช้กับกิ่ง purely imaginary นี้ไม่ได้แม้ประเมินด้วยนิยามในบทความเอง ข้อสรุปจำกัดที่กิ่งและ boundary-value problem ที่ระบุ ไม่ใช่การกล่าวหาคุณภาพของงานทั้งหมดหรือการอ้างว่า chronology protection ผิด. ตรวจจาก [Senjaya, EPJC 86:34 (2026), DOI 10.1140/epjc/s10052-026-15299-7](https://link.springer.com/article/10.1140/epjc/s10052-026-15299-7), §§2–4.

## 1. Counterexample ที่ตรวจซ้ำได้ด้วยมือ

คูณ Eq. (41) ด้วย \(x(x-1)\):
\[
\mathcal L R=x(x-1)R''+\tfrac12(3x-1)R'+[(A_1-A_2)x-A_1]R.
\]
ถ้า \(R\) เป็น polynomial degree \(N\) ไม่เป็นศูนย์ เทอมดีกรี \(N+1\) คือ \((A_1-A_2)c_N\) เพียงเทอมเดียว. ดังนั้นจำเป็นต้องมี \(A_1=A_2\) ซึ่ง Eq. (42)–(43) ให้ \(b_0^2(\mu^2-\omega^2)=0\). ไม่ได้แปลว่าเงื่อนไขนี้เพียงอย่างเดียวเพียงพอต่อการตัด series.

กิ่งล่าง Eq. (53) ให้ \(A_1=1,\ A_2=0\) และ Eq. (48) ให้ \(R=1-2x\) ถ้าตัดเป็น polynomial ตามข้ออ้าง. แทนกลับได้ \(\boxed{\mathcal L[1-2x]=-2x^2}\), ซึ่งไม่ศูนย์บนช่วงจริง \(x<0\). ถ้าไม่ตัด series, recurrence ที่ได้จาก Eq. (41) ให้ \(c_2=0\) แต่ \(c_3=-4/15\), จึงเป็นการพบ coefficient เป็นศูนย์ชั่วคราว ไม่ใช่ series termination.

สำหรับกิ่ง \(\omega=i\Gamma\) จะได้ \(\omega^2\) เป็นจำนวนจริง ดังนั้น \(\operatorname{Im}A_1=0\). Eq. (65)–(68) ของผู้แต่งเองให้ \(J(b_0)=0\) ไม่ใช่ inward flux สำหรับกิ่งนี้. การดู sign กระแสด้วยตัวแปรเชิงพื้นที่ \(r\) ที่เสื่อมพิกัดตรงคอต้องแยกจาก physical flux ผ่านคอบนสองด้าน; ข้อโต้แย้งตรงนี้ใช้สมการของบทความเองโดยไม่ถือว่า coordinate current คือ flux invariant.

## 2. Independent Cauchy problem บน geometry เดียวกัน

ในหน่วย \(c=1\) เมตริก zero-redshift และ \(b(r)=b_0^2/r\) ใช้ระยะ proper \(l\in\mathbb R\) จึงมี \(r=\sqrt{l^2+b_0^2}\), \(ds^2=-dt^2+dl^2+r^2d\Omega^2\). สำหรับ **minimal ordinary test scalar** มวล \(\mu\ge0\) เขียน \(\Phi=u(t,l)Y_{\ell m}/r\) แล้ว
\[
\partial_t^2 u+H_\ell u=0,\quad
H_\ell=-\partial_l^2+\mu^2+\ell(\ell+1)/r^2+b_0^2/r^4 .
\]
พจน์สุดท้ายคือ \(r''/r\). ศักย์จริง bounded เรียบ และ \(\ge\mu^2\); self-adjoint realization มาตรฐานบน \(L^2(\mathbb R,dl)\) มีรูปกำลังสอง \(\int(|u'|^2+V|u|^2)dl\). สำหรับ normal mode ที่เติบโตและมีพลังงานจำกัด \(\partial_t u\) ต้องอยู่ใน \(L^2\), ดังนั้น \(u\) อยู่ใน \(L^2\) เช่นกัน. คูณ eigen-equation ด้วย \(u^*\) และ integrate แสดงว่า \(\omega^2\) จริงและ \(\ge\mu^2\); กิ่ง imaginary ที่อ้างไม่ใช่ finite-energy mode มาตรฐาน. ตรวจได้อีกทางด้วยการอนุรักษ์ \(E=\frac12\int(|\partial_tu|^2+|u'|^2+V|u|^2)dl\) เมื่อไม่มีพลังงานไหลเข้าที่ขอบและ geometry คงตัว.

นี่ไม่ได้ปฏิเสธ **quasinormal resonances** ที่มี outgoing/non-\(L^2\) boundary conditions, nonminimal/tachyonic matter, หรือ instability ของสมการ **Einstein + phantom field ที่ coupled**. งาน [González, Guzmán & Sarbach, 2009](https://arxiv.org/abs/0806.0608) วิเคราะห์กรณี coupled ถือเป็น operator คนละตัว. อีกทั้ง \(t\) เป็น temporal function บน static geometry นี้เอง ไม่มีการใส่ chronology-inducing mouth matching. จึงวัด \(\tau_\mathrm{CTC}\) หรือ \(\tau_\mathrm{break}\) ของเครื่องย้อนเวลาไม่ได้ด้วยสมการ test-field นี้.

## 3. การทำซ้ำและการหักล้าง

- [ellis_kg.py](ellis_kg.py) ใช้ rational arithmetic คำนวณ residual/recurrence และ finite-difference แยกอีกวิธีด้วย tridiagonal Sturm count บนกล่อง Dirichlet สองด้าน. ทำ 27 configurations (สาม \((\mu,\ell)\), สามขนาดกล่อง, สามความละเอียด). [ผลดิบ](results/ellis_kg.json) แสดง \(\lambda_1>\mu^2\) ในกรณีที่คำนวณ; การพิสูจน์ positivity บนโดเมนอนันต์มาจาก quadratic form ไม่ได้อนุมานจาก 27 ตัวอย่าง.
- ตรวจต่อด้วยเครื่องหมาย \((-,+,+,+)\), ข้ามคอด้วย \(l\) ไม่ใช้ \(r\) แบบด้านเดียว, และให้ผู้อ่านแทน polynomial โดยตรง. ตัวหักล้างข้อสรุปเฉพาะนี้ต้องแสดง nonzero degree polynomial สำหรับ \((A_1,A_2)=(1,0)\) ที่ residual เป็นศูนย์จริง หรือ finite-energy growing eigenmode ของ **operator และ boundary conditions เดียวกัน** — การพบ instability ของสมการที่ coupled ไม่ใช่ตัวหักล้าง.
- ยังไม่ได้ส่งข้อสังเกตให้ผู้เขียนหรือวารสาร ไม่อ้างว่าวารสารแก้ไข/ถอนบทความ และไม่อ้าง priority จนกว่าจะค้น corrigenda/การโต้แย้งและทบทวนอนุพันธ์โดยผู้ตรวจภายนอก.
