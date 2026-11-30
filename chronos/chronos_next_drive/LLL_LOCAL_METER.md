# LLL: ต้นทุนของตัวรับที่ตอบสนองในเวลาจำกัด

ต่อจาก [LLL aperture](LLL_APERTURE.md): ทดสอบบิตแบบ relative flavor ที่อ่านได้ด้วยตัวดำเนินการซึ่งไม่เปลี่ยนเมื่อสลับป้าย flavor ทั้งระบบ โดยเปลี่ยนจากการอ่านกระแสอุดมคติเป็น pointer ที่ผลักพลังงานกลับเข้าสนาม แบบจำลองนี้เป็น 1+1 มิติบนพื้นหลัง MMP แบบคงที่ ไม่ใช่ตัวรับ 4 มิติหรือคำตอบ Einstein–matter แบบ self-consistent

## 1. การคัปเปิลและต้นทุนที่การอ่านสร้างขึ้นเอง

ในหน่วย \(\hbar=1\) ใช้ normalization \([J(u),J(v)]=\frac i2\delta'(u-v)\) จาก [finite-window LLL](LLL_WINDOW.md) กับ pointer \([X,P]=i\) ที่อิสระจากสนามก่อนคัปเปิล ให้ \(U=\exp[-i\lambda P J(g)]\), \(J(g)=\int g(u)J(u)\,du\). จาก BCH ได้
\[
U^\dagger XU=X+\lambda J(g),\qquad U^\dagger J(u)U=J(u)+\tfrac{\lambda}{2}P g'(u).
\]
สำหรับ pointer ที่ \(\langle P\rangle=0\), พลังงานกระแสเพิ่มเฉลี่ยหนึ่งหน้าต่าง \(B=\lambda^2\operatorname{Var}P\,D/4\) โดย \(D=\int g'^2du\). ความคลาดเคลื่อนจาก pointer \(v=\operatorname{Var}X/\lambda^2\) จึงมี \(vB\ge D/16\) ([Robertson](https://doi.org/10.1103/PhysRev.34.163)); Gaussian ต่ำสุดทำให้เท่ากันได้ในแบบจำลองนี้ การคัปเปิล pointwise ที่จัดลำดับตามเวลามี \(P^2\) shear กำหนดโดย regulator เนื่องจาก commutator เป็น c-number; สมมติว่าคุมและชดเชย shear ได้ก่อนอ่าน ผลไม่รวมพลังงานหรือความไม่แน่นอนของวงจรจริง ดู [Fewster–Verch](https://doi.org/10.1007/s00220-020-03800-6) และ [Mandrysch–Navascués §5](https://arxiv.org/html/2411.13605v2#S5) สำหรับกรอบ probe เฉพาะที่ ไม่ได้ใช้สองงานนี้เป็นหลักฐานว่าตัวรับ 4 มิติของรูหนอนสร้างได้

พัลส์คู่ใช้เครื่องหมาย \(s_1=a,\ s_2=ab\) โดย \(a=\pm1\) เป็นป้ายอ้างอิงที่สลับร่วมกับ flavor และ \(b=\pm1\) เป็นบิต; อ่าน \(\mathrm{sign}(X_1X_2)\) หลังสองหน้าต่าง จึงคงเดิมเมื่อ \(X_i\mapsto-X_i\) พร้อมกัน. ถ้าแต่ละ marginal Gaussian sign ผิดไม่เกิน 0.5% แล้ว BER ของบิตไม่เกิน 1% ด้วย union bound โดยไม่ต้องสมมติว่า vacuum noise เป็นอิสระ

## 2. Retarded contact ที่ระบุสมการได้

ใช้ช่อง chiral ไม่ผสมกัน แต่ละช่อง \(h_i=-i(v_i\partial_x+v_i'/2)+V_i(x)\), \(v_i>0\). พิกัด \(y_i=\int dx/v_i\) และสนาม \(\chi_i=\sqrt{v_i}\psi_i\) เปลี่ยนเป็นการเลื่อนแบบ causal กับ phase ที่ไม่ขึ้นกับพลังงาน; phase หายจาก diagonal current. ใช้ \(f=\sin^2(\pi u/T)\) บน \([0,T]\), \(g=\sin^2(\pi u/W)\) บน \([0,W]\) และศูนย์นอก support โดย \(W=T/2\). สำหรับพัลส์มาช้า \(\delta\ge0\),
\[
\int g(u)f'(u-\delta)\,du=
\begin{cases}(1+\cos(\pi\delta/W))^2/6,&0\le\delta<W,\\0,&\delta\ge W.\end{cases}
\]
มาจากอินทิกรัลบน \([\delta,W]\) โดย \(f'(u-\delta)=(\pi/T)\sin(2\pi(u-\delta)/T)\). ก่อน front ไม่มีสัญญาณ; ใกล้ปลาย gate ผลตอบสนองตกเป็นกำลังสี่. ถ้า \(\sum_i w_i\ge\eta\), \(w_i\ge0\), \(\sum_i w_i\le1\) และ \(\delta_i\le\Delta\) ผลตอบสนองรวมต่ำสุด \(\eta B_g(\Delta)\) จาก monotonicity ของอินทิกรัล \(B_g\) ด้านบน. ต้องให้ guard \(G\ge\Delta\) และ \(2T+G+\Delta<P_{\min}\) เพื่อคงการอ่าน first pass โดยไม่ปะปนพัลส์รอบก่อน. นี่เป็น contact comparator ที่กำหนดไว้ชัดเจน แทนที่จะสรุปจาก \(|t|=1\) ว่าถึงทันที ([Büttiker–Prêtre–Thomas](https://doi.org/10.1103/PhysRevLett.70.4114)); ยังไม่ได้อนุมาน \(w_i,\delta_i\) จาก [LLL propagation ใน MMP](https://arxiv.org/html/2606.12528v2#S4.SS3)

## 3. ผลคำนวณและความหมาย

ให้ \(r=\eta B_g(\Delta)\), \(C=\pi^2/2\), \(V\) เป็น upper bound ของ vacuum variance และ \(z=\Phi^{-1}(0.995)\). พลังงานขั้นต่ำต่อพัลส์ของชุด sign test ที่กำหนดคือ \(S=K(V+v)\), \(K=Cz^2/(Tr^2)\) โดยใช้ \(V\) เป็น variance สำหรับการรับรอง; \(D=C/W\). ค่าเฉลี่ย \(2(S+B)\) ต่ำสุดที่ \(v=\sqrt{D/(16K)}\). เมื่อรวมพลังงานที่ปล่อยเข้าช่องทั้งหมดในแบบจำลอง (ก่อนสูญเสีย/วนกลับ)
\[
\operatorname{Var}H\ \le\ S R_{\rm pair}+2 B R_g+8SB\,\xi+4B^2 .
\]
\(R_{\rm pair}\) คิด spectrum สองพัลส์ด้วยตัวประกอบ \(|1+b\,e^{-i\omega(T+G)}|^2\) และใช้ค่าสูงสุดสองบิต ไม่บวก variance ของพัลส์เสมือนอิสระ. \(R_g\) เป็น variance ต่อหน่วยพลังงานของ detector profile, \(8SB\xi\) มาจาก cross term เฉลี่ยเมื่อ trace Gaussian pointer; \(\xi\le1\) จาก Cauchy–Schwarz และขอบอนุพันธ์ของ \(B_g\) (เป็นศูนย์เมื่อ \(\Delta=0\)). ตัว \(4B^2\) มาจาก \(\operatorname{Var}(P^2)=2(\operatorname{Var}P)^2\) สำหรับ pointer อิสระสองตัวที่ profile ไม่ซ้อน. แบบจำลองสมมติสวิตช์กำลังสองที่ต่อด้วยศูนย์อย่าง \(C^1\), จึงมี Fourier tail \(O(\omega^{-3})\); โค้ดรวม tail bound และผลต่าง kernel เมื่อ period ยาวกว่า \(P_{\min}\). ลดค่า \(\bar H+\sqrt{99}\sigma_\text{upper}\) ด้วย bisection ใน \(\log v\) (ผลบวกของ exponentials แล้วถอดรากแบบ log-convex). Cantelli ให้ขอบบนโอกาสที่พลังงาน oscillator เกินค่านี้ 1%; **นี่คนละเหตุการณ์กับ BER 1%** และไม่ใช่การคำนวณโอกาสรูหนอนปิดหรือ upper bound ของความผิดพลาดร่วมที่ 1%

| delay \(\Delta/\ell\) | \(\eta\) | mean ต่ำสุด \(E\ell\) | cap เพียงพอ \(E\ell\) | \(q\) แรกที่รับรองได้ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 134.766 | 598.775 | 133,263 |
| 0.004043 (field-line proxy) | 1 | 135.045 | 599.927 | 133,519 |
| 0.05 | 1 | 186.687 | 789.261 | 175,657 |
| 0.05 | 0.70 | 340.637 | 1,179.171 | 262,434 |
| 0.06 | 0.35 | 1,387.712 | 3,317.118 | 738,251 |

จุดเดิม \(q=65{,}536\), ระยะ \(d/\ell=0.15\), cap \(294.468/\ell\): contact สมบูรณ์ผ่านค่าเฉลี่ยแต่ **ยังไม่ผ่านเกณฑ์รับรองหางพลังงาน**; contact \((0.05,0.70)\) เกินแม้แต่ค่าเฉลี่ยที่ต้องจัดสรรในการทดสอบนี้. สำหรับ \(q=262{,}144\) cap \(1177.870/\ell\) ผ่านเฉพาะ contact สมบูรณ์ในสอง control cases. \(\Delta=0.08\ell\) ตกเกณฑ์ guard \(0.06\ell\). เวลาจากการเลือกบิตถึงบันทึกตัวรับอย่างน้อยตาม schedule static-cut ที่ใช้คือ \(+3.4274\ell\) (ไม่รวม overhead อุปกรณ์): ยังคง **มาหลังการเลือก**. การเปรียบเทียบ cap นับพลังงานสนามทั้งหมดที่ปล่อยเสมือนต้องจัดงบให้ช่อง; ถ้าพลังงานจากตัวรับไม่ได้ย้อนกลับถึงคอรูหนอนทั้งหมด ต้องคำนวณ stress ตามเส้นทางจริง ไม่ตีความการไม่ผ่าน comparator ว่ารูหนอนจะปิด

[โค้ด](lll_local_meter.py) · [ผลดิบ](lll_local_meter_results.json) · [คลังเปเปอร์](../../PAPER/lll-local-meter/README.md)

