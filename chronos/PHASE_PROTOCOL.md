# CHRONOS · นิยามลำดับเหตุการณ์แบบผู้สังเกต

## M ใช้ได้เมื่อใด

กำหนดหนึ่งคำตอบ \((\mathcal M,g,\mathrm{state},\mathrm{BC})\), timelike worldline ที่กำหนดด้วยเงื่อนไขทางกายภาพ \(\gamma\), และ proper time \(\tau=\int_\gamma\sqrt{-g_{\mu\nu}\,dx^\mu dx^\nu}/c\). สำหรับกรณีเปรียบเทียบข้าม ensemble ให้ระบุ observer initial conditions และการเลือก state/renormalization ให้เหมือนกัน ห้ามเปลี่ยนแบบจำลองกลางทางแล้วเอาเวลามาลบกัน

- **CTC-onset \(\tau_C\):** \(\inf\{\tau:\gamma(\tau)\ll\gamma(\tau)\}\) ในโดเมน/extension ที่ประกาศและตรวจจริง; \(\ll\) คือมีเส้น timelike ทิศอนาคตใน geometry นั้น การเป็นสมาชิกของเซตนี้ไม่ต้องเลือกพิกัด แต่ขอบของเซตเองไม่จำเป็นต้องเป็นสมาชิก. \(\tau_C\) ไม่ใช่เวลาที่ \(H=0\) ของเส้นทางหนึ่ง, ไม่ใช่ null cone ของแผนภาพอย่างเดียว, และไม่เท่ากับ Cauchy horizon เสมอ
- **Physical-break \(\tau_B\):** เลือกก่อนคำนวณว่าจะวัด loss of specified bidirectional transmission, การเกิด trapped surface พร้อมเงื่อนไขเชิงสาเหตุสำหรับผู้รับที่กำหนด หรือ singular endpoint ของ observer. Local linear instability ไม่เท่ากับ throat ปิด และ apparent horizon บน slice หนึ่งยังไม่แทนเงื่อนไขสากลของการส่งผ่าน. ถ้าจะเทียบเหตุการณ์ไม่อยู่บน \(\gamma\) ให้นิยาม operational signal-reception events บน \(\gamma\); ถ้าไม่มีให้รายงาน causal order/incomparability ไม่ใช้ \(t_B-t_C\) เชิงพิกัด
- **Validity-limit \(\tau_V\):** เช่น สมมติฐาน Hadamard สำหรับ RSET ใช้ไม่ได้, numerical convergence สูญเสีย, effective cutoff กำหนดล่วงหน้า. แสดงเหตุผลแยก ไม่เรียกเป็นการพังทางพลวัต. การข้าม cut ใน sensitivity study ไม่ประกาศเป็นเหตุการณ์ฟิสิกส์; [Kay–Radzikowski–Wald](https://arxiv.org/abs/gr-qc/9603012) เป็น obstruction สำหรับสนามและขอบฟ้าที่เข้าเงื่อนไข ไม่ใช่การคำนวณ wormhole collapse

เมื่อทั้งคู่มีนิยามและตรวจได้ก่อน cutoff บนนาฬิกาเดียวกัน:
\[
M=\tau_B-\tau_C,\qquad
M\in [B_{\rm low}-C_{\rm high},\,B_{\rm high}-C_{\rm low}].
\]
ขอบล่างบวกแปลว่า CTC มาก่อน; ขอบบนลบแปลว่าตัวชี้วัด break มาก่อน; ช่วงคร่อมศูนย์ยังตัดสินไม่ได้ (เว้นแต่ตรงกันเชิงพิสูจน์). ถ้าไม่มี \(\tau_C\) ให้แยก **ไม่พบในข้อมูล**, **ห้ามในโดเมนโดย temporal function**, **ขยายเมตริกต่อไม่ได้ในกรอบที่ใช้**, และ **ไม่ได้นิยาม**. ทั้งหมดให้ \(M\) ว่าง ไม่ใช่อนันต์ ศูนย์ หรือค่าลบที่ประดิษฐ์ขึ้น. อาจรายงาน \(\tau_V-\tau_C\) แยกเมื่อมีทั้งสองจริง. ช่วงไม่แน่นอนใช้ inclusive bounds และไม่นับว่า CTC อยู่ใน validity range หาก bracket ทับ cutoff

## เหตุใดไม่อ้างว่าคำถามแข่งกันใหม่

- [Hawking, 1992](https://doi.org/10.1103/PhysRevD.46.603) ตั้งข้อคาดการณ์และข้อจำกัดต่อการเกิด causality violation; [Visser, 1993](https://arxiv.org/abs/hep-th/9202090) ใช้ finite-mouth และวิเคราะห์ backreaction/Planck-scale constraints; [Tomašević, 2023](https://www.mdpi.com/2218-1997/9/4/159) ถามโดยตรงว่าเงื่อนไข AANEC อาจล้มเหลวก่อน chronology horizon หรือไม่ในกรณีตัวอย่าง. จึงไม่มี priority claim สำหรับคำถาม “อะไรเกิดก่อน” หรือการเอาเลขสองค่ามาลบ
- [Shinkai & Hayward, 2002](https://doi.org/10.1103/PhysRevD.66.044005) วิวัฒน์ throat ด้วย dual-null และพบการยุบ/ขยายขึ้นกับ pulse; ไม่ได้ใส่ same-exterior chronology mechanism. [Emparan & Tomašević, 2022](https://arxiv.org/abs/2109.03611) แสดง backreaction ใน holographic Misner model ที่ chronology horizon กลายเป็น spacelike curvature singularity; ไม่ใช่ผลในรูหนอนเคลื่อนที่สี่มิติ. ทั้งสองงานควรเป็นคนละแถว ไม่เอา collapse time ของงานแรกไปลบ CTC time ของงานอื่น
- **ขอบเขตที่กำลังทดสอบ:** signed margin ที่มี evidence/validity brackets ใน *metric family ที่ระบุ* และ scaling ของ observer-time distance ถึง cutoff ในกรณีที่ \(M\) ไม่นิยาม. เป้าหมายคือผลที่ทำซ้ำและหักล้างได้ ไม่ใช่สัญญาณว่าทุก geometry เป็นไปไม่ได้. ดูการเทียบรายเปเปอร์ใน GAP_MATRIX.md

## การตรวจซอฟต์แวร์

phase_order.py ปฏิเสธการเปรียบเทียบข้าม model/clock, แยก unknown/excluded และคำนวณ interval arithmetic. ผู้ใช้ต้องส่งหลักฐานของ bracket/ข้อห้าม; โปรแกรมไม่ได้พิสูจน์ geodesic/Hadamard จากชื่อที่กรอก. tests ตรวจ coordinate lapse/origin reparameterization, exact coincidence vs overlap, cut overlap, missing events และ mixed geometry.
