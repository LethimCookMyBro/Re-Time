# Council — ไปต่อที่ข้อกำหนดของสถานีจริง ไม่ใช่เพิ่ม Weyl resolution

**โจทย์ร่วม:** การเลือกบิตภายหลังต้องเปลี่ยนการกระจายของผลบันทึกก่อนเลือกบน proper clock เดียวกัน จากการเตรียมร่วมและกฎขอบเขต/continuation เดียวกัน. นับทุกครั้งรวม no-click. รอบนี้เปรียบเทียบ A: exact Brill comparator + finite-station horizon gate, B: topology หรือ generation class อื่นที่ยังต้องตรวจการเข้าถึงและ dynamic source, C: controlled future time dilation เป็น metrology คนละเป้า.

| เลนส์อิสระ | ข้อแย้งที่มีผลต่อการตัดสิน |
|---|---|
| Contrarian | ใช้ horizon ของระบบหลังใส่สถานี ไม่ใช่พิกัดของ background; ข้อขัดแย้งไม่บอก nonlinear fate. Electrovac aligned flux เป็น countercontrol ของข้ออ้างว่า nonzero stress ต้องให้ \(T_{kk}>0\). |
| First principles | หากมี \(R\ll S\preceq R\), push-up ให้ \(R\ll R,\ S\ll S\); readout ไม่อยู่ใน globally hyperbolic preparation domain. การสลับบิตไม่ใช่สลับ boundary data หรือบังคับให้บิตอิสระจากค่าที่มันอาจเปลี่ยน. |
| Outsider | ต้องมีสอง **เหตุการณ์คนละจุด** บนสถานีหนึ่งหลัง quotient; คนละ lift ไม่ใช่คนละเหตุการณ์หรือ trial. ต้องแยกทางแสง เครื่องรับที่ทำงาน และแรงพยุงสถานีออกจากการมี CTC. |
| Expansionist | หากยอมมี ring handle ที่เข้าถึงได้ก่อน จะเลื่อน B ขึ้น. [FKZ](https://doi.org/10.1103/PhysRevD.108.024034) exact fixed shift ไม่มีวิธี ramp เองบนจานแบนเดิม เพราะ induced metric บังคับอนุพันธ์การต่อเวลาเท่ากับหนึ่ง; จึงไม่ใช้เป็นด่านซ้ำแทนการแก้ source. |
| Executor | ทำ A ให้เป็น exact endpoint + ข้อขัดแย้งที่ตรวจได้. สำหรับ B เสนอ [Krasnikov complete slit lift](https://arxiv.org/abs/gr-qc/9702031) ที่ \(Q_e\times S^2\), station นอก slit, จากนั้นทดสอบ \(R''\) ตาม radial null ที่ complete ก่อนเลือก source solver. |

**Peer review (สรุปที่ส่งแบบไม่ระบุเลนส์):** สองผู้ตรวจอิสระเน้นว่า common-preparation gate ตัด readout ในเขตที่ยัง globally hyperbolic แต่ไม่ใช่ทฤษฎีบทว่าทุก PDE หลัง horizon ไม่มีคำตอบ. ทั้งคู่ตรวจความแตกต่างของ compactly generated กับขนาดของอุปกรณ์; การพบ positive \(T_{kk}\) ตัดเฉพาะ horizon ที่ intersection และสมมติฐานคงอยู่. ตัวเทียบ slit ต้องใช้ embedded clock ที่มีเหตุการณ์ \(R\ne S\), ไม่ใช่เส้นศูนย์กลางที่ปิดเอง. ห้ามยืมข้อผ่านเรื่อง access จาก Ori หรือ Gödel มาใช้กับ Brill.

| ทางเลือก | Novelty | Math | Physical plausibility | Feasibility | Falsifiability | Publication |
|---|---:|---:|---:|---:|---:|---:|
| A: exact echo + finite-core gate | 3 | 5 | 1 | 4 | 5 | 3 |
| B: ตรวจ source และ access นอกคลาส A | 4 | 4 | 1 | 2 | 4 | 4 |
| C: clock dilation | 1 | 5 | 5 | 3 | 5 | 1 |

คะแนนเป็น median ของความเห็น 0–5 ไม่ใช่ความน่าจะเป็น; feasibility คือการทำขั้นวิจัยที่ระบุ ไม่ใช่สร้างเครื่อง. บางเลนส์ให้คะแนน A สูงที่ความน่าเชื่อถือของ **ผลลบ** แม้ไม่ให้เครดิตกับการใช้งาน; C น่าเป็นไปได้สำหรับการวัด dilation เท่านั้น. เห็นไม่ตรงกันว่าจะให้ B ขึ้นก่อนหรือไม่เมื่อยอมให้มีโครงสร้างที่ไม่สามัญตั้งแต่การเตรียม.

**ตัดสิน:** ทำ A จริงใน [การคำนวณ Brill](../../chronos/chronos_next_drive/COMPACT_HORIZON_STATION.md) แล้วไม่ขยายไปสู่การคำนวณ finite device หากยังสมมติ apparatus ข้าม compact horizon แบบเดิม. B เป็นขั้นถัดไป โดยรัน seam/clock control และ source-saturation check บน exact complete alternative; ถ้าพบ Lagrangian จริงที่ให้ stress เชิงมุมตามฐานหรือ geometry ที่หลบ radial completeness โดยไม่เสีย access/junction ให้ปรับโจทย์ตามนั้น. C ไม่กลบความล้มเหลวของ A/B.

ห้าความเห็นมาจาก subagents แบบ fresh context, สอง anonymized peer reviews จาก subagents คนละชุด, แยกอีกหนึ่ง primary-source researcher. ไม่อ้างความหลากหลายของโมเดล. คำแนะนำไม่ใช่หลักฐาน; ตัวเลขและผลทฤษฎีอยู่ใน report และ replay.
