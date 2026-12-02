# Council · ผลของตัวขับที่ยัง causal กับการเปลี่ยนโครงสร้างจริง

**ตัวตัดสินที่ใช้ร่วมกัน:** บันทึก \(R\) บนนาฬิกาเดียวเกิดก่อนเหตุเลือก \(S\) แต่แจกแจงของบันทึกต้องเปลี่ยนเมื่อเลือกบิต \(0,1\) ตามจริง. ตรึง initial preparation และ incoming/boundary controls ที่อิสระจากการเลือก ไม่ตรึงประวัติก่อน \(S\) ทั้งหมดเพราะจะล็อก \(R\) เอง. นับ no-read/no-click แทนการคัดผล.

| ประเด็น | ข้อสรุป | สิ่งที่อาจเปลี่ยนคำตัดสิน |
|---|---|---|
| A · stress-balanced ERN | คำนวณ finite current moment และ invariant field ได้จริง. เพิ่ม spherical preload ที่ให้ DEC slack. ขอบ passive สถิตไม่ใช่ขอบ pulse. | constitutive actuator ที่สั่งงานเฉพาะที่ มีบัญชีงานครบ และ backreaction ผ่านรอยต่อทั้งสอง อาจเปลี่ยน causal geometry. ปัจจุบันไม่มีคำตอบนี้. |
| B · supported control | การมี \(T\) เดียวพิสูจน์ว่า echo ยังอยู่หลังส่งแม้ผลต่างจากค่าฐานติดลบ. | ใช้ \(T\) เฉพาะ patch สรุปแทน common exterior ไม่ได้. ต้องตรวจ metric พร้อม seams และ causal orientation ของทุกขา; การคำนวณนี้เลือกเรขาคณิตควบคุมอย่างเปิดเผย. |
| C · Krasnikov หรือ causal mechanism อื่น | มีอนุพันธ์ของกรวยทั้งสองทิศและเส้นทางย้อนถึงสถานีจริงในเมตริกที่สมมติว่าก่อตัวแล้ว. | NEC ของสสารปกติแพ้ที่ผนัง; ต้องเลือก field/state ที่ตรวจได้และแก้การก่อตัวจริงก่อนพูดถึงบิต. การมี CTC อย่างเดียวไม่ผ่านเกณฑ์. |

**ส่วนที่เห็นต่าง:** สายขยายโจทย์และ reviewers ให้ C เป็นทางที่ตรงกับเป้าหมายมากกว่าเพิ่ม gain ของ A, ส่วนสายปฏิบัติต้องการให้ A/B ใช้เป็น calibration ที่ตรวจ traction, sign, gauge, same-clock normalization. ไม่เห็นว่าคำตอบ nonzero หรือยอดที่เร็วเป็นหลักฐานเปลี่ยน causal order. การเปลี่ยนกลไกไม่จำเป็นต้องเปลี่ยน topology เสมอไป: Krasnikov เป็นตัวอย่างคนละเรขาคณิตที่ไม่มีเส้นทางลัดผ่านคอรูหนอน.

**จุดบอดที่แก้จากรอบวิจารณ์:** แทนที่จะอ้าง static screening ของทุกสัญญาณ รันสอง finite cuts: amplitude ของพัลส์ยังสูงใกล้กัน แต่ cutoff ที่ลึกกว่ามีเวลา front ช้ากว่าและ proper rate สูงขึ้น. แทนที่จะวาดวงแล้วสมมติว่าเป็นสสารจริง คำนวณผนังของ Krasnikov ที่ใช้ค่า \(\delta\) เดียวกับ strict route, ได้ทั้ง NEC failure และ shape-independent transverse cost. ผู้ตรวจทาน 2 คนเน้นว่าตัวตัดสินสุดท้ายยังเป็น intervention ทั้งสองค่าที่ admissible และความแตกต่างในบันทึกดิบ ไม่ใช่ conditional output.

**งานเดียวต่อ:** ใช้ [โปรไฟล์ผนังที่คำนวณแล้ว](../../chronos/chronos_next_drive/KRASNIKOV_WALL.md) ทำ timelike curved-QEI falsifier สำหรับสนาม massless minimally coupled scalar Hadamard ให้ sampler อยู่ใน pre-chronology region ที่แสดง global hyperbolicity ได้. ถ้า source pair ไม่ผ่าน ให้ตัดและเปลี่ยน class; ถ้าผ่าน ต้องสร้าง state และการก่อตัวจริงต่อ ไม่ใช้ pass เป็นหลักฐานย้อนหลัง. A/B เก็บเป็น positive/negative controls ไม่อ้างห้ามทุก current drive.

มี 5 ความเห็นอิสระผ่าน subagent (First Principles, Contrarian, Expansionist/primary screen, Executor, Outsider), จากนั้น 2 fresh blinded reviews ของคำย่อที่สลับลำดับ. ไม่มีการสมมติว่าต่างโมเดล. ตัวเลขจากรอบ root ที่รันและทำซ้ำแยกจากคะแนนของ Council.
