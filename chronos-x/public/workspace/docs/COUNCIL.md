# CHRONOS · Scientific Council and peer review

**กรอบการตัดสินใจ:** อะไรควรพัฒนาเป็นงานวิจัยที่คำนวณ/หักล้างได้ โดยไม่เอาเวลาจากคนละ geometric branch มาลบกัน และไม่ประกาศว่าทำไทม์แมชชีนได้จาก toy model.

## รอบแรก: คำถามก่อนการยกระดับ

- **การวิเคราะห์แยก:** 4 Codex subagents ใช้บริบทใหม่และ brief เดียวกันในเลนส์ theoretical physics / GR / quantum / mathematical physics ก่อนเห็นผลคนอื่น. ทดแทน computational / novelty / skeptical ด้วย 3 simulated lenses ใน main chat หลัง host คืน thread limit; ไม่ใช่ 7 ผู้ตรวจอิสระหรือ 7 โมเดลคนละชนิด.
- **การทบทวน:** 1 anonymized peer review โดย subagent (เคยทำงานกับ numerical module จึงไม่ใช่ external reviewer); ส่งเฉพาะ brief กับข้อเสนอที่ซ่อนชื่อ A–G. ไม่มีการอ้างว่ามี reviewer หลายคนในรอบนี้.
- **ตรงกัน:** +13 s เป็น conditional kinematics; การจอดนิ่ง/จุดตัด worldline ต้องตรวจจริง; static shell ไม่ certify moving throat. 
- **ขัดกัน:** เลนส์ quantum ให้ Misner detector เป็นโจทย์หลัก ขณะที่หลายเลนส์ให้ finite-acceleration/point-mouth event map มาก่อน. คำทักที่แรงที่สุดคือ “กลับถึงตำแหน่งเดิมอาจไม่ใช่กลับถึงปากเดิม” หากเหตุการณ์เกิดก่อนจอดนิ่ง. อีกข้อโต้แย้งคือการดู tangential NEC เพียงทิศเดียวอาจผ่านทั้งที่ radial NEC ล้มเหลว.
- **Anonymized verdict:** จับคู่การจำลอง first arrival กับ finite-aperture orientation ก่อน; ใช้ independent grids และ masks เป็น gate; ตัวการวัดที่ต้องเกิดบนปากและการส่งต่อ tangent คือ blind spot ใหญ่. ผลการหักล้าง center-distance ใน [APERTURE.md](APERTURE.md) ผ่านเฉพาะกติกาที่ระบุ.

## รอบยกระดับ: จัดอันดับข้อเสนอ

- **A — empirical-access phase within a published geometry:** ปรับ framing เป็น winding echo จากผู้สังเกตหนึ่งใน backreacted Misner–AdS₃; เปรียบเทียบ causal reach, invariant-curvature observation cuts, และ double scaling. \(\tau_\mathrm{CTC}\) ไม่อยู่ใน tested component.
- **B — targeted equation audit:** ตรวจ Frobenius termination ของ Senjaya (2026) กับ Eq. (41) และสายหลักฐาน independent KG operator บนเต็ม Ellis. แยก boundary conditions และ field perturbation ออกจากการเปลี่ยนเมตริกจริง.
- **C — coupled same-exterior evolution:** ตั้ง moving wormhole/quantum state/junction และรายงานทั้ง physical break และ CTC บน proper clock เดียว. สูงใน ambition แต่ยังไม่มี closure/extension ที่ตกลงได้.

คะแนนแต่ละแถวเรียงตาม **ความใหม่ / ความถูกต้องทางคณิตศาสตร์ / ความสมเหตุสมผลทางฟิสิกส์ / คำนวณได้ / หักล้างได้ / ศักยภาพตีพิมพ์** (0–5 ต่อช่อง; prior-art search ยังไม่รับรอง priority).

| ผู้ประเมินในรอบยกระดับ | A | B | C |
|---|---|---|---|
| Theoretical · subagent | 4/5/4/4/5/4 = 26 | 3/5/5/5/5/3 = 26 | 5/2/2/1/2/4 = 16 |
| GR · subagent | 4/5/4/5/5/4 = 27 | 3/5/4/5/5/4 = 26 | 5/2/1/1/3/2 = 14 |
| Quantum · subagent | 4/5/4/5/5/4 = 27 | 3/5/4/5/5/4 = 26 | 5/2/1/1/2/1 = 12 |
| Mathematical physics · subagent | 3/5/4/5/5/3 = 25 | 4/5/4/5/5/4 = 27 | 5/2/2/1/2/2 = 14 |
| Computational · simulated in main chat | 4/5/4/5/5/4 = 27 | 3/5/4/5/5/3 = 25 | 4/1/2/1/2/2 = 12 |
| Novelty · simulated in main chat | 3/5/4/5/5/4 = 26 | 3/5/4/5/5/4 = 26 | 4/1/1/1/2/3 = 12 |
| Skeptical · simulated in main chat | 3/5/3/4/5/3 = 23 | 3/5/4/5/5/3 = 25 | 4/1/1/1/2/1 = 10 |

การตรวจรอบยกระดับ: **4 analyses จาก subagents + 3 simulated lenses**; ได้หนึ่ง review แบบปิดชื่ออีกครั้งจากผู้ร่วมคำนวณคนเดิม (ไม่ใช่ external review; ตลอดสองรอบมี reviewer คนเดียวทำ 2 reviews). คะแนนเฉลี่ยจาก 4 ใบอิสระให้ A กับ B เท่ากัน 26.25/30, C 14.00/30. จึงแยก A เป็นบทความหลักกับ B เป็นข้อสังเกตที่ตรวจได้ตรงที่สุด แทนการตีความคะแนนว่าทุกคนเลือก A.

### จุดที่เห็นตรงกันและจุดที่ชนกัน

B เป็นข้อโต้แย้งที่ตรวจซ้ำเร็วสุด: สี่เลนส์ประเมินแยกกันตรวจสัมประสิทธิ์ดีกรีสูงสุดของ Eq. (41) และ residual ของ Eq. (53) จากต้นฉบับได้ตรงกัน. แต่ operator positivity และ no bound states ไม่ใหม่โดยทั่วไป; เทียบ [Sarbach–Zannias](https://arxiv.org/abs/1204.3977) และ [Alfaro et al. 2024](https://doi.org/10.1103/PhysRevD.109.104009). ไม่ย้ายความใหม่จาก “เฉพาะกิ่งที่ตีพิมพ์” ไปเป็น “Ellis wormhole ทุกแบบเสถียร”.

A น่าไปต่อกว่าในเชิงสมมติฐานเชิงปริมาณ แต่เลนส์ skeptical จัด B สูงกว่าเพราะตำแหน่งของอุปสรรคใน A อาจขึ้นกับ clock และวิธีตัดช่วงสังเกต. Test ใหม่ให้ \(e^{-\Delta}\) vs \(e^{-3\Delta}\) เฉพาะสอง window ที่ประกาศ และไม่ได้พิสูจน์ว่าผู้ตรวจจับจะเห็นพัลส์. ในกลุ่มผู้สังเกตที่มีโมเมนตัมเชิงมุม scaling อาจเปลี่ยน; proper time ไม่ขึ้นกับพิกัดแต่ขึ้นกับวิถี. ถ้า \(\ell\) เปลี่ยน UV cutoff ของทฤษฎีด้วย ไม่ให้อ่าน fixed curvature cut ว่าเป็น physical scale เดียวอย่างอัตโนมัติ. รายงาน regularity relation ของ cap และใช้ induced 3D curvature ไม่เอา bulk 4D quantity มาแทน.

ผู้ทบทวนรอบยกระดับให้ลดคำอ้าง *detectable pulse* เป็น *null-characteristic arrival*: สำหรับ worldline ตัวอย่าง blueshift เท่ากับอัตราส่วนรัศมีดั้งเดิมต่อรัศมีตอนรับ จึงต้องตรวจ finite bandwidth และ backreaction ก่อนตีความการสังเกต.

C ยังไม่ควรใช้เป็นผลในต้นฉบับ: globally hyperbolic development ไม่มี CTC ในโดเมนที่วิวัฒน์โดยนิยาม. การติดตามตัวบ่งชี้ก่อน Cauchy boundary ย่อมได้ แต่จะตัดสิน first CTC ใน extension ต้องพิสูจน์ extension, state และ junction ให้ครบ. Visser/Tomašević ตั้งคำถาม ordering ไว้แล้ว; การใส่เครื่องหมาย \(M\) ไม่สร้างความใหม่โดยลำพัง.

### คำตัดสิน

**A เป็นงานหลัก; B เป็น technical note แยก; C เป็นโจทย์ระยะถัดไปเมื่อมี closure.** งานที่ลงมือแล้ว: [ผลแผนที่เฟส](MISNER_PHASE.md), [double scaling และ independent quadrature](MISNER_SCALING.md), [Eq. audit](ELLIS_KG_AUDIT.md). ความเห็น Council ใช้จัดลำดับ ไม่ใช่หลักฐานตรวจสมการ; ผลหลักได้รับการตรวจจากโจทย์เชิงวิเคราะห์และผลทดสอบด้วยโค้ดแยกต่างหาก.

**ทำอย่างเดียวต่อ:** คำนวณการแพร่ของพัลส์ scalar ความกว้างจำกัดบน brane ใน branch เดิม เทียบกับ unwrapped cover โดยตรึง worldline/scale ไว้; ต้องแยก pulse จริงจาก ray arrival และเช็ก local wavelength เทียบกับ \(\ell\) และ tidal scale. ผลพัลส์ที่ไม่แยกจาก cover, หายใต้ cutoff ที่มีเหตุผล, หรืออนุพันธ์ที่หา limiting function อื่นบน geometry เดียวกัน จะลดน้ำหนัก A ส่วนการระบุ alternate boundary problem ที่ทำให้ข้ออ้าง Eq. (53) ถูกต้องจะเปลี่ยนคำตัดสิน B.

ยังไม่ได้ให้ผู้เชี่ยวชาญมนุษย์ตรวจหรือส่งบทความภายนอก.
