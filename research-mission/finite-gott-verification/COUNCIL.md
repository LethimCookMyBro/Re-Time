# Finite Gott — ข้อโต้แย้งและการตัดสินใจ

ทีมอ่านโจทย์แยกก่อนรวมผล: [1] source/atlas สร้าง NG ปิดและตรวจ polar/null matching; [2] mathematical proof หา flux bound และ fixed-point control; [3] execution จับกับสมการ EG และแยกผลจาก Raychaudhuri; [4] outsider ท้าทายว่า witness อยู่นอก valid domain และย้ำบิตบน station เดียว; [5] expansion เสนอ quadratic scale ของ kick และ local crossing/escape ก่อน EAH เต็ม. มี primary-source check แยก. นี่เป็น independent roles ภายใน Codex ไม่ใช่หลักฐานว่าจ้างหลายผู้ให้บริการ

### คะแนนก่อนรวม (1–5; ความใหม่ / คณิต / กายภาพ / ทำได้ / หักล้าง / ตีพิมพ์)

| เลนส์ | A: finite screen | B: coupled continuation | C: geometry อื่น |
|---|---|---|---|
| Execution | 3/4/2/5/5/3 | 4/5/4/2/4/4 | 1/1/1/1/1/1 (ยังไม่ระบุแหล่ง) |
| Outsider | 3/4/2/4/5/3 | 4/5/5/1/4/4 | 2/1/2/1/1/1 |
| Expansion | 3/4/3/5/5/4 (เพิ่ม kick) | 4/4/3/3/5/4 (local); 4/4/4/1/4/4 (EAH) | 3/4/1/2/4/2 (BMPV/Gödel supertube) |

Scores เป็น judgement เพื่อจัดลำดับ ไม่ใช่ผลจาก simulation. เลือก **A ก่อน** เพื่อคัดการ extrapolate และ reuse เป็น control; สำคัญสำหรับเป้าหมายจริงแต่ทำไม่ได้ใน A คือ **B**. เลือก smooth characteristic **local interaction** เป็นการทดลองถัดไปก่อน full EAH. C ที่มีแหล่ง DBI/WZ จริงเป็นสมมติฐานคนละชุด แต่ BPS matching ที่ระบุในแหล่ง [Drukker–Fiol–Simón](https://arxiv.org/abs/hep-th/0404239) และ [Gimon–Hořava](https://arxiv.org/abs/hep-th/0405019) ตัดบริเวณ CTC ออก; ยังไม่มีเหตุให้จัดเหนือ B.

### ผู้ตรวจ blind สองราย (เห็นสมการ ไม่เห็นการลงคะแนน)

- Referee 1 ยืนยัน normalization, strict perimeter และ minimizing argument; จำกัด \(g\) เป็นช่องว่าง **ตามแกน y ระหว่าง supports** ไม่ใช่ระยะ center หรือ tails. ต้องใช้ contour เชื่อมต่อหรือตรวจ componentwise และแยก smooth strict bound จาก singular limit. ผู้ตรวจท้าทาย \(r_\inf\): ต้องเป็นระยะตั้งฉากบน wavefront ที่ \(z=0\), ไม่ใช่ระยะ Euclidean ที่รวม \(X\). ตอบด้วยการหมุน seam กลับให้ \(r\cos s\) และ boost ไม่เปลี่ยน \(y,z\); หลัง null limit ตรงกับตัวเปรียบเทียบ ไม่ตีความ kick เป็น coordinate jump หรือ chronology closure.
- Referee 2 สอบ normalization, norm, contraction \(32/81\) และ regularity; Poisson series ต่อ analytic บน annulus \(1/2<|z|<2\) โดย error bound \(2/5\); uniqueness จำกัดเฉพาะ normalized map ใน derivative ball ไม่ใช่ uniqueness ของ free boundary ทั้งหมดหรือ physical spacetime. ตนเองไม่ได้รัน solver.
- ข้อโต้แย้งที่ยอมรับ: residual เล็กบนจุด sample ไม่ได้รับรอง root ต่อเนื่อง; การไม่พบผลต่ำกว่า candidate อาจเป็น conditioning ของ free boundary ไม่ใช่ chronology protection. การคำนวณ fold ด้วย shape derivative เป็น follow-up เชิงคณิตได้ แต่ไม่แซงการวัด actual crossing/escape ถ้าจุดประสงค์หลักคือเวลาจริง.

Reusable review prompt: “From only the supplied supports, normalization, and verified metric domain, try to falsify the flux bound, the borrowed-route scale, and any early-information claim. Identify each assumption needed for signs, source conservation, continuum residual, and label where a null front would enter unknown geometry. Score the next test, not the desired conclusion.”
