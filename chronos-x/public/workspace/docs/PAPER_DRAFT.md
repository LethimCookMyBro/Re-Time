# CHRONOS: Observer-Clock Event Ordering and Falsification Benchmarks for Chronology-Violation Models

**สถานะ:** ร่างงานวิจัยภายใน · 30 พฤศจิกายน 2026 · ไม่ได้ส่งตีพิมพ์  
**ขอบเขต:** ชุด benchmark ที่แยกจากกัน ไม่ใช่ทฤษฎีแรงโน้มถ่วงใหม่หรือหลักฐานว่าเครื่องย้อนเวลาสร้างได้

## บทคัดย่อ

เราแยกการปิดลูปภายใต้ mouth matching ที่กำหนด ออกจากการเกิดเขต chronology violation ในเรขาคณิตจริง และออกจากการสิ้นสุดขอบเขตของ effective theory. นิยามส่วนต่างเวลาจำเพาะ \(M=\tau_B-\tau_C\) บน worldline เดียวเมื่อเหตุการณ์ทั้งคู่มีหลักฐานในคำตอบเดียวและอยู่ก่อน validity cutoff. พัฒนา benchmark สี่ชนิด: (i) two-mouth kinematics ภายใต้ความเร่งจำกัด (ii) static-shell energy/optical/stability screen (iii) finite-aperture กำหนดกฎจับคู่ (iv) การตรวจสาขา Klein–Gordon ของงานตีพิมพ์บน Ellis และการทดสอบเวลาไปถึง endpoint/echo ใน Misner–AdS branch ที่มี backreaction จากงานเดิม. ข้อสรุปที่รองรับได้คือข้อจำกัดเฉพาะครอบครัวและตัวอย่างโต้แย้งต่อการใช้ตัวชี้วัดแทนเหตุการณ์จริง

## 1. งานเดิมและคำถามที่ไม่ใช่ของใหม่

การเปลี่ยนเวลาในทฤษฎีสองปากมาจาก [Morris–Thorne–Yurtsever (1988)](https://doi.org/10.1103/PhysRevLett.61.1446). การเปรียบเทียบว่าข้อจำกัดมาถึงก่อน horizon ไม่ใช่โจทย์ที่ไม่เคยมี: [Hawking (1992)](https://doi.org/10.1103/PhysRevD.46.603), [Visser (1993)](https://arxiv.org/abs/hep-th/9202090), [Emparan–Tomašević (2022)](https://arxiv.org/abs/2109.03611) และ [Tomašević (2023), §4](https://www.mdpi.com/2218-1997/9/4/159) มีผลเฉพาะแบบจำลองที่เกี่ยวข้อง. [Shinkai–Hayward (2002)](https://doi.org/10.1103/PhysRevD.66.044005) แสดง bifurcation/collapse หรือ expansion ใน coupled ghost-scalar geometry แต่ไม่ได้ใส่ mouth shift. [Shoshany–Wogan (2023)](https://arxiv.org/abs/2110.02448) ทำ time-machine ray/particle model และ simulation มาก่อน. จึงไม่อ้าง novelty ของ dashboard, คำว่า “อะไรเกิดก่อน” หรือส่วนต่างเวลาสเกลาร์โดยลำพัง. ตารางเต็มใน [GAP_MATRIX.md](GAP_MATRIX.md).

## 2. วิธี

**Event protocol.** กำหนด geometry, state, observer clock และ operational loss-of-transmission ก่อนรัน; เวลาข้าม model หรือค่า extrapolated หลัง validity cutoff ไม่ได้รับการนำมาหา \(M\). ถ้าเวลาเป็นช่วง \([C_0,C_1],[B_0,B_1]\) ให้ \(M\in[B_0-C_1,B_1-C_0]\). Theorem ด้าน chronology ตรวจสมาชิกของ \(I^+\), ไม่ใช่แค่เส้นโค้งปิดใน input. ดู [PHASE_PROTOCOL.md](PHASE_PROTOCOL.md).

**Acceleration sweep.** วัด \(w=\gamma v/c\), จำกัด \(|dw/dt|\), อินทิเกรต \(1-1/\sqrt{1+w^2}\) ตามโปรไฟล์ไป–กลับสมมาตรที่บังคับจอดก่อนเริ่มใช้งาน. ใช้ analytic benchmark, independent quadrature และ LHS seed ตายตัว; ขอบนี้ไม่อ้าง optimality ใน arbitrary curved moving-mouth problem. [Novikov (1989)](https://www.jetp.ras.ru/cgi-bin/dn/e_068_03_0439.pdf) ใช้ปากที่เร่งมาก่อน.

**Shell controls.** ใช้ Israel junction/linear radial potential จาก [Poisson–Visser (1995)](https://doi.org/10.1103/PhysRevD.52.7318); ความชัน \(\eta=dp/d\sigma\) เป็น closure assumption. เปรียบเทียบ \(m_s\), normalized radial ANEC และ exact optical integral โดยไม่ถือว่า two-ended cut-and-paste มีทางกลับในภายนอกเดียวกัน. QEI/Hadamard ไม่ถูกแทนด้วย energy sliders: ดู [Ford–Roman](https://arxiv.org/abs/gr-qc/9510071), [Kontou](https://doi.org/10.3390/universe10070291), [KRW](https://arxiv.org/abs/gr-qc/9603012).

**Aperture.** ใช้ explicit transfer \(Q_\phi\) ในระนาบที่มีแกนศูนย์กลาง, มุมเดียวต่อการข้าม, \(L>2R\), และออกจากผิวได้ตามทิศที่กำหนด. Independent angular scan ใช้ dot products เพื่อตัด chord ที่ทะลุ interior. โจทย์การรักษาทิศทางของ tangent จริงที่ smooth junction แยกเป็นสมมติฐาน.

**Same-background tests.** ใช้ published Eq. (41) ของ [Senjaya (2026)](https://doi.org/10.1140/epjc/s10052-026-15299-7) สำหรับ rational residual และ solve ordinary test scalar ใหม่ใน proper-distance coordinate; ไม่ตีความผลเป็น coupled throat dynamics. ใช้เฉพาะ backreacted Misner–AdS metric branch ที่ระบุใน [MISNER_PHASE.md](MISNER_PHASE.md); ห้ามเอา onset จาก branch classical ไปลบ singular endpoint ของ branch quantum.

## 3. ผลที่รองรับ

| ผล | หลักฐานและขอบเขต |
|---|---|
| Route benchmark | ออกจาก A ที่ 0 s ออกจาก B ที่ −88 s และกลับ A ที่ −13 s; ปาก A จอดนิ่งครอบคลุมเหตุการณ์ทั้งหมด. ที่ \(v=.8c,T=225\,s,\alpha_{\max}=3\times10^7\,m/s^2\) ภายใต้ finite-acceleration profile เหลือประมาณ +1.064 s. |
| Static screen | radial NEC เป็นลบทุก shell ในตระกูลนี้ และ linear radial stability ไม่ผ่านภายใต้ \(0\le\eta\le1\). ที่ fixed M และ station R การลด \(\lvert m_s\rvert\) เมื่อ \(a\downarrow2M\) แลกกับ optical delay โตไม่จำกัด และ normalized null-energy debt ไม่เข้าใกล้ศูนย์. |
| Finite-aperture counterexample | \(L-2R\sin(\phi/2)\) เป็น minimal exterior chord สำหรับ route ที่นิยาม. เปลี่ยนมุมอย่างเดียวทำให้ −3 → +2 s; ขอบ \(73.739795^\circ\). ยังไม่ใช่ smooth junction solution. |
| Ellis Eq. (53) audit | Eq. (41) residual ของ \(R=1-2x\) ใน lower spherical branch เป็น \(-2x^2\); \(c_2=0\) แต่ \(c_3=-4/15\). ส่วน ordinary minimally coupled KG operator บนสองปลาย self-adjoint และ \(\ge\mu^2\), จึงไม่มี growing finite-energy eigenmode ตาม boundary problem นี้. |
| Backreacted Misner branch | บน metric มี temporal function ใน chronal interior. สแกน 183 จุด/18 thresholds; ลิมิตอัตราส่วน \(\mu_{n+1}/\mu_n\) เป็น \(e^{-\Delta}\) เมื่อคำนวณถึง singular endpoint และ \(e^{-3\Delta}\) เมื่อคง diagnostic curvature cutoff ในหน่วย AdS. ที่ตรึง angular excess \(\delta\), derived limit \(s_n/\mu\to(\sinh\delta-\delta)/2\) ผ่าน independent quadratures 54 ชุด; เป็น proper time ที่ *เหลือหลังรับแสง* ไม่ใช่เวลาย้อนหลัง. \(M\) ว่างเพราะไม่มี CTC ให้จับเวลาใน component นี้. [รายละเอียด](MISNER_PHASE.md) · [double scaling](MISNER_SCALING.md). |

## 4. สมมติฐานและสิ่งที่จะหักล้าง

การทดสอบถัดไปที่เปิดให้หักล้าง: ขอบ finite-aperture จาก proper time บน observer เดิมคงมีผลต่างอันดับ \(R/c\) หรือไม่เมื่อใช้ transfer ที่คำนวณจากเมตริกคอ smooth จริงและกำกับ tangent; วัดความสม่ำเสมอใกล้จุดสลับแขนงและรวมการวนหลายครั้ง. สำหรับผลที่เตรียมเป็น short comment ก่อนคือ Eq. (53) audit: อีกฝ่ายสามารถหักล้างได้โดยแสดง ground-branch polynomial residual เป็นศูนย์จริง หรือแสดง test-field operator/BC ที่อ้างเป็นคนละชุดและให้โหมดตามที่รายงาน. ไม่มีข้อสรุปเรื่อง priority หรือข้อกล่าวหาการตีพิมพ์.

## 5. ทำซ้ำและข้อจำกัด

ดู [README.md](README.md), logs และ machine-readable results. ยังไม่แก้ semiclassical RSET coupled กับ moving-mouth Einstein evolution ในสี่มิติ ไม่ใช้ข้อมูลคนละ topology เพื่อคำนวณ \(M\). พารามิเตอร์ใน LHS เป็นแค่ design choices. การทดสอบโค้ดและความเห็น Council ไม่ใช่หลักฐานเชิงทดลอง; ความถูกต้องจำกัดที่สมการและโดเมนที่ระบุ.
