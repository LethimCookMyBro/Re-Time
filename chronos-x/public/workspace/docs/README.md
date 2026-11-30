# CHRONOS · Causality Lab

## เปิดใช้งาน

เปิด [index.html](index.html) ใน Chrome/Edge จากโฟลเดอร์นี้ได้เลย: ไม่ต้องลง dependency, ไม่ต้องเชื่อมต่อเครือข่าย และไม่ส่งข้อมูลออก. เคสเริ่มต้น A0 → B−88 → A−13 s; กด **เล่นเส้นทาง** หรือเลื่อนลำดับเอง. เปลี่ยน **เวลาเตรียม T** จาก 225 ลงมาแตะ **192.50 s** เพื่อดูขอบของเส้นทางที่กำหนด (ค่าตัวอื่นเดิม). กด heatmap เพื่อเปลี่ยนสองพารามิเตอร์พร้อมกัน. ปุ่มสแกนจะคำนวณ 3,721 จุดใหม่; ผลเดิมถูกทำเครื่องหมาย stale เมื่อเปลี่ยนพารามิเตอร์.

- **Simulator:** ใช้ Minkowski exterior, clock shift ตามการเตรียม, null envelope ภายใต้สมมติฐาน และ timeline บนนาฬิกา A ไม่ใช่ chronology horizon ของเมตริกเต็ม. ถ้าใส่ช่วงจอดนิ่งสั้นเกินไป ผล H ยังเป็นตัวเลข extrapolated แต่ไม่แสดงวงปิดที่ตรวจได้.
- **Physics:** symmetric Schwarzschild two-ended thin shell แยกจาก route ที่สมมติ; ทางแนวสัมผัสผ่าน NEC ไม่ได้แปลว่า 4D radial NEC ผ่าน.
- **Aperture:** กรณีแยกที่คง shift และเปลี่ยน orientation ให้ H สลับเครื่องหมายใน toy model. ดู [อนุพันธ์](APERTURE.md).
- **Phase:** ใช้ผลที่คำนวณจาก Misner–AdS₃ จริง ไม่ได้อนุมานจาก H; กราฟขอบรับแสงแยกหน้าต่างความโค้งและแสดงค่า M ว่างเมื่อ CTC ไม่ได้เกิดใน branch นั้น.
- **Research:** [กรอบคณิตศาสตร์และบันทึกค้น](RESEARCH.md) · [Research-gap matrix](GAP_MATRIX.md) · [ผลทดลอง](EXPERIMENTS.md) · [นิยาม M](PHASE_PROTOCOL.md) · [Ellis mode audit](ELLIS_KG_AUDIT.md) · [Misner–AdS phase experiment](MISNER_PHASE.md) · [Council](COUNCIL.md) · [ร่างบทความ](PAPER_DRAFT.md) · [คลัง PDF](../PAPER/CHRONOS_PDF_MANIFEST.md).

## ทำซ้ำจาก PowerShell

ต้องใช้ Python 3.11+ และ Node.js 22+; รุ่นที่รันจริงให้ดู validation log. มีแต่ standard libraries และ browser API. หาก Chrome/Edge ไม่อยู่ตำแหน่งมาตรฐานบน Windows ตั้ง CHRONOS_BROWSER เป็น path ของ Chromium executable ก่อนเทสต์.

~~~powershell
Set-Location './chronos'
$env:PYTHONDONTWRITEBYTECODE = '1'
python .\experiments.py
python .\aperture.py
python .\ellis_kg.py
python .\misner_phase.py
python .\misner_scaling_check.py
python .\run_phase_order.py
python .\make_phase_view.py
python -m unittest discover -s . -p 'test_*.py' -v
node --test .\model.test.js
node .\browser.test.js
~~~

รันทั้งชุดรวมการตรวจ PDF manifest และ hash ของข้อมูลที่ฝังใน dashboard ได้ด้วย `python .\verify.py` (ผลอยู่ใน [verification.txt](results/verification.txt)). ผล CSV/JSON อยู่ใน results โดยอัตโนมัติ. หากต้องการ screenshot จากรอบ browser ให้ตั้ง CHRONOS_SCREEN เป็น path PNG. การทดสอบเบราว์เซอร์เปิด Chromium แบบ headless ด้วย profile ใหม่ใน TEMP และไม่ใช้ข้อมูลจากเบราว์เซอร์ของผู้ใช้. ผล parameter sweep เป็น sensitivity ภายใต้ช่วง input และ sampler ที่ประกาศ ไม่ใช่ความน่าจะเป็นเชิงธรรมชาติ.

## อ่านผลอย่างไร

1. **ทดลองยืนยัน:** relativistic clock dilation. ไม่มีเครื่องย้อนเวลาหรือการส่งข้อมูลสู่อดีตที่ CHRONOS ทดลองบนโลกจริง.
2. **พิสูจน์ภายในสมมติฐาน:** +13 s, finite-aperture chord, global-time exclusion บน static Ellis และ positivity ของ ordinary minimally coupled KG operator; ไม่ใช่การพิสูจน์ในทุกแหล่งกำเนิด.
3. **รองรับเชิงตัวเลข:** phase/scans, shell optical latency, KG grid and observer integrals. รายงาน resolution และ bracket/ตัดช่วง output.
4. **ยังเป็นสมมติฐาน:** ผล finite aperture คงอยู่ผ่าน smooth junction และการส่งต่อ tangent จริงหรือไม่; coupled same-exterior semiclassical geometry ซึ่งทั้ง \(\tau_\mathrm{break}\) และ \(\tau_\mathrm{CTC}\) วัดบน clock เดียวกันยังไม่ถูกสร้าง. ห้ามเอาผลของ Misner, Ellis กับ two-mouth toy มาประกอบเป็นคำตอบเดียว.

