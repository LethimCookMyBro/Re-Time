# CHRONOS-X · Causality workbench

แพลตฟอร์มวิจัยฟิสิกส์ทฤษฎีแบบ local-first ต่อจาก PROJECT CHRONOS. ไม่มี backend, cloud deployment หรือการส่งข้อมูลวิจัยขึ้นบริการภายนอก; ลิงก์ DOI เป็นทางเลือกเพื่ออ่านต้นฉบับออนไลน์.

## Windows

ดับเบิลคลิก **Start-CHRONOS-X.cmd** แล้วเปิด **http://127.0.0.1:4178** ในเบราว์เซอร์. ค้างหน้าต่าง terminal ไว้ระหว่างใช้. ใช้ Node.js 22.13 ขึ้นไป; เครื่องที่ตรวจใช้ Node 22.23.2, npm 10.9.8, React 19, Vite 7, Astryx 0.7.17. การลง npm ครั้งแรกต้องเข้าถึง registry; เมื่อ build แล้วไม่ต้องต่ออินเทอร์เน็ตเพื่ออ่านข้อมูลใน snapshot.

จาก PowerShell ที่โฟลเดอร์โครงการ:
~~~powershell
Set-Location './chronos-x'
npm.cmd ci
npm.cmd run build
npm.cmd run preview -- --host 127.0.0.1 --port 4178 --strictPort
~~~

## ลองใช้งานจาก baseline

1. **Chronology Simulator** เปิดที่ H = +13.00 s. กดปุ่มขอบ T หรือเลื่อน T ให้ผ่าน 192.50 s แล้วดูเหตุการณ์ A/B บนนาฬิกาภายนอกเดียวกัน. ช่วงจอดไม่ครอบคลุมแปลว่าตัวอย่างอยู่นอกโดเมน แม้ H จะยังเป็นบวก.
2. **Spacetime Laboratory** มี t–x 2D, t–x–y 3D (WebGL 2), กรวยแสงที่เลือกจุดยอดได้ และ Schwarzschild spatial embedding ที่แยกจากเส้นทาง. ลาก/ซูม หรือใช้ลูกศรและ +/− ในฉาก 3D. หาก WebGL 2 ไม่พร้อม ใช้ 2D แทน.
3. **Parameter Space Explorer** คลิก heatmap หรือใช้ลูกศร กดสแกนและส่งออก JSON เมื่อพารามิเตอร์ยังตรงกัน. เส้น Pareto คือ K/(mc²) ณ T คงที่; ไม่ใช่ต้นทุนสร้างรูหนอน. แผนที่ Misner เป็นผล Python จากอีก geometry หนึ่ง.
4. **Literature Explorer** ค้นชื่อ ผู้แต่ง ปี DOI อ่าน PDF ออฟไลน์และ Gap Matrix. ความสัมพันธ์ในแผนภาพมาจากข้อเปรียบเทียบ/หัวข้อร่วมที่พบในบันทึก ไม่ใช่กราฟการอ้างอิงโดยตรง.
5. **Verification Center** แยกผล baseline, regression ใหม่ และการเปรียบเทียบ solver. ทั้งหมดเป็นการตรวจภายใน ไม่ใช่การรับรองภายนอก.

## โครงสร้างและหลักฐาน

- **UI:** React/TypeScript, Astryx AppShell/SideNav/Slider/SegmentedControl/Table, Astryx custom theme, Three.js และ KaTeX. ดู [official project](https://github.com/meta/astryx), [documentation](https://astryx.atmeta.com/docs/getting-started) และ [Storybook](https://astryx.atmeta.com/storybook/).
- **Engine:** cloud-free classic module **../chronos/model.js** ถูก import โดยตรง; ไม่เปลี่ยนสูตรเดิม. การทดสอบ aperture อ้างสูตร toy transfer ใน **../chronos/APERTURE.md** แยกจาก full GR.
- **Research data:** **scripts/sync-data.py** สร้าง snapshot ที่ตรวจได้จาก **../chronos** และ **../PAPER**. เมื่อหลักฐานเปลี่ยน ให้ sync และ build ใหม่. ชุดปัจจุบันมี 28 PDFs, 14 research documents และ 19 result files.
- **Classic recovery:** เปิด **../chronos/index.html** ได้โดยไม่ใช้ npm. ต้นฉบับไม่ถูกแทนที่. ชุด backup ก่อน redesign: **../backups/chronos-pre-x-20261130-141641.zip**. มีไฟล์ probe ใหม่แยกจากชุดเดิม; การเปิดหรือทดสอบ classic ไม่จำเป็นต้อง restore.
- **New research:** **../chronos/MISNER_PROBE.md**, **../chronos/misner_probe.py**, **../chronos/results/misner_probe_summary.json** และ **misner_probe_packet.csv**. เป็น test field ของ [Emparan–Tomašević geometry](https://arxiv.org/abs/2109.03611), ไม่ได้หาค่า renormalized stress tensor, ไม่ได้ตรวจ response ของ detector และไม่ได้สร้าง CTC.

## ตรวจซ้ำ

~~~powershell
npm.cmd run data:check
npm.cmd test
npm.cmd run build
npm.cmd run test:e2e            # ใช้ Google Chrome ที่ติดตั้งใน Windows
npx.cmd --no-install astryx doctor --built .
python scripts/check-original.py
python -m unittest discover -s ../chronos -p 'test_*.py'
node --test ../chronos/model.test.js
node ../chronos/browser.test.js
~~~

หลักฐาน Chrome อยู่ที่ **evidence/screenshots**; ผล regression จริงของเครื่องคำนวณอยู่ที่ **public/evidence/research-regression.txt**. Source และข้อมูลที่อ้างอิงลิงก์ได้จากหน้า Verification/Literature.
