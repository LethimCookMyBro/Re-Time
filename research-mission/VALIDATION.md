# CHRONOS-X · วิธีตรวจซ้ำ

ทำจาก ./:

~~~powershell
python chronos/chronos_next_drive/abel_clearance.py --output chronos/chronos_next_drive/abel_clearance_results.json
python chronos/chronos_next_drive/frozen_endpoint.py --output chronos/chronos_next_drive/frozen_endpoint_results.json
python -m unittest discover -s chronos/chronos_next_drive -p "test_*.py"
python chronos/chronos_next_drive/spectrum_spotcheck.py
python chronos/chronos_next_drive/continuum_spotcheck.py
python -m unittest discover -s chronos -p "test_*.py"
python chronos-x/scripts/check-original.py
python chronos-x/scripts/sync-data.py --check
npm.cmd --prefix chronos-x test
npm.cmd --prefix chronos-x run build
npm.cmd --prefix chronos-x run test:e2e
~~~

เครื่องที่ใช้ Python 3.11.9, NumPy 2.4.6. Abel ใช้ standard library. ทดสอบ archive ที่ผิดและปฏิเสธก่อนอ่านข้อมูล. ไม่ execute โค้ดที่เผยแพร่ใน archive. retarded gravity solver 4D **ยังไม่ได้รัน**; กรณี plateau แช่แข็ง, equilibrium, และ file replays มีคำถามกับเงื่อนไขต่างกัน.

[คำสั่ง ผลลัพธ์ Exit และ rollback จริง](driven-clock-verification/VERIFICATION.txt) · [Diff](driven-clock-verification/DIFF_FILE.patch) · [Rollback](driven-clock-verification/ROLLBACK.sh). Restore ทดสอบกับสำเนาแยกและ catalog เก่า; ไม่เขียนทับ project ที่ใช้งาน.

