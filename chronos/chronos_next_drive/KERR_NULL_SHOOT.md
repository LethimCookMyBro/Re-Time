# Kerr cap — ทดลองยิง null constraints และตัดทางลัดพัลส์ท้ายแคบ

**ผล:** ที่ \(a/M=.05,\ r_f/r_-=.999916986663\) ตัวแก้จาก Minkowski vertex ให้พื้นที่และ \(J\) รวมตรงกับ Kerr แต่ **ไม่ใช่ข้อมูล Kerr**: \(\int ds\int|\zeta|^2dA\simeq5637.82\) เทียบกับเพดาน \(6.28450\), \(\int\theta_UdA\simeq+11250.52\) แทนค่า Kerr \(-19.18098\) ในคู่ normals ที่ expansion ขาออกตรงกัน, และ axial torsion profile ผิดประมาณ \(99.95\%\). พิสูจน์แยกได้ว่าแม้ปรับ waveform และเพิ่ม winding ไม่จำกัด ใน thin fixed-reference family ที่ระบุข้างล่างก็ใช้งบเกินตั้งแต่เงื่อนไข **\(J\) รวม**.

## 1. สมการที่ตัวแก้ใช้จริง

ใช้ normalized affine \(s\in[0,1]\), \(q=R^2 c\) โดย \(\det c=1\) ใน \((z,\phi)\) ที่ \(z\) คือ terminal area label, \(g(L,U)=-2,\ \zeta_A=g(\nabla_A L,U)/2,\ Z=R^2\zeta,\ W=R^2\theta_U\). สำหรับ vacuum:
\[
R''=-R\,\mathrm{tr}[(c^{-1}c')^2]/8,\quad
Z'=\operatorname{div}_c(R^2c'/2)+R' dR-R dR',\quad
W'=2[-K_c+\Delta_c\log R-\operatorname{div}_c\zeta+|\zeta|_c^2].
\]
เทียบ [Czimek (2.16), (3.11)](https://arxiv.org/html/2610.35836v1#S3.SS4) และ [Chruściel–Paetz, equations (2.19)–(2.23)](https://arxiv.org/pdf/1403.3558v3#page=9). ใน convention นี้ \(\zeta\) ตรงกับ Czimek \(-\underline\eta\) เมื่อ affine. ใส่ free conformal metric เท่านั้น ไม่ใส่ torsion/stress ให้ตรงล่วงหน้า.

ตั้ง \(c_f=\mathrm{diag}(1/h,h)\), \(h=q^{\rm Kerr}_{\phi\phi}/R_f^2\), แล้ว \(c=c_f\) จน \(s=1-\ell\). ให้ \(R=s p(z)\); cut ที่ไม่กลมนี้มาจาก Minkowski cone ได้จริงโดย uniformization และ affine scale ตาม generator. ข้อมูลเริ่ม \(Z=0,\ W=-2s(K_{c_f}-\Delta_{c_f}\log p)\). ช่วงท้ายใช้ \(t=(s-1+\ell)/\ell,\ \psi=m\phi-2\pi t\), \(c=D\exp(\rho C_\psi)D,\ D=\mathrm{diag}(h^{-1/2},h^{1/2})\),
\[
C_\psi=\begin{pmatrix}\cos\psi&\sin\psi\\\sin\psi&-\cos\psi\end{pmatrix},\qquad
\rho=\sqrt\ell\,A\,f(z)\exp(4-1/[t(1-t)]) .
\]
\(f(z)=\exp(1-1/[1-(z/.85)^2])\) บน \(|z|<.85\) และศูนย์ข้างนอก; bump vanishes to all orders. มี \(R''=-R(\rho_s^2+\sinh^2\rho\,\psi_s^2)/4\), จึงแก้ทีละ ray แล้ว rescale \(p\) เพื่อให้ \(R(1)=R_f\); ตรวจ \(R,R'>0\). หา integer \(m\) ก่อนแล้ว bisection \(A\) ให้ axial flux เท่ากับ \(Ma\). ข้อสังเกตสำคัญ: \(p\) เป็น normalization ของข้อมูล tip ไม่ใช่แรงหรือสสารเพิ่ม. ในสุญญากาศมี vacuum intrinsic constraints ด้านบน แต่ยังไม่มี incoming shear, curvature jets หรือ spacelike completion ที่ตรง Kerr.

คำนวณ \(Z\) ทุก angular component จาก divergence จริง: สำหรับ symmetric \(S\) และ determinant-one \(c\), \((\operatorname{div}_c S)_A=\partial_i(c^{ij}S_{jA})-\tfrac12 S^{ij}\partial_A c_{ij}\). ใช้ connection ของ orthonormal coframe \(\exp(\rho C_\psi/2)D\) หา \(K_c\). เนื่องจาก phase เป็น periodic และ harmonic support มีขอบเขต จึง derivative ด้วย \(m\partial_\psi\) ไม่ alias ไปรวมว่า \(m\) ต่ำเพราะใช้ 16–24 จุดใน \(\psi\). \(Z\) เก็บทั้ง mean และ sidebands; \(W+2sK_{c_f}\) ลด cancellation ของเส้นฐาน. เก็บค่า mean ของ \(W\) ดิบด้วย; ผลที่แยก curvature ใช้ \(\int K_{c_f}=4\pi\) แต่คง flux/derivative อื่นจาก solver.

## 2. ผลที่ตรวจแยกได้

- \(\ell=10^{-5}\), 640 latitude × 24 phase × 384 radial steps: \(m=134325738,\ J=0.0500000027568M^2,\ \min\theta_L=1.29675\). Raw integration จาก tensor divergence และ independent angular momentum flux ตรงกัน. Net \(J\) ไม่ใช่ signed latitude profile; Kerr มีการหักล้างบวก/ลบเฉพาะที่.
- จับคู่ \(\theta_L\) กับ BL unit normals ด้วย \(b=\theta_L/k\). ให้ \(\theta_U^{\rm Kerr}=-k/b\) และต้อง \(\zeta_z^{\rm Kerr}=-\partial_z\log b\). Trial ใช้ torsion action เกินทั้ง ceiling จาก \(m_H\) และ ceiling \(4\pi+\int\theta_U^{\rm Kerr}dA/2\simeq2.97588\) ของ boost นี้. Curvature identity \(\int\theta_U dA=-8\pi+2\int ds\int|\zeta|^2dA\) ตรงกับการ evolve. ค่า raw latitude quadrature ที่หยาบไม่ลู่เข้าเร็วเพราะ \(K_f\) มีชั้นแคบ; รายงาน error ดิบและแยกฐานแยกกัน.
- Kerr outgoing shear ใน boost เดียวกันมี RMS \(1.31618\) ส่วน trial ให้ศูนย์เพราะ pulse ปิดเรียบ. ดังนั้นไม่อาจต่อ exact Kerr collar แม้ความยาวน้อย; นี่แยกจากข้อห้ามของ exact collar ยาวใน [KERR_SHOULDER](KERR_SHOULDER.md). **ไม่มี exact overlap ที่ประกบแล้ว**.
- Weighted cross-focusing ที่ใช้ \(u=x(z)^2\) และ \(Lu=0\) ยังได้ค่าเฉลี่ยติดลบใกล้ \(-3.2412\) ทั้งที่เป้าหมายต้องอย่างน้อย \(+.00794617\). มี independent optical-only check จากการ integrate mean connection by parts. Control กลับ temporal handedness สลับเครื่องหมาย \(J\) แต่ไม่เปลี่ยน \(R,\theta_L\) หรือ torsion action. เมื่อปิด pulse ทั้งหมดได้ Minkowski control ที่ q ปลายรูปเดียวกัน ผิวบางมุมยังมี \(\theta_U>0\).
- สแกน finite widths \(0.08\) ถึง \(10^{-7}\) กับหลาย \(A\); เคสที่ลด action ลงยังเกินงบหลายร้อยเท่า และเมื่อเพิ่ม \(A\) ถึง .38, budget ของ boost นั้นติดลบแล้ว. ตารางเต็มและ refinement อยู่ใน JSON. นี่เป็น finite trial evidence ไม่ใช่ global optimization over free data.

## 3. ขอบล่างเมื่อย่อพัลส์ลงแล้วเพิ่ม winding

นิยาม family กว้างกว่าตัวอย่าง: ใน orthonormal frame ของ \(c_f\) ใช้ \(c=D\exp(\sqrt\ell\, B(t,z,m_\ell\phi))D\) ในช่วงท้าย \(\ell\); \(B\) เป็น fixed smooth symmetric trace-free, periodic ใน \(\psi=m_\ell\phi\), ปิดที่ทั้งสองปลายและ derivatives ใน \(z,t,\psi\) มีขอบ (ใช้ latitude support นอก poles หรือ smooth uniform-frame bounds). ก่อนหน้านั้น flat angular-normalized cone, \(Z=0\). ไม่สมมติ single sinusoid หรือ sign ของ local winding. ให้ \(R(1)=R_f\) และ \(\theta_L(1)>0\). บน pulse, \(R=R_f+O(\ell),\ P=R_s=O(1)\) จาก rescaled Raychaudhuri เพราะ \(\ell\,\mathrm{tr}[(c^{-1}c_s)^2]\) bounded และ cone rescale fixed radius. เขียน \(\langle\cdot\rangle\) สำหรับ phase-average ที่ fixed latitude.

ถ้า \(m_\ell\ell\to\omega\), แล้ว outgoing expansion deficit, pulse torsion action density (per \(dz\,d\phi\) after phase average), และ terminal axial torsion mean \(p_\phi\) มีขีดจำกัด
\[
D_z=\frac14\int_0^1\langle\mathrm{tr}(B_t^2)\rangle dt\le2,\quad
I_z=\frac{\omega^2}{8h}\int_0^1\langle\mathrm{tr}(B_\psi^2)\rangle dt,\quad
p_\phi=-\frac{\omega}{4}\int_0^1\langle\mathrm{tr}(B_t B_\psi)\rangle dt .
\]
ตัวแรก integrate Raychaudhuri (\(D_z=\langle2-\theta_L\rangle\)). ตัวที่สองได้จาก linear part ของ \(Z_t\): หลัง integrate จาก flat end, \(\zeta\) ใน coframe มี leading term \(m_\ell\sqrt\ell\,B_\psi e_\phi/(2\sqrt h)\); สำหรับ trace-free symmetric \(2\times2\), \(|B_\psi e_\phi|^2=\mathrm{tr}(B_\psi^2)/2\). แหล่งจาก \(R_t,R_\psi\) และ connection corrections เป็น \(O(|m_\ell|\ell+\sqrt\ell)\). Mean axial term linear ใน \(\partial_\psi\) หายไปจาก periodicity; \(\partial_z\) flux เป็น \(O(\sqrt\ell)\); quadratic term \(-\tfrac{m_\ell}{4}\mathrm{tr}[(c^{-1}c_t)(c^{-1}c_\psi)]\) ให้พจน์ที่สาม. Radial gradient terms ที่เฉลี่ย \(R_f P_\psi\) หายไป; ใช้ \(R-R_f=O(\ell)\). ถ้า \(m_\ell\ell\to0\), torque รวมลู่ศูนย์; ถ้าไม่ bounded และ \(B_\psi\not\equiv0\), action โตไม่จำกัดจาก leading term, จึงไม่ใช่ช่องหลบด้วย winding ที่โตเร็วกว่า. \(B_\psi=0\) ไม่มี spin-up ใน vacuum axial symmetry.

Cauchy–Schwarz ให้ \(p_\phi^2\le2hD_z I_z\le4h I_z\). รวมทุก latitude และใช้ \(8\pi J=R_f^2\int p_\phi\,dz\,d\phi\) ได้
\[
 \liminf I\ \ge\ \frac{(8\pi J/R_f^2)^2}{4\int h\,dz\,d\phi}.
\]
สำหรับ \(J=Ma\), \(M=1\), \(\int h\le4\pi S^3\arctan(a/r_f)/(a r_f R_f^4)\); จึงขอบวิเคราะห์ \(\ge81.185906389>6.284504103\). คำนวณ \(\int h\) ตรงได้ \(82.47894\) และถ้าบังคับ full mean \(p_\phi=\zeta^{\rm Kerr}_\phi\) ได้ \(37052.04\). บังคับแค่ \(J\) รวมก็เกินงบแล้ว; ทำให้ sideband หายตอนปลายไม่ตัด action ที่สะสมในช่วง pulse. **ขอบนี้ไม่ปิด preloaded torsion จากช่วงต้น, base metric ที่เปลี่ยนจริง, waveform ที่สร้าง angular scales ใหม่ตาม \(\ell\), สสาร หรือการเตรียมแบบ nonvertex**. ไม่อ้างลำดับความใหม่เหนือวรรณกรรมทั้งหมด.

**ทดสอบทางเลือกช่วงต้นด้วย:** สแกน axisymmetric shape connector 648 ชุด มี 57 ชุดที่ผ่านเฉพาะ inequality \(Q_{\rm avg}\ge Q_{\rm target}\) และมี 4 ชุดที่ผ่านเพดาน action พร้อมกัน แต่เมื่อใส่ positive square term จาก weighted cross-focusing เต็ม ทั้ง 4 ชุดไม่ผ่านที่กริด \(1024\times576\): residual 28.06–30.13 แทนศูนย์. ในตัวที่เหลืองบมากที่สุด \((c,k,z_0,s_{\rm lo},s_{\rm hi})=(1,4,.35,.12,.995)\), \(I=4.99317<6.27421\) แต่ช่วง flat collar อย่างเดียวใช้ weighted-square 2.48494 เกิน \(Q_{\rm avg}-Q_{\rm target}=.0965563\). เป็นการคัด scalar scaffold ก่อน spin-up, ไม่ใช่การปิด family ที่ซับซ้อนกว่า. [สคริปต์ทดสอบ](../../research-mission/kerr-null-shoot-verification/scaffold.py) ระบุพารามิเตอร์และ residual ที่ใช้.

## 4. ก้าวถัดไป

เลิกยัด spin-up ทั้งหมดในช่วงท้ายแคบของ base Kerr คงที่. ทดสอบ connector ที่เปลี่ยน conformal shape ก่อน แล้ววัด weighted curvature และงบ shear/torsion ของการขับที่กระจายตาม affine time **ก่อน** เพิ่ม transverse jets; ถ้ากลับมาใช้ axisymmetric scaffold ให้แยกว่ามันผลิต \(J\ne0\) ไม่ได้เอง. ทาง finite-sphere/spacelike ต้องพิสูจน์ constraint fill-in หนึ่งปลายแยก ไม่ใช่ใช้ exact analytic extension เป็นการเตรียมไว้ล่วงหน้า. ไม่มีผลเรื่อง backward read จนกว่าจะมีเส้นทางใน continuation เดียวกันและทั้งสองบิตเลือกได้โดยไม่คัดทิ้ง trial.

[ตัวเลขและ refinement](../../research-mission/kerr-null-shoot-verification/results.json) · [แหล่งปฐมภูมิ](../../research-mission/kerr-null-shoot-verification/PRIMARY_DISCOVERY.md) · [Council](../../research-mission/kerr-null-shoot-verification/COUNCIL.md) · [Verification](../../research-mission/kerr-null-shoot-verification/VERIFICATION.txt) · [PDFs](../../PAPER/kerr-null-shoot/MANIFEST.json)
