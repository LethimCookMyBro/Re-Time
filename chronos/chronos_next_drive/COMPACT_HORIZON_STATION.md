# Brill–Taub–NUT: สัญญาณถึงสถานีทดสอบก่อนส่ง แต่สถานีที่มีมวลเปลี่ยนคำตอบ

**ผล:** บนส่วนต่อ Einstein–Maxwell แบบ exact ที่เลือก มีเส้นแสงสองขาไป–กลับถึงเหตุการณ์ก่อนส่งบนเส้นโลก timelike ของนาฬิกาเดียวกันจริงในเชิงเรขาคณิต. ไม่ใช่การให้ชื่อเหตุการณ์เดิมสองชื่อหรืออ่านพิกัดเวลาเป็น proper time. เมื่อให้อุปกรณ์มี stress จริง พบข้อขัดแย้งที่แยกออกจากการสร้าง CTC: แกนสถานีที่มี \(\rho+p>0\) ไม่สามารถข้าม **Cauchy horizon ของระบบหลังใส่สถานี** และยังให้ horizon นั้น compactly generated ภายใต้สมการ Einstein และ total null convergence.

## 1. คำตอบ exact และส่วนต่อที่เลือก

ในหน่วย \(G=c=1\), signature \((-+++)\), ให้ \(n>0,\ m\ge0,\ q\ne0,\ \Delta=\sqrt{m^2+n^2-q^2}>0\), \(r_\pm=m\pm\Delta,\ \Sigma=r^2+n^2\). ใช้ Brill solution ซึ่งเป็น homogeneous electrovac member ของ Gowdy \(S^3\) class:
\[
f=\frac{(r-r_+)(r-r_-)}{\Sigma},\qquad
\eta=dt-2n\cos\theta\,d\phi,\qquad
g=-f\eta^2+f^{-1}dr^2+\Sigma\,d\Omega^2,\qquad
F_{\rm M}=d\!\left(\frac{qr}{\Sigma}\eta\right).
\]
ต้นฉบับ [Brill 1964](https://doi.org/10.1103/PhysRev.133.B845); สูตร explicit [Clément–Gal’tsov–Guenouche 2016, Eqs. (2.1)–(2.2)](https://arxiv.org/pdf/1509.07854v2#page=4). ใช้ **สอง simple roots และ Hopf period** \(P=8\pi n\); ไม่ใช่กิ่ง wormhole ที่ไร้ขอบฟ้าและไม่ปิดคาบจาก paper เดียวกัน. ระหว่างราก \(r\) เป็น temporal, \(r=\mathrm{constant}\) เป็น compact \(S^3\) Cauchy slices ใน Taub region. การระบุ \(t\) modulo \(P\) เป็นเงื่อนไข global ของ bundle, มิใช่สัญญาณหรือการสลับนาฬิกา. การแทน \(r=m-\Delta\cos t_G,\ R_0=2n\Delta,\ t=2n\rho_1\) ให้ Hennig ansatz (\(Q=-\cos\theta\) ใน convention มุมนี้). ดู [หลักฐานฉบับเต็ม](../../research-mission/late-scalar-stress-verification/COMPACT_HORIZON_SOURCES.md) และ [Hennig 2019, §4.7](https://arxiv.org/pdf/1811.10711v2#page=20).

เลือก orientation \(r\) เพิ่มสู่อนาคตใน Taub region. ให้ \(v=t-\int dr/f\) (modulo \(P\)), \(B=dv-2n\cos\theta\,d\phi\); จะได้
\[
g=-f B^2-2B\,dr+\Sigma\,d\Omega^2,\qquad F_{\rm M}=d(\Phi B),\quad \Phi=qr/\Sigma.
\]
บล็อก \((B,dr)\) มี determinant \(-1\), gauge difference ของ potential เป็น radial closed term. ดังนั้น \(g,F_{\rm M}\) เรียบข้าม \(H_f:r=r_+\) ในส่วนต่อด้านเดียวที่เลือก; ไม่มีการอ้าง full Kruskal extension หรือ geodesic completeness. ที่ขอบฟ้า \(K=\partial_v\) มี \(K^\flat=-dr\); เป็น future-null สำหรับ orientation นี้. ที่ด้าน \(r>r_+\), \(K\) future-timelike และ orbit ปิดด้วย period \(P\). สำหรับ **test** timelike geodesic คงมุมและ \(E=f\dot t>0\), \(\dot r=\sqrt{E^2-f}\) และ \(\dot v=1/(E+\dot r)\); ทั้งคู่ finite ที่ \(H_f\), มี \(\dot r=E>0\) ณ จุดข้าม. การอยู่นิ่งบน \(K\) เพื่อทำ ranging ภายหลังเป็นอีกช่วงของเส้นโลกที่ต้องมีแรงพยุง. ไม่สามารถใช้สัญญาณ future-directed กลับจากด้านนี้สู่ช่วง Taub: null normal บนขอบฟ้าบังคับ \(dr(U)\ge0\), และ \(r\) ต้องเพิ่มตามเส้น future causal ทุกเส้นใน Taub region. ใน branch นี้ไม่อ้างการรับก่อนข้าม \(H_f\).

## 2. สถานีและกระจก: exact one-winding readout

ตั้งสถานีที่ \(r_s>r_+\) และ test mirror ที่ \(r_m>r_s\), คง \(\theta=\pi/2,\phi=\mathrm{const}\). จาก [สมการ geodesic (3.1)–(3.4)](https://arxiv.org/pdf/1509.07854v2#page=7) มี radial null rays ที่คงมุมและ \(\dot r=\pm E,\ \dot t=E/f,\ E>0\). สะท้อนทันทีบน future-timelike mirror test worldline. ระยะเวลา lift ของแสงทั้งสองขาคือ
\[
D=2\int_{r_s}^{r_m}\frac{dr}{f(r)}
=2\left[
r_m-r_s+
\frac{r_+^2+n^2}{2\Delta}\log\frac{r_m-r_+}{r_s-r_+}
-\frac{r_-^2+n^2}{2\Delta}\log\frac{r_m-r_-}{r_s-r_-}
\right].
\]
ถ้า \(0<D<P\), เลือก \(t_R=0,\ t_S=P-D\) บนส่วนของเส้นโลกสถานีที่สั้นกว่าคาบ. \(R\) และ \(S\) จึง **ต่างกันบน quotient**. แสงจาก \(S\) เพิ่ม lift ถึง \(t=P\) ซึ่งระบุเป็น \(R\). นาฬิกาที่เดินตามสถานีจาก \(R\) ไป \(S\) ให้
\[
\tau_R-\tau_S=\sqrt{f(r_s)}\,(D-P)<0 .
\]
ตัวเทียบใน patch ไม่ปิดคาบให้ \(+\sqrt{f(r_s)}D\) สำหรับ trip เดียวกัน; การตัดนี้เป็น control ของ phase identification ไม่ใช่ global replacement ที่ลบ Misner strings. ถ้า reflection delay \(\tau_m\) เป็นบวก ต้องบวก \(\tau_m/\sqrt{f(r_m)}\) ใน \(D\); ถ้าเลือกบิตก่อนปล่อยด้วย station latency \(\delta\tau_s\) ต้องบวก \(\delta\tau_s\) ในผลต่างเทียบเวลาที่เลือกจริง. จึงมีเงื่อนไข margin สำหรับโปรโตคอลเรขาคณิตนี้ แต่ยังไม่ได้แสดงตัวคุมและเครื่องรับที่มี stress สอดคล้องกัน.

ตัวอย่าง \(m/n=0,\ q/n=0.6,\ r_s/n=1.2,\ r_m/n=2\): \(r_\pm/n=\pm0.8\), \(D/n=3.162387106696\), \(P/n=25.132741228718\), \(\sqrt{f_s}=0.572598334314\), และ **\((\tau_R-\tau_S)/n=-12.580188174556\)**. ขาไปถึงกระจกที่ \(t_M=P-D/2\), ขากลับถึง \(P\). อินทิกรัล SciPy ที่ไม่ใช้ partial fractions ให้ \(D\) เท่ากันถึงเลขที่แสดง; regression ยังเทียบ Gauss quadrature ใกล้ extremality. \(D\) เพิ่มต่อเนื่องจากศูนย์ถึงอนันต์เมื่อขยับกระจกออก จึงมี \(r_{m,*}/n=12.250756812034\) ที่ \(D=P\) เพียงค่าเดียวในตัวอย่าง. ที่จุดนี้ \(S=R\) สำหรับวงที่เลือก ไม่ใช่การรับก่อนเลือก; \(r_{m,*}\) ไม่ใช่จุดเริ่ม CTC ของ spacetime และไม่ได้ตัดเส้นที่มี winding อื่น.

## 3. ใส่สถานีจริงแล้วข้อไหนขัดกัน

ให้ \(H_\epsilon\) เป็น future Cauchy horizon ของ **คำตอบรวมหลังใส่อุปกรณ์** จาก connected partial Cauchy surface \(\mathcal S\), ไม่ตรึงมันไว้ที่ \(r_+\). สมมติ smooth time-oriented metric, Einstein equation และ null convergence. [Minguzzi, Theorem 18 ฉบับกลับทิศเวลา](https://arxiv.org/pdf/1406.5919v2#page=32) บังคับ \(R(k,k)=0\) บน \(H_\epsilon\) หากเป็น compactly generated. พจน์ Einstein trace และ cosmological term หายเมื่อหดกับ null \(k\); จึงต้องมี \(T_{\mathrm{tot}}(k,k)=0\).

- **พื้นหลังผ่านจริง:** \(i_KF_{\rm M}=-\Phi' dr\) ขนาน \(K^\flat\) บน \(H_f\); Maxwell tensor ผ่าน NEC และอิ่มตัวตรง generator ถึงแม้ \(q\ne0\). ตรวจสมการนี้และ determinant ใน symbolic audit.
- **สถานีจริงในคลาสที่เลือกไม่ผ่าน:** ถ้าแกน perfect fluid เรียบของสถานีตัด \(H_\epsilon\) ที่ \(\rho+p>0\), \(T_{\rm sta}(k,k)=(\rho+p)(u\cdot k)^2>0\). เลือก normalization \(-u\cdot k=1\) ที่จุดตัดได้. ถ้าแหล่งอื่นแต่ละตัวผ่าน NEC ไม่มีเทอมลบชดเชย. การย้าย \(H_\epsilon\) ไม่ช่วยตราบใดที่ยังตัดแกนและคงสมมติฐานเหล่านี้; การเปลี่ยนชนิดของขอบฟ้าไม่อยู่ในผลนี้. การ boost ที่ rapidity จำกัดไม่ทำให้ contraction เป็นศูนย์: ในกรอบที่ \(k=\omega(e_0+e_1)\) และ \(u=\cosh\chi\,e_0+\sinh\chi\,e_1\), ได้ \((\rho+p)\omega^2e^{-2\chi}>0\). ค่า float ที่ underflow ไม่ใช่การอิ่มตัวเชิงฟิสิกส์.
- **แสงอย่างเดียวไม่แก้การข้าม:** สำหรับ transverse positive null-dust carrier \(T_{ab}=\varepsilon\ell_a\ell_b\), \(T(k,k)=\varepsilon(k\cdot\ell)^2>0\) ถ้า \(\varepsilon>0\) และ \(\ell\) ไม่ขนาน \(k\). จึงมีข้อขัดแย้งเดียวกันสำหรับ pulse ที่ตัดจริงใน geometric-optics matter model. ไม่ฝืนสรุปว่า Maxwell ทุก perturbation มี \(T_{kk}>0\); field ที่ aligned อิ่มตัวได้.

ผลนี้ไม่บอกว่า backreaction ทำให้ horizon หาย กลายเป็น singular หรือเปลี่ยนชนิด และไม่ห้ามทุกวิธีสร้างสถานีหลัง \(H\). การใช้ negative-stress correction ต้อง derive, ไม่ใช่พจน์ปรับเอง; [Kay–Radzikowski–Wald](https://arxiv.org/abs/gr-qc/9603012v2) ไม่ยอมให้ใช้ Hadamard point splitting แบบเดิมที่ base points ของ fixed compact horizon. ทุก Hopf generator ใน comparator นี้ปิด จึงทุกจุดขอบฟ้าเป็น base point; นี่ไม่ใช่พยากรณ์ว่า stress จากด้านก่อนขอบฟ้าลู่ออกในทุกสถานะ.

**เป้าหมายปฏิบัติการที่ยังไม่ผ่าน:** ต้องมีสถานีและตัวปล่อย finite ที่ทำงานในคำตอบเดียวกัน, กฎ continuation เดียวกันทั้งสองค่าบิต, ไม่มี incoming/boundary data ที่ตั้งตามบิต, และอ่านการกระจายผลทุกครั้งรวม no-click ที่ \(\tau_R<\tau_S\). Test mirror บนพื้นหลังและการสลับเครื่องหมายใน Eddington–Finkelstein chart ไม่ใช่การทดลองควบคุมบิต. ข้อขัดแย้งข้างต้นคัดทางพาสถานี ordinary ข้าม compact horizon ออก โดยยังไม่ตัดกรณี \(\mathcal S\) ไม่ compact และ horizon ไม่ compactly generated, หรือการทดสอบ fully post-horizon ด้วยกฎสนามที่ตรวจสอบได้.

[ผลเชิงตัวเลขและการทดสอบ](../../research-mission/late-scalar-stress-verification/VERIFICATION.txt) · [ข้อมูล](../../research-mission/late-scalar-stress-verification/results.json) · [ที่มาสมการและงานที่เกี่ยวข้อง](../../research-mission/late-scalar-stress-verification/COMPACT_HORIZON_SOURCES.md).
