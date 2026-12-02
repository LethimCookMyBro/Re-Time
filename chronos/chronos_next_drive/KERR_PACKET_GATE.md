# Kerr: สถานีเดิม, ขอบฟ้าสองแขนง และนอร์มพัลส์

**ผล:** ในส่วนต่อ Kerr แบบ exact ที่เลือกไว้ สร้างเส้นสถานีและผู้ส่งสารแบบ future timelike ถึงเหตุการณ์เดิมบนสถานีก่อนจุดส่งได้ทั้งสองแขนง (\(\tau_R-\tau_S=-12.5033808913\,M\) เมื่อ \(a/M=0.8\)). อีกผลหนึ่ง: พัลส์สเกลาร์ **strict-band** จากขอบฟ้าชั้นนอกที่มีนอร์มไม่ถ่วงน้ำหนักจำกัด มีนอร์มฟลักซ์ที่วัดตาม proper time ไม่จำกัดเมื่อเข้าใกล้ขอบฟ้าชั้นในทั้งสองแขนงของ Kerr นิรันดร์ สำหรับข้อมูลและโหมดที่ระบุ ไม่ได้พิสูจน์ว่า one-ended collapse เลือกส่วนต่อนี้ หรือว่าฟลักซ์ไม่จำกัดสำหรับสัญญาณ retarded ทุกแบบ

**หน่วยและเหตุการณ์:** \(G=c=M=1\); \(M\) ในผล proper time แทน \(GM_{\rm BH}/c^3\) เมื่อคืนหน่วย ทั้ง \(R,S\) อยู่บนเส้นโลกหลังสถานีหยุดที่ \(r<0\) ไม่ใช่ภายนอกเดิม \(\tau\) เป็นค่าจากนาฬิกาเดียวกัน ไม่ลบเวลาพิกัดของคนละเส้นโลก เหตุการณ์ \(R\ll S\) ตามเส้นสถานี และผู้ส่งสารเดิน \(S\ll R\); การประกอบจึงเป็น CTC ใน metric ที่เลือก ไม่ใช่คำอ้างว่าส่งข้อมูลจริงจากโลกภายนอก

## 1. สองแขนงของขอบฟ้าและตัวอย่างที่ผ่านดิสก์ Kerr

ให้ \(S=r^2+a^2,\;\Sigma=r^2+a^2\cos^2\theta,\;\Delta=(r-r_+)(r-r_-),\;r_\pm=1\pm\sqrt{1-a^2}\). จากสมการ Carter สำหรับมวลพักหนึ่งหน่วย
\[
P=ES-aL_z,\quad {\cal R}=P^2-\Delta[r^2+(L_z-aE)^2+Q],\quad
\Theta=Q+\cos^2\theta[a^2(E^2-1)-L_z^2/\sin^2\theta].
\]
\(E,L_z,Q\) คงที่เฉพาะช่วง geodesic; \(\Sigma\dot r=-\sqrt{\cal R}\) สำหรับ infall. ที่ \(r=0\), \({\cal R}(0)=-a^2Q\). การตัดดิสก์นอกวงแหวนต้อง \(Q<0\): ถ้า \(Q=0\) พจน์แรกที่ไม่เป็นศูนย์คือ \(2(L_z-aE)^2r\) หรือ \(-a^2r^2\) ถ้า \(L_z=aE\), จึงผ่านสู่ \(r<0\) ไม่ได้. \(\Theta\ge0\) และ \(E>0,Q<0\) บังคับ \(E>1,|L_z|<a\sqrt{E^2-1}<aE\) (บนแกนใช้ \(L_z=0\)); ดังนั้น \(P>0\).

กำหนด \(r_*'=S/\Delta\), \(v=t+r_*,u=t-r_*\), และ \(\kappa_-=(r_+-r_-)/(2S_-)>0\). เมื่อ \(r\downarrow r_-\), \(r_*\to+\infty\). โดยตรง
\[
\Sigma\dot v=a(L_z-aE\sin^2\theta)+S(P-\sqrt{\cal R})/\Delta,\qquad
\Sigma\dot u=a(L_z-aE\sin^2\theta)+S(P+\sqrt{\cal R})/\Delta.
\]
สำหรับ \(P_-\ne0\), \(P_->0\) ให้ \(v\) จำกัดและ \(u\to-\infty\); \(P_-<0\) ให้ \(u\) จำกัดและ \(v\to+\infty\). ไม่รวมกรณีวิกฤต \(P_-=0\). หาก \(s=\tau_h-\tau\), การข้ามแบบ transverse ให้ \(\dot v\sim1/(\kappa_-s)\) ในแขนง \(v\to\infty\) หรือ \(-\dot u\sim1/(\kappa_-s)\) ในแขนง \(v\) จำกัด. ชื่อแขนงในงานนี้อิง \(u,v\) ไม่อิงคำว่า ingoing/outgoing.

- **Finite \(u\):** เมื่อ \(a=.8,E=1,L_z=2,Q=0,\theta=\pi/2\), \({\cal R}=2r[(r-1)^2+.44]>0\) เมื่อ \(r>0\), \(P_+=1.6,P_-=-.8\). โค้ดสลับแผนภูมิ horizon-regular ที่ \(r=.85\) และจับหลัง CH ที่ \(r=.25\); \(u_{\rm CH}=4.84700461401\) ในการตั้งจุดเริ่มของ replay. ถ้าปล่อย geodesic เดิมถึงศูนย์จะชน ring. ตัวควบคุมทดสอบเบรก เอียง \(\theta\) ไป \(\pi/3\) แล้วผ่านดิสก์ที่ \(\Sigma>0\) ก่อนกลับสู่ระนาบศูนย์สูตร; ความเร่งสูงสุดที่ sample \(1016.15673/M\), ไม่ใช่ขอบบนทั่วเส้น และไม่ใช่การประเมินการรอดของเครื่องจริง.
- **Finite \(v\), geodesic:** ตั้ง \(\theta=1.35,E=8,L_z=a\sqrt{E^2-1}\sin^2\theta,Q=-a^2(E^2-1)\cos^4\theta\). ได้ \(\Theta=\partial_\theta\Theta=0\). พหุนาม \({\cal R}=(E^2-1)r^4+2r^3+[a^2(E^2-1)-L_z^2-Q]r^2+2[(L_z-aE)^2+Q]r-a^2Q\) มีสัมประสิทธิ์ไม่ติดลบเมื่อแทนข้อมูลนี้ และพจน์คงที่เป็นบวก. สำหรับ \(-.2\le r\le0\), ทิ้งพจน์กำลังคู่ที่เป็นบวกยกเว้นค่าคงที่ และ bound สองพจน์กำลังคี่ ได้ \(\mathcal R\ge0.03012662\) (ปัดลง). ที่ปลาย \(r=-.2\), \(g_{\phi\phi}=-2.63467392745\). ตัวอย่างนี้ตรวจการเข้าถึงบริเวณ ไม่ใช่การจอดสถานีหรือการส่งบิต.
- **Finite \(v\), สถานีควบคุม (algebraic control):** ในแผนภูมิ ingoing Kerr ที่ \(\theta=\pi/3,\tilde\phi\) คงที่ ใช้ \(X=.1\partial_v-\partial_r\) จาก \(r=2\) ถึง \(-.2\). เพราะ \(g_{vr}=1,\;g_{rr}=0,\;g_{vv}=-1+2r/(r^2+.16)\le1.5\), จึง \(g(X,X)\le-.185\); \(-\partial_r\) เป็น principal null ที่ future และ \(g(X,-\partial_r)=-.1\). ที่ \(r=-.2\) ใช้ \(\partial_v+.2\partial_\theta\) จนถึง \(\pi/2\), มี \(g_{vv}\le-3,\;\Sigma\le.2\), แล้วจอดด้วย \(\partial_v\) ซึ่งเป็น future ในบล็อกนั้น. ช่วงต่อทุกช่วงมี strict timelike margin จึงทำมุมให้เรียบภายใน future cone และคงช่วงปลายคงที่ได้. เส้นนี้ไม่ต้องผ่านแขนง \(v\to+\infty\), แต่ยังอยู่ในส่วนต่อที่กำหนดเอง.

ใน \(\Delta>0\) นิยาม \(C=S\partial_t+a\partial_\phi\) มี \(g(C,C)=-\Sigma\Delta,\;g(C,\partial_t)=-\Delta\), และสำหรับ geodesic \(g(U,C)=-P\). เครื่องหมายที่ขอบจึงกำหนดว่า \(-C\) future ในบล็อก finite \(u\) และ \(+C\) future ในบล็อก finite \(v\). ที่ \(r=-.2,\theta=\pi/2\), \(g_{tt}=-11,g_{t\phi}=8,g_{\phi\phi}=-5.72\). เลือก \(K=.6\partial_t+\partial_\phi\) ในแขนง finite \(u\) และ \(-K\) ในแขนง finite \(v\); ทั้งคู่ \(g(K,K)=-.08\) และ inner product กับทิศสถานีมีเครื่องหมายลบ (\(-1.4\) ก่อน normalize). หนึ่งรอบ azimuth กลับจุด spatial เดิม ให้ courier proper duration \(2\pi\sqrt{.08}\) บวก ขณะที่เวลานาฬิกาสถานีเปลี่ยน \(-2\pi(.6)\sqrt{11}\). ไม่มีการ identify เวลาและไม่ได้อนุมานจาก \(g_{\phi\phi}<0\) อย่างเดียว. เทียบ [Carter](https://doi.org/10.1103/PhysRev.174.1559) และ [Bakun et al.](https://doi.org/10.1088/1361-6382/ad9797); นี่เป็น control ของโครงการ ไม่ใช่ CTC ชนิดใหม่.

## 2. ฟลักซ์บนเรขาคณิตเดิม: ไม่ใส่พจน์ backreaction สมมติ

แยก massless minimally coupled scalar จริง โดย \(m=\ell=0\) รับข้อมูลลักษณะคลื่นจากขอบฟ้าขวาของ Kerr นิรันดร์เท่านั้น. ให้ \(A_{00}\) เป็น eigenvalue ของ \(-\Delta_{S^2}-(a\omega)^2\cos^2\theta\); mode พื้นฐานเลือก normalized และบวกทุก \(\theta\). กำหนด \(\Lambda=A_{00}+a^2\omega^2,\;Y=\sqrt{S}R_\omega\) แล้ว
\[
(\Delta R'_\omega)' + [\omega^2 S^2/\Delta-\Lambda]R_\omega=0,\qquad
Y''_{r_*}+(\omega^2-V)Y=0,\quad V=\Delta\Lambda/S^2+(\sqrt S)''_{r_*}/\sqrt S.
\]
โค้ดอินทิเกรตใน \(z=\log((r_+-r)/(r-r_-))\), \(dr_*/dz=S/(r_+-r_-)\). ตั้ง normalization \(R_\omega\sim e^{-i\omega r_*}\) ที่ขอบนอก; ที่ขอบใน \(R_\omega\sim T e^{-i\omega r_*}+B e^{+i\omega r_*}\). Wronskian ให้ \(S_-(|T|^2-|B|^2)=S_+\); \(T\ne0\). ที่ \(\omega=0\), โหมดปกติเป็นค่าคงที่หนึ่ง; เทียบค่าคงที่กับ \(\omega\)-linear term ที่มี \(\Delta\partial_r R_1=-iS_+\) ให้ \(T_0+B_0=1,\;T_0-B_0=S_+/S_-\). ศักย์ปลายทั้งสองสลายแบบ exponential; การต่อ Jost ที่ fixed subextremal spin ให้สัมประสิทธิ์ analytic ใน \(\omega\) บนแกนจริงบวก และ finite zero-frequency limit ในกรณี constant resonance นี้. ดังนั้น \(B_0\ne0\) และ \(B\) ไม่เป็นศูนย์ตลอดแถบเปิดใด. เทียบ [DSR](https://doi.org/10.1007/s00220-016-2771-z), [Luk–Sbierski 2016](https://doi.org/10.1016/j.jfa.2016.06.013).

ให้ \(h_T(v)=2\operatorname{Re}\int(-i\omega) W(\omega)T(\omega)S_\omega(\theta_h)e^{-i\omega v}d\omega\) โดย \(W\) เป็น smooth bump ที่รองรับใน \([.035,.12]/M\). แทน \(T,v\) ด้วย \(B,u\) สำหรับแขนงกลับ. ทั้งสอง \(h\) เป็น Schwartz, ไม่เป็นศูนย์, และมี compact spectrum. ตัวคูณ Frobenius เป็น \(1+O(s)\), อนุพันธ์ตาม \(r\) มีขอบเขตสม่ำเสมอบนแถบ (ห่างจาก \(\omega=0\)); การเคลื่อนของ \(\theta-\theta_h=O(s)\) และพิกัดของคลื่นอีกชุดมีอนุพันธ์จำกัด. จึง \(U\Phi=\dot v\,h_T(v)+O(1)\) หรือ \(U\Phi=\dot u\,h_B(u)+O(1)\) ตามแขนง. ใช้กับเส้น timelike transverse ในแผนภูมิสม่ำเสมอเท่านั้น; ไม่ประมาณ stress ด้วยค่า metric perturbation.

**เหตุผลที่ cutoff ไม่ใช่หลักฐานการลู่ออกเพียงอย่างเดียว:** ถ้า \(h\ne0\) และ \(\int_0^\infty e^{\kappa x}|h(x)|^2dx<\infty\) สำหรับ \(\kappa>0\), Fourier–Laplace transform \(\int_{\mathbb R}h(x)e^{-i\zeta x}dx\) analytic ใน \(0<\operatorname{Im}\zeta<\kappa/2\) (Cauchy–Schwarz บนหางบวก; exponential decay factor บนหางลบ) ต่อเนื่องถึงแกนจริงเพราะ \(h\) Schwartz และมี weighted bound ที่สมมติ. ค่าบน real open interval นอก spectrum เป็นศูนย์; Schwarz reflection และ identity theorem บังคับให้ transform เป็นศูนย์ทั้ง strip ซึ่งขัดกับ \(h\ne0\). ใช้ \(x=v\) หรือ \(x=-u\), และ \(d\tau\propto e^{-\kappa_-x}dx\) ในความหมาย leading asymptotics. สำหรับ field จริง \(T(U,U)=[(U\Phi)^2+|\nabla_{\perp U}\Phi|^2]/2\ge(U\Phi)^2/2\); \((A+B)^2\ge A^2/2-B^2\) ให้ \(\int^{\tau_h}T(U,U)d\tau=\infty\) สำหรับ packet นี้. กรอบตรวจแบบทดสอบกว้างขึ้นเป็น aperture เล็กที่ประกอบด้วย test observers transverse: แต่ละเส้นพบโหมดพื้นฐานไม่เป็นศูนย์ และ integral บวกจึงไม่ถูกลบด้วยการเฉลี่ยบนฉลากเส้น; ไม่ได้จำลองตัวรับเป็นวัตถุหรือยืนยันผลการดูดกลืน. \(\int s|U\Phi|^2d\tau\) ยังมีขอบเขตสำหรับ packet นี้จาก unweighted norm; ไม่ได้บอกขนาด tidal tensor, Jacobi strain หรือ geometry หลัง backreaction.

## 3. ผลตรวจซ้ำและเกณฑ์เลื่อนขั้น

| \(a\) | \(T_0\) analytic | Wronskian max error ที่ sampling | fine-minus-reference \(T\) max |
|---:|---:|---:|---:|
| .8 | 2.50000000 | \(6.04\cdot10^{-14}\) | \(1.177\cdot10^{-9}\) |
| .98 | 1.24843553 | \(1.628\cdot10^{-12}\) | \(6.869\cdot10^{-10}\) |
| .998 | 1.06747957 | \(7.994\cdot10^{-10}\) | \(1.399\cdot10^{-7}\) |

ที่ \(a=.8\), อัตราส่วน squared spectral derivative norm ของ radial transmission = 5.84413629065 (ไม่ใช่พลังงานสกัดออกไปที่อนันต์); ณ cutoff \(240M\), \(\log_{10}\int e^{\kappa_-v}|h_T|^2dv=71.0783820752\), unweighted \(=0.0047369720612\). reflected cutoff \(u=-240M\) ให้ log-weighted \(70.360999457\). ค่าขึ้นกับ normalization และ cutoff; การลู่ออกข้างต้นไม่อิง fit. \(V=-e^{-\kappa_-v}/\kappa_-\) เป็นพิกัด transverse สม่ำเสมอ ไม่ใช่ affine parameter ที่กำหนดทั่ว spacetime.

**สิ่งที่แยกได้:** DSR §5.2 Theorem 2 ให้ one-sided scalar data ชั้นหนึ่งที่เรียบถึง finite-\(v\) (ออกจาก bifurcation) แต่ไม่ \(H^1_{\rm loc}\) บนอีกแขนง; §7.1 แสดงข้อมูลเรียบรองรับจำกัดสำหรับปัญหาที่ระบุ. ไม่ให้ส่วนต่อหนึ่งเดียวข้ามขอบ. [Ma–Zhang v2](https://arxiv.org/abs/2208.08702v2) ให้ Price coefficients แยกสองปลายสำหรับข้อมูลสองปลาย ไม่สมมติความไม่เป็นศูนย์ฝั่งตรงข้ามใน collapse ปลายเดียว. [Marolf–Ori](https://doi.org/10.1103/PhysRevD.86.124026) §III.B.3 ศึกษา late-infall shock ไม่ขัดกับ control finite-\(v\) early launch. [Dafermos–Luk](https://doi.org/10.4007/annals.2025.202.2.1) ให้การต่อ \(C^0\) ไม่ใช่ความราบเรียบที่ต้องใช้กับสัญญาณและสถานี. [Luk–Sbierski 2026](https://arxiv.org/abs/2604.04877) และ [Gurriaran 2026](https://arxiv.org/abs/2603.17911v2) เป็น preprints ภายใต้สมมติฐาน nonlinear Price tails/บริเวณที่ระบุ ไม่ใช่บทห้ามทุกแขนง. [Kehle–Unger](https://arxiv.org/abs/2304.08455) มี collapse หนึ่งปลายที่ให้ Kerr exterior ในกรณีสปินต่ำ ไม่เลือกแกน Kerr.

Strict spectral cutoff มี precursor: สำหรับผลต่างบิตที่ spectrum compact ฟังก์ชันคลื่นเป็น entire; หากผลต่างเป็นศูนย์บนช่วงก่อนปล่อยจริง จะเป็นศูนย์ทั้งหมด. ไม่ใช้พัลส์นี้เป็น intervention บิต. **ด่านถัดไป** ใช้ข้อมูลการยุบตัวหนึ่งปลายที่แก้ constraints, แหล่งกำเนิด retarded มีเวลาจำกัด, และไม่มี Kerr extension ที่แปะไว้ก่อน; ตรวจ finite-\(v\) tube ที่ finite \(v_{\rm EH}\), counterstreaming, parallel-frame tides, และฟลักซ์ใน proper time. แยก physical break ออกจาก ปัญหาเลือกส่วนต่อ: ถ้าถึงขอบ MGHD ให้บันทึกว่าการวิวัฒนาการไปต่อยังไม่กำหนด (ไม่ใช่ proof ของ collapse หรือ proof ว่ามี CTC). วง send–receive จริงเกิดไม่ได้ทั้งหมดใน MGHD ที่ globally hyperbolic. แม้ข้าม finite-\(v\) ได้ ต้องมีส่วนต่อที่มีเหตุผลทางพลวัตและการทดลองคู่ 0/1 ที่มี prep เดิมและ no-drive control จึงวัด \(\Delta P(Y_R=1\mid\mathrm{do}(b))\) ได้. ถ้าสถานีอยู่ภายนอกและเข้าถึง \(\mathscr I^+\) เดิม การกลับจากด้านใน event horizon จริงขัดกับนิยามแยกต่างหาก.

[ผลคำนวณ](../../research-mission/kerr-packet-verification/results.json) · [หลักฐานการตรวจซ้ำ](../../research-mission/kerr-packet-verification/VERIFICATION.txt) · [บันทึกแหล่งหลัก](../../research-mission/kerr-packet-verification/PRIMARY_SOURCES.md) · [LLM Council](../../research-mission/kerr-packet-verification/COUNCIL.md) · [คลัง PDF](../../PAPER/kerr-packet/MANIFEST.json)
