# CHRONOS-X · จากฟลักซ์ติดลบชั่วคราวถึงนาฬิกาของตัวรับจริงในตัวเทียบทรงกลม

**ผล:** เมื่อนำ waveform จาก [FGM stiffness](FGM_STIFFNESS_RESPONSE.md) ไปเป็นแหล่ง null stress ใน RN–Vaidya แบบประจุคงที่ ตัวรับนิ่งทั้งสองจุดที่อยู่ทันก่อนฟลักซ์ชดเชย **บันทึกว่ารังสีมาถึงช้าลง** เมื่อเทียบกับไม่ขับ. ที่จุดหนึ่งรังสีมาถึงเร็วขึ้นตามพิกัด แต่ช้าลงเมื่อนับ proper time ของตัวรับ. ตัวรับด้านนอกที่ \(R=2.10M\) มาถึงหลังทั้งพัลส์และช้าลง \(6.66258\times10^{-4}M\) บนนาฬิกาของมัน. เป็นการทดสอบปลายรับจำกัดในเมตริกที่แก้สมการ ไม่ใช่การเดินทางไปกลับใน FGM.

## 1. ตัวเทียบมีแหล่งที่อนุรักษ์ แต่ยังไม่ใช่สสารหรือเรขาคณิต FGM เต็มรูป

ใช้ \(G=c_{\rm light}=1\) ใน integration และวัดความยาว/เวลาด้วย \(M=1\). ในสูตรนำ \(G\) กลับเขียนคัปปลิงตาม \(\eta=Gc_\mathrm{ws}/M^2\). [FGM §3](https://arxiv.org/html/1908.03273v2#S3) ให้ RN approximation ที่ปากและ affine Kruskal normalization; งานนั้นไม่ได้แก้เวลาเดินของตัวรับจำกัดใน perturbation ที่ขับ. ใน exterior ฝั่งรับ ให้ \(a=t_B+r_*\) เป็น **advanced** physical EF time ของฝั่งนั้น; \(U=Lx=\kappa^{-1}e^{\kappa a}\), \(x=e^{\kappa(a-a_c)}\), \(a_c=\kappa^{-1}\ln(\kappa L)\), และ \(q=4\arctan x\). ป้าย \(v_{\rm out}\) ของ transit calculation ไม่ใช่ \(a\). เมื่อเลื่อน origin ของ \(a\), ต้องเลื่อน \(a_c\) พร้อมกัน; \(x\) ไม่เปลี่ยน. **ไม่ได้ต่อ \(U<0\) เข้ากับ chart นี้.**

ฉาย stress ของสตริงทั้งสองสาขาเป็น spherical signed null dust โดยใช้ \(\delta_A=1/(4\pi r^2)\), เก็บเฉพาะ chirality ที่ข้ามรังสีตรวจ. ให้ \(t_0=-1/(64\pi)\) ต่อ central charge หนึ่งหน่วยเป็น baseline ของ **affine-lifted** horizon profile หลังรวม common Weyl term ไม่ใช่ค่า cylinder vacuum \( -1/(48\pi)\) โดยตรง. เรียกผลอันดับสองของ pump ว่า \(t_2(q)\). สำหรับ fixed-\(Q\) ingoing Vaidya:
\[
 ds^2=-f(a,r)da^2+2\,da\,dr+r^2d\Omega^2,\quad
 f=1-\frac{2m(a)}r+\frac{Q^2}{r^2},\qquad
 T_{aa}^{\mathrm{dust}}=\frac{\partial_a m}{4\pi G r^2}.
\]
Coulomb Maxwell กับ signed neutral dust นี้เป็นคำตอบ Einstein–Maxwell แบบทรงกลม exact สำหรับ \(m(a)\) ที่กำหนด. \(-\nabla a=-\partial_r\) เป็น null geodesic แบบ affine; factor \(1/r^2\) ทำให้ \(\nabla T_\mathrm{dust}=0\) ใน chart. [Chatterjee–Ganguli–Virmani, Eqs. (2.4)–(2.9)](https://doi.org/10.1007/s10714-016-2089-3) ใช้สมการแหล่ง Vaidya; ที่นี่จงใจใช้ **signed** profile ไม่อ้างว่าฝุ่นลบเป็นสสารคลาสสิกที่ผ่าน energy condition. การอนุรักษ์ของ null-dust extension ไม่ได้พิสูจน์ว่า controller worldsheet ที่เดิมกำหนดจากภายนอกส่ง stress นี้ได้ และไม่มี angular momentum modes/actual string support หรือ quantum self-consistency ในตัวเทียบ.

มวลที่ใช้ตาม tensor transformation \(T_{aa}=(\kappa U)^2T_{UU}\):
\[
 \frac{dm}{dx}
 =G c_{\rm ws}\kappa\,\frac{16x}{(1+x^2)^2}(t_0+\epsilon^2 t_2),\quad
 A(q)=\int_0^q4\cos^2(s/4)t_2(s)ds,\quad B(q)=\int_0^q2\sin(s/2)t_2(s)ds .
\]
จึงได้ \(m_0-M=-Gc_\mathrm{ws}\kappa\,x^2/[8\pi(1+x^2)]\), \(m_+-m_0=Gc_\mathrm{ws}\kappa\epsilon^2B\). \(A=LF\) จากการทดลองก่อน; **มวล** ถูกขับด้วยโมเมนต์ \(B\), ไม่ใช่ \(A\). Signed mass history มาจาก boundary data เดียวบน receiving-side chart ไม่ใช่คำสั่ง ณ ตัวรับ.

## 2. ตั้งตัวรับและอ่าน proper time

ตั้ง \(Q=.8M,r_+=1.6M\) และ \(\kappa=(r_+-r_-)/(2r_+^2)\). ให้ \(D=Gc_\mathrm{ws}/r_+\); ที่ \(x_i=10^{-4}\) ใช้รังสีออก **เหตุการณ์เดียวกันก่อน pulse**:
\[
 y_i=r_i-r_+=D x_i[\gamma+\arctan(x_i)/(8\pi)],\qquad \gamma=1/32.
\]
นี่คือข้อมูลขาออกมีอยู่แล้ว สเกล \(\gamma\) เป็น common initial outgoing slope ไม่ได้ derive จากการผ่านปากซ้าย. ไม่สลับ Vaidya กับ RN ย้อนหลังจาก terminal event horizon. ข้อมูลก่อนเริ่ม drive ตรงกันทั้งรังสีและนาฬิกา.

ใช้ \(p=\ln x\) และ \(y=r-r_+\). ระบบ exact สำหรับ radial null และตัวรับที่ตรึง areal radius \(R\):
\[
 \frac{dy}{dp}=\frac{1}{2\kappa}\left[\frac{y(y+r_+-r_-)}{(r_++y)^2}-
                                  \frac{2(m-M)}{r_++y}\right],\qquad
 \frac{d\tau_R}{dp}=\frac{\sqrt{f(a,R)}}{\kappa},\quad \tau_R(p_i)=0 .
\]
ตรวจ timelike \(f(a,R)>0\). หา **เหตุการณ์ตัด \(y=R-r_+\)** ด้วย root, ไม่เปรียบเทียบปลายช่วงเดียวกันโดยไม่ตรวจการมาถึง. \(R\) นิยามจากพื้นที่ทรงกลม; \(\tau_R\) เป็น line integral ของเมตริกและยึดเหตุการณ์ร่วม ไม่ขึ้นกับการเปลี่ยนชื่อพิกัดของแต่ละสาขา. Finite-slab chart นี้มี time function \(a-\chi r\) สำหรับค่าบวก \(\chi\) เล็กพอ; \((\nabla (a-\chi r))^2=-2\chi+\chi^2 f<0\). การมาถึงเร็ว/ช้าเทียบสาขาไม่ใช่การกลับก่อนส่ง.

ก่อนทดสอบผล proper-time ใช้รัศมีดังนี้: จุดใกล้ 1 คือ baseline ray ที่ตำแหน่ง cut เดิม \(q=1.025\) ใน near limit; จุดใกล้ 2 คือ diagnostic ของบริเวณที่มี outward displacement แถว \(q=1.10\), ตั้ง \(R-r_+=.01190D\) เท่ากันทั้งสองสาขา. ทั้งสอง radius **ย่อเมื่อปรับ coupling** ไม่ใช่ตัวรับ macroscopic. จุดนอก \(R=2.10M\) เป็น radii คงเดิมใน coupling scan. ที่ \(\eta=10^{-8},\epsilon=.005\):

| ตัวรับ | \(R-r_+\) / \(M\) | \(q_\mathrm{driven}\) | \(\Delta a/M\) | \(\Delta\tau_R/M\) |
|---|---:|---:|---:|---:|
| ใกล้ 1 | \(6.78702\times10^{-11}\) | 1.025110 | \(+4.78329\times10^{-4}\) | \(+1.99552\times10^{-9}\) |
| ใกล้ 2 | \(7.43750\times10^{-11}\) | 1.099666 | \(-1.03250\times10^{-4}\) | \(+1.65563\times10^{-10}\) |
| นอก | .50 | \(2\pi-3.79\times10^{-9}\) | \(+1.51758\times10^{-3}\) | \(+6.66258\times10^{-4}\) |

ผลต่างทั้งหมดคือ driven–baseline. เมื่อใช้ lapse ของ seed คูณ \(\Delta a\) ที่ตัวรับใกล้ 2 จะคิดว่าเร็วขึ้นราว \(6.10\times10^{-10}M\); **proper-clock correction \(+7.75\times10^{-10}M\)** เมื่อเทียบ seed-rate approximation กลับเครื่องหมาย. ตัวควบคุมปิด pump ให้ zero difference และข้อมูลก่อน \(q=.6\) ตรงกัน. เพิ่มกริด waveform 4,096→8,192→16,384 และลด step ใน \(\ln x\) .02→.01→.005: ผล proper time จุดนอก \(6.66245935,6.66256859,6.66258457\) ในหน่วย \(10^{-4}M\). ที่ \(\eta=10^{-6}\) ถึง \(10^{-10}\) จุดนอกยังเป็น delay. จุดใกล้ 2 ก็รักษา proper delay \(1.64679,1.65395,1.65563\) ในหน่วย \(10^{-10}M\) ตามการเพิ่มความละเอียดชุดเดียวกัน. เป็น convergence checks ไม่ใช่ rigorous continuum error bound.

## 3. ทำไม negative prefix ไม่กำหนดเวลามาถึง

สำหรับ fixed subextremal RN, \(|y|\ll r_+-r_-\) และ weak \(\eta\). เขียน \(b(x)=x^2/[8\pi(1+x^2)]\), \(Y(x)=x[\gamma+\arctan x/(8\pi)]\). Linear near-horizon equations ให้
\[
 y_0=DY,\qquad \delta y=D\epsilon^2[B-xA]=-D\epsilon^2\int_0^x A(z)dz,\qquad
 \delta y_x=-D\epsilon^2 A(x).
\]
เทอม \(B-xA\) มาจากการอินทิเกรต constraint/สมการรังสีโดยคงข้อมูลตั้งต้น ไม่ใช่ใช้ ANE หาเลื่อนเวลาโดยตรง. ที่ \(q=1.025\), \(A=-5.36857\) ให้ **slope** สูงขึ้น แต่ \(B-xA=-.06032\) ให้รังสียังอยู่ด้านในเทียบ baseline. มี outward displacement ในกริดแถว \(1.07417<q<1.14819\); ไม่ได้หมายความว่าตัวรับอ่านเร็วขึ้น.

สำหรับตำแหน่งใกล้ \(R-r_+=Dk\), ให้ \(k=Y(x_R)\) บน baseline และ \(x_i\) อยู่ก่อน support. การเลื่อนจุดตัดใช้ \(x_R Y'(x_R)=k+b(x_R)\). รวม proper-clock correction ไว้ด้วย:
\[
 \frac{\kappa\,\delta\tau_R}{\epsilon^2\sqrt{2\kappa D}}\simeq
 \frac{x_R A_R-B_R}{\sqrt{k+b(x_R)}}-\frac12
       \int_{x_i}^{x_R}\frac{B(z)\,dz}{z\sqrt{k+b(z)}} .
\]
บนกริด 1,956 จุดช่วง \(q\in[.65,1.4]\) สำหรับ \(\gamma=0,1/32,1/16\) ไม่พบ \(\delta\tau_R\) ที่ลบเกิน tolerance ของสัมประสิทธิ์ \(10^{-9}\). จาก 194 จุดที่ displacement ออกในแต่ละกริด ค่าน้อยที่สุดของสัมประสิทธิ์ proper delay คือ .00430, .02371, .02230 ตามลำดับ. เป็นผลจาก waveform ที่เลือก ไม่ได้พิสูจน์ว่าทุก pump หรือทุกเส้นทางรับทำไม่ได้.

ที่รากแรกที่ \(A\) กลับเป็นศูนย์หลัง minimum, \(q\simeq1.109807\), รังสี driven สูงกว่า \(r_+\) ประมาณ \(7.5277\times10^{-11}M\); ถึงปลาย support \(q=1.4\) ยังเพียง \(1.0304\times10^{-10}M\). ทั้งสองสาขาเพิ่ม \(r\) ในช่วงนี้เพราะมวลรวมใน fixture ต่ำกว่า seed และ \(y>0\). สำหรับ \(q\) ใน compact window นี้, \(y=O(D)\), จึงไม่มีเครื่องรับ \(R-r_+>0\) คงที่ที่ยังรับก่อนชดเชยเมื่อ \(\eta\to0\) ที่ \(\kappa>0\) คงที่. นี่เป็น **areal band**; radial proper distance ใน static seed คือ \(\ell=2M\operatorname{asinh}\sqrt{(R-r_+)/(r_+-r_-)}+\sqrt{(R-r_+)(R-r_-)}\), ซึ่งเป็น \(O(\sqrt D)\) ไม่ใช่ \(O(D)\).

ช่วง \(1\ll x\ll 1/\eta\), slope ของ \(y_0/D\) เป็น \(\gamma+1/16\), ของ driven ลดลง \(\epsilon^2 A_\infty\). ต่อย่าน overlap เข้ากับปลาย static RN ที่มวลต่างกัน \(O(\eta)\) ให้ลิมิตของ fixed-\(R\) advanced-time difference:
\[
 \Delta a_{\rm late}\to\frac1\kappa
 \ln\!\frac{\gamma+1/16}{\gamma+1/16-\epsilon^2 A_\infty}
 =+0.0015175836M .
\]
เมื่อ \(A_\infty>0\) delay ยังเหลือในลิมิตนี้ เพราะทั้งสอง flight times มี \(\ln(1/\eta)\) แต่ near-horizon slope ต่างกันเป็นสัดส่วน. \(\Delta\tau_R\) เข้าใกล้ \(\sqrt{f_0(R)}\,\Delta a_{\rm late}\). Cross-review ชี้ว่าการคงผลในลิมิตนี้อาศัย **ขยับรัศมีปล่อย** ตาม \(\eta\), แม้ตัวรับตรึง. เมื่อตรึงเหตุการณ์และทิศปล่อย (radial outward) ที่ \(r_i-r_+=10^{-6}M,x_i=10^{-4}\) แล้วคง \(R=2.10M\), ได้ \(\Delta\tau_R=3.8490\times10^{-9},3.8492\times10^{-10},3.8462\times10^{-11}M\) ที่ \(\eta=10^{-6},10^{-7},10^{-8}\). ผลหายเชิงเส้นใน family นี้ ไม่ใช่ finite delay ขนาดเดิมสำหรับเครื่องส่งตรึง. ถ้าเข้าใกล้ extremal พร้อมลด \(\eta\), เงื่อนไข \(D\ll r_+-r_-\), \(|m-M|\ll M-|Q|\) สามารถพัง จึง **ห้าม extrapolate bound นี้ไป \(\kappa\to0\)**.

## 4. ขนาดวงรับกับเครื่องค้ำ: Israel bound ที่แยกจากการเดินแสง

สำหรับ receiver ที่จะทำเป็น **ชั้นทรงกลมเป็นกลางนิ่งโดยไม่ใช้แรงค้ำภายนอก** ใน common static RN prelude, ให้ \(M_{\rm out}>M_{\rm in}=M\), \(Q\) เท่ากัน, normal orientation แบบดาวปกติ และ \(\alpha_\pm=\sqrt{f_\pm(R)}>0\). จาก [Dokuchaev–Chernov, Eqs. (2), (3), (10)](https://doi.org/10.1134/S1063776110010024) และ Israel:
\[
 \sigma=\frac{\alpha_- -\alpha_+}{4\pi G R},\quad
 \frac{P}{\sigma}=\frac14\left[\frac{1-Q^2/R^2}{\alpha_-\alpha_+}-1\right].
\]
ได้สูตรจาก \(K^\theta{}_\theta=\alpha/R,\ K^\tau{}_\tau=f'/2\alpha\), และ \(f+Rf'=1-Q^2/R^2\). เนื่องจาก \(\alpha_-\alpha_+\le f_-(R)\), เงื่อนไขจำเป็นของ DEC สำหรับชั้นที่ไม่ใช่ศูนย์ คือ
\[
 R\ge R_{\rm DEC}=\frac{5M+\sqrt{25M^2-24Q^2}}4
 =2.0262087348M .
\]
แม้เอามวลชั้นเข้าใกล้ศูนย์ก็ยังต้องห่างขอบ \(0.4262M\) ใน areal coordinate. ที่จุดใกล้ 1 และ 2 อัตรา \(P/\sigma\) ใน test-shell limit ประมาณ \(5.89\times10^9\) และ \(5.38\times10^9\); ที่ \(R=2.10M\) ลดเหลือ .8588. ไม่ได้ติดตั้งชั้นจริงระหว่าง Vaidya และไม่อ้าง stability หรือ DEC สำหรับชั้นไดนามิก. การตกอิสระ/ชั้นมีประจุ/แรงแขวนไม่ถูกตัดด้วยสูตรนี้ ([Brown 2013](https://doi.org/10.1103/PhysRevLett.111.211301) ให้บริบทสำหรับแรงแขวนต่างหาก).

ใน chart นี้ถ้าตัวรับตกอิสระจับรังสีที่เหตุการณ์เดียวกัน รังสีขาออกที่ต่อโดยตรงไปยัง \(R\) คือทางถึงเร็วสุดใน causal cone ทรงกลม: สำหรับเส้น causal ที่ \(da>0\), \(dr/da\le f/2\), และกรณี \(da=0\) เดินได้แต่ขาเข้า. การอ่านแล้วส่งต่อจึงไม่สามารถทำให้บันทึกถึงตัวรับด้านนอกเร็วกว่ารังสีตรงที่ทดสอบจากจุดจับเดียวกัน. นี่ไม่ใช่ข้อจำกัดของเส้นทางนอก chart หรือสองปากที่แก้เต็ม.

**คำตัดสิน:** สำหรับ waveform นี้ให้หยุดใช้จุดตัดติดลบเป็นหลักฐานช่องเพิ่มใน spherical receiver side; ทั้งเวลานาฬิกาและความเป็นไปได้ของตัวรับรัศมีคงที่ไม่สนับสนุน. สิ่งที่อาจเปลี่ยนผลคือ retarded angular geometry กับ source ที่รวม apparatus แล้ว หรือการทดสอบ regime ใกล้ extremal แบบ uniform จากสมการ ไม่ใช่การลด \(\kappa\) ในสูตรนี้. ต้องจับคู่ข้อมูลทั้งสองปากและตรวจการกลับถึง proper clock ของผู้เลือกบิตก่อนอ้างผลใด ๆ ต่อ chronology.

Council: สามมุมอิสระตรวจ normalizations/สมการ, ข้อจำกัดและตัวอย่างค้าน, และแหล่งต้นฉบับ; ฝ่าย outsider/executor มาจาก main chat. ประเด็นที่ตรงกันคือ prior state ต้องเป็น common event data และ detector geometry ไม่ใช่เลือก cut หลังเห็น mean. ผลทวนอิสระของ consumer ที่ \(R=1.63M\) ให้ coordinate advance แต่ proper delay เช่นกันใน comparator อีกชุด โดยไม่ได้ใช้แทนผลการรันหลัก. ผู้ตรวจ anonymized หนึ่งคนแยก singular launch family ออกจาก fixed-launch scan และทวนว่าการอ่านตัวรับใน chart นี้ไม่ปิดลูปถึงผู้เลือกบิต.

[โค้ด](fgm_collar_window.py) · [ผล JSON](fgm_collar_window_results.json) · [เทสต์](test_fgm_collar_window.py) · [ต้นฉบับที่เก็บไว้](../../PAPER/fgm-collar-window/manifest.json)
