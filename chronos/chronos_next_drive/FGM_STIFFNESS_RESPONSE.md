# CHRONOS-X · พัลส์ควอนตัม FGM ทำให้ฟลักซ์ติดลบเพิ่มชั่วคราว แต่ไม่เพิ่มทั้งช่วง

**ผลที่แยกได้:** ขับสัมประสิทธิ์จลน์แบบสเกลาร์ใน causal diamond เดียวของสตริง FGM. การคำนวณสองวิธีให้ **affine null energy ที่สะสมจากต้นถึงจุดตัด** ติดลบเพิ่มเทียบกับกรณีไม่ขับ; ภายหลังผลรวมกลับเป็นบวก. แยกจากตัวอย่างเชิงตัวเลข ได้ข้อจำกัดเชิงวิเคราะห์ว่าในชั้นแบบจำลองนี้ **อินทิกรัล live ทั้งครึ่งบวกไม่ลดลงที่อันดับสอง** สำหรับพัลส์ compact เรียบทั่วไปใน diamond เดียว ไม่ใช่เพียงสำหรับพัลส์ตัวอย่าง. ยังไม่ได้คำนวณการเปลี่ยนช่องผ่านหรือเวลาอ่านบนเครื่องรับจริง.

## 1. ตัวขับและ lift ที่ไม่ใช้ข้อมูลจากอนาคต

ใช้ free massless derivative scalar หนึ่ง polarization (\(c=1\)) ใน factorizing vacuum sector ของ quotient cylinder คาบ \(2\pi\) ของ [FGM §2, Eqs. (8)–(20)](https://arxiv.org/html/1908.03273v2#S2), ไม่มี winding หรือ shift charge. ตัวขับที่ทดสอบคือ
\[
 S=-\tfrac12\int\sqrt{-g}\,Z(\nabla X)^2,\qquad Z=e^{2\epsilon h}>0 .
\]
\(h\) เป็น scalar compact ใน static diamond \(u_s\in(-2\pi,0),v_s\in(0,2\pi)\) และ \(g\) ตรึง. สาขาเปิดและปิดเริ่มจาก vacuum เดียวกัน; \(h\) เป็นสัมประสิทธิ์จากภายนอก ไม่ใช่แบบจำลองเครื่องที่จ่ายงานและแรงตอบสนองเสร็จแล้ว. [Lombardo–Mazzitelli–Russo, Eqs. (9)–(16)](https://doi.org/10.1103/PhysRevD.59.064007) ใช้ action แบบ prefactor แปรผันเดียวกัน และชี้ว่า anomaly ไม่เพียงพอต่อการหาความเค้น. [Dóra–Pollmann, Eqs. (6)–(11)](https://doi.org/10.1103/PhysRevLett.115.096403) ให้ตัวเทียบ Bogoliubov ของการขับเฉพาะบริเวณ ไม่ได้คำนวณ FGM live horizon.

กำหนด \(U=L\tan(q/4)\) บน lift \(V=0\). ตำแหน่งที่ได้รับอิทธิพลคำนวณด้วยการยก deck images \((u_s-2\pi k,v_s+2\pi k)\). เพื่อให้ภาพแหล่งอยู่ในอดีตของ \(v=0\), ต้องมี \(k\le-1\); สำหรับ \(-2\pi<q<2\pi\) เหลือ \(k=-1\) และ \(q\ge u_s+2\pi>0\). ครึ่งลบจึง **ไม่เปลี่ยน**. ภาพของ diamond สองใบไม่อยู่ในอดีตเชิงเหตุซึ่งกันและกัน เพราะการเลื่อนพิกัดนัลล์ไปคนละเครื่องหมายมีขนาดหนึ่งคาบ. ไม่มีการโต้ตอบกับ pump อีกภาพก่อนออกจาก diamond. สำหรับครึ่งบวก ให้ \(h(q,v)\) หมายถึงรูปโปรไฟล์บนภาพนี้ (จะคำนวณ left smears ใน \(v_s=v+2\pi\) ก็ให้ผลเท่ากัน); แต่ละเส้น \(q\) ที่ขอบฟ้าได้ผ่านช่วง pump ทาง \(v\) จบแล้ว แม้กรณีปลายพัลส์ใน global cylinder time จะไม่อยู่ก่อนทุกเหตุการณ์บนครึ่งบวก.

ความแตกต่างจาก vacuum ที่ขอบฟ้านอก support เท่ากับความแตกต่างบน cylinder คูณ Jacobian เท่านั้น: anomaly และการลบ Hadamard ของสองสาขาตรงกันที่ geometry และเหตุการณ์เดียวกัน. นิยาม
\[
 w(q)=\frac{dq}{dU}=\frac4L\cos^2(q/4),\quad
 F(a)=\int_0^a w(q)\,\delta t_2(q)\,dq,\qquad
 \delta t_2=[\epsilon^2]\,\Delta\langle T_{qq}\rangle .
\]
\(F(a)\) เป็น **สัมประสิทธิ์ผลต่างจาก vacuum** ไม่ใช่พลังงานสัมบูรณ์. ใช้สถานะขาออกคำนวณครึ่งบวกที่รับผ่านแล้วได้ แต่ห้ามฉายสถานะขาออกย้อนหลังลงบนครึ่งลบ.

## 2. Retarded currents และพจน์สัมผัส

เขียน \(R=\sqrt Z\,\partial_q X,\ B=\sqrt Z\,\partial_v X\), ดังนั้น \(T_{qq}=R^2\). สมการเชิงลักษณะที่ exact คือ
\[
 \partial_vR=-\epsilon h_q B,\qquad \partial_qB=-\epsilon h_v R .
\]
เริ่มจาก free \(R_0,B_0\). หลังผ่านแหล่งจนสุด \(v\), ได้ \(R_1(q)=-\int h_q(q,v)B_0(v)dv\), และ
\[
 R_2(q)=\int_{s<q}\omega(h_q(q,\cdot),h(s,\cdot))\,R_0(s)\,ds,\qquad
 \omega(f,g)=\int_0^{2\pi} f\,\partial_v g\,dv .
\]
ที่อันดับหนึ่ง cross term หายเพราะ vacuum ของสอง chiral sectors แยกกัน. ที่อันดับสองใช้ point splitting ของ kernel \(-\csc^2((q-s-i0)/2)/(16\pi)\). เมื่อ integrate by parts สำหรับ \(R_0R_2+R_2R_0\), cotangent boundaries ที่ \(q\pm d/2\) รวมเป็นอนุพันธ์เฉพาะที่:
\[
\begin{split}
 \delta t_2(q)={}&\mathrm{Var}\!\left(\int h_q(q,v) B_0(v)\,dv\right)\\
 &+\frac{1}{4\pi}\frac{d}{dq}\omega(h_q(q,\cdot),h(q,\cdot))\\
 &+\frac{1}{4\pi}\int_{s<q}\omega(h_q(q,\cdot),h_s(s,\cdot))\cot((q-s)/2)\,ds .
\end{split}
\]
แถวสองไม่ใช่ส่วนเสริมที่เลือกทิ้งได้: มาจาก singular short-distance subtraction ของการตอบสนองแบบ retarded อันดับสอง; แถวสามมี finite diagonal limit ด้วย \(\omega(f,f)=0\). พัลส์แบบ product เดียว \(h=f(q)g(v)\) ให้สองแถวหลังเป็นศูนย์และเหลือ variance ไม่ลบ. รูป \(f g+F G\) ที่ \(\omega(g,G)\ne0\) มีการแทรกสอดที่ให้เครื่องหมายลบได้. การกลับเครื่องหมายทั้ง \(h\) ไม่ใช่การทดสอบแยกที่อันดับสอง; ตัวควบคุมกลับเฉพาะองค์ประกอบที่สอง.

การทวนอิสระใช้ Hamiltonian แบบ canonical ใน \(t,\phi\):
\(H=\tfrac12\int[Z^{-1}\Pi^2+Z(\partial_\phi X)^2]d\phi\), \(\Pi=Z X_t\).
รัน RK4 ของ Bogoliubov matrices ด้วย \(e^{\pm2\epsilon h}\) **โดยไม่ตัดอนุกรมใน \(\epsilon\)** ใน finite oscillator basis. ดังนั้นรวมพจน์ quadratic ของ Hamiltonian และ time-ordered terms โดยอัตโนมัติ. หลังปิด drive คำนวณทั้ง occupation matrix และ same-chirality anomalous covariance. ที่ผลรวมแบบไม่ถ่วงน้ำหนัก พจน์ pair ที่ oscillate หายและตรวจได้กับ first Born pair coefficient \(C_{mn}=-i\sqrt{mn}\int h(q,v)e^{i(mq+nv)}dq\,dv/(2\pi)\). ค่า shift charge และ winding สงวน; ไม่ได้บังคับ \(\int X_t=0\) ขณะ \(Z\) แปร.

## 3. ขอบเชิงวิเคราะห์สำหรับผลรวม live

ให้ \(G_a(q)=1-\cos(q-a)\). ในทฤษฎี free บน cylinder เดิม, \(\int G_a :T_{qq}:\) เป็นตัวดำเนินการ **ไม่ลบ** หลังลบ vacuum (Möbius positive generator). ใน oscillator basis ไม่มี anomalous pair เพราะ \(m+n\ge2\) แต่น้ำหนักมีเพียง harmonic 0,1. สำหรับ wavefunction \(c_n\), ตั้ง \(b_n=\sqrt n\,e^{-ina}c_n\). Number quadratic form คือ \(\sum |b_n|^2-\mathrm{Re}\sum\bar b_n b_{n+1}=(|b_1|^2+\sum|b_{n+1}-b_n|^2)/2\). เทียบกับ positive-energy CFT ของ [Fewster–Hollands §3](https://doi.org/10.1142/S0129055X05002406); ไม่ได้ใช้ QEI บนเส้นตรงแทนข้อพิสูจน์นี้.

สำหรับแต่ละ \(a\), สร้างพัลส์ทดสอบที่เท่าของจริงถึง \(a-\delta\) และ taper เรียบเป็นศูนย์ที่ \(a\). Retarded currents ทำให้ \(\delta t_2\) ก่อน taper ไม่เปลี่ยน และหลัง \(a\) เป็นศูนย์. หลังปิด pump ให้พิจารณาสถานะ free ทั้งวงของ **พัลส์ที่ตัดแล้ว**; ใช้ตัวดำเนินการข้างต้นได้. บน taper, variance เป็น \(O(\delta^{-2})\). Contact derivative เป็น \(O(\delta^{-1})\) เพราะ \(\omega((\eta h)_q,\eta h)=\eta^2\omega(h_q,h)\). ในอินทิกรัล cotangent สำหรับ \(|q-s|\le\delta\) ใช้ antisymmetry ให้ numerator \(O(\delta^{-3}|q-s|)\); ที่ไกลกว่านั้นได้อย่างมาก \(O(\delta^{-1}|\log\delta|)\) บน compact arc. ดังนั้น taper contributes \(O(\delta)\) หลังคูณด้วย \(G_a=O(\delta^2)\) และรวมช่วงกว้าง \(\delta\). ใช้ลิมิตนี้ **กับสัมประสิทธิ์อันดับสองเท่านั้น** จึงได้
\[
 \int_0^a G_a(q)\,\delta t_2(q)\,dq\ \ge 0 .
\]
สุดท้าย identity ของ FGM affine weight:
\[
 w(q)=\frac{G_{2\pi}(q)}{2L}
       +\frac{3}{4L}\int_q^{2\pi}\sin(a/2)G_a(q)\,da .
\]
ตรวจจาก \(w'''+w'=-3\sin(q/2)/(4L)\) และค่าขอบ \(w=w'=0,\ w''=1/(2L)\) ที่ \(q=2\pi\). แทนแล้วสลับอินทิกรัลให้ **\(F(2\pi)\ge0\)**. เนื่องจากครึ่งลบยังเป็น vacuum นี่ให้เครื่องหมายของการเปลี่ยนทั้ง live lift สำหรับชั้นที่กำหนด; ไม่ใช่ \(4\Delta H_R/L\) ของ final state ที่สมมติอยู่ตลอด lift. ข้อพิสูจน์ไม่ครอบคลุม finite cut ทั่วไป เพราะ \(w(a)\) ไม่เป็นศูนย์ที่ cut; ไม่ครอบคลุมการคัปปลิง chiral โดยตรง, state ที่ไม่ใช่ vacuum, หลาย diamond ที่คุยกันได้ หรือเรขาคณิตที่เปลี่ยน.

## 4. ตัวอย่างที่ finite prefix ติดลบ

ตั้ง \(h=b_r(q)b_l(v_s)\cos[10(q-1)-12(v_s-\pi)]\); \(b=(1-[(x-x_0)/d]^2)_+^5\), \((x_0,d)=(1,.4),(\pi,2.3)\) ตามลำดับ. โปรไฟล์ numerics เป็น compact \(C^4\) ซึ่งเพียงพอต่อสูตรถึงอันดับสอง; ขอบสำหรับพัลส์เรียบใช้กับการประมาณด้วย smooth bump เช่นกัน. แหล่งสิ้นสุดก่อนจุดอ่านตัวอย่างใน cylinder time. ที่ \(q=1.025\) มี \(U/L=0.2620101466\).

| วิธี | \(L F(1.025)\) | \(L F(2\pi)\) | \(4\Delta H_R^{(2)}\) ของ final free state |
|---|---:|---:|---:|
| Retarded currents, 8,192 ช่อง | -5.368502 | +1.333572 | +1.425671 |
| Canonical, 48 modes/chirality, \(\epsilon=.005\), หาร \(\epsilon^2\) | -5.367066 | +1.334679 | +1.426853 |
| Canonical, 48 modes/chirality, \(\epsilon=.0025\), หาร \(\epsilon^2\) | -5.367912 | +1.333846 | +1.425960 |
| Canonical, 56 modes/chirality, \(\epsilon=.0025\), หาร \(\epsilon^2\) | -5.367704 | +1.333859 | +1.425967 |

ผลต่าง \(\int \delta t_2\,dq\) กับ pair-creation crosscheck ที่กริดละเอียด \(<1.1\times10^{-14}\); แยก reconstruction ด้วย Möbius weights ให้ค่าตรงกับ affine integral ภายใน \(3.2\times10^{-9}\). รูป product เดียวและรูปกลับเฟสสัมพัทธ์ให้ prefix ไม่ติดลบ. กริด canonical 24 โหมดให้เครื่องหมายถูกแต่ขนาด prefix ต่างมาก จึงไม่ใช้เป็นค่าประมาณหลัก. การเทียบหลายกริดไม่ใช่ rigorous numerical error bound. ที่ \(\epsilon=.005\) ผลต่างจาก canonical finite basis คือ \(-1.34\times 10^{-4}/L\) ถึงจุดตัดนี้ (ประมาณ 0.67% ของขนาด vacuum integral บนช่วงเดียวกัน), ไม่ใช่ค่าขยายช่องผ่าน 4 มิติ.

**ตัววัดเรียบแทนจุดตัด:** ใช้ affine weight คูณ quintic ramps ที่เปิดใน \(q=.15\)–\(.45\) (ก่อน stress response) และปิดใน \(q=.975\)–\(1.075\). ผล mean coefficient ที่คูณ \(L\) ยังเป็น \(-5.00626\). สำหรับ vacuum ของหนึ่ง polarization, นิยาม Fourier coefficients \(g_n=(2\pi)^{-1}\int (L\,w_\mathrm{gate})e^{-inq}dq\); contraction ของ two-creation part ให้
\[
 L^2\mathrm{Var}_0(T[w_\mathrm{gate}])=\tfrac1{12}\sum_{n\ge2} n(n^2-1)|g_n|^2 .
\]
ที่มาของ \(n(n^2-1)\) คือ \(\sum_{m=1}^{n-1}m(n-m)=n(n^2-1)/6\), พร้อม bosonic contraction สองแบบ. Hard cutoff มี jump จึงไม่ให้ finite vacuum variance ในโมเดลนี้. เกตเรียบให้ \(L\sigma_0=6.44750\); ที่ \(\epsilon=.005\), mean differential ต่อ vacuum RMS เพียง \(1.94\times10^{-5}\) สำหรับ sampler นี้ต่อ polarization. นี่เป็นระดับอ้างอิงของ **stress ที่ smear แล้ว**, ไม่ใช่ BER หรือ noise ที่ solve ให้เครื่องรับ metric; ยังไม่รวม squeezed-state variance, ปฏิกิริยาของเครื่องขับ หรือ correlations ข้ามสตริง.

## 5. ผลต่อการเลือกทางวิจัย

Council ตรวจแยก derivation/normalization, primary prior art และข้อหักล้าง. ฝ่าย skeptical ให้แนวคิด causal taper + Möbius และทวน contact term กับ Born sum แยก; ฝ่าย geometry ทวน deck support และ Hamiltonian; ฝ่าย prior art ชี้ความต่างระหว่าง quench กับ runtime readout. Outsider/executor มาจาก main chat, ไม่อ้างโมเดลหลายตระกูล. แหล่งขับ prescribed \(Z\) มี Ward source \(\nabla_\mu T^\mu{}_\nu=-\tfrac12(\partial_\nu Z)(\nabla X)^2\); งานและความเค้นของ apparatus **ยังไม่รวม**. peer review แบบ anonymized หนึ่งตัวตรวจเงื่อนไข taper และย้ำว่า hard cutoff ไม่ใช่ตัววัดที่มี noise จำกัด; ผลเกตเรียบข้างต้นตอบข้อท้วงในระดับ field observable. ไม่ใช้ mean มากลบ stress noise และไม่อ้างความใหม่ระดับวารสาร.

**การทดสอบที่ชี้ขาดถัดไป:** ล็อกเหตุการณ์ส่ง–รับบน worldlines ก่อนเลือก cut และคำนวณว่า receiver จริงตัด generator **ก่อนคืนพลังงานบวกหรือไม่**. แทนโปรไฟล์ causal นี้ในสมการ Einstein–Maxwell แบบ retarded พร้อม source controller และ boundary data คู่กัน; ทำ endpoint terms ของ [FGM §3.2, Eq. (33)](https://arxiv.org/html/1908.03273v2#S3.SS2) ให้ครบก่อนเทียบ proper clock เดียว. หากเส้นทางต้องรับทั้งพัลส์ กลไกนี้ไม่เพิ่ม affine budget ในอันดับที่ทดสอบ. หากมีหน้าต่างระหว่างสองช่วง ให้ทดสอบจริงด้วย metric-only probe และเทียบสาขาไม่ขับ; เครื่องหมายลบของ prefix เพียงอย่างเดียวยังไม่ใช่การย้อนเวลา.

[โค้ด](fgm_stiffness_response.py) · [ผล](fgm_stiffness_response_results.json) · [เทสต์](test_fgm_stiffness_response.py) · [PDF](../../PAPER/fgm-stiffness-response/manifest.json)
