# Maxwell แกนสมมาตรของ Fermi: การมีโหมดโตโดยไม่ต้องกำหนดสนามขาเข้า

[บทวิเคราะห์สเกลาร์](FERMI_RESPONSE_GATE.md) ไม่ควรถูกย้ายมาใช้กับแสงโดยเปลี่ยนชื่อสนาม. ผลด้านล่างเป็น **บทพิสูจน์แยกสำหรับ Maxwell แบบทดสอบ** บนเมตริกคงที่ของ [Fermi, Eq. (2.2)](https://arxiv.org/html/1812.09021); เป็นข้อสรุปเชิงคณิตศาสตร์จากสมการของงานนั้น ไม่ใช่ผลที่ Fermi วัดไว้. ไม่มีการประมาณ geometric optics และไม่สมมติ electric กับ magnetic polarizations แยกกันในผนังทอรัส

## 1. รูปผสมที่ไม่หารด้วย norm ของ axial Killing field

ใช้ \(\partial_\phi=0\), \(T=ct/R,\ \lambda=g_{\phi\phi},\ \mu=g_{T\phi},\ D=\sqrt{-\det g_{(T,\phi)}}\); meridional block คือ \(dr^2+dz^2\). ให้ \({\cal J}(x,y)=(-y,x)\), \(P_\pm=(I\pm i{\cal J})/2\). เขียน complex anti-self-dual field \(C=F+i*F\), \(*C=-iC\), orientation \(dT\wedge d\phi\wedge dr\wedge dz\). สำหรับ \(e^{sT}\) ตัด exponential ออกแล้วกำหนด \(\Psi=C_{T\phi}/s,\ U_i=C_{Ti},\ q=-i{\cal J}U\). จาก \(dC=0\) ใน slots ที่มี \(\phi\), \(C_{i\phi}=\partial_i\Psi\); จาก self-duality \(C_{rz}=-is\Psi/D\). สมการที่เหลือคือ
\[
\begin{split}
q_+&=-\frac{g_{TT}}{D-\mu}P_+\nabla\Psi,\qquad
P_-\nabla\Psi=\frac{\lambda}{D-\mu}q_- ,\\
L_s\Psi&=-D\operatorname{div}q+s^2\Psi=0,\qquad U=-i{\cal J}q .
\end{split}
\]
นอกแกน \(D>0,\ \mu\le0\) ใน metric นี้, จึงไม่มีการหารด้วย \(\lambda=0\) บนผิวที่วง \(\phi\) เป็น null. ใช้ self-duality ทั้งสองสมการและ \(D^2=\mu^2-g_{TT}\lambda\) เพื่อได้รูปผสม; \(\lambda q=(D I+i\mu{\cal J})\nabla\Psi\) อย่างเดียวไม่กำหนดทุก slot ตรง \(\lambda=0\). ที่แกนใช้ regularity ในพิกัด Cartesian; สนามเรียบให้ \(\Psi=O(r^2)\). [โค้ดตรวจพีชคณิตและเครื่องหมาย](maxwell_axis_gate.py) ไม่ใช่ตัวแก้ Maxwell

## 2. สร้าง resolvent จริงแล้วใช้ negative spectrum

ใช้ \({\cal H}=L^2(D^{-1}dr\,dz)\). สำหรับ \(L_s\Psi=h\), source ในสมการ \(dC\) เป็น \(-i e^{sT}(h/D)dT\wedge dr\wedge dz\), closed เพราะไม่ขึ้นกับ \(\phi\); Cartesian \(L^2\) norm สมมูลกับ \(\|h\|_{\cal H}\) (เนื่องจาก \(D/r\) bounded ทั้งสองทาง). สามารถใช้ conserved azimuthal source แบบ complex ใน Lorenz gauge แล้วฉาย \(C=dA+i*dA\); ผล **homogeneous** สุดท้ายไม่ต้องใช้ magnetic charge หรือแหล่งภายนอกชนิดสมมติ

เลือก \(s_0>0\) ที่ resolvent ปกติได้ดังนี้. Frozen Lorenz Hodge wave บน 1-forms สมมาตรใน Cartesian เป็น flat \(\Delta-s^2\) บวก operators อันดับ \(\le1\) ที่รองรับในทอรัส. เพราะ principal derivatives ใน \(r,z\) เหมือน flat, \(\partial_\phi\) เป็น action ของ rotation บน components และเมตริกแบนใกล้แกน. ดังนั้น Friedrichs/Sobolev realization \(H^2\to L^2\) เป็น compact perturbation โดย local Rellich, index 0 สำหรับ \(\Re s>0\). ที่ \(\Im(s^2)\ne0\) ไม่มี kernel:

- divergence \(\delta A\) แก้ homogeneous scalar gauge. Green identity เชิงจินตภาพให้ mass term \(\int D W| \delta A|^2=0\) แล้ว gradient norm เป็นศูนย์; จึงเป็นศูนย์ใน \(L^2\).
- \(dA\) จึงเป็น homogeneous Maxwell field. ใช้ \(\pm i\) helicities แยกกัน; Green identity ของ \(L_s\) มี leading spatial pairing จริง เพราะเมื่อ \(q_\pm=P_\pm q\)
\[
\nabla\bar\Psi_1\cdot q_2
=-\frac{g_{TT}}{D-\mu}\overline{P_+\nabla\Psi_1}\cdot P_+\nabla\Psi_2
+\frac{\lambda}{D-\mu}\overline{q_{1,-}}\cdot q_{2,-}.
\]
ส่วนจินตภาพให้ \(\Psi=0\), จึง \(q=0\) นอก \(\lambda=0\) และทั่วโดเมนจาก regularity (ผิวศูนย์ของ Fermi เป็น measure zero; complex conjugation จัดการ helicity อีกข้าง). ที่แกนใช้ cutoff: Cartesian \(H^1\) ของ 2-form คุม \(\Psi/r^2\) ใน \(L^2(r\,dr\,dz)\) เพราะ angular derivative ของ covector แนวนอนคุม angular component หารด้วย \(r\); จับคู่กับ \(q\in L^2(r\,dr\,dz)\) แล้ว boundary terms หาย. ที่ infinity ใช้ cutoff กับ finite norm เดียวกัน.
- \(dA=0\) จึงเป็น pure gauge \(A=d_s(A_T/s)\), และ scalar identity ตัด pure gauge ที่เหลือ.

Analytic Fredholm ให้ค่าจริง \(s_0>0\) ที่ regular. สำหรับ \(s_0\), Lorenz inverse ด้วย conserved current สร้าง \(R=L_{s_0}^{-1}:h\mapsto\Psi\) bounded บน \({\cal H}\) (ทำก่อนบน dense smooth data แล้วต่อ). Green identity ด้านบนให้ \(R=R^*\); ไม่ใช้การเอา singular coefficient \(1/\lambda\) ไปลงกริด. \(R\) ต่างจาก positive flat axial resolvent ด้วย compact operator: identify weights ด้วย \(\sqrt{r/D}\); เปลี่ยน Hodge inverse ด้วย resolvent identity และพจน์ \(\le1\) อันดับรองรับ compact, ส่วนเปลี่ยน source/reconstruction อยู่ในทอรัสและใช้ local Rellich หรือ adjoint ของ local gain of derivatives. ดังนั้น essential spectrum ไม่มีส่วนลบ

ใน core แบน \(\mu=0,\lambda=-a^2,\ D=ab\). เลือก smooth \(\Psi\) รองรับใน core, ให้ \(h=L_{s_0}\Psi\); การคืนครบทุก slot และ uniqueness ที่ \(s_0\) ให้ \(Rh=\Psi\). ดังนั้น
\[
\langle h,Rh\rangle_{\cal H}=\int\left(\frac D\lambda|\nabla\Psi|^2+\frac{s_0^2}D|\Psi|^2\right)dr\,dz.
\]
เลือก bump บนแผ่นดิสก์เล็กไม่ทับกันได้ไม่จำกัดจำนวน; gradient term ติดลบชนะ \(s_0^2\) term เมื่อรัศมีเล็ก (trial ต่อศูนย์ \((1-d^2/\epsilon^2)_+\) มี normalized quotient \(s_0^2-6b^2/\epsilon^2\); smooth approximation ให้เครื่องหมายเดิม). จึงมี negative eigenvalues \(r_n\uparrow 0\). สำหรับ \(R h_n=r_n h_n\), \(\Psi_n=r_nh_n\) ให้ \(L_{s_n}\Psi_n=0,\ s_n^2=s_0^2-1/r_n\to\infty\). ฟลักซ์ \(q\) ไม่ขึ้นกับ \(s\) ในรูปผสม; คืนสนามโดยปรับ slots \((T,\phi),(r,z)\) ตาม \(s_n\), รักษา regularity ที่แกนและผ่าน \(\lambda=0\); สนามสุดท้าย \(dC=0,\ *C=-iC\), ส่วนจริงและคู่ dual เป็น Maxwell fields จริงที่ไม่ใช่ gauge

## 3. ความหมายและขอบเขต

ภายนอกแต่ละ Cartesian component ของ frozen mode แก้ \((\Delta-s_n^2)C=0\), finite norm ตัด growing radial branch, เลือก Yukawa decay. ตาม \(\mathscr I^-\) ที่ \(T+r_{\rm sph}\) คงที่ ตัวประกอบ \(e^{s_n T}\) กับ Yukawa ทำให้ไม่มีรังสีขาเข้า และสนามลู่ศูนย์ในอดีตที่ตำแหน่งคงที่. ไม่ใช่โหมดที่ถูกบังคับให้ซ่อนใน core: elliptic unique continuation สำหรับระบบ frozen ที่มี Laplacian principal part ร่วม ตัดกรณีสนามไม่เป็นศูนย์แต่หายบนบริเวณเปิดภายนอกทั้งหมด (ตัวรับหรือโพลาไรเซชันเฉพาะอาจกรองบางโหมด). ดู [Aronszajn 1957, Remark 3](https://sites.math.washington.edu/~blwilson/Nodal/Aronszajn.pdf)

ผลคือการเปลี่ยนตัวพาสเกลาร์เป็นแสง **ไม่ได้แก้ความไม่เป็นเอกลักษณ์ของ no-incoming-only ในเมตริกคงที่นี้**. สำหรับคลาสที่อนุญาตทุกโหมด อัตราโตที่ไม่จำกัดยังตัด estimate ที่ต่อเนื่องของ forward evolution ใน stationary norm ที่คงเดิม. ไม่ได้แก้ eigenvalues Maxwell เชิงตัวเลขหรือการตอบสนองของสสารที่กำเนิดเมตริก และไม่อ้างว่ากฎเสถียรแบบเพิ่มขอบอนาคตทุกชนิดเป็นไปไม่ได้

**ตัวอย่างเชิงวิเคราะห์เมื่อเพิ่มกฎอนาคต bounded:** \(R\) injective เพราะ \(\Psi=0\) บังคับ \(q=0\) และ \(h=0\). ดังนั้น \(\mathbb T=R^{-1}-s_0^2\) คือ self-adjoint spectral operator. แหล่งร่วมรูป \(h=f''(T)h_0\), \(f\ge0\) smooth compact ใน \((0,1)\), ให้ \(\ddot\Psi+\mathbb T\Psi=h\). บน \(\mathbb T=\Omega^2\ge0\) ใช้ retarded kernel \(\sin(\Omega T)/\Omega\); บน \(\mathbb T=-\kappa^2<0\) ใช้ bounded kernel \(-e^{-\kappa |T|}/(2\kappa)\). สองอนุพันธ์ของแหล่งทำให้ spectral factors และอนุพันธ์เวลามี uniform bounds แม้ใกล้ \(\Omega,\kappa=0\): หลัง integration by parts ได้ \(\int_{-\infty}^T\cos[\Omega(T-u)]f'(u)du\) และ \(f(T)-(\kappa/2)\int e^{-\kappa|T-u|}f(u)du\) ตามลำดับ. คืน \(q\) จาก frozen inverse ที่ source \(R^{-1}\Psi=h-\ddot\Psi+s_0^2\Psi\) และใช้ \(C_{T\phi}=\dot\Psi,\ C_{rz}=-i\dot\Psi/D\), ให้ weak field ใน prescription นี้

สำหรับ detector ของ \(\dot\Psi\) ใน exterior สัญญาณก่อนพัลส์เป็น Laplace transform ของ complex spectral measure บน \(\kappa>0\) คูณ \(-(\kappa^2/2)\widehat f(\kappa)e^{\kappa T}\). มี isolated atom ที่ \(\kappa=s_n\) จากส่วนลบของ \(R\). ใช้ unique continuation เลือก \(h_0,g\) ที่มี support ภายนอกคนละบริเวณและ coupling ผ่าน atom เดียวกันไม่เป็นศูนย์ (restrictions ของ eigenspace ไปแต่ละบริเวณเปิด injective; จึงเลือก projections ได้). ดังนั้น pre-pulse trace ไม่อาจเป็นศูนย์หมดโดยเอกลักษณ์ Laplace transform; เลือก observable จริงจาก real/imag slots. นี่ยืนยันได้ว่า **การกำหนดอนาคตสามารถสร้างความต่างก่อนพัลส์ในโจทย์ Maxwell ด้วย** ไม่ได้คำนวณ margin, ไม่ได้ยืนยัน flux ที่ \(\mathscr I^-\) สำหรับ selected forced pulse นี้ทั้งคลาส และไม่ให้การเลือกบิตจากสถานะร่วม ณ เวลาเตรียมจำกัด

