# Fermi: จากโหมดโตได้เองสู่การทดสอบช่องส่ง–รับ

ต่อจาก [ray benchmark และขอบอัตราโต](FERMI_NULL_AND_WAVE.md). รอบนี้แก้ปัญหาเชิงสเปกตรัมของสนามสเกลาร์บน **เมตริกคงที่** ของ [Fermi (2019), Eq. (2.2)](https://arxiv.org/html/1812.09021). แยกสามเรื่อง: ขั้วของช่องส่ง–รับจริงในสมการเชิงเส้น, สิ่งที่ได้จากการเลือกคำตอบโดยดูอนาคต, และการแทรกแซงที่รักษาสถานะเตรียมจริงให้เหมือนกัน. ยังไม่ได้แก้ Einstein–matter หรือเมตริกช่วงเปิดเครื่อง

## 1. คำนวณขั้วสเกลาร์ที่แหล่งและตัวรับภายนอกมองเห็น

ใช้ \(T=ct/R,\ r=\rho/R,\ z=z_{\rm phys}/R\) กับพารามิเตอร์เดิม \(a=.09,b=10\) และชุดช่วงยิงกว้าง \(a=.068,b=.4\). ให้ \(D=r(1-X)^2+abX^2,\ w=D/r,\ W=-g^{TT}\), \(\mathcal A=-w^{-1}\mathrm{div}(w\nabla)\) บนฟังก์ชันแกนสมมาตรใน \(\mathbb R^3\). ใช้ 2D finite volume เหนือครึ่งระนาบ \(z\ge0\) สำหรับ even mode, \(4\pi D\,dr\,dz\) เป็น measure, flux ศูนย์ตามแกนและผิวสะท้อน, Dirichlet ที่ขอบ \(r,z=B\). กริดสม่ำเสมอใน \(r,z\le2.2\), ค่อยยืดออกไปในบริเวณ Minkowski. ตัด boundary condition ด้วยการเพิ่มขนาด \(B\) และปรับ \(h\) แยกกัน; ไม่ตีความ residual เชิงเมทริกซ์เป็น error ของ continuum

ให้ \(K\) เป็นเมทริกซ์ gradient จาก flux สองจุด และ \(B_\pm\) เป็น diagonal positive/negative parts ของ cell weight \(4\pi D W\,dr\,dz\). ตรวจว่า
\[
\lambda_{\max}\big[\kappa^2 B_-^{1/2}(K+\kappa^2 B_+)^{-1}B_-^{1/2}\big]=1 .
\]
เป็น first pole เพราะการเรียงเชิงฟอร์มของ \((K/\kappa^2+B_+)^{-1}\) เพิ่มตาม \(\kappa>0\). ใช้ power iteration ของ positive compact matrix, preconditioned CG สำหรับ elliptic solve, bisection หน่วย \(\kappa_{\rm phys}R/c\); เทียบการทำซ้ำกับขอบวิเคราะห์จาก Hardy และ core trial. Flat control \(W=1\) ไม่มี negative part จึงไม่สร้างขั้วปลอมเชิงโครงสร้าง

เลือก smooth source กับ detector คนละ annulus ใน Minkowski exterior กลางที่ \((r,z)=(1.99,0),(1.99,\pm .22)\), รัศมี meridional support .11, ทั้งคู่ normalize \(L^2(w\,d^3x)=1\), ไม่ได้อ้างว่าเป็นฮาร์ดแวร์วงแหวนจริง. สำหรับ mode \(v\) ที่ normalize เดียวกัน มี slope และ residue ของ \(\square_g \Phi=J\)
\[
H(\kappa)=\mathcal A+\kappa^2W,\quad
\langle v,H'(\kappa)v\rangle_w=-2\langle v,\mathcal A v\rangle_w/\kappa<0,\quad
\mathrm{Res}\{-\langle g,H(s)^{-1} f\rangle_w\}
=-\frac{\langle g,v\rangle_w \langle v,f\rangle_w}{\langle v,H'(\kappa)v\rangle_w}.
\]
ค่าจากกริดแต่ละชุด, residual, overlaps, และ forced probes ด้านล่างขั้วอยู่ใน [ผลดิบ](fermi_response_results.json). อัตราโตไม่ใช่เวลาย้อนหลัง; ยิ่งขั้วมีอัตราโตสูง mode ยิ่งลดใน Minkowski exterior ตามระยะ จึงต้องรายงาน overlap แยกจากอัตราโต. ขอบกล่องเป็น approximation ของ Yukawa branch ไม่ใช่ผนังจริง. สำหรับพารามิเตอร์เดิม residue เล็กมาก การยิง forced probe ในระยะที่ตรวจถูกครอบด้วย regular background; ไม่อ้างว่าเส้น probe นั้น resolve residue เล็กได้

| แบบ | κR/c ตามลำดับกริด | residue จาก source→detector บนกริดสุดท้าย |
|---|---|---:|
| ช่วงยิงกว้าง | 1.365564 → 1.366670 → 1.366972; ขยายกล่อง \(6R\to10R\) เปลี่ยน \(5.3\times10^{-8}\) | \(1.555\times10^{-5}\) |
| พารามิเตอร์ตีพิมพ์ | 31.22233 → 31.27398 → 31.29341 | \(4.8\times10^{-13}\); เปลี่ยนราวปัจจัยสองจากกริดหยาบสุด จึงใช้เป็นขนาดคร่าว ๆ |

สำหรับชุดช่วงกว้าง การแก้ forced PDE โดยตรงเมื่อ \(s/\kappa=.99998\) ให้ \((s-\kappa)\mathcal{G}(s)=1.5764\times10^{-5}\), ต่างจาก residue ของ eigenfunction \(1.38\%\); ที่ .9999 ต่าง \(7.1\%\), สอดคล้องกับ regular background ที่ยังไม่หาย. \(\mathcal{G}=-\langle g,H(s)^{-1}f\rangle_w\). ขนาด growth-time ของชุดกว้างคือประมาณ \(0.732R/c\) ต่อ e-fold (ไม่ใช่ค่าที่วัดในแล็บ)

## 2. ขั้วกีดกันการตอบสนองที่มีขอบล่วงหน้าจำกัดและโตไม่เกิน exponential เดียว

ใน half-plane \(\Re s>0\), \(H(s)=[I+s^2(W-1)(\mathcal A+s^2)^{-1}](\mathcal A+s^2)\) เป็น analytic Fredholm family; local Rellich ให้ compact term. ถ้า \(s^2\) ไม่จริง สมการพลังงานทำให้ทั้ง \(\langle u,Wu\rangle_w=0\) และ \(\langle u,\mathcal A u\rangle_w=0\); จึงไม่มี kernel. ที่ root จริง \(s=\kappa\), \(PH'P=-2P\mathcal A P/\kappa<0\) บน eigenspace, ให้ขั้วอันดับหนึ่งแม้ kernel มีหลายมิติ. Elliptic unique continuation จากบริเวณ exterior เปิดทำให้ residue ส่งผ่านได้สำหรับคู่แหล่ง–ตัวรับทั่วไป (ไม่ได้รับรองว่าโปรไฟล์พิเศษทุกคู่ต้องเห็นขั้วทุกจุด)

Min–max ของ \(H_\kappa\) บน \(N\) trial functions ใน core ให้รากอัตราโตไม่จำกัด; ในช่วง \(\kappa\) กะทัดรัดใดที่ห่างศูนย์ จำนวน nonpositive modes จำกัดพร้อมกันด้วย Neumann bracketing. เมื่อความเร็วสูงสุดของการโตไม่เกิน \(e^{\sigma T}\) และ **ทั้ง field response ใน spatial norm ที่ระบุ** เป็นศูนย์สำหรับ \(T<-T_0\) สำหรับ \(T_0\) จำกัด, bilateral Laplace transform ต้อง holomorphic สำหรับ \(\Re s>\max(0,\sigma)\). ถ้าใช้ outgoing/Yukawa resolvent นี้และแหล่งภายนอกทั่วไปที่เห็นขั้วเหนือ \(\sigma\), เงื่อนไขดังกล่าวขัดกับการมีขั้ว. สำหรับ compact temporal pulse \(p\ge0\) ไม่เป็นศูนย์ \(\widehat p(\kappa)>0\) จึงไม่ตัดขั้วด้วยรูปพัลส์เอง. ผลนี้มีเงื่อนไขเรื่องคลาสสนาม ไม่อนุมานจาก trace ของตัวรับเพียงจุดเดียวโดยไม่พิสูจน์ resolvent representation

## 3. มีคำตอบเต็มของสเกลาร์ที่คืนสัญญาณก่อนพัลส์ได้ — ด้วยกฎเลือกคำตอบจากอนาคต

สำหรับแหล่งสองพัลส์ \(J_\pm=\pm f p(T)\), \(p\in C_c^\infty(0,1),\ p\ge0,\ \int p=1\), ใน gauge ของสมการ \(\square_g\Phi=J\) กำหนด \(Q=\langle Wv,\Phi\rangle_w\). ได้ \(Q''-\kappa^2Q=-\langle v,f\rangle_w(\pm p)\). ตัวเทียบเชิงตัวเลข [ผลดิบ](fermi_response_results.json) ให้ \(\Delta Q=0\) ก่อนส่งใน solution ที่ zero-before-source แต่โตภายหลัง; กฎ bounded ที่ **ทั้งอดีตและอนาคต** ให้ \(\Delta Q=\langle v,f\rangle_w e^{\kappa T}\widehat p(\kappa)/\kappa\) สำหรับทุก \(T<0\). \(Q\) เป็น projection ไม่ใช่บันทึกตัวรับ

ที่สำคัญ กฎ bounded นี้สร้าง weak scalar solution เต็มได้ ไม่จำกัดที่ projection: ใน \(\dot H^1_{\rm ax}\) พร้อม inner product \(\mathfrak a(u,v)=\int w\nabla\bar u\cdot\nabla v\), ใช้ closed form \(\mathfrak b(u,v)=\int wW\bar u v\) บน \(H^1_{\rm ax}\) แทนด้วย self-adjoint \(B\). เหตุผลคือส่วน \(W=1\) ปิดและเป็นบวก ส่วน \(W-1\) compact ใน energy norm โดย local Rellich/Sobolev. สำหรับสมการ \(B\Phi''+\Phi=p F\) (นิยาม \(F\) ให้แทน **แหล่งพร้อมเครื่องหมายลบ** ใน \(\square_g\Phi=J\)), ใช้ spectral multiplier:
\[
m_\beta(T)=
\begin{cases}
\frac{\nu}{2}\int e^{-\nu|T-s|}p(s)\,ds,&\beta<0,\ \nu=(-\beta)^{-1/2},\\
\nu\int_{-\infty}^T\sin[\nu(T-s)]p(s)\,ds,&\beta>0,\ \nu=\beta^{-1/2},\\
p(T),&\beta=0.
\end{cases}
\]
Integration by parts สำหรับ \(\beta>0\) ให้ \(m_\beta=p(T)-\int_{-\infty}^T\cos[\nu(T-s)]p'(s)ds\), บวก bound \(\sqrt{\beta}|m_\beta|\le\|p\|_1\); ทำซ้ำกับอนุพันธ์ได้. ดังนั้น \(\Phi=m_T(B)F\) และอนุพันธ์ถูกคุมทั้ง energy และ form norms; \(\beta m_\beta''=p-m_\beta\) ยืนยัน weak PDE. ก่อน onset เหลือแต่ negative spectral part; มันลงในอดีตจากอัตรา \(\kappa_1>0\), และ elliptic estimate ให้ \(H^2\) decay จึงไม่มี incoming scalar radiation ที่ \(\mathscr I^-\) ในคลาสนี้. แยก spectral band ที่เว้น \(\beta=0\) ตรวจ uniqueness ภายใต้ past global quiescence + future boundedness: positive modes harmonic ไม่อาจลู่ศูนย์ทั้งที่ไม่เป็นศูนย์, negative modes ตัด exponential ที่โตคนละทิศ. นี่เพิ่ม **เงื่อนไขคัดเลือก** ไม่ใช่ผลของ no-incoming-only

ground state ของ first negative mode เป็นบวกและ simple จาก Rayleigh, \(|v|\) และ elliptic maximum principle. สำหรับ nonnegative separated exterior smears \(f,g\) ทั้งสองเห็นโหมดแรก; โหมดถัดไป decay เร็วกว่าในอดีต. ดังนั้น **ค่าที่ตัวรับเต็มสมการต่างเครื่องหมายในอดีตภายใต้กฎ bounded ที่เพิ่ม** สำหรับ \(T<0\) ที่เร็วพอ (ไม่ได้ให้ค่า detector threshold เชิงอุปกรณ์). แต่สนามในอดีตก็แตกต่างกันที่แหล่งส่งเอง แม้ทั้งสองประวัติจะมี no incoming และสงบที่อดีตอนันต์เหมือนกัน. นี่ไม่ใช่การเลือกบิตสองแบบจากสถานะสนามร่วม ณ เวลาเตรียมจำกัด. การเลือกให้ส่งบิตตรงข้ามค่าที่อ่านก่อนหน้านั้นจะทำให้ prescription ดังกล่าวไม่มีประวัติสอดคล้องในตัวเทียบอุดมคติ ไม่ควรนับเป็นช่องที่ประกอบต่อกับกฎตอบกลับได้ทั่วไป

ถ้าไม่กำหนด future condition, การเติม homogeneous modes เปลี่ยนผลอ่านครั้งเดียวได้ตามใจ. สำหรับตัวรับทั่วไปที่เห็น \(n\) ค่า \(\kappa\) ต่างกัน, เมทริกซ์ \(e^{\kappa_i T_j}\) ที่ \(n\) เวลาต่างกัน invertible (ระบบ Chebyshev); จึงปรับเวกเตอร์ตัวอย่างจำนวนจำกัดได้โดยเปลี่ยน homogeneous state ภายใต้ no-incoming-only. **ไม่** อนุมาน density ใน trace ต่อเนื่อง หรือข้อสรุปเมื่อมีขอบพลังงานอิสระจากสมมติฐานนี้

งานใกล้เคียง: [Bachelot §§IV–V](https://www.numdam.org/item/SEDP_2001-2002____A7_0.pdf) ให้ outgoing exponential resonances และ scattering ในเทียบมาตรอีกชนิด; [Friedman–Morris](https://arxiv.org/abs/gr-qc/9411033) มีเงื่อนไขเอกฐานของ time tunnels ชุดอื่น. การให้ผล bounded และ pre-choice เป็นข้อสรุปทางคณิตศาสตร์ของฟังก์ชันเลือกคำตอบ ไม่ใช่ proof of physically selectable boundary conditions. สำหรับโพลาไรเซชันแม่เหล็กไฟฟ้าดู [บทพิสูจน์แยก](FERMI_MAXWELL_AXIS.md)

