# CHRONOS-X · ทดสอบแหล่งกำเนิดของผนัง Krasnikov ก่อนวงปิด

**ผลที่เปลี่ยนทางเลือก:** ผนังเดิมที่ให้เส้นทาง −5.5 เมื่อกำหนดว่าท่อคู่ก่อตัวแล้ว ใช้เฉพาะสนาม conformal ไร้มวลกับสสาร trace-free ไม่ได้ แม้เลือกสถานะหรือ curvature² counterterms ใหม่ภายใต้สมการที่ระบุ เครื่องหมายนี้ไม่หายเมื่อแก้แค่หน้าตัดกลม จากนั้นจึงทดสอบผนัง pp ที่เก็บกรวยแสง *ตามแกน* เดิมแต่มี trace เป็นศูนย์ พบว่า Minkowski in-vacuum ของแบบจำลอง pp แบบมีสมมาตรแน่นอนสร้างหางความเค้นนอกขอบ แม้เมตริกที่ลองตั้งให้แบนตรงนั้น ทั้งสองเป็นการตัดคู่ **แหล่งกำเนิด–เรขาคณิต** ไม่ใช่ข้อพิสูจน์ chronology protection ทั่วไปหรือหลักฐานการส่งข้อมูลย้อนหลัง

## 1. ตรวจ trace ทั้งผนังโดยไม่ตั้งสมมติฐานเกี่ยวกับสถานะ

ใช้ signature \( -,+,+,+ \), \(c_{\rm light}=1\), สมการ Einstein \(G_{ab}=8\pi G T_{ab}\) และย้าย finite curvature² terms ไปรวมฝั่งความเค้นด้วย convention เดียวกัน ตรึง \(G>0\) และ cosmological term สุทธิเป็นศูนย์ตามบริเวณแบน ให้ \(Y=(y,z)\) เป็นพิกัดขวาง Cartesian และ
\[
ds^2=-du^2-2F(Y)du\,dv+dY^2,\quad F=(1+k)/2>0,\quad p=\ln(2F).
\]
ช่วงที่ใช้เป็น plateau สถิตตามแนวแกน ไม่อนุมานสมการนี้ไปถึง cap หรือหน้าการก่อตัว พิจารณา \(F\) คงที่นอกบริเวณจำกัด หรือขอบที่ทำให้ flux ในสมการด้านล่างหายและปริพันธ์ลู่เข้า กำหนด \(S=\Delta_Y p,\ Q_2=|\nabla_Y p|^2,\ J=\operatorname{Hess}_Y p\). คำนวณจากเมตริกได้
\[
\begin{split}
\sqrt{-g}&=F,\quad R=-2S-\tfrac32 Q_2,\quad G_{uu}=-S-\tfrac14Q_2,\\
C_{abcd}C^{abcd}&=S^2/3,\qquad E_4=4\det(J+\nabla p\,\nabla p^{\mathsf T}/2),\\
FR&=-2\nabla_Y\cdot(F\nabla_Yp)+F Q_2/2,\\
FE_4&=2\nabla_Y\cdot(F\operatorname{cof}(J)\nabla_Yp),\quad
F\Box R=\nabla_Y\cdot(F\nabla_Y R).
\end{split}
\]
สุดท้ายใช้ divergence-free cofactor ของ Hessian ในสองมิติ และ \(\det(J+ww^{\mathsf T}/2)=\det J+\tfrac12 w^{\mathsf T}\operatorname{cof}(J)w\). นี่ใช้ได้กับหน้าตัดที่ไม่กลมด้วย ตัวตรวจสร้าง Christoffel และ Riemann จากบล็อกเมตริกเดิมโดยตรงแล้วหัก residual ด้วยพีชคณิต exact.

สำหรับ free massless conformal scalar \(c_{\rm A}=1/120,a_{\rm A}=1/360\); สำหรับชุดสนาม conformal parity-even ที่ trace มาตรฐานและ \(c_{\rm A}\ge0\) ให้ใช้ค่าสะสม \(-R/(8\pi G)=\hbar(c_{\rm A}C^2-a_{\rm A}E_4)/(4\pi)^2+\beta_{\rm eff}\Box R+T_{\rm extra}{}^a{}_a\). \(\beta_{\rm eff}\) เป็นค่าสุทธิรวมการเลือกสเกลและเทอม curvature² ในสมการแรงโน้มถ่วง ไม่กำหนดค่าเอง. [Décanini–Folacci, Phys. Rev. D 78, 044025 (2008), (111),(136)–(144)](https://arxiv.org/pdf/gr-qc/0512118v2). อินทิเกรตด้วย \(F\,d^2Y\) แล้วเทอม \(\beta_{\rm eff}\) และ \(a_{\rm A}\) หาย:
\[
\int F\, T_{\rm extra}{}^a{}_a\,d^2Y
= -\frac1{16\pi G}\int F Q_2\,d^2Y
  -\frac{\hbar c_{\rm A}}{3(4\pi)^2}\int F S^2\,d^2Y <0
\]
เมื่อผนังไม่คงที่ ในสมการนี้ใช้พิกัดที่มีมิติจริง ถ้า \(T_{\rm extra}\) trace-free ด้านซ้ายเป็นศูนย์ เกิดข้อขัดแย้งก่อนพูดถึงวงปิด การยอมให้หางที่สลายเร็วพอให้เทอมขอบหายไม่เปลี่ยนผล ส่วนสสารที่ให้ trace ลบจริงต้องผ่านทั้งปริพันธ์นี้ **และ** ส่วนเทนเซอร์ที่ต้องการพลังงานลบ ไม่ได้ผ่านโดยให้ trace ถูกเครื่องหมายเพียงอย่างเดียว

**ตรวจไขว้แบบ IVP ในรัศมี:** \(q=p',\ S=q'+q/r,\ E_4=(4qq'+2q^3)/r,\ \Box R=R''+(1/r+q)R'\). เมื่อ \(\beta_{\rm eff}\ne0\) สัมประสิทธิ์ของ \(p^{(4)}\) ใน \(\Box R\) เท่ากับ −2 ให้ ODE สี่อันดับที่แก้ต่อจาก flat jets ได้เฉพาะคำตอบคงที่ เมื่อ \(\beta_{\rm eff}=0\), อนุพันธ์ของ residual ที่เทียบกับ \(p''\) ณ flat jet เท่ากับ \(2/(8\pi G)\); พจน์ curvature² ให้ศูนย์ แตะ trace equation สาขาใกล้ flat jet จึงใช้ implicit-function theorem และ ODE uniqueness ได้ ผล uniqueness ต้องการเพียง **ด้านเดียว** ที่แบน exact และไม่ใช้เครื่องหมาย anomaly coefficient.

**ค่าผนังจริงในโครงการ:** \(\!I_1=\int rFq^2dr=5.27570377119\) ในพิกัดอ้างอิง, ขอบทุกโปรไฟล์ที่คง endpoints เดิม \(I_1\ge4(\sqrt{F_{\rm out}}-\sqrt{F_{\rm in}})^2/\ln(r_1/r_0)=2.41156989761\) จาก Cauchy–Schwarz. ต่อหน่วยมุม (ไม่รวม \(2\pi\)), เมื่อความยาวอ้างอิงเป็น \(L\) ที่ขยายทั้งรูปทรง ค่า trace เพิ่มที่ต้องจ่ายกับสนาม conformal หนึ่งชนิดคือ \(-0.104956791684/G-0.00977088988871\,\hbar/L^2\) ในปริพันธ์ขวางทางกายภาพ \(\int \rho F T^a{}_a d\rho\). การตรวจ adaptive เทียบ Gauss 160/256; ความต่างสูงสุด adaptive–256 ในปริพันธ์อ้างอิง \(4.55\times 10^{-13}\). เครื่องหมายหักล้างมาจากพีชคณิต ไม่ได้อนุมานจากความแม่น quadrature.

**เช็คแหล่งที่มี trace:** สำหรับ scalar ไร้มวลทั่วไป \(\xi\) มี \((3\xi-\tfrac12)\Box W\) โดย \(W=\langle:\phi^2:\rangle\), และ \(+\frac{\hbar}{2(4\pi)^2}(\xi-\frac16)^2 R^2\) เพิ่มใน anomaly. [Décanini–Folacci (80),(109)](https://arxiv.org/pdf/gr-qc/0512118v2). ถ้า \(W=W(r)\) และไม่มี net radial flux \([rF W']=0\) พจน์ใหม่จากสถานะหาย แต่พจน์ \(R^2\) เพิ่มภาระ จึงตัด minimal scalar ใน **คลาสสถานะย่อยนี้** ที่ทุกสเกลด้วย. ถ้าเป็น plateau รัศมีครบ แกน regular และ \(W\) bounded ใน flat exterior, trace ใน exterior ให้ \(W=b_0+b_1\ln r\), จึงบังคับ \(b_1=0\) (ใช้กับ nonconformal scalar เมื่อไม่มี trace อื่นใน exterior). ถ้าผ่อน boundedness หรือ stationarity ห้ามอ้างผลนี้: สำหรับ pure minimal ที่ \(W\) radial และแกน regular ต้องจ่าย \( [\rho F W']=0.209913583368/G+0.471453284808\,\hbar/L^2\) ในโปรไฟล์นี้. นี่เป็นเงื่อนไขจำเป็นของ Wick flux ไม่ใช่สถานะที่สร้างได้.

**แก้ conformal factor อย่างเดียว:** \(\widetilde g=\Omega^2 g\) รักษากรวยแสง และ \(\Omega=1\) นอกผนังรักษานาฬิกาสถานี; \(\Omega=F^{-1/3}\) ทำให้ \(\widetilde R=-\Omega^{-2}Q_2/6<0\) ในผนัง จึงห้ามนำเครื่องหมายของ \(\int FR\) ไปใช้กับ metric ใหม่โดยตรง. แต่ไม่มี smooth positive \(\Omega(Y)\) คงที่นอกผนังที่ทำให้ \(\widetilde R=0\) ทั้งหมด: ใส่ \(\Omega=F^{-1/3}\psi\), สมการ \((\Box_g-R/6)\Omega=0\) เป็น \(\operatorname{div}(F^{1/3}\nabla\psi)+F^{1/3}\psi Q_2/36=0\). อินทิเกรตแล้วเทอมแรกเป็นศูนย์ แต่เทอมหลังบวก. จึงยังเหลือ trace ที่สเกล \(L^{-2}\) บางจุดสำหรับ conformal reshaping **ทรงคงที่**; ไม่ตัดทุก metric ที่เปลี่ยนรูปตามสเกลหรือมี traceful matter.

## 2. Absolute QEI ของสนาม minimally coupled บนโดเมนก่อน onset

สร้างหนึ่งท่อบน \(\mathbb R^4\) ด้วย \(k=1+(k_{\rm wall}(r)-1)s(X)s(12-X)s(t-X-\sqrt{r^2+.01})\) ที่ \(s(z)\) เป็น smooth step จาก 0 ถึง 1 บน \([0,1]\); ยังเป็นเมตริกกำหนด ไม่ใช่ stress/actuator solution. กำหนดให้ท่อที่สองปิดสนิทใน collar ของ \(T=30\). ใช้ \(T=t-7X/8,\ a=(1+k)/2,\ b=a-1/8\) แล้ว
\[
g=-(dT+b\,dX)^2+a^2dX^2+dY^2,\quad
g^{-1}(dT,dT)=-1+(b/a)^2\le-15/64.
\]
เลือกอนาคตด้วย \(\partial_t\). จาก causal inequality ได้ \(dT\ge |d\mathbf X|/8\) และ \(|dY|/dT\le8/\sqrt{15}\). เส้น causal ที่มีปลาย \(T\) จำกัดต้องมีปลายพิกัดจำกัดใน spatial slice สมบูรณ์และต่อได้ จึงได้ Cauchy slices ก่อน \(T=30\), ไม่ใช่แค่มองไม่เห็นวงในภาพ. เส้นจากด้านหลัง \(T=30\) ไม่ย้อนข้าม collar นี้แบบ future-causal เพราะ \(dT>0\) ที่ interface.

ที่ \(t=24,X=6,r=5/8\) ผู้สังเกต \(K=\partial_t=\partial_u\) มี norm \(-1\) และเป็น geodesic เพราะ Killing norm คงที่ใน plateau. Endpoints ใน proper time \(\pm1/64\) ครอบ diamond ทั้งหมดใน \(T=[18.734375,18.765625]\), \(X=[5.875,6.125]\), \(r=[.5927251,.6572749]\), \(t=[23.875,24.125]\); switch argument เกินค่าที่ settle แล้วอย่างน้อย 16.08. ใช้ real smooth bump ที่ support ใน \(|\tau|\le1/128\) และ norm \(\int f^2d\tau=1\). สำหรับ absolute QEI แบ่ง \(f\) ด้วย finite quadratic partition \(\sum_i f_i^2=f^2\) ที่รองรับใน sufficiently small causally compatible globally hyperbolic convex-normal patches; ไม่อ้างว่า coordinate box ทั้งกล่องเป็น normal. [Fewster–Smith, Thm. 3.1, arXiv PDF Eq. (82)](https://arxiv.org/pdf/gr-qc/0702056v3). ใช้ local renormalization addition ตามนิยาม Eq. (21) ใน signature เดียวกัน ไม่แทนเครื่องหมาย \(Q\) ใน Eq. (82) ตรง ๆ (ดู [source screen](../../research-mission/krasnikov-qei-verification/PRIMARY_SOURCES.md)).

ขยายทั้งเมตริกและ causal schedule ด้วย \(g_\lambda=\lambda^2 g_*\), \(L=\lambda L_*\). Proper time, unit tetrad และ sampler ขยายเป็น \(\tau_\lambda=\lambda\tau_*,\,e_{\hat a,\lambda}=\lambda^{-1}e_{\hat a,*},\,f_\lambda=\lambda^{-1/2}f(\tau_\lambda/\lambda)\). สำหรับ free massless minimal field, \(W^{(2)}_\lambda=\lambda^{-2}W^{(2)}_*\) ส่งคลาส Hadamard ไปกลับได้; commutator Green kernel ก็สเกลเป็น \(\lambda^{-2}\). ที่ fixed renormalization length, world function \(\sigma_\lambda=\lambda^2\sigma\) ทำให้ Hadamard log มีพจน์ smooth เพิ่ม \(2\ln\lambda\,V\). พจน์นี้ใน bound Fourier ที่สมมาตรให้ค่า coincidence ของ differentiated kernel บน sampler; การลบ parametrix ให้เครื่องหมายลบ. ขอบแบบ signed ต่อสนามจึงได้
\[
\left\langle T_{\hat0\hat0}\right\rangle_f
\ \ge\ \frac{\hbar}{L^4}\big[J_*+b_{\log}\ln\lambda\big],\qquad
b_{\log}=-[D_{KK}V]/(4\pi^2)=(H^{(1)}_{KK}+2H^{(2)}_{KK})/(960\pi^2).
\]
\(J_*\) เป็นขอบจริงที่ยังไม่ได้ประเมิน, finite counterterms เปลี่ยน \(J_*\) แต่ไม่เปลี่ยน \(b_{\log}\) ภายใต้ prescription คงที่. ถ้าขยาย subtraction length ไปด้วยต้องเปลี่ยน curvature couplings ให้สมมูล ไม่ได้กำจัดผลทางฟิสิกส์. [Zahn 2026, §2 (14)–(19)](https://arxiv.org/pdf/2509.10360v3) · [Décanini–Folacci (79),(108)–(110),(143)](https://arxiv.org/pdf/gr-qc/0512118v2). ตัวตรวจได้ \(G_{KK}/(8\pi)=-3.49557166751\) ตรงกับผลผนังเดิม; \(b_{\log}=-0.313381089451\) จากทั้ง variation tensors และ \([D_{KK}V]=-[v_{0,KK}]+[v_1]-\Box R/48\), ไม่ใช้ \([v_1]\) อย่างเดียว.

สำหรับจำนวนสนามคงที่ \(N\) และแหล่งอื่นให้ \(T(K,K)\ge0\) ขณะสุ่มตัวอย่าง, เงื่อนไขจำเป็นคือ
\[
3.49557166751\, (L/\ell_P)^2\ \le\ N[-J_*-b_{\log}\ln(L/L_*)],\qquad \ell_P^2=G\hbar.
\]
จึงตกสำหรับ \(L\) ใหญ่พอเมื่อคัปปลิงและจำนวนสนามตรึง เพราะด้านซ้ายโตเป็น \(L^2\) แต่ขวาอย่างมากเป็นลอการิทึม. ไม่ใช่ผล short-sampling flat estimate และ **ไม่มี cutoff จำนวนจริง** จนได้ \(J_*\) รวม exact causal Green tail. [Everett–Roman §6](https://arxiv.org/pdf/gr-qc/9702049v1) เทียบ flat short-sampling; [Kontou–Olum 2015](https://arxiv.org/pdf/1410.0665v2) เทียบลำดับแรกใน curvature ไม่รับรอง remainder ของผนังนี้.

## 3. เปลี่ยนเรขาคณิตจริง: pp comparator ที่ผ่าน trace แต่ตก source gate

ให้ \(A(Y)=1/F(Y)\) และ \(\widehat g=-A\,du^2-2du\,dv+dY^2\). บล็อกตามแกนเท่ากับบล็อกเดิมหาร \(F>0\); ใช้ \(A=1/F\) รวม cap ได้ จึงรักษา norm sign/ทิศอนาคตของขาแกนเดิม ขาขวางที่ปลายและนาฬิกาภายนอกแบนเหมือนเดิม. ในเรขาคณิตคู่ที่ **กำหนดให้ก่อตัวแล้ว** จึงเก็บค่าคำนวณ −5.5 ได้; ไม่ได้อ้างกรวยแสงขวางเหมือนกัน. ค่า trace ของส่วน pp ที่ไม่ขึ้นกับ \(v\) เป็นศูนย์: ใช้ \(v'=u+2v\) เขียน \(\widehat g=-du\,dv'+H(u,Y)du^2+dY^2\), \(H=1-A\). \(R_{uu}=-\Delta_Y H/2\) และ \(R,R_{ab}R^{ab},R_{abcd}R^{abcd}\) เป็นศูนย์. Local finite \(R^2\) contribution หาย และ Ricci² contribution อยู่ในรูป local \(\Delta_Y R_{uu}\). รูปนี้ **ไม่ใช้ที่ axial cap ซึ่งขึ้นกับ \(v\)** และไม่ได้ superpose ท่อสองท่อในสมการคำนวณควอนตัม.

สำหรับ **หนึ่ง** smooth bounded pp wave ที่มี chart นี้ทั่ว เลือก \(T_{\rm pp}=v'+C u\), \(C>-\inf H\), จะได้ \(\widehat g^{-1}(dT_{\rm pp},dT_{\rm pp})=-4(C+H)<0\). จึงไม่มี CTC ใน single-pp model เอง แม้แกนมี coordinate advance. วงที่เกิดจากสองท่อสวนทางต้องเสีย global structure นี้; Minkowski in-region ตาม \(u\) ของ sandwich wave ไม่ใช่การก่อตัวจากอุปกรณ์จำกัดบน spacelike Cauchy slice.

นี่ทำให้ใช้แหล่งควอนตัมที่มีสมการอ้างอิงจริงได้: [Lousto–Mazzitelli, Phys. Rev. D 56, 3471 (1997), smooth pp Eq. (2.4), (3.1)–(3.4)](https://arxiv.org/pdf/gr-qc/9611009v2) ให้ massless free fields แบบ large-\(N\), Minkowski in-vacuum (ใช้ smooth incoming sandwich ที่ \(H=0\) ก่อนเปิดตาม \(u\)). ในช่วง plateau \(H=1-1/F\le0\), ใช้สมการของงานดังกล่าวโดยไม่ยกสมการ shock distribution ไปใช้นอกสมมติฐาน:
\[
T^q_{uu}=-\frac{N\hbar}{3840\pi^2}\Delta_Y^2\log(-\Delta_Y/\mu^2)H+
       \text{local terms}.
\]
นอก support, log kernel ใน 2D คือ \(-\int_0^\infty(4\pi t^2)^{-1}e^{-|Y-Y'|^2/(4t)}dt=-1/(\pi|Y-Y'|^2)\). กระทำ \(\Delta_Y^2\) ได้ \(-64/(\pi|Y-Y'|^6)\). local terms หายที่ exterior และ
\[
T^q_{uu}(Y)=\frac{N\hbar}{60\pi^3}
          \int \frac{H(Y')}{|Y-Y'|^6}\,d^2Y'<0.
\]
ที่ \(r/L=1.5\) ได้ \(-0.00178785560193\,N\hbar/L^4\) จาก radial kernel และตรวจซ้ำโดยอินทิเกรตมุมตรง; ไกลออกไปเป็น \(r^{-6}\) เมื่อ \(\int H\ne0\). ไม่มี local renormalization ที่ลบหางนอก support ได้. แบบจำลองจึงตกถ้าทั้งผนังและ classical source ต้อง compact: สำหรับ \(H\) compact ใด ๆ ที่ไม่เป็นศูนย์ ยังเห็นข้อห้ามจาก \(|k|^4\ln|k|^2\,\widehat H(k)\) ที่ไม่ analytic ที่ศูนย์ แต่ Fourier transforms ของผลต่าง compact ทั้งสอง analytic. สำหรับโปรไฟล์ที่มีเครื่องหมายนี้ แม้ยอมให้ classical tail ชดเชยก็ต้องมี \(T^{\rm cl}_{uu}>0\) ด้านนอก แต่ \(\int T^{\rm cl}_{uu}\,d^2Y=0\) เพราะทุก term มี multiplier ลู่ศูนย์ที่ \(k=0\) และหาง integrable. จึงต้องมี classical \(T_{uu}<0\) ที่อื่น ขัด NEC ของ classical source. นี่คือการใช้ nonlocal vacuum polarization จริงตามโมเดลที่ตีพิมพ์ ไม่ใช่การสั่ง \(\langle T\rangle=G/(8\pi G)\). ผลที่รายงานว่า vacuum stress หายใน [Gibbons (1975), บทคัดย่อผู้ตีพิมพ์](https://link.springer.com/article/10.1007/BF01629249) ศึกษา gravitational plane sandwich wave กับ scalar มีมวล ไม่ได้ให้ผลศูนย์สำหรับ pp wall ที่มี \(\Delta_Y H\ne0\) ในงานนี้. SciSpace ใช้เป็นตัวหา lead; ข้อสรุปใช้ต้นฉบับและผู้ตีพิมพ์.

**ตรวจ cap จริงในครอบครัวเมตริกเดียวกัน:** ให้ \(\widehat g=-2du\,dw+H(u,w,Y)du^2+dY^2\) โดย \(w=v'/2\) และยอมให้ \(H\) ขึ้นกับ \(w\). ไม่ใช้สมการสุญญากาศข้างบนในกรณีนี้. Tensor check ให้ \(R=\partial_w^2 H,\ C^2=R^2/3,\ E_4=0,\sqrt{-g}=1\) และ \(\Box R=-2\partial_u\partial_wR-\partial_w(H\partial_w R)+\Delta_YR\). เมื่อ \(H\) เรียบและ compact ใน \((w,Y)\) ที่แต่ละ \(u\), โดยปิดสนิทที่ปลายและขอบขวางอย่างสม่ำเสมอในช่วง \(u\) ใกล้เคียง, \(\int R\,dw\,dY=\int\Box R\,dw\,dY=0\). ถ้ามีแต่แหล่ง conformal มาตรฐานที่ \(c_{\rm A}>0\) ร่วมกับสสาร trace-free, สมการ trace จึงบังคับ \(\int (\partial_w^2H)^2=0\); \(H\) ต้อง affine ใน \(w\) และ flat caps บังคับ \(H=0\). นี่ตัดการประกบปลายแบบ Kerr–Schild null เดิมสำหรับคลาสแหล่งนี้ แม้ **plateau** จะมี trace ศูนย์. ถ้ามี traceful source หรือ Wick-square flux สามารถเปลี่ยนเงื่อนไข แต่ต้องจ่ายปริพันธ์ติดลบตาม anomaly และผ่านองค์ประกอบเทนเซอร์จริง. ไม่ขยายผลไปถึง cap ที่เปลี่ยนบล็อกขวางหรือเปลี่ยน null structure.

**ขั้นต่อไปที่ตัดสินได้:** ใน smooth single-pp incoming sandwich เดิม ทดสอบหนึ่งคลาส non-vacuum Hadamard ที่ invariant ตาม null Killing \(\partial_v\), แยก zero-null-momentum sector จาก \(p_v\ne0\): คู่สมการต้องมี \(T_{vv}=0\) พร้อมแก้หาง \(T_{uu}\) และคง boundary inputs เดิม. ถ้าคลาสนี้ผ่านจึงนำไปลอง finite caps ที่เสียสมมาตร; ถ้าตกให้เลิก geometry–source combination นี้ ไม่ปรับ vacuum counterterms เพื่อกลบผล. ไม่มีผลสำหรับ full capped pair, ความผันผวนของ stress, การเตรียมสถานะ หรือบิต 0/1 ที่มาถึงก่อนส่ง. [ผลตัวเลข](../../research-mission/krasnikov-qei-verification/results.json) · [รันซ้ำ](../../research-mission/krasnikov-qei-verification/verify_wall.py) · [Symbolic](../../research-mission/krasnikov-qei-verification/symbolic.py) · [หลักฐาน](../../research-mission/krasnikov-qei-verification/VERIFICATION.txt) · [กระดาษต้นฉบับ](../../PAPER/krasnikov-qei/MANIFEST.json).
