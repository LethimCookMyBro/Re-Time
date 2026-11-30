# การตอบสนองหลังชนของวงแหวนคู่: แรงไทดัลอันดับสองที่แกน

**ผลนี้คำนวณการชนของคู่ข้อมูลวงแหวนโดยตรงในขอบเขตสนามอ่อนอันดับสอง (2PM)** ไม่ใช่การให้ลำทั้งสองผ่านกันบนเมตริกผลบวกและไม่ยกผลจาก Milne แบนมาใช้แทน. วงแหวนสองแบบที่สนามขาเข้าในโพรงและด้านนอกตรงกันยังให้แรงไทดัลกลางต่างกันหลังขอบอยู่ในกรวยอดีต. ความต่างของแรงสิ้นสุดในเวลาอันจำกัดที่อันดับนี้ แต่ทิ้งความต่างของความเร็วสัมพัทธ์ของมวลตกอิสระไว้. ไม่ใช่ผลของการชนที่แรงพอให้เกิด horizon และไม่ใช่การรับข้อมูลก่อนส่ง.

## ข้อมูลและลำดับการขยาย

ใช้ \(G=c=1\) และวัดระยะ/เวลาเป็นหน่วยความหนาพัลส์ \(\ell,\ell/c\). ในพิกัด \(u=t-z,\ v=t+z\), \(\eta=-du\,dv+dx^2+dy^2\) จึง \(\eta_{uv}=-1/2\). เขียน \(g=\eta+\varepsilon h_1+\varepsilon^2 h_2+\cdots\) โดย \(h_1=H(u,x,y)du^2+K(v,x,y)dv^2\), และ \(H,K\) เป็น exact Brinkmann inputs เมื่อมีลำเดียว. ตรึงไม่มีคลื่นปฏิสัมพันธ์ขาเข้าเพิ่มที่อันดับสอง. \(\varepsilon\) เป็นตัวคูณความแรงร่วมที่ต้องเล็กใน causal domain ที่ใช้; ไม่ได้สมมติว่า \(\varepsilon\log r\) เล็กสม่ำเสมอที่อนันต์. ใช้ข้อมูลที่เตรียมด้วยคำตอบลำเดี่ยว ไม่ได้จำลองอุปกรณ์ปล่อยลำหรือเตรียม isolated asymptotically flat infinity. การใช้ wave equation กับ retarded Green function ใน perturbative Einstein มีกรอบเดิม เช่น [Pati–Will](https://doi.org/10.1103/PhysRevD.62.124015); การคำนวณด้านล่างเป็น projection โดยตรงของ Ricci สำหรับข้อมูลนี้ ไม่ได้ใช้สมมติฐานความเร็วต่ำของงานดังกล่าว.

เลือกคู่ radial perturbations \(P_\pm(r,\theta)=p(r)+q(r)\cos2\theta\pm\eta_a g(r)\) จาก [ข้อมูลวงแหวนคู่](EDGE_CAUSAL_GATE.md), \(\eta_a=1\) เป็นตัวปรับรูปร่างไม่ใช่ \(\varepsilon\), และ \(g\) รองรับเฉพาะ \(2<r<2.8\). ทั้งสองแบบมี \(T_{uu}^{(1)}\ge0\), สเปกตรัมเชิงมุมเดียวกัน, พลังงานต่อ wavefront เท่ากัน และเมตริกนอกชั้นเหมือนกัน. ในแต่ละการเตรียมให้สองลำตรงแกนและจัดแกนโพลาไรซ์ตรงกัน, \(H=f(u)P_\pm,\ K=f(v)P_\pm\); \(f\) เป็น C∞ bump normalized ของโครงการ รองรับ \(0<s<1\) และสมมาตรรอบ \(1/2\). นี่คือการเลือก waveform ตกลงกันเพื่อวัด impulse ที่อันดับสอง ไม่ใช่ waveform ที่ปรับให้ \(k=1\) ในแบบจำลองระนาบแรงก่อนหน้า.

### สสารไม่ได้ถูกตรึงไว้

สมมติ Einstein–null dust สองกระแสที่อนุรักษ์แยกกันและไม่กระเจิงกันโดยตรง. สำหรับลำ \(u\), เฟสเป็น \(\phi=u-\varepsilon I_K+O(\varepsilon^2)\), \(I_K=\int_{-\infty}^v K(w,\mathbf x_\perp)dw\), จาก eikonal \(g^{ab}\partial_a\phi\partial_b\phi=0\). เลือก future ray \(k=-g^{-1}d\phi\); \(k_0=2\partial_v\), \(\delta k=2K\partial_u+\nabla_\perp I_K\cdot\partial_\perp\). สำหรับความหนาแน่น \(\varepsilon\rho_1+\varepsilon^2\rho_2\), จาก \(\nabla_a(\rho k^a)=0\) และ \(\mathrm{tr}_\eta h_1=0\):
\[
2\partial_v\rho_2=-2K\,\partial_u\rho_1
-\nabla_\perp\cdot(\rho_1\nabla_\perp I_K).
\]
แก้โดยข้อมูล correction เป็นศูนย์ก่อนอีกลำถึง; สลับ \(u,v\) สำหรับอีกลำ. \(T^{(2)}_{uu},T^{(2)}_{uv},T^{(2)}_{ui}\) จึงไม่เป็นศูนย์ทั่วไป แต่ **\(T^{(2)}_{ij}=0\) สำหรับ \(i,j=x,y\)** เพราะความหนาแน่นเริ่มอันดับหนึ่งและแต่ละโมเมนตัมขวางเริ่มอันดับหนึ่ง จึงเป็นอันดับสามเมื่อคูณกัน. Trace ของ null dust เป็นศูนย์ในเมตริกเต็มทุกอันดับ. ความสอดคล้องของแหล่งอันดับสองกับ contracted Bianchi มาจากการขนส่งนี้; การแยกสมการเฉพาะ observable ต่อไปนี้ไม่ได้สมมติ \(T_2=0\). แบบจำลองไม่ได้ครอบคลุมการแทรกสอด coherent EM หรือหลัง caustic. [Touati, Eq. (1.4)](https://arxiv.org/abs/2402.17530) · [Spirin–Tomaras, §3](https://arxiv.org/abs/1512.08012)

## สมการความโค้งที่ไม่ต้องเลือกเกจอันดับสอง

สำหรับบล็อก \(q_{ab}=g_{ab},\ a,b=u,v\) ของผลบวกขาเข้า, geometry ส่วนขวางให้
\[
 R^{\rm quad}_{ij}
 =\left[-\tfrac12\partial_i\partial_j\log|\det q|
   -\tfrac14\operatorname{tr}(q^{-1}\partial_i q\,q^{-1}\partial_j q)\right]_{\varepsilon^2}
 =2(HK)_{,ij}-(H_iK_j+H_jK_i),
\]
โดยด้านซ้ายหมายถึง **สัมประสิทธิ์** \(\varepsilon^2\) ของนิพจน์ทั้งหมด. นิยาม \(\mathcal L(S)=\partial_{xy}S_{xy}-(\partial_{yy}S_{xx}+\partial_{xx}S_{yy})/2\). มันล้าง symmetrized gradients จึงล้างพจน์เกจทั้งหมดเมื่อใช้กับ \(R^{\rm lin}_{ij}[h_2]\), เหลือ \(-\Box\,\mathcal L(h_2)/2\). ในผลบวกขาเข้า \(R_{xyxy}=0\) ตรงตัว (transverse metric คงที่และ \(\Gamma^\alpha_{ij}=0\)); ดังนั้น \(C=\mathcal L(h_2)\) คือสัมประสิทธิ์ความโค้งจริง ไม่ใช่ \(h_{ij}^{TT}\) ดิบ. แทน \(R^{\rm lin}_{ij}+R^{\rm quad}_{ij}=0\) ได้
\[
\Box C=-2D,\qquad D=(\Delta_\perp H)(\Delta_\perp K)-\operatorname{Hess}_\perp H:\operatorname{Hess}_\perp K,\quad
\Box=-4\partial_u\partial_v+\Delta_\perp.
\]
กล่าวอีกอย่างคือ contribution ที่เป็นสองอนุพันธ์ของ \(HK\) หักล้าง แต่ Hessian mixed determinant ยังเป็นแหล่งจริง. หน่วยของ \(C\) คือ \(\ell^{-2}\) เมื่อคืนหน่วย. ในโพรงสุญญากาศใช้ Ricci-flat identities ในเฟรม orthonormal ของนาฬิกากลางที่เตรียมจากเขตราบ: \(R_{\hat0\hat z\hat0\hat z}=-R_{\hat x\hat y\hat x\hat y}\). สมมาตรตาม \(x,y,z\) ให้แกนเป็น geodesic และกำหนดทิศขาของเฟรม. \(C\) เริ่มอันดับสอง จึงใช้ค่าเวลาเฉพาะ leading \(t\) ได้ที่อันดับนี้; หลังพัลส์ท้องถิ่น \(R^{(1)}\) เป็นศูนย์ในละแวกนาฬิกายิ่งตัดความกำกวมจากการจับคู่เกจ. นิยามสัญญาณที่รายงานเป็น \(E_{zz}=-\varepsilon^2 C+O(\varepsilon^3)\) ไม่ใช่ scalar อันดับสองที่ได้จาก \((R^{(1)})^2\) และไม่ใช่ข่าวของ Bondi.

## อินทิกรัลกรวยอดีตและการตรวจคนละพิกัด

ไม่มีข้อมูลความโค้งผสมขาเข้า ให้ \(C=(2\pi)^{-1}\int D(t-d,\mathbf r')d^3r'/d\), \(d=|\mathbf r-\mathbf r'|\). ที่แกน \(z=0\), เปลี่ยนไป \(u,v\) ของเหตุแหล่งในกรวยแสง: \(r^2=(t-u)(t-v)\) และ \(r\,dr\,dz'/d=du\,dv/2\). ดังนั้น
\[
 C(t)=\tfrac12\int_0^{\min(1,t)}du\int_0^{\min(1,t)}dv\ f(u)f(v)\ \langle D_P(r,\theta)\rangle_\theta .
\]
โดย \(D_P=2\det(\operatorname{Hess}_\perp P)\) หลังแยก temporal factors. คำนวณ \(p'\) และ \(q\) ผ่าน moments ของ density:
\[
 p'(r)=-\frac{16\pi m_0}{r}\int_0^r s\sigma(s)ds,\quad
 q(r)=4\pi m_2\left[r^{-2}\int_0^r s^3\sigma(s)ds+r^2\int_r^\infty\sigma(s)\frac{ds}{s}\right].
\]
โดย \(\sigma(r)\) และ \(m_0,m_2\) ใช้จากข้อมูลเดิม. ตรวจใน core \(q=\kappa r^2\) ให้ \(C=-4\kappa^2[\int^t f]^2\), ตรงกับ mixed tidal term จากคำตอบระนาบ Rosen. หลังพัลส์แต่ก่อน \(t=2\), ทั้งคู่ได้ \(C=-.64\) เมื่อ \(\kappa=.4\). นี่คือการควบคุมคนละแบบกับผลต่างศูนย์เพราะข้อมูลตรงกัน.

ค่าเฉลี่ยเชิงมุมของผลต่าง \(\Delta D_P=4\eta_a(p'g')'/r\): การผสม radial contrast กับ \(\cos2\theta\) หายไปใน projection แบบ scalar นี้ (ไม่ใช่ว่าไม่มีผลในทุกองค์ประกอบของ Weyl). จึงตรวจซ้ำได้โดยไม่ลบคำตอบขนาดใหญ่:
\[
 \Delta C(t)=4\eta_a\int_{2}^{2.8}dr\, (p'g')'\int_{-.5}^{.5} dz'\
 \frac{f(t-d-z')f(t-d+z')}{d}.
\]
เส้นแสงจาก support ของผลต่างให้ \(\Delta C=0\) สำหรับ \(t\le2\) หรือ \(t\ge3.8\) ที่ 2PM: \(d+|z'|>2\), และ \(d+1-|z'|<3.8\) ในส่วนที่ไม่เป็นศูนย์. หลัง \(3.8\) **ผลต่าง** หาย ไม่ได้แปลว่าความโค้งร่วมจากหางสนามของทั้งคู่หาย. ข้อสรุปเวลาใช้ support ในพื้นหลัง Minkowski ที่อันดับนี้ ไม่รับประกันว่า wavefront เต็มทุกอันดับไม่เลื่อน.

ที่ \(t=2.80\) ได้ \(\Delta E_{zz}/\varepsilon^2=-6.881713892\times10^{-3}\) ในหน่วย \(\ell^{-2}\) (นิยาม \(\Delta=+\) ลบ \(-\)); พบสลับเครื่องหมายระหว่างช่วงที่ขอบส่งผล. ความต่างที่ไม่เป็นศูนย์ในโพรงหลังพัลส์ท้องถิ่นสิ้นสุดเป็นการตอบสนองหลังชนจริงที่อันดับนี้ ไม่ใช่การอ่าน \(T_{uu}\) จากพัลส์เดิมบนแกน.

### ความจำของตัวตรวจแรงไทดัล

ใช้ longitudinal Jacobi separation ของมวลอิสระที่เริ่มนิ่งเทียบกันในเขตราบ. \(E_{zz}^{(1)}=0\) จึง \(\Delta\dot{\xi}/\xi_0=\varepsilon^2 I+O(\varepsilon^3)\) หลังความต่างแรงหมด, \(I=\int \Delta C\,dt\). ผลคือ \(I=+2.518635898\times10^{-4}\) ในหน่วย \(c/\ell\) ของ fractional velocity. อินทิกรัลตัดเวลาสลับลำดับกับกรวยได้เพราะ paired support จำกัด. สำหรับ \(I(z')=\int f(s-z')f(s+z')ds\), การกระจายมีศูนย์ที่ \(s=.5\). จึง \(\int t\Delta C\,dt=I/2\) ในหน่วยไร้มิติ: เทอม \(d\) ใน first moment หัก \(1/d\) แล้วหายด้วย \(\int (p'g')'dr=0\). ที่ \(t=4\), \(\Delta \xi/\xi_0=8.815225643\times10^{-4}\varepsilon^2+O(\varepsilon^3)\). นี่เป็นการแยกแยะการเตรียมขอบสองแบบจากการวัด *หลัง* สัญญาณถึง ไม่ใช่บิตที่เปลี่ยนประวัติของการเตรียมเดียวกัน. การเจริญของ Jacobi displacement ตามเวลาใช้เฉพาะหน้าต่างที่ perturbation ยังเล็ก ไม่ extrapolate ถึงอนันต์.

## ขั้นถัดไป

ใช้ทั้งเส้นสัญญาณก่อน–หลังขอบและ velocity memory เป็น benchmark ให้ solver ที่วิวัฒน์ Einstein พร้อม eikonal/transport ทั้งสองกระแส. ตรวจ scaling \(\Delta E_{zz}\propto\varepsilon^2\) ด้วย nonlinear runs ที่ resolutions ต่างกัน แล้วจึงค่อยเปลี่ยนจากพัลส์ทดสอบไป waveform ที่ให้ \(k=1\) ในแบบระนาบ. หาก solver ไม่ทำซ้ำขอบการมาถึงหรือผลตอบสนองอันดับสอง ให้แก้ constraints/gauge/caustic handling ก่อนตีความอะไรเกี่ยวกับการต่อ horizon. ผลปัจจุบันไม่บอกทิศทางของ curvature ตอน \(\varepsilon\) ใหญ่ และยังไม่ทดสอบเส้นทางไปถึงสถานีภายนอกหรือย้อนอดีต. [แหล่งปฐมภูมิและ prior art](../../research-mission/annular-2pm-verification/PRIMARY_SOURCES.md)
