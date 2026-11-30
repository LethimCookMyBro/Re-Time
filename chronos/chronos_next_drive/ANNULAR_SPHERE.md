# Annular chronology branch: an exact untrapped collar and a classical-operation gate

**ข้อสรุป:** ปัญหาเครื่องหมายของ null expansions บนผิวก่อนหน้าไม่ใช่ข้อห้ามของเรขาคณิตขาเข้าทั้งหมด เราสร้างผิวใหม่ที่เครื่องหมายถูกต้องทั้งชั้นรัศมีและคำนวณประจุ nonlinear ได้ แต่ความเรียบอันดับสูงใน gauge ที่เลือกยังห่างจากเงื่อนไข perturbative gluing มาก นอกจากนี้ การต่อภายนอกสำเร็จอย่างเดียวก็ไม่เปิดทางส่งบิตก่อนส่งสำหรับอุปกรณ์แบบคลาสสิกที่อยู่ในขอบเขตกะทัดรัดของกาลอวกาศตามเงื่อนไขด้านล่าง

## 1. เปลี่ยนผิวโดยไม่เปลี่ยนสสารหรือความโค้งของ pp-wave

ในแขน $ds^2=-du\,dv+dx^2+dy^2+\varepsilon P(x,y)f(u)\,du^2$ เลือกค่าคงที่ $P_\star\le0$ แล้วใช้ $U=u,\ V=v-\varepsilon P_\star F_0(u)$ โดย $F_0'=f$, $F_0=0$ เมื่อ $u\le0$. ใช้การสลับ $u,v$ สำหรับแขนอีกข้าง และให้ $T=(U+V)/2,\ Z=(V-U)/2$. บนแขน $U>0,V\le0$ การย้อนพิกัดให้ $v=V+\varepsilon P_\star F_0(U)\le0$ จึงอยู่ในบริเวณคำตอบแขนเดียวเดิมจริง ทั้งสองแขนและ vacuum มาชนกันอย่างเรียบเพราะ pulse มีอนุพันธ์ทุกอันดับเป็นศูนย์ที่ฟรอนต์

ในบริเวณนี้ metric ใหม่มี $W=\varepsilon(P-P_\star)f(T\pm Z)$; $\partial_i\partial_jP$ และ Ricci ของสสารเดิมไม่เปลี่ยน การลบค่าคงที่จึง **ไม่ใช่การตัดหาง log หรือแก้ Einstein source**. ผิว $T=0,\ x^2+y^2+Z^2=a^2$ เป็น embedding ใหม่ ต่างจากทรงกลมใน radial chart เดิม ไม่ใช่การเปลี่ยนพิกัดบนผิวกายภาพเดียวกันเพื่อให้เครื่องหมายเปลี่ยน. ที่ $T=0$ สสารทั้งสองแขนอยู่ใน $r_\perp\le R+w=2.8,\ |Z|\le1$; ทุกผิว $a>\sqrt{2.8^2+1}$ จึงล้อมสสารและอยู่ในสุญญากาศ. ไม่ขยาย ansatz นี้เข้า overlap ของคำตอบจริง

ค่าที่ใช้คงที่ข้ามชั้นรัศมี: $P_\star=-12.5089308488$ คือ monopole ที่เส้นศูนย์สูตร $a=8$. จากขอบ Poisson บนทั้งลูกบอล $a\le 8.25$ ได้ $-g^{TT}=1+W\ge0.506766$ ที่ $\varepsilon=.03$. เงื่อนไขนี้จำกัดในกล่องทางกายภาพ ไม่รับประกันที่อนันต์

## 2. ขอบเขตเครื่องหมายทั่ว collar และประจุ nonlinear ของผิว

เลือก $\chi_\pm=\pm h-K_S$ ตาม $K=-g(\nabla n,\cdot)$ และ $\theta_\pm=\pm H_S-\operatorname{tr}_S K$. บนแถบ pulse ให้ $p=Z/a$, $L=1+W$, $S=1-p^2W/L$, $A=\gamma^{-1}-(\gamma^{-1}m)\otimes(\gamma^{-1}m)/S$, โดย $m=(x,y,Z)/a$. เขียน $D_\perp=m_\perp\cdot\nabla_\perp W$. จาก spatial Christoffels ของ $\gamma=\operatorname{diag}(1,1,L)$ และ $W_Z=\sigma W_T$ เมื่อ $\sigma=\operatorname{sgn} Z$:

$$\begin{aligned}
H_S&=\frac{\operatorname{tr}_\delta A/a+(p^2/(L^2 S)+A_{zz}/2)D_\perp-(p/2L)A_{zz}W_Z}{\sqrt S},\\
\operatorname{tr}_S K&=\frac{-\sigma pD_\perp/(LS)+A_{zz}W_T/2}{\sqrt L},\qquad A_{zz}=\frac{1-p^2}{LS}.
\end{aligned}$$

ถ้า $|W|\le d$, ใช้ $1-d\le LS\le1+d$, $\operatorname{tr}_\delta A\ge2/(1+d)$ และขอบ $|D_\perp|,|W_T|$ จาก Poisson moments. ประเมิน integrals ด้วยสี่เหลี่ยมบน/ล่างแยกช่วงเพิ่มและลดของ bump; ใช้ $v=3+\sqrt3$ ใน $\max |f'|= v^2\sqrt{1-4/v}\exp(-v)/\mathrm{NORM}$ และเผื่อ roundoff. ผลคือ **$\theta_+\ge0.01663798,\ \theta_-\le-0.01663798$ ตลอด $7.75\le a\le8.25$** สำหรับ model coefficients เดิม ไม่ใช่อาศัยเครื่องหมาย ณ จุดตัวอย่างอย่างเดียว; ขอบนี้ไม่ได้พิสูจน์ด้วย directed-rounding interval arithmetic. บนผิว $a=8$ ตัวอย่างละเอียดให้ $\theta_+\in[.173473,.273616]$, $\theta_-\in[-.266774,-.184776]$. ผิวเดิมที่ \(\varepsilon=.03\) มีทั้งสองเครื่องหมายในแต่ละ expansion

ใน round angular labels และ null lapse $\Omega=1$ กำหนด $\varphi=(\det q/\det q^\circ)^{1/4}$, $\eta_A=K(X_A,s)$ และใช้ [Czimek–Rodnianski, Definition 1.5](https://arxiv.org/pdf/2210.09663v1) ไม่ใช้ Hawking mass แทนประจุ:

$$B_A=\tfrac12\varphi^3(\partial_A\theta_++\theta_+\eta_A),\qquad
{\cal M}=\varphi^3(K_G+\theta_+\theta_-/4)-\varphi\,\operatorname{div}_q B.$$

ใช้ sectional curvature exact ของ pp และ null Gauss identity แทนการดิฟเฟอเรนเชียลเมตริกมุมสองครั้ง คำนวณ scalar projection ของ divergence ด้วย integration by parts ใน $d\Omega^\circ$; magnetic/electric dipoles ใช้ round pairing ของ $B_A$. Flat, dipole และ Schwarzschild controls แยก sign/normalization; centered Schwarzschild ให้ $E_{\rm raw}=2\sqrt{4\pi}M$. ที่ $a=8,\varepsilon=.03$ ได้ $E_{\rm raw}=.69077499965$, $\mathbf P,\mathbf L,\mathbf G$ สอดคล้องศูนย์ถึง $2.2\times10^{-10}$, และ $E_{\rm raw}/(2\sqrt{4\pi})=.09743201484$ **เป็นค่าเทียบ normalization ของ Schwarzschild ไม่ใช่มวล ADM**. ที่ $\varepsilon=10^{-6}$ ได้ \(E_{\rm norm}/\varepsilon=2.5997489\) เทียบ first variation 2.5997242; ที่ .03 ค่า normalized nonlinear ไม่เท่าการประมาณเชิงเส้น. ลองปลายมวล .125 ให้ $\Delta E_{\rm raw}/a=.02443149>0$ แต่ผ่านเพียงเครื่องหมายของ charge gap

## 3. อุปสรรคที่ประจุอันดับต่ำมองไม่เห็น

Definition 2.4 ของ [Czimek–Rodnianski](https://arxiv.org/pdf/2210.09663v1) ต้องการ $H^6$ ของ $\Omega\,\mathrm{tr}\chi$ บน round reference พร้อมส่วนประกอบอื่น. หลัง rescale ให้ $a=1$, ใน gauge นี้ให้ $h=a\theta_+-2$. ด้วยการหดดัชนีสามคู่บนผิวสองมิติ $\|\Delta^3 h\|_2\le2^{3/2}\|\nabla^6h\|_2$; project ไปที่ฮาร์มอนิกจริง $Y_{\ell0}$ แล้วใช้ $\Delta Y_{\ell0}=-\ell(\ell+1)Y_{\ell0}$:

$$\|x-x_{\rm flat}\|_X\ge\|\nabla^6 h\|_2\ge
\frac{1}{2^{3/2}}\left[\sum_{\ell=0}^{96}\{\ell(\ell+1)\}^{6}
|\langle h,Y_{\ell0}\rangle|^2\right]^{1/2}.$$

ได้ขอบล่าง **\(1.0366\times10^{10}\)** แม้ \(L^2(h)=.33953\); เมื่อเพิ่ม resolution ผลขอบล่างต่างเพียงระดับ \(10^{-15}\) แบบสัมพัทธ์ในรันนี้ (ไม่ใช่ rigorous integration error bound). ตัวชี้วัดอีกตัวจาก $a^2\theta_+\theta_-+4$ ซึ่ง invariant ภายใต้การ boost null normals บนผิวเดิมมีขอบล่าง $H^4$ **\(5.2003\times10^6\)** ใน angular labels นี้. การเปลี่ยน $\Omega$ หรือ relabel พิกัดมุมอาจเปลี่ยนการทดสอบ norm จึงไม่ใช่ข้อห้าม gluing ทุก gauge. ใน sweep 16 ผิวผ่านเครื่องหมายเชิงวิเคราะห์ 9 ผิว; ผิวที่ขอบล่างน้อยสุดที่ทดสอบ $a=4.5,T=0$ ยังให้ **\(2.4550\times10^9\)**. ผลนี้เป็นเหตุผลเชิงตัวเลขที่จะ **ไม่ใช้ทฤษฎีบทสนามอ่อนกับข้อมูล finite-amplitude นี้ทันที** แม้เครื่องหมายและ charge gap ผ่าน

[ผลรัน](../../research-mission/annular-sphere-verification/sphere_results.json) · [audit gauge](../../research-mission/annular-sphere-verification/GLUING_GAUGE.md) · [ตัวสร้างชุดข้อมูลมุมของผิว](../../research-mission/annular-sphere-verification/run.py) (ไฟล์ NPZ ดิบเก็บใน workspace ต้นฉบับ): ส่งออก $q,\chi_\pm,\Omega,\eta,\alpha,\underline\alpha,\rho$; ยืนยัน trace-free ของ Weyl polarizations และ \(\rho=-R_T\) ใน vacuum. ยังไม่ส่งออก null lapse jets, ไม่ประเมิน $X$ ครบ, ไม่ integrate characteristic transition

## 4. ผลต่อการย้อนอดีต: เกณฑ์อุปกรณ์คลาสสิกแบบจำกัด

เลือกกรณีที่มีแผ่นเตรียมระบบ \(S\) เชื่อมต่อและไม่กะทัดรัด, การดัดแปลงอยู่ใน **เซตกะทัดรัดในกาลอวกาศ** \(B\), มีการระบุภายนอกอย่างปกติไปยังกรวยอ้างอิง globally hyperbolic ที่ครอบกรวยจริง และรักษา NCC ในส่วนต่อทั้งหมด. เส้นกำเนิดอดีตบน \(H^+(S)\) ต้องแตะ \(B\) มิฉะนั้นกรวยอ้างอิงจะพากลับตัด \(S\). ช่วงนอก \(B\) หลังตามเส้นไปทางอดีตจากการแตะนั้นอยู่ใน causal slab กะทัดรัดร่วมกัน. จึงพิสูจน์ compact generation ได้จากเงื่อนไขการดำเนินงาน ไม่ใช่สมมติคำตอบล่วงหน้า แล้วใช้ [Minguzzi, Theorems 18–19](https://arxiv.org/pdf/1406.5919v2) ตัด \(H^+(S)\) ชนิดนั้น. การรับก่อนส่งบนนาฬิกาเดิมก่อ closed timelike curve จากขากลับและขารอนาฬิกา จึงต้องออกจาก \(D^+(S)\) ในการเตรียมแบบนี้. [ข้อพิสูจน์ ขอบเขต และตัวอย่างโต้แย้งการอนุมานจากกล่องเพียงอย่างเดียว](../../research-mission/annular-sphere-verification/CLASSICAL_CAUSAL_GATE.md)

หากสมมติ exterior Schwarzschild ที่ **คงอยู่ในช่วงเดินทางจริง** มวล .125, ปากเข้าส่วนเชื่อมที่รัศมี 16 และสถานีที่รัศมี 18, การรับเร็ว .05 หน่วยเวลาประจำสถานีต้องให้ส่วนเชื่อมถอย Schwarzschild Killing time อย่างน้อย **4.11012346** หน่วยจากผลรวมเวลาตาม null legs และ redshift. ค่านี้เป็นเกณฑ์จำเป็นเชิงเงื่อนไข ไม่ใช่เวลาที่เครื่องทำได้. กล่องจำกัดหรือ having matter support compact บนแผ่นเดียวไม่รับประกันการกักเส้นกำเนิด ตัวอย่างเจาะหนึ่งเหตุการณ์ออกจาก Schwarzschild แสดงข้อแตกต่าง แต่ตัวอย่างนั้นไม่ย้อนเวลา

**ขั้นถัดไป:** อย่าใช้การปรับผิวหรือแก้ขอบตัวแก้แทนกลไกย้อนอดีต ถ้าจะรักษาแผน finite classical positive-dust ต้องแสดงก่อนว่าข้อสมมติฐานใดของเกณฑ์ข้างต้นไม่เกิดขึ้นจริงและติดตามเส้นกำเนิดที่หลุดออกจากทุกเซตกะทัดรัด โดยไม่เลือกข้อมูลภายนอกตามบิต ถ้ายังคง regular localized control ให้เปลี่ยนไปตรวจข้อเสนอเฉพาะที่มี NCC violation จาก stress ที่คำนวณได้และมี backreaction สอดคล้องกัน; อย่านำแค่การละเมิด NEC เฉพาะจุดมาอ้างว่า loop ปิด
