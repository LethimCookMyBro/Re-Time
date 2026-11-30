# CHRONOS-X · การขับเปลือก RN และขอบพลังงานบน FGM quotient

**ผลตัดสิน:** การเปลี่ยนเฟสนาฬิกาของเปลือกไม่ใช่การเลื่อนเวลารับสัญญาณของรูหนอน การเตรียมสถานะคอนฟอร์มอลบน FGM worldsheet เดิมจะไม่เพิ่มความติดลบของพลังงานนัลล์ **เมื่อรวมตลอด affine generator เต็มเส้น**. ผลนี้ไม่ตัดการย้ายฟลักซ์ภายในหน้าต่างรับสัญญาณ หรือผลจากการเปลี่ยนเรขาคณิตและสนามพยุงคอ.

## 1. แหล่งใน GR: เปลือก RN เฉพาะที่

ใช้หน่วย $G=c_{\rm light}=1$, $m_-=1,m_+=1.01$, ประจุทั้งสองด้าน $Q=0.8$, areal radius $R:10\to9\to10$ ด้วย smooth ramp ช่วงละ 100 หน่วย proper time บนผิว. สำหรับ ordinary Israel orientation ให้ $f_\pm=1-2m_\pm/R+Q^2/R^2$, $\beta_\pm=\sqrt{f_\pm+\dot R^2}$, $A_\pm=(\ddot R+f'_\pm/2)/\beta_\pm$. 
$$
\sigma=\frac{\beta_- -\beta_+}{4\pi R},\qquad
p=\frac{A_+-A_-+(\beta_+-\beta_-)/R}{8\pi},\qquad
\frac{p}{\sigma}=\frac{R(A_-+A_+)}{2(\beta_-+\beta_+)} .
$$
Identity สุดท้ายตามจาก $f'_+-f'_-=2(m_+-m_-)/R^2$ และ $(\beta_--\beta_+)(\beta_-+\beta_+)=2(m_+-m_-)/R$. ฟลักซ์ Maxwell แนวตั้งฉากกับ worldtube เป็นศูนย์ และ $\dot\sigma+2\dot R(\sigma+p)/R=0$. การตรวจอิสระให้ analytic bound $|p|/\sigma<0.07877$; ผล sampled $0.06977784$, $\sigma>0$. ตัวอย่างแหล่งที่ให้ stress นี้คือ scalar แบบ homogeneous บนผิว: $\dot\chi=\sqrt{\sigma+p}$ และ $V(\chi)=(\sigma-p)/2$ ตาม trajectory; conservation ให้สมการสนามเมื่อ $\dot\chi\ne0$. ไม่ได้รับรองการสั่งงานหลังเตรียมระบบ หรือความเสถียรเชิงมุม.

Ray labels $E_\pm=T_\pm+\epsilon r_{*\pm}(R)$, $\epsilon=+1$ สำหรับขาเข้าและ $-1$ สำหรับขาออก ให้ $\dot E_\pm=1/(\beta_\pm-\epsilon\dot R)$. สเกลเวลาเริ่มและสุดท้ายเท่ากัน $\alpha_0=\sqrt{f_+(10)/f_-(10)}=0.9987591508$ แต่ phase หลังขับ $\phi=T_-/\alpha_0-T_+=-0.01924621457$ หน่วย $m_-$. เป็น clock differential ในระบบย่อย ไม่ใช่เวลาที่หน้าสัญญาณผ่านคอ และ phase คงที่หักกันใน echo ที่เข้าและออกในช่วง static เดียวกัน. การ hold ที่ $R=9$ สะสมเฟสได้ แต่ยังไม่มีกลไกที่แปลงเฟสเป็น time advance ของรูหนอน.

## 2. ขอบผลรวมบน FGM แบบตรึงเรขาคณิต

[Fu–Grado-White–Marolf 2019 §2–3](https://arxiv.org/html/1908.03273v2) ให้ $q=4\arctan(U/L)$ บน lifted chiral generator, $L=e^{\kappa x_{*0}}/\kappa$. ให้ $c_{\rm CFT}$ เป็น central charge. โปรไฟล์ quotient คือ $T_Q(U)=-c_{\rm CFT}L^2/[4\pi(U^2+L^2)^2]$. วงที่นิยามด้วย $q\in[0,2\pi]$ ให้ $\int_0^\infty T_Q\,dU=-c_{\rm CFT}/(16L)$; โปรไฟล์เดียวกันบน lift เต็มเส้นให้ $-c_{\rm CFT}/(8L)$. Eq. (2.19) ใช้ช่วงแรก ส่วน §3 ระบุ full limits และใช้ค่าครึ่ง จึงเก็บเป็น **ประเด็นตรวจโดเมน** ไม่แก้ normalization ต้นฉบับเองและไม่สรุปว่า opening คูณสอง. Deck map ส่ง $(U,V)\mapsto(-L^2/U,-L^2/V)$; $V=0$ ถูกส่งไปอีก lift ไม่ใช่การระบุ $U<0$ กับ $U>0$ บน generator เดียวกัน.

สำหรับ state difference ของ fixed conformal cylinder โดย $\delta t(q)$ เป็น chiral stress difference แบบ $2\pi$-periodic, Weyl anomaly ของพื้นหลังเดียวกันหักกัน:
$$
\Delta I_{\rm full}
=\int_{\mathbb R} [q'(U)]^2\delta t(q(U))\,dU
=\frac4L\int_{-2\pi}^{2\pi}\cos^2(q/4)\delta t(q)\,dq
=\frac4L\,\Delta\langle H_R\rangle\ge0 .
$$
น้ำหนักจากสองช่วงรวมเป็นหนึ่ง เพราะ $\cos^2(q/4)+\cos^2((q-2\pi)/4)=1$. อสมการใช้ chiral vacuum เป็น ground state ใน unitary positive-energy CFT; ใช้กับ state ที่พลังงาน finite และอยู่ในทฤษฎีเดิมตลอด generator. สำหรับ conformal map $h'>0$, $h(q+2\pi)=h(q)+2\pi$ ผลเดียวกันได้จาก $\Delta\langle H_R\rangle=c_{\rm CFT}/(48\pi)\int[(h''/h')^2-h'^2+1]dq$. ตั้ง $x=h(q)$ และ $r(x)=\sqrt{h'(h^{-1}(x))}$; $\int r^{-2}dx=2\pi$. ฟังก์ชัน $r(x)\exp(\tfrac i2\int_0^x r^{-2}ds)$ เป็น anti-periodic จึงมี Fourier kinetic floor $1/4$, ให้ $4\int r'^2+\int r^{-2}\ge\int r^2$ ตรงกับผลที่ต้องการ. นี่เป็นการประยุกต์โครงสร้างของ CFT บน FGM lift ไม่ใช่ chronology protection โดยทั่วไป. ดู [Fewster–Hollands](https://arxiv.org/abs/math-ph/0412028), [Tabachnikov](https://arxiv.org/abs/1006.1339) และ [source audit](FGM_RAY_STATE_SOURCES.md).

## 3. ผลของพัลส์ที่ทดสอบ

บนครึ่งเส้นเดียว ใช้ affine ray map $p$ จากเปลือกและขนสถานะด้วย $T_p=p'^2T_Q(p)-c_{\rm CFT}\{p,U\}/(24\pi)$; image และ Schwarzian มาจาก state เดียวกัน. ตัวแบ่งต้นพัลส์คือ $x_{\rm start}=\log(U_{\rm start}/L)$; สแกน 161 จุดบน $[-36,12]$.

| การทดสอบ | ผล | ขอบการตีความ |
|---|---:|---|
| ทิศเข้า: เพิ่มความติดลบมากที่สุดในกริด | $9.816\times10^{-6}$ ของขนาด integral ครึ่งเส้นเดิม ที่ $x_{\rm start}=-7.2$ | ผลกริด ไม่ใช่ optimization bound; ถ้าตรึงเรขาคณิต และให้ opening แปรตาม integral ตามเดิม ระยะลด $8.376\times10^{-5}$ หน่วย $m_-$ เทียบกับ $\sim626.82$ หน่วยที่ลูปเดิมขาด |
| ทิศออก: เพิ่มความติดลบมากที่สุดในกริด | $0$ ที่ precision ที่รายงาน | การผ่านเปลือกหนึ่งทิศไม่ใช่ quantum state ของสองปาก |
| พัลส์คาบบน cylinder, $\epsilon=0.002$ | ครึ่งบวก $-1.527\times10^{-4}$; ครึ่งลบ $+1.983\times10^{-4}$; รวม $+2.281\times10^{-5}$ | normalize แต่ละตัวด้วยขนาด baseline ของโดเมนตน; เฉพาะช่วงติดลบเพิ่มได้แม้ทั้งเส้นไม่เพิ่ม |
| 32 เทียบ 64 panels | ความต่างสูงสุด $4.443\times10^{-11}$ ที่ 5 epochs ทั้งสองทิศ | convergence check เฉพาะจุด ไม่ใช่ uncertainty ของ QFT หรือ 4D geometry |

**ตัวกีดกันการต่อแบบง่าย:** ครึ่งบวกมี $p(U)=U$ ก่อนพัลส์ และ $p(U)=aU$ ตอนปลาย $a\simeq0.995505$. หากเติมครึ่งลบด้วย single-map equivariance $p(-L^2/U)=-L^2/p(U)$ จะได้ $p'(0^-)=1/a\simeq1.004515$ ขณะที่ $p'(0^+)=1$. Prescription นี้จึงไม่ differentiable; ไม่ใช่ข้อห้ามต่อ matching จริงแบบสอง generator.

## 4. ช่องว่างที่รอด: หน้าต่างเชิงสาเหตุ

เมื่อ $G(q)>0$ เป็น smooth periodic weight บน cylinder, เลือก $h'=(2\pi/\int G^{-1})/G$ เพื่อแปลงเทอม stress เป็น Hamiltonian ที่คูณด้วยค่าคงที่. จาก ground-state bound และ integral ของ Schwarzian:
$$
\int_0^{2\pi}G\,t\,dq\ \ge\
-\frac{c_{\rm CFT}}{12\pi}\int_0^{2\pi}\big[(\sqrt G)'\big]^2dq
-\frac{\pi c_{\rm CFT}}{12\int_0^{2\pi}G^{-1}dq}.
$$
ขอบคมใน class ที่มี unitary diffeomorphism representation: weighted observable unitary-equivalent กับ Hamiltonian ที่คูณสเกลบวกและเลื่อนด้วย c-number จึงถึงขอบได้จาก vacuum ที่แปลงกลับ. ถ้า $G=1+b\cos(nq)$, ค่าขนาดขอบเทียบกับ uniform vacuum คือ $1+(n^2-1)(1-\sqrt{1-b^2})$. ที่ $b=0.6$ ได้ $1,1.6,2.6$ สำหรับ $n=1,2,3$. นี่เป็น test sampler ไม่ใช่ kernel ของ probe. สำหรับ affine sampling ที่กำหนดจริง $G(q)=\sum_{\rm arcs} f(U)\,q'(U)$ และต้องคืน state-independent Weyl term เมื่อต้องการ absolute stress. ขอบ mean นี้ไม่ได้ให้ variance หรืองบ actuator และไม่ใช้กับ kernel เปลี่ยนเครื่องหมาย.

| งานต้นฉบับ | สิ่งที่นำมาใช้ | โจทย์ที่ยังเปิดสำหรับ CHRONOS-X |
|---|---|---|
| [FGM 2019](https://doi.org/10.1088/1361-6382/ab56e4) | static precursor, quotient vacuum, leading backreaction | finite source + retarded endpoint; รักษา normalization ทั้งสองทิศ |
| [Fewster–Hollands 2005](https://doi.org/10.1142/S0129055X05002406) | chiral quantum energy inequalities | ระบุ sampler จาก geometry/detector จริง |
| [Mujtaba et al. 2025](https://arxiv.org/abs/2411.03521) | ray motion ที่กลับตำแหน่งเดิมยังสร้าง radiation ได้ | เปลือก Israel ไม่ใช่ moving mirror; ต้อง derive state และ flux เอง |
| [Kay–Radzikowski–Wald](https://arxiv.org/abs/gr-qc/9603012v2) | ข้อจำกัด Hadamard near compactly generated Cauchy horizon | แยกความล้มเหลวของวิธีจาก physical collapse |

### Finite endpoints: ตัวตรวจจับเวลาขั้นต่ำต้องผ่าน gauge control

จาก [FGM v2 §3.2, (33)–(35)](https://arxiv.org/html/1908.03273v2#S3.SS2) บน RN horizon ให้ $H=\int_a^b h_{UU}\,dU$, $P=\gamma^{AB}h_{AB}$ โดย $\gamma$ เป็น unit-sphere metric, และ $\nabla$ เป็น covariant derivative ของ $\gamma$. อินทิเกรตเฉพาะช่วง $[a,b]$ ให้
$$
8\pi G\int_a^b T^{\rm extra}_{UU}\,dU
=\left(\frac{\kappa}{r_+}-\frac{\Delta_\gamma}{2r_+^2}\right)H
+\left[\frac{\kappa}{r_+}U h_{UU}
-\frac{\partial_U P}{2r_+^2}
+\frac{\nabla^A h_{UA}}{r_+^2}\right]_a^b .
$$
$T^{\rm extra}$ คือแหล่งนอก background Einstein–Maxwell (linearized electromagnetic term ของ FGM จัดไว้ด้าน metric แล้ว). เทอมขอบมาจาก $2h+Uh'=h+(Uh)'$ รวมกับอนุพันธ์ของ angular trace และ mixed component. เทอมขอบหายเมื่อใช้เงื่อนไข full-integral ของ FGM เท่านั้น ไม่ได้หายเพราะเป็น finite segment หรือเพราะ $T_{UU}$ นอกพัลส์เป็นศูนย์.

**ตัวอย่างโต้แย้งเชิงพิกัด:** บน monopole ของ background RN เลือก pure gauge $\xi^V=\zeta(U)$ ใกล้ generator, taper ให้เป็นศูนย์ไกลออกไป และใช้ $h=\mathcal L_\xi g$. เมื่อ $g_0=g_{UV}|_{V=0}$ และ $\partial_V r=\kappa g_0 U$ บน horizon, จะได้ $h_{UU}=2g_0\zeta'$, $P=4r_+\kappa g_0 U\zeta$, $h_{UA}=0$. แม้ $T^{\rm extra}_{UU}=0$, ค่า $H=2g_0[\zeta]_a^b$ ยังเปลี่ยนได้และถูกหักล้างพอดีด้วยเทอมขอบในสมการ. Shift เชิงพิกัด $-H/(2g_0)=-[\zeta]_a^b$ ต้องเทียบกับ endpoint displacement เดียวกัน; ความต่างเชิงกายภาพเป็นศูนย์. ตรวจด้วยเลขตรรกยะแบบ exact และกรณี $\zeta=U^2/7$, $[a,b]=[-1,2]$ ใน VERIFICATION (shift เชิงพิกัด $-3/7$, shift เชิงสังเกต 0). ดังนั้นใช้เฉพาะ mean ของ $T_{UU}$ เพื่อทำนาย shift แบบช่วงจำกัดไม่ได้หากยังไม่ระบุ matching, gauge และ receiver worldline.

การค้นเฉพาะโจทย์ผ่าน SciSpace และ arXiv พบงานใกล้เคียงคือ [FGM, perturbative self-supporting wormholes](https://arxiv.org/abs/1807.07917), [Emparan et al., Appendix C](https://arxiv.org/html/2012.07821v2#A3), [Freivogel–Kontou–Krommydas, SNEC สำหรับ MMP](https://arxiv.org/abs/2012.11569), และ [Fewster–Hollands, distributions ของ smeared stress](https://arxiv.org/html/1805.04281v2). งาน [Karmoudi–Daoud 2026](https://arxiv.org/abs/2610.03576v2) ที่ติดคำค้น QEI ให้ขอบพลังงานของ Page-like entropy excursions ภายใต้ QNEC ไม่ใช่ retarded Green function ของผู้รับ FGM. การค้นเฉพาะรอบนี้ไม่ใช่หลักฐานว่าไม่มีผู้อื่นทำการจับคู่ finite-endpoint ที่เทียบกันได้.


**การทดสอบถัดไป:** แก้ retarded linearized metric response ต่อ source เดียวบนทั้งสอง lift (รวม support, reaction, signal และ boundary terms) แล้วหา kernel จากจุดส่ง–รับจริง. [FGM §3.2](https://arxiv.org/html/1908.03273v2#S3.SS2) อินทิเกรต $h_{UU}$ สำหรับ geodesic shift; ที่ finite endpoints ห้ามแทนด้วย $T_{UU}$ ตรง ๆ. ถ้า weight ที่ได้เป็นบวก ให้ทดสอบ mean กับ QEI แล้วประเมิน stress fluctuations/detector variance. เกณฑ์สุดท้ายคือผลอ่านต่างกันระหว่างบิต 0/1 ที่เลือกภายหลัง จาก common precursor โดยบันทึกทุก trial และเทียบด้วย proper clock เดียว ไม่ใช่เฟสนาฬิกาแยกปาก. ยังไม่มีคำตอบเรขาคณิตขับจริงสี่มิติ การวัดบิตย้อนอดีต หรือข้ออ้างความใหม่ระดับวารสาร.

## ทำซ้ำ

จาก root: `python chronos/chronos_next_drive/fgm_chiral.py --output chronos/chronos_next_drive/fgm_chiral_results.json`; ทดสอบด้วย `python -m unittest discover -s chronos/chronos_next_drive -p test_*.py`. [ผลดิบ JSON](fgm_chiral_results.json) · [บันทึกการตรวจ](../../research-mission/fgm-state-verification/VERIFICATION.txt) · [PDF ฉบับเต็ม](../../PAPER/fgm-state/README.md).

