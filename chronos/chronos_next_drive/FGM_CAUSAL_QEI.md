# CHRONOS-X · ชดเชยพัลส์ที่คอรูหนอนทันหรือไม่

**คำตอบที่ตรวจได้:** ในตัวควบคุม spherical RN ที่ตรึง normalization ของ null generator ไว้ เมื่อใช้พัลส์ RN–Vaidya จากเปลือกตัวเดิม การเพิ่มช่อง chiral CFT เพียงเพื่อชดเชยการโฟกัสทุกขอบเวลาระหว่างพัลส์ต้องมี \(Gc/M^2\ge0.325487923\) ในกรณี reference flux เป็นศูนย์; นี่เป็นขอบจำเป็นจาก sampler หนึ่งชุด ไม่ใช่ critical coupling ที่แก้สมการพลวัตได้ ที่ \(Gc/M^2=10^{-8}\) แบบจำลองมีขอบเวลาหนึ่งที่ positive prefix, ในหน่วย geometrized mass ของ horizon ที่ normalize แล้ว, อย่างน้อย \(0.00484832738 M\). ผลไม่ปิดความเป็นไปได้ของการฟื้นช่องภายหลัง หรือชดเชยผ่านระบบที่มีหลาย sector/หลายมุม. อีกผลแยกต่างหากคือ **map แบบ delay-only ไม่ช่วยให้ positive-half FGM affine integral ลบมากขึ้น** หาก geometry, map และ state อยู่ในชั้นที่ระบุด้านล่าง.

## 1. ใช้แหล่งจริงเดียวกันในพจน์คลาสสิก

ค่าตั้งต้นของ [ตัวควบคุม](fgm_precursor_gate.py) คือ \(m/M=1,\ Q/M=.8,\ R_0/M=12\). เปลือกจ่าย luminosity ใน proper time \(s\) ระหว่าง \(2M\) และ \(5M\). ขากลับในนาฬิกาเดียวมีตัวอย่างที่ถึงเร็วขึ้นกว่าสาขาปิดแหล่ง \(0.022633717M\) แต่ยังถึง **หลัง** ปล่อย \(38.702304573M\). ก่อนพัลส์เริ่ม สาขาทั้งคู่ใช้สภาพเดียวกัน. ค่า separatrix \(0.0145663756792M\) จากการย้อนสมการ null จาก RN สถิตช่วงท้ายเทียบได้กับ seed \(2.421938446879\times10^{-21}M\) ที่ใช้ tortoise normalization ของ FGM เดียวกัน; ไม่ใช่ event horizon ของคำตอบขับเคลื่อนสองปาก.

บน outgoing generator ของพื้นหลัง RN ให้ \(\lambda=(e^{\kappa v}-1)/\kappa\) (จุดอ้างอิง \(v=0\)) และให้ \(a,b\) เป็นปลายพัลส์ตาม \(\lambda\). ฟลักซ์เรขาคณิตแบบรวมพื้นที่กลมคือ \(P=4\pi G r_+^2 T^{\rm dust}_{kk}=m'(v)e^{-2\kappa v}\); \(k=d/d\lambda\). นี่คือ chirality ขาเข้าใน chart นี้ ไม่ตั้งเท่ากับ \(T_{UU}\) บน FGM lift อีก chirality. ค่า \(a/M=2.853697894,\ b/M=11.510587071,\ \int P\,d\lambda/M=0.005454868250\) จาก trajectory, \(m(v)\), และ \(v(s)\) ชุดเดียวกัน. สมมติให้ช่อง CFT อยู่ใน chart เดียวกันและมี projection สม่ำเสมอหรือพิจารณาเพียง monopole รวม; สตริงเฉพาะมุมจริงไม่เท่ากับ projection นี้.

## 2. ขอบที่ครอบคลุมการชดเชยก่อนพัลส์บวกจบ ไม่ใช่แค่ pointwise cancellation

ใน affine line CFT class ของ [Fewster–Hollands, theorem 4.1](https://arxiv.org/abs/math-ph/0412028), \(\int g^2 t\,d\lambda\ge-(c/12\pi)\int |g'|^2 d\lambda\) สำหรับ chiral stress \(t\) ใน renormalization ของ line. ให้ \(t_0\) เป็น reference chiral stress ใน normalization เดียวกัน และ \(\mathcal R(X)=\int_a^X[P+G(t-t_0)]d\lambda\). สมมติว่า \(P=t-t_0=0\) บนส่วน common precursor \(0<\lambda<a\); ทั้งสองเป็นข้อกำหนดเชิงเหตุ ไม่ใช่การเลือก state ที่ขอบอนาคต. เลือก \(g\) ขึ้นเชิงเส้นจาก 0 ไป 1 ในอดีตร่วม แล้วคง 1 และลดแบบ cosine ไป 0 ที่ \(b\). ใช้ \(H_0^1\) limit ของ smooth samplers สำหรับ smooth stress. ดังนั้น
\[
 \int g^2[P+G(t-t_0)]\,d\lambda
 =-\int_a^b(g^2)'\mathcal R\,d\lambda
 \le\max_{[a,b]}\mathcal R,
 \qquad
 \max_{[a,b]}\mathcal R\ge
 J-\frac{Gc}{12\pi}D-G\int g^2t_0\,d\lambda,
\]
โดย \(J=\int g^2P,\ D=\int |g'|^2\). อสมการแรกใช้ \(- (g^2)'\ge0\) ซึ่งอินทิเกรตเป็น 1; late repayment หลัง \(b\) ไม่ส่งผลต่อ witness นี้. ขอบยังยอมให้มี negative precursor **ภายใน** ช่วงที่ source เปิดได้. สำหรับ reference ที่เป็นศูนย์หรือไม่เป็นบวกใน smear นี้ ค่า \(J/D\) ให้ขอบจำเป็น \(12\pi J/D\) ถ้าจะคง \(\mathcal R\le0\) ทุก prefix. เมื่อเปลี่ยน affine scale \(J,D\) เปลี่ยนด้วยตัวคูณเดียวกัน. เมื่อไม่รู้ \(t_0\), อ่านสูตรในทิศตรงข้าม: ที่ coupling เดิม ต้องมี \(G\int g^2 t_0\ge0.00484832738M\) เพื่อหลบ witness ตัวนี้โดยใช้ baseline เพียงอย่างเดียว.

scan plateau 37 ค่า บน trajectory 3,200 RK4 steps ให้ plateau fraction .325, \(MD=.561549688,\ J/M=.004848327529\). ไม่ใช่การ optimize เหนือ samplers ทั้งหมด. หากลดขนาด leak โดยคง waveform/geometry ไว้ ขอบจำเป็นอนุญาตสัดส่วนไม่เกิน \(3.07\times10^{-8}\) ของพัลส์เดิมที่ coupling เดิมและ baseline ศูนย์ ก่อนจะลองใช้กลไก CFT คงทุก prefix. ใน spherical linearization รอบ horizon ที่ expansion เป็นศูนย์, \(\delta r'= -\mathcal R/r_+\) สำหรับการเปลี่ยนจาก precursor ที่ \(a\), จาก \(r''=-4\pi G rT_{kk}\). ดังนั้นผลนี้คุม focusing ที่ขอบเวลาหนึ่งใน comparator; ปลายทางเรขาคณิตและ receiver อาจอยู่คนละขอบเวลา. ไม่ได้สรุปว่า backreaction ปิดช่องจริงจาก maximum นี้เพียงตัวเดียว.

**Positive construction check (state-only):** ถ้าให้ \(t_0=0\) และอนุญาต reparametrization ของ affine vacuum, ตั้ง \(y=1/\sqrt{p'}\). \(t=(c/12\pi)y''/y\) จึงชดเชย pointwise ภายในพัลส์ได้ด้วย \(y''=-(12\pi/Gc)P y\) และ \(y(a)=1,y'(a)=0\). ก่อน first zero, \(0<y\le1\) จึง \(y(X)\ge1-(12\pi/Gc)\int_a^X(X-\lambda)P\,d\lambda\). เงื่อนไขพอให้ไม่เกิด zero ถึงปลายพัลส์จาก first iterate คือ \(Gc/M^2>1.110807558\). ถ้าต้องการ smooth conformal state ให้ smooth การเปิด–ปิดพัลส์ในขอบ strict margin นี้. ระดับ coupling นี้อยู่นอก small-coupling FGM; ยังไม่ใช่ actuator สถานะจริง. \(t\) สามารถมี repayment หลัง \(b\) เมื่อคืน \(p'\) ไปค่าเดิม และถ้าคืน map ให้เป็น identity ทั้งสองปลาย ต้องชำระเงื่อนไข moments เพิ่ม. ไม่ประกาศว่า pointwise cancellation เป็นเงื่อนไขจำเป็นต่อการอ่านบิตสำเร็จ.

## 3. ข้อจำกัดเฉพาะ FGM fixed quotient ส่วนครึ่งบวก (ไม่ใช่ affine-vacuum ตัวด้านบน)

[FGM §2](https://arxiv.org/html/1908.03273v2#S2) และ [state audit](FGM_RAY_STATE_SOURCES.md) ให้ \(q=4\arctan(U/L)\) บน \(U>0\). ใน projective chart \(x=\tan[(q-\pi)/2]\) น้ำหนักยก stress เป็น \(G_+(x)=[1+x^2-x\sqrt{1+x^2}]/L\). เขียน projective transport map \(p\) เทียบ identity และสมมติ \(p-x\) มี compact support ใน chart นี้. ให้ \(u=-\tfrac12\log p'\), \(A=c/(12\pi)\). Schwarzian chain rule และ integration by parts ให้
\[
 \Delta I_+=A\int (G_+ u'^2+G_+''u)\,dx .
\]
มี \(G_+''>0,\ G_+'''=-3/[L(1+x^2)^{5/2}]<0\). ใช้ \(-\log p'\ge1-p'\): \(\int G_+''u\ge\tfrac12\int G_+'''(p-x)\). ถ้า map ที่เทียบ **เหตุการณ์ทางกายภาพ** เป็น delay-only (\(p\le x\)), ทั้งสองเทอมให้ \(\Delta I_+\ge0\) แบบไม่ขยายอนุกรม. ขยายผล first-order เดิม แต่ใช้กับครึ่ง lift เต็มและ compact return เท่านั้น. ตัวอย่างอิสระ \(p=x+10^{-6}\cos^6(\pi x/0.5)\) บน \(|x|<.25\) และ identity นอกช่วง, \(c=2,L=1.7\), ให้ \(\Delta I_+\simeq-7.2071\times10^{-9}\); ตัวอย่างนี้ละเมิดสมมติฐาน delay-only ขณะที่ full two-half shift เป็นบวก. บน cover state เดียวกันต้องยก deformations ตาม deck (ไม่ได้เลือกให้ครึ่งคู่เป็นอิสระ). ยังไม่ได้พิสูจน์ว่า map ของแหล่ง RN ที่ทดลองเป็น delay-only ใน chart FGM หรือกลับมา identity หลังขับ.

## 4. ต้องขยับทั้งสอง collar หรือใส่แหล่งดูดพลังงานจริง

จาก [Israel](https://doi.org/10.1007/BF02710419) และ Einstein constraints ใน spherical comparator ใช้ normal \(n\) จากคอออกนอก, \(\tau\) เป็น proper time บนผิวตัด, \(\beta=n(r)\), \(\mathcal K=K^\tau{}_\tau\); \(\mathcal F,\mathcal P=4\pi R^2(T_{nu},T_{nn})\) หลังแยก Maxwell ที่ \(Q\) คงที่. ต้องจับคู่ \(R,\tau,\beta,\mathcal K\) และ \(Q\) หากไม่มีชั้นสสาร. สมการ flux/pressure และ mass work คือ
\[
 G\mathcal F=-R(\dot\beta-\mathcal K\dot R),\quad
 G\mathcal P=R(\mathcal K\beta-\ddot R)-m/R+Q^2/R^2,\quad
 \dot m/G=\beta\mathcal F-\dot R\mathcal P.
\]
สำหรับ ingoing RN–Vaidya, \(\mathcal F_A=\mathcal P_A=m'_A\dot v_A^2/G\) ซึ่งไม่เป็นศูนย์ในพัลส์; collar ที่ตรึงทั้ง geometry และ stress จึงไม่ผ่านการจับคู่. หาก characteristic อิสระเดินทางต่อผ่านคอและออก B, มี \(\mathcal F_B=-\mathcal P_B<0\) ที่ผิว B: electrovac ที่ B ตรึงไว้ไม่ใช่คำตอบที่ต่อเนื่อง. สาขาที่ต้องลองเป็น **outgoing Vaidya ที่มี \(\dot m_B<0\)** หรือชั้นดูดพลังงานที่แก้ balance จริง. ใน linear fixed-cut สมมาตรที่ไม่มีการกระเจิง/ดูดซับและ normalization สอง sides ตรงกัน, leading pulse charges ให้ \(\Delta m_B=-\Delta m_A\). ยังไม่มีคำตอบ semiclassical สำหรับ collar ทั้งคู่ที่ทำให้ assumption of transmission จริง. ค่า \(Q/M=.8\) ไม่ใช่ near-extremal JT overlap; ห้ามนำตัวเลข spherical control ไปเป็น calibration ของ JT โดยตรง.

## 5. งานเดิม การตรวจแยก และการตัดสินใจ

| ตัวเลือก | ผลจากหลักฐาน | คำถามที่ยังแยกไม่ออก |
|---|---|---|
| QEI แบบ causal prefix ของพัลส์ที่จ่ายจาก reservoir | หลัก [Fewster–Hollands](https://doi.org/10.1142/S0129055X05002406) และ optimal sampling แบบ [Flanagan](https://doi.org/10.1103/PhysRevD.56.4922) เป็นงานเดิม. ส่วนเพิ่มคือ finite common-history sampler บวกอินพุตจากแหล่ง RN–Israel เดียวกับผู้รับ จึงแยก transient positive prefix ออกจาก ANE ทั้งเส้น | QEI/normal ordering และ angular channel จริงที่คอ, geometry-dependent flux |
| finite-cutoff JT ที่ใช้ prescribed exterior | ผลตรวจอิสระ: symmetric \(a=.1,d=\pi\) ให้ optical throat \(D=\pi-.2<d\) และ throat affine integral \(-.00278365\) ในหน่วย \(G=c=\ell=1\), แต่ loop coordinate delay \(D+d=6.08319>0\) | ต้อง match wall stress/work. ไม่หักงาน [Tsai v4](https://hexagonmath.org/2611.00646v4) ที่ใช้ asymptotic complete strip, single winding, rigid exterior; ไม่อ้าง 4D หรือ peer review |
| ขับ geometry สองปากจาก invariant cut data | มีสมการตรวจว่าไม่ควรตรึงปากรับ ถ้าพัลส์ผ่านคอ; แยก incoming/outgoing และจุดขาดของ approximation | ต้องแก้ transport + matching พร้อมกันก่อนเทียบเวลาถึง detector |

Council: สาม subagents ตรวจคนละทาง (primary/ทางเลือก, junction, skeptical QEI); outsider และ executor สังเคราะห์ใน main chat ไม่ใช่การวิเคราะห์อิสระอีกสองโมเดล. ฝ่าย finite-JT ชี้ตัวควบคุมที่เร็วทางเดียวได้และชี้ข้อจำกัดที่หายเมื่อย้ายขอบเข้ามา; ฝ่าย matching จัดลำดับหาคำตอบสอง collar ก่อน; ฝ่าย QEI ชี้ว่าสมมติฐาน delay กลับ identity และ cutoff มีผลต่อข้อสรุป. Cross-review โดย subagent เดิมที่วิเคราะห์ junction (ไม่ใช่ reviewer ใหม่) คำนวณฟลักซ์จาก luminosity โดยตรงด้วย quadrature อีกชุด ได้ขอบ \(0.32548792205\); ทวนเครื่องหมาย Schwarzian จากอนุพันธ์โดยตรงด้วย. เห็นตรงกันว่า **วัด propagation หลังแก้ cut flux ของปากรับ** มีน้ำหนักกว่าตั้ง clock shift ใหม่. ตัวชี้ขาดคือมี delayed outgoing charge หรือการดูดซับที่ตรวจ conservation ได้ และค่าคลาดเคลื่อนของ round trip เทียบกับการเลื่อนเวลาบนนาฬิการับจริง. ไม่ใช่การค้นหา prior art แบบ exhaustive.

**ทำซ้ำ:** [โค้ด](fgm_causal_qei.py) · [ผลคำนวณ](fgm_causal_qei_results.json) · [เทสต์](test_fgm_causal_qei.py). ขั้นต่อไปคือเริ่มจากสาขาออก B หรือชั้น absorber เดียวที่แก้สมการอนุรักษ์บนผิว และผูกทางกลับกับ receiver event บนนาฬิกาจริง; ไม่ให้น้ำหนัก QEI/Schwarzian ถูกใช้แทน retarded Green function ของเรขาคณิตที่ยังแก้ไม่เสร็จ.
