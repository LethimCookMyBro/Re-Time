# CHRONOS-X · Retarded receiver: ขอบเวลาที่วัดได้บนนาฬิกาเรือนเดียว

**ผล:** พัลส์สถานะคอนฟอร์มอลที่มีพลังงานนัลล์รวมเป็นบวกทำให้ radar echo เร็วขึ้นจากค่าอ้างอิงได้ แม้พัลส์รวมส่วนชดเชยจะจบก่อนรับแล้ว. แต่ใน RN–Vaidya แบบทรงกลมนี้ echo ยังมาถึงหลังส่งเสมอ; เมื่อจำกัดการเปลี่ยน lapse ให้เล็ก ยังมีขอบล่างบวกที่ไม่อาศัย linearization. ผลจึงชี้ว่าการดูพลังงานรวมอย่างเดียวพลาดผลของจังหวะพัลส์ แต่การเร่ง echo นี้ไม่สามารถเปลี่ยน causal order ภายในเรขาคณิตที่ทดสอบ.

## 1. แหล่งและสมการของผู้ส่ง–รับ

ใช้ $c_{\rm light}=\hbar=1$, วัด $m,Q$ เป็นความยาวเรขาคณิต; $c_{\rm CFT}$ คือ chiral central charge และ $G$ ยังแสดงในความสัมพันธ์กับ stress. ใช้ fixed-$Q$ ingoing Vaidya:
$$
ds^2=-f(v,r)dv^2+2\,dv\,dr+r^2d\Omega^2,\quad
f=1-\frac{2(M+\mu(v))}{r}+\frac{Q^2}{r^2},\qquad
T^{\rm extra}_{vv}=\frac{t(v)}{4\pi r^2},\quad \mu'=G t .
$$
นี่คือ Einstein–Maxwell กับ ingoing null source ที่อนุรักษ์: $k^a=-\partial_r$ เป็น affine null generator, $\nabla_a(r^{-2}k^a)=0$, $k^a\partial_a t=0$, ไม่มี Maxwell current เพิ่ม. ใช้ $t(v)$ จาก **ผลต่างของสถานะ CFT สองมิติ**; สมการตอบสนองกับ source นี้แก้ได้ใน 4D แต่ไม่ใช่ renormalized stress ของสนามสเกลาร์ 4D แบบ self-consistent. ในการลดมิติของสเกลาร์จริงมี dilaton coupling/anomaly เพิ่ม. ดู [Sueto–Yoshino §2.1/D.2](https://arxiv.org/html/2301.10456v3) และ [Fabbri–Farese–Navarro-Salas](https://arxiv.org/abs/hep-th/0309160).

สถานีรัศมี areal $B$ ส่งแสงเข้าในที่ $v=0$ ขณะที่ geometry ยังเป็น RN เดิม. ขาเข้ามี $v=0$ ตลอด, relay ที่ $A$ สะท้อนทันที; ขาออกมี $dr/dv=f/2$. สมมติ $|Q|\le M$, $r_+<A<B$ และ $f>0$ ตลอดช่วงจริง. นิยาม $\tau_B$ เป็น proper time ระหว่างส่งและรับบนสถานีเดิม ไม่ใช่ลบเวลาจากนาฬิกาคนละเรือน. ไม่มี decoding dwell, flux จาก payload หรือแรงค้ำที่รวมใน model.
$$
T=2\int_A^B\frac{dr}{f_0(r)},\quad \tau_0=N_B T,\quad N_B=\sqrt{f_0(B)}.
$$
ที่ลำดับหนึ่งใน $\mu$, เปลี่ยนขาออกและอัตราเดินนาฬิกาพร้อมกัน. โดเมนอินทิเกรตเทอม lapse ใช้ขอบฐาน; การเลื่อนขอบด้านรับให้เทอม $N_B\,\delta v_B$. ผลคือ
$$
\delta\tau_B=\int_0^T K(v)\mu(v)dv=G\int_0^T W(s)t(s)ds,\quad
K(v)=\frac{2N_B}{r_0(v) f_0(r_0(v))}-\frac{1}{B N_B},\quad
W(s)=\int_s^T K(v)dv .
$$
$\mu(0)=0$ เป็น mean precursor ที่ตรงกัน. $r f_0(r)$ เพิ่มเมื่อ $r>|Q|$ จึง $K\ge1/(B N_B)>0$. หลัง $T$ response เชิงเส้นเป็นศูนย์; exact ODE ไม่เห็นพัลส์ที่ยังไม่มาถึงตาม causal support. Kernel นี้ได้จาก null flight และนาฬิกาจริง ไม่ใช่สมมติ weighting stress ให้ได้เครื่องหมายที่ต้องการ.

## 2. พัลส์ที่ทดสอบได้และ sign reversal

ใช้ conformal vacuum บนเส้น: $p(v)=v+\epsilon h(v)$, $h\ge0$ smooth และ compact support ใน $(0,T)$, $p'>0$, $z=(\log p')'$. จาก [Fewster–Hollands](https://arxiv.org/html/math-ph/0412028v2#S4.SS1):
$$
t(v)=-\frac{c_{\rm CFT}}{24\pi}\{p,v\}
=\frac{c_{\rm CFT}}{24\pi}\left(-z'+\frac12 z^2\right),\qquad
\mu(v)=\gamma\left(-z(v)+\frac12\int_0^v z(s)^2ds\right),\quad
\gamma=\frac{G c_{\rm CFT}}{24\pi}.
$$
ดังนั้น $E=\mu(\infty)=\gamma\int_{\mathbb R}z^2/2>0$ ทั้งที่ $\mu$ ลดลงชั่วคราว; หลังพัลส์จบไม่ได้ reset มวลเอง. $E/G$ คือ total incoming chiral energy ไม่ใช่ ANEC บนทุก 4D affine generator. การสลับอินทิกรัลให้
$$
\delta\tau_B=\gamma\int_0^T(-K z+\tfrac12 W z^2)\,dv,\qquad
\left.\frac{d\,\delta\tau_B}{d\epsilon}\right|_0=-\gamma\int_0^T K''h\,dv<0 .
$$
อนุพันธ์ $K''$ วัดใน $v$ บน ray เดิม; ใช้ $r_0'=f_0/2$:
$$
K''=\frac{N_B}{2r^3}
\left[1-\frac{3Q^2}{r^2}+\frac{(1-Q^2/r^2)^2}{f_0(r)}\right]>0 .
$$
เหตุผลคือ $f_0(r)\le(1-|Q|/r)^2$ และวงเล็บอย่างน้อย $2+2|Q|/r-2(Q/r)^2>0$. ค่า advance สำหรับ $\epsilon>0$ เล็กจึงไม่ใช่สิ่งที่ตั้งเครื่องหมายไว้ล่วงหน้า; ขอบเขตนี้ไม่บังคับว่าจะ advance เมื่อเพิ่มขนาดพัลส์.

| ตรวจด้วย $(M,Q,A,B)=(1,0.8,2,8)$, $Gc_{\rm CFT}=0.1$ | ผล |
|---|---:|
| proper echo ก่อนขับ $\tau_0$ | $20.4120321262 M$ |
| proper echo หลังขับ $\epsilon=0.01$ | $20.4120224986 M$ |
| ผลต่าง คำนวณด้วยเมตริก Vaidya เต็มของ source ที่กำหนด | $-9.6275980\times10^{-6}M$ |
| ผลต่าง จาก kernel เชิงเส้น | $-9.6276401\times10^{-6}M$ |
| มวลเรขาคณิตที่เพิ่มถาวร $E$ | $+2.0998948\times10^{-6}M$ |
| ใช้ $\epsilon=0.02$ โดยคง input ที่เหลือ | ผลกลับเป็น **ช้าลง** ประมาณ $+2.0301\times10^{-6}M$ |
| จุดผลต่างศูนย์ที่ไม่ใช่ $\epsilon=0$, เฉพาะ linear-metric response | $\epsilon=0.01903825$ |

ใช้ bump $h(v)=\Delta v \exp(4-1/[x(1-x)])$ บน $0<x=(v-v_1)/\Delta v<1$ และศูนย์นอกช่วง. $v_1=0.175T$, $v_2=0.75T$. RK4 ใช้ 1,800 กับ 3,600 ช่วง รันใน $r$ ไม่ได้ใช้สูตรเชิงเส้น; เวลาต่างกัน $3.50\times10^{-11}M$, มวลสุดท้ายตรงกับ independent quadrature. ทั้งสามผู้ตรวจอิสระเช็กเครื่องหมายและขอบทางคณิตศาสตร์จากคนละวิธี; มีตัวอย่าง advance ที่คำนวณแยกด้วยพารามิเตอร์อื่น. ตัวเลขนี้ไม่ใช่ confidence interval ของอุปกรณ์.

## 3. ขอบทรัพยากรและขอบเชิงสาเหตุ

**พลังงานมีเพดาน:** สำหรับ $\lambda>0$ ทำกำลังสองสมบูรณ์กับ $(W+\lambda)z^2/2-Kz$ และใช้ $\int_0^T z^2\le2E/\gamma$:
$$
-\delta\tau_B\le\lambda E+\frac{\gamma}{2}\int_0^T\frac{K^2}{W+\lambda}\,dv.
$$
เลือก $\lambda$ ด้วยสมการ $\int K^2/(W+\lambda)^2=2E/\gamma$ เมื่อ bracket ได้. นี่เป็น optimum ของปัญหาผ่อนคลายที่คงเพดานพลังงาน แต่ยังไม่บังคับ compact preparation/อนุพันธ์ตรงขอบ; ใช้เป็นขอบบนของ advance ไม่ใช่ driver ที่สร้างได้. สำหรับพลังงานของพัลส์หลัก ขอบ numerical ของ integral นี้ให้ advance ไม่เกินประมาณ $5.8554\times10^{-4} M$ ใน linear response. แม้ sharp sampler จะทำให้ unrestricted QEI ลู่ออก ทรัพยากรจำกัดยังให้ขอบ finite นี้ในกลุ่ม Schwarzian.

**ขอบแบบไม่ linearize:** บน ray จริงให้ $x=2\mu(v)/(r f_0(r))$ และ $a_r=r f_0(r)/(Bf_0(B))\in(0,1]$. อินทิกรันด์ของ proper time ต่อ $dr$ เทียบกับฐานเป็น
$$
\frac{(d\tau_B/dr)}{(d\tau_0/dr)}=\frac{\sqrt{1-a_rx}}{1-x}.
$$
สำหรับ $x\ge0$ อัตราส่วนอย่างน้อยหนึ่ง (เพราะ $\sqrt{1-a_rx}\ge1-x$); สำหรับ $x\le0$ อย่างมากหนึ่ง. ถ้า $|x|\le\eta<1$ ตลอดทาง จะได้ $\tau_0/(1+\eta)\le\tau_B\le\tau_0/(1-\eta)$. กรณีหลักมี $\eta\le0.0105996$ จาก $\sup|h'|\le16$, $\sup|h''|\le416/\Delta v$, และ $\int z^2\le\Delta v\sup z^2$; ให้ lower bound $20.1979421 M$. ต่อให้เปลี่ยน resolution หรือขยับ relay เข้าใกล้ horizon ก็ไม่ลบ gap ขนาด $O(\tau_0)$ ในช่วงที่ยังควบคุม perturbation. ยิ่งกว่านั้น $v$ ไม่ลดตาม future-directed causal curves ใน advanced Vaidya patch ($-\nabla v$ เป็น future-directed null) จึงไม่มีการย้อนลำดับเหตุการณ์บนสถานีใน metric class นี้. ใน self-similar scaling ผลต่างเชิงเส้น $\sim Gc_{\rm CFT}/M$ แต่ช่องเวลาฐาน $\sim M$; การขยายระบบเดียวกันไม่ช่วยปิดช่อง.

## 4. ความผันผวน: เฉพาะ observable ที่นิยามชัด

ถ้าตัดทันที ณ $T$ จะได้ $W\sim K(T)(T-v)$ ที่ขอบ; $\int|(\sqrt W)'|^2$ ลู่ออกเชิงลอการิทึม และ slope jump ให้ UV log ใน vacuum variance ด้วย (ที่ขอบเริ่มยังมี jump). ไม่แทนผลนี้ด้วย variance ศูนย์ หรือใส่ smoothing โดยไม่ระบุว่าชั่งอะไร.

กำหนด **observable คนละตัว**: ค่าเฉลี่ยเชิงเส้นของ echo durations จาก launch labels ที่แจกแจง smooth $\rho(e)$ บน $[-2,-0.5]M$ ทั้งหมดก่อนพัลส์. ใช้ $\rho$ เป็น normalized compact bump รูปเดียวกับข้างบน. ให้ $F=\rho * (\mathbf1_{[0,T]}W)$, เป็น smooth sampling ที่กำหนดล่วงหน้าทั้งช่วง precursor และ readout; ไม่ได้ตัด trial หลังเห็นผล. Mean obeys [Fewster–Hollands QEI](https://arxiv.org/html/math-ph/0412028v2#S4.SS1):
$$
\langle G\mathsf T(F)\rangle\ge-\frac{Gc_{\rm CFT}}{12\pi}\int[(\sqrt F)']^2dv .
$$
Vacuum variance จาก [Fewster–Hollands, (4.44)–(4.45)](https://arxiv.org/html/1805.04281v2#S4.SS3) คือ $G^2 c_{\rm CFT}/(48\pi^2)\int_0^\infty\omega^3|\widehat F(\omega)|^2d\omega$ ด้วย Fourier transform ที่ไม่มี normalization ใน forward integral. สำหรับ conformal state ใช้ $\widetilde F(p(v))=F(v)p'(v)$; Schwarzian เป็น c-number จึงไม่เพิ่ม connected variance. ที่กริด $0.005M$ ได้ mean/$Gc_{\rm CFT}$ $\simeq-6.676\times10^{-5}/M$, QEI lower/$Gc_{\rm CFT}$ $\simeq-0.8374/M$, และ SD/$G\sqrt{c_{\rm CFT}}\simeq4.132/M$. ลดกริดจาก $0.01M$ เป็น $0.005M$ แล้ว SD เปลี่ยนประมาณ $0.054\%$. Mean/SD ของ observable ตัวอย่างประมาณ $1.62\times10^{-5}\sqrt{c_{\rm CFT}}$ (กรณีสมมติหลายสนามที่อิสระและมีการเตรียมรูปเดียวกัน). **ไม่ใช่** BER, ความละเอียดของนาฬิกา หรือความผันผวนของ metric 4D ที่คำนวณแล้ว; vacuum precursor มี noise แม้ผลต่าง mean เป็นศูนย์.

## 5. อะไรที่ยังเปลี่ยนผลได้

[Kumar–Reyes–Wintergerst](https://doi.org/10.1103/PhysRevD.109.065010) ให้แหล่งทางกายภาพของ Schwarzian ใน moving-mirror CFT และคำนวณ recoil แต่ไม่ได้ทำให้เป็นแหล่งทรงกลม RN หรือแหล่งขับ FGM. [Arrechea et al. 2026](https://arxiv.org/abs/2607.07583) แก้ RSET ของ spherical shell แบบ static; [Navarro-Salas et al. 2026](https://arxiv.org/abs/2611.29060) คำนวณ local composite stress fluctuations ไม่ใช่ noise ของ finite receiver ที่ smear แล้ว. การค้นแบบเจาะจงและการตรวจอิสระยังไม่พบ benchmark ที่เหมือนกันทุกข้อ ไม่ใช่การยืนยัน novelty.

**เกณฑ์เปลี่ยนกลไก:** งานต่อไปต้องให้แหล่งพร้อม reaction และ support ที่ทำให้ causal relation ของเส้นทางสองปากเปลี่ยนจริง ไม่ใช่เพิ่ม amplitude ของ monopole route เดิม. ขั้นที่ตรวจสอบได้คือใช้ fixed-clock kernel นี้เป็น spherical regression ตรวจ FGM retarded response ใน $j=0$ และ convolve angular response ของ string ที่มีความกว้างจริง โดยแก้ endpoint matching และ two-lift state ด้วยแหล่งเดียวกัน; ถ้ามี candidate ที่ front แซง meaningful causal margin จึงทดสอบ choice-dependent decoder จาก common precursor. พัลส์ $p(v)$ ที่เตรียมล่วงหน้าไม่ใช่การเลือกบิตภายหลัง. ไม่มีการวัดกายภาพหรือก่อนส่งในรายงานนี้.

ทำซ้ำจากโฟลเดอร์โปรเจกต์: `python chronos/chronos_next_drive/retarded_receiver.py --output chronos/chronos_next_drive/retarded_receiver_results.json`. [ข้อมูลดิบ](retarded_receiver_results.json) · [ผลตรวจและคำสั่ง](../../research-mission/retarded-receiver-verification/VERIFICATION.txt) · [PDF](../../PAPER/retarded-receiver/README.md).

