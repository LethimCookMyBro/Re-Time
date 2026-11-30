# CHRONOS-X · ช่องรับจำกัดมุม, การตอบสนองเชิงมุม และตัวอ้างอิง flavor

**ผล:** ในแบบจำลอง MMP ลดรูป การใช้ช่องส่ง–รับครึ่งมุม $.30$ rad ลดเวลาของ route รวมผลจาก $4.927\ell$ เหลือ $2.867\ell$ หลังเลือกบิต *เมื่ออุปกรณ์เลือก flavor ได้และการส่งผ่านเชิงมุมตรงกัน*. แต่พัลส์บวกที่กระจุกเป็นมุมไม่เปิดทางย้อนเวลา: ในคำตอบเชิงมุม Einstein–Maxwell ของคอ product ที่คำนวณได้ ระยะเวลาขากลับจะลดได้ไม่เกิน $2.40\times10^{-11}\ell$ หลังจบการรวบรวมผลของ route ตัวอย่าง. อุปกรณ์ที่แยก flavor ไม่ออกมีปัญหาใหญ่กว่านั้น: บิต antipodal เดิมให้ผลวัดเดียวกันแม้ส่งผ่านสมบูรณ์. ทดสอบเชิงคณิตศาสตร์เพิ่มว่า relative code สองหน้าต่างเลี่ยงการต้องรู้เครื่องหมาย flavor แบบสัมบูรณ์ได้ แต่เพิ่มพลังงานและรอหน้าต่างที่สอง.

## 1. ช่องเปิดทำอะไรกับโหมด LLL

ใช้ LLL บนทรงกลมใน monopole charge $q>0$; representation ของ zero modes มี dimension $q$, spin $(q-1)/2$; [Arciniaga–Peterson](https://doi.org/10.1103/PhysRevB.94.035105), [Ishiki–Matsumoto §3.1](https://doi.org/10.1093/ptep/ptz151). สำหรับ mask จริง $w(\Omega)$ นิยาม $C_w=P_{\rm LLL} w P_{\rm LLL}$. [Abreu 2026 §5](https://arxiv.org/html/2608.12248v1#S5) ให้บริบทเชิง primary ของ cap spectrum/majorization; ไม่อ้างว่าสูตรการฉายหรือ cap eigenvalues ใหม่. ให้ $x=(1-\cos\theta)/2$ และ $a$ คือส่วนพื้นที่ของ cap. ในฐานเชิงแกน:
$$
\lambda_k(C_{\mathbf1_a})=q\binom{q-1}{k}\int_0^a x^k(1-x)^{q-1-k}\,dx
=\Pr[{\rm Bin}(q,a)\ge k+1],\qquad k=0,\ldots,q-1 .
$$
สร้าง cap ที่ขอบเรียบด้วย $w=1$ บน $x\le a_i=.75a$, $w=1-3y^2+2y^3$ บน $y=(x-a_i)/(a-a_i)\in[0,1]$, และศูนย์ข้างนอก. Moment order $p$ ที่ตัด ณ $a$ จาก Beta$(k+1,q-k)$ เท่ากับ $(k+1)_p/(q+1)_p$ คูณ cap eigenvalue ลำดับ $k+p$ ของ dimension $q+p$; ใช้ moment นี้ประเมิน taper โดยไม่ต้อง resolve ชายขอบแคบในพิกัดมุม.

ให้ $S=\operatorname{Tr} C_w^2$ และ $D=\operatorname{Tr}(P w^2P)-S=\|(1-P)wP\|_{\rm HS}^2$. $D$ คือ **น้ำหนักเมทริกซ์เอลิเมนต์ที่ถูกทิ้ง** เมื่อละโหมดนอก LLL ไม่ใช่ความน่าจะเป็นที่สัญญาณหลุด; การแปลงเป็น probability ต้องคำนวณ Hamiltonian/gap/เวลาเปิดจริง. Mean excess stress ของ flavor source ที่ normalize ด้วย $\sqrt S$ มี shape
$$
\mathcal A(x)=q\sum_{k=0}^{q-1}\frac{\lambda_k^2}{S}\binom{q-1}{k}x^k(1-x)^{q-1-k},\qquad
\int\mathcal A\,\frac{d\Omega}{4\pi}=1 .
$$
เพราะ $\lambda_k$ ลดลงตาม $k$, $\max\mathcal A=q\lambda_0^2/S$ ที่แกน. ตัวเลขนี้ไม่เอาไปคูณกับขอบ JT เพื่อสรุปว่าคอยุบ: โมโนโพลกับเชิงมุม obey คนละสมการ.

| $q=65536$, ครึ่งมุม .30 rad | ขอบแข็ง | ขอบ taper |
|---|---:|---:|
| $\operatorname{Tr}C_w^2$ | 1442.19345 | 1229.59332 |
| $D/\operatorname{Tr}(P w^2P)$ | 1.45815% | 0.32076% |
| $\max\mathcal A$ เทียบกับเฉลี่ย | 45.44 | 53.30 |
| commutator กับ projected transverse dipole / $\|C_w\|_{\rm HS}$ | $4.75\times10^{-4}$ | $3.08\times10^{-4}$ |

Taper ลดการจับข้าม LLL เชิงเมทริกซ์ แต่เพิ่ม peak เมื่อคง total pulse energy. Dipole ใช้ $P n_iP=J_i/(j+1)$; ถ้า $C_w$ axial $J_z$ คอมมิวต์ ส่วน transverse ตัววัดได้จาก $\sum_{k=1}^{q-1}k(q-k)(\lambda_k-\lambda_{k-1})^2/[2(j+1)^2 S]$. นี่ไม่แทน dynamical Maxwell leakage; multipole $m\ne0$ ทั่วไปเชื่อม eigenvalues ที่ต่างกัน. Local 4D actuator ที่ใช้ flavor source $a_\mu^F J_F^\mu$ ยังมี work/force Ward term $f_{\nu\mu}^F J_F^\mu$ และปฏิกิริยาของอุปกรณ์; ความเท่ากันของ mean source ระหว่างบิตไม่ได้ทำให้เทอมเหล่านี้หาย.

## 2. จับพื้นที่ถูก ไม่เท่ากับรู้ว่าโหมดส่งถึงทันเวลา

สำหรับ common-period first-pass และ angular identification ที่สมมติไว้, central mean response ของ normalized emitter/receiver เป็น
$$
\kappa_{AB}=\frac{\operatorname{Tr}(C_A C_B)}{\sqrt{\operatorname{Tr}(C_A^2)\operatorname{Tr}(C_B^2)}} .
$$
ถ้าแกนเดียวกันทั้งสองตัว diagonal และคอมมิวต์, Gaussian receiver เดิมใช้ได้และ energy penalty คือ $1/\kappa^2$ ในแบบอุดมคตินี้. ถ้าแกนต่างกัน operator มัก **ไม่คอมมิวต์**; Weyl drive หมุน detector current ด้วยเมทริกซ์ขึ้นกับเวลา นอกจากเลื่อนค่าเฉลี่ย. ดังนั้นขอบ misalignment ด้านล่างใช้เฉพาะ **central mean และ noise ตรึง** ไม่ใช่การรับรอง BER. กรณี mode mixing, ภายนอกมีการเปลี่ยน phase, หรือ loop periods ต่างกันพร้อม off-diagonal currents ยังไม่คำนวณ.

ใช้ $\big|\operatorname{Tr}(C_A C_B)-q\int w_A w_B d\Omega/(4\pi)\big|\le\sqrt{D_A D_B}$ จาก Cauchy–Schwarz ของ off-LLL operators. สำหรับ taper ใช้ layer cake ของ caps ด้วยน้ำหนัก $6y(1-y)$, เก็บขอบจากมุมต้น/ท้ายแต่ละช่องเพราะ spherical lens area เพิ่มตาม radius (ไม่ได้เรียกค่ากึ่งกลางเป็น rigorous integral). ในงบเดิม $q=65536$, แอมพลิจูดต้องเกิน $.29535$ สำหรับ mean-cut screen หรือ $.70240$ สำหรับเงื่อนไข Cantelli 1% ของพลังงาน oscillator ภายใต้ noise scaling เดิม. สำหรับ taper .30 rad การตัด $.70240$ อยู่ในช่วงมุมเหลื่อม **.14317–.14774 rad**: ต่ำกว่าขอบล่างผ่านเฉพาะ central-overlap screen, สูงกว่าขอบบนไม่ได้รับรองตาม screen นี้. ถ้าไม่รู้ angular map ภายนอก unitarity อย่างเดียวไม่ให้ minimum capture: การหมุนไปฝั่งตรงข้ามให้ overlap ต่ำมากแม้ไม่มี loss. ความล่าช้าหรือ dispersion ยังทำให้ early response เป็นศูนย์ได้แม้ $|t(\omega)|=1$.

เช็กแบบคอมมิวต์จริง (hard sender .30 rad, แกนเดียวกัน): receiver .05 rad ให้ $\kappa=.17645$ และ mean load $.15894$ (เกินขอบ $.05673$); .09 rad ให้ $.31095$, load $.05118$; ตัวรับทั้งทรงกลมได้เพียง $.15054$ และ load $.21837$ เพราะอ่านผิด spatial mode. ถ้าทราบ orientation สามารถเลือก **cap ร่วม** ในสองวงได้ $\theta_{\rm common}=\theta-\beta/2$; ตัวอย่าง $\beta=.30$ ใช้ cap .15 rad ทำให้ matched projected $\kappa=1$ แต่เพิ่ม peak สำหรับ taper เป็น $213.84$ เท่าของค่าเฉลี่ย. ยังไม่ใช่การประกบปากจริง.

[MMP §3.1 และ Appendix D](https://arxiv.org/html/1807.04726v3#S3.SS1) ให้ proxy สำหรับ facing cap: $\nu\gtrsim1+\cos(.30)$ ให้ spread ของความยาวเส้นสนามขา **ภายนอก** ประมาณ $.00404\ell$ เมื่อ $d/\ell=.15$. ไม่ใช้ค่าขานี้เป็น throat transfer; transverse gap ลดลงเมื่อสนามอ่อนใน exterior และกลไก WKB ขอบที่ไกลมากยังใช้ไม่ได้. งานต่อควรแก้ retarded bilinear current transfer: ใน free open channel ที่มี filled sea และ angular transmission $t(\epsilon)$, Fourier positive-frequency response มีเทอม $\int_{-\Omega}^0 d\epsilon\,\operatorname{Tr}[C_A t^\dagger(\epsilon)C_B t(\epsilon+\Omega)]$ จาก particle–hole commutator, ไม่ใช่ $|t|^2$ ตัวเดียว ([Büttiker–Prêtre–Thomas](https://doi.org/10.1103/PhysRevLett.70.4114)); กรณี closed loops ต้องคำนวณแบบ discrete/retarded ให้สอดคล้องกัน.

## 3. แก้ส่วนเชิงมุมของ Einstein–Maxwell จริงในคอ product

ให้ $v=\tan\sigma,\ u=\tau-\sigma$, และ $h(u,\Omega)$ mean zero. ใน throat product ไม่ขยายตัวใช้ ansatz แบบ Kundt
$$
ds^2=r_e^2[-2du\,dv-(1+v^2-h)du^2+d\Omega^2].
$$
เมื่อเขียน $H=-1-v^2+h$ ใน metric ที่ตัด overall $r_e^2$, $R_{uu}=(HH_{,vv}-\Delta_{S^2}H)/2=-H-\Delta h/2$, $R_{uv}=1$, $R_{uA}=0$, $R_{AB}=\gamma_{AB}$, $R=0$. Magnetic $F\propto\sin\theta\,d\theta\wedge d\varphi$ ยังไม่มี current เพราะ $\star F\propto du\wedge dv$, และ Maxwell stress หัก product terms. เหลือ
$$
-\Delta_{S^2}h=16\pi G T_{uu}^{\rm aniso},\qquad
h=\frac{4G}{r_e^2}\,\mathcal T(u)\Psi(\Omega),\ \ 
-\Delta_{S^2}\Psi=\mathcal A-1,\quad \mathcal T=T_{uu}^{2D}.
$$
[Podolský–Ortaggio Eqs. (25), (39), (41)](https://arxiv.org/pdf/gr-qc/0212073v2#page=8) รองรับคลาส exact นี้. Source แบบ $du^2$ อนุรักษ์เพราะ $\partial_v$ เป็น affine null และ determinant อิสระจาก $v$. บนทรงกลมปิด source นี้ต้อง mean zero; **นี่คือ sector เชิงมุมที่หักค่าเฉลี่ยของพัลส์บวกออก ไม่ใช่ stress ของพัลส์เต็มที่มีพลังงานติดลบ**. โมโนโพลต้องให้ $r^2$ ตอบสนองแบบ [JT รอบก่อน](LLL_WINDOW.md), และการวางสอง sector รวมกัน exact ไม่ได้ทำ. การประกบกับภายนอกไม่อยู่ในคำตอบนี้.

Green function ของ $-\Delta$ ที่ mean zero คือ $-\{\ln[(1-\cos\gamma)/2]+1\}/(4\pi)$ มีค่าต่ำสุด $-1/(4\pi)$. เพราะ $\mathcal A\ge0$ และพื้นที่ normalize, **$\Psi\ge-1$ สำหรับทุก aperture**. ที่ cap axial ใช้ harmonic numbers $H_n$: $\Psi_N=H_q-1-\sum p_k H_k,\ \Psi_S=H_q-1-\sum p_k H_{q-1-k}$, $p_k=\lambda_k^2/S$, จาก Beta expectations ของ $\ln x$ และ $\ln(1-x)$. ทั้งสองเป็น extrema เพราะ $-[x(1-x)\Psi']'=\mathcal A-1$ กับ $\mathcal A$ ลดลง. Taper .30 ให้ $\Psi_N=3.97378,\Psi_S=-.99052$: แหล่ง peak สูงไม่ได้ให้ negative metric response แบบไม่มีเพดาน.

สำหรับ return causal curve $du>0$, null inequality ให้
$$
d\sigma/du\ge-\tfrac12+\tfrac12\cos^2\sigma\,(h+|d\Omega/du|^2).
$$
กิ่ง $du=0$ ไปทาง $\partial_v$ เท่านั้นและไม่ช่วยขากลับ. ดังนั้นการลดเวลาเทียบ null radial baseline ระหว่าง **fixed-coordinate cuts** ถูกจำกัดด้วย $4G\int_{u\ge u_{\rm start}}\mathcal T\,du/r_e^2$ แม้อนุญาต steering. Co-propagating front $u=\mathrm{const}$ ไม่เลื่อนใน sector นี้. ยิ่งกว่านั้น ถ้า $h\ge-M_h$ จำกัด, $t_c=u+c\arctan v$ มี gradient timelike สำหรับ $0<c<\min(1,2/(1+M_h))$:
$$
g^{-1}(dt_c,dt_c)=-\frac{c[(2-c)(1+v^2)+c h]}{r_e^2(1+v^2)^2}<0 .
$$
จึงไม่มี CTC ใน **unwrapped exact collar** นี้ แม้เปลี่ยน amplitude ของ $h$; ไม่ใช่ข้อสรุปของภายนอกหรือ geometry ที่ถูก identify ใหม่.

## 4. ตรวจเวลาบนเรือนเดิมและค่าใช้จ่ายของช่องเปิด

ใช้ gate ครึ่งพัลส์เดิม $E\ell=25.68643$, $q=65536$ และ aperture .30 rad: ใน clock model ของ **โมโนโพล** เดิม ใช้ surface route ยาว $\theta r_{\rm cut}$ ต่อด้านเพื่อกระจายคำสั่งและรวบรวมผล; ได้ record $2.867436\ell$ หลังเลือกบิต (เดิม $4.926850\ell$ ทั้งทรงกลม), จุดเริ่ม return ตาม label $u=.358672$. ยังไม่รวมงานของ array. ใช้ label นี้เป็น input แยกใน angular collar fixed-coordinate cuts: ขอบ advance ทั้งพัลส์ $7.615\times10^{-11}\ell$, ขอบช่วงที่เหลือหลัง collection **$2.394\times10^{-11}\ell$**. ที่ขั้วใต้ return advance $3.480\times10^{-12}\ell$, ขั้วเหนือ delay $1.396\times10^{-11}\ell$; ถ้ารอก่อน return จน $u>T$ ผล angular เป็นศูนย์.

มีตัวตรวจ **proper clock เรือนเดียว** ใน isolated angular collar: วางทั้งสอง cuts ที่ขั้วเดียวกัน $\pm s$, static radii, กำหนดเวลารอ proper ของ B เท่ากันสองกรณี. อัตรานาฬิกา A/B ตาม $u$ เหมือนกัน $r_e\sqrt{\sec^2s-h(u)}$ จึงหัก contribution ก่อนปล่อยขากลับ. หลังปล่อย ใช้ $du_{\rm flight}-4s=\int\cos^2\sigma\,h\,du$ และ rationalize อัตรานาฬิกา จะได้ proper shift ในหน่วย $r_e\sec s$
$$
\int h\left[\cos^2\sigma-\frac{\cos^2 s}{1+\sqrt{1-h\cos^2 s}}\right]du .
$$
ตัวอย่างใต้ประมาณ $-1.923\times10^{-12}$ ในหน่วยนี้, เหนือ $+7.715\times10^{-12}$. ทั้งคู่ยังอยู่หลังส่ง; เป็นการเทียบเมื่อกำหนดเวลารอ proper เท่ากัน ไม่ใช่สมมติให้นาฬิกาที่แยกกันซิงก์ล่วงหน้า. Station ที่ขั้วใต้เป็น comparator แยก ไม่ใช่ receiver ของ aperture เหนือใน assembly เดียว. ยังไม่รวมสองระบบเป็น physical fixed-area return solution. RK4 128/256 ตรวจความต่างเชิงตัวเลขเท่านั้น.

## 5. ตัวรับ flavor reference และทางเลือกที่ไม่ต้องรู้เครื่องหมายสัมบูรณ์

ให้ $S$ เป็น species exchange, $\rho_-=S\rho_+ S^\dagger$. ถ้าตัวควบคุม อุปกรณ์อ้างอิง และ observable ทั้งหมด flavor-symmetric (เช่นวัดแต่ singlet แบบ EM/gravity ที่ไม่แยกชนิด), บิตเดิม **แยกไม่ได้**: $\Pr(y|+)=\Pr(y|-)$ จึง BER 50% แม้ส่งผ่านสมบูรณ์. สำหรับ reference อิสระ $\sigma_R$ กับ joint POVM ที่ invariant, $p(y|-,\sigma_R)=p(y|+,S_R^\dagger\sigma_RS_R)$. Data processing ให้ total variation ไม่เกิน $D_{\rm tr}(\sigma_R,S_R^\dagger\sigma_RS_R)$, ดังนั้น BER 1% จำเป็นต้องมี $D_{\rm tr}\ge .98$. [Marvian–Spekkens](https://arxiv.org/abs/1212.3378v1) ให้กรอบ symmetry/reference; ตัวเลขนี้เป็นขอบสองสถานะสำหรับโปรโตคอลนี้. ตัวส่งสมมาตรจาก common symmetric precursor ยังสร้างบิต nonsinglet เดิมด้วยปุ่ม singlet อย่างเดียวไม่ได้.

**ทางเลือกที่ตรวจสอบได้ใน CFT เดิม:** ใช้สองพัลส์ $f_1,f_2$ คนละหน้าต่างไม่ทับกัน ส่งเครื่องหมาย $(s,s\,b)$ โดย $s=\pm1$ สุ่มเท่ากันและ $b$ คือบิต. Ensemble ของแต่ละบิต invariant ภายใต้ swap ทั้งคู่ แต่ sign product ของสอง current observables เป็น invariant และมี signal. ตัวอย่างการเตรียมใน reduced theory ใช้ local sector ควบคุมคู่ species $Z_R$ ที่พลิกภายใต้ swap, reference mixed เท่ากัน, และ coupler $Z_R J_F$ ที่ invariant; ตัวรับต้องวัด **ผลคูณเชิง flavor** ไม่ใช่ pointer EM ที่วัด singlet เชิงเส้น. ไม่สมมติว่ามี coupler กายภาพหรือข้าม Maxwell constraints.

Union bound ของสอง Gaussian signs ให้ BER ไม่เกิน 1% หากแต่ละ gate มี error ไม่เกิน .5% (ไม่ต้องสมมติ vacuum noise อิสระ). Mean energies บวกกันเพราะ waveform support ไม่ทับกัน; SD ของพลังงานรวมใช้ triangle bound เผื่อ correlations. ได้ $E_{\rm tot}\ell=62.9823$, SD upper $37.8944$. ภายใต้ budget เดิม ขอบ Cantelli ที่เกิน sufficient-cut energy คือ $2.610\%$ (ยังไม่รับรอง 1%); ถ้างบเพิ่มสองเท่าโดยคงแบบจำลอง ขอบลดเป็น $0.516\%$. ตัวเลขนี้เป็น **oscillator energy**, ไม่ใช่ความน่าจะเป็นคอยุบหรืออัตราผิดพลาดกายภาพ. ยังไม่ได้แก้ mean metric แบบสองพัลส์กับอุปกรณ์ แต่ต้องรอ gate ที่สองอย่างชัดเจน; ไม่ช่วยรับก่อนเลือกบิต.

**รอบถัดไป:** ระบุ coupler และ matching ที่ gauge-invariant และ causal ให้ได้ก่อนเรียก projected aperture ว่าตัวรับจริง. เปรียบเทียบ single absolute flavor reference กับ exchange-even relative code; คำนวณ finite-band bilinear transfer, angular gauge work และเวลารวบรวมผลจาก source เดียวกัน. ถ้าสมมติฐานต้องใช้ flavor-symmetric linear hardware เท่านั้น ให้ตัดโปรโตคอลเดิม (BER 50%) ไม่ลดเกณฑ์. สำหรับย้อนอดีตยังต้องเปลี่ยน global geometry หรือหากลไกอื่น; aperture และ angular Kundt shift ไม่ได้ปิด causal gap.

ทำซ้ำจาก root: `python chronos/chronos_next_drive/lll_aperture.py --output chronos/chronos_next_drive/lll_aperture_results.json` · [ข้อมูลดิบ](lll_aperture_results.json) · [ผลตรวจ](../../research-mission/lll-aperture-verification/VERIFICATION.txt) · [PDF/DOI](../../PAPER/lll-aperture/README.md).

