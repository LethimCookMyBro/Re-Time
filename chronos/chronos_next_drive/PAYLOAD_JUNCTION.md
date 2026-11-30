# CHRONOS-X · Payload junction และงบเวลาถอดรหัสบิต

**ผล:** เมื่อใส่พลังงานของสัญญาณในสมการประกบ RN–Vaidya จริง พัลส์ขับบางรูปเพิ่มพลังงานของสัญญาณที่ถึงผู้รับ แต่ไม่เพิ่ม *สัดส่วนที่สัญญาณรบกวนเมตริก*. และถ้าไดรฟ์เปลี่ยน lapse ได้ไม่เกินสัดส่วนที่กำหนดตลอดทาง พลังงานขาออกสูงสุดยังลดเป็นศูนย์เมื่อเลื่อนจุดปล่อยเข้าใกล้ขอบฟ้านอก. การอาศัย blue shift เพื่อให้ถอดบิตได้จึงไม่แก้คอขวดในกลไกนี้. ผลได้จาก exterior ตัวเดียว ไม่ใช่การประกบคอรูหนอนสองปาก.

## 1. ผลตอบสนองของพัลส์และสัญญาณในคำตอบเดียว

หน่วย $c_{\rm light}=1$; $m$ และ $E$ เป็น **geometric mass** หน่วยความยาว (พลังงานที่ conjugate กับเวลาที่ infinity คูณ $G$). พิจารณา outgoing neutral null shell ที่รัศมี $r(v)$ แบ่ง RN–Vaidya ประจุเท่ากันสองฝั่ง. ให้ ahead/outside mass $m(v)$, behind/inside mass $\tilde m(\tilde v)$ และสัญญาณพลังงาน $E=m-\tilde m\ge0$. นิยาม $f=1-2m/r+Q^2/r^2$, $\tilde f=f+2E/r$, $P=rf$. ใช้ transparent crossing ไม่มี nongravitational interaction, charge transfer หรือ surface pressure; $f>0,r>|Q|$ ตลอดทาง. ตรึง ahead mass เริ่มต้นเท่ากับ benchmark เดิม: พลังงานสัญญาณมาจากการลดมวลด้านหลัง ไม่ใช่เพิ่มมวล ADM แล้วเรียก geometry เดิม.

**เปลือกตัดกัน:** ที่รัศมีเดียวกัน DTR ให้ $f_{\rm before}\tilde f_{\rm after}=\tilde f_{\rm before}f_{\rm after}$ และ
$$
\frac{E_{\rm after}}{E_{\rm before}}=\frac{f_{\rm after}}{f_{\rm before}},
\qquad E_{\rm after}=E_{\rm before}\left(1-\frac{2\,\delta m}{r f_{\rm before}}\right).
$$
นี่คือการประกบสี่ region จาก [Barrabès–Israel Eq. (82)](https://doi.org/10.1103/PhysRevD.43.1129), [Redmount](https://doi.org/10.1143/PTP.73.1401) และ charged neutral-shell limit ใน [Nakao–Ida–Sugiura](https://doi.org/10.1143/PTP.101.989). พัลส์สองก้อน $-\delta$ แล้ว $+(\delta+\rho)$ อาจมี output gain แม้ net mass $+\rho$: เขียน $P_i=r_i f_0(r_i)$ จะได้ $R=(P_1+2\delta)(P_2-2\rho)/[P_1(P_2+2\delta)]>1$ ก็ต่อเมื่อ $\rho<\delta(P_2-P_1)/(P_1+2\delta)$. ตัวอย่าง discrete ใช้ $(r_1,r_2)=(2.1,3)M$, $(\delta,\rho)=(.01,.001)M$ ได้ $R=1.03069253$. เป็น classical signed null dust comparator; ไม่ถือว่าเปลือกเดลตาพลังงานลบเป็นสถานะควอนตัมจริง.

**ฟลักซ์เรียบ:** การเท่ากันของ $r$ บน shell ให้ $dr/dv=f/2$ และ $d\tilde v/dv=f/\tilde f$. Pressure-free transparent flux continuity บน null tangent เดียวกันให้ $\tilde m_{,\tilde v}=m_{,v}(\tilde f/f)^2$. ดังนั้น
$$
\frac{d\log E}{dv}=-\frac{2m_{,v}}{P},\qquad
\chi=\frac{2E}{P},\qquad
\frac{d\log\chi}{dv}=-\frac{1-Q^2/r^2}{2r}<0.
$$
ผลสุดท้ายใช้ $dP/dv=-2m_{,v}+(1-Q^2/r^2)f/2$ จึงหักเทอม drive **ตรง ๆ**; ที่ DTR jump ค่า $\chi$ ต่อเนื่อง. เทอมผลย้อนกลับนี้ไม่สามารถคง $m_{,v}$ เท่ากันทั้งสองฝั่งโดยไม่เปลี่ยน label: ต้องใช้ $\tilde m_{,\tilde v}$ ตาม matching. วิธีประกบตรงกับ [Ori](https://doi.org/10.1103/PhysRevLett.67.789) และ [Bhattacharjee–Sarkar–Virmani §2](https://arxiv.org/html/1604.03730v2#S2) แต่ที่นี่ใช้ *outer positive-lapse domain* ไม่ใช่ข้อสรุป mass inflation ภายใน. ถ้า $E=0$ ให้ใช้ลิมิต zero-payload; ถ้า $f$ ถึงศูนย์ parameter $r$ ใช้ต่อไม่ได้ และยังไม่พิสูจน์ว่าหน้าสัญญาณจะไม่ออกในอนาคต.

## 2. ขอบการส่งออกที่ยังอยู่แม้ drive ขยายพลังงาน

ถ้าให้ $\chi_A\le\eta$ เป็นเกณฑ์ควบคุมของ null-shell perturbation (ไม่ใช่ trapping threshold), จุดเข้มสุดคือ launch $A$. อีกผล exact ใน positive-lapse region คือ
$$
E_{B,\rm cap}=\frac{\eta P(B)}2
\exp\!\left[-\int_A^B\frac{1-Q^2/r^2}{P(r)}dr\right].
$$
ให้ $P_0(r)=rf_0(r)$ ของ RN precursor. ถ้า drive obeys $P(r)\le(1+\eta_d)P_0(r)$ ตลอด ray จริง, จะได้
$$
E_{B,\rm cap}\le\frac{\eta P(B)}2\left[\frac{P_0(A)}{P_0(B)}\right]^{1/(1+\eta_d)}.
$$
เพราะ $P'_0=1-Q^2/r^2>0$. สำหรับ $B$ คงที่และอัตราส่วน lapse ถูกคุมอย่างสม่ำเสมอเมื่อ $A\to r_+$, ฝั่งขวาไปศูนย์ ($P(B)$ ยัง bounded). นี่เป็นข้อจำกัดของการใช้ **near-horizon launch ใน exterior ที่ยังอยู่ใน regime เดิม**, ไม่ใช่ข้อห้ามต่อการเปลี่ยน causal geometry หรือกลไกที่ไม่ใช้ shell ทรงกลม.

ตรวจเพิ่มโดยเลื่อนเวลาปล่อย $v_A$ เล็กน้อยใน **metric เดียวกัน**. จาก Jacobi variation ของ $r'=f/2$ และ $r(v_B)=B$, ได้ $dv_B/dv_A=(f_A/f_B)\exp(\int_{v_A}^{v_B} f_{,r}dv/2)=E_A/E_B$. จึงไม่ควรเอา gain เป็นกำไร $E\times$duration สำหรับ packet ที่แคบจนอาศัย linear stretch และไม่มี loss. Jacobian เป็นของ front train ภายนอก ไม่ได้พิสูจน์ว่า phase/noise ของสถานะควอนตัมผ่านครบ.

สำหรับพัลส์ conformal เดิม $p(v)=v+\epsilon h(v)$, $h\ge0$ รองรับภายใน flight, กำหนด $X=1/(rf_0)$ ตาม ray ฐาน. ที่ $\epsilon=0$, $d\ln(E_B/E_A)/d\epsilon=-2\gamma\int h X'''dv$ โดย $\gamma=Gc_{\rm drive}/(24\pi)$. ให้ $a=|Q|/r$ และ $z=(1-a^2)/f_0\ge(1+a)/(1-a)$. จะได้ $X'''=f_0[15a^2-3+2z(3a^2-1)-(1-a^2)z^2]/(8r^4)<0$: วงเล็บลดลงเมื่อ $z$ เกินขอบ และที่ขอบเป็น $2(5a^2-4a-3)<0$. ดังนั้น gain สำหรับ $\epsilon>0$ เล็กมีเหตุผลเชิงวิเคราะห์ แม้พลังงานสะสมหลังพัลส์เป็นบวกที่ลำดับ $\epsilon^2$. ไม่บังคับเครื่องหมายที่แอมพลิจูดจำกัด.

| ตรวจด้วย $(M,Q,A,B)=(1,.8,2,8)$, $Gc_{\rm drive}=.1M^2$, $\eta=.01$ | ผล |
|---|---:|
| drive เดิม $\epsilon=.01$ | $E_B/E_A=1.00000293822$; เวลา echo เร็วขึ้น $9.62760\times10^{-6}M$ |
| drive จบก่อนรับ และมวลด้านนอกเพิ่ม | $+2.09989\times10^{-6}M$; ด้านในเพิ่ม $+2.09519\times10^{-6}M$ |
| $\chi_A,\chi_B$ | $.01,\ 5.26318\times10^{-4}$ |
| เพิ่ม drive เป็น $\epsilon=.02$ | ยังได้ gain $1.00000102128$ แต่ echo **ช้าลง** $2.03008\times10^{-6}M$ |
| $\epsilon=.05$ | gain กลับต่ำกว่าหนึ่ง; ขอบ analytic ของ drive กว้างเกินเกณฑ์ weak-drive |
| $dv_B/dv_A$ จาก finite difference และจาก $E_A/E_B$ | $0.99999706178$ และ $0.99999706179$ |

Numerics ใช้ RK4 ใน log distance จาก outer horizon. การเพิ่ม 1800 เป็น 3600 ช่วงเปลี่ยน $E_B/E_A$ น้อยกว่า $10^{-12}$ ในตัวอย่างหลัก; มี independent RK4 ใช้ $r$ โดยตรง. สัญญาณยังใช้เวลาไป–กลับประมาณ $20.412M$ บนนาฬิกาเดิม. ไม่ใส่เวลา dwell, decoder หรือประสิทธิภาพ receiver ลงในเวลา echo นี้.

## 3. เกณฑ์ถอดบิตที่อนุมานจากพลังงาน ไม่ใช่ตั้งเวลาขั้นต่ำเอง

ให้ $g(u)$ เป็น **real coherent displacement** ของสนาม chiral เชิงเส้น รองรับในช่วงเดียวความยาว $T$ และอยู่ใน $H^1_0$. ใช้ Fourier transform แบบ unitary. ถ้า $N$ คือ mean occupation และ $\mathcal E$ คือพลังงาน mean:
$$
\hbar N=2\int_0^\infty\omega|\tilde g|^2d\omega
\ \le\ \sqrt{\mathcal E\int g^2du}
\ \le\ \frac{\mathcal E T}{\pi},\qquad
\mathcal E=2\int_0^\infty\omega^2|\tilde g|^2d\omega .
$$
ขั้นแรก Cauchy–Schwarz; ขั้นสอง Dirichlet Poincaré. ความเป็น compact ของ real profile ไม่อ้างว่า positive-frequency mode มี compact support. ตัวรับอุดมคติเข้าถึงทุกโหมดและต้องตอบทุก trial: equal prior vacuum vs coherent error ตาม [Helstrom](https://doi.org/10.1016/S0019-9958(67)90302-6) คือ $p_e=(1-\sqrt{1-e^{-N}})/2$. ดังนั้น $\mathcal E T/\hbar\ge\pi\ln[1/(4p_e(1-p_e))]$; สำหรับ 1% ได้ $\simeq10.144$. ตัวอย่าง $g=\sin^2(\pi u/T)$ ต่อศูนย์ให้ $\mathcal E T/(\hbar N)=4.49855>\pi$ และต้องใช้ $\mathcal E T/\hbar\simeq14.525$ สำหรับ on–off 1%.

ถ้าใช้ **antipodal phase code** $\pm g$ (และมี phase reference) exponent ของ overlap ใช้ $4N$ ขณะที่ความเค้นเฉลี่ยทั้งสองบิตเท่ากัน. ขอบพลังงาน-เวลาต่อพัลส์จึงลดสี่เท่า; การไม่ผ่าน on–off ไม่ได้ตัด phase code หรือ noncoherent code. การวัดแบบ all modes ถือว่าดีกว่าหรือเท่ากับ local deadline detector ไม่ใช่ประสิทธิภาพของอุปกรณ์จริง.

หลัง drive ผ่านหมด ใช้ stationary exterior เป็น clock conversion ของแพ็กเก็ตใน weak-payload limit. ถ้า **แยกต่างหาก** ให้ geometric budget $E_{B,\rm cap}$ ของ shell ประมาณเพดานพลังงาน mean ของ waveform ที่ปลาย:
$$
T_{B,\rm OOK}\ \gtrsim\ \frac{\pi G\hbar \sqrt{f_B}}{E_{B,\rm cap}}\ln\frac{1}{4p_e(1-p_e)} .
$$
ตัวอย่างให้ $5527.05\,G\hbar/M$ และ $1381.76\,G\hbar/M$ สำหรับ antipodal. เป็นขอบ conditional ไม่ใช่การระบุค่า $G\hbar$ จาก $Gc_{\rm drive}$ และไม่ใช่ความยาวหน้าต่างของคอ. พลังงานที่ผิวตัดของ shell แบบ Brown–York ตรง ๆ คือ $G\Delta\mathcal E_{\rm BY}=B(\sqrt{\tilde f_B}-\sqrt{f_B})=2E_B/(\sqrt{\tilde f_B}+\sqrt{f_B})$; การใช้ $E_B/\sqrt{f_B}$ เป็น upper estimate (กรณีหลักต่างประมาณ $0.0132\%$) ไม่ใช่ exact readout บน shell. Coherent state มี energy fluctuations และ mean cap ไม่รับประกันทุก trial; ยังไม่ได้ propagate wavepacket แบบ coupled quantum-gravity หรือวัด BER.

ขอบนี้บอกว่าใน **โมเดลแคบนี้** fixed decoding window จะล้มเมื่อร่น launch เข้าใกล้ขอบฟ้าพร้อมคุม perturbation สม่ำเสมอ. ไม่ใช้ขอบสำหรับ MMP หรือ FGM ถ้ายังไม่รู้ว่าการประกบที่คอให้ $E_{B,\rm cap}$ เท่าไรจริง.

## 4. ตรวจงานเดิมและเปลี่ยนตัวแปรที่สำคัญต่อเป้าหมาย

- [Freivogel et al. §3.2](https://arxiv.org/html/1907.13140v2#S3.SS2) และ [Hirano–Lei–van Leuven](https://arxiv.org/abs/1906.10715) ใช้ colliding shells และนับข้อมูลใน **BTZ/GJW** มาก่อน. ไม่อ้าง novelty ของ DTR หรือการคิด payload reaction; สิ่งที่ใช้ต่อในโครงการคือ fixed-$Q$ RN envelope และตัวรับที่มี error target ชัดเจน.
- [FGM §4](https://arxiv.org/html/1908.03273v2#S4) แยก co-propagating $1+1$ matter กับ bulk counter-propagating backreaction; การประกบ RN ข้างเดียวไม่ตอบอีก lift, support หรือ transverse profile ของคอ.
- **ทางเลือกที่มีข้อมูลใหม่:** ใน [Freivogel–Fumagalli–Tomašević 2026 §4.3](https://arxiv.org/html/2606.12528v2#S4.SS3) โหมด charged massless lowest-Landau-level ใน MMP แบบ fixed background ส่งผ่านได้ใกล้หนึ่งที่ความถี่ต่ำ ขณะที่ scalar ทั่วไปถูกกดและได้ประโยชน์จาก resonance แคบ. จึงคุ้มกว่าทดสอบ finite-window detector ของ carrier นี้ แทนเพิ่ม gain ของ RN. **ขั้นตัดสิน:** หาโดเมนที่ finite-band charged packet ผ่านตัวรับได้ก่อน deadline โดยรวม Maxwell current, detector phase/charge reference และเทียบ energy budget ของคอใน [MMP §5.4](https://arxiv.org/html/1807.04726v3#S5.SS4); ใช้ null-junction cap เป็น regression ของ exterior แต่ไม่ยก scalar Helstrom bound ไปแทน charged fermion. ถ้าเลือกบิตได้ใน common precursor ให้ตรวจ causal return ทั้งสองทิศอีกครั้ง ไม่ถือว่าผ่านคอแล้วจึงย้อนเวลา.

ทำซ้ำจาก root: `python chronos/chronos_next_drive/shell_payload.py --output chronos/chronos_next_drive/shell_payload_results.json`. [ข้อมูลดิบ](shell_payload_results.json) · [ผลทดสอบ](../../research-mission/payload-junction-verification/VERIFICATION.txt) · [ไฟล์อ้างอิง](../../PAPER/payload-junction/README.md).

