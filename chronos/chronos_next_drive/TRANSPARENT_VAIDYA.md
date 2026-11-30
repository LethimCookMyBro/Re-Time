# CHRONOS-X · ส่งพัลส์ผ่านคอที่ตอบสนองทั้งสองฝั่ง

**ผลใหม่:** สร้างคำตอบเชิงแจกแจงของ Einstein–Maxwell ในแบบจำลองเปลือกทรงกลมที่ให้ฝุ่นนัลล์พลังงานบวกผ่านคอได้โดยไม่ฝากฟลักซ์ไว้บนผิว ปากรับตอบสนองแบบ outgoing RN–Vaidya จากพัลส์เดียวกับฝั่งส่ง ไม่ต้องกำหนดเวลาเหลื่อม บนหน้าต่างที่ทดสอบพัลส์ \(6\times10^{-4}M\) ผ่านได้; พัลส์ \(10^{-3}M\) ทำให้คอฝั่ง A ถึง **ผิว marginal** แม้ที่รัศมีเริ่มต้นพัลส์ยังไม่ใหญ่พอให้ \(f_A=0\). มีเวลาร่วมที่เพิ่มบนเส้นเหตุทุกเส้นในโดเมนที่ต่อจริง จึงใช้เป็นตัวควบคุมการส่งไปข้างหน้า ไม่ใช่กลไกย้อนอดีต.

## 1. สมการที่รอยต่อ ไม่ตรึงปากรับ

หน่วย \(G=c=M=1\). แต่ละฝั่งมี \(ds_i^2=-f_i\,dx_i^2+2\epsilon_i\,dx_i\,dr+r^2d\Omega^2\), \(f_i=1-2m_i(x_i)/r+Q^2/r^2\), โดย \((x_A,\epsilon_A)=(v,+1)\) และ \((x_B,\epsilon_B)=(u,-1)\). เก็บภายนอก \(r\ge R(s)\) สองชิ้นแล้วต่อที่ proper time \(s\) ของผิวเดียวกัน. จับคู่ pullback ของ Maxwell สองฟอร์มบนทรงกลมด้วยการวางแนวที่สอดคล้องกัน; flux ที่มองออกจากปลายอนันต์ทั้งสองมีประจุคนละเครื่องหมาย. พัลส์เป็นกลาง. ผิวทรงกลมหนาศูนย์มี stress \(S^a{}_b=\mathrm{diag}(-\sigma,p,p)\).

ให้ \(w=\dot R,\ \beta_i=\sqrt{w^2+f_i},\ \dot x_i=(\beta_i-\epsilon_i w)^{-1}\). normal ของแต่ละฝั่งชี้ออกจากคอ. จาก \(\mathcal K_i=n_i\cdot\nabla_U U=(\ddot R+f_{i,r}/2-\epsilon_i f_{i,x}\dot x_i^2/2)/\beta_i\) และ [Israel](https://doi.org/10.1007/BF02710419) ได้
\[
 \sigma=-\frac{\beta_A+\beta_B}{4\pi R},\qquad
 8\pi p=\mathcal K_A+\mathcal K_B+\frac{\beta_A+\beta_B}{R}.
\]
ฝุ่นนัลล์ที่ผ่านโดยรักษาพลังงานเฉพาะที่มีฟลักซ์จาก A \(m_A'(v)\dot v^2=\mathcal L\ge0\) และที่ B \(m_B'(u)\dot u^2=-\mathcal L\), วัดด้วย 4πR² คูณ projection บนผิว. ทั้งสองให้ normal pressure \(+\mathcal L\), แต่การไหลเข้าผิวสุทธิศูนย์:
\[
 \dot m_A=\mathcal L(\beta_A-w),\quad
 \dot m_B=-\mathcal L(\beta_B+w),\quad
 \frac{d}{ds}(4\pi R^2\sigma)=-8\pi R p\,w.
\]
เครื่องหมายของเทอมเร่งจากพัลส์คือ \(-\mathcal L/R\) ที่ทั้งสอง pressure terms รวมกัน; การอนุรักษ์ฟลักซ์จึงไม่อนุญาตให้ละแรง. \(\dot m_A+\dot m_B\) ไม่จำเป็นต้องเป็นศูนย์เพราะเป็นพารามิเตอร์มวลที่ใช้เวลาต่างกัน. เช็ก normal junction แยก: เมื่อ \([T_{nn}]=0\), \(S^{ab}\bar{\mathcal K}_{ab}=0\), ซึ่งตามจาก \(\beta_A \mathcal K_A-\beta_B\mathcal K_B=-(\beta_A^2-\beta_B^2)/(2R)\) ในคำตอบนี้. การกำหนด transmitted dust เป็นเงื่อนไขตัวแบบ ไม่ได้พิสูจน์ว่าชั้น exotic จริงจะโปร่งใส. [Ishak–Lake](https://doi.org/10.1103/PhysRevD.65.044011) ให้บริบทในการใช้ net-flux transparency.

**กฎสสารและตัวตรวจอิสระ:** \(p=p_0+\eta(\sigma-\sigma_0)\), \(\eta=.85\) เป็น slope เชิงปรากฏการณ์. สมการพลังงานให้ \(\sigma(R)=(\sigma_0+c_0)(R_0/R)^{2(1+\eta)}-c_0,\ c_0=(p_0-\eta\sigma_0)/(1+\eta)\). จึงหา \(\beta_B=-4\pi R\sigma(R)-\beta_A\) แล้วสร้าง \(m_B\) จาก angular constraint ได้โดยไม่ใช้ ODE ของ \(m_B\); เทสต์ใช้เป็นตัวตรวจอิสระ. ใกล้จุดนิ่งสมมาตร สูตรของ [Eiroa–Romero](https://arxiv.org/abs/gr-qc/0303093) ให้ \(V''=f''-f'^2/(2f)+(1+2\eta)(f'/R-2f/R^2)\). ที่ \(Q=.99999,\ R_0=1.15\) ได้ \(V''=.049332476/M^2>0\), \(\sigma_0M=-.018043576\), \(p_0M=.069228576\). ตรวจเฉพาะ linear radial stability ของจุดนิ่งก่อนพัลส์.

ที่ \(R\) **ถูกบังคับให้คงที่** การอนุรักษ์ให้ \(b=\beta_0-\beta_A,\ \beta_B=\beta_0+b,\ \Delta m_B=-\Delta m_A-Rb^2\) และ \(du/dv=\beta_A/\beta_B>0\). ในกรณีนี้ \(\sigma\) คงเดิมแต่ pressure ต้องตอบสนอง; จึงไม่แทน free barotropic evolution. สำหรับ free near-symmetric weak drive, \(\delta\ddot R+(V''/2)\delta R=-m_A'(s/\sqrt{f_0})/(R_0 f_0)\); การตอบสนองของโค้ดเข้าใกล้ integral ของ forced oscillator ในขีดพัลส์อ่อน.

## 2. ผลคำนวณและเหตุการณ์คนละแบบ

อินพุต \(m_A(v)=1+\Delta m_A S_5((v-8)/10)\), \(S_5(x)=6x^5-15x^4+10x^3\) ใน \(0<x<1\), ตรึงค่าที่ปลายช่วง. พัลส์เป็น **incoming boundary data** จากฝั่ง A; ไม่ได้สร้างโดยผู้ส่งบนสถานีรัศมีจำกัด. Probe คือรังสีทดสอบ radial ซึ่งข้ามคอไปสะท้อนที่ \(r_B=1.5M\), กลับข้ามคอ และออกถึงสถานีเดิม \(r_A=1.8M\). มวลของ probe และแรงสะท้อนไม่ย้อนกลับเข้าคำตอบ; การสะท้อนพัลส์ที่มีพลังงานจำกัดจริงจะต้องเพิ่มกระแสตรงข้ามใน B. นาฬิกาสถานีคำนวณจาก \(\int\sqrt{f_A(v,r_A)}\,dv\) ในสาขาที่ป้อนจริง ไม่เทียบตัวเลข \(u,v\) ตรง ๆ.

| กรณี | ค่าที่ตรวจได้ |
|---|---|
| ไม่ขับ | echo \(+14.973088004M\) จาก optical integral RN; probe ที่ส่งและรับก่อนพัลส์ให้ผลเดียวกัน |
| \(\Delta m_A=.0006M\) | \(m_B/M=.9993999725\); \(R_{\min}=1.115611519M\) ภายใน \(s\le24M\); \(f_A\) ต่ำสุด .009647594. ที่ \(v_{\rm send}=13M\) echo \(+15.852792456M\), ช้าลง \(0.879704452M\) จากสาขาปิดพัลส์. Energy-consistency residual \(3.77\times10^{-10}M\) และ normal-stress residual \(1.74\times10^{-18}/M^2\) ใน normalization ของโค้ด. |
| \(\Delta m_A=.001M\) | ตรวจพบ \(f_A=0\) ที่ \(s=14.545011939M,\ R=1.045955532M,\ w=-.019476696\), ขณะที่ \(f_B=.003824400>0\). ที่ \(R=R_0\) ถ้าตรึงผิวไว้ \(f_A\) ยังเป็นบวก ดังนั้นการหดตัวจริงทำให้เกณฑ์ fixed-cut ใช้แทนไม่ได้. หยุดที่ผิว marginal; ไม่ใช่หลักฐาน event horizon, ไม่ใช่จุดที่รอยต่อหมดสภาพ timelike, และไม่ได้ทำนายสถานะหลังจากนั้น. |

ผลเพียงสองขนาดพัลส์นี้ไม่ใช่ critical amplitude ทั่วไป. ช่วง regular ตรวจ step halving และเกณฑ์ echo; กรณี marginal ตรวจตำแหน่ง crossing ซ้ำที่ 4,800 steps. **ข้อจำกัดทางสสารยังอยู่:** รังสี A→B ที่วิ่งร่วมกับพัลส์มี \(T_{kk}=0\) จากฝุ่นและสนาม Coulomb ใน bulk ขณะที่บนผิวให้ \(\int T_{kk}d\lambda=\sigma\,\omega<0\), \(\omega=-U_\Sigma\cdot k>0\). พัลส์บวกจึงไม่จัดหาสสารที่ทำให้คอผ่านได้ และ \(\eta\le1\) ไม่ใช่หลักฐานวัสดุจริง. ใน static extremal formal control \(Q=M,\ R\downarrow M\), magnitude พลังงานผิว \(2R\sqrt{f}=2(R-M)\) ลดลง แต่ round-trip proper time ไปยังรัศมีสถานีและ relay ที่ตรึงไว้โตเป็น \(4M^2\sqrt{f_A(r_A)}/(R-M)\); ลดโครงสร้าง exotic ในลิมิตนี้ไม่ให้การส่งที่เร็วโดยอัตโนมัติ.

## 3. เกณฑ์รับก่อนส่งถูกตัดออกในเรขาคณิตที่แก้จริง

เลือก \(\alpha>0\) ให้ \(\alpha\sup_i f_i\le1\) บนโดเมน regular. ตั้ง \(t_A=v-\alpha r,\ t_B=u+\alpha r\). บนทั้งสองฝั่ง \(g^{-1}(dt_i,dt_i)=-2\alpha+\alpha^2 f_i\le-\alpha\), และ \(dt_i\) มีทิศที่เพิ่มบน future causal cones. ให้ \(\xi_i(s)=t_i|_\Sigma\); ทั้งคู่เพิ่มอย่างเคร่งครัด. ใช้ \(T_i=\xi_i^{-1}(t_i)\) บน slabs ที่อยู่ในช่วงของ \(\xi_i\). สองนิยามตรงกันที่ \(T=s\) บนผิว จึงได้เวลาต่อเนื่องที่เพิ่มบนทุกเส้นเหตุ รวมการข้ามผิวซ้ำ. ขอบ strictly timelike เฉพาะที่ยังอยู่เมื่อขยายกรวยแสงเล็กน้อย; ดู [Chruściel–Grant–Minguzzi](https://arxiv.org/abs/1301.2909) สำหรับการทำ time function ให้เรียบ. ข้อพิสูจน์ไม่อาศัยการยิง ray เพียงตัวเดียวและไม่ต้องใช้ \(f>0\); ขอบเขตคือ geometry ที่ต่อจริงใน slabs เหล่านี้ ไม่ใช่ส่วนต่อที่ยังไม่ได้ระบุ.

**ทางไปสู่ปลายอนันต์เดียว:** การตั้ง offset ระหว่างสองปลายไม่สร้าง exterior ร่วม. แม้ตัวควบคุมแบบตัดลูกบอลสองลูกใน Minkowski เดียวและต่อผิวตามเวลาเดียวกันจะให้ topology ถูกต้อง (ดู [Visser](https://doi.org/10.1103/PhysRevD.41.1116)), การเร่งผิวกลมที่แข็งแบบ Born ฝั่งเดียวแล้วต่อแบบคอยาวศูนย์ไม่รักษา induced metric. ใน Fermi–Walker frame ของปากไม่หมุนที่มี proper acceleration \(\mathbf a(s)\) ผิวมี \(h=-(1+R\mathbf a\cdot\mathbf n)^2 ds^2+R^2d\Omega^2\) เมื่อ lapse บวก. จาก \({}^{(3)}\mathcal R=2/R^2-2\Delta_{S_R^2}N/N\) ได้ \(2/R^2+4(\mathbf a\cdot\mathbf n)/(R(1+R\mathbf a\cdot\mathbf n))\) ซึ่งไม่คงที่เมื่อ \(\mathbf a\ne0\); ฝั่งนิ่งมี scalar \(2/R^2\) คงที่. ไม่มีการเปลี่ยนชื่อพิกัดที่จะทำผิวสองอัน isometric. ข้อจำกัดนี้ไม่ตัดคอที่ยาวจำกัดหรือปากที่เสียรูป; [Morris–Thorne–Yurtsever](https://doi.org/10.1103/PhysRevLett.61.1446) ใช้ metric คอที่ตอบสนองและไม่ใช่การจับผิวกลมตรง ๆ.

## 4. งานใกล้เคียงและตัวชี้ขาดรอบถัดไป

| แหล่งงานต้นฉบับ | ความต่างที่สำคัญ |
|---|---|
| [Poisson–Visser (1995)](https://arxiv.org/abs/gr-qc/9506083), [Eiroa–Romero (2004)](https://arxiv.org/abs/gr-qc/0303093) | Radial linear stability รอบ static thin shell; ไม่ได้ทดสอบการส่งผ่านของพัลส์นี้ |
| [Frolov–Novikov (1990), §§II–IV](https://doi.org/10.1103/PhysRevD.42.1057) | มี thin shell สถิตระหว่าง Schwarzschild ต่างมวลและ clock redshift แล้ว และอภิปราย payload เปลี่ยนความไม่สมมาตร; ส่วนเพิ่มที่นี่คือ finite neutral pulse ที่ใช้สมการมวลและรอยต่อเดียวกัน ไม่ใช่ความใหม่ของ clock redshift |
| [Nakao–Uno–Kinoshita (2013)](https://doi.org/10.1103/PhysRevD.88.044036) | งานใกล้ที่สุดด้าน backreaction ของ payload: ส่งเปลือกฝุ่น **มีมวล** ผ่านคอ exotic ที่ไม่มีประจุ และคำนวณการอยู่รอดหลังชน. ไม่อ้างว่าการตอบสนองของคอหรือแนวคิดทดสอบพัลส์เป็นของใหม่ |
| [Koga et al. (2026), §3](https://arxiv.org/html/2505.20040v4#S3) | มี RN–Vaidya และ null junction เพื่อก่อรูหนอนใช้ negative-energy bulk; ไม่ใช่ smooth positive pulse ผ่าน timelike seam ที่มีอยู่แล้ว. |
| [FGM §2](https://arxiv.org/html/1908.03273v2#S2) และ [FKZ §II.2](https://arxiv.org/html/2305.03887v1#S2.SS2) | FGM ใช้ cover สองคอและ quotient ที่สลับปลายและคอ; FKZ วางสอง disks ใน exterior เดียว. ไม่มีสิทธิ์ใช้แผนที่สองปลายจากงานนี้แทนทั้งเรขาคณิตของงานเหล่านั้น. |

Council: สาม subagents ตรวจ junction, prior art และ causal assumptions คนละทาง; outsider และ executor สังเคราะห์ในรอบหลัก ไม่อ้าง model diversity. Cross-review ใช้ subagent เดิม: คำนวณ echo หลังพัลส์ซ้ำด้วย optical integrals แบบ Gauss–Legendre 160 จุด ต่างจาก numerical ray ไม่เกิน \(4.3\times10^{-10}M\) และพบว่า input ซึ่งส่งใกล้ปลายวิวัฒน์อาจคืนเวลารับนอกโดเมน; แก้แล้วด้วย bound ที่ใช้เวลาจากรอยต่อทั้งสองฝั่ง. ฝ่าย geometry เลือก flux ที่อนุรักษ์; ฝ่าย prior art แยก payload trial ที่มีอยู่แล้ว; ฝ่าย skeptical ชี้ว่าการขับจากอนันต์ไม่ใช่คำสั่งเลือกบิตบนสถานี และไม่มี exterior กลับอีกเส้น. **การทดสอบถัดไป:** ตรวจ junction บน cover ของ FGM ที่มีสองคอและใช้แหล่งจำกัดรัศมีทั้งคู่ตาม symmetry ก่อนแก้รังสี. ติดตามการขนส่งโหมดเชิงมุมแรกและตรวจว่าเวลาเดียวกันบนทั้งสอง seam ยังใช้ได้หรือไม่. หากหลุดจากกรอบนาฬิกาเดียว ต้องหา causal return จริง ไม่ตีความว่าหลุดจากกรอบแล้วเท่ากับมี CTC.

[โค้ด](transparent_vaidya.py) · [ผลกรณี regular](transparent_vaidya_results.json) · [ผลกรณี marginal](../../research-mission/transparent-vaidya-verification/marginal.json) · [เอกสารฉบับเต็มและ SHA-256](../../PAPER/transparent-vaidya/MANIFEST.json)
