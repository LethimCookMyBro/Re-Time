# CHRONOS-X · รังสี Kerr–Schild, แกนเรียบ และนาฬิกาภายนอก

**ผลที่แยกกัน:** (i) ถ้าคง Kerr principal congruence บน Minkowski background แล้วต่อแกนแบนกับ exact Kerr ต้องมี pointwise NEC violation ตามรังสีที่เชื่อมกัน แม้ scalar profile ขึ้นกับเวลาและมุม (ii) แกนเรียบแบบปลายเดียวที่กำหนด effective stress สามารถมีเส้นทางกลับถึงนาฬิกานอกแหล่งสสารก่อนออก แต่ตัวอย่างนี้ไม่มีการก่อตัวจากผิวเตรียมแบบ achronal และไม่ใช่ช่องส่งบิตที่ควบคุมได้

[Primary-source comparison](../../research-mission/kerr-schild-core-verification/PRIMARY_DISCOVERY.md) · [Results](../../research-mission/kerr-schild-core-verification/results.json) · [Verification](../../research-mission/kerr-schild-core-verification/VERIFICATION.txt)

## 1. การจับคู่บนรังสี: ข้อจำกัด NEC

ให้ \(g=\eta+2H k\otimes k,\ \eta=(-+++),\ k_T=1,\ H=F/\Sigma\), \(b=a\cos\theta,\ \Sigma=r^2+b^2\) บน Cartesian แผ่นเดียว \(r\ge0\). พิกัดเชิงรังสีมาจาก \(\mathbf x=r\hat n+a\hat{\mathbf z}\times\hat n\), \(T=u-r\), \(\hat n\) คงที่ต่อรังสี. \(k=dT+\hat n\cdot d\mathbf x\); \(\ell=g^{-1}k=\eta^{-1}k\) เป็น affine และ \(D=\ell^a\partial_a=\partial_r|_{u,\theta,\psi}\), ทิศไปอดีตเมื่อ \(Dr=1\). โปรเจกต์ \(d\mathbf x\) ลงระนาบ \(\hat n^\perp\) ได้ \((rI+bJ)d\hat n\), \(J^2=-I\). ดังนั้น screen optical matrix คือ \((rI-bJ)/\Sigma\) (เครื่องหมายของ \(J\) ตาม orientation); \(LL^\top=I/\Sigma\), trace \(2r/\Sigma\), \(\omega^2=2b^2/\Sigma^2\). Kerr–Schild correction ไม่เปลี่ยน screen matrix สำหรับ affine principal direction นี้.

เลือก \(n\) null ที่ \(\ell\cdot n=1\) และ unit screen \(e\). ใส่ optical data ใน [Ortaggio–Pravda–Pravdová, Eqs. (25)–(28)](https://arxiv.org/pdf/0808.2165v2#page=6), ซึ่งใช้ profile \(-H\) และไม่สมมติ vacuum ในชุดสมการนี้:
\[
 G=\frac{rF'-F}{\Sigma^2},\quad R_{\ell n}=\frac{F''}{\Sigma}-2G,\quad R_{ee}=2G,\quad
 R_{\ell\ell}=R_{\ell e}=0,\quad
 \Xi=R_{ee}-R_{\ell n}=4G-\frac{F''}{\Sigma}=-\frac{\Sigma}{r}G'.
\]
ไพรม์ดิฟตาม \(D\) ไม่ใช่ดิฟที่ \(T\) คงที่. โดย \(N=\ell+s e-s^2n/2\) เป็น null,
\(R_{NN}=s^2\Xi-s^3R_{en}+\tfrac14s^4 R_{nn}\).
NEC บังคับ \(\Xi\ge0\) จึง \(G'\le0\) ที่ \(r>0\). อนุพันธ์ขวางอาจเปลี่ยนเทอมลำดับสูงแต่แก้เทอม \(s^2\) ติดลบไม่ได้. ตามรังสีเดียวกัน flat cap ให้ \(F=0\), exact Kerr collar ให้ \(F=Mr\), \(G=0\) ทั้งสองปลาย; monotonicity จะให้ \(G\equiv0\) จึง \(m=F/r\) คงที่ ซึ่งขัดกับ \(0\to M>0\). นี่เป็นเงื่อนไขจำเป็น ไม่ใช่ NEC test ที่ครบทุกทิศ. กรณี radial stationary ตรงกับ [Burinskii et al., Eq. (20)](https://arxiv.org/pdf/gr-qc/0109085v2) และ \(\Xi=8\pi(\rho+p_\perp)\).

**แผ่นเดียวถึง disk:** ถ้าไม่กำหนด open flat cap แต่ต้องการเมตริก \(C^2\) ผ่าน disk บน standard positive-\(r\) sheet, ณ จุดใน open disk สองด้านมี \(k_Z\to\pm|\cos\theta|\ne0\). ความต่อเนื่องของ \(g_{TT}\) และ \(g_{TZ}\) บังคับ \(H\to0\) ทั้งสองฝั่ง; \(F'\) มีขอบเขตจึง \(G(0)=0\). สำหรับ non-equatorial ray ที่ถึง exact collar, NEC จึงบังคับ \(F=Mr\) บน ray ทั้งช่วง. หาก exact collar ครอบ bundle ที่เข้าถึง disk จุดเดียวกันจากทั้งสองด้าน \(H\sim \frac{M|Z|}{|\cos\theta|b^2}\) ให้ cusp ที่ขัด \(C^1\). เงื่อนไขนี้ใช้กับ Cartesian sheet นี้เท่านั้น ไม่ใช่ two-sheet extension หรือกรณีที่ตรง Kerr แค่ initial slice.

**ขยายให้เปลี่ยน congruence บน positive segment:** ใน flat rank-one ansatz ที่ไม่ตรึง \(k\), แต่นอร์มัลไลซ์ \(k_T=1\) และ \(H>0\), Eq. (11) ใน [Ortaggio et al.](https://arxiv.org/pdf/0808.2165v2#page=4) ให้ \(R_{\ell\ell}=-2H\|\nabla_\ell\ell\|_{\rm screen}^{2}\). NEC จึงบังคับ affine straight rays บน Minkowski background (เทอม non-affine ขนาน \(\ell\) หายโดย \(\ell^T=-1\)). รังสีที่ออกจาก open exact Kerr collar จึงตรงกับรังสี Kerr เดิมจนถึง first zero ของ \(H\); ในย่านเปิดรอบแต่ละช่วงสั้นที่ยัง \(H>0\) flow มาจาก open collar เช่นกัน จึงได้ optical data เดิมไม่ใช่แค่เวกเตอร์ตรงกันที่จุดเดียว. ถ้า first zero อยู่ที่ \(0<p<q\) บนรังสีที่มี exact Kerr ที่ \(q\), \(F(p)=0\) และ \(G\) ไม่เพิ่มไปทาง \(q\) ภายใต้ NEC. จาก \(M=\int_p^q wG\,dr\), \(G(q)=0\), และ \(w=\Sigma^2/r^2\), ได้
\[
 H'(p)>\frac{\Sigma(p)}p\frac{M}{\int_p^q w\,dr}>0 .
\]
ดังนั้น \(H\) ต้องเปลี่ยนเป็นลบเมื่อเข้าด้านในทันที; ถ้าต้องการ \(H\ge0\) เรียบถึง flat cap จะมี \(H'(p)=0\) และต่อไม่ได้. ข้อนี้ยังไม่ห้ามการต่อผ่าน negative \(H\) ที่ \(k\) เปลี่ยนจริง, background อื่น, หรือ geometry ที่ไม่ใช่ rank-one.

## 2. ปริมาณต่ำสุดของความเค้นที่ตก NEC

สำหรับ \(0<p<q\) และ flat-to-Kerr fixed ray ให้
\[
 l(r)=\tfrac12\log\frac{\Sigma(r)}{\Sigma(p)},\quad L=l(q),\quad
 \partial_lG=-\Xi,\qquad M=\int_p^q wG\,dr,\quad w=\Sigma^2/r^2 .
\]
ถ้า \(A=\sup(-\Xi)_+\), จาก \(G(p)=0\) ได้ \(G(r)\le A l\). ถ้าเพิ่มข้อกำหนด \(\Xi_+\le\lambda A\), จาก \(G(q)=0\) ได้ \(G(r)\le\lambda A(L-l)\). ดังนั้น
\[
 A_*=\frac{M}{\int_p^q w\, h(l(r))\,dr},\qquad h(l)=l
 \quad\text{หรือ}\quad h(l)=\min[l,\lambda(L-l)] .
\]
นี่คือ **sharp infimum ของ projection บนรังสี** ไม่ใช่ค่าที่ profile เรียบต้องบรรลุ. สร้าง \(u=l e^{-\delta L/l}\), \(0\le u_l\le1\). สำหรับกรณีแรกคูณ decreasing flat taper \(e^{-\delta(q-p)/(q-r)}\); สำหรับกรณีสองใช้ \(v=\lambda(L-l)e^{-\delta L/(L-l)}\) และ \(Y=(u^{-1/\delta}+v^{-1/\delta})^{-\delta}\). อนุพันธ์ย่อยของ smooth minimum อยู่ใน \([0,1]\) จึง \(-\lambda\le Y_l\le1\); ทั้งสองสร้างแบบเรียบ flat ทุกอันดับที่ขอบและ \(Y\to h\) ภายใน. Normalize \(G=M Y/\int wY\,dr\); อินทิเกรต \(m'=wG\) จึงตรงทั้งสอง collar.

อีกขอบหนึ่งไม่ขึ้นกับการคุม peak: \(B=\int_0^L\Xi_-\,dl=\int_0^L\Xi_+\,dl\), \(G\le B\) จึง
\[
 B>\frac{M}{W},\qquad W=\int_p^q w\,dr
 =\frac{q^3-p^3}{3}+2b^2(q-p)+b^4(1/p-1/q).
\]
อินฟิมัมคมโดยให้ \(G\) เป็น plateau ที่ต่อปลายด้วย smooth steps ช่วงแคบแล้ว normalize. \(W\) น้อยสุดที่ equator. **ไม่ใช่ ANEC หรือ QEI:** น้ำหนัก \(dl=r\,dr/\Sigma\) มาจาก optical projection และ \(R_{\ell\ell}=0\) บน principal null ray เอง.

max peak lower bound เหนือมุมได้จาก minimize moment ใน \(y=b^2\). สำหรับ \(h=l\), เขียน moment ด้วย \(\frac12\int_{p^2}^{r^2}(r^2+y)^2/(t+y)\,dt\); \(f''(y)=2(r^2-t)^2/(t+y)^3\) ให้ strict convexity. ที่ \(a=.05M,\ q=.99985r_-,p=.2q\) ได้จุดเข้มที่สุดนอก equator \(|\cos\theta|=.0094951052\), \(A_*=1.4529203\times10^9 M^{-2}\) (แกนหมุน \(9.990995\times10^5 M^{-2}\)); cap สมมาตร \(\lambda=1\) ที่รังสีเดียวกันได้ \(3.9565724\times10^9 M^{-2}\). smooth sequence ที่ \(\delta=.0005\) อยู่เหนือ \(A_*\) ราว \(0.990\%\). ขอบ \(B\) ที่ equator คือ \(1.5461795\times10^9 M^{-2}\). เมื่อ \(p/q\) คงที่และ \(a/M\to0\), \(b_*/q\) คงที่ในสาขาที่ minimum อยู่ภายใน; peak floor สเกล \(M/q^3\), จึง \(M^4/a^6\) เมื่อ \(q\) ใกล้ \(r_-\).

## 3. Phase boundary จริงในครอบครัว stationary

ใช้ \(F=rm(r)\) โดย \(m=-\nu c B((r-c)/w_b)+M S_\infty((r-r_{\rm ramp})/(q-r_{\rm ramp}))\), \(B(u)=e^{1-1/(1-u^2)}\) เมื่อ \(|u|<1\) และ 0 นอกช่วง; \(S_\infty(t)=e^{-1/t}/(e^{-1/t}+e^{-1/(1-t)})\) ระหว่าง 0 กับ 1 และต่อด้วยค่าคงที่. เลือก supports ไม่ทับกัน. \(m=0\) บนย่านคลุม disk/ring ทั้งหมด; metric เรียบเพราะเป็น Minkowski ตรงย่านนั้นและ determinant ไม่เสื่อมเมื่อ \(r>0\). ใช้ \(S=r^2+a^2\), \(\Delta=S-2mr\).

Cartesian KS time สูญเสีย temporal gradient ครั้งแรกเมื่อ \(\nu_T=\min_r r/(2cB)\). แต่ chronology threshold จริงคือ
\[
 \nu_{\rm ax}=\min_r \frac{r(1+r^2/a^2)}{2cB},\qquad \nu_T<\nu_{\rm ax}.
\]
สาเหตุ: ใน negative band \(\Delta>0\) เสมอและกำหนด \(t_*=T-\int 2m_-r/\Delta\,dr\), \(m_-\le0\) เป็น bump, integrand ต่อด้วยศูนย์ที่ขอบ. ใน band ได้
\[
 g^{-1}(dt_*,dt_*)=-\frac{S^2-a^2\Delta\sin^2\theta}{\Sigma\Delta},\qquad
 g_{\varphi\varphi}=\sin^2\theta\,(S^2-a^2\Delta\sin^2\theta)/\Sigma .
\]
นอก band \(dt_*=dT\) และ \(g^{TT}=-1-2H<0\). ดังนั้น \(\nu<\nu_{\rm ax}\) ไม่มี CTC ทั่วแผ่นแม้ KS slicing เสีย. ที่เท่ากัน gradient ยัง nonzero causal จึงเพิ่มตลอดทุก future timelike curve; มี closed null Killing geodesic ที่ equator เพราะ \(g_{\varphi\varphi}=0\) และ gradient ของมันหายที่จุดต่ำสุดและบน reflection plane. เมื่อมากกว่า threshold \(g_{\varphi\varphi}<0\) บางวง. ตำแหน่ง minimum ของ log ratio มีหนึ่งจุด: อนุพันธ์อันดับสองใน \(u\) มี lower \(2-3(w_b/(c-w_b))^2>0\) สำหรับ \(w_b\le c/2.5\), อนุพันธ์เปลี่ยนเครื่องหมายตั้งแต่ขอบซ้ายถึง \(u=0\). **นี่เป็น bifurcation ตาม \(\nu\) ระหว่างเมตริก stationary ต่างกัน ไม่ใช่เหตุการณ์ก่อตัวตามเวลา.**

## 4. สองเส้นทางและความหมายของเวลาที่อ่านได้

บน equator, \(k=dT+(r^2/S)dr-a\,d\varphi\). สำหรับ \(W=-\partial_\varphi-\varepsilon\partial_T\), \(g(W,W)=S-\varepsilon^2+2H(a-\varepsilon)^2\). ที่รัศมี threshold ของ parameter family ซึ่ง actual \(g_{\varphi\varphi}<0\), เลือกครึ่งรากบวกแรก \(\varepsilon=-g_{\varphi\varphi}/[2(g_{T\varphi}+\sqrt{\Delta})]\) จึง \(W\) timelike และ \(k(W)=a-\varepsilon>0\). ที่ขอบ bump norm เป็นบวก ข้างในติดลบ จึงมี negative interior minimum; \(\partial_\theta g(W,W)=0\) ที่ equator และ Killing identity \(\nabla_W W=-\tfrac12\nabla g(W,W)=0\) ให้ **free timelike orbit**. หลัง \(2\pi\) กลับพิกัดอวกาศเดิมและ \(T\) ลด; proper time ของ courier เพิ่มเสมอ.

- **Subinner:** \(q=.99985r_-\), \(c=.6q,w_b=.2q,\nu=1\), \(\nu_T=.4859088693,\nu_{\rm ax}=.4860064702\). \(E=81.1682633,L_z=aE\) ให้ geodesic infall ผ่าน Kerr roots ด้วย \(\dot r=-\sqrt{E^2-\Delta/r^2}\), \(\dot T=S/[r^2(E+|\dot r|)]+|\dot r|\); ค่าจำกัดมีจริงที่ราก. ถึง orbit ใน proper time \(0.04926440M\) จาก \(r=4M\). แต่วงในกลับไปเรือนเดิมนอกไม่ได้: \(\nabla r\) เป็น future timelike ตลอด open exact-Kerr slab \(r_-<r<r_+\), จึง \(dr<0\) ตาม future causal curve. เรียกรากว่า Killing horizons โดยไม่สรุป Cauchy horizon ของการก่อตัว.
- **Horizonless:** \(q=3M,r_{\rm ramp}=2.5M,c=.6a,w_b=.2a,\nu=1.6\), \(\nu_T=.4859088693,\nu_{\rm ax}=.6379809866\). \(H\le.4\) จึง \(\partial_T\) timelike ทั่วปริภูมิ; เคสนี้ไม่มี subinner Kerr slab. ที่ orbit \(r=.02787456M\), หนึ่งรอบ \(\Delta T=-.06452227M\). radial connector แต่ละขาเลือก \(dT=10|dr|\) ที่มุมคงที่ ให้ \(k(V)>0, g(V,V)\le-2.2\) ใน normalization \(|dr/d\lambda|=1\). สองขารวม \(\Delta T=79.44250884M\); **1233 รอบ** ให้ \(\Delta T=-.11344568M\). Send/receive อยู่ที่นาฬิกาเดิม \(r=4M\), ดังนั้น \(\Delta\tau=\sqrt{1-2M/r}\,\Delta T=\mathbf{-0.080218208094M}\). เส้นทางประกอบเป็น timelike ตลอดและเปลี่ยนขาที่มุมได้ด้วย smoothing. ค่า proper time นี้ไม่ใช่ผลจากการเลื่อนพิกัด. ใน radial model \(8\pi\rho=2m'/r^2\) ที่ equator; CTC axial ณ \(r_*\) และ \(m(p)=0\) บังคับ \(\sup(-8\pi\rho)>3r_*(1+r_*^2/a^2)/(r_*^3-p^3)\), จากอินทิเกรต \(m'\) ตั้งแต่ \(p\) ถึง \(r_*\). ที่ orbit ของ horizonless control ขอบนี้คือ \(8025.43\,M^{-2}\); ค่าตัวอย่างที่วงคือ \(\Xi=-44773.03\,M^{-2}\).

**เหตุใด geometry นี้ไม่ใช่อุปกรณ์ที่เตรียมได้:** สำหรับ horizonless benchmark, พิกัดอวกาศบนแผ่นเดียวเชื่อมถึงกัน และตาม spatial connector ใด ๆ ที่อยู่ในเซตกระชับสามารถเพิ่ม \(dT\) จน future timelike เพราะ \(\partial_T\) timelike. ทุกจุดจึงไปและกลับจาก orbit ได้; เลือกจำนวนรอบมากพอชดเชยเวลาแล้วรอด้วย \(\partial_T\) เพื่อไปถึงเหตุการณ์เป้าหมายใดก็ได้. ดังนั้นทุก \(p,q\) มี \(p\ll q\) ใน spacetime stationary นิรันดร์นี้ (*totally vicious*) ไม่ใช่เพียง “มี CTC ที่แกน”. ไม่มี nonempty achronal preparation slice ใน spacetime นี้. ไม่ได้ให้ matter law, formation, perturbative stability หรือ semiclassical backreaction.

## 5. ด่านถัดไป: แยกข้อมูลตั้งต้นออกจากการเลือก extension

ให้ \(R\) เป็นอ่านก่อน และ \(I\) เป็นเหตุการณ์เลือกบิตทีหลังบน timelike clock เรือนเดิม. ถ้ามี future causal channel \(I\to R\), จาก \(R\ll I\) ได้ \(R\ll R\). หาก \(\Sigma_0\) ยัง achronal ใน extension, การวน timelike loop ผ่าน \(R\) ซ้ำไปทางอดีตหลีก \(\Sigma_0\) ได้ (ถ้าตัดจะมี loop ผ่านจุดบน \(\Sigma_0\)); ดังนั้น \(R\notin D^+(\Sigma_0)\) ใน extension. นี่แยกสิ่งที่กำหนดด้วย Cauchy data ออกจากสิ่งที่ extension ต้องทำนาย ไม่ใช่ no-go ของทุก extension.

[Li–Yu](https://annals.math.princeton.edu/2015/181-2/p06) ให้ vacuum initial data จริงที่ปลายเดียวและตรง Minkowski/Kerr บนคนละบริเวณของผิวเริ่มต้น ไม่ใช่ static collar ใต้ขอบฟ้าทั้งช่วง. ใช้เป็น comparator ก่อน numerical evolution: ระบุโดเมนที่สถานี/เส้นทางได้จากข้อมูลนั้นและ rule เดียวที่เลือก continuation ถ้าออกนอกโดเมน. วิธีตัดสินคือเทียบ \(P(Y_\mathrm{early}\mid do(B=0),\mathcal P)\) และ \(P(Y_\mathrm{early}\mid do(B=1),\mathcal P)\) จาก *common preparation* พร้อมนับผลอ่านไม่ได้และไม่ postselect. ถ้ามีเพียงสอง extensions ที่เลือกด้วยเงื่อนไขขอบเขตซ่อนตามบิต ไม่ผ่าน gate นี้. ไม่เรียกผลข้างต้นว่าการค้นพบการย้อนเวลาจริงหรือว่าเป็น novelty ที่ผ่าน peer review.

    python -X utf8 -B research-mission/kerr-schild-core-verification/replay.py --output replay.json
    python -B research-mission/kerr-schild-core-verification/ricci_check.py
    uv run --offline --no-project --with sympy==1.13.3 --python 3.11 python -B research-mission/kerr-schild-core-verification/symbolic.py


## 6. งานใกล้เคียงที่พบเพิ่มระหว่างตรวจ

| ต้นฉบับ | อะไรที่ซ้ำหรือไม่เท่ากัน |
|---|---|
| [Rahman (2026), DOI 10.5281/zenodo.21812629](https://doi.org/10.5281/zenodo.21812629), Zenodo v15, Props. 5–6 | มี no-go ของการสะท้อน positive-mass Kerr ผ่าน disk แบบ \(C^1\) มาแล้ว; finite-core construction ของเขาเป็น one-ended **time-orientation-reversing quotient** ของ globally hyperbolic two-ended cover. Prop. 5 ตัด smooth observer loop ใน quotient ที่ระบุ และ Prop. 6 ให้ negative radial null integral ใน spherical collar ตัวอย่าง. ไม่ใช่ fixed principal Kerr ray inequality หรือ same-time-orientation exterior return ที่ทดสอบที่นี่. |
| [Beltracchi–Gondolo (2021), DOI 10.1103/PhysRevD.104.124066](https://doi.org/10.1103/PhysRevD.104.124066) | ดึงข้อจำกัดจาก eigenvalues และ equation of state ของ stationary Kerr–Schild/Newman–Janis configurations; สนับสนุนการแยก reconstructed Einstein tensor จาก material law. ไม่ใช่หลักฐานว่ากฎสสารนั้นสนับสนุน sign-changing profile นี้. |
| [Minguzzi (2016), arXiv:1603.08190](https://arxiv.org/abs/1603.08190), chronology-violating classes | การแยกโครงสร้าง causal boundary ออกจาก Cauchy horizon ใช้กรอบที่มีอยู่แล้ว. เวลา threshold ในตารางของเราเป็น parameter boundary เท่านั้น; ไม่เท่ากับการพิสูจน์ว่าขอบ chronology เกิดจากเงื่อนไขเริ่มต้น. |

SciSpace ใช้ค้นงานใกล้เคียง ไม่ใช้แทนต้นฉบับ; ดึงชื่อ ผู้แต่ง ปี DOI และเวอร์ชันจาก [manifest ของฉบับเต็ม 6 รายการ](../../PAPER/kerr-schild-core/MANIFEST.json). Crossref ตรวจห้างานวารสาร และ DataCite ตรวจ Zenodo v15; OpenAlex ผูกงาน Rahman กับ concept DOI ไม่ใช่ DOI เวอร์ชัน จึงไม่แทน version identifier. ผลนี้เป็น targeted gap audit ไม่ใช่การอ้างว่าไม่มีงานซ้ำทั่ววรรณกรรม.
