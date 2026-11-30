# A Class III return from an exact DEC cylindrical junction

**ผล:** ในคำตอบ GR คลาสสิกแบบคงตัวนี้ เส้นทาง future-directed กลับถึงสถานีภายนอกเดิมก่อนออกบน proper clock โดยฝุ่นและเปลือกผ่าน dominant energy condition (DEC). ทั้งสองแหล่งยังยาวอนันต์ตามแกน และปลายภายนอกแบบ Rindler คูณวงกลมไม่ใช่ภายนอกของอุปกรณ์โดดเดี่ยวในสามมิติ. ข้อพิสูจน์แยกด้านล่างแสดงว่า หากคงสมมาตรเดิมแล้วแทนปลายนี้ด้วยทรงกรวยปกติ จะต้องละเมิด null energy condition (NEC).

## 1. Source and first band

Use signature −+++, units \(c=R=1\), and \(\phi\) of period \(2\pi\). Multiply the time readout by \(R/c\) to restore units. The van Stockum dust has \(g_{tt}=-1,\ M=g_{t\phi}=wr^2,\ L=g_{\phi\phi}=r^2(1-w^2r^2),\ H=g_{rr}=g_{zz}=\exp(-w^2r^2)\) for \(r\le1\), where \(w=aR\). Its comoving rest density is positive. For \(1/2<w<1\) the dust itself has \(L>0\) away from its regular axis, and its boundary at \(r=1\) matches without a surface layer to Class III cylindrical vacuum. [Bonnor (1980)](https://doi.org/10.1088/0305-4470/13/6/033) · [Tipler (1974), Eq. 3c](https://doi.org/10.1103/PhysRevD.9.2203)

Let \(d\rho=\sqrt H\,dr\) be proper radial length, \(s=\sqrt{4w^2-1}\), \(\beta=\arctan s\), and \(\gamma=s\ln r\). Outside the dust \(H=e^{-w^2}r^{-2w^2}\) and the \(t,\phi\) block is
\[
 B(r)=r[B_0\cos\gamma+C\sin\gamma/s],\quad
 B_0=\begin{pmatrix}-1&w\\w&1-w^2\end{pmatrix},\qquad
 C=\begin{pmatrix}1&w\\w&1-3w^2\end{pmatrix}.
\]
\(\det B=-r^2\); \(B(1)=B_0\), \(B'(1)=B_0+C\) and \(H,H'\) agree with the dust. The first \(L<0\) band is \(\pi<3\beta+\gamma<2\pi\). Its edges have \(M/r=+1,-1\), respectively. The first zero of \(g_{tt}\) is at \(\gamma=\beta\), in general distinct from \(L=0\). Neither is identified here with a chronology horizon. Tipler already established global causality violation of the uncut cylinder; the calculation changes the radial end and the location of the clock, not the discovery of its CTCs.

## 2. NEC obstruction to an ordinary conical cap

Use the stationary Gaussian radial ansatz \(d\rho^2+h_{ij}(\rho)dy^idy^j\), with \(z\) orthogonal to the \(t,\phi\) block. Write \(K_{ij}=h'_{ij}/2\), \(\mathcal V=\sqrt{-\det h}\) and transport a null \(k\) in the orbit plane in parallel along the radial direction. Let \(q=K_{ij}k^ik^j\). Radial transport of \(k\) gives \(q'=(K'_{ij}-2K_{im}K^m{}_j)k^ik^j\). Since the constant-\(\rho\) surfaces have zero intrinsic curvature by homogeneity, the orbit components of Ricci give \(R_{kk}=-q'-(\ln\mathcal V)'q\). Hence
\[
 (\mathcal V q)'=-8\pi G\mathcal V T_{kk},\qquad
 [\mathcal V q]=-8\pi G\mathcal V S_{kk}.
\]
The second identity is also the null contraction of Israel's junction; the induced metric and transported \(k\) are continuous. Start with \(k=(1-w,-1,0)\) at \(r=1\), the future null direction normalized by the dust clock. The derivative of the dust metric there gives \(\mathcal V q=1-2w<0\). The flux is constant in the vacuum; radial bulk and shell NEC can only decrease it.

On an outward-growing locally flat conical end written as \(h=-(dT-J_0d\Phi)^2+\alpha^2(\rho+\rho_0)^2d\Phi^2+D^2dZ^2\), every nonzero null \(k\) in the matched plane has \(K_{kk}=\alpha^2(\rho+\rho_0)(k^\Phi)^2>0\). A regular asymptotically conical end has the same sign if \(h_{TT}=-1+o(1),h_{T\Phi}=o(\rho),h_{\Phi\Phi}=\alpha^2\rho^2+o(\rho^2)\) with derivatives \(o(1/\rho),o(1),2\alpha^2\rho+o(\rho)\); normalizing \(k^T=1\) gives \(K_{kk}=\rho^{-1}+o(\rho^{-1})\) for either direction. This contradicts the negative flux independent of whether the cut was made before or after an axial CTC band. A single conical shell satisfies \(8\pi G\mathcal V S_{kk}<1-2w\) in the inherited normalization.

The proof does not require a common timelike Killing field through the band. The two axial zeroes are on opposite null families, so the flux on a single parallel null direction cannot be evaluated by identifying it with \(\partial_\phi\) at both zeroes. This is not a theorem against nonconical ends or \(z\)-dependent finite sources. Compare the timelike-Killing assumption in [Raeymaekers, §§2.1–2.3](https://arxiv.org/abs/1106.5098).

## 3. A locally flat nonconical end with strict DEC

Cut just after the first band, \(3\beta+\gamma_s=2\pi+\delta\), \(0<\delta<\pi\), and glue to
\[
 ds^2=dx^2-(1+Ax)^2dT^2+L_s d\Phi^2+H_s dz^2,\qquad x\ge0,\ A>0 .
\]
The induced match at \(x=0\) is \(T=\epsilon r_s t/\sqrt{L_s}\) and \(\Phi=\phi+(M_s/L_s)t\); \(\epsilon\) is determined by the continued future orientation. The axial period is unchanged and there is no time-shift identification. In the retained end \(T\) increases on all its intrinsic future causal paths. Its lapse grows and circle size stays fixed: flat curvature is not ordinary conical asymptotics. A flat Rindler cylindrical exterior has precedent in shell matching for a different interior. [Žofka (2004), Eq. 1.2](https://doi.org/10.1088/0264-9381/21/2/010)

Put \(h_A=A\mathcal V_s,\ X=s\cot\delta,\ Y=s\csc\delta\). In the orthonormal shell frame \(u\perp\partial_\Phi\), the entries \(\mathcal V_s(K^-_{uu},K^-_{\phi\phi},|K^-_{u\phi}|,K^-_{zz})\) are \(((X-1)/2,(1+X)/2,Y/2,-w^2)\); on the end side \(\mathcal V_sK^+=\mathrm{diag}(-h_A,0,0)\). Israel's equation \(8\pi G S_{ij}=[K]h_{ij}-[K_{ij}]\) gives the following dimensionless rest-frame stresses in \(8\pi G\mathcal V_s\) units on the type-I branch \(X+h_A>|Y|\):
\[
 (\sigma,p_\phi,p_z)=\left(\frac{\sqrt{\Delta}+1-2w^2-h_A}{2},
 \frac{\sqrt{\Delta}-1+2w^2+h_A}{2},\,h_A-1\right),\qquad
 \Delta=(X+h_A)^2-Y^2 .
\]
The two strict DEC inequalities give the open window
\[
 \frac{2w^2(2+w^2)}{X+1+2w^2}<h_A<1-2w^2 ,
\]
when \(1/2<w<1/\sqrt2\), the denominator is positive and the interval is nonempty. The lower bound comes from \(\sigma>|p_z|\) and implies the type-I discriminant condition. For \(w\ge1/\sqrt2\) the upper bound rules out strict DEC for this positive-\(A\) cap. The Rindler \(K_{kk}\) is negative, not of the sign required by the conical proof.

At \(w=.65,\delta=.02\) this interval is \((.0471960034,.155)\). Choose \(h_A=.07\), giving \(r_s/R=161.538580014\); the first band is \(3.591729037<r/R<157.695637303\). The scaled rest-frame stresses are \((1.174838443,1.089838443,-.93)\) and DEC margin is \(0.085\). The induced-frame residual is \(2.22\times10^{-16}\) and the vacuum normal-force balance \(\bar K_{ij}S^{ij}=0\) has residual \(3.36\times10^{-14}\) in the same scaling. The shell conserves stress intrinsically because its components are constant along the Killing orbits and there is vacuum on both sides. The matched tensor is not a material EOS, formation result, or stability proof.

## 4. Earlier reception on the same exterior clock

Parallel transport the dust \(U_0=\partial_t\) radially outward to define unit future \(U(r)\) in the orbit plane. With \(J=B_0^{-1}C\), \(J^2=-s^2I\),
\[
 U(r)=r^{-1/2}[\cos(\gamma/2)I-\sin(\gamma/2)J/s]U_0.
\]
The transported vector remains timelike where either \(g_{tt}\) or \(L\) crosses zero. At the cap its \(t\) component is negative: \(\epsilon=-1\). A station at \(x=R\), fixed \(\Phi,z\), measures \(d\tau=(1+Ax)dT\).

Take the two radial vacuum legs along \(\eta U\pm\partial_\rho\), \(\eta=1.01\). Both are future timelike with norm \(1-\eta^2\). Outside, take the same slowness relative to the stationary frame at fixed \(\Phi,z\); these two legs give \(T_e=2\eta\ln(1+Ax)/A>0\). The vacuum legs together give \((D_t,D_\phi)=2\eta\int_{r_*}^{r_s}\sqrt H\,(U^t,U^\phi)\,dr\). At \(r_*=4R\) take an annular segment \(v=d\partial_t-\partial_\phi\), \(d=.01491756395\); check the norm and future orientation independently. Its \(t\) increases, but \(\epsilon=-1\) maps this change to a decrease in exterior \(T\).

For \(B_s=M_s/L_s\), choose an annular segment length \(\Lambda\ge0\) in \(-\phi\) to ensure return to the original exterior angle:
\[
 D_\phi+B_sD_t-(1-B_s d)\Lambda=0\pmod{2\pi},\qquad
 \Delta\tau=(1+Ax)[T_e+\epsilon r_s(D_t+d\Lambda)/\sqrt{L_s}].
\]
There is no \(z\) displacement. Subdivision refinement of the quadrature and a separate Simpson implementation using trigonometric \(U^t,U^\phi\) give:

| Check | Value |
|---|---:|
| Annular \(g(v,v)\), \(g(v,U)\) | \(-0.35247,\,-1.94800\) |
| Annular length \(\Lambda\) in \(-\phi\) | \(2.621215709\) rad |
| Exterior \(\Delta\Phi\bmod 2\pi\) residual | \(1.42\times10^{-14}\) rad |
| Exterior proper interval \(\tau_{\rm receipt}-\tau_{\rm emission}\) | **\(-293.017800163\,R/c\)** |

The annular arc is less than one full turn in its local angle \(\phi\). The radial legs already give a negative exterior time increment but miss the required angular endpoint; the arc closes it. The path is piecewise timelike; its corners can be rounded on a compact region with strict causal margins. It is neither a free null ray nor the earliest front. The clock is intrinsic to the Rindler end, but the station is not causal when paths may leave the end, cross the shell and return. No arbitrary time offset or handoff between clocks was used.

## 5. Research decision

This passes the **geometric** earlier-return gate in GR with distributional DEC, not the physical or independent-bit gate. The background is eternal, translationally invariant, and has no ordinary isolated exterior. A periodic axial quotient preserves the local solution and the fixed-\(z\) path, but changes topology rather than producing a finite apparatus in ordinary three-dimensional space. Controls, stress and their backreaction were not included; two preassigned globally consistent histories do not establish two independently selectable inputs from the same preparation.

Three independent lenses examined source literature, junction obstructions and causal paths; the exterior proper-clock result had a separate technical cross-check. The source and mechanics reviews favor trying a finite, \(z\)-dependent match, while the causal review emphasizes a separate two-input/global-consistency test. The stationary conical cap is conclusively negative only under the stated symmetry and asymptotic assumptions. The accelerated cap is positive for a time path, but still does not supply an isolated, preparable source. Decisive next step: test whether bounded axial matter with a conserved stress and an ordinary exterior can reproduce a compact causal ribbon of this type. Solve actual constraints and junctions rather than tapering this metric by hand. If a matched finite candidate survives, re-evaluate earlier receipt with receiver latency, metric errors and the source's dynamical history. Marvan's axial matching and Mena–Natário–Tod's collapse address different configurations, not a finite preparation for this one. [Marvan (2023)](https://doi.org/10.1016/j.geomphys.2023.104878) · [Mena–Natário–Tod (2008)](https://doi.org/10.1088/0264-9381/25/4/045016)

[Code](van_stockum_return.py) · [Data](van_stockum_return_results.json) · [Primary-source matrix](../../research-mission/van-stockum-verification/PRIMARY_SOURCES.md) · [PDF archive](../../PAPER/van-stockum/MANIFEST.json) · [Verification](../../research-mission/van-stockum-verification/VERIFICATION.txt)
