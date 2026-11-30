# Transparent RN–Vaidya junction: independent conformal-anomaly audit

**Scope.** This is a fixed-background calculation for a prescribed, transparent timelike junction traversed by dilaton-decoupled, nonchiral, massless two-dimensional conformal matter. It does not use a reflecting boundary, assume a closed timelike curve, solve the backreacted equations, model an exact 4D scalar partial wave, or establish that the junction is physically constructible. Work on a patch with unique transmitted rays and increasing Bondi labels. Use speed of light and \(\hbar=1\); \(c_{\rm CFT}\) is the central charge, and \(m\) is a geometric mass (physical mass \(m/G\)). Metric signature is \((-+)\); stresses below are covariant coordinate components unless explicitly projected.

## 1. Smooth bulk: local polarization and trace

In \(ds_2^2=-e^{2\rho}dU\,dV\), use \(g_{UV}=-e^{2\rho}/2\) and \(R_2=8e^{-2\rho}\rho_{UV}\). With \(\gamma=c_{\rm CFT}/(12\pi)\),

\[
T_{XX}=t_X(X)+\gamma(\rho_{XX}-\rho_X^2), \qquad X=U,V,\qquad
T_{UV}=-\gamma\rho_{UV}, \qquad T^a{}_a=\frac{c_{\rm CFT}}{24\pi}R_2 .
\]

For \(ds_2^2=-f\,dx^2+2\epsilon\,dx\,dr\), put \(f=1-2m(x)/r+Q^2/r^2\) and \((x,\epsilon)=(v_A,+1)\) on the advanced side, \((u_B,-1)\) on the retarded side. Let \(y\) be the complementary null label. Holding \(y\) fixed yields \(r_x=\epsilon f/2\). In \((x,y)\), \(e^{2\rho}=2|r_y|\), where the null labels are given the future orientations for the stated metric convention. Differentiate \(r_{xy}=\epsilon f_r r_y/2\): \(\rho_x=\epsilon f_r/4\) and \(\rho_{xx}=\epsilon f_{rx}/4+ff_{rr}/8\). Therefore

\[
\boxed{T_{xx}-t_x = \frac{c_{\rm CFT}}{192\pi}
(2f f_{rr}-f_r^2+4\epsilon f_{rx})}, \qquad
f_{rx}=\frac{2m_{,x}}{r^2},\qquad
R_2=-f_{rr}=\frac{4m}{r^3}-\frac{6Q^2}{r^4}.
\]

On the right, \(f_{rx}\) means the explicit mixed partial in the EF coordinates \((x,r)\), whereas \(\rho_x\) means the null-coordinate partial at fixed \(y\). The derivative term has opposite algebraic signs in the two EF charts; it has the same physical sign for \(m_{,v}>0\) and \(m_{,u}<0\). The term decays at fixed Bondi time as \(r\to\infty\) but generally does not vanish at the throat, including for static \(m\). Neither \(t_x\) alone nor \(T_{xx}\dot x^2\) alone is the full local stress or flux: use both chiralities and the anomaly in frame projections. In EF coordinates the geometry's null-dust density is determined by \(m_{,x}\); it is distinct from the general conformal RSET.

## 2. Actual transmitted map and Bondi stress

For throat proper time \(s\), radius \(R(s)\), \(w=\dot R\), and \(\beta_i=\sqrt{w^2+f_i}\), the induced-metric condition on the future branch in the exterior patch gives

\[
\dot v_A=(\beta_A-w)^{-1},\qquad
\dot u_B=(\beta_B+w)^{-1},\qquad
q(u)=v_A(s(u_B)),\qquad q'(u)=\frac{\beta_B+w}{\beta_A-w}.
\]

An extra consistency diagnostic uses the signed normal accelerations in section 3. In an EF chart, \(a^x=\ddot x+\epsilon f_r\dot x^2/2\) and \(n_i^x=\epsilon\dot x\), so
\(L_s=d\log(q'(u(s)))/ds=\mathcal K_A+\mathcal K_B-(f_{A,r}\dot v_A+f_{B,r}\dot u_B)/2\).
It follows that \(\{q,u\}=(\dot L_s-L_s\ddot u_B/\dot u_B-L_s^2/2)/\dot u_B^2\). This compares the Schwarzian from differentiating the clock map to one obtained from normal kinematics; it is not an independent evolution equation.

Here \(v_A\) and \(u_B\) are the asymptotic affinely normalized null-time labels. In a pure 2D conformal theory the two chiral solutions propagate without a radial potential. A collar with no extra scatterer identifies the value of the transmitted incoming characteristic with its outgoing value. For a conformal state parametrized by \(P_A(v)\) on the A incoming sector, the outgoing label on B is \(P_B(u)=P_A(q(u))\), not an independently selected vacuum there. Null-coordinate point splitting of the vacuum two-point function \(W=-(4\pi)^{-1}\log[P(x)-P(x')]\) gives the sign: the finite term in \(P'(x)P'(x')/[P(x)-P(x')]^2-(x-x')^{-2}\) is \(\{P,x\}/6\), and \(\partial_x\partial_{x'}W\) has prefactor \(-1/(4\pi)\). The Schwarzian chain rule then gives the general chiral transport relation, with \(t_A\) also allowed to include excitations in the fixed incoming state:

\[
\boxed{t_B(u)=q'(u)^2\,t_A(q(u))-\frac{c_{\rm CFT}}{24\pi}\{q,u\}},\qquad
\{q,u\}=\frac{q'''}{q'}-\frac{3}{2}\left(\frac{q''}{q'}\right)^2 .
\]

This is a relation between normal-ordered state functions with specified affine asymptotic clocks. The full covariant RSET, including local polarization, transforms as a tensor under mere coordinate changes. The Schwarzian here cannot be suppressed by freely relabeling one side while keeping the physical Bondi normalization and vacuum prescription. At B future null infinity the local polarization goes to zero, so the formula gives the energy flux in the outgoing branch. If that field and branch are asserted to supply all B Bondi luminosity, the required mass law is
\(-m_{B,u}/G=q'^2 m_{A,v}/G-c_{\rm CFT}\{q,u\}/(24\pi)\) under \(m_{A,v}/G=t_A\). This inference is not made if additional matter luminosity or a different decomposition is present.

Subtracting two states on the *same fixed geometry* yields \(\Delta t_B=q'^2\Delta t_A\), since the common Schwarzian cancels. This does not remove polarization or transport anomaly in each un-subtracted RSET, and a subtraction between different classical drive backgrounds does not have this cancellation. For early- and late-affine tails and a convergent integral,

\[
\int_{-\infty}^{\infty} -\frac{c_{\rm CFT}}{24\pi}\{q,u\}\,du
=\frac{c_{\rm CFT}}{48\pi}\int_{-\infty}^{\infty}(\partial_u\log q')^2\,du .
\]

At finite endpoints the right side acquires \(-c_{\rm CFT}[\partial_u\log q']/(24\pi)\), so the instantaneous or truncated contribution need not be positive. Purely affine maps give no Schwarzian, and so do Möbius maps locally where defined. If the prescribed all-inclusive classical mass law \(-m_{B,u}/G=q'^2t_A\) is retained with \(c_{\rm CFT}\ne0\), Schwarzian zero is necessary. For a \(C^3\) diffeomorphism equal to identity on an open static past, Schwarzian zero everywhere on its connected regular domain forces \(q=u\), by uniqueness for \(L'=L^2/2\), \(L=(\log q')'\), and calibration of the clock origin and rate. This condition is only the Bondi constraint, not sufficient for backreaction.

## 3. Local junction: formal thin-limit anomaly and Ward balances

Smooth the seam, then take a limit in which the induced 2D metric is continuous, the one-sided first derivatives are finite, and the state itself carries no additional singular defect term. In Gaussian normal coordinates near the limiting seam, \(ds_2^2=dn^2-N(n,s)^2ds^2\), \(N(0,s)=1\), and \(n\) increases A→B. Take \(\mathcal K_i=n_i\cdot a_i\) with \(n_i\) pointing *outward from throat into exterior i* on each side. Thus \([N_n]=\mathcal K_A+\mathcal K_B\). From \(R_2=-2N_{nn}/N\),

\[
R_{2,\mathrm{sing}}=-2(\mathcal K_A+\mathcal K_B)\delta(n).
\]

Equivalently use shared null labels \(U=V=s\) on the worldline and \(\tau=(U+V)/2,\ z=(V-U)/2\); \(z\) points A→B. In the continuous conformal chart, \(\rho(\tau,0)=0\) and \(\kappa_{\pm}=\rho_z|_{\pm}\), where \(\kappa_+=\mathcal K_B,\ \kappa_-=-\mathcal K_A\) and \([\kappa]=\kappa_+-\kappa_-\). Only \(\rho_{zz}\) has a delta contribution \([\kappa]\delta(z)\). The delta coefficients of \(T_{UU},T_{UV},T_{VV}\) are all \(\gamma[\kappa]/4\), assuming finite chiral state functions in these labels. Thus \(T_{sn,\mathrm{sing}}=T_{nn,\mathrm{sing}}=0\); \(T_{ss,\mathrm{sing}}=\sigma_{2,q}\delta(n)\), with

\[
\sigma_{2,q}=\gamma[\kappa]
=\frac{c_{\rm CFT}}{12\pi}(\mathcal K_A+\mathcal K_B),\qquad
\sigma_{4,q}=\frac{\sigma_{2,q}}{4\pi R^2},\qquad p_{4,q}^{\rm angular}=0 .
\]

The 4D relation is only for the area-divided effective model in section 4. The smooth limits at the seam have \(\rho_{\tau\tau}=0,\ \rho_{\tau z}=\dot\kappa_\pm,\ \rho_{zz}=-R_{2,\pm}/2\), so

\[
T_{sn}^{\pm}=t_V-t_U+\gamma\dot\kappa_\pm,\qquad
T_{nn}^{\pm}=t_U+t_V-\tfrac{\gamma}{2}\kappa_\pm^2 .
\]

These are one-sided *regular parts*, and \(t_U,t_V\) take common values because the same chiral fields are transmitted in each direction. Using \([T]=T^+-T^-\) and the same A→B unit normal in both projections gives

\[
[T_{sn}]=\dot\sigma_{2,q},\qquad
[T_{nn}]=-\tfrac12(\kappa_++\kappa_-)\sigma_{2,q}.
\]

The first is the tangential conservation law; the second is normal force balance with the mean normal derivative in that prescription. These formulas show where local energy can temporarily accumulate even for a perfectly transparent wave equation. The 4D tangential form is \(\frac{d}{ds}(4\pi R^2\sigma_{4,q})=4\pi R^2[T^4_{sn}]\). A classical wall's EOS applied to its *total* phenomenological stress has to be distinguished from a bare material EOS plus this quantum layer; counting both without such a split double-counts. The layer is a result of this 2D smooth-limit model, not a prescription for a quantum state on an arbitrarily nonsmooth 4D metric. Without a specified regulator one cannot infer the pointwise magnitude or finite-thickness profile of the local polarization in the layer. No physical breakup time follows from this Ward identity alone.

## 4. Separate no-go for exact RN–Vaidya plus the lifted Polyakov stress

For the area-divided lift \(T^4_{ab}=T^2_{ab}/(4\pi r^2),\ T^4_{\theta\theta}=T^4_{\varphi\varphi}=0\) in the dilaton-decoupled model, transverse area terms cancel in the radial conservation equation. The smooth-bulk trace is

\[
T^4{}^\mu{}_\mu=\frac{c_{\rm CFT}}{96\pi^2r^2}R_2 .
\]

Exact charged Vaidya with fixed \(Q\), including static RN, has vanishing 4D Ricci scalar and is sourced classically by trace-free stress (Maxwell plus null dust). Its trace of Einstein's equation therefore forbids adding the lifted Polyakov absolute RSET as the sole extra source in that unchanged geometry whenever \(c_{\rm CFT}R_2\ne0\) on an open set. This failure already occurs outside the seam and even for static tails; adjusting a seam EOS or choosing a different chiral state cannot cancel it. The result assumes the stated renormalization model and absence of compensating bulk terms or metric corrections. The matter action for an actual minimally coupled 4D scalar reduced to spherical symmetry has a radial dilaton and different Ward identity, effective potential, and angular components. Its treatment is a separate problem and this calculation makes no general claim about semiclassical RN-like solutions or chronology protection.

## Sources and verification boundaries

- An independent inline scalar check executed with Python standard library, exit 0: a centered fixed-null-ray derivative test at \(r=5.3,\ Q=0.73,\ m=1.12,\ m_{,x}=0.015,\ h=10^{-4}\) gave residuals \(-2.492\times10^{-15},-1.812\times10^{-15}\) for the advanced and retarded polarization expressions, respectively. For the map \(q(u)=u+0.2\tanh u\), summing 12001 equally spaced samples on \([-12,12]\) gave integrated Schwarzian energy \(0.000229100335805\) at \(c_{\rm CFT}=1\), with \(1.599\times10^{-12}\) discrepancy from the asymptotic identity because the range was truncated. For \(\kappa_-=0.27,\kappa_+=-0.42,\dot\kappa_-=0.032,\dot\kappa_+=-0.09\), the synthetic seam's tangential and normal Ward residuals from conformal components were \(+6.505\times10^{-18}\) and \(-2.168\times10^{-18}\). These verify local formulas on prescribed data, not the existence of a dynamical solution.
- A. Fabbri, S. Farese, J. Navarro-Salas, *Generalized Virasoro anomaly and stress tensor for dilaton coupled theories*, Phys. Lett. B 574, 309–318 (2003), [DOI](https://doi.org/10.1016/j.physletb.2003.09.012), [author full text](https://arxiv.org/pdf/hep-th/0309160). Checked Eqs. (5)–(7), (37)–(40): Schwarzian convention, central-charge factor, local (dilaton-free) Polyakov components and trace, plus distinction from dilaton-coupled reduction.
- S. A. Fulling and P. C. W. Davies, *Radiation from a moving mirror in two dimensional space-time: conformal anomaly*, Proc. Roy. Soc. London A 348, 393–414 (1976), [DOI](https://doi.org/10.1098/rspa.1976.0045), [first-author bibliography](https://people.tamu.edu/~fulling/selpubs.html). Bibliography and published abstract checked; publisher full text was not accessible in this audit. It is a historical analog with a *reflecting* mirror, not the derivation of the present transparent seam.
- J. Arrechea, C. Barceló, R. Carballo-Rubio, L. J. Garay, *Schwarzschild geometry counterpart in semiclassical gravity*, Phys. Rev. D 101, 064059 (2020), [DOI](https://doi.org/10.1103/PhysRevD.101.064059), [author preprint](https://arxiv.org/abs/1911.03213). Motivation for distinguishing an area-lifted Polyakov approximation from an exact spherical 4D quantization; not a moving-wall result.
