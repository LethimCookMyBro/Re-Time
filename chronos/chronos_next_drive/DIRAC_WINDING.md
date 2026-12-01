# Dirac winding stress: full angular tower, source constraints and holonomy

**Question.** After rejecting a few occupied neutral modes as macroscopic throat support, can a specified Dirac vacuum supply both required Einstein components? We use an exact, static product comparator with a compact spatial return, \(\mathbb R_t\times S^1_L\times S^2_R\). \(L\) is the proper circumference (lapse one), \(R\) is the areal radius, and \(A=4\pi R^2\). This is not an open bridge or an imposed time shift. The computation is the compact-ground-state minus decompactified-ground-state stress, at the same \(R,m\), and flux, not the absolute renormalized stress. It isolates an actual nonlocal contribution with the same local counterterms in both states.

## Full angular reduction and pressures

Take one four-dimensional complex Dirac field of unit charge in a monopole connection with integer \(q=\int F/(2\pi)\); use \(|q|\) below, and use \(q=0\) for the neutral comparator. \(\theta\in[0,\pi]\) includes the spin and flat longitudinal Wilson phases; \(\theta=\pi\) is the antiperiodic (NS) spectrum. Reversing the phase leaves all diagonal stresses unchanged. On the sphere the nonzero signed eigenvalues are \(\pm\sqrt{n(n+|q|)}/R\), each with multiplicity \(2n+|q|\), \(n\ge1\). There are \(|q|\) zero eigenvectors, of one angular chirality, without a factor two. Thus one four-dimensional Dirac reduces to independent complex 1+1 Dirac channels with masses \(M_n=\sqrt{m^2+n(n+|q|)/R^2}\) and degeneracies \(d_0=|q|,\ d_n=2(2n+|q|)\). In particular a neutral massless field has a lowest **effective** mass \(1/R\); a charged massless field has zero channels, and a bare fermion mass lifts their gap. See [Castellano, Montella and Zatti, Eq. (2.31)](https://arxiv.org/pdf/2603.15730#page=10), and [Maldacena–Milekhin–Popov, §2](https://arxiv.org/html/1807.04726v3#S2).

For one channel, subtract the longitudinal infinite-line energy at the same geometry. With \(w=e^{-L\varepsilon}\) and \(\varepsilon=\sqrt{p^2+M_n^2}\), Poisson summation gives
\[
E_\theta=-\frac1\pi\int_0^\infty dp\,\log(1-2w\cos\theta+w^2)
=\frac{2M_n}{\pi}\sum_{k\ge1}\frac{\cos(k\theta)}{k}K_1(k M_n L).
\]
The expression at zero mass is its finite limit. This is the 1+1 specialization of [Bellucci–Saharian, Eqs. (45)–(48)](https://doi.org/10.1103/PhysRevD.79.085019). On the product, with \(E=\sum d_n E_\theta\), one obtains the three independent pressure/density components from the same energy by varying the same geometry and keeping \(q,m,\theta\) fixed:
\[
\Delta\rho=\frac{E}{AL},\quad
\Delta p_s=-\frac{E_L}{A},\quad
\Delta p_\Omega=-\frac{R E_R}{2AL}
\]
where \(p_\Omega\) is the pressure in **one** angular direction. For NS, put \(\alpha=L/R,\ x_n=LM_n,\ u=\sqrt{v^2+x_n^2}\),
\(J(x)=\int_0^\infty\log(1+e^{-u})dv\),
\(K(x)=\int_0^\infty u/(e^u+1)\,dv\),
\(T(x)=\int_0^\infty [u(e^u+1)]^{-1}dv\).
In units \(1/(2\pi^2 R^2 L^2)\) the three components are
\[
(-\sum d_n J,\ -\sum d_n K,\ \tfrac12\sum d_n \alpha^2 n(n+|q|) T).
\]
When \(x=0\), \(J=K=\pi^2/12\), and terms multiplying \(T\) are defined by the massless limit. Since \(K-J=x^2T\) by integration by parts, the scaled trace is \(-\sum d_n(mL)^2T\). It vanishes for the **massless difference**, not for the full local trace anomaly. Both \(\Delta\rho\) and \(\Delta p_s\) are strictly negative in NS. At fixed \(R,L,q\), \(-\Delta(\rho+p_s)\) decreases with bare mass: the derivative in \(u\) of the sum of the two integral weights is \(-u e^u/(e^u+1)^2<0\). Pressure alone is not substituted for this sum.

Proofs of normalization include the neutral short-circle limit \(\Delta\rho L^4\to-7\pi^2/180\), \(p_s/\rho\to3\), and the massless flux zero modes \(\Delta(\rho+p_s)=-|q|/(12R^2 L^2)\) without the higher levels. The numerical solver varies \(L\) and \(R\) separately as a pressure regression test.

## Finite capacity, analytically bounded

The numerical angular tail is controlled in NS by \(J(x)+K(x)\le(2\sqrt2+x)e^{-x/\sqrt2}\). Indeed the integrand is bounded by \((1+u)e^{-u}\), it decreases, and \(u\ge(x+v)/\sqrt2\). For general phase an extra factor \(1/(1-e^{-x})\) bounds the absolute weights. Since \(x_n\ge\alpha n\), multiplying by \(d_n\) gives an exponential polynomial, with a geometric ratio bound after the stated last angular level. The separate momentum quadrature is cut at \(u=x+48\); the omitted NS \(J+K\) is at most \((x+48)(x+50)e^{-x-48}/\sqrt{48(2x+48)}\) by the decreasing Jacobian \(u/\sqrt{u^2-x^2}\). Grid integration is cross-checked independently, not called an interval quadrature.

For a massless neutral field define \(\mathcal C=-L\Delta T_{kk}\) on **one turn** with \(k=e_{\hat t}+e_{\hat s}\). The spectrum and Poisson form give the positive regrouping
\[
\mathcal C=\frac{2L}{\pi^2R^4}\sum_{j\ge1}a_j K_2(j\alpha),\qquad
a_j=\sum_{n\mid j}n^3(-1)^{j/n+1}.
\]
If \(j=2^h t\) with odd \(t\), \(a_j=(6\cdot 8^h+1)\sigma_3(t)/7>0\), by summing over powers of two. \(a_j\le\zeta(3)j^3\). With \(\mathcal C_1=2L K_2(\alpha)/(\pi^2R^4)\), \(z=e^{-\alpha}\), \(K_2(j\alpha)\le z^{j-1}K_2(\alpha)\) by its positive integral, so
\[
0\le\mathcal C/\mathcal C_1-1\le \zeta(3)[(1+4z+z^2)/(1-z)^4-1].
\]
Thus \(\mathcal C\sim\sqrt2\,\sqrt{\alpha}\,e^{-\alpha}/(\pi^{3/2}R^3)\). The independent [Bessel oracle](../../research-mission/dirac-winding-verification/bessel_oracle.py) uses both the divisor sum and a separate phased Kaluza–Klein series. At \(\alpha=10\) the first neutral bundle misses only \(2.06014\times10^{-4}\) of its own result. Its dimensionless null load is 0.00860569933, versus 164.4934067 at \(q=100,m=0\), both with normalized units above. At the same flux, \(mR=2\) (so \(mL=20\)) cuts the latter to \(2.531817441\times10^{-5}\).

For a macroscopically large bare mass product, use \(x_n/\sqrt2\ge(mL+\alpha n)/2\) in the elementary tail and sum the polynomial times \(e^{-\alpha n/2}\) analytically, including \(n=0\). This uniform bound avoids numerical underflow. A one-metre sphere with \(L/R=10\), electron mass, and even the flux on the scale of a one-metre extremal Maxwell throat with \(g=.3\) gives \(\log_{10}\mathcal F_\mathrm{wind}\le-5.623\times10^{12}\) for the focusing estimate below. The precise macroscopic flux is just a representative integer rounded from \(q\sim gR/\sqrt{\pi G}\) for Maxwell action \(-F^2/(4g^2)\); the result is an upper bound for that product and is not a rate for an actual electron in a finite AdS throat. A lighter or symmetry-protected massless field is a distinct hypothesis.

A cylinder full turn ends at the same spatial point with elapsed time \(L\); its endpoints are timelike related, so the infinite repeated null winding is **not achronal**, and cannot be used as an ANEC budget for a single open through-ray. Decompactifying at fixed \(R,m,q\) removes this winding sector (\(L^{-2}\) local stress for massless zero modes; exponential for gapped modes). It does not compute the polarization produced by caps or the two open exteriors.

## Einstein and Maxwell must match simultaneously

On the exact flat longitudinal product \(G_{\hat t\hat t}=1/R^2,\ G_{\hat s\hat s}=-1/R^2\). Radial magnetic flux, the decompactified vacuum, and covariant local counterterms preserving block boost symmetry have \(\rho+p_s=0\). They can change either separate component and the angular pressure, but cannot cancel a nonzero \(\Delta T_{kk}\). Therefore none of the NS total stresses of that form supports the exact constant-area product. This is a necessary Einstein check even before imposing the angular equation.

Could a free longitudinal Wilson phase cancel the radial mismatch? At fixed \(R,L,m,q\), write \(c=\cos\theta\). For finite circumference each \(E_\theta\) increases strictly with \(c\). Differentiating \(E_L\) gives \(\partial_c E_L=(2/\pi)\int dp\,\varepsilon w(w^2-1)/(1-2wc+w^2)^2<0\). Thus \(\Delta(\rho+p_s)=(E/L-E_L)/A\) is strictly increasing with \(c\): positive at periodic \(c=1\), negative at NS \(c=-1\), and already negative at \(c=0\). There is exactly one zero at \(\theta\in(0,\pi/2)\). But a constant flat \(A_s\) in this static product has zero classical Maxwell divergence; with no external current and one charged species, its equation requires \(\partial_\theta E=0\), impossible in the whole open interval. Periodic and NS extrema fail the radial-null condition. At a massless periodic zero-mode cusp the derivative is one-sided and the occupation prescription matters, but the periodic radial-null stress is positive anyway for the ground-state limit. Thus dialing the phase to cancel the Einstein residual requires extra current data or different physics, not a freely adjusted vacuum parameter. For \(q=8,L/R=2,mR=.5\), the numerical null zero is \(\theta\simeq1.428845935\) rad and \(\sum d_n J_\theta\simeq4.92451\ne0\); with \(m=0\) it is \(\simeq1.348535720\) rad. These tests are for one species; independent occupations, different charges, a nonflat connection, or another imposed current can change this model and must be included in stress and current together.

For comparison, if trial winding numbers are used in a **local source budget** for a flaring static point, let \(\mathcal F=Rr''\) in proper radial distance at \(r'=0\). The two constraints are \(8\pi G R^2p_s=-1\) and \(8\pi G R^2\rho=1-2\mathcal F\). If the *other* contribution is boost invariant at that point, it would need
\[
8\pi G R^2\rho_{\rm other}=1-\frac{4G}{\pi L^2}\sum d_n K,\qquad
\mathcal F_\mathrm{wind}=\frac{2G}{\pi L^2}\sum d_n(J+K).
\]
Do not assign that value to an unknown absolute vacuum. This is the stress and geometry target under the product-source hypothesis, not an evolved throat. In the pure massless zero-mode, near-extremal Maxwell scale \(R\simeq\sqrt{\pi G}|q|/g\) and \(L=\alpha R\) gives \(\mathcal F_\mathrm{wind}\simeq g^2/(3\alpha^2|q|)\). The small positive effect does not imply an order-one shorter throat. Maxwell tension affects both budgets and conditions at actual mouths.

## Short circles and smooth exits are not interchangeable

In the formal neutral short-circle continuum limit, setting \(-8\pi GR^2p_s=1\) with winding alone gives \(L=(14\pi^3/15)^{1/4}\sqrt{\ell_P R}\). For \(R=1\) m this is \(9.325\times10^{-18}\) m. It is not a realizable free optical period of a regular two-ended neck in the following controlled class. If both sides start with \(r'=0\) and grow to \(\nu R\) under \(r''/r\le C/R^2\), comparison gives \(r(s)/R\le\cosh(\sqrt C\,|s|/R)\). If the static lapse along the exits is at most \(B\) times its throat value, the **throat-normalized optical period** of a path that goes through both exits and returns in a common exterior is at least
\[
\frac{L_{\rm opt,throat}}R\ge \frac{2\operatorname{acosh}\nu}{B\sqrt C}
\]
before adding the outside leg. With \(\nu=2,C=B=1\) this is 2.634, not \(10^{-17}\). Inserting that ratio in the **product estimate only** gives a neutral one-metre radial tension fraction \(1.41\times10^{-70}\). This optical bound excludes a free tiny length in that smooth exit family; it does not prove that a nonproduct scattering spectrum is the product Kaluza–Klein spectrum. A nontrivial periodic, smoothly warped spherical \(r(s),N(s)>0\) also obeys \(\oint (r/N)(\rho+p_s)ds=0\) by integrating \((r'/N)'=-4\pi G (r/N)(\rho+p_s)\). Uniformly negative product null stress cannot just be painted along such a closed loop; compensating positive total stress is necessary somewhere. Nonzero magnetic flux cannot end on a smooth shrinking \(S^2\) with \(dF=0\) and no magnetic source.

## Decision and next physical calculation

- The [MMP geometry](https://arxiv.org/html/1807.04726v3#S5.SS2) uses a real magnetic return, a different longitudinal geometry, the anomaly and matching conditions; its flux zero channels are not ruled out by this fixed flat product. [Freivogel–Fumagalli–Tomašević (2026)](https://arxiv.org/abs/2606.12528v2) test massless charged probes through the actual MMP throat, not this compact toy. Their ordinary forward transmission is not a time reversal or evidence for nonzero bare masses on the full path.
- [Mehulić–Prokopec (2026)](https://doi.org/10.1103/rqr3-6w4j) study a minimally coupled scalar on a supported noncompact product, with counterterm dependence; it is not the winding difference used here. Neither calculation specifies an absolute Hadamard Dirac stress on a two-ended deformed geometry.

A bounded product cavity is now a reproducible source comparator, with two failed ways of promoting it to a physical throat: arbitrary Wilson tuning ignores Maxwell, and a free tiny circumference ignores the exits. The concrete next calculation is to choose an actual MMP-type return with flux, compute charged transfer/scattering on both legs at finite mass (including proper mass barrier and optical time, which are different in a varying lapse), and use the same spectrum for vacuum support and remote signal arrival. Match both Einstein components and conserved current before adding any clock offset. Positive static lapse and a purely spatial identification give a globally defined temporal \(t\); no backward signal is possible in this benchmark.

[Solver](dirac_winding.py) · [numerical scan](../../research-mission/dirac-winding-verification/results.json) · [primary PDFs](../../PAPER/dirac-winding/MANIFEST.json).
