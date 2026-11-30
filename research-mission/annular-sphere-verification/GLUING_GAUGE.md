# Nonlinear charge extraction on a vacuum collar sphere

## Geometry and corner gauge

Use one embedded sphere $S\subset\Sigma$, a declared parametrization $\iota:S^2\to S$, and the round unit reference metric $q^\circ$. Let $\gamma$ be the slice metric, $K_{ij}=-g(\nabla_i n,e_j)$ its second form, $n$ the future unit normal, $s$ the outward unit normal within the slice, and $q=\iota^*\gamma$. In the convention of [Aretakis–Czimek–Rodnianski (ACR), §7.2, Eqs. (7.7)–(7.12)](https://arxiv.org/pdf/2107.02456v1#page=45), $e_4=n+s,\ e_3=n-s$ and $g(e_3,e_4)=-2$. On tangent vectors $X_A$,

$$
h_{AB}=\gamma(\nabla^\gamma_{X_A}s,X_B),\quad
\chi^\pm_{AB}=-K(X_A,X_B)\pm h_{AB},\quad
\theta_\pm=\operatorname{tr}_q\chi^\pm,\quad
\zeta_A=\tfrac12g(\nabla_{X_A}e_4,e_3)=+K(X_A,s).
$$

The last **plus** sign follows by differentiating $g(n,s)=0$. For a level set $F=\mathrm{const}$, the first slice jet suffices for $h$: use $h_{AB}=(\nabla^\gamma dF)(X_A,X_B)/|dF|_\gamma$; the normalizing derivative drops out on the tangent plane.

The null lapse $\Omega$ gives $\eta=\zeta+d\log\Omega$ in [Czimek–Rodnianski (CR), Eqs. (1.2)–(1.6)](https://arxiv.org/pdf/2210.09663v1#page=5). For the $M=0$ reference **corner** choose $\Omega=1$ on $S$, hence $\eta=\zeta$. This is optical gauge, not the Cauchy lapse or an assignment throughout the exterior. ACR (7.8) chooses the constant $\Omega=\sqrt{1-2M/a}$ on an areal sphere of radius $a$ in the exact Schwarzschild standard gauge and prescribes its reference pure-null lapse jets; the $M=0$ specialization takes these jets to zero at the corner. To extend, ACR generates an ingoing hypersurface with the affinely propagated vector initially $e_3/\Omega$, sets its foliation by a reference-lapse generator ODE, and constructs the local optical coordinates. This is not evidence of a regular long strip on the annular geometry.

## Exact charge formulas and controls

Set $\Phi=(\det q/\det q^\circ)^{1/4}$ so $dA_q=\Phi^2dA_\circ$. Represent $B$ by its **angular covariant components**. The formulas in [CR Def. 1.5, Eqs. (1.10)–(1.11) and App. A.1](https://arxiv.org/pdf/2210.09663v1#page=9) are

$$
B_A=\frac{\Phi^3}{2\Omega^2}\big[\partial_A(\Omega\theta_+)+\Omega\theta_+(\eta_A-2\partial_A\log\Omega)\big],\quad
C=K_G(q)+\tfrac14\theta_+\theta_-,\quad
\mathfrak m=\Phi^3 C-\Phi\,\operatorname{div}_q(q^{-1}B).
$$

For $E,P$, evaluate the exact closed-surface weak form against the reference scalar harmonics:

$$
\mathfrak m[Y]=\int_{S^2}\left[\Phi^3 C\,Y+(q^{AB}B_B)(\Phi\,\partial_A Y-Y\,\partial_A\Phi)\right]dA_\circ .
$$

This follows by testing the divergence with $Y/\Phi$ against $dA_q$ and integrating by parts; it avoids differentiating $B$. The $-Y\,d\Phi$ term must remain even for the monopole. Use $Y_{00}=1/\sqrt{4\pi}$ for $E$, and real $\ell=1$ harmonics for $P$, e.g. Cartesian labels $Y_i=\sqrt{3/(4\pi)}\,\widehat x_i$ with the label/sign map declared. Then $G_i=\int B_A[-(dY_i)^{\sharp_\circ}/\sqrt2]^A dA_\circ$ and $L_i=\int B_A[(*_\circ dY_i)^{\sharp_\circ}/\sqrt2]^A dA_\circ$. These are **round** pairings of covariant angular components; raising $B$ using $q$ is needed **only** in the physical divergence. In $(\mu,\varphi)=(\cos\vartheta,\varphi)$, $q^\circ=\operatorname{diag}((1-\mu^2)^{-1},1-\mu^2)$ and $dA_\circ=d\mu\,d\varphi$ as a positive density. With outward orientation $-d\mu\wedge d\varphi$ and $a\wedge *_\circ b=\langle a,b\rangle_\circ\,\mathrm{vol}_\circ$, the magnetic harmonic vector has components $H_i^\mu=Y_{i,\varphi}/\sqrt2,\ H_i^\varphi=-Y_{i,\mu}/\sqrt2$. Keep the same orientation at both ends. Rescaling a physical radius $a$ to 1 gives $q\mapsto q/a^2,\ \chi^\pm\mapsto\chi^\pm/a,\ \theta_\pm\mapsto a\theta_\pm,\ \zeta\mapsto\zeta$ in angular coordinates; hence $(E,P)\mapsto(E,P)/a$ and $(L,G)\mapsto(L,G)/a^2$.

On an exact one-arm vacuum pp piece, the Gauss equation removes second angular derivatives of $q$ from $C$:

$$
C = \frac{R(X_1,X_2,X_1,X_2)}{\det q}+\tfrac12\widehat\chi^+:_q\widehat\chi^- .
$$

In the convention $R_{uiuj}=-W_{ij}/2$ for $ds^2=-du\,dv+dx^2+dy^2+Wdu^2$, the tangent sectional term is $-W_{ij}A_iA_j/(2\det q)$, with $A_i=du(X_1)dx^i(X_2)-du(X_2)dx^i(X_1)$; swap arms as needed. In vacuum it equals $-\rho$ in CR notation. A constant offset in $W/f$ does not change the Hessian, though it can alter the physical section if used to choose a different embedding. An independently differentiated $q$ can check Gauss–Bonnet $\int K_GdA_q=4\pi$. The weak form still needs **angular** derivatives of $\theta_+$ and $\Phi$. Neighboring exact evaluations or a converged angular interpolant are preferable to treating quadrature samples as derivative data; $d\log\Phi=\tfrac14\operatorname{tr}(q^{-1}dq-(q^\circ)^{-1}dq^\circ)$.

**Controls and units.** Round Minkowski gives $K_G=a^{-2},\ \theta_\pm=\pm2/a,\ \zeta=0$, hence all charges vanish. Centered Schwarzschild on its time-symmetric areal sphere $a>2M$ gives $\theta_\pm=\pm2\sqrt{1-2M/a}/a,\ \Phi=a,\ B=0,\ \mathfrak m=2M$. The exact Schwarzschild standard constant $\Omega=\sqrt{1-2M/a}$ and the alternative constant corner $\Omega=1$ give the same charges on this round sphere ($B=0$ either way), not the same full null data or $X$ norm. With the literal orthonormal projections in CR Def. 1.5, $E_{\rm raw}=2\sqrt{4\pi}M$, $P=L=G=0$; App. A Eq. (A.6) fixes the monopole normalization. By contrast [ACR Def. 2.3 and Eq. (2.26)](https://arxiv.org/pdf/2107.02456v1#page=18) have physical-mass prefactors and $E_{\rm ACR}=M$ in that control. CR notes differing nonlinear definitions and numerical factors in their linearizations. Compare both endpoints in the same convention; do not silently mix raw coefficients with normalized ADM comparisons. Exact $x,y,z$ reflections of the geometry and parametrization force $P=G=0$ as polar vectors and $L=0$ as an axial vector.

**Executed arithmetic (Python/NumPy, Exit 0).** Order-48 Gauss–Legendre on $q=[8(1+.2\mu)]^2 q^\circ$, $B=d\mu$, gave strong/weak divergence contributions agreeing within $2\times10^{-14}$ for $Y_{00}$ ($-.0605415744496$) and $Y_{10}$ ($.524305414584$). Round Schwarzschild $a=8,M=.2$ gave $E_{\rm raw}=1.41796308072$ and $E_{\rm raw}/(2\sqrt{4\pi})=.2$. Parametrizing the **same** Schwarzschild sphere by $\overline\mu=\mu+.2(1-\mu^2)$ at fixed reference $q^\circ$ gives $\Phi=a\sqrt{1-.4\mu}$, $B=0$, and raw $E=1.44649850585$, $P_{10}=-.489187826447$. Changing the identification while holding the reference fixed is not a coordinate relabeling of both tensors.

## What is not fixed by one sphere

- The exact continuum $\gamma,K,D\gamma$ on $S$, its embedding, and the declared corner gauge suffice for $q,\chi^\pm,\zeta$ and the ten projections with angular derivatives or the exact pp curvature shortcut. Sampled first jets alone do not certify angular convergence. A positive null boost keeps both expansion signs and their product on the **same** sphere. A sign change rules out uniform pointwise untrappedness there, not all embeddings or a globally trapped sphere. Area, Hawking mass and Gauss–Bonnet are independent geometric diagnostics, not substitutes for the ten coefficients.
- **Full $X(S)$ was not evaluated.** [CR Def. 2.4](https://arxiv.org/pdf/2210.09663v1#page=21) uses reference-round Sobolev derivatives through order 6 for several fields, both shears/expansions, torsion, pure null lapse jets, and $\alpha,\underline\alpha$. The curvature parts need a spacetime jet (the exact pp metric supplies it locally) or further spacelike jets and vacuum equations, not a generic first-jet table on one sphere. The gauge jets need a compatible optical extension. [Eq. (4.8)](https://arxiv.org/pdf/2210.09663v1#page=34) is a one-sided estimate from a **full smooth vacuum annulus** $C^{k_0}\times C^{k_0-1}$ norm, not a consequence of Hawking mass, a pointwise norm or charge gaps.
- [CR Theorem 2.11, Eq. (2.21)](https://arxiv.org/pdf/2210.09663v1#page=26) uses reference radii 1 and 2, endpoint $X$-smallness below an existential threshold, positive $\Delta E$ of order $\delta$, $|\Delta L|=O(\delta^2)$, and dominance over $|\Delta P|+|\Delta G+P(x_1)|$. The last term really includes the inner $P$; do not splice in a different convention. Reflection symmetry removes vector gaps to centered Schwarzschild but leaves smallness and actual nonlinear joining to verify. Such initial gluing would not itself supply a chronology-violating extension or earlier-bit reception.
