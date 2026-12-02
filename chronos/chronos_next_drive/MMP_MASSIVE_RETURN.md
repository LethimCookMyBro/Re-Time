# Massive magnetic return: test the support and the signal on one geometry

## Question and verdict

Can the same massive fermion furnish appreciable negative winding stress and
send a controlled signal through an MMP-type throat and around its magnetic
return path? A prescribed free lowest Landau level (LLL) distinguishes those
questions. There is a very transmissive **open** reduced channel at the chosen
carrier, but its **closed** antiperiodic winding stress is strongly suppressed.
The carrier in this numerical example fails even the throat subgap check if the
geometry is identified with the weakly coupled massless MMP equilibrium.
A compact pulse returns after emission on the same station clock. No past
signal, coupled massive wormhole, or absolute four-dimensional RSET follows.

## Geometry and two boundary problems

Use units c = hbar = r_e = 1 in the code, with external Killing time normalized
to unit lapse on the flat segment. Write ds for spatial proper length and
dx=ds/N for optical length. The MMP-type itinerary consists of the inner
AdS2 core, extremal RN collars, and a clipped point-dipole return. On each half of
the core, N = sqrt(1+rho^2) r_e/ell, s = r_e asinh(rho), and
x = ell atan(rho). With u=(r-r_e)/r_e an extremal RN collar has N=u/(1+u)
and proper and optical primitives r_e[u+log(u)] and
r_e[u+2log(u)-1/u], respectively. Solve u_c/(1+u_c)=N(rho_c) at the join.
A prescribed positive lapse taper goes to N=1 at the release; its proper width
is subtracted from the clipped dipole arc at each end. Clip the line by
proper-radius spheres in flat dipole coordinates (MMP Appendix D), rather
than inserting an arbitrary independent return period. A single representative
line nu=1.2 is sampled, not the full degeneracy or finite transverse wave packet.

This is leading overlap kinematics, not a solution of the junction conditions:
the area and derivative match, two-mouth exterior curvature, nearly extremal
mass correction, self-consistent confinement and orbital forces are not
solved. The omitted subleading core correction is needed before using optical
logs as matching observables. Whole and clipped dipole lengths have independent
controls (unclipped quadrature and the exact axial line).

The reduced Dirac Hamiltonian is \(H=-i\sigma_3\partial_x+mN(x)\sigma_1\).
It follows after reduction in a normalized magnetic zero mode and Weyl
rescaling, with no electric potential. This neglects gauge fluctuations, other
angular modes, and channel mixing at the return. Use two different boundary
problems on the same segment data:

- **Open transport:** place unit-lapse test leads around the core and RN arc,
  and use unit-current spinors, not amplitude of the unrescaled field.
  At real omega the transfer generator is \(i\omega\sigma_3+mN\sigma_2\).
  T+R=1; for m=0, t=exp(i omega L_arc), as in the free massless control of
  Freivogel, Fumagalli and Tomašević (FFT), §4.3. The output includes the Wigner
  time, which is not the causal-front time.
- **Closed winding and compact signal:** the NS (antiperiodic) boundary defines
  the ground-state comparator. A separate time-domain experiment uses matching
  compact initial data with even and odd seam phases; averaging/differencing
  the two *computations* isolates even/odd winding amplitudes by linearity on
  the cover. The detector at B uses the earliest direct (even) image; the
  station A uses its first odd return with the right-moving component read
  after a whole circuit. These phase tags are diagnostics, not two physical
  histories read simultaneously. Local half mass-rotations and opposite exact
  chiral grid shifts are unitary at dt=dx. Consequently the compact support
  check tests discrete causal propagation directly, and the continuum support
  follows from the principal symbol; the peak is a separate measurement.
  The compact bump has a carrier, not a hard frequency cutoff.

Reported times are Killing-clock intervals in r_e/c. Proper time at
the flat station A is the same interval (N=1). Since dt is timelike on
this whole prescribed static positive-lapse loop, every future causal
path has positive elapsed t. No port time offset was inserted.

## Euclidean determinant, local longitudinal stress, and two different bounds

At imaginary frequency xi, a constant rotation gives the transfer equation
\(U'=(M\sigma_3+\xi\sigma_1)U\), where \(M=mN\), prime is d/dx, and det U=1.
Write \(L=\oint dx,\ S=\oint ds,\ Q=mS\) and
\(\gamma=\operatorname{arcosh}(\mathrm{tr}\,U(L)/2)\).
For xi>0, positivity gives a Perron multiplier exp(gamma). The ratio a=v/u
of its positive Floquet components is periodic, with
\(\gamma-Q=\xi\int a\,dx\) and \(\gamma+Q=\xi\int a^{-1}\,dx\).
Cauchy–Schwarz gives
\[
\gamma\ge\sqrt{Q^2+(\xi L)^2}.
\]
Equality at xi>0 requires a constant ratio, hence constant M by
\(a'=\xi(1-a^2)-2Ma\). At xi=0, gamma=Q. This is a special case of the
[known Floquet comparison theorem](https://arxiv.org/abs/0704.3820), not a
new inequality in general matrix theory.

The two partner operators in H^2 share the same Floquet discriminant.
At boundary phase theta the determinant factor is
\(2(\cosh\gamma-\cos\theta)\), whose log averaged over Bloch phase is gamma.
Subtract the **infinite periodic cover of the same profile**, not a flat
or a reflecting reference with a different local geometry. Using the complex
Dirac sea factor -1/2, both partners, and
\(|a|=\pi^{-1}\int_0^\infty\log(1+a^2/\xi^2)d\xi\), the winding energy is
\[
E_{\rm w}(\theta)=-\frac1\pi\int_0^\infty
\log[1-2e^{-\gamma}\cos\theta+e^{-2\gamma}]\,d\xi.
\]
At theta=pi this is negative and equals
\(-(2/\pi)\int_0^\infty\log(1+e^{-\gamma})\,d\xi\).
It reproduces \(-\pi/(6L)\) for m=0 and its magnitude cannot exceed the
uniform-effective-mass comparator at the same L and Q. The integrated
holonomy derivative vanishes at pi in this free static sector. This is not a
four-dimensional Maxwell source or an absolute renormalization prescription.

For longitudinal relative stress, vary \(ds=h(y)dy\) and \(N(y)\) at a
fixed periodic coordinate:
\(\delta E_{\rm w}=\int(h\,\rho_{\rm w}\delta N-Np_{\rm w}\delta h)dy\).
The code varies log N at fixed proper cell width, and log width at fixed
lapse, independently. The transfer generator in y is
\(h(m\sigma_3+\xi\sigma_1/N)\); its positive right and left Floquet vectors
lie in the cone \(u_1\ge u_2>0\), by preservation by each symmetric
positive transfer factor (also in reverse order for the left vectors).
Hence the sigma1 insertion is positive and the sigma3 insertion nonnegative.
At NS, \(dE_{\rm w}/d\gamma>0\) in the integrand; increasing N lowers gamma,
increasing h raises gamma. Thus both winding-only rho and p are negative,
including the strictly off-diagonal massless case. The massless fixture
gives \(\rho=p=-\pi/(6L^2N^2)\), and uniform lapse multiplication scales
E by the same factor. Pressure cannot be inferred by differentiating the
uniform-mass comparator at fixed Q. No transverse pressure or cover
polarization was calculated.

### Sharp scaling on a fixed exterior

Choose a central subarc \(|\rho|\le1\) of length \(L_c=\pi\ell/2\) in
the continuum and \(Q_c=2mr_e\operatorname{asinh}1\). Restoring charge or
coupling does not enter this one-channel bound. The transfer norm gives
\(\gamma\le \xi L+Q\). The spectral radius of a positive transfer is at
least its 11 entry. Outside the core each diagonal 11 transfer is at least
exp(Q_out); inside, entrywise comparison with \(\xi\sigma_1-M I\) gives
a factor at least exp(-Q_c)cosh(xi L_c). This works for any fixed partition
and also for the continuum by positive time-ordered evolution. It yields
\[
\frac{e^{-Q}}{\pi L}\le |E_{\rm w}(\pi)|\le \frac{e^{-Q+2Q_c}}{L_c}.
\]
Use log(1+z) between z/2 and z for 0<=z<=1, and
the integral of sech(xi L_c) = pi/(2 L_c). In the matching regime
\(1\ll\rho_c\ll\ell/r_e\), the RN logarithms cancel the logarithms of the
chosen cut and \(S=2r_e\log(\ell/r_e)+O(r_e+d)\) on a fixed line with fixed
exterior. Likewise L is asymptotic to pi ell. The resulting two-sided order
is \(\Theta\!\left(\ell^{-1}(\ell/r_e)^{-2mr_e}\right)\).
The exponent already has precedents in the [AdS2 massive Dirac
dimension](https://arxiv.org/abs/2208.08252) and an analogous exponent
comparison in the [Maldacena–Qi coupled model, §4](https://arxiv.org/html/1804.00491).
Here the bound applies to the explicitly clipped magnetic return with both
proper-length collars. No priority for the exponent or a universal critical
mass is claimed.

Compared **only** to the positive classical \(r_e^3/(G\ell^2)\) term
with r_e, q, d fixed, winding loses asymptotically when \(mr_e>1/2\);
below 1/2 the ratio grows in this two-term formal comparison, not necessarily
in the full binding energy. At 1/2 the coefficient decides. An energy bound
cannot be differentiated to infer a force or a stable extremum. The real
MMP massless solution already includes an anomaly term, and varying ell
at fixed exterior eventually exits the semiclassical and orbital hierarchies
(MMP Eqs. 5.43 and 6.50–6.51). Increasing d to stay on an orbital hierarchy
also increases the exterior proper-mass penalty. The scan is deliberately
not presented as following a physical massive equilibrium branch.

## Why the numerically good transmission is not a physical qualification

Use the massless equilibrium family as a consistency benchmark, not as a
massive stress source. For a unit probe charge the true magnetic charge q
is an integer, with \(r_e^2=\pi q^2G/g^2\) in the MMP convention. The
finite-separation energy (MMP Eq. 5.47) imposes
\(\ell/r_e\ge16\pi q/g^2\) at a stationary point: in the stationarity
equation the attractive derivative of the winding term is at most
\(q/(6\ell^2)\) because exterior line lengths are nonnegative, and the
anomaly contributes \(-q/(24\ell^2)\) to that comparison. For higher
angular channels the positive threshold around the center is
\(\omega\ell=\sqrt{q+1+(mr_e)^2}\) to leading order.
A sufficient separation from this threshold is
\(\omega_{\rm hi}\ell\le\epsilon\sqrt{q+1}\) with epsilon small.
The open flat leads also require omega>m. Thus even the strict kinematic
subgap window is empty if
\((mr_e)^2[(\ell/r_e)^2-1]\ge q+1\).
Failure does not prove zero transmission in four dimensions; it means
the reduced single-mode result cannot certify that physical channel.

For the fixture, \(\ell/r_e=256\), \(\omega r_e=.35\) and \(g\le1\) imply
q<=5 from the massless stationary comparator, versus q>=8028 for the
carrier alone to be below the first local higher-mode threshold, or
q>=802815 for a 10% frequency margin. These integer bounds are unchanged
by the sampled small mass correction. Thus it is unnecessary to fit the
exterior leakage to disqualify this carrier for that specific weakly
coupled comparator. A real channel additionally needs a bounded band and
leakage budget across the full magnetic tube, and a local covariantly
conserved semiclassical stress calculation (the relative winding does not
supply this). An exactly decoupled angular sector in the spherical throat
does not imply decoupling in the dipole and collars.

## Recorded numerical results

The representative line has proper/optical circumferences
305.335883/1112.161968, an open optical arc of
853.899990, and clipped/unclipped flat-dipole lengths
266.261978/290.262056, in units of r_e.

| m r_e | Relative winding magnitude vs massless | Open T at omega r_e=0.35 | B peak | A return peak |
| ---: | ---: | ---: | ---: | ---: |
| 0.00 | 1 | 1.00000000 | 921.4918 | 1112.1620 |
| 0.01 | 0.107026 | 0.99999548 | 921.4918 | 1112.1620 |
| 0.04 | 1.31842e-05 | 0.99992275 | 921.4918 | 1115.0582 |
| 0.08 | 7.0272e-11 | 0.99963056 | 924.8708 | 1118.1958 |

For m r_e=0.08, doubling the grid from 4608 to 9216 points gave B/A
peak times 924.870803/1118.075156; the sampled compact packet front
bounds were 909.544787/1100.214916, respectively. Both
prefront amplitudes were exactly zero, and relative norm error was
6.27e-13. The initial packet occupies an interval near A, with
center time t=0; these bounds are not delta-source flight times.
The center cell relative (rho,p) values at m r_e=0.08 were
(-2.75e-12, -3.209e-12)
in 1+1 units; all three sampled massive cases obey the uniform-mass
upper bound. Across the large-mass scan, doubling the cutoff and
increasing quadrature order changed the relative energies by at most
1.51e-11.

## Reproduce and challenge

From the workspace root with Python 3.11 and NumPy:

    python -B chronos/chronos_next_drive/mmp_massive_return.py --output research-mission/mmp-massive-return-verification/results.json
    python -B -m unittest discover -s chronos/chronos_next_drive -p test_mmp_massive_return.py

The checks include the massless winding and packet null-time limit, strong
Floquet bound against uniform mass, stress signs and independent variations,
an evanescent mass barrier with analytic transmission, the axial dipole
geometry, exact zero grid prefront, and doubling the packet grid in the
research run. The scan moves the AdS/RN cut between 0.75 and 1.25 times
sqrt(ell/r_e); the primary quadrature is compared with a doubled cutoff.

Sources: [Maldacena, Milekhin & Popov, CQG 40 155016 (2023)](https://doi.org/10.1088/1361-6382/acde30),
[full MMP text §§2.3, 3.1, 5.1–5.5, App. D](https://arxiv.org/html/1807.04726v3);
[Freivogel, Fumagalli & Tomašević, preprint v2 (2026), §4.3 and App. C](https://arxiv.org/html/2606.12528v2).
Related controls: [Mondal & Sadhukhan, v3](https://arxiv.org/html/2511.22671v3)
study massless scalar/vector probes, not massive fermion vacuum support;
[Sadhukhan, polar-metric/axial-gauge perturbations](https://arxiv.org/abs/2609.33511)
tests perturbations of the massless-flux-supported background, not this
massive winding channel. A targeted literature check did not locate this
exact clipped-return calculation; that is not an exhaustive priority claim.

Council audit: three independent Codex advisors challenged matching and
probe validity, the determinant and stress, and prior art/scaling.
The two-sided energy argument was cross-checked independently; the
proposed interpretation as a physical mass threshold was rejected because
the fixed-exterior continuation leaves the regime and omits RSET terms.
This was a bounded technical review, not five external models or a vote.

**Next discriminator:** choose a gauge-invariant low-energy neutral relative
channel of the massless multichannel magnetic model, enforce actual q,g,d
and port bandwidth before doing time-shift control, then test remote and
same-clock return against an open-link/RN control. A different massive
source is worth continuing only if it passes both the physical mode window
and a conserved open-throat stress and stability test on the same state.
