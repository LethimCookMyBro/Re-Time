# Transparent cavity: wall-dynamics source verification

**Result.** A matched static Israel wall does not establish passive motion. The one-mirror, no-recoil Jaekel–Reynaud (JR) model has a motional inertia scale proportional to transparency bandwidth, not the renormalized static wall self-energy. It is a diagnostic, not a theorem for a self-gravitating two-wall cavity or for all recoil completions.

## Single transparent mirror: normalization and bandwidth

[Jaekel & Reynaud (1992), *Causality, stability and passivity for a mirror in vacuum*](https://arxiv.org/pdf/quant-ph/0101080), [DOI](https://doi.org/10.1016/0375-9601%2892%2990195-R), Eqs. (3), (5)–(8), (11)–(12), (14)–(17). Their convention is \(F_{\rm mot}=\chi q\), \(v=-i\omega q\), and \(m\tau=\hbar/(6\pi c^2)\) for one 1+1 massless scalar incident from both sides. For a proper worldline action \(-\frac{\lambda}{2}\int ds\,\phi^2\) with normal-derivative jump \([\partial_n\phi]=\lambda\phi\), restore \(c\) by using \(\Omega=c\lambda/2\) if \(\lambda\) has units of inverse length. Use wall proper time/frequency (or redshift both cutoff and band consistently). The point-scatterer reflection is \(r=-1/(1-i\omega/\Omega)\), \(s=1+r\), and Eq. (11) explicitly gives \(\omega_C=3\Omega\). Thus
\[
\chi(\omega)\sim-\mu_{\rm mot}\omega^2,\qquad
\mu_{\rm mot}=\frac{\hbar\Omega}{2\pi c^2}
             =\frac{\hbar\lambda}{4\pi c}.
\]
Multiply by \(N\) only for \(N\) independent identical scalars. Do not use \(\Omega\) in place of \(\omega_C\), insert another factor for the two sides, or identify \(\mu_{\rm mot}\) with a static defect mass counterterm.

In JR's subtracted dispersion representation, \(\chi_I=\operatorname{Im}\chi\ge 0\) for real \(\omega>0\). Hence a validated finite band gives a lower bound without assuming its UV continuation:
\[
 \mu_{\rm mot}
 =\frac{2}{\pi}\int_0^\infty\frac{\chi_I(\omega)}{\omega^3}d\omega
 \ \ge\ \mu_{\rm band}
 =\frac{2}{\pi}\int_0^{\omega_b}\frac{\chi_I(\omega)}{\omega^3}d\omega .
\]
For the stated point mirror, substitution into Eq. (6) gives
\(\Gamma_R(y)=6\int_0^1 du\,u(1-u)/(1+y^2u^2)\), \(y=\omega/\Omega\), and \(\mu_{\rm band}(B\Omega)/\mu_{\rm mot}=(4/\pi)\int_0^1 (1-u)\arctan(Bu)\,du\). At \(B=1\), the fraction is \(2(1-\ln2)/\pi\simeq0.19535\). This bound uses the same motional susceptibility and positive measure: neither a reflectivity measurement by itself nor an unverified recoil extrapolation establishes it.

The impedance is \(Z=k/p+mp-\chi(ip)/p\), \({\rm Re}\,p>0\). Eq. (15) uses \(\mu_{\rm mot}\le m\) for passivity; use \(m>\mu_{\rm mot}\) for **strictly positive high-frequency inertia** \(m-\mu_{\rm mot}\). Here \(m\) is the **low-frequency mechanical mass** in their equation with a nonnegative trap; only the total \(Z\), not \(\chi\) alone, is tested. JR neglects recoil under \(\hbar\omega_C\ll mc^2\); approaching/violating the gate does not establish a physically realized runaway in a different model. Their [two-mirror response](https://arxiv.org/pdf/quant-ph/0101069), Eqs. (2), (19), has cross susceptibilities; the single-mirror condition is not the two-wall matrix passivity test.

## Alternatives and limits

- [Nicolaevici (2001)](https://arxiv.org/pdf/gr-qc/9910098), [DOI](https://doi.org/10.1088/0264-9381/18/4/304), Eqs. (44)–(46), Sec. 5 and footnote 4: the same semitransparent delta barrier gives a renormalized flux depending on the past of an arbitrary specified timelike trajectory. Its linearized wall discussion gives \(a/(4\pi m)<1\) in natural units, matching the JR normalization for \(a=\lambda\). It is not a nonlinear finite-recoil solution.
- [Sánchez-Burillo, González-Tudela & Gonzalez-Ballestero (2020)](https://arxiv.org/pdf/2003.09221), [DOI](https://doi.org/10.1103/PhysRevA.102.013726), Secs. II–III: local waveguide coupling to a mobile quantum emitter, with recoil and conserved total quasi-momentum in its one-excitation scattering model. A useful finite-recoil benchmark, not a relativistic vacuum-stress or dispersion-bound completion. [Lin & Chen (2024)](https://doi.org/10.1140/epjc/s10052-024-12409-1) supplies finite spatial width in a local scalar interaction, but prescribes the trajectory. [Kumar, Reyes & Wintergerst (2024)](https://arxiv.org/pdf/2310.03483), [DOI](https://doi.org/10.1103/PhysRevD.109.065010), Eq. (11) and Sec. III: finite dynamical mass alone with perfect reflection still admits vacuum runaways.
- **Defensible next model, not a published cavity result:** a timelike finite-thickness reflector with a positive low-frequency mechanical mass, bounded internal material dynamics and a local field coupling, solved with retarded field data. Use [Galley, Behunin & Hu (2013)](https://arxiv.org/pdf/1204.2569), Secs. III, V and Eq. (6.7), as a retarded field/oscillator benchmark, and test bounded energy for the chosen coupling rather than assuming it. Check positive-real coupled wall impedance, energy transferred to both exterior channels, and absence of cross-wall influence before a null signal can arrive. This does not establish full Einstein–Maxwell junction dynamics, practical wall construction, or a past-directed signal.
