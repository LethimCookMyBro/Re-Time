# Independent direct longitudinal retarded reference (continuum 2PM)

This is the direct coefficient of central `R_{tztz}` from the **longitudinal metric equations**. It does not substitute the stress tensor for measured Ricci curvature, rely on the live GH numerical solution, or evolve a coupled strong-field horizon. Compare against the existing transverse-curvature retarded reference only **after** computing the direct result.

Let $u=t-z$, $v=t+z$, $W=\partial_t^2-\Delta=4\partial_u\partial_v-\Delta_\perp$. The background has $\eta_{uv}=-1/2$. At fixed input polarity $P=P_\pm$, write $A=P f(u)$, $B=P f(v)$ and $h_1=A\,du^2+B\,dv^2$. The incoming $\rho=-\Delta_\perp P/(16\pi)$, $D=\nabla_\perp\cdot(\rho\nabla_\perp P)$, $G=|\nabla_\perp P|^2$. Put $I'=f$, $J'=I$ with zero past data.

## Project the wave sources of the longitudinal metric components

For harmonic gauge the lower-index reduced Ricci term is $-g^{cd}\partial_{cd}g_{ab}/2+Q_{ab}$, following [Lindblom et al., Eq. (4)](https://doi.org/10.1088/0264-9381/23/16/S09). In null coordinates the two quadratic contractions contributing to $Q_{uv}$ are $4A_u B_v-2\nabla_\perp A\cdot\nabla_\perp B$ and $A_u B_v-\nabla_\perp A\cdot\nabla_\perp B$, with the second subtracted from the first. In $Q_{uu},Q_{vv}$ their contractions vanish by the null metric. The inverse-metric correction multiplying the lone first-order wave in the $uu$ equation is $-4B A_{uu}$; likewise $vv$ under exchange.

From null-dust transport, $T^{(2)}_{uu}=-\rho P f'(u)I(v)-D f(u)J(v)/2$, $T^{(2)}_{vv}$ is swapped, and the two ray tilts give $T^{(2)}_{uv}=-2\rho P f(u)f(v)$. Thus for $Wh_{2,ab}=s_{ab}$,

$$s_{uu}=16\pi T^{(2)}_{uu}-4B A_{uu},\quad s_{vv}=16\pi T^{(2)}_{vv}-4A B_{vv},\quad s_{uv}=-6P^2 f'(u)f'(v)+(2G-32\pi\rho P) f(u) f(v).$$

Let $E_L=4[\partial_u\partial_v h_{2,uv}-(\partial_v^2 h_{2,uu}+\partial_u^2 h_{2,vv})/2]$ be the direct linear longitudinal curvature in $(t,z)$ coordinates. Then $WE_L=S_E$ with

$$ S_E=32\pi D f(u)f(v)+(8G-64\pi\rho P)f'(u)f'(v)-8P^2 f''(u)f''(v). $$

On the central axis $P=\nabla_\perp P=0$, so the omitted quadratic connection curvature, linear tetrad correction, and first-order clock shift vanish there. The spin-2 moment does not enter the paired azimuthal average; use eight equiangular samples to integrate products through $m=4$ and check against sixteen.

## Retarded identity and boundary check

Define $D_P=(\Delta_\perp P)^2-\operatorname{Hess}_\perp P:\operatorname{Hess}_\perp P$ and $F_P=G f(u)f(v)-2P^2 f'(u)f'(v)$. Substitution of $\rho$ and $\Delta_\perp G=2\operatorname{Hess}P:\operatorname{Hess}P+2\nabla P\cdot\nabla\Delta P$ gives the exact identity

$$S_E=W F_P-2D_P f(u)f(v).$$

The paired difference $\Delta F_P$ is smooth and compact in $2<r<2.8$ and $0<u,v<1$ (understood as a support closure), so past boundary terms vanish. Retarded inversion of $W\Delta F_P$ gives $\Delta F_P$ by no-incoming uniqueness, equivalently integrating by parts against the retarded wave Green distribution. The observation-axis value of $\Delta F_P$ is zero. Thus the remaining retarded term agrees with the negative transverse reference, without a receiver-side Ricci substitution.

For the independent numerical check, keep all three unsimplified terms and integrate $\Delta S_E(t-d,r,\theta,z)/(4\pi d)$, $d=(r^2+z^2)^{1/2}$, over the annulus and $-0.5<z<0.5$. With both retarded pulses present $0<t-d\pm z<1$, hence $t>d+|z|>2$ and $t<d+1-|z|\le 3.8$. All three terms vanish *separately* outside that interval, not because of cancellation. The numeric test checks the support and 187 waveform stamps from $t=0$ to $5$.

## Replay and interpretation

From `.`, with `OPENBLAS_NUM_THREADS=1`:

```powershell
python -B research-mission/annular-ricci-verification/direct_ref.py
```

At $t=2.8$ the unsimplified contributions are `-0.21151526464214088`, `+0.40612318124395375`, `-0.201489630493475`. The direct sum is `-6.881713891662e-03`, transverse `-6.881713891674e-03`; maximum waveform difference `1.619260281416e-13`, relative L2 `7.960323192272e-12`; 64 to 112 quadrature nodes changed the direct sum by at most `1.579860964274e-09`. The residual comes from a numerical quadrature comparison between two analytic projections of the same perturbative problem. It supplies a direct continuum sign target for discretization, **not** a validation of the finite-grid direct estimator or of a physically realizable earlier signal.
