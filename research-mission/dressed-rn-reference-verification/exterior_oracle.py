"""Two-end minus horizon-decaying ERN scalar RSET on an exactly common exterior."""
import json
import math
from pathlib import Path

import numpy as np


def transfer(h, k, step):
    t = np.tanh(k*step)
    b = np.divide(t,k,out=np.full_like(k,step),where=k!=0)
    return (h+k*t)/(1+h*b)


def evaluate(alpha, theta, cells=900, ell_max=12, order=8, end_k=24, radial=12):
    S = math.sin(theta)/alpha-1
    Y = S/2  # start of the identical ERN region, y=1/(r-1) decreases outward
    L = (math.pi/2-theta)/alpha
    ell = np.arange(ell_max+1)[:,None]
    ll = ell*(ell+1)
    a,b = np.polynomial.legendre.leggauss(order)
    edges = [0.,.005,.02,.1,.4,1.,2.,4.,8.,12.] + ([20.] if end_k>20 else []) + [end_k]
    edges = [x for i,x in enumerate(edges) if i==0 or x>edges[i-1]]
    wk = np.concatenate([b*(d-c)/(2*Y) for c,d in zip(edges, edges[1:])])
    om = np.r_[0.,np.concatenate([(c+d+a*(d-c))/(2*Y) for c,d in zip(edges,edges[1:])])]
    def q(y):
        return np.sqrt((om*(1+1/y)**2)**2+ll/y**2)
    x, wx = np.polynomial.legendre.leggauss(radial)
    obs = (3+x)*Y/8   # y in [Y/4,Y/2] = [S/8,S/4]
    wr = wx*Y/8
    mid,dy=3*Y/8,Y*.0005
    marks = np.unique(np.r_[obs,Y/4,mid-dy,mid,mid+dy,Y/2])
    checkpoints = set(np.r_[marks,1/Y,Y].tolist())
    y0 = min(1/Y,Y/4)*1e-8
    grid = np.unique(np.r_[np.geomspace(y0,Y,4*cells+1),list(checkpoints)])
    h = om/y0**2+(1+2*om)/y0+np.zeros_like(ll)
    h[:,0] = (ell[:,0]+1)/y0
    p, logs = {},{}
    logf = np.zeros_like(h)
    for lo,hi in zip(grid[:-1],grid[1:]):
        step=hi-lo
        k=q((lo+hi)/2)
        if lo>=marks[0]:
            t=np.tanh(k*step)
            b0=np.divide(t,k,out=np.full_like(k,step),where=k!=0)
            v=k*step
            logf += v+np.log1p(np.exp(-2*v))-math.log(2)+np.log1p(h*b0)
        h=transfer(h,k,step)
        if hi in checkpoints:
            p[hi]=h.copy()
            logs[hi]=logf.copy()
    # Independent regular Euclidean ERN horizon load: propagate from large y;
    # the exact inversion maps f_inf(y) to y*f_inf(1/y).
    far = 1e6*Y
    hz=om*(1+2/far)+np.zeros_like(ll)
    hz[:,0]=ell[:,0]/far
    g=np.geomspace(far,Y,3*cells+1)
    for hi,lo in zip(g[:-1],g[1:]):
        hz=transfer(hz,q((hi+lo)/2),hi-lo)
    inv=p[1/Y]/Y**2-1/Y
    inv_err=float(np.max(abs(hz-inv)/(1/Y+hz)))
    def cap(y):
        z=np.clip(2-2*y/S,0,1)
        v=np.exp(-1/max(z,1e-20)); v/=v+np.exp(-1/max(1-z,1e-20))
        r=1+v/y
        B=(1-v)*alpha/math.sin(theta-alpha*(S-y))+v/y
        return np.sqrt((om*r*r)**2+ll*B*B)
    # From the second spatial infinity, through its cap and the entire core,
    # then back down the observer's cap to its exact ERN matching surface.
    left=p[Y].copy()
    step=Y/cells
    for i in range(cells):
        left=transfer(left,cap(Y+(i+.5)*step),step)
    step=2*L/(2*cells)
    for i in range(2*cells):
        B=alpha/math.cos(alpha*(-L+(i+.5)*step))
        left=transfer(left,np.sqrt(om**2+ll*B**2),step)
    step=Y/cells
    for i in range(cells):
        left=transfer(left,cap(S-(i+.5)*step),step)
    static=float(max(np.max(abs(p[Y][:,0]*Y-ell[:,0]-1)),
                     np.max(abs(hz[:,0]*Y-ell[:,0]))))
    assert abs(left[0,0]-1/(2*L+2*S-Y)) < 2e-12
    # Rank-one resolvent difference on the common patch; orientation is
    # wormhole minus standalone ERN. Physical field, not r times the field.
    amp=(hz-left)/((p[Y]+left)*(p[Y]+hz))
    factor=(2*ell+1)*wk/(4*math.pi**2)
    def stress(y):
        r=1+1/y
        delta=amp*np.exp(2*(logs[y]-logs[Y]))
        time=-om**2*(1+y)**2*delta
        rad=(y*p[y]/r)**2*delta
        ang=ll/r**2*delta
        # rows are angular partial waves; the zero-frequency diagnostic has no weight
        def integ(v): return np.sum(factor*v[:,1:],axis=1)
        return np.stack([integ((time+rad+ang)/2),integ((time+rad-ang)/2),
                         integ((time-rad)/2),integ(time+rad)],axis=1)
    src=np.stack([stress(y) for y in obs])
    rr=1+1/obs
    mass=np.einsum('i,ij->j',4*math.pi*wr*rr**2/obs**2,src[:,:,0])
    flare=np.einsum('i,ij->j',-4*math.pi*wr*rr**3,src[:,:,3])
    points=[]
    for y in (Y/4,3*Y/8,Y/2):
        vals=stress(y)
        points.append(dict(y=y,r=1+1/y,delta_sum=vals.sum(axis=0).tolist(),swave=vals[0].tolist()))
    rho,pr,pt,_=stress(mid).sum(axis=0)
    dpdy=(stress(mid+dy).sum(axis=0)[1]-stress(mid-dy).sum(axis=0)[1])/(2*dy)
    balance=np.array([-mid**2*dpdy,(rho+pr)*mid**2/(1+mid),2*(pr-pt)/(1+1/mid)])
    return dict(alpha=alpha,theta=theta,S=S,ell_max=ell_max,frequency_max=end_k/Y,
                cells=cells,order=order,radial_order=radial,points=points,
                mass_total=float(mass.sum()),flare_total=float(flare.sum()),
                mass_per_l=mass.tolist(),flare_per_l=flare.tolist(),
                relative_radial_conservation_residual=float(abs(balance.sum())/abs(balance).sum()),
                static_load_max_dimensionless_error=static,horizon_inversion_max_scaled_error=inv_err,
                zero_swave_wormhole_inward_load=float(left[0,0]),zero_swave_ERN_horizon_load=float(hz[0,0]))


def tail_moments(Y,N,K):
    """Absolute omitted-mode bound on the entire strip (not a finite-cell solver bound)."""
    # F=f(y)/f(Y), F(y)^2 <= 4^t*(y/Y)^[2(1-t)(l+1)] exp[-2t(1-y/Y)wY].
    # F'(y) <= F(y+eY)/(eY) by convexity; |delta amplitude|<=Y/(l+1).
    # This factorizes the ell and frequency tails even if the source changes sign.
    lo,hi=1+2/Y,1+4/Y
    def bound(angular):
        t,e=(.05,.04) if angular else (.99,.04)
        start=0. if angular else K
        def integral(x,degree,angular_gradient=False):
            q=x**(2*(1-t))
            if angular:
                n=N+2
                geom=1/(1-q)
                if angular_gradient:
                    geom=n*n/(1-q)+2*n*q/(1-q)**2+q*(1+q)/(1-q)**3
                ls=2*q**n*geom  # (2l+1)/(l+1)<2; l(l+1)<(l+1)^2
            else:
                ls=sum((2*l+1)/(l+1)*q**(l+1)*(l*(l+1) if angular_gradient else 1)
                       for l in range(N+1))
            b=2*t*(1-x)
            moment=1/b if degree==0 else start**2/b+2*start/b**2+2/b**3
            return ls*4**t*math.exp(-b*start)*moment/(4*math.pi**2)
        time=((1+Y/2)/Y)**2*integral(.5,2)
        radial=(.5/(lo*e))**2*integral(.5+e,0)
        ang=integral(.5,0,True)/lo**2
        return np.array([(time+radial+ang)/2*(4*math.pi/3)*(hi**3-lo**3),
                         (time+radial)*4*math.pi*hi**3*Y/4])
    a,f=bound(True),bound(False)
    return dict(mass=float(a[0]+f[0]),flare=float(a[1]+f[1]),angular=a.tolist(),frequency=f.tolist())


def main():
    configs=[(420,8,6,16,8),(840,12,8,24,12),(1680,16,10,32,16)]
    rows=[evaluate(1/64,.25,*c) for c in configs]
    for row in rows:
        print(f"cells={row['cells']} l<={row['ell_max']}: mass={row['mass_total']:.11g}, flare={row['flare_total']:.11g}, inversion={row['horizon_inversion_max_scaled_error']:.3g}")
    for key in ('mass_total','flare_total'):
        assert abs(rows[-1][key]/rows[-2][key]-1)<2e-3
    assert rows[-1]['static_load_max_dimensionless_error']<.001
    assert rows[-1]['horizon_inversion_max_scaled_error']<.001
    assert rows[-1]['relative_radial_conservation_residual']<.001
    ref=rows[-1]
    tails=tail_moments(ref['S']/2,ref['ell_max'],32)
    assert tails['mass']<.01*abs(ref['mass_total']) and tails['flare']<.01*abs(ref['flare_total'])
    # These separate numerical checks keep all but one final setting unchanged.
    comparisons={}
    for name,config in [('ell',(1680,10,10,32,16)),('frequency',(1680,16,10,16,16)),
                        ('quadrature',(1680,16,6,32,16))]:
        r=evaluate(1/64,.25,*config)
        comparisons[name]=[r[k]-ref[k] for k in ('mass_total','flare_total')]
    doc=dict(units='a=Q=hbar=1, per real massless minimally coupled scalar',
             geometry='S=sin(theta)/alpha-1; exact RN r=1+1/y, N=1/(1+y) on y<=S/2',
             subtraction='ground state decaying at both wormhole infinities minus static ERN ground state with horizon-decaying Euclidean mode; common exterior only',
             point_order=['delta_rho','delta_pr','delta_ptheta','delta_Tkk_local'],
             moments='increasing r: positive 4*pi*int r^2 delta_rho dr; flare -4*pi*int r^3 delta_Tkk dy_harmonic over increasing y bounds',
             coverage='bounded common radial interval only; analytic bound on omitted angular/frequency tails, empirical errors on retained mesh and quadratures, not an absolute RSET or a solution',
             independent_changes_minus_finest_mass_flare=comparisons,absolute_mode_tail_bounds=tails,
             runs=rows)
    Path(__file__).with_name('exterior-results.json').write_bytes((json.dumps(doc,indent=2,allow_nan=False)+'\n').encode())


if __name__=='__main__':
    main()
