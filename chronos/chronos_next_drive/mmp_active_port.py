"""Causal electric polarization drive in the frozen MMP AdS2 throat sector."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from ori_ltb import quadrature

X0, XM, WIDTH, XB = -.65, -.55, .08, .50
DURATION, END, BOX, BETA, MASS = .4, 1.9, 1.2, .7, .6
FRONT = XB-X0


def shape(x):
    s = (x-XM)/WIDTH
    return np.maximum(0.,1-s*s)**4


def waveform(s):
    return np.where((s>0)&(s<DURATION),np.sin(math.pi*s/DURATION)**4,0.)


def ferrers(mu,t,x,y):
    """P_nu at causal separation, before any AdS-boundary return."""
    t,x,y = np.broadcast_arrays(t,x,y)
    d = np.abs(y-x)
    if np.any(d>t+1e-13) or np.any(t>=math.pi-abs(x+y)) or np.any(abs(x)>=math.pi/2) or np.any(abs(y)>=math.pi/2):
        raise ValueError("use the direct finite throat causal diamond")
    u = np.maximum(0.,np.sin((t+d)/2)*np.sin((t-d)/2)/(np.cos(x)*np.cos(y)))
    if np.any(u>.92):
        raise ValueError("too near the tail branch point for this series")
    term = np.ones_like(u,dtype=float)
    value = term.copy()
    for n in range(256):
        term = term*((n*(n+1)-mu*mu)/(n+1)**2)*u
        value += term
        if np.max(abs(term))<1e-15:
            return value
    raise ArithmeticError("Ferrers series did not converge")


def exact_scalar(t,y,mu,n=40):
    """Direct retarded convolution for the prepared scalar-forcing cross-check."""
    if not XM+WIDTH<y<BOX:
        raise ValueError("receiver must be beyond the source support")
    duration = min(DURATION,max(0.,t-(y-X0)))
    if duration==0:
        return 0.
    nodes,weights = quadrature(n)
    x = XM-WIDTH+2*WIDTH*nodes
    age = t-(x[:,None]-X0)-duration*nodes[None,:]
    if np.any(age>=2*BOX-abs(x[:,None]+y)):
        raise ValueError("box reflections may have reached the receiver")
    r = ferrers(mu,age,x[:,None],y)
    return float(WIDTH*duration*((weights*shape(x))@r@(weights*waveform(duration*nodes))))


def solve(cells=240,mu=.9,port='local',sign=1):
    """CFL=1 centered characteristic-support stencil with local implicit mass."""
    if (cells<240 or cells%240 or not (math.isfinite(mu) and 0<=mu<=4)
            or port not in ('local','uniform','scalar') or sign not in (-1,0,1)):
        raise ValueError("use a resolved aligned grid, supported coupling and a bit branch")
    h = 2*BOX/cells
    x = np.linspace(-BOX,BOX,cells+1)
    times = h*np.arange(round(END/h)+1)
    y = np.zeros((len(times),len(x),2))
    spatial = shape(x)
    beta = BETA*spatial if port=='local' else (BETA if port=='uniform' else 0.)
    V = mu*mu/np.cos(x)**2
    mat = np.zeros((len(x),2,2))
    mat[:,0,0] = V
    mat[:,0,1] = mat[:,1,0] = V*beta
    mat[:,1,1] = V*beta*beta+(MASS/np.cos(x))**2
    update = np.linalg.inv(np.eye(2)+h*h*mat[1:-1]/2)
    channel = 0 if port=='scalar' else 1
    work = 0.
    eps = 0.
    for n in range(len(times)-1):
        old = y[n-1] if n else y[0]
        forcing = sign*spatial*waveform(times[n]-(x-X0))
        right = y[n,:-2]+y[n,2:]
        right[:,channel] += h*h*forcing[1:-1]
        y[n+1,1:-1] = np.einsum('jki,ji->jk',update,right)-old[1:-1]
        work += h/2*float(forcing@(y[n+1,:,channel]-old[:,channel]))
        a,b = y[n],y[n+1]
        # Exact discrete Hamiltonian/work identity for the stated centered scheme.
        e = h/2*(np.sum((b-a)**2)/h**2+np.sum(np.diff(a,axis=0)*np.diff(b,axis=0))/h**2
                 +(np.einsum('ji,jik,jk->',a,mat,a)+np.einsum('ji,jik,jk->',b,mat,b))/2)
        eps = max(eps,abs(e-work))
    s = (x-XM)/WIDTH
    dbeta = -8*BETA*s*np.maximum(0.,1-s*s)**3/WIDTH if port=='local' else 0.
    held_force = (y[:,:,1]*(y[:,:,0]+beta*y[:,:,1]))@(h*V*np.broadcast_to(dbeta,x.shape))
    return x,times,y,dict(work=work,max_work_residual=eps,relative_work_residual=eps/max(abs(work),1e-300),
                         peak_force_on_static_beta=float(np.max(abs(held_force))))


def exact_uniform(t,mu):
    """Uniform axionlike coupling: independent diagonalization and Green response."""
    m = mu*mu*np.array([[1.,BETA],[BETA,BETA**2]])+np.diag([0.,MASS**2])
    vals,vecs = np.linalg.eigh(m)
    return sum(vecs[0,i]*vecs[1,i]*exact_scalar(t,XB,math.sqrt(value)) for i,value in enumerate(vals))


def front_amplitude(mu):
    """Leading phi_B / (t-front)^6 for the localized drive, bit +1."""
    nodes,weights = quadrature(32)
    x = XM-WIDTH+2*WIDTH*nodes
    d = XM+WIDTH-x
    y = x[:,None]+d[:,None]*nodes
    lap = mu**2*BETA*d*((shape(y)/np.cos(y)**2)@weights)
    return -(math.pi/DURATION)**4/120*float((weights*shape(x))@lap)*2*WIDTH


def observations(data):
    x,t,y,out = data
    h = x[1]-x[0]
    i = round((XB-x[0])/h)
    t_mid = t[1:-1]
    j = (y[2:,i,0]-y[:-2,i,0])/(2*h)  # J^x / alpha
    # Counter-propagating affine probe, outside the actuator. No signed vacuum flux asserted.
    js = np.arange(round((.25-x[0])/h),i+1)
    idx = np.round((1.36+XB-x[js])/h).astype(int)
    ds = (y[idx+1,js]-y[idx-1,js]-y[idx,js+1]+y[idx,js-1])/(2*h)
    null = np.cos(x[js,None])**2*ds*ds
    i_sample = round(1.2/h)
    return dict(out,prefront_max=float(np.max(abs(y[t<FRONT-1e-12,i,0]))),
                early_field_over_offset6=float(y[i_sample,i,0]/(t[i_sample]-FRONT)**6),
                measured_gate_current=float(np.trapezoid(j[(t_mid>=1.20)&(t_mid<=1.50+1e-12)],dx=h)),
                peak_current=float(np.max(abs(j))),peak_field=float(np.max(abs(y[:,i,0]))),
                excess_affine_null_integral=float(np.trapezoid(null.sum(axis=-1),dx=h)),
                singlet_affine_null_integral=float(np.trapezoid(null[:,0],dx=h)))


def force_tail_bound(q):
    """Source L2 fraction, not the energy transmitted beyond the 4D LLL."""
    # Compact sin^4 joins with three zero derivatives; integrate by parts five times
    # including the jumps in its fourth derivative at the endpoints.
    a = 2*math.pi/DURATION
    # f''''=-(a^4/2)cos(a t)+2a^4 cos(2a t), endpoint jump 3a^4/2.
    # Integral |f'''''| <= (2/pi) T a^5*(1/2+4).
    total = 3*a**4+9/math.pi*DURATION*a**5
    limit = math.sqrt(q+1.)
    return min(1.,total**2/(9*math.pi*(35*DURATION/128)*limit**9))


def run(cells=480):
    mu = .9
    rows=[]
    for m in (.3,mu,2.):
        pos = solve(cells,m)
        out = observations(pos)
        if m==mu:
            neg = solve(cells,m,sign=-1)
            out['opposite_bit_field_antisymmetry'] = float(np.max(abs(pos[2]+neg[2])))
            out['opposite_bit_work_difference'] = abs(out['work']-neg[3]['work'])
        rows.append(dict(mu=m,early_field_coefficient=front_amplitude(m),**out))
    kernel = []
    for mass in (0.,mu,2.):
        closed = solve(cells,mass,port='scalar')
        x,t,z,_ = closed
        h = x[1]-x[0]
        checks=[]
        for ti in (1.2,1.35,1.5,1.65):
            num = z[round(ti/h),round((XB-x[0])/h),0]
            checks.append(dict(t=ti,measured=float(num),exact=exact_scalar(ti,XB,mass)))
        slope = -.25*mass**2*(math.tan(XB)-math.tan(XM))
        d = XB-XM
        eps = 1e-5
        df = lambda h:float(ferrers(mass,d+h,XM,XB))-1
        fit = (4*df(eps)-df(2*eps))/(4*eps)
        kernel.append(dict(mu=mass,checks=checks,green_front_tail_exact=slope,green_front_tail_difference_quotient=fit))
    x,t,z,_ = solve(cells,mu,port='uniform')
    h = t[1]
    uniform=[dict(t=ti,measured=float(z[round(ti/h),round((XB-x[0])/h),0]),exact=exact_uniform(ti,mu))
             for ti in (1.2,1.35,1.5,1.65)]
    return dict(cells=cells,coordinate_front=FRONT,ports=rows,scalar_green_checks=kernel,uniform_exact=uniform,
                forcing_l2_above_center_gap_upper={q:force_tail_bound(q) for q in (4096,65536)},
                scope="frozen AdS2 throat, local dynamical polarization and its external work; no moving cuts or ambient route",
                earlier_bit="NOT_DEMONSTRATED")


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cells',type=int,default=480,choices=(240,480,960))
    p.add_argument('--output',type=Path,required=True)
    arg=p.parse_args()
    result=run(arg.cells)
    arg.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for z in result['ports']:
        print('mu={mu:g}: peak normalized current={peak_current:.10g}; work={work:.10g}; null load={excess_affine_null_integral:.10g}; pre-front={prefront_max:g}'.format(**z))
    a=result['scalar_green_checks'][1]
    print('mu=0.9: exact front-tail slope={:.10g}; max field error={:.6g}'.format(
        a['green_front_tail_exact'],max(abs(x['measured']-x['exact']) for x in a['checks'])))
