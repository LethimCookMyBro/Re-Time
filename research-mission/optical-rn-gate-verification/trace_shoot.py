"""Pointwise order-reduced trace shooting with a normalized asymptotic clock (a=M=1)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial as Poly


def shoot(d, eps, eta, steps, save=False, profile=False):
    if profile and not save: raise ValueError("a saved trajectory is required for profiles")
    if eta<=0 or eps<0 or abs(d)>=.2 or steps<16: raise ValueError("outside tested shooting domain")
    wpoly=Poly([0,1]);u=1-wpoly
    b,delta=eps/(30*math.pi),eps/(360*math.pi)
    P=2*eta*u*wpoly**4+u*u*(3-2*u)*(delta*wpoly**2-2*b*wpoly**3)+d*u*u*wpoly**4
    # F=u²+P; evaluate factored near the throat, and the trace coefficient without 1/w².
    D=P.deriv(); L=Poly((wpoly*D-P).coef[2:]) + 1
    scale=math.sqrt(2*eta); vmax=math.asinh(1/scale); dv=vmax/steps
    v=np.arange(2*steps+1)*dv/2
    x=scale*np.sinh(v);x[-1]=1;u=x*x;w=1-u
    J=u+2*eta*w**4+u*(3-2*u)*(delta*w*w-2*b*w**3)+d*u*w**4
    if np.min(J)<=0:raise ValueError("radial horizon or singular trial")
    root=x*np.sqrt(J);F=u*J;fac=2*scale*np.cosh(v)/np.sqrt(J)
    l=L(w); fw=-2*u+D(w); k12=w*fw/2; k23=1-F
    def parts(i,H):
        a=-H*w[i]*root[i]; k=k12[i]; j=k23[i]; t=-2*a-2*k-j
        B=4*(t*t+2*a*a+2*k*k+j*j)-(t+2*a)**2-(t+2*k)**2-2*(a+k+j)**2
        return a,t,B
    def slope(i,H):
        return fac[i]*(l[i]+eps*parts(i,H)[2]/(720*math.pi)-H*H)
    H=logN=0.
    HH=[0.];NN=[0.]
    for i in range(0,2*steps,2):
        k1=slope(i,H);h2=H+dv*k1/2;k2=slope(i+1,h2)
        h3=H+dv*k2/2;k3=slope(i+1,h3);h4=H+dv*k3;k4=slope(i+2,h4)
        logN+=dv*(fac[i]*H+2*fac[i+1]*(h2+h3)+fac[i+2]*h4)/6
        H+=dv*(k1+2*k2+2*k3+k4)/6
        if save:HH.append(H);NN.append(logN)
    if not save:return H-1
    sl=slice(None,None,2); vv=v[sl];xx=x[sl];ww=w[sl];ff=F[sl];hh=np.array(HH)
    N=np.exp(np.array(NN)-logN)
    a,t,B=parts(sl,hh);R=-eps*ww**4*B/(360*math.pi)
    if profile:
        return dict(v=vv,w=ww,N=N,H=hh,F=ff,fw=fw[sl],R4=R,inv_yv=ww**2/fac[sl])
    # Full geometric anomaly: local high-derivative counterterm fixed to +Box R.
    corrected=t+np.divide(R,2*ww**2,out=np.zeros_like(R),where=ww>0)
    k,j=k12[sl],k23[sl]
    Bfull=4*(corrected**2+2*a*a+2*k*k+j*j)-(corrected+2*a)**2-(corrected+2*k)**2-2*(a+k+j)**2
    # y_v=2 x_v /(w² sqrt(J)). Use 7 independent stencil points for Box R in proper distance.
    inv_yv=ww**2/fac[sl]
    def derivative(vals):
        return (vals[:-6]*(-1)+9*vals[1:-5]-45*vals[2:-4]+45*vals[4:-2]-9*vals[5:-1]+vals[6:])/(60*dv)
    Ry=derivative(R)*inv_yv[3:-3]
    Ryy=derivative(Ry)*inv_yv[6:-6]; ii=slice(6,-6)
    box=Ryy+(hh[ii]*ww[ii]**2+2*root[sl][ii]*ww[ii])*Ry[3:-3]
    lhs=-R[ii];rhs=eps*(ww[ii]**4*Bfull[ii]+box)/(360*math.pi)
    # Separate geometric check: differentiate computed log N twice, not the reduced source.
    ny=derivative(np.log(N))*inv_yv[3:-3]
    n2=derivative(ny)*inv_yv[ii]+ny[3:-3]**2
    Rind=2*(-n2+ww[ii]**2*(2*a[ii]+2*k[ii]+j[ii]))
    data=[]
    for ur in [.001,.02,.1,.25,.5,.75,.9]:
        pick=lambda ar:float(np.interp(ur,xx[ii]**2,ar))
        data.append(dict(R=1/(1-ur),trace_lhs=pick(lhs),full_rhs=pick(rhs),
                         full_residual=pick(lhs-rhs),independent_geometry_residual=pick(Rind-R[ii])))
    # Riccati reduction gives a separate analytic check exactly at the reflection surface.
    kap=eps/(360*math.pi); P0=4-8*eta+18*eta**2
    Yp=-2*(1-2*eta+kap*P0/2); Zp=-1+11*eta-3*delta+6*b-d; Wp=-2-2*eta
    Pp=(8-28*eta)*Yp+(8-36*eta)*Zp+(8-8*eta)*Wp
    center_full=kap**2*(2*(3*eta-1)*P0+eta*Pp-kap*P0*P0/2)
    # Round trip: a static clock at R=2 sends to a test mirror at R=2 on the other end.
    vm=math.asinh(math.sqrt(.5)/scale); prior=vv<vm
    tleg=np.trapezoid(np.interp(np.r_[vv[prior],vm],vv,fac[sl]/(np.maximum(ww,1e-16)**2*N)),np.r_[vv[prior],vm])
    clock=float(np.interp(vm,vv,N))
    # Exclude infinity (V vanishes there); scale with w^3 for a meaningful end check.
    spectral=float(np.min((hh*root[sl]-fw[sl]/2-eps*ww*B/(2160*math.pi))[:-1]))
    return dict(d=float(d),epsilon=eps,eta=eta,steps=steps,normalized_N0=float(N[0]),mass_slip=float(H-1),
                max_abs_full_trace_residual=float(np.max(abs(lhs-rhs))),throat_full_trace_residual=center_full,
                round_trip_proper_time_at_R2_test_mirror=float(4*clock*tleg),
                R2_lapse=clock,throat_required_8piG_times_areal_radius_squared_null=-2*eta,
                throat_required_8piG_times_areal_radius_squared_pr=delta,
                max_abs_independent_geometric_trace_error=float(np.max(abs(Rind-R[ii]))),
                min_sampled_V0_over_N2w3=spectral,withheld=data)


def fit(eps,eta,n):
    # Secant for the mass slip; reject a missed root, and record both sides separately.
    a,b=-.004,.004;fa,fb=shoot(a,eps,eta,n),shoot(b,eps,eta,n)
    if fa*fb>0:raise ValueError(f"no mass root bracket: {fa}, {fb}")
    bracket=[fa,fb]
    for _ in range(12):
        if abs(fb)<2e-13:break
        a,b,fa=b,b-fb*(b-a)/(fb-fa),fb
        fb=shoot(b,eps,eta,n)
    if not -.004<=b<=.004 or abs(fb)>2e-12:raise ValueError("mass shoot failed")
    row=shoot(b,eps,eta,n,True);row['initial_mass_slip_bracket']=bracket
    return row


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('--output',type=Path);args=cli.parse_args()
    e=math.pi/1000;eta=1/32768
    rows=[fit(ee,eta,n) for ee,n in [(0,1600),(e/2,1600),(e,800),(e,1600),(e,3200),(2*e,1600)]]
    assert all(abs(r['mass_slip'])<2e-12 for r in rows)
    assert abs(rows[3]['d']-rows[4]['d'])<1e-10 and abs(rows[4]['withheld'][4]['R']-2)<1e-12
    assert 3.99<rows[5]['throat_full_trace_residual']/rows[3]['throat_full_trace_residual']<4.01
    assert abs(rows[4]['max_abs_full_trace_residual']+rows[4]['throat_full_trace_residual'])<1e-15
    data=dict(convention="R=a/(1-x^2), w=1/R, a=M=1, alpha is solved not imposed. d*u²*w⁴ perturbs F, not lapse. Reduced trace drops O(epsilon²); full residual uses +BoxR.",
              limitation="Solved only trace and asymptotic mass slip. No full renormalized stress on this nonconformal wormhole, no tensor solution, no verified traversal.",runs=rows)
    out=json.dumps(data,indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_bytes(out.encode())
    else:print(out,end='')
