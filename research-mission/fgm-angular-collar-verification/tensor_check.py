"""Independent coordinate-tensor check of the generated local RT perturbations."""
from pathlib import Path
import json
import numpy as np

from fgm_angular_collar import ALPHA, EV, L, Q, moments, profile, rt, taps


def fields(x, eps, coeff):
    v,r,theta,_ = x
    (p,m),(dp,_) = rt(v,coeff)
    z,s = np.cos(theta),np.sin(theta)
    y,dy = .5*(3*z*z-1),-3*z*s
    sph = np.exp(-2*eps*p*y)
    curvature=(1-L*eps*p*y)/sph
    mass=1+eps*moments(v,abs(coeff),[0.])[0]
    lapse=curvature+2*r*eps*dp*y-(2*mass+eps*m*y)/r+(Q/r)**2
    g = np.array([[-lapse,1.,0.,0.],[1.,0.,0.,0.],
                  [0.,0.,r*r*sph,0.],[0.,0.,0.,r*r*sph*s*s]])
    field = np.zeros((4,4))
    field[1,0]=Q/r**2
    field[0,2]=-eps*m*dy/(4*Q)
    field=field-field.T
    return g,field,r*r*sph*s


def derivative(fun,x,h):
    axes=np.eye(4)*h
    return np.array([(fun(x-2*d)-8*fun(x-d)+8*fun(x+d)-fun(x+2*d))/(12*h)
                     for d in axes])


def equations(x, eps, h, coeff):
    def metric(z):
        return fields(z,eps,coeff)[0]
    def christoffel(z):
        g=metric(z)
        d=derivative(metric,z,h)
        return .5*np.einsum("kl,abl->kab",np.linalg.inv(g),d+d.swapaxes(0,1)-d.transpose(1,2,0))
    def maxwell_densitized(z):
        g,F,sqrtg = fields(z,eps,coeff)
        inv=np.linalg.inv(g)
        return sqrtg*(inv@F@inv)
    dg = derivative(christoffel,x,h)
    C = christoffel(x)
    ricci = np.einsum("kkij->ij",dg)-np.einsum("j k i k->ij",dg)
    ricci += np.einsum("kij,lkl->ij",C,C)-np.einsum("lik,kjl->ij",C,C)
    g,F,sqrtg = fields(x,eps,coeff)
    inv = np.linalg.inv(g)
    em = 2*(F@inv@F.T - .25*g*np.sum(F*(inv@F@inv)))
    v,r,angle,_ = x
    target = np.zeros((4,4))
    target[0,0] = (2*eps/r**2)*(profile(v,abs(coeff))+ALPHA*profile(v,coeff)*.5*(3*np.cos(angle)**2-1))
    maxwell=np.einsum("iij->j",derivative(maxwell_densitized,x,h))/sqrtg
    return ricci-em-target,maxwell


def main():
    coeff=taps([0.,.234375,*EV])
    points=[(2.43,1.63,.7,0.),(3.23,1.85,1.1,0.),(4.05,2.5,1.35,0.),(5.20,2.2,.9,0.)]
    rows=[]
    for h,eps in ((.006,2e-3),(.003,2e-3),(.0015,1e-3)):
        e,m = [],[]
        for point in points:
            x=np.array(point)
            plus,minus=[equations(x,k,h,coeff) for k in (eps,-eps)]
            E,C=[(p-n)/(2*eps) for p,n in zip(plus,minus)]
            e.append(float(np.max(np.abs(E))))
            m.append(float(np.max(np.abs(C))))
        rows.append(dict(step=h,epsilon=eps,einstein_by_point=e,maxwell_by_point=m))
        print(f"dx={h:g}, eps={eps:g}: max Einstein/radial dust residual={max(e):.9g}; max Maxwell={max(m):.9g}",flush=True)
    assert max(rows[-1]["einstein_by_point"])<1e-5
    assert max(rows[-1]["maxwell_by_point"])<2e-7
    assert max(rows[-1]["einstein_by_point"]) < .3*max(rows[0]["einstein_by_point"])
    Path(__file__).with_name("tensor-results.json").write_text(json.dumps(rows,indent=2)+"\n","utf-8")


if __name__=="__main__":
    main()
