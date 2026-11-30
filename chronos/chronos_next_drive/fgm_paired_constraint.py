"""Conformal Einstein–Maxwell initial data with a source and its FGM deck image."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_budget import Dihole
from shell_front import bisect

SEED = Dihole(1.,6.,.6,.998)


def norm(a):
    return math.sqrt(float(np.sum(a*a)))


def cg(apply, diagonal, rhs, tol=2e-10):
    x = np.zeros_like(rhs)
    r = rhs.copy()
    target = tol*norm(rhs)
    z = r/diagonal
    p = z.copy()
    rz = float(np.sum(r*z))
    for k in range(1,25*max(rhs.shape)+1):
        ap = apply(p)
        alpha = rz/float(np.sum(p*ap))
        x += alpha*p
        r -= alpha*ap
        if norm(r) <= target:
            return x,k
        z = r/diagonal
        new_rz = float(np.sum(r*z))
        p = z+(new_rz/rz)*p
        rz = new_rz
    raise ValueError("constraint solve did not converge")


def solve(h=.15, box=12., mass=.04, d=SEED):
    if not (0 < h <= .3 and math.isfinite(mass) and mass > 0
            and d.a+2.5 < box and math.isclose(box/h,round(box/h))
            and all(math.isclose(x/h,round(x/h)) for x in (d.a-d.b,d.a+d.b))):
        raise ValueError("use a resolved box with cell faces at both rod endpoints")
    n = round(box/h)
    x = h*(np.arange(n)+.5)
    r,z = x[:,None],x[None,:]
    f,idx,_ = d.potentials(r,z)
    N = np.sqrt(f)
    volume = r*N*idx**2*h*h
    e = 1e-4
    def pot(R,Z):
        return d.potentials(R,Z)[2]
    grad2 = ((pot(r+e,z)-pot(r-e,z))**2+(pot(r,z+e)-pot(r,z-e))**2)/(4*e*e)
    P = r*grad2/N**3*h*h

    def coeff(R,Z):
        return R/np.sqrt(d.field(R,Z)[0])
    c = h*np.arange(1,n)
    ar,az = coeff(c[:,None],z),coeff(r,c[None,:])
    # The rod has finite meridional flux weight, unlike the regular conical axis.
    rod = abs(x-d.a)<d.b
    rod_face = np.zeros(n)
    rp = h/48
    rod_face[rod] = coeff(rp,x[rod])
    mid = coeff(r,0.)[:,0]
    nr = np.sqrt(d.field(box,z)[0][0])
    nz = np.sqrt(d.field(r,box)[0][:,0])
    outer_r,outer_z = 2*box/nr,2*x/nz

    diag = np.zeros_like(P)
    diag[:-1,:]+=ar
    diag[1:,:]+=ar
    diag[:,:-1]+=az
    diag[:,1:]+=az
    diag[-1,:]+=outer_r
    diag[:,-1]+=outer_z
    diag[0,:]+=rod_face
    diag[:,0]+=mid

    def lap(a):
        y = np.zeros_like(a)
        dr = ar*(a[:,:-1,:]-a[:,1:,:])
        dz = az*(a[:,:,:-1]-a[:,:,1:])
        y[:,:-1,:]+=dr
        y[:,1:,:]-=dr
        y[:,:,:-1]+=dz
        y[:,:,1:]-=dz
        y[:,-1,:]+=outer_r*a[:,-1,:]
        y[:,:,-1]+=outer_z*a[:,:,-1]
        # North/south cells share z=0. Rod faces instead share the image throat.
        for a_face,y_face,weight in ((a[:,:,0],y[:,:,0],mid),(a[:,0,:],y[:,0,:],rod_face)):
            jump=weight*(a_face[0]-a_face[1])
            y_face[0]+=jump
            y_face[1]-=jump
        return y

    q = ((r-1.2)**2+(z-d.a-1.3)**2)/.5**2
    shape = np.zeros_like(q)
    shape[q<1] = np.exp(-1/(1-q[q<1]))
    weight = volume*shape
    # One source on the quotient; the other cover source lives on the other sheet.
    S = np.stack((weight/np.sum(weight),np.zeros_like(weight)))
    linear,k = cg(lambda u:lap(u)+P*u,diag+P,S)
    u = mass*linear
    for j in range(1,8):
        v=1+u
        res=lap(u)+P*(v-v**-3)/4-mass*S/v
        if norm(res) <= 5e-10*mass*norm(S):
            break
        slope=P*(1+3*v**-4)/4+mass*S/v**2
        correction,_=cg(lambda w:lap(w)+slope*w,diag+slope,-res)
        u+=correction
        if np.min(1+u)<=0:
            raise ValueError("nonpositive conformal factor")
    else:
        raise ValueError("nonlinear constraint solve did not converge")

    def reaction(v):
        return (v-v**-3)/4

    def readout(field, source, finite=False):
        mark = (field[0,0,rod]+field[1,0,rod])/2
        # Oriented normal derivative at the two identified faces.
        flux = d.surface_gravity*rod_face[rod]*(field[0,0,rod]-field[1,0,rod])/h
        if finite:
            # H=4 psi^-3 d_n psi, averaged using the physical surface area.
            mean_h = 4*np.sum((1+mark)*flux)/np.sum((1+mark)**4)
        else:
            mean_h = 4*np.mean(flux)
        out=2*math.pi*(np.sum(nr*outer_r*field[:,-1,:])+np.sum(nz*outer_z*field[:,:,-1]))
        lapse_source=2*math.pi*np.sum(N*source)
        horizon=4*math.pi*h*np.sum(mark)
        sample=np.interp(1.2,x,[np.interp(d.a+1.3,x,row) for row in field[1]])
        return {"min_u":float(np.min(field)),"max_u":float(np.max(field)),
                "far_collar_u_sample":float(sample),
                "mean_marked_throat_u":float(np.mean(mark)),
                "mean_delta_H_north":float(mean_h),
                "mean_delta_H_south":float(-mean_h),
                "lapse_outer_flux":float(out),
                "lapse_rhs_plus_rod_flux":float(lapse_source+horizon),
                "lapse_balance_relative_error":float((out-lapse_source-horizon)/out)}

    v=1+u
    effective = mass*S/v+P*(u-reaction(v))
    mark = (u[0,0,rod]+u[1,0,rod])/2
    def density_change(bump):
        v2=v+bump
        # Define a second dust-at-rest density, not a prescribed time evolution.
        return bump*mass*S/v+v2*(lap(bump)+P*(reaction(v2)-reaction(v)))

    def compensation(bump):
        v2=v+bump
        change=density_change(bump)
        modified=mass*S+change
        if np.any(modified<0) or np.any((change!=0)&(S==0)):
            raise ValueError("compensation leaves the original positive reservoir")
        return {"max_abs_compact_delta_u":float(np.max(abs(bump))),
                     "min_proper_mass_cell_change":float(np.min(change)),
                     "max_proper_mass_cell_change":float(np.max(change)),
                     "total_proper_mass_change":float(np.sum(change)),
                     "min_density_cell_weight":float(np.min(modified[S>0])),
                     "max_seam_delta_u":float(np.max(abs(bump[:,0,:]))),
                     "max_outer_delta_u":float(max(np.max(abs(bump[:,-1,:])),np.max(abs(bump[:,:,-1])))),
                     "residual_relative":float(norm(lap(u+bump)+P*reaction(v2)-modified/v2)/norm(modified))}

    compensated = equal_mass = None
    amp = 1e-5*min(1,mass/.04)
    if h <= .15:
        compensated = compensation(amp*np.stack((np.maximum(0.,1-q*(.5/.22)**2)**4,np.zeros_like(q))))
    if h <= .1:
        def sub_bump(offset):
            q2=((r-1.2)**2+(z-d.a-offset)**2)/.16**2
            return amp*np.stack((np.maximum(0.,1-q2)**4,np.zeros_like(q2)))
        b1,b2=sub_bump(1.15),sub_bump(1.45)
        k2=bisect(lambda k:float(np.sum(density_change(b1-k*b2))),0.,2.)
        equal_mass = compensation(b1-k2*b2)
        equal_mass["second_bump_multiplier"] = k2
    return {"h":h,"box":box,"mass":mass,"seed":{"m":d.m,"a":d.a,"b":d.b,"alpha":d.alpha},
            "source_shape":"neutral dust at rest, one quotient collar and mandatory deck image",
            "linear":readout(linear,S),"nonlinear":readout(u,effective,True),
            "positive_reservoir_redistribution":compensated,
            "equal_rest_mass_reservoir_redistribution":equal_mass,
            "marked_throat_area_fraction":float(np.mean((1+mark)**4)-1),
            "newton_residual_relative":float(norm(res)/(mass*norm(S))),
            "linear_iterations":k,"newton_updates":j-1}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    data=[solve(h,box) for h,box in ((.3,12.),(.15,12.),(.1,12.),(.15,18.))]
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("Paired constraint: remote u={:.8g}, marked area +{:.8g}; no lapse or time advance result".format(
        data[2]["nonlinear"]["far_collar_u_sample"],data[2]["marked_throat_area_fraction"]))
