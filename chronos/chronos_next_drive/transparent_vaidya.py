"""Einstein-Maxwell two-ended thin shell with a transmitted neutral Vaidya pulse."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_precursor_gate import hermite, rk4
from fkz_finite_core import quad
from shell_front import bisect

Q, R0, ETA = .99999, 1.15, .85
STATION, RELAY = 1.8, 1.5
ON, OFF, END = 8., 18., 24.
PULSE = .0006


def f(m, r):
    # M=1; avoid subtracting two O(1) terms in the near-extremal region.
    return ((r-1)**2 - (1-Q**2) - 2*(m-1)*r)/r**2


def incoming(v, mass):
    x = min(1., max(0., (v-ON)/(OFF-ON)))
    return 1+mass*x**3*(10+x*(-15+6*x)), mass*30*x*x*(1-x)**2/(OFF-ON)


def equilibrium(r=R0, eta=ETA):
    beta = math.sqrt(f(1.,r))
    fr = 2*(1-Q*Q/r)/r**2
    frr = -4/r**3+6*Q*Q/r**4
    sigma = -beta/(2*math.pi*r)
    p = (fr/(2*beta)+beta/r)/(4*math.pi)
    vpp = frr-fr**2/(2*beta**2)+(1+2*eta)*(fr/r-2*beta**2/r**2)
    return sigma,p,vpp


def fixed_radius(delta, r=R0):
    """Exact mass map at prescribed R, not a solution with the barotropic p."""
    beta = math.sqrt(f(1.,r))
    if not 0 <= delta < r*beta**2/2:
        raise ValueError("fixed-radius interface ceases to be timelike at f_A=0")
    a = math.sqrt(beta**2-2*delta/r)
    shift = (2*delta/r)/(beta+a)
    return 1-delta-r*shift**2, a/(beta+shift)


def evolve(mass=PULSE, n=2400, eta=ETA, *, profile=None, duration=END):
    """Use a supplied (m_A, dm_A/dv) only as a signed null-dust comparator."""
    if not (math.isfinite(mass) and mass >= 0 and n >= 400 and 0 <= eta <= 1
            and math.isfinite(duration) and duration > 0):
        raise ValueError("invalid pulse, steps, pressure slope, or duration")
    source=(lambda v:incoming(v,mass)) if profile is None else profile
    if tuple(source(0.))!=(1.,0.):
        raise ValueError("source must match the identical static past at v=0")
    sigma0,p0,_ = equilibrium(eta=eta)
    beta0 = math.sqrt(f(1.,R0))
    y0 = np.array([R0,0.,0.,0.,1.,4*math.pi*R0**2*sigma0])

    def local(y):
        r,w,v,u,mb,e = map(float,y)
        ma,mp = source(v)
        if not (math.isfinite(ma) and math.isfinite(mp)):
            raise ValueError("invalid supplied mass profile")
        fa,fb = f(ma,r),f(mb,r)
        if not (0 < r < min(STATION,RELAY) and min(w*w+fa,w*w+fb)>0):
            raise ValueError("no regular shell branch at RK stage")
        a,b = math.sqrt(w*w+fa),math.sqrt(w*w+fb)
        if not (a>w and b>-w):
            raise ValueError("chosen EF charts end on the moving branch")
        dv,du = 1/(a-w),1/(b+w)
        power = mp*dv**2
        sigma = -(a+b)/(4*math.pi*r)
        p = p0+eta*(sigma-sigma0)
        ca,cb = ((m-Q*Q/r)/r**2+power/r for m in (ma,mb))
        acc = (8*math.pi*p-(a+b)/r-ca/a-cb/b)/(1/a+1/b)
        ka,kb = (acc+ca)/a,(acc+cb)/b
        return a,b,dv,du,power,p,acc,ka,kb,fa,fb

    def rhs(s,y):
        r,w,_,_,_,_ = y
        _,_,dv,du,power,p,acc,*_ = local(y)
        return np.array([w,acc,dv,du,-power/du,-8*math.pi*r*p*w])

    def margin(z):
        return min(f(source(float(z[2]))[0],z[0]), f(z[4],z[0]))

    grid = [0.]
    rows = [y0]
    event = None
    for t in np.linspace(0,duration,n+1)[1:]:
        s,y = grid[-1],rows[-1]
        h = t-s
        nxt = rk4(rhs,s,y,h)
        if margin(nxt) <= 0:
            h = bisect(lambda h:margin(rk4(rhs,s,y,h)),0,h)
            nxt = rk4(rhs,s,y,h)
            event = {"s":float(s+h),"radius":float(nxt[0]),"radial_speed":float(nxt[1]),
                     "f_a":float(f(source(float(nxt[2]))[0],nxt[0])),
                     "f_b":float(f(nxt[4],nxt[0]))}
        rows.append(nxt)
        grid.append(s+h)
        if event:
            break
    grid = np.asarray(grid)
    rows = np.asarray(rows)
    slopes = np.asarray([rhs(s,y) for s,y in zip(grid,rows)])

    def at(s):
        if s < 0:
            return np.array([R0,0.,s/beta0,s/beta0,1.,y0[-1]])
        return hermite(grid,rows,slopes,s)[0]

    def invert(x, axis):
        return beta0*x if x <= 0 else bisect(lambda s:at(s)[axis]-x,0,grid[-1])

    def mb(u):
        return 1. if u < 0 else float(hermite(rows[:,3],rows[:,4],slopes[:,4]/slopes[:,3],u)[0])

    def radius(u):
        return R0 if u < 0 else float(hermite(rows[:,3],rows[:,0],slopes[:,0]/slopes[:,3],u)[0])

    checks = [local(y) for y in rows]
    energy_res = [abs(y[-1]+y[0]*(a+b)) for y,(a,b,*_) in zip(rows,checks)]
    # Equal normal pressures require S^{ab} avg(K_ab)=0 at this junction.
    normal_res = [abs((a+b)*(ka-kb)/(8*math.pi*r)+p*(a-b)/r)
                  for (r,*_),(a,b,_,_,_,p,_,ka,kb,_,_) in zip(rows,checks)]
    return {"at":at,"invert":invert,"mb":mb,"radius":radius,"ma":lambda v:source(v)[0],
            "trajectory":lambda:(grid.copy(),rows.copy()),"local":local,"rhs":rhs,
            "first_marginal_seam_event":event,
            "max_v":float(rows[-1,2]),"max_u":float(rows[-1,3]),"mass_b_final":float(rows[-1,4]),
            "minimum_radius":float(min(rows[:,0])),
            "min_f_a_at_seam":min(x[-2] for x in checks),
            "min_f_b_at_seam":min(x[-1] for x in checks),
            "max_energy_residual":max(energy_res),"max_normal_residual":max(normal_res)}


def meet(flow, x, r, difference, limit, h):
    start = difference(x,r)
    while x < limit:
        k = min(h,limit-x)
        z = rk4(flow,x,r,k)
        if start*difference(x+k,z) <= 0:
            d = bisect(lambda s:difference(x+s,rk4(flow,x,r,s)),0,k)
            return x+d
        x,r = x+k,z
    raise ValueError("null ray does not intersect within the model domain")


def echo(d, v, h=.06):
    """From A to a passive relay at B and back through the seam to A."""
    a, inv = d["at"],d["invert"]
    s1 = inv(v,2)
    u1 = float(a(s1)[3])
    u2 = meet(lambda x,r:-f(d["mb"](x),r)/2, u1, RELAY,
              lambda x,r:r-d["radius"](x),d["max_u"],h)
    s2 = inv(u2,3)
    r2,_,v2,*_ = a(s2)
    arrive = meet(lambda x,r:f(d["ma"](x),r)/2, v2, r2,
                  lambda x,r:r-STATION, d["max_v"],h)
    elapsed = quad(lambda x:math.sqrt(f(d["ma"](x),STATION)),v,arrive,
                   tuple(x for x in (ON,OFF) if v < x < arrive))
    return {"v_send":v,"s_inward_cross":s1,"s_return_cross":s2,
            "v_received":arrive,"elapsed_station_proper":elapsed}


def run(mass=PULSE, n=2400):
    d = evolve(mass,n)
    control = math.sqrt(f(1.,STATION))*sum(2*quad(lambda r:1/f(1.,r),R0,z)
                                           for z in (STATION,RELAY))
    sigma,p,vpp = equilibrium()
    # shortcut: a marginal run stops at the first f=0; no echo is extrapolated.
    echoes = [] if d["first_marginal_seam_event"] else [echo(d,v) for v in (-150.,0.,8.,13.,18.,26.)]
    for row in echoes:
        row["excess_vs_undriven"] = row["elapsed_station_proper"]-control
    return {
        "status":"distributional Einstein-Maxwell comparator; two different ends; exotic throat",
        "parameters":{"Q_over_M":Q,"radius_over_M":R0,"pressure_slope":ETA,"pulse_mass_over_M":mass},
        "static":{"sigma_times_M":sigma,"p_times_M":p,"Vpp_times_M2":vpp,
                  "round_trip_proper_over_M":control},
        "driven":{k:v for k,v in d.items() if not callable(v)},
        "echoes":echoes,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--steps",type=int,default=2400)
    p.add_argument("--pulse-mass",type=float,default=PULSE)
    args = p.parse_args()
    data = run(args.pulse_mass,args.steps)
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    event = data["driven"]["first_marginal_seam_event"]
    if event:
        print("Stopped at first marginal seam sphere: s={s:.9f} M; echo not extrapolated".format(**event))
    else:
        print("Transparent pulse: final m_B={:.10f}, shortest sampled echo={:.9f} M; no earlier bit".format(
            data["driven"]["mass_b_final"],min(r["elapsed_station_proper"] for r in data["echoes"])))
