"""Bare Euclidean DtN loads on a trace-shot wormhole (a=M=1); no RSET subtraction."""
import hashlib
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np
from trace_shoot import shoot

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"chronos"/"chronos_next_drive"))
from open_neck_vacuum import propagate


def cylinder_limit(q):
    # Global BR: start with the l=0 Dirichlet branch; (d/dX+l*tan X)
    # maps the recessive sec^2(X) mode at l-1 to that at l.
    D = q/np.tanh(math.pi*q/2) if q else 2/math.pi
    E = (q*q+1)/D
    return [D,E,(q*q+4)/E]


def sampled_cells(profile,eta,n,octaves):
    v = profile["v"]
    w = profile["w"]
    N0 = profile["N"][0]
    logN = np.log(profile["N"])
    scaled = profile["H"]*np.sqrt(profile["F"])-profile["fw"]/2
    scaled += np.divide(profile["R4"],6*w**3,out=np.zeros_like(w),where=w>0)
    # Match at R=2: uniform v in the regular collar and uniform log R thereafter.
    vm = math.asinh(math.sqrt(.5/(2*eta)))
    vi = (np.arange(n)+.5)*vm/n
    per = n//16
    logR = math.log(2)*(1+(np.arange(octaves*per)+.5)/per)
    wo = np.exp(-logR)
    vo = np.arcsinh(np.sqrt((1-wo)/(2*eta)))
    vv = np.r_[vi,vo]
    ww = np.r_[1-2*eta*np.sinh(vi)**2,wo]
    N = np.exp(np.interp(vv,v,logN))
    B = np.interp(vv,v,scaled)
    assert np.all(B>0)
    hd = vm/n/(N[:n]*np.interp(vi,v,profile["inv_yv"]))
    fo = np.interp(vo,v,profile["F"])
    ho = math.log(2)/per/(wo*N[n:]*np.sqrt(fo))
    # Work in X=N0*x, so P is the optical potential divided by N0^2.
    h = N0*np.r_[hd,ho]
    ell = np.arange(3)
    qs = np.array([0.,.25,1.,4.])
    P = (N/N0)[:,None,None]**2 * (
        (B*ww**3)[:,None,None]+ww[:,None,None]**2*(ell*(ell+1))[None,:,None])
    return np.sqrt(P+qs[None,None,:]**2),h,n,per


def endpoint(p,h,cells):
    neumann,dirichlet = np.zeros_like(p[0]),None
    for j in range(cells-1,-1,-1):
        neumann = propagate(neumann,p[j],h[j])
        dirichlet = propagate(dirichlet,p[j],h[j])
    assert np.all(neumann<=dirichlet+5e-14)
    return neumann,dirichlet


def run():
    ref = json.loads((HERE/"shoot-results.json").read_bytes())["runs"][4]
    assert ref["epsilon"]==math.pi/1000 and ref["steps"]==3200
    qs = [0.,.25,1.,4.]
    br = np.array([cylinder_limit(q) for q in qs]).T
    # Propagate a known Dirichlet constant-p interval without geometry or frequency sums.
    for p in [0.,.25,4.]:
        D=None
        for _ in range(32):
            D=propagate(D,p,math.pi/64)
        assert abs(float(D)-cylinder_limit(p)[0])<4e-14
    cutoffs = [4,8,12,16,20,24]  # actual R/a=2^cut; 2 is the outer-grid start
    hs=[]
    for n in (512,1024,2048,4096,8192):
        profile = shoot(ref['d'],ref['epsilon'],ref['eta'],8*n,save=True,profile=True)
        pp,hh,inn,per=sampled_cells(profile,ref['eta'],n,max(cutoffs)-1)
        cuts=[]
        for cut in cutoffs:
            low,high=endpoint(pp,hh,inn+(cut-1)*per)
            mid=(low+high)/2
            if cuts:
                assert np.min(low-np.array(cuts[-1]["lower"])) >= -1e-13
                assert np.max(high-np.array(cuts[-1]["upper"])) <= 1e-13
            cuts.append(dict(Rmax_over_a=2**cut,lower=low.tolist(),upper=high.tolist(),
                             max_width=float(np.max(high-low))))
        hs.append(dict(inner_cells=n,outer_cells_per_octave=per,profile_steps=8*n,
                       N0=float(profile['N'][0]),clock_mass_slip=float(profile['H'][-1]-1),
                       cutoffs=cuts,midpoint=mid.tolist()))
    changes=[float(np.max(abs(np.array(b["midpoint"])-np.array(a["midpoint"])))) for a,b in zip(hs,hs[1:])]
    assert all(x/y>3.5 for x,y in zip(changes,changes[1:]))
    assert max(r["cutoffs"][-1]["max_width"] for r in hs) < 1e-8
    assert changes[-1] < 6e-7
    last=np.array(hs[-1]["midpoint"])
    assert np.all(np.diff(last,axis=0)>0) and np.all(np.diff(last,axis=1)>0)
    assert abs(hs[-1]["N0"]-ref["normalized_N0"])<2e-14
    return dict(metric={k:ref[k] for k in ('d','epsilon','eta','normalized_N0','steps')},
                metric_file_SHA256=hashlib.sha256((HERE/"shoot-results.json").read_bytes()).hexdigest(),
                convention="u=R*phi_l; x=optical proper length increasing away from center. D=-u_x/(N0*u); q=zeta/N0; a=M=1. Row=l, column=q. Raw center 1D full-line Green kernel obeys N0*g=1/(2D) by reflection. No angular/frequency measure or renormalization.",
                ell=[0,1,2],q=qs,method="Positive midpoint piecewise-constant potential, exact single-cell Riccati transfer. Dirichlet/Neumann bracket the load at a fixed finite-grid cutoff; floating-point empirical mesh convergence is separate, not a continuum interval proof.",
                refinements=hs,successive_mesh_max_abs_changes=changes,
                finest_raw_scaled_full_line_green=(1/(2*last)).tolist(),
                BR_Dirichlet_reference=br.tolist(),
                finest_minus_BR_reference=(last-br).tolist(),
                limitation="12 unsummed radial loads; BR is an explicitly selected limiting reference, not proof of an inherited boundary condition. No Wick square, renormalized stress, throat NEC or chronology verified.")


if __name__=="__main__":
    data=run();out=HERE/"probe-results.json"
    out.write_bytes((json.dumps(data,indent=2,allow_nan=False)+"\n").encode())
    assert json.loads(out.read_bytes())==data
    for row in data["refinements"][-1]["midpoint"]:
        print(" ".join(f"{x:.9g}" for x in row))
    print("mesh deltas",data["successive_mesh_max_abs_changes"])
