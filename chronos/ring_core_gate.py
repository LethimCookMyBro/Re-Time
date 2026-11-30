"""Necessary NEC gate for a smooth static cylindrical completion of a cone.

This is an Einstein-tensor diagnostic, not a matter model or a time machine.
All derivatives use proper radial distance. No ANEC or QEI is evaluated here.
"""
from __future__ import annotations
from dataclasses import dataclass
import argparse
import csv
import json
import math
from pathlib import Path

C = 299_792_458
G = 6.67430e-11
LINE_FACTOR = C**4 / (4 * G)
FKZ = "https://doi.org/10.1103/PhysRevD.108.024034"

@dataclass(frozen=True)
class Jet:
    value: float
    d1: float
    d2: float

@dataclass(frozen=True)
class Core:
    """Illustrative smooth profiles, NOT an independently specified matter source."""
    beta: float
    a0: float
    b0: float
    radius: float = 1.0

    def __post_init__(self):
        if not all(map(math.isfinite, (self.beta, self.a0, self.b0, self.radius))) or min(self.beta, self.radius) <= 0:
            raise ValueError("require positive beta/radius and finite parameters")
        if abs(self.a0) + abs(self.b0) > 32:
            raise ValueError("profile outside numerical range")

    def sample(self, r):
        R = self.radius
        if not 0 <= r <= R:
            raise ValueError("r outside the core")
        x = r / R
        q = 1 - x*x
        def warp(a):
            return Jet(a*q**3, -6*a*x*q*q/R, -6*a*q*(1-5*x*x)/R**2)
        b = self.beta - 1
        f = Jet(R*x*(1+b*x*x*(1+x*x*(-.6+x*x/7))),
                1 + b*(1-q**3), 6*b*x*q*q/R)
        return warp(self.a0), warp(self.b0), f

def null_ricci(a: Jet, b: Jet, f: Jet, axis_limit=None):
    """Independent diagonal frame contraction from the Ricci tensor."""
    if f.value == 0:
        if axis_limit is None:
            raise ValueError("need regular limiting null contraction at axis")
        return {"radial": axis_limit, "angular": axis_limit,
                "axial": 2*(a.d2-b.d2)}
    if f.value < 0:
        raise ValueError("circumferential radius must be positive")
    q = f.d1/f.value
    rt = a.d2 + a.d1*(a.d1 + b.d1 + q)
    rr = -a.d2 - a.d1*a.d1 - b.d2 - b.d1*b.d1 - f.d2/f.value
    rphi = -f.d2/f.value - q*(a.d1+b.d1)
    rz = -b.d2 - b.d1*(a.d1+b.d1+q)
    return {"radial": rt+rr, "angular": rt+rphi, "axial": rt+rz}

def boundary_fluxes(a: Jet, b: Jet, f: Jet):
    s = a.value+b.value
    return (math.exp(-s)*(f.d1+f.value*b.d1),
            math.exp(s)*(f.d1-f.value*a.d1))

def support_gate(x_edge: float, y_edge: float):
    """Boundary-only necessary screen. Nonpositive sides are not classified."""
    product = x_edge*y_edge
    if not all(map(math.isfinite,(x_edge,y_edge,product))):
        raise ValueError("non-finite boundary data")
    positive = min(x_edge,y_edge)>0
    return {"x_edge":x_edge,"y_edge":y_edge,"positive_boundary":positive,
            "product":product,
            "both_nec_forbidden":positive and product>1,
            "min_weighted_null_integral_upper":1-min(x_edge,y_edge),
            "note":"not excluded is not certification"}

def integrate(core, n):
    if not isinstance(n,int) or n<2 or n%2:
        raise ValueError("even Simpson interval count >=2 required")
    R=core.radius
    def row(i):
        a,b,f=core.sample(R*i/n)
        axis=a.d2-b.d2-6*(core.beta-1)/R**2
        k=null_ricci(a,b,f,axis)
        low=f.value*math.exp(-a.value-b.value)
        high=f.value*math.exp(a.value+b.value)
        w=1 if i in (0,n) else 4 if i%2 else 2
        return (w*low*k["radial"], w*high*k["angular"],w*2*low*b.d1*b.d1)
    nodes=list(map(row,range(n+1)))
    return [R/(3*n)*math.fsum(column) for column in zip(*nodes)]

def verify(core, n):
    a0,b0,f0=core.sample(0)
    a,b,f=core.sample(core.radius)
    x0,y0=boundary_fluxes(a0,b0,f0)
    xR,yR=boundary_fluxes(a,b,f)
    ir,ip,positive=integrate(core,n)
    err=[abs(ir+positive-(x0-xR)),abs(ip-(y0-yR))]
    return {"n":n,"radial_weighted":ir,"angular_weighted":ip,
            "radial_warp_penalty":positive,"identity_abs_error":err,
            "boundary":support_gate(xR,yR)}


def ring_tube_bound(ratio, boundary_flux_allowance=0.0):
    """Axisymmetric time-symmetric tube, circular boundary in exact unforced FKZ.
    
    Return an upper bound on kappa * int_D rho dA (dimensionless).
    An allowance is an absolute downward error bound on the combined boundary flux.
    """
    if not (math.isfinite(ratio) and 0 < ratio < 1):
        raise ValueError("require a smooth tube radius 0 < s/a < 1")
    if not (math.isfinite(boundary_flux_allowance) and boundary_flux_allowance >= 0):
        raise ValueError("require nonnegative absolute boundary-flux allowance")
    q=math.sqrt(1-ratio*ratio)
    # Stable as ratio -> 0: 1 - 1/q = -ratio^2/(q*(1+q)).
    normal_flux=-4*math.pi*ratio**2/(q*(1+q))
    kg=4*math.pi
    upper=2*math.pi-kg-normal_flux+boundary_flux_allowance
    return {"tube_over_ring_radius":ratio,"kg_integral":kg,
            "normal_log_axial_scale_flux":normal_flux,
            "integrated_density_upper":upper,
            "integrated_density_upper_J_per_m":upper*LINE_FACTOR/(2*math.pi),
            "nonnegative_density_excluded":upper<0}

def ring_normal_flux_quadrature(ratio,n):
    """Independent periodic trapezoid check, not a certified enclosure."""
    if not 0<ratio<1 or not isinstance(n,int) or n<2:
        raise ValueError("invalid ratio/mesh")
    f=[ratio*math.cos(4*math.pi*i/n) for i in range(n)]
    return 4*math.pi/n*math.fsum(x/(1+x) for x in f)


def run(output):
    controls=[("minkowski",Core(1,0,0)),("ordinary_deficit",Core(.7,0,0)),
              ("fkz_direct_smooth",Core(2,0,0)),
              ("fkz_both_warps",Core(2,.2,-.05)),
              ("fkz_high_blue",Core(2,.6,.6)),
              ("fkz_small_core",Core(2,.2,-.05,.01)),
              ("deficit_not_certificate",Core(.7,2,-.3))]
    rows=[]
    examples={}
    for id,core in controls:
        series=[verify(core,n) for n in (32,64,128,256,512,1024)]
        examples[id]={"profile":vars(core),"results":series}
        for e in series:
            rows.append({"case":id,"beta":core.beta,"radius":core.radius,"n":e["n"],
                         "radial_weighted":e["radial_weighted"],"angular_weighted":e["angular_weighted"],
                         "warp_penalty":e["radial_warp_penalty"],"max_identity_error":max(e["identity_abs_error"])})
    residual=max(max(e["results"][-1]["identity_abs_error"]) for e in examples.values())
    if residual>1e-7:
        raise ArithmeticError(f"identity check failed: {residual}")
    summary={"source":FKZ,"type":"conditional mathematical obstruction",
             "assumptions":["4D Einstein equations","smooth regular axis","static diagonal cylindrical core",
                            "same time/axis normalization at conical outer boundary"],
             "fkz_flat_ring_cone_slope":2,
             "fkz_required_upper_for_at_least_one_weighted_null_integral_J_per_m":-LINE_FACTOR,
             "max_identity_residual_finest":residual,"max_intervals":1024,
             "examples":examples,
             "finite_ring_time_symmetric_tube":{"critical_ratio":math.sqrt(5)/3,
                  "case_rows":[ring_tube_bound(q) for q in (.05,.1,.25,.5,.7,.75,.8,.9)],
                  "max_boundary_flux_error":max(abs(ring_tube_bound(q)["normal_log_axial_scale_flux"]-ring_normal_flux_quadrature(q,256)) for q in (.05,.1,.25,.5,.7,.8,.9))},
             "limits":["not ANEC along a null geodesic","not ADM mass","not coupled finite ring",
                       "not a quantum state or sufficient condition for general NEC","no chronology operation achieved"]}
    output.mkdir(parents=True,exist_ok=True)
    (output/"ring_core_gate.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    with (output/"ring_core_gate_mesh.csv").open("w",encoding="utf-8",newline="") as file:
        writer=csv.DictWriter(file,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"FKZ beta=2: joint radial+azimuthal NEC excluded in the stated core class.")
    print(f"Weighted null-source line bound: <= {-LINE_FACTOR:.6e} J/m in at least one direction.")
    print(f"Simpson identity check: {len(rows)} cases-mesh rows; max finest absolute residual {residual:.6e}.")
    return summary

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=Path(__file__).parent/"results")
    run(p.parse_args().output)

