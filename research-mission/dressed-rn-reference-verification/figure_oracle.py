"""Recover finite intervals from author-supplied PDF vector centerlines, not raw RSET data."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pymupdf

ROOT=Path(__file__).resolve().parent
SOURCE="https://arxiv.org/src/2409.04528v2"


def panel(file, ix, vx, iy, vy, curves):
    """Tick IDs refer to actual PDF stroked major ticks, labels verified against author PDF."""
    path=ROOT/file
    p=pymupdf.open(path)[0]
    ds=p.get_drawings()
    def transform(ids, values, dim):
        pos=np.array([ds[i]["rect"][dim] for i in ids])
        a=(values[-1]-values[0])/(pos[-1]-pos[0])
        c=values[0]-a*pos[0]
        residual=float(np.max(abs(a*pos+c-values)))
        assert residual < .0002*(values[-1]-values[0])
        return a,c,dict(pdf_ticks=pos.tolist(),values=list(values),scale=a,offset=c,
                        max_tick_residual=residual)
    ax,bx,mx=transform(ix,np.array(vx,dtype=float),0)
    ay,by,my=transform(iy,np.array(vy,dtype=float),1)
    results={}
    coords={}
    for name,index,dash in curves:
        d=ds[index]; it=d["items"]
        assert len(it)>20 and (d["dashes"]!="[] 0")==dash
        assert all(v[0]=="l" and (i==0 or it[i-1][2]==v[1]) for i,v in enumerate(it))
        points=np.array([it[0][1]]+[v[2] for v in it])*[ax,ay]+[bx,by]
        assert np.all(np.diff(points[:,0])>0)
        coords[name]=points
        results[name]=dict(centerline=points.tolist(),stroke_rgb=d["color"],path_index=index,
                           half_stroke_in_ordinate=abs(ay*d["width"]/2),
                           max_z_node_spacing=float(np.max(np.diff(points[:,0]))))
    return coords,dict(asset=file,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                       x=mx,y=my,curves=results)


def section(c,a,b):
    assert c[0,0]-3e-7<=a<b<=c[-1,0]+3e-7
    mid=c[(c[:,0]>a)&(c[:,0]<b),0]
    x=np.r_[a,mid,b]
    return x,np.interp(x,*c.T)


def integrate(c,a,b,power):
    x,y=section(c,a,b)
    stat=0.
    # Simpson is exact on each segment for z^2 times a linear ordinate.
    for u,v,P,Q in zip(x,x[1:],y,y[1:]):
        stat+=(v-u)/6*(u**power*P+2*((u+v)/2)**power*(P+Q)+v**power*Q)
    return float(stat)


def anderson(cv,mc,regularity):
    """Rotated vector pages: PDF y codes physical radius; PDF x codes scaled stress."""
    path=ROOT/"Anderson_Hiscock_Loranz_1995.pdf"
    doc=pymupdf.open(path)
    norm=90*8**4*math.pi**2
    out={}
    all_curves={}
    for page,tag in ((10,"C"),(11,"D"),(12,"FC"),(13,"FD")):
        drawings=doc[page].get_drawings()
        if page<=11:
            lo,hi=55,len(drawings)
            x0,x2=[drawings[i]["rect"].y0 for i in (0,16)]
            y0,y1=[drawings[i]["rect"].x0 for i in ((22,26) if tag=="C" else (26,30))]
            xmin,xmax,ymin,ymax=1.,3.,0.,50. if tag=="C" else 500.
        else:
            # Fig 3: keep only the numerical middle curve, exclude analytic and 2D.
            lo,hi=(63,181) if tag=="FC" else (45,len(drawings))
            x0,x2=[drawings[i]["rect"].y0 for i in ((0,20) if tag=="FC" else (0,10))]
            y0,y1=[drawings[i]["rect"].x0 for i in ((30,38) if tag=="FC" else (11,19))]
            xmin,xmax,ymin,ymax=1.,1.1,0. if tag=="FC" else 50000.,100000. if tag=="FC" else 250000.
        groups=[]
        for dr in drawings[lo:hi]:
            if dr["width"]<1.4 or len(dr["items"])!=1 or dr["items"][0][0]!="l":
                continue
            _,a,b=dr["items"][0]
            if not groups or groups[-1][-1]!=a: groups.append([a])
            groups[-1].append(b)
        assert len(groups)==(3 if page<=11 else 1)
        parsed=[]
        for pts in groups:
            pdf=np.array(pts)
            z=xmin+(pdf[:,1]-x0)*(xmax-xmin)/(x2-x0)
            value=(ymin+(pdf[:,0]-y0)*(ymax-ymin)/(y1-y0))/norm
            # Quantization in the old PDF maps two close radii to the same x;
            # retain the last ordinate at the repeated radius.
            assert np.all(np.diff(z)>-1e-9)
            keep=np.r_[np.diff(z)>1e-9,True]
            parsed.append(np.c_[z[keep],value[keep]])
        if page<=11:
            # Authors specify top-to-bottom component ordering at r=2M.
            parsed.sort(key=lambda c:-np.interp(2,*c.T))
            keys=("tt","rr","angular") if tag=="C" else ("angular","tt","rr")
        else:
            keys=("regularity",)
        c=dict(zip(keys,parsed))
        all_curves[tag]=c
        out[tag]=dict(page=page+1,pdf_y_ticks=[x0,x2],radius_ticks=[xmin,xmax],
                      pdf_x_ticks=[y0,y1],scaled_stress_ticks=[ymin,ymax],norm=norm,
                      curves={k:v.tolist() for k,v in c.items()},
                      half_stroke_ordinate=.8*abs((ymax-ymin)/(y1-y0))/norm)
    mu=lambda k: -4*math.pi*integrate(all_curves[k]["tt"],1,2,2)
    oldC,oldD=mu("C"),mu("D")
    # A predeclared local scheme conversion diagnostic, not a fit or proof
    # that the complete finite gravitational couplings have been matched.
    coeff=(math.log(2)-np.euler_gamma)/(120*math.pi**2)
    dm=-12*math.pi*coeff/60
    z=1.006
    fc,fd=[np.interp(z,*all_curves[k]["regularity"].T) for k in ("FC","FD")]
    return dict(source="https://arxiv.org/pdf/gr-qc/9504019",asset=path.name,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest(),panels=out,
                assumptions="Figs 1/2 have conformal C and nonconformal D; minimal combination C-D/6. Figs 3/4 give (rr-tt)/f directly; no F data at z=1. Original source acknowledges finite renormalization ambiguity.",
                inner_mu_C=oldC,inner_mu_D=oldD,inner_mu_minimal=oldC-oldD/6,
                scheme_test=dict(coefficient=float(coeff),tensor="Delta T^a_b = coefficient * f / z^6 * diag(3,1,-2,-2)",
                    suggested_mass_moment_shift=dm,
                    corrected_C_minus_Fig2=(oldC+dm)+4*math.pi*integrate(cv["tt"],1,2,2),
                    corrected_minimal_minus_Fig7=(oldC-oldD/6+dm)-.75*np.interp(2,*mc.T)),
                at_z1p006=dict(F_conformal=fc,F_D=fd,F_minimal=fc-fd/6,
                    shifted_F_minimal=fc-fd/6-2*coeff/z**6,Fig4_2025_F_minimal=np.interp(z,*regularity.T)))


def main():
    cv,con=panel("RSETm0xi1o6.pdf",range(7,33,5),range(1,7),range(36,57,5),
                 np.arange(-1,4)*1e-5,[("rr",1,False),("tt",2,False),("angular",3,False)])
    m,mass=panel("PerturbSolFinal.pdf",range(9,30,5),range(1,6),[33,38,43,48],
                 [-.005,0,.005,.01],[("multiplicative_M",5,False),("R",6,False)])
    e,reg=panel("extremalm0.pdf",range(12,43,5),1+np.arange(2,9)*.001,
                [45,49,53,57,61],[-.4,-.2,0,.2,.4],[("total",3,False)])
    cp={}
    for a,b in ((1.,2.),(1.,5.),(1.,5.75),(1.,6.)):
        cp[f"{a:g}..{b:g}"]=dict(z2_Tt_integral=integrate(cv["tt"],a,b,2),
                             minus4pi_z2_Tt=-4*math.pi*integrate(cv["tt"],a,b,2))
    # The three independent curves obey the conformal trace anomaly on exact ERN.
    z=np.linspace(1,5.75,1201)
    trace=sum(f*np.interp(z,*cv[k].T) for k,f in (("tt",1),("rr",1),("angular",2)))
    anomaly=(48*z*z-96*z+52)/(2880*math.pi**2*z**8)
    max_trace_err=float(np.max(abs(trace-anomaly)))
    assert max_trace_err<1.5e-6
    mc,rc=m["multiplicative_M"],m["R"]
    def dm(z):
        return float((1-1/(2*z))*np.interp(z,*mc.T))
    def R(z):
        return float(np.interp(z,*rc.T))
    bins=[]
    for a,b in ((1.004,1.008),(1.01,1.1),(1.1,1.25),(1.25,1.5),(1.5,2),(2,3),(3,4),(4,5),(1.01,5)):
        x,y=section(rc,a,b)
        # 4pi int z^2 (Tr-Tt) dz = int z*f dR, f=(1-1/z)^2.
        F=x*x/2-2*x+np.log(x)
        delta=np.sum(np.diff(y)*np.diff(F)/np.diff(x))/(4*math.pi)
        tt=-(dm(b)-dm(a))/(4*math.pi)
        vol=(b**3-a**3)/3
        bins.append(dict(z=[a,b],mass_moment=dm(b)-dm(a),radial_lapse_moment=R(b)-R(a),
                         z2_mean_Tt=tt/vol,z2_mean_Tr=(tt+delta)/vol))
    a,b=1.004,1.008
    pred=4*math.pi*integrate(e["total"],a,b,1)
    dup=R(b)-R(a)
    check=dict(z=[a,b],delta_R_fig7=dup,delta_R_fig4_via_lapse_equation=pred,
               ratio=dup/pred,fig4_half_stroke_propagated=4*math.pi*(b*b-a*a)/2*
               reg["curves"]["total"]["half_stroke_in_ordinate"])
    assert .47<dup/pred<.53 and all(q["mass_moment"]<0 for q in bins)
    return dict(source=SOURCE,data_kind="source-figure vector centerlines; not author tabulated RSET; stroke widths are visual scales not statistical errors",
        convention="M=|Q|=1, z=r/M, mixed T^i_i in units hbar/M^4, massless renormalization length M. Fig7: C0=K0=0, psi=epsilon*R, delta m/(epsilon*M)=(1-1/(2z))*Mcal",
        figure2_conformal=con,figure4_minimal_regularity=reg,figure7_minimal_integrals=mass,
        independent_1995=anderson(cv,mc,e["total"]),
        conformal_mass_moments=cp,conformal_max_trace_residual_up_to_5p75=max_trace_err,
        conformal_inner_mass_moment_visual_scale=4*math.pi*7/3*con["curves"]["tt"]["half_stroke_in_ordinate"],
        minimal_integrals=dict(fig7_mass_1_to_5=dm(5)-dm(1),fig7_R_5_assuming_K0_zero=R(5),
                   fig7_Mcal_5=float(np.interp(5,*mc.T)),fig7_first_plotted_R_z=float(rc[0,0]),
                   bins=bins,near_horizon_crossfigure_check=check),
        limits=["Fig2 is conformal, not minimal; the three components are distinct here. Fig3 is massive.",
                "Fig4 shows total, numeric and analytic pieces of (Tr−Tt)/f; only the total green curve is retained. It starts near z=1.001, never at the horizon.",
                "Fig7 blue begins near z=1.00371. Using K0=0 to label R(5) uses the authors' stated integration constant, not plotted samples in the initial gap.",
                "Fig7 constrains mixed components by bin integrals; differentiation of plot vertices does not supply precise pointwise RSET. Curves end at 5, although authors state their solve extended to 5.75. Fig2 extends visually to 6, with authors' trusted data range ending at 5.75.",
                "Finite moments stop at their indicated radius; no completion to ADM mass or infinity-normalized lapse is measured."])


if __name__=="__main__":
    result=main()
    (ROOT/"figure-results.json").write_bytes((json.dumps(result,indent=2,allow_nan=False)+"\n").encode())
    print("finite minimal mass and lapse at z=5:", result["minimal_integrals"]["fig7_mass_1_to_5"],result["minimal_integrals"]["fig7_R_5_assuming_K0_zero"])
