"""Export the exact incoming radial-chart collar and audit its linear local charges."""
import json
import math

import numpy as np

from run import here
from incoming_slice import lam, state, R, w, m0, primitive
from annular_2pm import bump_array
from ori_ltb import quadrature


def sample(radius, eps, n, angles, save=False):
    # Prior radial chart has z=Z/2 and Minkowski background at eps=0.
    # Pull the full first jet back to axes (T/2,x,y,Z/2).
    basis=np.eye(4)[:,[0,2,3,1]]*np.array([2.,1.,1.,2.])
    nodes, weights=quadrature(n)
    # Break quadrature at physical pulse landmarks on the stretched sphere.
    # z -> z-lambda(sqrt(a^2-z^2))*F0(s) is strictly increasing on its north half.
    def cut(s):
        l,r=0.,radius
        for _ in range(50):
            z=(l+r)/2
            rho=math.sqrt(radius*radius-z*z)
            if z<s+lam(rho,0,eps)[0]*primitive(s): l=z
            else: r=z
        return (l+r)/(2*radius)
    up=[cut(s) for s in (.17,.34,.5,.66,.83,1.)]
    cuts=(-1.,*[-v for v in reversed(up)],0.,*up,1.)
    coeff=0.
    momentum=np.zeros(3)
    max_change, max_k=0.,0.
    area, theta_product=0.,0.
    theta_bounds=[math.inf,-math.inf,math.inf,-math.inf]
    rows=[]
    for lo,hi in zip(cuts,cuts[1:]):
        for v,q in zip(lo+(hi-lo)*nodes,(hi-lo)*weights):
            for j in range(angles):
                angle=2*math.pi*j/angles
                radial=math.sqrt(1-v*v)
                nvec=np.array((radial*math.cos(angle),radial*math.sin(angle),v))
                x,y,z=radius*nvec
                a=state((0.,2*z,x,y),eps,1,True)
                assert not np.any(a["stress"]), "seed sphere not vacuum"
                g=basis.T@np.asarray(a["metric"])@basis
                D=np.einsum("ia,jb,kc,ijk->abc",basis,basis,basis,a["derivative"])
                inv=np.linalg.inv(g)
                assert inv[0,0]<0.
                gamma=g[1:,1:]
                alpha=(-inv[0,0])**(-.5)
                connection=.5*(D.transpose(2,0,1)+D.transpose(2,1,0)-D)
                K=-alpha*np.einsum("i,ijk->jk",inv[0],connection[:,1:,1:])
                dg=D[1:,1:,1:]
                gi=np.linalg.inv(gamma)
                sn=gi@nvec
                scale=math.sqrt(nvec@sn)
                tangent=gi-np.outer(sn,sn)/(scale*scale)
                spatial_christoffel_contraction=np.einsum("i,ijk->jk",sn,
                                                           connection[1:,1:,1:])
                H=float(np.sum(tangent*((np.eye(3)-np.outer(nvec,nvec))/radius
                                         -spatial_christoffel_contraction))/scale)
                trK=float(np.sum(tangent*K))
                out,inc=H-trK,-H-trK # l=n+s, k=n-s, with g(l,k)=-2
                theta_bounds=[min(theta_bounds[0],out),max(theta_bounds[1],out),
                              min(theta_bounds[2],inc),max(theta_bounds[3],inc)]
                if save:
                    rows.append(dict(point=[x,y,z],gamma=gamma.tolist(),K=K.tolist(),spatial_Dgamma=dg.tolist(),
                                     theta_out=out,theta_in=inc))
                weight=2*math.pi*radius*radius*q/angles
                dA=weight*math.sqrt(np.linalg.det(gamma))*scale
                area+=dA
                theta_product+=out*inc*dA
                jflux=np.einsum("jij->i",dg)-np.einsum("ijj->i",dg)
                coeff+=weight*(nvec@jflux)/(16*math.pi)
                P=K-np.sum(gi*K)*gamma
                momentum+=weight*(P@nvec)/(8*math.pi)
                max_change=max(max_change,float(np.max(abs(gamma-np.eye(3)))))
                max_k=max(max_k,float(np.max(abs(K))))
    return dict(radius=radius,eps=eps,z_quadrature_per_interval=n,angles=angles,
                euclidean_reference_E=coeff,euclidean_reference_P=momentum.tolist(),
                area=area,hawking_mass=math.sqrt(area/(4*math.pi))/2*(1+theta_product/(16*math.pi)),
                sampled_theta_out=theta_bounds[:2],sampled_theta_in=theta_bounds[2:],
                max_metric_variation=max_change,max_K=max_k),rows


if __name__=="__main__":
    q,wq=quadrature(128)
    e0=float(2*math.pi*m0*w*(wq@((R+w*q)*bump_array(q))))
    assert math.isclose(e0,1.2998620798870926,rel_tol=5e-12)
    flat,_=sample(8.,0.,8,12)
    assert abs(flat["area"]-256*math.pi)<1e-10 and abs(flat["hawking_mass"])<1e-12
    np.testing.assert_allclose(flat["sampled_theta_out"]+flat["sampled_theta_in"],
                               [.25,.25,-.25,-.25],atol=1e-12,rtol=0)
    rows=[]
    for r in (4.,8.):
        for eps in (.03,.015,.0075,.00375,1e-6):
            a,_=sample(r,eps,24,16)
            a["energy_per_eps"]=a["euclidean_reference_E"]/eps
            assert max(abs(p) for p in a["euclidean_reference_P"])<1e-12
            rows.append(a)
            print(f"r={r:g} eps={eps:g} E_ref/eps={a['energy_per_eps']:.12f} m_H={a['hawking_mass']:.12f} "
                  f"P_ref_inf={max(abs(p) for p in a['euclidean_reference_P']):.3e}")
        assert abs(a["energy_per_eps"]-2*e0)<5e-3
    b,data=sample(8.,.03,32,24,True)
    residual=abs(b["euclidean_reference_E"]-rows[5]["euclidean_reference_E"])
    print("radius=8 finite-amplitude quadrature difference:",residual)
    assert residual<5e-5 and abs(b["hawking_mass"]-rows[5]["hawking_mass"])<5e-5
    (here/"collar_grid.json").write_text(json.dumps(dict(b,points=data),allow_nan=False)+"\n",encoding="utf-8")
    (here/"collar_summary.json").write_text(json.dumps(dict(reference_energy_first_variation=2*e0,flat=flat,
        rows=rows,fine=b,fixed_sphere_quadrature_delta=residual,
        semantics="COORDINATE_REFERENCE_FLUX_NOT_NONLINEAR_NULL_GLUING_CHARGES"),indent=2,allow_nan=False)+"\n",
        encoding="utf-8")
