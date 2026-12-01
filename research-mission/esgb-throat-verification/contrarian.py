import numpy as np
from esgb_throat import fields,mixing_identity,normal_system,solve_jet
def m(phi):
    f,V,Vp=-9/16,37/18,-202/75
    h=1+Vp*phi/(2*V)
    return f,0.,V*h*h,Vp*h
y=np.array([1.,1.,0.,1/3,-2/3,1/3])
dd=solve_jet(y,m)
res,fgh=fields(y,dd,m)
mix=mixing_identity(y,dd,m)
det=np.linalg.det(normal_system(y,m)[0])
np.testing.assert_allclose(dd,[-1/15,-16/25,0],atol=2e-14)
np.testing.assert_allclose(res,0,atol=2e-14)
np.testing.assert_allclose([*fgh,mix["z"],mix["bracket"],mix["rhs"],det],
                          [1.,.5,1.25,0.,-1.,1/36,-73/8],atol=2e-14)
print(f"Nonthroat jet: z={mix['z']:.12g}; z'={mix['rhs']:.12g}; L={mix['bracket']:.12g}; det={det:.12g}; max residual={np.max(abs(res)):.4g}")

# Normalize ALL KMS coefficients by 2 for the R action.
from esgb_throat import example
for f,expected in ((.2,.3216),(.3,-.5264),(.9,-12.7376)):
    y,m=example(f,.6)
    np.testing.assert_allclose(solve_jet(y,m)[:2],[.12,-.3712],atol=3e-14)
    r,N,_,_,v,u=y
    # r''=.12, N''=-.3712 and f''=(1-.58)/4 for both selected jets.
    q,wp,F,G,H=.12,.105,.58,.26,1.
    w=f*u
    D=4*w
    Dp=2*r*q+4*wp
    E=N*r*r
    Hp=-4*w*q/r
    Ep=v*r*r+2*E*Hp
    P1=(Ep*D-E*Dp)/(N*D*D)
    K=D*D*(2*P1-F)/(r**4*u*u)
    Delta=1-16*G*f*f/r**4
    assert abs(K-expected)<2e-12
    assert abs(K-(1-64*f*f*q/r**3-16*F*(f/r**2)**2))<2e-12
    print(f"linear f_phi={f}: 2P1-F={2*P1-F:+.10g}; K_eff={K:+.10g}; radial scalar c^2={Delta/K:.10g}")
