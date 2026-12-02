"""Leading magnetic BR dipole loads and physical angular cut projections."""
import math


def normal_load(rho,s,a=1.):
    """Proper-outward DtN on +/-atan(rho), for real unilateral Laplace s>=0."""
    if not all(map(math.isfinite,(rho,s,a))) or rho<=0 or a<=0 or s<0:
        raise ValueError('finite rho,a>0 and s>=0 required')
    x=math.atan(rho); t=1+rho*rho; E=1+3*rho*rho
    if s==0:
        O=x*E+3*rho
        off=-2/(E*O)
        diag=6*rho*t/E-off
    else:
        p=E+s*s; q=3*s*rho
        log_h=math.log1p(-2*q/(p+q))-2*s*x
        den=-math.expm1(2*log_h)
        W=2*s*(s*s+1)*(s*s+4)
        off=-W*math.exp(-2*s*x)/((p+q)**2*den)
        ap=s+(6*rho+3*s)*t/(p+q)
        diag=ap+W*math.exp(2*log_h)/((p+q)*(p-q)*den)
    h=a*math.sqrt(t)
    return diag/h,off/h


def cut_coefficients(r,m,q,a):
    """Robin coefficient gamma and recoil coefficient p (proper-normal gauge)."""
    if not all(map(math.isfinite,(r,m,q,a))) or min(r,m,a)<=0:
        raise ValueError('require finite radius, mass, charge and BR scale')
    if a!=abs(q):
        raise ValueError('magnetic BR background requires a=|Q|')
    f=((r-abs(q))/r)**2-2*(m-abs(q))/r
    if f<=0:
        raise ValueError('RN reference cut is not timelike')
    root=math.sqrt(f)
    gamma=(3*m-r-2*q*q/r)/(a*a*root)
    p=(1+2*q*q/r**2)/root
    return root,gamma,p


def cut_pair(r,m,q,a,A,zeta):
    """beta=b/Q and outward derivative demanded by the chosen RN graph."""
    _,gamma,p=cut_coefficients(r,m,q,a)
    beta=a*a*zeta/r**3
    return beta,gamma*beta-p*A


def robin_transfer(rho,s,gamma,a=1.):
    """Pair of boundary traces for a unit proper-normal source on the left."""
    diag,off=normal_load(rho,s,a)
    h=diag-gamma
    if h<=abs(off):
        raise ValueError('nonpositive effective Robin stiffness at this frequency')
    det=(h+off)*(h-off)
    return h/det,-off/det
