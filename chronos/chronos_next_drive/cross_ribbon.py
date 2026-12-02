"""Exact incident-data jets and same-clock echo for the finite-ribbon vacuum gap."""
from math import cosh, pi, sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyder, polyval

from fgm_precursor_gate import rk4

WIDTH, OFFSET, TRANSVERSE, TAPER = .01, .10, .006, .025
XQ, WQ = leggauss(96)
Q = (1+XQ)/2
NORM = (WQ/2) @ np.exp(-1/(Q*(1-Q)))


def envelope(q):
    if not 0.001 < q < 0.999:  # omitted tails round to zero in binary64
        return 0., 0., 0.
    a = 1/(q*(1-q))
    b = (2*q-1)*a*a
    f = np.exp(-a)/NORM
    return f, -b*f, f*(b*b-2*a*a-2*(2*q-1)**2*a**3)


def potential(alpha, order=44, width=WIDTH):
    """Real harmonic power series in dimensionless (Y+iZ) about the flat gap.

    Only the two far caps enter the coefficients after integrating by parts.
    This is the same transverse bump and taper profile as finite_gott.ribbon.
    """
    gy, wy = leggauss(max(12, order//2))
    gz, wz = leggauss(order)
    y = OFFSET/2+TRANSVERSE*gy[:, None]
    wy = wy*np.exp(-1/(1-gy*gy))
    wy /= wy.sum()
    s = (1+gz)/2
    low, up = np.exp(-1/s), np.exp(-1/(1-s))
    prime = -low*up/(low+up)**2*(1/s**2+1/(1-s)**2)  # derivative w.r.t. cap fraction
    z = .5-TAPER+TAPER*s
    weights = wy[:, None]*wz/2*prime
    w = (y+1j*z)/width
    coeff = [0., -(4*alpha/pi)*float(np.sum(weights*np.arctan2(z,y)))]
    for m in range(2,18):
        mp = w**(1-m)
        a = (2*alpha/pi)*np.sum(weights*(mp-np.conj(mp)))/(1j*m*(m-1))
        coeff.append(float(a.real))
    return np.array(coeff)


def bounds(alpha, radius, width=WIDTH):
    """Conservative continuum bounds for the exact incoming portion only."""
    if not (0 <= alpha <= 1.5 and 1.6 <= radius <= 2.6 and 0 < width <= WIDTH):
        raise ValueError("use the defined ribbon gap and amplitude range")
    # Symmetric f and |d_X Ψ|<=2α within the gap imply a(q)<=α/2 for q<=1.
    distance = OFFSET/2-TRANSVERSE-width*(radius+alpha/2)
    tail = .5-TAPER-width*radius
    hessian = 4*alpha*width/(pi*tail)
    peak = envelope(.5)[0]
    tmargin = 1-peak*hessian*radius**2
    jacobi = cosh(sqrt(peak*hessian/2))-1
    derivative_tail = (.5-TAPER)/width
    ratio = np.hypot(radius+alpha/2,radius)/derivative_tail
    series_hessian_tail = (4*alpha/(pi*derivative_tail))*ratio**16/(1-ratio)
    if not (distance>0 and tmargin>0 and jacobi<.5 and 1+jacobi<radius):
        raise ValueError("vacuum gap / initial spacelike / incoming optical certificate fails")
    return dict(source_distance_lower_L=distance, incident_min_minus_gtt=tmargin,
                incoming_jacobi_norm_error_upper=jacobi,
                incoming_hessian_norm_bound=hessian, series_hessian_tail=series_hessian_tail)


def jet_table(alpha, n, dx, steps, order=44, width=WIDTH):
    x = (np.arange(n)-n//2)*dx
    B = bounds(alpha,float(x[-1]),width)
    y,z = np.meshgrid(x,x)
    w = y+1j*z
    coeff = potential(alpha,order,width)
    d1,d2,d3 = (polyder(coeff,i) for i in (1,2,3))
    data = np.zeros((4*steps+1,n,n,10))
    move = np.zeros(2)
    tick = dx/16
    substep = tick/8
    def rhs(q,m):
        return np.array([m[1],.5*envelope(q)[0]*polyval(m[0],d1)])
    for i in range(1,4*steps+1):
        for j in range(8):
            move = rk4(rhs,((i-1)*8+j)*substep,move,substep)
        q = i*tick
        f, fq, fqq = envelope(q)
        if f == 0:
            continue
        a,v = move
        acc = rhs(q,move)[1]
        U = w+a
        c0,c1,c2,c3 = (polyval(a,c) for c in (coeff,d1,d2,d3))
        p,j,k = polyval(U,coeff),polyval(U,d1),polyval(U,d2)
        R = p.real-c0-y*c1
        Ra = j.real-c1-y*c2
        Raa = k.real-c2-y*c3
        data[i] = np.stack([
            f*R, fq*R+f*v*Ra, f*(j.real-c1), -f*j.imag,
            fqq*R+(2*fq*v+f*acc)*Ra+f*v*v*Raa,
            fq*(j.real-c1)+f*v*(k.real-c2), -fq*j.imag-f*v*k.imag,
            f*k.real, -f*k.imag, -f*k.real],axis=-1)
    if not np.isfinite(data).all() or abs(move[0])>alpha/2+1e-12:
        raise ArithmeticError("bad incident harmonic jets")
    return data, {**B,"recenter_shift_end":float(move[0]),"norm":float(NORM)}


def first_tidal_echo(alpha,width=WIDTH):
    """Leading term in width/L, for fixed α and the fixed scaled radar geometry."""
    def integral(a,b,fn):
        t = a+(b-a)*Q
        f = np.exp(-1/(t*(1-t)))/NORM
        return (b-a)/2 * (WQ @ (f*fn(t)))
    s,b,r,D = .12,.42,.72,.30
    mirror = 2*D*integral(0.,b,lambda t:b-t)
    signal = .5*(integral(s,b,lambda t:(t-s)**2)+integral(b,r,lambda t:(r-t)**2))
    return float(-2*potential(alpha,width=width)[2]*(mirror+signal))


def weights(grid, value):
    k = int(np.searchsorted(grid,value))-2
    k = min(max(k,0),len(grid)-4)
    x = (value-grid[k])/(grid[k+1]-grid[k])
    # Four consecutive uniform nodes, cubic values and first derivative.
    p = np.array([-(x-1)*(x-2)*(x-3)/6,x*(x-2)*(x-3)/2,
                  -x*(x-1)*(x-3)/2,x*(x-1)*(x-2)/6])
    d = np.array([-(3*x*x-12*x+11)/6,(3*x*x-10*x+6)/2,
                  -(3*x*x-8*x+3)/2,(3*x*x-6*x+2)/6])/(grid[k+1]-grid[k])
    return slice(k,k+4),p,d


def radar(times, positions, metric, step=.00125):
    """Same station, freely falling mirror, initialize/clocks in the flat gap."""
    times,positions,metric=map(np.asarray,(times,positions,metric))
    if (metric.shape!=(len(times),len(positions),3) or len(times)<4 or len(positions)<4 or
        any(g[1]<=g[0] or not np.allclose(np.diff(g),g[1]-g[0]) for g in (times,positions)) or
        times[0]!=0 or times[-1]<.75 or not np.isfinite(metric).all() or not 0<step<=.005):
        raise ValueError("incomplete ray plane")
    def read(t,z,derivatives=False):
        if not (0 <= t <= times[-1] and positions[0]<z<positions[-1]):
            raise ArithmeticError("ray left sampled 1+1 metric")
        i,p,pd=weights(times,t)
        j,q,qd=weights(positions,z)
        rows=metric[i,j,:]
        y=p@(rows.transpose(0,2,1)@q)
        if not derivatives:
            return y
        return y,np.stack([pd@(rows.transpose(0,2,1)@q),p@(rows.transpose(0,2,1)@qd)])
    def advance(t,y,f,event):
        while t+step<=times[-1]:
            v=rk4(f,t,y,step)
            if event(v)>=0:
                lo,hi=0.,step
                for _ in range(29):
                    m=(lo+hi)/2
                    if event(rk4(f,t,y,m))>=0:
                        hi=m
                    else:
                        lo=m
                return t+hi,rk4(f,t,y,hi)
            t,y=t+step,v
        raise ArithmeticError("no radar event in sampled domain")
    max_extent=0.
    def flow(direction):
        def rhs(t,y):
            nonlocal max_extent
            z,v,_,ray=y
            max_extent=max(max_extent,abs(z),abs(ray))
            a,d=read(t,z,True)
            # Christoffel contracted with (1,v), then change affine parameter to t.
            g=np.array([[a[0],a[1]],[a[1],a[2]]])
            D=np.array([[[row[0],row[1]],[row[1],row[2]]] for row in d])
            k=np.array([1.,v])
            l=np.einsum("a,b,cab->c",k,k,D.transpose(2,0,1))-.5*np.einsum("a,b,cab->c",k,k,D)
            time,space=np.linalg.solve(g,l)
            if k@g@k>=0 or read(t,0)[0]>=0:
                raise ArithmeticError("station or mirror not timelike")
            speed=0.
            if direction:
                g00,g01,g11=read(t,ray)
                if g11<=0 or g01*g01-g00*g11<=0:
                    raise ArithmeticError("invalid null root")
                speed=(-g01+direction*sqrt(g01*g01-g00*g11))/g11
            return np.array([v,time*v-space,sqrt(-read(t,0)[0]),speed])
        return rhs
    s,u=advance(0.,np.array([.30,0.,0.,0.]),flow(0),lambda a:a[2]-.12)
    b,v=advance(s,u,flow(1),lambda a:a[3]-a[0])
    r,w=advance(b,v,flow(-1),lambda a:-a[3])
    return dict(t_send=s,t_turn=b,t_receive=r,same_clock_elapsed=float(w[2]-u[2]),
                proper_send=float(u[2]),proper_receive=float(w[2]),mirror_z_at_turn=float(v[0]),
                sampled_max_axis_extent=float(max_extent),
                echo_minus_flat=float(w[2]-u[2]-.60))
