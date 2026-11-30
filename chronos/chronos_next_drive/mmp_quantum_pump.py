"""Fixed-geometry quantized pump and matched classical-pump comparator."""
from __future__ import annotations

from itertools import combinations_with_replacement, product
from math import comb, pi
import numpy as np

from mmp_squeezed_pump import (
    BOX, END, XB, WX, WT, MU, MX, G, QUARTIC, TD, CARRIER, X0, XM, WIDTH, bump, modes, shape,
)

CENTER = 1.52
EARLY = XB-WX-X0-.08
PULSE_END = XM+WIDTH-X0+TD


def kron(xs):
    ans = np.ones((1, 1))
    for x in xs:
        ans = np.kron(ans, x)
    return ans


def ladders(w, d):
    # Project exact polynomial matrix elements only after applying the powers.
    a = np.diag(np.sqrt(np.arange(1, d+4)), 1)
    return (a+a.T)/np.sqrt(2*w), 1j*(a.T-a)*np.sqrt(w/2)


def embed(i, mat, count, d):
    return kron([mat if j == i else np.eye(d) for j in range(count)])


def square(linear, d):
    small = [m[:d,:d] for m in linear]
    s = sum(embed(i, (m@m)[:d,:d], len(linear), d) for i,m in enumerate(linear))
    for i in range(len(linear)):
        for j in range(i):
            s += 2*kron([small[k] if k in (i,j) else np.eye(d) for k in range(len(linear))])
    return s


class Experiment:
    def __init__(self, ma=2, mx=2, da=4, dx=5, sites=79, coupling=1., quartic=QUARTIC):
        if not (39<=sites<=239 and 1<=ma<=sites and 1<=mx<=sites and
                0<=coupling<=1 and 0<=quartic<=QUARTIC):
            raise ValueError("outside the finite experiment")
        self.ma,self.mx,self.da,self.dx,self.sites = ma,mx,da,dx,sites
        self.quartic = quartic
        self.h = h = 2*BOX/(sites+1)
        self.x = x = -BOX+h*np.arange(1,sites+1)
        self.s2 = 1/np.cos(x)**2
        self.g = G*coupling*shape(x)
        w,u = modes(x,h,MU)
        v,z = modes(x,h,MX)
        self.w,self.u = w[:ma],u[:,:ma]/np.sqrt(h)
        self.v,self.z = v[:mx],z[:,:mx]/np.sqrt(h)
        self.j = j = np.flatnonzero(abs(x-XB)<WX)
        raw = bump((x[j]-XB)/WX)
        self.space = raw/raw.sum()/self.s2[j]
        self.ux = (self.u[j+1]-self.u[j-1])/(2*h)
        self.zx = (self.z[j+1]-self.z[j-1])/(2*h)

    def pulse(self,t):
        e = t-(self.x-X0)
        b = np.sin(pi*e/TD)
        mask = (e>0)&(e<TD)
        env = shape(self.x)*mask
        y,dy = b**4*np.cos(CARRIER*e),4*pi/TD*b**3*np.cos(pi*e/TD)*np.cos(CARRIER*e)-CARRIER*b**4*np.sin(CARRIER*e)
        return self.h*(env*y)@self.z, self.h*(env*dy)@self.z

    def weights(self, t, center):
        w = bump((t-center)/WT)
        return w/w.sum()

    def times(self, amplitude, steps, center):
        if not (np.isfinite(amplitude) and 100<=steps<=12000 and
                PULSE_END+WT<=center<=END-WT):
            raise ValueError("invalid pulse, time steps or post-drive detector window")
        return np.linspace(0,END,steps+1)

    def build(self):
        ma,mx,da,dx = self.ma,self.mx,self.da,self.dx
        if not (mx<=2 and da>=2 and da%2==0 and dx>=3 and
                dx**mx*sum(comb(ma+k-1,k) for k in range(0,da+1,2))<=1800):
            raise ValueError("quantum basis too large or invalid")
        # All even target states up to da. D†D uses the extra odd intermediate layer.
        def occupations(totals):
            for k in totals:
                for ix in combinations_with_replacement(range(ma),k):
                    yield tuple(np.bincount(ix,minlength=ma)) if k else (0,)*ma
        oa = list(occupations(range(0,da+1,2)))
        odd = {occ:j for j,occ in enumerate(occupations(range(1,da+2,2)))}
        aq = np.zeros((ma,len(odd),len(oa)))
        ap = np.zeros(aq.shape,complex)
        for i,oc in enumerate(oa):
            for k,w in enumerate(self.w):
                for d in (-1,1):
                    if oc[k]+d>=0:
                        nxt = list(oc)
                        nxt[k] += d
                        j = odd[tuple(nxt)]
                        f = np.sqrt(max(oc[k],nxt[k]))
                        aq[k,j,i] = f/np.sqrt(2*w)
                        ap[k,j,i] = d*1j*f*np.sqrt(w/2)
        oa = np.array(oa)
        ox = np.array(list(product(range(dx),repeat=mx)))
        xx = [ladders(w,dx) for w in self.v]
        sx = [x for x,_ in xx]
        xyz = [[np.linalg.matrix_power(x,k)[:dx,:dx] for k in range(5)] for x in sx]

        def xp(x,r):
            if mx==1:
                return x[0]**r*xyz[0][r]
            return sum(comb(r,k)*x[0]**k*x[1]**(r-k)*np.kron(xyz[0][k],xyz[1][r-k]) for k in range(r+1))

        s = len(oa)
        n = len(ox)
        eye = np.eye(s)
        hp = np.diag(ox@self.v)
        hi = np.zeros((n*s,n*s))
        for j in range(self.sites):
            hp += self.h*self.quartic/4*xp(self.z[j],4)
            gj = self.g[j]
            if gj:
                b = np.einsum('x,xij->ij',self.u[j],aq)
                a2 = b.T@b
                a2 -= a2[0,0]*eye
                x2 = 2*MU*gj*xp(self.z[j],1)+gj*gj*xp(self.z[j],2)
                hi += self.h/2*self.s2[j]*np.kron(x2,a2)
        h0 = hi+np.kron(hp,eye)+np.diag(np.tile(oa@self.w,n))
        energy,V = np.linalg.eigh(h0)
        self.ground_energy = float(energy[0])
        self.energy = energy-energy[0]

        def spatial(qp, f, fx, d):
            return sum(w*square([u*p-v*q for (q,p),u,v in zip(qp,f[j],fx[j])],d)
                       for j,w in enumerate(self.space))
        def a_square(u,ux):
            b = np.einsum('x,xij->ij',u,ap)-np.einsum('x,xij->ij',ux,aq)
            return b.conj().T@b
        a = sum(w*a_square(u,ux) for w,u,ux in zip(self.space,self.u[self.j],self.ux))
        x = spatial(xx,self.z[self.j],self.zx,dx)
        self.obs = [V.T@np.kron(np.eye(n),a)@V, V.T@np.kron(x,eye)@V]
        self.baseline = np.array([o[0,0].real for o in self.obs])
        self.baseline_free_subtracted = self.baseline-np.array([a[0,0].real,x[0,0].real])
        self.op_number = V.T@np.diag(np.repeat(ox.sum(axis=1),s))@V
        edge = (ox.max(axis=1)>=dx-2)[:,None] | (oa.sum(axis=1)==da)[None,:]
        self.edge = V[edge.ravel()]
        met = [np.linalg.eigh(a[1]) for a in xyz]
        force_axis = np.array([embed(k,np.diag(a[0]),mx,dx).diagonal().repeat(s) for k,a in enumerate(met)])
        self.force_axis = force_axis
        self.force_basis = kron([a[1] for a in met]+[eye]).T@V
        self.force = np.array([self.force_basis.T@(d[:,None]*self.force_basis) for d in force_axis])
        return self

    def quantum(self, amplitude, steps=900, center=CENTER):
        t = self.times(amplitude,steps,center)
        if not hasattr(self,"obs"):
            self.build()
        dt = t[1]
        wa,wl = self.weights(t,center),self.weights(t,1.88)
        psi = np.zeros((len(self.energy),3),complex)
        psi[0,0] = 1.
        # Propagate U(t)(A_s^acc |ground>) as well as the state, preserving all cross terms.
        phase = np.exp(-.5j*dt*self.energy)[:,None]
        work = leak = max_delta = max_abs = error = early = 0.
        late = np.zeros(2)
        n0 = self.op_number[0,0]
        for k,tk in enumerate(t):
            a = psi[:,0]
            if wa[k] or wl[k] or tk<EARLY:
                acts = np.array([o@a-ref*a for o,ref in zip(self.obs,self.baseline)]).T
                if wa[k]:
                    psi[:,1:] += wa[k]*acts
                if wl[k] or tk<EARLY:
                    slopes = (a.conj()@acts).real
                    late += wl[k]*slopes
                    if tk<EARLY:
                        early = max(early,float(abs(slopes.sum())))
            leak = max(leak,float(np.linalg.norm(self.edge@a)**2))
            num = float(np.vdot(a,self.op_number@a).real)
            max_delta = max(max_delta,num-n0)
            max_abs = max(max_abs,num)
            j,_ = self.pulse(tk)
            eint = np.sum(abs(a)**2*self.energy)
            if np.any(j):
                eint -= amplitude*float(np.real([np.vdot(a,m@a) for m in self.force])@j)
            error = max(error,abs(eint-work))
            if k==steps:
                break
            j,jd = self.pulse(tk+dt/2)
            psi = self.force_basis@(phase*psi)
            weight = abs(psi[:,0])**2
            work -= (amplitude*dt)*float(jd@(self.force_axis@weight))
            psi *= np.exp(1j*dt*amplitude*(j@self.force_axis))[:,None]
            psi = phase*(self.force_basis.T@psi)

        state,rv = psi[:,0],psi[:,1:]
        mean = (state.conj()@rv).real
        vec = rv-state[:,None]*mean
        cov = (vec.conj().T@vec).real
        return dict(mean=mean.tolist(),total=float(mean.sum()),later_total=float(late.sum()),
                    bare_vacuum_subtracted_total=float(sum(mean+self.baseline_free_subtracted)),
                    covariance=cov.tolist(),total_sd=float(np.linalg.norm(vec.sum(axis=1))),work=work,
                    work_error=error,final_static_excitation=float(np.sum(abs(state)**2*self.energy)),
                    excited_probability=float(np.sum(abs(state[1:])**2)),
                    gap=float(self.energy[1]),
                    max_edge_probability=leak,observable_edge_fraction=float(np.linalg.norm(self.edge@vec)**2/np.linalg.norm(vec)**2),
                    ground_free_pump_number=float(n0),
                    peak_free_pump_number=max_abs,peak_excess_free_pump_number=max_delta,
                    early_change=early,norm_error=float(abs(np.vdot(state,state)-1)))

    def classical(self, amplitude, steps=900, center=CENTER):
        t = self.times(amplitude,steps,center)
        dt = t[1]
        w,u,v,z,g,h,s2 = self.w,self.u,self.v,self.z,self.g,self.h,self.s2
        q = np.diag(1/np.sqrt(2*w)).astype(complex)
        p = np.diag(-1j*np.sqrt(w/2))
        X,P = np.zeros(self.mx),np.zeros(self.mx)
        u0 = np.sum(abs(u@q)**2,axis=1)
        op0 = np.sum(abs(u[self.j]@p-self.ux@q)**2,axis=1)
        wc,ws = np.cos(.5*dt*w)[:,None],np.sin(.5*dt*w)[:,None]
        vc,vs = np.cos(.5*dt*v),np.sin(.5*dt*v)

        def drift(q,p,X,P):
            return (wc*q+ws*p/w[:,None], wc*p-ws*w[:,None]*q,
                    vc*X+vs*P/v, vc*P-vs*v*X)

        hist = np.empty((len(t),2))
        occupation,work,err = 0.,0.,0.
        for k,tk in enumerate(t):
            a = np.sum(abs(u[self.j]@p-self.ux@q)**2,axis=1)-op0
            x = (z[self.j]@P-self.zx@X)**2
            hist[k] = self.space@a,self.space@x
            occupation = max(occupation,float(.5*np.sum(P**2/v+v*X**2)))
            xo = z@X
            dv = s2*g*xo*(2*MU+g*xo)
            aa = np.sum(abs(u@q)**2,axis=1)-u0
            target = .5*(np.sum(abs(p)**2+(w[:,None]*abs(q))**2)-sum(w)+h*float(dv@aa))
            jp,_ = self.pulse(tk)
            energy = target+.5*float(sum(P**2+(v*X)**2))+h*self.quartic/4*float(sum(xo**4))-amplitude*float(jp@X)
            err = max(err,abs(work-energy))
            if k==steps:
                break
            q,p,X,P = drift(q,p,X,P)
            xo = z@X
            aq = u@q
            dv = s2*g*xo*(2*MU+g*xo)
            p -= dt*h*u.T@(dv[:,None]*aq)
            j,jd = self.pulse(tk+dt/2)
            force = h*z.T@(s2*g*(MU+g*xo)*(np.sum(abs(aq)**2,axis=1)-u0)+self.quartic*xo**3)
            P += dt*(amplitude*j-force)
            work -= dt*amplitude*float(jd@X)
            q,p,X,P = drift(q,p,X,P)
        mean = self.weights(t,center)@hist
        return dict(mean=mean.tolist(),total=float(sum(mean)),later_total=float(sum(self.weights(t,1.88)@hist)),
                    peak_free_pump_number=occupation,work=work,work_error=err,
                    early_change=float(np.max(abs(hist[t<EARLY].sum(axis=1)))))
