/* CHRONOS browser + Node reference model, no network/dependencies. */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.Chronos = api;
})(globalThis, function () {
  'use strict';
  const EPS = 1e-8;
  const DEFAULT = Object.freeze({ v:.8, T:225, L:60, u:.8, throat:2, nullThroat:1,
    profile:'ideal', accel:.10, dwell:0, lapse:1, park:120, compactness:.4, radius:100, eta:.5 });
  const C = 299792458, G = 6.6743e-11;
  const deficit = v => v*v/(1+Math.sqrt(1-v*v));
  const rapid = v => v/Math.sqrt(1-v*v);
  function assert(ok, reason){ if(!ok) throw new RangeError(reason); }
  function closeClass(H){
    if(H>EPS) return 'closed';
    if(H<-EPS) return 'open';
    return 'equal';
  }
  function accelOffset(v,T,a){
    assert(Number.isFinite(v)&&v>=0&&v<1&&Number.isFinite(T)&&T>0&&Number.isFinite(a)&&a>=0,'Invalid acceleration profile');
    if(!a||!v) return {offset:0, peak:0, coast:T, ramp:0, displacement:0};
    const w = Math.min(rapid(v),a*T/4), ramp = w/a, coast=Math.max(0,T-4*ramp);
    const peak=w/Math.hypot(1,w);
    // Integrate dτ/dt=(1+w²)^(-1/2) on four equal ramps.
    // Series avoids loss from w-asinh(w) at very small w.
    const difference=w<.01 ? w**3*(1/6-3*w*w/40+5*w**4/112-35*w**6/1152) : w-Math.asinh(w);
    return { offset:4*difference/a+coast*deficit(peak), peak, coast, ramp,
      displacement:(2*(w*w/(Math.hypot(1,w)+1))/a+(coast/2)*peak) };
  }
  function route(overrides={}){
    const p={...DEFAULT,...overrides};
    assert(Object.keys(DEFAULT).filter(k=>k!=='profile').every(k=>Number.isFinite(p[k])), 'All numeric inputs must be finite');
    assert(p.v>=0&&p.v<1&&p.u>0&&p.u<1&&p.T>0&&p.L>0&&p.throat>=0&&p.nullThroat>=0&&p.nullThroat<=p.throat&&p.accel>=0&&p.dwell>=0&&p.park>=0&&p.lapse>0&&['ideal','bounded'].includes(p.profile),'Invalid physical parameter domain');
    // A is the mouth taken on the preparation excursion. A's raw clock lags B.
    const movement=p.profile==='bounded'?accelOffset(p.v,p.T,p.accel):{offset:p.T*deficit(p.v),peak:p.v,coast:p.T,ramp:0,displacement:p.v*p.T/2};
    const gravity=p.dwell*(1-p.lapse), offset=movement.offset+gravity;
    const exit=p.throat-offset, duration=p.L/p.u, arrival=exit+duration, H=-arrival;
    const nullExit=p.nullThroat-offset, nullArrival=nullExit+p.L, Hnull=-nullArrival;
    return {p, movement, gravity, offset, exit, duration, arrival, H, Hnull, nullExit, nullArrival,
      status:closeClass(H), nullStatus:closeClass(Hnull),
      parkedRoute:Math.min(0,exit,arrival)>=-p.park-EPS,
      parkedNull:Math.min(0,nullExit,nullArrival)>=-p.park-EPS,
      kinetic:1/Math.sqrt(1-movement.peak*movement.peak)-1, travelerProper:duration*Math.sqrt(1-p.u*p.u)};
  }
  function shell(x, a, eta){
    assert(Number.isFinite(x)&&x>=0&&x<.5&&Number.isFinite(a)&&a>0&&Number.isFinite(eta),'Thin-shell requires 0 ≤ M/a < 1/2, a > 0');
    const f=1-2*x;
    const sigmaA=-Math.sqrt(f)/(2*Math.PI);
    const pA=(1-x)/(4*Math.PI*Math.sqrt(f));
    const vppA2=-4*x-2*x*x/f+2*(1+2*eta)*(3*x-1);
    return {f,sigmaA,pA,tangentialA:sigmaA+pA,vppA2,sigmaSI:sigmaA*C**4/(G*a),
      tangentialNEC:sigmaA+pA>=-EPS, radialNEC:sigmaA>=0, wec:sigmaA>=0&&sigmaA+pA>=0,
      stable:vppA2>EPS, closureRange:eta>=0&&eta<=1, omega:vppA2>0?C/a*Math.sqrt(vppA2/2):null,
      staticOptical3a:2*a/C*(2+2*x*Math.log1p(2/f)), radialANECPerE:-1/(2*Math.PI*a)};
  }
  function threshold(v, p, nullBoundary=false){
    if(v<=0) return null;
    const cost=(nullBoundary?p.nullThroat+p.L:p.throat+p.L/p.u)-p.dwell*(1-p.lapse);
    if(cost<=0) return 0;
    if(p.profile==='ideal') return cost/deficit(v);
    if(p.accel===0) return null;
    let lo=0, hi=1;
    while(hi<1048576&&accelOffset(v,hi,p.accel).offset<cost) hi*=2;
    if(accelOffset(v,hi,p.accel).offset<cost) return null;
    for(let i=0;i<48;i++){
      const mid=(hi+lo)/2;
      if(accelOffset(v,mid,p.accel).offset<cost) lo=mid; else hi=mid;
    }
    return (hi+lo)/2;
  }
  function scan(overrides={}, nv=61, nt=61){
    const p={...DEFAULT,...overrides};
    const count=nv*nt, points=[];
    let routeClosed=0, parkedClosed=0, coneOpen=0, best=null;
    const s=shell(p.compactness,p.radius,p.eta);
    for(let j=0;j<nt;j++) for(let i=0;i<nv;i++){
      const v=.05+.93*i/(nv-1), T=15+885*j/(nt-1);
      const r=route({...p,v,T});
      if(r.status!=='open'){ routeClosed++; if(r.parkedRoute)parkedClosed++; }
      else if(r.nullStatus==='closed') coneOpen++;
      if(!best||r.H>best.H) best={v,T,H:r.H,K:r.kinetic};
      points.push({v,T,H:r.H,K:r.kinetic});
    }
    // Avoid a degenerate free-duration frontier: report comparison at current T.
    const ranked=[];
    for(let i=0;i<201;i++){
      const v=.98*i/200, r=route({...p,v});
      ranked.push({v,T:p.T,H:r.H,K:r.kinetic});
    }
    ranked.sort((a,b)=>a.K-b.K||b.H-a.H);
    let maxH=-Infinity;
    const front=ranked.filter(r=>{if(r.H<=maxH+EPS) return false; maxH=r.H; return true;});
    return {count,routeClosed,parkedClosed,coneOpen,best,front,passedAll:0,
      physicalStatus:s.radialNEC?'UNASSESSED':'ZERO: symmetric benchmark fails radial NEC',
      domain:{v:[.05,.98],T:[15,900],nv,nt}, points};
  }
  return Object.freeze({DEFAULT,EPS,deficit,rapid,accelOffset,route,shell,threshold,scan,closeClass});
});
