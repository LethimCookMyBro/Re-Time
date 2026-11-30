'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
const m=require('./model.js');
const near=(a,b,t=1e-9)=>assert.ok(Math.abs(a-b)<t,a+' != '+b);
test('default reproduces 13 s, causal events, both clocks unaffected by display origin',()=>{
  const r=m.route(); near(r.offset,90);near(r.exit,-88);near(r.duration,75);near(r.arrival,-13);
  near(r.H,13);near(r.Hnull,29);near(r.travelerProper,45);assert.equal(r.status,'closed');assert.equal(r.parkedRoute,true);
});
test('route equality is not null-envelope equality; no rounding to a claim',()=>{
  const r=m.route({T:77/.4});
  near(r.H,0);assert.equal(r.status,'equal');near(r.Hnull,16);
  assert.equal(m.route({T:192.499}).status,'open');
  assert.equal(m.route({T:192.501}).status,'closed');
  near(m.route({T:61/.4}).Hnull,0);
});
test('proper-acceleration closed form agrees with midpoint quadrature, converges and stays below ideal',()=>{
  const v=.8,T=225,a=.10,q=m.accelOffset(v,T,a);
  const compute=n=>{let sum=0;const dt=T/n;for(let j=0;j<n;j++){
    const t=(j+.5)*dt, h=t%(T/2),w=Math.min(m.rapid(v),a*h,a*(T/2-h));
    sum+=1-1/Math.hypot(1,w);
  } return sum*dt;};
  assert.ok(Math.abs(compute(100000)-q.offset)<1e-7);
  assert.ok(Math.abs(compute(100000)-q.offset)<Math.abs(compute(200)-q.offset));
  assert.ok(q.offset<90);
  assert.equal(m.accelOffset(.8,225,0).offset,0);
  assert.ok(m.accelOffset(.8,225,1e-9).offset>0);
  near(m.route({profile:'bounded',T:m.threshold(.8,{...m.DEFAULT,profile:'bounded'})}).H,0,1e-7);
});
test('parked-mouth coverage is independent of kinematic score',()=>{
  const r=m.route({park:25}); near(r.H,13); assert.equal(r.parkedRoute,false);assert.equal(r.parkedNull,false);
  assert.equal(m.route({park:88}).parkedRoute,true);
});
test('constant redshift stage only adds offset accounted on B clock',()=>{
  near(m.route({dwell:100,lapse:.92}).gravity,8);
  near(m.route({dwell:100,lapse:.92}).H,21);
});
test('tangential NEC cannot stand in for the four-dimensional radial null test',()=>{
  const s=m.shell(.4,100,.5);
  assert.equal(s.tangentialNEC,true); assert.equal(s.radialNEC,false);assert.equal(s.stable,false);
  near(s.vppA2,-2.4);
  assert.equal(m.shell(.4,100,5).stable,true);
  assert.equal(m.shell(.4,100,5).closureRange,false);
  assert.ok(m.shell(.4,100,5).sigmaSI<0);
  assert.ok(m.shell(.49,100,.5).staticOptical3a>s.staticOptical3a);
  near(m.shell(.49,100,.5).radialANECPerE,s.radialANECPerE);
  assert.equal(m.shell(0,100,0).vppA2,-2);
});
test('reject impossible speeds, negative distances, inverted causal delays and singular shell',()=>{
  for(const input of [{v:1},{u:1},{v:-1},{L:0},{throat:0},{u:NaN},{T:Infinity},{lapse:0}])
    assert.throws(()=>m.route(input),RangeError);
  assert.throws(()=>m.shell(.5,100,0),RangeError);
});
test('scan counts all cells and gives a nondecreasing fixed-duration Pareto trade-off',()=>{
  const s=m.scan({},17,13);
  assert.equal(s.count,221);assert.equal(s.points.length,s.count);assert.ok(s.routeClosed>0);
  assert.ok(s.coneOpen>0);assert.equal(s.passedAll,0);assert.ok(s.front.length>10);
  for(let i=1;i<s.front.length;i++){assert.ok(s.front[i].K>=s.front[i-1].K);assert.ok(s.front[i].H>s.front[i-1].H);}
});
