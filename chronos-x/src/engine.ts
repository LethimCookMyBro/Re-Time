/* Bridge only: CHRONOS classic UMD remains the computational source of truth. */
import '../../chronos/model.js';

export type Input = {v:number; T:number; L:number; u:number; throat:number; nullThroat:number; profile:'ideal'|'bounded'; accel:number; dwell:number; lapse:number; park:number; compactness:number; radius:number; eta:number};
export type Route = {p:Input; movement:{offset:number;peak:number;coast:number;ramp:number;displacement:number};gravity:number;offset:number;exit:number;duration:number;arrival:number;H:number;Hnull:number;nullExit:number;nullArrival:number;status:'closed'|'open'|'equal';nullStatus:'closed'|'open'|'equal';parkedRoute:boolean;parkedNull:boolean;kinetic:number;travelerProper:number};
export type Shell = {f:number;sigmaA:number;pA:number;tangentialA:number;vppA2:number;sigmaSI:number;tangentialNEC:boolean;radialNEC:boolean;wec:boolean;stable:boolean;closureRange:boolean;omega:number|null;staticOptical3a:number;radialANECPerE:number};
export type Scan = {count:number;routeClosed:number;parkedClosed:number;coneOpen:number;best:{v:number;T:number;H:number;K:number};front:{v:number;T:number;H:number;K:number}[];passedAll:number;physicalStatus:string;domain:object;points:{v:number;T:number;H:number;K:number}[]};
type Engine = {DEFAULT:Readonly<Input>; EPS:number; route:(p?:Partial<Input>)=>Route; shell:(x:number,a:number,eta:number)=>Shell; threshold:(v:number,p:Input,nullBoundary?:boolean)=>number|null; scan:(p?:Partial<Input>,nv?:number,nt?:number)=>Scan;deficit:(v:number)=>number};
export const engine = (globalThis as typeof globalThis & {Chronos:Engine}).Chronos;
export const initial = (): Input => ({...engine.DEFAULT});
export const fixed = (n:number,d=2) => Number.isFinite(n)?(Math.abs(n)<1e-8?0:n).toFixed(d):'—';
export const signed = (n:number,d=2) => !Number.isFinite(n)?'—':Math.abs(n)<1e-8?fixed(0,d):(n>0?'+':'−')+fixed(Math.abs(n),d);
export const exp = (n:number,d=3) => Number.isFinite(n)?n.toExponential(d):'—';
export function eventAt(r:Route, phase:number){
  if(phase<.28){const t=phase/.28;return {x:r.p.L*t,t:r.exit*t,stage:t===0?'ออกจาก A':'ผ่านคอ · จับคู่สอง chart',segment:'throat'};}
  if(phase<.77||r.H<=engine.EPS||!r.parkedRoute){const t=Math.min(1,(phase-.28)/.49);return {x:r.p.L*(1-t),t:r.exit+t*r.duration,stage:t===1?'กลับถึง A':'ขากลับภายนอก',segment:'return'};}
  const t=(phase-.77)/.23;
  return {x:0,t:r.arrival*(1-t),stage:t>=.999?'วงสมมติปิดที่ A':'รอที่ปาก A',segment:'wait'};
}
