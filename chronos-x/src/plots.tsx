import {useId,useMemo} from 'react';
import {Text} from '@astryxdesign/core/Text';
import {HStack} from '@astryxdesign/core/Layout';
import {engine,eventAt,fixed,signed,type Input,type Route,type Scan} from './engine';
import type {Threshold} from './data';

const grid='var(--plot-grid)',muted='var(--plot-muted)',ink='var(--plot-ink)',mint='var(--signal-mint)',gold='var(--signal-gold)',lilac='var(--signal-lilac)',blue='var(--signal-blue)';
const formatTick=(v:number)=>Number.isInteger(v)?String(v):v.toPrecision(2);
function steps(lo:number,hi:number,max=8){
 const raw=(hi-lo)/max, base=10**Math.floor(Math.log10(raw)), unit=base*([1,2,5,10].find(x=>x*base>=raw)||10);
 return Array.from({length:Math.min(40,Math.max(0,Math.floor(hi/unit)-Math.ceil(lo/unit)+1))},(_,i)=>(i+Math.ceil(lo/unit))*unit);
}
export function PlotLegend({keys}:{keys:{className:string;label:string}[]}){return <HStack gap={3} className="legend wrap">{keys.map(k=><Text key={k.label} type="supporting" color="secondary"><i className={k.className}/>{k.label}</Text>)}</HStack>;}
export function Minkowski({route:r,phase=0,cone='exit',compact=false,short=false}:{route:Route;phase?:number;cone?:'exit'|'origin'|'return';compact?:boolean;short?:boolean}){
 const id=useId().replaceAll(':',''), w=compact?850:900,h=compact?372:short?375:470;
 const l=62,b=h-44,u=25,rr=w-23, t1=Math.min(0,r.exit,r.arrival,r.nullExit),t2=Math.max(0,r.exit,r.arrival,r.nullArrival);
 const S=Math.min((rr-l)/(r.p.L*1.45+15),(b-u)/Math.max(28,(t2-t1)*1.18));
 const mid=(t1+t2)/2, cx=(l+rr)/2,cy=(b+u)/2;
 const X=(x:number)=>cx+(x-r.p.L*.5)*S,Y=(t:number)=>cy-(t-mid)*S;
 const tc=cone==='origin'?0:cone==='return'?r.arrival:r.exit,xc=cone==='exit'?r.p.L:0;
 const ext=Math.max(w/S,h/S)*1.4, e=eventAt(r,phase), tx=steps(mid-(b-u)/2/S,mid+(b-u)/2/S,6),xx=steps((l-cx)/S+r.p.L*.5,(rr-cx)/S+r.p.L*.5,10);
 return <figure className={'chart minkowski '+(compact?'compact':'')}><svg role="img" aria-label="แผนภาพกาลอวกาศ Minkowski t–x กับแสงและเส้นขากลับ" viewBox={'0 0 '+w+' '+h}>
 <defs>
  <clipPath id={'plane'+id}><rect x={l} y={u} width={rr-l} height={b-u}/></clipPath>
  <marker id={'out'+id} viewBox="0 0 10 10" refX="7" refY="5" markerWidth="7" markerHeight="6" orient="auto-start-reverse"><path d="M0 0L10 5L0 10Z" fill={gold}/></marker>
  <marker id={'in'+id} viewBox="0 0 10 10" refX="7" refY="5" markerWidth="7" markerHeight="6" orient="auto-start-reverse"><path d="M0 0L10 5L0 10Z" fill={lilac}/></marker>
 </defs>
 <rect x={l} y={u} width={rr-l} height={b-u} fill="var(--plot-bg)" stroke={grid}/>
 {tx.map(t=><g key={t}><line x1={l} x2={rr} y1={Y(t)} y2={Y(t)} stroke={grid} strokeDasharray={t!==0?'3 4':undefined}/><text x={l-10} y={Y(t)+4} textAnchor="end" fill={muted}>{formatTick(t)}</text></g>)}
 {xx.map(x=><g key={x}><line x1={X(x)} x2={X(x)} y1={u} y2={b} stroke={grid} strokeDasharray="3 4"/><text x={X(x)} y={b+19} textAnchor="middle" fill={muted}>{formatTick(x)}</text></g>)}
 <g clipPath={'url(#plane'+id+')'}>
  {[1,-1].map(direction=><g key={direction}>
    <path d={'M '+X(xc)+' '+Y(tc)+' L '+X(xc-ext)+' '+Y(tc+direction*ext)+' L '+X(xc+ext)+' '+Y(tc+direction*ext)+' Z'} fill={mint} opacity=".045"/>
    {[1,-1].map(d=><line key={d} x1={X(xc)} y1={Y(tc)} x2={X(xc+d*ext)} y2={Y(tc+direction*ext)} stroke={mint} strokeDasharray="4 6" opacity=".53"/>)}
  </g>)}
  <line x1={X(0)} x2={X(0)} y1={u} y2={b} stroke={blue} strokeDasharray="3 4" opacity=".72"/>
  <line x1={X(r.p.L)} x2={X(r.p.L)} y1={u} y2={b} stroke={blue} strokeDasharray="3 4" opacity=".72"/>
  <line x1={X(r.p.L)} x2={X(0)} y1={Y(r.nullExit)} y2={Y(r.nullArrival)} stroke={mint} strokeDasharray="2 5" opacity=".8"/>
  <line x1={X(0)} x2={X(r.p.L)} y1={Y(0)} y2={Y(r.exit)} stroke={lilac} strokeWidth="2.2" strokeDasharray="7 7" markerEnd={'url(#in'+id+')'}/>
  <line x1={X(r.p.L)} x2={X(0)} y1={Y(r.exit)} y2={Y(r.arrival)} stroke={gold} strokeWidth="2.35" markerEnd={'url(#out'+id+')'} strokeDasharray={!r.parkedRoute?'3 8':undefined}/>
  {r.H>0&&r.parkedRoute&&<line x1={X(0)} x2={X(0)} y1={Y(r.arrival)} y2={Y(0)} stroke={mint} strokeWidth="4"/>}
  {[[0,0,blue],[r.p.L,r.exit,lilac],[0,r.arrival,gold]].map(([x,t,c],i)=><circle key={i} cx={X(Number(x))} cy={Y(Number(t))} r="4.2" fill={String(c)} stroke="var(--plot-bg)" strokeWidth="1.2"/>)}
  {!compact&&<circle cx={X(e.x)} cy={Y(e.t)} r="7" fill={e.segment==='return'?gold:e.segment==='wait'?mint:lilac} stroke={ink} strokeWidth="1.4"/>}
 </g>
 <text x={18} y={u+7} fill={muted}>t (s)</text>
 <text x={rr} y={h-6} textAnchor="end" fill={muted}>x (light-s) →</text>
 <text x={X(0)} y={u-7} textAnchor="middle" fill={blue}>A</text><text x={X(r.p.L)} y={u-7} textAnchor="middle" fill={blue}>B</text>
 <text x={X(0)+9} textAnchor="start" y={Y(0)-9} fill={ink}>0</text>
 <text x={X(0)-10} textAnchor="end" y={Y(r.arrival)+13} fill={gold}>{signed(r.arrival,1)} s</text>
 <text x={X(r.p.L)+10} y={Y(r.exit)+13} fill={lilac}>{signed(r.exit,1)} s</text>
 </svg></figure>;
}
export function Timeline({r,phase}:{r:Route;phase:number}){
 const id=useId().replaceAll(':',''),lo=Math.min(0,r.exit,r.arrival,r.nullArrival),hi=Math.max(0,r.exit,r.arrival,r.nullArrival), pad=Math.max(8,(hi-lo)*.1),X=(t:number)=>76+704*(t-lo+pad)/(hi-lo+2*pad),e=eventAt(r,phase);
 return <figure className="chart timeline"><svg role="img" aria-label="กราฟเวลา A และ B บนเวลาอ้างอิงเดียวกัน" viewBox="0 0 820 176">
 <defs><marker id={'tl'+id} viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="7" orient="auto"><path d="M0 0L10 5L0 10Z" fill={gold}/></marker></defs>
 <rect x="76" y="15" width="704" height="125" fill="var(--plot-bg)"/>
 {steps(lo-pad,hi+pad,8).map(t=><g key={t}><line x1={X(t)} x2={X(t)} y1="15" y2="140" stroke={grid}/><text x={X(t)} y="159" textAnchor="middle" fill={muted}>{formatTick(t)}</text></g>)}
 <text x="48" y="50" fill={blue}>A</text><text x="48" y="118" fill={blue}>B</text>
 <line x1="76" y1="46" x2="780" y2="46" stroke={blue} opacity=".5"/><line x1="76" y1="114" x2="780" y2="114" stroke={blue} opacity=".5"/>
 <line x1={X(0)} x2={X(r.exit)} y1="46" y2="114" stroke={lilac} strokeDasharray="5 6" strokeWidth="2"/>
 <line x1={X(r.exit)} x2={X(r.arrival)} y1="114" y2="46" stroke={gold} strokeWidth="2.4" markerEnd={'url(#tl'+id+')'}/>
 {r.H>0&&r.parkedRoute&&<line x1={X(r.arrival)} x2={X(0)} y1="46" y2="46" stroke={mint} strokeWidth="4"/>}
 {[[0,46,blue],[r.arrival,46,gold],[r.exit,114,lilac]].map(([t,y,c],i)=><circle key={i} cx={X(Number(t))} cy={Number(y)} r="4" fill={String(c)}/>)}
 <circle cx={X(e.t)} cy={46+68*e.x/r.p.L} r="6.5" fill={ink}/>
 <text x="792" y="159" fill={muted}>t</text>
 </svg></figure>;
}
export function CausalNetwork({r}:{r:Route}){
 return <figure className="chart"><svg role="img" aria-label="โครงข่ายเหตุการณ์ A ออก B ออกจากคอ และ A กลับ" viewBox="0 0 760 190">
 <path d="M120 92Q260 4 380 92" fill="none" stroke={lilac} strokeWidth="2" strokeDasharray="5 5"/>
 <path d="M380 92Q535 10 650 92" fill="none" stroke={gold} strokeWidth="2"/>
 {r.H>0&&r.parkedRoute&&<path d="M650 103C633 185 147 185 120 103" fill="none" stroke={mint} strokeWidth="2"/>}
 {[[120,'A · ออก','0.00 s',blue],[380,'B · ออกจากคอ',signed(r.exit)+' s',lilac],[650,'A · กลับ',signed(r.arrival)+' s',gold]].map(([x,label,y,c])=><g key={label}>
   <circle cx={Number(x)} cy="92" r="7" fill={String(c)} /><text x={Number(x)} y="123" textAnchor="middle" fill={ink}>{label}</text><text x={Number(x)} y="141" textAnchor="middle" fill={muted}>{y}</text>
 </g>)}
 <text x="250" y="41" fill={lilac} textAnchor="middle">wormhole identification →</text>
 <text x="520" y="41" fill={gold} textAnchor="middle">exterior →</text>
 {r.H>0&&r.parkedRoute&&<text x="386" y="177" fill={mint} textAnchor="middle">← รอตามเวลา A</text>}
 </svg></figure>;
}

const box={left:65,top:17,w:685,h:310};
export function Heatmap({p,onChange}:{p:Input;onChange:(params:Partial<Input>)=>void}){
 const id=useId().replaceAll(':',''),N=36,M=28; const X=(v:number)=>box.left+box.w*(v-.05)/.93,Y=(T:number)=>box.top+box.h*(900-T)/885;
 const cells=useMemo(()=>Array.from({length:N*M},(_,i)=>{
  const v=.05+.93*((i%N)+.5)/N,T=900-885*(Math.floor(i/N)+.5)/M;
  return engine.route({...p,v,T}).H;
 }),[p]);
 const boundary=(isNull:boolean)=>Array.from({length:91},(_,i)=>{const v=.05+i*.93/90,t=engine.threshold(v,p,isNull);return t==null?null:X(v)+','+Y(t);}).filter(Boolean).join(' ');
 return <figure className="chart"><svg viewBox="0 0 780 375" role="img" aria-label="Heatmap v และ T กดลูกศรเพื่อเปลี่ยนจุดทดลอง" tabIndex={0}
  onKeyDown={(e)=>{if(['ArrowUp','ArrowDown','ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();onChange({T:Math.max(15,Math.min(900,p.T+(e.key==='ArrowUp'?5:e.key==='ArrowDown'?-5:0))),v:Math.max(.05,Math.min(.98,p.v+(e.key==='ArrowRight'?.01:e.key==='ArrowLeft'?-.01:0)))});}}}
  onClick={e=>{const screen=e.currentTarget.createSVGPoint();screen.x=e.clientX;screen.y=e.clientY;const m=e.currentTarget.getScreenCTM();if(!m)return;const pt=screen.matrixTransform(m.inverse());if(pt.x>=box.left&&pt.x<=box.left+box.w&&pt.y>=box.top&&pt.y<=box.top+box.h)onChange({v:.05+.93*(pt.x-box.left)/box.w,T:900-885*(pt.y-box.top)/box.h});}}>
  <defs><clipPath id={'heat'+id}><rect x={box.left} y={box.top} width={box.w} height={box.h}/></clipPath></defs>
  <rect x={box.left} y={box.top} width={box.w} height={box.h} fill="var(--plot-bg)" stroke={grid}/>
  <g clipPath={'url(#heat'+id+')'}>
   {cells.map((H,i)=><rect key={i} x={box.left+(i%N)*box.w/N} y={box.top+Math.floor(i/N)*box.h/M} width={box.w/N+.3} height={box.h/M+.3} fill={H>=0?mint:gold} opacity={.08+Math.min(.55,Math.abs(H)/270)}/>)}
   <polyline points={boundary(false)} stroke={ink} strokeWidth="2" fill="none"/><polyline points={boundary(true)} stroke={mint} strokeWidth="2" strokeDasharray="5 5" fill="none"/>
   <path d={'M'+(X(p.v)-6)+' '+(Y(p.T)-6)+'l12 12m-12 0l12 -12'} stroke={ink} strokeWidth="2.6"/>
  </g>
  {[.1,.3,.5,.7,.9].map(v=><text key={v} x={X(v)} y="350" textAnchor="middle" fill={muted}>{v}</text>)}
  {[100,300,500,700,900].map(t=><text key={t} x="57" y={Y(t)+4} textAnchor="end" fill={muted}>{t}</text>)}
  <text x="748" y="367" textAnchor="end" fill={muted}>v/c →</text><text x="12" y="22" fill={muted}>T (s)</text>
 </svg><figcaption><PlotLegend keys={[{className:'mint',label:'H > 0'},{className:'gold',label:'H < 0'},{className:'ink',label:'เส้นทึบ: H=0'},{className:'mint dashed',label:'เส้นประ: null envelope=0'}]}/></figcaption></figure>;
}
export function CriticalPlot({thresholds,kmax,mu}:{thresholds:Threshold[];kmax:number|null;mu:number}){
 const groups=[null,10000,100],color=[blue,mint,gold],X=(n:number)=>67+n*95,Y=(v:number)=>27+Math.min(18,Math.max(0,-Math.log10(v)))*14.4;
 return <figure className="chart"><svg viewBox="0 0 703 334" role="img" aria-label="ขอบเขตวิกฤต mu เทียบจำนวนรอบของแสง">
 <rect x="64" width="590" height="285" y="12" fill="var(--plot-bg)"/>
 {[0,3,6,9,12,15,18].map(n=><g key={n}><line x1="64" x2="655" y1={Y(10**-n)} y2={Y(10**-n)} stroke={grid} strokeDasharray="3 5"/><text x="55" y={Y(10**-n)+4} textAnchor="end" fill={muted}>{'10^'+(-n)}</text></g>)}
 {[1,2,3,4,5,6].map(n=><text key={n} x={X(n)} y="308" textAnchor="middle" fill={muted}>{n}</text>)}
 {groups.map((g,i)=>{const z=thresholds.filter(t=>t.kmax===g&&t.critical_mu>=1e-18);return <g key={g??'endpoint'}>
  <polyline points={z.map(t=>X(t.n)+','+Y(t.critical_mu)).join(' ')} fill="none" stroke={color[i]} strokeWidth={g===kmax?3:1.5}/>
  {z.map(t=><circle key={t.n} cx={X(t.n)} cy={Y(t.critical_mu)} r={g===kmax?4:2.8} fill={color[i]}><title>n={t.n}, μ={t.critical_mu.toExponential(5)}</title></circle>)}
 </g>;})}
 <line x1="64" x2="654" y1={Y(mu)} y2={Y(mu)} stroke={ink} opacity=".8" strokeDasharray="4 5"/>
 <text x="11" y="15" fill={muted}>μ (log)</text><text x="654" y="328" textAnchor="end" fill={muted}>n →</text>
 </svg><figcaption><PlotLegend keys={[{className:'blue',label:'Singular endpoint'},{className:'mint',label:'K cut 10,000'},{className:'gold',label:'K cut 100'}]}/></figcaption></figure>;
}
export function ParetoPlot({scan}:{scan:Scan}){
 const ymax=Math.max(1,...scan.front.map(v=>v.H)),ymin=Math.min(0,...scan.front.map(v=>v.H)),xmax=Math.max(.01,...scan.front.map(v=>v.K));
 const X=(x:number)=>58+462*x/xmax,Y=(y:number)=>185-150*(y-ymin)/(ymax-ymin);
 return <figure className="chart"><svg role="img" aria-label="Pareto งบเวลาเทียบพลังงานจลน์ที่ T คงที่" viewBox="0 0 550 234">
  {steps(ymin,ymax,5).map(t=><g key={t}><line x1="56" x2="521" y1={Y(t)} y2={Y(t)} stroke={grid}/><text x="48" y={Y(t)+4} textAnchor="end" fill={muted}>{formatTick(t)}</text></g>)}
  <line x1="56" x2="521" y1={Y(0)} y2={Y(0)} stroke={gold} strokeDasharray="4 5"/>
  <polyline points={scan.front.map(p=>X(p.K)+','+Y(p.H)).join(' ')} stroke={mint} strokeWidth="2.6" fill="none"/>
  {steps(0,xmax,5).map(k=><text key={k} x={X(k)} y="205" textAnchor="middle" fill={muted}>{formatTick(k)}</text>)}
  <text x="11" y="21" fill={muted}>H (s)</text><text x="520" y="224" textAnchor="end" fill={muted}>K/mc² →</text>
 </svg></figure>;
}
export function AperturePlot({angle}:{angle:number}){
 const theta=angle*Math.PI/180,c=(Math.PI-theta)/2,r=12,x=112,b=640,y=90,A=x+r*Math.cos(c),B=b+r*Math.cos(c+theta),Y=y-r*Math.sin(c);
 return <figure className="chart"><svg viewBox="0 0 752 170" role="img" aria-label="คอร์ดสั้นที่สุดระหว่างปากเมื่อหมุนมุมจับคู่">
  <rect x="0" y="0" width="752" height="170" fill="var(--plot-bg)"/>
  <line x1={x} x2={b} y1={y} y2={y} stroke={grid} strokeDasharray="4 6"/>
  <path d={'M'+A+' '+Y+' Q376 6 '+B+' '+Y} fill="none" stroke={lilac} strokeDasharray="5 5"/>
  <line x1={A} x2={B} y1={Y} y2={Y} stroke={gold} strokeWidth="2.5"/>
  <circle cx={x} cy={y} r={r} fill="var(--plot-bg)" stroke={blue} strokeWidth="2"/><circle cx={b} cy={y} r={r} fill="var(--plot-bg)" stroke={lilac} strokeWidth="2"/>
  <circle cx={A} cy={Y} r="4" fill={gold}/><circle cx={B} cy={Y} r="4" fill={gold}/>
  <text x={x} y="134" textAnchor="middle" fill={blue}>Mouth A</text><text x={b} y="134" textAnchor="middle" fill={lilac}>Mouth B</text>
  <text x="376" y="115" textAnchor="middle" fill={muted}>Shortest exterior chord · φ {fixed(angle,1)}°</text>
 </svg></figure>;
}

export function ProbePlot({rows,winding,period}:{rows:Record<string,string>[];winding?:number;period?:number}){
 const valid=rows.map(r=>({elapsed:Number(r.optical_elapsed),wave:Number(r.kg_analytic_magnitude),ray:Number(r.ray_reference_magnitude)}))
  .filter(r=>[r.elapsed,r.wave,r.ray].every(Number.isFinite));
 if(valid.length<2)return <Text color="secondary">ข้อมูลของย่านความถี่ยังไม่ครบ</Text>;
 const lo=Math.min(...valid.map(r=>r.elapsed)),hi=Math.max(...valid.map(r=>r.elapsed)),max=Math.max(...valid.map(r=>Math.max(r.wave,r.ray)))*1.10,start=(winding??NaN)*(period??NaN);
 if(!(hi>lo&&max>0))return <Text color="secondary">ไม่มีช่วงที่พล็อตได้ในไฟล์</Text>;
 const X=(v:number)=>70+625*(v-lo)/(hi-lo),Y=(v:number)=>209-184*v/max;
 // Target time is nΔ in the stored packet normalization.
 return <figure className="chart"><svg role="img" aria-label="แอมพลิจูดสนาม Klein–Gordon เทียบ ray approximation" viewBox="0 0 730 256">
  <rect width="626" height="185" x="70" y="24" fill="var(--plot-bg)" stroke={grid}/>
  {steps(0,max,5).map(v=><g key={v}><line x1="70" x2="696" y1={Y(v)} y2={Y(v)} stroke={grid}/><text x="58" y={Y(v)+4} textAnchor="end" fill={muted}>{formatTick(v)}</text></g>)}
  {steps(lo,hi,6).map(x=><text key={x} x={X(x)} y="225" textAnchor="middle" fill={muted}>{fixed(x,2)}</text>)}
  {start>=lo&&start<=hi&&<><line x1={X(start)} x2={X(start)} y1="24" y2="209" stroke={blue} strokeDasharray="5 5"/><text x={X(start)+6} y="39" fill={blue}>n = {winding} · ray</text></>}
  <polyline points={valid.map(r=>X(r.elapsed)+','+Y(r.wave)).join(' ')} stroke={mint} strokeWidth="2.5" fill="none"/>
  <polyline points={valid.map(r=>X(r.elapsed)+','+Y(r.ray)).join(' ')} stroke={gold} strokeWidth="2" strokeDasharray="4 5" fill="none"/>
  <text x="34" y="23" fill={muted}>|ψ|</text><text x="696" y="248" textAnchor="end" fill={muted}>optical time (L₃=c=1) →</text>
 </svg><figcaption><PlotLegend keys={[{className:'mint',label:'KG wave packet'},{className:'gold dashed',label:'Ray reference'}]}/></figcaption></figure>;
}

