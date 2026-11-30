import {lazy,Suspense,useEffect,useMemo,useState} from 'react';
import {Button} from '@astryxdesign/core/Button';
import {Text,Heading} from '@astryxdesign/core/Text';
import {VStack,HStack} from '@astryxdesign/core/Layout';
import {Table} from '@astryxdesign/core/Table';
import {Play,Pause,RotateCcw,Download,ScanLine} from 'lucide-react';
import {engine,eventAt,exp,fixed,signed,type Input,type Route,type Scan} from './engine';
import {AssetView,Choices,Control,Formula,Jump,Metric,PageHeader,Panel,SourceLink,Status} from './ui';
import {AperturePlot,CausalNetwork,CriticalPlot,Heatmap,Minkowski,ParetoPlot,PlotLegend,ProbePlot,Timeline} from './plots';
import {useAsset,parsePhase,downloadJSON,csvRows,type Batch,type MisnerData} from './data';
const SpatialView=lazy(()=>import('./SpatialView'));

type Props={p:Input;update:(patch:Partial<Input>)=>void;reset:()=>void};
const legend=[{className:'lilac dashed',label:'การจับคู่คอ · คนละ chart'},{className:'gold',label:'ขากลับภายนอก'},{className:'mint dashed',label:'ขอบกรวยแสง'},{className:'blue',label:'ปาก A/B'}];
export function RouteMetrics({r}:{r:Route}){
 return <HStack gap={0} className="metric-strip">
  <Metric label="TEMPORAL BUDGET H" value={signed(r.H)} unit="s" tone={r.H>0?'tone-mint':'tone-gold'} note={r.parkedRoute?'บนเวลาอ้างอิงของปาก A':'นอกช่วงจอดนิ่งของปาก'}/>
  <Metric label="CLOCK OFFSET Δ" value={fixed(r.offset)} unit="s" note="การเตรียมปาก A"/>
  <Metric label="NULL ENVELOPE" value={signed(r.Hnull)} unit="s" note="ขอบแบบจำลอง ไม่ใช่ global horizon"/>
  <Metric label="RETURNER PROPER TIME" value={fixed(r.travelerProper)} unit="s" note="เฉพาะขากลับภายนอก"/>
 </HStack>;
}
function Inputs({p,update,reset}:{p:Input;update:Props['update'];reset:Props['reset']}){
 const c=(key:'v'|'T'|'L'|'u'|'throat'|'accel'|'dwell'|'lapse'|'park'|'nullThroat',label:string,min:number,max:number,step:number,unit='s',digits=2)=>
  <Control label={label} min={min} max={max} value={p[key]} step={step} unit={unit} digits={digits} change={x=>update({[key]:x})}/>;
 return <VStack gap={3} className="params">
  <HStack gap={2} className="between wrap"><Heading level={3}>ตั้งค่าการทดลอง</Heading><Button label="คืนค่า +13 s" icon={<RotateCcw size={15}/>} size="sm" variant="ghost" onClick={reset}/></HStack>
  {c('v','ความเร็วปาก A ตอนเตรียม',0,.98,.001,'c',3)}
  {c('T','เวลาเตรียม T',15,900,.05)}
  {c('L','ระยะปาก A ↔ B',1,300,.1,'light-s',1)}
  {c('throat','เวลาข้ามคอ',.1,150,.1)}
  {c('u','ความเร็วผู้เดินทางขากลับ',.05,.999,.001,'c',3)}
  <Choices label="โปรไฟล์การเตรียม" value={p.profile} set={x=>update({profile:x as Input['profile']})} options={[{id:'ideal',label:'Ideal coast'},{id:'bounded',label:'Finite acceleration'}]}/>
  {p.profile==='bounded'&&c('accel','เพดาน proper acceleration / c',0,.5,.001,'s⁻¹',3)}
  <details className="advanced"><summary>พารามิเตอร์ขั้นสูง</summary><VStack gap={2} paddingBlock={2}>
   {c('nullThroat','เวลาเร็วสุดผ่านคอ (สมมติ)',0,p.throat,.1)}
   {c('dwell','ช่วงจอดเทียบศักย์',0,600,1,'s',0)}
   {c('lapse','อัตราส่วน lapse ปาก A/B',.1,1.35,.01,'')}
   {c('park','ช่วงจอดนิ่งก่อนออก',0,1200,1,'s',0)}
   <Text type="supporting" color="secondary">เพิ่ม gravitational lapse เป็นขั้นเตรียมแยก ไม่ใช่ moving-mouth solution ของสมการ Einstein</Text>
  </VStack></details>
 </VStack>;
}
function usePlayback(r:Route){
 const [phase,setPhase]=useState(0),[playing,setPlaying]=useState(false);
 useEffect(()=>{setPhase(0);setPlaying(false);},[r]);
 useEffect(()=>{
  if(!playing)return;
  let f:number,start:number|null=null,base=phase;
  const loop=(now:number)=>{start??=now;const v=Math.min(1,base+(now-start)/5200);setPhase(v);if(v<1)f=requestAnimationFrame(loop);else setPlaying(false);};
  f=requestAnimationFrame(loop);return()=>cancelAnimationFrame(f);
  // Recreating the loop on every frame would reset the animation clock.
  // eslint-disable-next-line react-hooks/exhaustive-deps
 },[playing,r]);
 return {phase,playing,play:()=>{if(playing)setPlaying(false);else{if(phase>=1)setPhase(0);setPlaying(true);}},seek:(v:number)=>{setPlaying(false);setPhase(v);}};
}
function Playback({r,control}:{r:Route;control:ReturnType<typeof usePlayback>}){
 return <HStack gap={2} className="playback"><Button variant="secondary" label={control.playing?'หยุด':'เล่นเส้นทาง'} size="sm" icon={control.playing?<Pause size={15}/>:<Play size={15}/>} onClick={control.play}/>
  <Control label="ลำดับการเดินทาง" value={control.phase} min={0} max={1} step={.005} digits={2} change={control.seek}/>
  <Text type="supporting" color="secondary">{eventAt(r,control.phase).stage}</Text>
 </HStack>;
}
function RouteSurface({r,three=false}:{r:Route;three?:boolean}){
 const control=usePlayback(r),[mode,setMode]=useState('plane'),[cone,setCone]=useState<'exit'|'origin'|'return'>('exit');
 return <VStack gap={2}>
  {three&&<Choices label="พื้นที่แสดงผล" value={mode} set={setMode} options={[{id:'plane',label:'Minkowski 2D'},{id:'spacetime',label:'Spacetime 3D'},{id:'throat',label:'Throat embedding'}]}/>}
  {mode==='plane'? <Minkowski route={r} phase={control.phase} cone={cone} short={!three}/> : <Suspense fallback={<Text>กำลังสร้างฉาก WebGL…</Text>}><SpatialView L={r.p.L} exit={r.exit} arrival={r.arrival} budget={r.H} parkedRoute={r.parkedRoute} phase={control.phase} mode={mode==='throat'?'throat':'spacetime'} compactness={r.p.compactness} radius={r.p.radius}/></Suspense>}
  {mode==='throat'?<Text color="secondary" type="supporting">ฝัง equatorial spatial slice ของ symmetric Schwarzschild thin shell; ไม่มีแกนเวลาและไม่ใช่ moving mouth geometry</Text>: <><PlotLegend keys={mode==='plane'?legend:[{className:'lilac dashed',label:'การจับคู่คอ'},{className:'mint',label:'ขากลับภายนอก'},{className:'blue',label:'กรวยแสง'},{className:'gold',label:'การรอเพื่อปิดวง'}]}/><Playback r={r} control={control}/></>}
  {mode==='plane'&&<Choices label="จุดยอดกรวยแสง" value={cone} set={x=>setCone(x as typeof cone)} options={[{id:'exit',label:'B · ออกจากคอ'},{id:'origin',label:'A · ออก'},{id:'return',label:'A · กลับ'}]}/>}
  <section className="timeline-readout">
   <Heading level={3}>ไทม์ไลน์สองปาก</Heading>
   <Text type="supporting" color="secondary">เวลาอ้างอิงภายนอก: A ออกที่ 0.00 s · B ออกจากคอ {signed(r.exit)} s · A กลับ {signed(r.arrival)} s</Text>
   <Timeline r={r} phase={control.phase}/>
  </section>
 </VStack>;
}
export function Chronology({p,update,reset}:Props){
 const r=useMemo(()=>engine.route(p),[p]),t=engine.threshold(p.v,p);
 return <VStack gap={4}><PageHeader index="03" section="EXPERIMENTS" title="Chronology Simulator" summary="ปรับความเร็ว เวลาของปาก ค่าล่วงเวลา และขากลับแบบ real time บน benchmark เดิม โดยติดตามความถูกต้องของโดเมนแยกจากเครื่องหมายของ H." action={<Jump to="spacetime" label="เปิด 3D Lab"/>}/>
  <RouteMetrics r={r}/>
  <section className="boundary-bar">
   <VStack gap={0.5}>
    <Text type="code" className="eyebrow">ROUTE THRESHOLD · H = {signed(r.H)} s</Text>
    <Text aria-live="polite">{!r.parkedRoute?'นอกโดเมนปากจอดนิ่ง':r.status==='equal'?'ขอบ H = 0 · กลับถึงเหตุการณ์ออกพอดี':r.status==='closed'?'H > 0 · กลับก่อนออกในแบบจำลอง':'H < 0 · เส้นทางตัวอย่างยังไม่ปิด'}</Text>
   </VStack>
   {t!==null&&t>=15&&t<=900&&<Button label={'ตั้ง T ที่ขอบ '+fixed(t)+' s'} variant="secondary" size="sm" onClick={()=>update({T:t})}/>}
  </section>
  <section className="columns experiment">
    <Panel code="SIM / 01" title="เส้นโลกและลำดับเหตุการณ์" tag={<Status state="Mathematically Verified"/>}><RouteSurface r={r}/></Panel>
    <Panel code="SIM / 02" title="พารามิเตอร์"><Inputs p={p} update={update} reset={reset}/></Panel>
  </section>
  <Panel code="SIM / VALIDITY" title="ขอบช่วงที่ใช้สูตร"><VStack gap={2}>
   <Formula math={String.raw`H=\Delta t-t_{\mathrm{throat}}-L/u`}/>
   <Text as="p"><strong>{r.parkedRoute?'ปากจอดนิ่งครอบคลุมเส้นทาง':'เส้นทางอยู่นอกช่วงจอดนิ่ง'}</strong> · {t==null?'ไม่มีราก T ในแบบที่เลือก':t===0?'ไม่ต้องใช้ T เพิ่มเพื่อให้ H ≥ 0':'ค่าขอบ T = '+fixed(t)+' s'} โดยตรึงพารามิเตอร์อื่น; ค่า H เป็น conditional result และไม่พิสูจน์ว่ารูหนอนสร้างได้</Text>
   <SourceLink href="/workspace/docs/RESEARCH.md" label="กรอบคณิตศาสตร์ต้นทาง"/>
  </VStack></Panel>
 </VStack>;
}
export function Spacetime({p,update}:Props){
 const r=useMemo(()=>engine.route(p),[p]),[angle,setAngle]=useState(0),d=60-4*Math.sin(angle*Math.PI/360),h=74-2-d/.8;
 return <VStack gap={4}><PageHeader index="02" section="EXPERIMENTS" title="Spacetime Laboratory" summary="สำรวจ worldlines, light cones และ topology เชิงเหตุการณ์ แยก Minkowski exterior ออกจาก spatial embedding ของ thin shell." action={<Jump to="chronology" label="ตั้งค่าเส้นทาง"/>}/>
 <Panel code="SPACE / INSTRUMENT" title="Metric views"><RouteSurface r={r} three/></Panel>
 <section className="columns">
  <Panel code="SPACE / TRANSFER" title="เปลี่ยนมุมจับคู่บนผิวปาก"><VStack gap={2}>
   <AperturePlot angle={angle}/>
   <Control label="มุมจับคู่ φ" value={angle} min={0} max={180} step={.1} digits={1} unit="°" change={setAngle}/>
   <HStack gap={1} className="wrap"><Button label="คู่แนวเดิม 0°" variant="secondary" size="sm" onClick={()=>setAngle(0)}/><Button label="หันเข้าหากัน 180°" variant="secondary" size="sm" onClick={()=>setAngle(180)}/></HStack>
   <Text>งบแบบปากมีขนาด <strong>{signed(h)} s</strong> · คอร์ดต่ำสุด {fixed(d)} light-s</Text>
   <Text type="supporting" color="secondary">ภายนอกแบนและกำหนดกฎจับคู่เอง ไม่ใช่ผลเฉลย GR. <SourceLink href="/workspace/docs/APERTURE.md" label="ดูสมมติฐานและอนุพันธ์"/></Text>
  </VStack></Panel>
  <Panel code="SPACE / TOPOLOGY" title="Causality network"><VStack gap={2}><CausalNetwork r={r}/><Text type="supporting" color="secondary">เส้นประคือ identification ที่นิยามไว้ ไม่ใช่เส้นทาง causal ใน Minkowski ภายนอก</Text>
  <Control label="Compactness ของ spatial embedding" value={p.compactness} min={0} max={.49} step={.001} digits={3} change={x=>update({compactness:x})}/></VStack></Panel>
 </section></VStack>;
}
function MisnerPanel(){
 const misner=useAsset<MisnerData>('/workspace/results/misner_summary.json','json'),rows=useAsset('/workspace/results/misner_phase.csv');
 const all=useMemo(()=>rows.data?parsePhase(rows.data):[],[rows.data]);
 const [cut,setCut]=useState('all'),[point,setPoint]=useState(0);
 const kmax=cut==='all'?null:+cut, selected=all.filter(x=>x.kmax===kmax).sort((a,b)=>a.mu-b.mu);
 const r=selected[Math.min(point,selected.length-1)];
 return <Panel code="PHASE / Backreacted Misner–AdS₃" title="ขอบเขตที่สัญญาณวนกลับมาทัน" tag={<Status state="Numerically Supported"/>}>
  <AssetView asset={misner}>{d=><VStack gap={2}>
   <Choices label="หน้าต่างความโค้ง" value={cut} set={setCut} options={[{id:'all',label:'ถึง singular endpoint'},{id:'10000',label:'K < 10,000'},{id:'100',label:'K < 100'}]}/>
   <CriticalPlot thresholds={d.thresholds} kmax={kmax} mu={r?.mu??d.example.mu}/>
   <AssetView asset={rows}>{()=>r?<VStack gap={2}>
    <Control label="เลือกจุด μ ตามกริดที่ตรวจแล้ว" value={point} min={0} max={selected.length-1} digits={0} change={setPoint}/>
    <Text>μ = <strong>{exp(r.mu)}</strong> · รับทัน {r.count} รอบ · angular reach {fixed(r.theta/d.normalization.period,4)} รอบ</Text>
   </VStack>:<Text>ยังไม่มีผลสำหรับหน้าต่างนี้</Text>}</AssetView>
   <Text type="supporting" color="secondary">{d.darboux_count_confirmed}/{d.phase_rows} จุดที่ตรวจด้วย Darboux checks · เป็นแสงกลับในอนาคต ไม่ใช่ CTC; M ไม่นิยามใน chronal component</Text>
   <SourceLink href="/workspace/docs/MISNER_PHASE.md" label="ผลและกรอบการคำนวณ"/>
  </VStack>}</AssetView>
 </Panel>;
}
export function Explorer({p,update}:Props){
 const [result,setResult]=useState<{data:Scan;key:string;params:Input}|null>(null), key=JSON.stringify(p),current=result?.key===key;
 const batch=useAsset<Batch>('/workspace/results/summary.json','json');
 return <VStack gap={4}><PageHeader index="04" section="EXPERIMENTS" title="Parameter Space Explorer" summary="เปลี่ยนจุดทดลองจาก heatmap หรือเลื่อนพารามิเตอร์ใน Simulator แล้วทำ live sweep ใหม่. Phase map ของ Misner–AdS₃ มาจากผล Python แยกจาก H."/>
 <section className="columns">
  <Panel code="GRID / LIVE" title="พรมแดนของงบเวลา"><VStack gap={2}><Heatmap p={p} onChange={update}/><Text type="supporting" color="secondary">กดกราฟหรือใช้ลูกศร · v/c {fixed(p.v,3)} · T {fixed(p.T)} s · H {signed(engine.route(p).H)} s</Text></VStack></Panel>
  <Panel code="OPT / PARETO" title="สำรวจเชิงคำนวณ" tag={<Button size="sm" label="สแกน 3,721 จุด" icon={<ScanLine size={15}/>} onClick={()=>setResult({key,params:{...p},data:engine.scan(p)})}/>}>
   {result?<VStack gap={2}><ParetoPlot scan={result.data}/>
    <Text>{result.data.routeClosed.toLocaleString()} จุด H ≥ 0 · {result.data.parkedClosed.toLocaleString()} จุดอยู่ในช่วงจอดตามสมมติฐาน · ผ่าน physical gates {result.data.passedAll}</Text>
    <Text type="supporting" color="secondary">{current?'K/mc² เป็น proxy การเตรียมปาก ไม่ใช่พลังงานสร้างรูหนอน':'สถิติจากการสแกนก่อนเปลี่ยนพารามิเตอร์ กดสแกนใหม่เพื่อส่งออก'}</Text>
    <Button size="sm" label="ส่งออก sweep JSON" isDisabled={!current} icon={<Download size={15}/>} onClick={()=>downloadJSON({inputs:result.params,...result.data},'chronos-x-sweep.json')}/>
   </VStack>:<Text color="secondary">กดสแกนเพื่อคำนวณ Pareto frontier ที่ T คงที่ จาก engine ต้นฉบับ</Text>}
  </Panel>
 </section>
 <MisnerPanel/>
 <Panel code="UQ / BATCH" title="Sensitivity และ uncertainty"><AssetView asset={batch}>{d=>{
   const rows=Object.entries(d.local_uncertainty.spearman_budget).map(([id,val])=>({id,val}));
   return <VStack gap={2}><Table data={rows} idKey="id" density="compact" columns={[{key:'id',header:'พารามิเตอร์'},{key:'val',header:'Spearman ρ กับ H',renderCell:x=>fixed(x.val,4)}]}/>
    <Text type="supporting" color="secondary">Latin-hypercube ภายในช่วงที่กำหนด ไม่ใช่ distribution ของธรรมชาติ. <SourceLink href="/workspace/results/summary.json" label="ข้อมูลดิบและเงื่อนไข"/></Text></VStack>;
  }}</AssetView></Panel>
 </VStack>;
}

export function Quantum({p,update}:Props){
 const s=engine.shell(p.compactness,p.radius,p.eta), misner=useAsset<MisnerData>('/workspace/results/misner_summary.json','json');
 const probe=useAsset('/workspace/results/misner_probe_packet.csv');
 const probeMeta=useAsset<{winding:number;period:number}>('/workspace/results/misner_probe_summary.json','json');
 const [band,setBand]=useState('low');
 const packet=useMemo(()=>probe.data?csvRows(probe.data):[],[probe.data]);
 const rows=[
 ['Surface density σ',exp(s.sigmaSI,4)+' J/m²','static shell'],
 ['Tangential NEC: a(σ+p)',fixed(s.tangentialA,5),s.tangentialNEC?'ผ่านทิศสัมผัส':'ไม่ผ่าน'],
 ['4D radial NEC',s.radialNEC?'ผ่าน':'ไม่ผ่าน','σ < 0 สำหรับ family นี้'],
 ['WEC / DEC',s.wec?'ต้องตรวจ DEC':'ไม่ผ่าน','ความหนาแน่นผิวติดลบ'],
 ['a² V″',fixed(s.vppA2,5),s.stable?'linear restoring term':'ไม่เสถียร/ต้องตรวจอันดับสูงขึ้น'],
 ['Scope η',fixed(p.eta),s.closureRange?'0 ≤ η ≤ 1':'นอกช่วง closure'],
 ['Optical transit (R=3a)',exp(s.staticOptical3a)+' s','คำตอบ static แยก'],
 ['Normalized radial ANEC',exp(s.radialANECPerE)+' m⁻¹','affine normalization ตาม source'],
 ].map(([id,value,scope])=>({id,value,scope}));
 return <VStack gap={4}><PageHeader index="05" section="EXPERIMENTS" title="Quantum & Stability Laboratory" summary="เทียบ energy conditions และ linear radial stability ของ thin shell กับผล backreaction ที่ตีพิมพ์ โดยแยก geometry และเกณฑ์ตรวจออกจากกัน."/>
 <section className="columns experiment">
  <Panel code="SHELL / EVALUATED" title="สถานะข้อจำกัดทางกายภาพ" tag={<Status state="Mathematically Verified"/>}><Table data={rows} idKey="id" density="compact" columns={[{key:'id',header:'เงื่อนไข'},{key:'value',header:'ผล'},{key:'scope',header:'ขอบเขต'}]}/></Panel>
  <Panel code="SHELL / PARAMETERS" title="คอแบบสมมาตร"><VStack gap={3}>
   <Control label="Compactness M/a" value={p.compactness} min={0} max={.49} step={.001} digits={3} change={x=>update({compactness:x})}/>
   <Control label="รัศมีคอ a" value={p.radius} min={1} max={1000} unit="m" digits={0} change={x=>update({radius:x})}/>
   <Control label="สมการปิด η = dp/dσ" value={p.eta} min={-1} max={8} step={.01} digits={2} change={x=>update({eta:x})}/>
   <Text color="secondary" type="supporting">Linear radial test ไม่ยืนยันเสถียรภาพ nonlinear หรือความสอดคล้องของสสารจุลภาค</Text>
  </VStack></Panel>
 </section>
 <Panel code="QFT / PUBLISHED GEOMETRY" title="Backreaction และ curvature window"><AssetView asset={misner}>{d=><VStack gap={2}>
   <Formula math={String.raw`F(r)=1-r^2+\mu/r,\qquad K_3=12+6\mu^2/r^6`}/>
   <Text>ตัวอย่าง μ = {d.example.mu}: รับแสงรอบแรก {fixed(d.example.same_observer.None.receiver_elapsed_proper_time??NaN,6)} · endpoint {fixed(d.example.receiver_time_to_singular_limit,6)} ในหน่วย L₃/c</Text>
   <Text color="secondary">Cutoff เป็นหน้าต่างวินิจฉัย ยังไม่มี coupled moving throat, QEI certificate หรือผล detector response ภายในหน้าต่างนี้</Text>
   <Jump to="explorer" label="เปิดแผนที่เฟส"/>
 </VStack>}</AssetView></Panel>
 <Panel code="QFT / FOLLOW-UP" title="Scalar probe · ขอบของ eikonal approximation">
  <AssetView asset={probe}>{()=> <VStack gap={2}>
   <Choices label="ย่านความถี่ของ wave packet" value={band} set={setBand} options={[{id:'low',label:'Low band'},{id:'high',label:'High band'}]}/>
   <ProbePlot rows={packet.filter(x=>x.band===band)} winding={probeMeta.data?.winding} period={probeMeta.data?.period}/>
   <Text>ทดสอบรอบที่ 3 ใน geometry คงที่และบริเวณความโค้งสูงมาก ค่า |ψ| คือแอมพลิจูดสนาม ไม่ใช่ detector response หรือ stress tensor.</Text>
   <HStack gap={2} className="wrap"><SourceLink href="/workspace/results/misner_probe_packet.csv" label="ดาวน์โหลด packet CSV"/><SourceLink href="/workspace/results/misner_probe_summary.json" label="เปิดผลตัวเลข"/><SourceLink href="/workspace/docs/MISNER_PROBE.md" label="เปิดอนุพันธ์และข้อจำกัด"/></HStack>
 </VStack>}</AssetView>
 </Panel>
 </VStack>;
}
