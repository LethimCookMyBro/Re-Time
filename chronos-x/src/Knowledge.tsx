import {useMemo,useState} from 'react';
import {Button} from '@astryxdesign/core/Button';
import {VStack,HStack} from '@astryxdesign/core/Layout';
import {Text,Heading} from '@astryxdesign/core/Text';
import {Table,proportional} from '@astryxdesign/core/Table';
import {TextInput} from '@astryxdesign/core/TextInput';
import {Link} from '@astryxdesign/core/Link';
import {Search,ExternalLink,Copy,FileText,Check} from 'lucide-react';
import {useAsset,fromDOI,type Catalog,type Paper,type EllisData} from './data';
import {AssetView,Choices,Control,DocsPicker,Document,Formula,Jump,Metric,PageHeader,Panel,SourceLink,Status,type State} from './ui';
import {engine,fixed,exp,signed,type Input} from './engine';

export type ProbeData={scope:string;geometry_source:string;mu:number;intrinsic_curvature_at_winding:number;both_formulations_max_mode_abs_agreement_v:number;max_relative_wronskian_error:number;packet_rows:number;nonuniformity_at_successive_windings:Record<string,number>[]};
type View={title:string;status:State;postulate:string;eq:string;derivation:string;prediction:string;docId:string};
const theories:Record<string,View>={
 budget:{title:'Temporal budget',status:'Mathematically Verified',postulate:'ให้ปาก A และ B อยู่ใน chart ภายนอกแบนหลังการเตรียม และกำหนดการจับคู่เหตุการณ์ในคอโดยอิสระ.',eq:'H=\\Delta-t_{\\mathrm{throat}}-L/u',derivation:'แยก proper time ของปากที่เคลื่อนจากเวลาภายนอก และหักเวลาข้ามคอกับเวลาขากลับ. หากกลับก่อนออกและปากอยู่ใน chart เดิม จะรอบนปาก A ไปยังเหตุการณ์เริ่มต้นได้.',prediction:'H≥0 ให้เส้นทางตัวอย่างปิดตามสมมติฐาน ไม่ให้ global horizon หรือวิธีสร้างรูหนอน.',docId:'research'},
 shell:{title:'Schwarzschild thin shell',status:'Mathematically Verified',postulate:'static, symmetric, two-ended และ Israel junction บนทรงกลม a>2M, เลือก η เป็น closure parameter.',eq:'\\sigma=-\\frac{\\sqrt{1-2M/a}}{2\\pi a},\\qquad V(a)=1-2M/a-(2\\pi a\\sigma)^2',derivation:'สมมาตรให้ jump ของ extrinsic curvature ทันที; ทดสอบ radial NEC แยกจาก tangential NEC และ linearize V รอบ equilibrium.',prediction:'σ ติดลบทั้ง family; การผ่าน tangential NEC ไม่รับประกัน 4D radial NEC.',docId:'experiments'},
 misner:{title:'Misner–AdS₃ winding',status:'Numerically Supported',postulate:'ใช้ induced chronal interior ของ Emparan–Tomašević; ผู้สังเกตการณ์ χ,φ คงที่ และ φ มีคาบ Δ.',eq:'n\\Delta=\\int_{r_n}^{r_e}\\frac{dr}{r\\sqrt{F}},\\qquad F=1-r^2+\\mu/r',derivation:'อนุรักษ์ angular momentum และใช้เส้น null ที่ χ คงที่เพื่อให้ถึงขอบมุม causal. ตรวจด้วย bisection, Darboux checks และ quadrature คนละรูป.',prediction:'echo มาถึงในอนาคต; ขอบเกิดก่อน singularity หรือถูกตัดตามหน้าต่าง curvature. ไม่มี CTC ใน component นี้.',docId:'misner_phase'},
 pulse:{title:'Finite-band scalar probe',status:'Pending Independent Review',postulate:'ordinary minimally coupled test scalar บน induced Misner–AdS₃ metric คงที่; χ-independent modes.',eq:'v^{\\prime\\prime}+(j^2-Q)v=0,\\qquad v=F^{1/4}u',derivation:'ใช้ optical time และเปลี่ยนสนามเพื่อแยก frequency จาก effective potential; เปรียบเทียบ canonical กับ radial-flux formulation.',prediction:'blueshift ไม่ทำให้ Q/j² หายไปในลิมิตที่ตรวจ. ไม่ใช่ detector response หรือ quantum stress tensor.',docId:'misner_probe'},
};
export function Theory({catalog,p,update}:{catalog:Catalog|undefined;p:Input;update:(x:Partial<Input>)=>void}){
 const [id,setId]=useState('budget'),[derivation,setDerivation]=useState(false),d=theories[id],r=engine.route(p);
 const [radius,setRadius]=useState(.8),mu=.02,K=12+6*mu*mu/radius**6;
 return <VStack gap={4}><PageHeader index="06" section="KNOWLEDGE" title="Theory Builder" summary="เปลี่ยนแบบจำลองที่ตรวจและอ่านสมมติฐาน สมการ ขั้นอนุพันธ์ และคำพยากรณ์ โดยไม่ประกอบ geometry ที่เข้ากันไม่ได้."/>
  <HStack gap={1} className="wrap">{Object.entries(theories).map(([k,v])=><Button key={k} label={v.title} variant={k===id?'primary':'secondary'} size="sm" onClick={()=>{setId(k);setDerivation(false);}}/>)}</HStack>
  <section className="columns experiment">
   <Panel code="MODEL / GOVERNING EQUATION" title={d.title} tag={<Status state={d.status}/>}>
    <VStack gap={3}><Text as="p"><strong>Postulate — </strong>{d.postulate}</Text><Formula math={d.eq}/>
    <Text as="p"><strong>Derivation — </strong>{d.derivation}</Text><Text as="p"><strong>Prediction — </strong>{d.prediction}</Text>
    <Button variant="secondary" label={derivation?'ซ่อนเอกสาร':'เปิดอนุพันธ์ต้นฉบับ'} onClick={()=>setDerivation(!derivation)}/></VStack>
   </Panel>
   <Panel code="MODEL / LIVE CHECK" title="ผลจากค่าตัวแปร">
   {id==='budget'?<VStack gap={2}><Control label="เวลาเตรียม T" value={p.T} min={15} max={900} step={.05} unit="s" change={T=>update({T})}/>
     <Metric label="H (ใช้ canonical engine)" value={signed(r.H)} unit="s"/></VStack>:
     id==='shell'?<VStack gap={2}><Control label="Compactness M/a" value={p.compactness} min={0} max={.49} step={.001} digits={3} change={compactness=>update({compactness})}/><Metric label="aσ" value={fixed(engine.shell(p.compactness,p.radius,p.eta).sigmaA,5)}/></VStack>:
     id==='misner'?<VStack gap={2}><Control label="r/L₃ ที่ μ=0.02" value={radius} min={.02} max={.99} step={.001} digits={3} change={setRadius}/><Metric label="K₃ L₃⁴" value={exp(K)}/></VStack>:
     <VStack gap={2}><Text color="secondary">ผลสนามแบบ batch แสดงแยก ไม่สร้างโดเมนหรือพารามิเตอร์เพิ่มในเบราว์เซอร์</Text><Jump to="quantum" label="ดูผล scalar probe"/></VStack>}
   </Panel>
  </section>
  {derivation&&<Panel code="MODEL / SOURCE" title="Derivation source"><Document doc={catalog?.docs.find(x=>x.id===d.docId)}/></Panel>}
 </VStack>;
}
type RingGate={finite_ring_time_symmetric_tube:{critical_ratio:number;case_rows:Array<{tube_over_ring_radius:number;nonnegative_density_excluded:boolean;integrated_density_upper_J_per_m:number}>}};
type AffineLapCase={case:string;delta:number;min_mouth_lap:number;sample_min_exterior_affine_lap:number;baseline_affine_lap:number};
type AbelGate={archive_cases:AffineLapCase[];bounds:Array<{peak_negative_chiral_stress_cap_over_static:number;guaranteed_remaining_lap_fraction:number}>};
type MmpGate={asymptotic_throat_over_exterior_chord:number;asymptotic_fixed_flight_shift_floor:number};
function PhysicalGateReadout(){
 const ring=useAsset<RingGate>('/workspace/results/ring_core_gate.json','json');
 const mmp=useAsset<MmpGate>('/workspace/results/mmp_static_gate.json','json');
 const maeda=useAsset<{samples_in_window:number;min_B_reconstructed_samples:number;static_round_trip_pi_plus_d:number}>('/workspace/results/maeda_round_trip_replay.json','json');
 const abel=useAsset<AbelGate>('/workspace/results/abel_clearance.json','json');
 const [index,setIndex]=useState(1);
 return <VStack gap={2}>
  <AssetView asset={ring}>{data=>{
   const series=data.finite_ring_time_symmetric_tube;
   const row=series.case_rows[Math.min(index,series.case_rows.length-1)];
   return <VStack gap={2}>
    <Formula math={'\\kappa\\int_D\\rho\\,dA\\le 2\\pi\\left(2/\\sqrt{1-(s/a)^2}-3\\right)'}/>
    <Control label="เลือกกรณีท่อ s/a ที่คำนวณแล้ว" value={index} min={0} max={series.case_rows.length-1} step={1} digits={0} change={setIndex}/>
    <Text as="p">s/a = {fixed(row.tube_over_ring_radius,2)} · ขอบบน {exp(row.integrated_density_upper_J_per_m)} J/m · {row.nonnegative_density_excluded?'ตัดแหล่งที่มีความหนาแน่นพลังงานไม่ติดลบ':'ขอบนี้ยังตัดสินไม่ได้'}</Text>
    <Text type="supporting" color="secondary">ใช้กับสไลซ์ time-symmetric ที่ต่อกับริงเดิมก่อนขับ ขอบ s/a = {fixed(series.critical_ratio,5)} ไม่ใช่เวลาเกิด CTC.</Text>
   </VStack>;
  }}</AssetView>
  <AssetView asset={mmp}>{data=><Text>ตัวเทียบ MMP สถิต: เวลาคอ/เส้นภายนอกในลิมิตแบบจำลอง {fixed(data.asymptotic_throat_over_exterior_chord,6)} · ถ้าตรึงเวลาบิน ต้อง advance &gt; {fixed(data.asymptotic_fixed_flight_shift_floor,6)} d/c. ยังไม่มีผลของแรงขับจริง.</Text>}</AssetView>
  <AssetView asset={maeda}>{d=><Text>Maeda · ทวนข้อมูล {d.samples_in_window} จุด: วนกลับเร็วสุดบนหน้าปัดปาก 1 {signed(d.min_B_reconstructed_samples,6)} เทียบสถิต {signed(d.static_round_trip_pi_plus_d,6)} (หน่วยแบบจำลอง · ไม่ใช่การแก้ backreaction ใหม่)</Text>}</AssetView>
  <AssetView asset={abel}>{data=>{
   const representative=data.archive_cases.find(r=>r.case==='R2_d_over_d0_1'&&r.delta===.1);
   const twice=data.bounds.find(r=>r.peak_negative_chiral_stress_cap_over_static===2);
   return <VStack gap={1}>
    {representative&&<Text>นาฬิกาภายนอก · กรณีเดียวกันต่ำสุด {fixed(representative.sample_min_exterior_affine_lap,6)} เทียบสถิต {fixed(representative.baseline_affine_lap,6)} · หน่วยแบบจำลอง</Text>}
    <Text type="supporting" color="secondary">กลับมาหลังส่งทั้งสองนาฬิกา แต่การเปรียบเทียบความเร็วระหว่าง run ต้องใช้มาตรฐานภายนอกเดิม; ไม่รับรองช่วงระหว่างจุดตัวอย่าง</Text>
    {twice&&<Text type="supporting" color="secondary">กรณี Abel vacuum: ถ้าจำกัดยอดความเค้นลบที่ 2 เท่าของฐาน เวลาวนยังต้องเหลือ ≥ {fixed(100*twice.guaranteed_remaining_lap_fraction,2)}% · เป็นเงื่อนไข ไม่ใช่ขีดจริงของ 4 มิติ</Text>}
   </VStack>;
  }}</AssetView>
  <HStack gap={2} className="wrap"><SourceLink href="/workspace/docs/DRIVEN_CLOCK_GATE.md" label="หลักฐานนาฬิกาภายนอกและขอบ stress"/><SourceLink href="/workspace/results/abel_clearance.json" label="ข้อมูล affine และ Abel"/><SourceLink href="/workspace/results/maeda_round_trip_replay.json" label="Maeda replay JSON"/><SourceLink href="/workspace/results/ring_core_gate.json" label="Ring JSON"/><SourceLink href="/workspace/results/mmp_static_gate.json" label="MMP JSON"/><SourceLink href="/workspace/results/clock_ptb_reanalysis.txt" label="PTB: ผลวิเคราะห์นาฬิกาจริง"/><SourceLink href="https://doi.org/10.5281/zenodo.23917339" label="Maeda: preprint แรงขับ" external/></HStack>
 </VStack>;
}
const claims:{id:string;kind:State;title:string;scope:string;doc:string}[]=[
 {id:'D-01',kind:'Mathematically Verified',title:'A finite aperture can flip a route sign',scope:'H จาก −3 s เป็น +2 s ที่ orientation 180° โดยตรึง model parameters; เป็น counterexample ต่อการใช้ระยะศูนย์กลางใน flat transfer model',doc:'aperture'},
 {id:'D-02',kind:'Numerically Supported',title:'Two winding-threshold scalings',scope:'e⁻Δ vs e⁻³Δ เมื่อเปลี่ยนจาก endpoint เป็น diagnostic curvature cut; ทดสอบเฉพาะ chronal branch และไม่มี CTC',doc:'misner_scaling'},
 {id:'D-03',kind:'Mathematically Verified',title:'Polynomial residual in Senjaya Eq. (41)',scope:'แทน lower-branch polynomial ใน cleared equation ได้ −2x²; ไม่ใช่การหักล้าง coupled gravity',doc:'ellis_kg_audit'},
 {id:'D-04',kind:'Hypothesis',title:'Finite-aperture scaling survives smooth matching',scope:'ต้องทดสอบ tangent transport และ ray propagation บน geometry ที่สอดคล้องกัน; ยังไม่ได้รับรอง',doc:'aperture'},
 {id:'D-05',kind:'Speculative',title:'Moving-mouth semiclassical closure',scope:'ยังไม่มี same-exterior solution ที่ระบุทั้ง matching, quantum state และ two event clocks',doc:'phase_protocol'},
 {id:'D-06',kind:'Rejected',title:'A zero Taylor coefficient guarantees truncation',scope:'เฉพาะ lower branch ที่ตรวจ: c₂=0 แต่ c₃=−4/15; ห้ามขยายข้อสรุปเป็นทุก resonance',doc:'ellis_kg_audit'},
 {id:'D-07',kind:'Pending Independent Review',title:'Blueshift is not a uniform eikonal limit',scope:'ผลจาก test field ใน geometry เดิม; ผล wave propagation ยังไม่ได้ตรวจถึง detector และไม่มี external peer review',doc:'misner_probe'},
 {id:'D-08',kind:'Mathematically Verified',title:'Physical route gates: ring source and MMP',scope:'ตัดสสารปกติออกจากแกนริงเฉพาะเรขาคณิตที่ระบุ และคำนวณฐาน MMP สถิตใหม่; ยังไม่มีการส่งบิตย้อนอดีต',doc:'physical_route_gates'},
 {id:'D-09',kind:'Mathematically Verified',title:'FKZ finite core: matter obstruction',scope:'ทุก 0 < R < a: static collar lapse คงที่ไม่ผ่าน WEC และ ultrastatic ไม่ผ่าน NEC; พัลส์ Maxwell เป็น forward control คนละเมตริกกับลูปที่กำหนดไว้',doc:'fkz_finite_core'},
];
export function Discovery({catalog}:{catalog:Catalog|undefined}){
 const [filter,setFilter]=useState('all'),[id,setId]=useState('D-08'),p=claims.find(c=>c.id===id)!;
 const probe=useAsset<ProbeData>('/workspace/results/misner_probe_summary.json','json');
 return <VStack gap={4}><PageHeader index="07" section="KNOWLEDGE" title="Discovery Center" summary="ทะเบียนผลที่แยกสิ่งที่พิสูจน์ สิ่งที่รองรับด้วยการคำนวณ และข้ออ้างที่ยังรอการตรวจอิสระ แต่ละรายการชี้กลับไปยังหลักฐานได้."/>
 <HStack gap={1} className="wrap"><Button label="ทั้งหมด" size="sm" variant={filter==='all'?'primary':'secondary'} onClick={()=>setFilter('all')}/>
 {Array.from(new Set(claims.map(c=>c.kind))).map(k=><Button key={k} label={k} size="sm" variant={filter===k?'primary':'secondary'} onClick={()=>setFilter(k)}/>)}</HStack>
 <Panel code="REG / EVIDENCE" title="Research claims"><Table data={claims.filter(c=>filter==='all'||c.kind===filter)} idKey="id" density="compact" columns={[
  {key:'id',header:'ID'},{key:'title',header:'ข้อค้นพบ',renderCell:c=><Button label={c.title} variant="ghost" size="sm" onClick={()=>setId(c.id)}/>},
  {key:'kind',header:'สถานะหลักฐาน',renderCell:c=><Status state={c.kind}/>},{key:'scope',header:'ขอบเขต'},
 ]}/></Panel>
 <Panel code={p.id+' / INSPECT'} title={p.title} tag={<Status state={p.kind}/>}>
  <VStack gap={2}><Text>{p.scope}</Text>
  {p.doc==='misner_probe'&&<AssetView asset={probe}>{d=><Text>การเปรียบเทียบ solver ทั้งสองให้ max |Δv| = {exp(d.both_formulations_max_mode_abs_agreement_v)} · Wronskian residual = {exp(d.max_relative_wronskian_error)}</Text>}</AssetView>}
  {p.doc==='physical_route_gates'&&<PhysicalGateReadout/>}
  {p.doc==='fkz_finite_core'&&<SourceLink href="/workspace/results/fkz_finite_core.json" label="ผลคำนวณ FKZ JSON"/>}
  <Document doc={catalog?.docs.find(d=>d.id===p.doc)} compact/></VStack>
 </Panel></VStack>;
}
export function Council({catalog}:{catalog:Catalog|undefined}){
 const [id,setId]=useState('council'), all=catalog?.docs.filter(x=>['council','research_log','paper_draft'].includes(x.id))??[];
 return <VStack gap={4}><PageHeader index="08" section="EVIDENCE" title="Scientific Council" summary="อ่านข้อเสนอ ข้อทักท้วง คะแนน และคำตัดสินจากบันทึกเดิม โดยไม่สร้างผู้ประเมินหรือคะแนนใหม่."/>
  <DocsPicker docs={all} selected={id} set={setId}/>
  <Panel code="COUNCIL / SOURCE RECORD" title={id==='council'?'ข้อเสนอและ peer review':id==='research_log'?'บันทึกการค้นและการตัดสินใจ':'ร่างบทความ'} tag={<Status state="Pending Independent Review"/>}>
   <Document doc={all.find(x=>x.id===id)}/>
  </Panel></VStack>;
}
function CitationGraph({center,papers,select}:{center:Paper;papers:Paper[];select:(id:string)=>void}){
 const related=center.relationships.map((rel)=>({rel,paper:papers.find(p=>p.id===rel.paperId)})).filter(x=>x.paper);
 if(!related.length)return <Text color="secondary">ยังไม่มีขอบความสัมพันธ์ที่ตรวจพบในบันทึกสำหรับเปเปอร์นี้</Text>;
 return <VStack gap={2}><figure className="chart"><svg role="img" aria-label="โครงข่ายเปเปอร์จาก Gap Matrix และ Research notes" viewBox="0 0 720 260">
 <rect width="720" height="260" fill="var(--plot-bg)"/>
 {related.map(({rel,paper},i)=>{const a=(i/related.length)*Math.PI*2-.8,x=345+201*Math.cos(a),y=123+78*Math.sin(a);return <g key={rel.paperId}>
  <line x1="345" y1="123" x2={x} y2={y} stroke={rel.kind==='comparison'?'var(--signal-mint)':'var(--signal-gold)'} strokeDasharray={rel.kind==='co-topic'?'4 5':undefined}/>
  <circle cx={x} cy={y} r="7" fill={rel.kind==='comparison'?'var(--signal-mint)':'var(--signal-gold)'}><title>{paper?.title}: {rel.kind}</title></circle>
  <text x={x} y={y+20} textAnchor="middle" fill="var(--plot-ink)">{paper?.authors[0]?.split(' ').at(-1)??'Paper'} {paper?.year}</text>
 </g>;})}
 <circle cx="345" cy="123" r="9" fill="var(--signal-blue)"/><text x="345" y="146" textAnchor="middle" fill="var(--plot-ink)">{center.year} · selected</text>
 </svg></figure>
 <Text type="supporting" color="secondary">เส้นทึบ: comparison · เส้นประ: co-topic · ไม่ใช่การยืนยันการอ้างอิงโดยตรง</Text>
 {related.map(({rel,paper})=><HStack key={rel.paperId} gap={2} className="between wrap"><Button size="sm" variant="ghost" label={paper!.title} onClick={()=>select(rel.paperId)}/><Text size="xsm" type="supporting" color="secondary">{rel.evidence}</Text></HStack>)}
 </VStack>;
}
export function Literature({catalog}:{catalog:Catalog|undefined}){
 const [section,setSection]=useState('papers'),[q,setQ]=useState(''),[era,setEra]=useState('all'),[topic,setTopic]=useState('all'),[id,setId]=useState(()=>new URLSearchParams(window.location.search).get('paper')??''),[copied,setCopied]=useState(''); 
 const papers=catalog?.papers??[], selected=papers.find(x=>x.id===id)??papers[0];
 const topics=(catalog?.topics??[]) as {id:string;label:string}[];
 const filter=useMemo(()=>papers.filter(p=>(era==='all'||(era==='recent'?p.year>=2020:p.year<2020))&&(topic==='all'||p.topics.includes(topic))&&
   q.toLowerCase().trim().split(/\s+/).every(k=>([p.title,p.year,p.doi,...p.authors,...p.topics].join(' ').toLowerCase().includes(k)))),[papers,era,topic,q]);
 const paperHref=(key:string)=>'/?paper='+encodeURIComponent(key)+'#literature';
 const selectPaper=(key:string)=>{setId(key);setCopied('');history.replaceState(null,'',paperHref(key));};
 const cite=selected?[selected.authors.join('; '),selected.title,'('+selected.year+')',selected.doi?'DOI '+selected.doi:null].filter(Boolean).join('. '):'';
 return <VStack gap={4}><PageHeader index="09" section="KNOWLEDGE" title="Literature Explorer" summary="ค้นจากชื่อ ผู้แต่ง ปี และ DOI. เปิดสำเนา PDF จากคลังออฟไลน์ อ่าน Gap Matrix หรือดูความสัมพันธ์ที่พบในบันทึก."/>
 <Choices label="โหมด Literature Explorer" value={section} set={setSection} options={[{id:'papers',label:'คลังเปเปอร์'},{id:'network',label:'Citation network'},{id:'matrix',label:'Gap Matrix'}]}/>
 {section==='matrix'?<Panel code="LIB / GAP" title="Research Gap Matrix"><Document doc={catalog?.docs.find(d=>d.id==='gap_matrix')}/></Panel>:<>
 {section==='papers'&&<Panel code="LIB / CATALOG" title="Published studies และ arXiv" tag={<Text>{filter.length}/{papers.length} รายการ</Text>}><VStack gap={2}>
  <HStack gap={2} className="filter-rail">
   <TextInput label="ค้นคลังเปเปอร์" placeholder="ชื่อ ผู้แต่ง ปี หรือ DOI…" startIcon={<Search size={16}/>} value={q} onChange={setQ}/>
   <Choices label="ช่วงปี" value={era} set={setEra} options={[{id:'all',label:'ทุกปี'},{id:'recent',label:'2020+'},{id:'legacy',label:'ก่อน 2020'}]}/>
  </HStack>
  <HStack gap={1} className="wrap"><Button size="sm" label="ทุกหัวข้อ" variant={topic==='all'?'primary':'ghost'} onClick={()=>setTopic('all')}/>
   {topics.map(t=><Button key={t.id} size="sm" label={t.label} variant={topic===t.id?'primary':'ghost'} onClick={()=>setTopic(t.id)}/>)}</HStack>
  <section className="table-scroll catalog-scroll" tabIndex={0} aria-label="เลื่อนตารางคลังเปเปอร์แนวนอน"><Table data={filter} idKey="id" density="compact" hasHover columns={[
   {key:'title',header:'ชื่อเปเปอร์',width:proportional(5,{minWidth:180}),renderCell:p=><Link href={paperHref(p.id)} size="sm" onClick={e=>{
    if(e.ctrlKey||e.metaKey||e.shiftKey||e.altKey)return;
    e.preventDefault();selectPaper(p.id);document.getElementById('paper-inspector')?.scrollIntoView({block:'nearest'});
   }}>{p.title}</Link>},
   {key:'year',header:'ปี',width:proportional(1,{minWidth:56})},{key:'authors',header:'ผู้แต่ง',width:proportional(3,{minWidth:138}),renderCell:p=>p.authors.join(', ')},
   {key:'path',header:'หลักฐาน',width:proportional(1.5,{minWidth:90}),renderCell:p=><SourceLink href={p.path} label={'PDF · '+p.pages+' หน้า'} external/>},
  ]}/></section>
  {!filter.length&&<Text color="secondary">ไม่พบผลตามตัวกรองปัจจุบัน</Text>}
 </VStack></Panel>}
 {selected&&<section id="paper-inspector"><Panel code="LIB / INSPECT" title={selected.title}><VStack gap={2}>
  <Text as="p" color="secondary">{selected.authors.join(', ')} · {selected.year} · {selected.version} · {selected.pages} หน้า</Text>
  <HStack gap={2} className="wrap">
   <Button label="เปิด PDF ออฟไลน์" href={selected.path} variant="primary" icon={<FileText size={16}/>}/>
   {selected.doi&&<Button label="เปิด DOI" href={fromDOI(selected.doi)} variant="secondary" icon={<ExternalLink size={15}/>}/>}
   <Button label={copied===selected.id?'คัดลอกแล้ว':'คัดลอก Citation'} variant="ghost" icon={copied===selected.id?<Check size={15}/>:<Copy size={15}/>} onClick={()=>{navigator.clipboard.writeText(cite).then(()=>setCopied(selected.id),()=>setCopied('clipboard-error'));}}/>
  </HStack>
  <Text type="supporting" color="secondary">{copied==='clipboard-error'?'อยู่ในโหมดที่เขียน clipboard ไม่ได้ เลือกข้อความด้านล่างเพื่อคัดลอก':cite}</Text>
  {section==='network'?<CitationGraph center={selected} papers={papers} select={selectPaper}/>:<Button size="sm" label="ดูความสัมพันธ์ของเปเปอร์นี้" variant="ghost" onClick={()=>setSection('network')}/>}
  </VStack></Panel></section>}
 </>}</VStack>;
}
export function Verify({catalog}:{catalog:Catalog|undefined}){
 const old=useAsset('/workspace/results/verification.txt'),ellis=useAsset<EllisData>('/workspace/results/ellis_kg.json','json'),probe=useAsset<ProbeData>('/workspace/results/misner_probe_summary.json','json');
 const prove=useAsset<Record<string,unknown>>('/workspace/results/event_order.json','json');
 const testLog=useAsset('/evidence/research-regression.txt');
 const get=(x:string,r:RegExp)=>x.match(r)?.[1]??'—';
 return <VStack gap={4}><PageHeader index="10" section="EVIDENCE" title="Verification Center" summary="ตรวจคำสั่งที่รันจริง ผลคำนวณ residual และความลู่เข้าจากไฟล์ต้นทาง. สถานะ verified จำกัดเฉพาะ check ที่รายงาน."/>
 <AssetView asset={old}>{log=><HStack gap={0} className="metric-strip">
  <Metric label="PYTHON / BASELINE LOG" value={get(log,/Ran (\d+) tests/)} note="จาก verification.txt เดิม"/>
  <Metric label="JAVASCRIPT / BASELINE" value={get(log,/# pass (\d+)/)} note="Node test output"/>
  <Metric label="PDF IN SNAPSHOT" value={catalog?.papers.length??'—'} note="SHA-256 ตาม manifest"/>
  <Metric label="BRANCH COMPARISON" value={prove.data?'แยก':'—'} note="ห้ามหักเวลา CTC คนละ geometry"/>
 </HStack>}</AssetView>
 <section className="columns">
 <Panel code="CHECK / RESIDUAL" title="Exact polynomial audit"><AssetView asset={ellis}>{d=><VStack gap={2}>
  <Formula math={'\\mathcal L[1-2x]='+d.cleared_residual_low_to_high[2]+'x^2'}/>
  <Text>c₃ = {d.actual_regular_series[3]} · เปรียบเทียบ grid {d.finite_box_lowest_omega_squared.length} ชุด</Text>
  <Table density="compact" idKey={x=>x.cells+'/'+x.halfwidth_b0+'/'+x.mu_b0+'/'+x.ell} data={d.finite_box_lowest_omega_squared.filter(x=>x.ell===0&&x.mu_b0===0)} columns={[{key:'halfwidth_b0',header:'half width'},{key:'cells',header:'cells'},{key:'lambda_b0_squared',header:'lowest λ',renderCell:x=>fixed(x.lambda_b0_squared,8)}]}/>
 </VStack>}</AssetView></Panel>
 <Panel code="CHECK / INDEPENDENT NUMERICS" title="Solver agreement และ convergence">
  <AssetView asset={probe}>{d=><VStack gap={2}><Metric label="MAX |Δv| (SOLVER PAIR)" value={exp(d.both_formulations_max_mode_abs_agreement_v)}/><Metric label="WRONSKIAN REL. ERROR" value={exp(d.max_relative_wronskian_error)}/><Text type="supporting" color="secondary">เปรียบเทียบวิธีคำนวณภายใน ไม่ใช่การยืนยันโดยผู้ตรวจภายนอก</Text></VStack>}</AssetView>
 </Panel>
 </section>
 <Panel code="CHECK / EXECUTION RECORDS" title="ผลรันดิบและวิธีทำซ้ำ"><VStack gap={2}>
  <HStack gap={2} className="wrap"><SourceLink href="/workspace/results/verification.txt" label="Verification log เดิม"/><SourceLink href="/evidence/research-regression.txt" label="Regression รอบ CHRONOS-X"/><SourceLink href="/workspace/docs/README.md" label="คำสั่งทำซ้ำ original"/></HStack>
  <AssetView asset={testLog}>{log=><pre className="log" tabIndex={0}>{log}</pre>}</AssetView>
 </VStack></Panel>
 </VStack>;
}
