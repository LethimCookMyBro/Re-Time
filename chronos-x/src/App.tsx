import {useEffect,useMemo,useState} from 'react';
import {AppShell} from '@astryxdesign/core/AppShell';
import {TopNav} from '@astryxdesign/core/TopNav';
import {SideNav,SideNavHeading,SideNavItem,SideNavSection} from '@astryxdesign/core/SideNav';
import {Button} from '@astryxdesign/core/Button';
import {Text,Heading} from '@astryxdesign/core/Text';
import {VStack,HStack} from '@astryxdesign/core/Layout';
import {StatusDot} from '@astryxdesign/core/StatusDot';
import {Table} from '@astryxdesign/core/Table';
import {Activity,BookOpen,Box,FlaskConical,GitBranch,Layers,LayoutDashboard,Orbit,Route,Search,ShieldCheck,Users,Workflow} from 'lucide-react';
import {engine,initial,signed,exp,type Input,type Route as ModelRoute} from './engine';
import {useAsset,type Catalog} from './data';
import {AssetView,Jump,Metric,Panel,SourceLink,Status,type State} from './ui';
import {Minkowski,PlotLegend} from './plots';
import {Chronology,Spacetime,Explorer,Quantum} from './Experiments';
import {Theory,Discovery,Council,Literature,Verify,type ProbeData} from './Knowledge';

const groups=[
 {label:'MISSION CONTROL',items:[{id:'overview',label:'Research Overview',Icon:LayoutDashboard},{id:'spacetime',label:'Spacetime Laboratory',Icon:Box}]},
 {label:'EXPERIMENTS',items:[{id:'chronology',label:'Chronology Simulator',Icon:Route},{id:'explorer',label:'Parameter Space Explorer',Icon:Layers},{id:'quantum',label:'Quantum & Stability',Icon:Activity},{id:'theory',label:'Theory Builder',Icon:Workflow}]},
 {label:'RESEARCH RECORD',items:[{id:'discovery',label:'Discovery Center',Icon:FlaskConical},{id:'council',label:'Scientific Council',Icon:Users},{id:'literature',label:'Literature Explorer',Icon:BookOpen},{id:'verification',label:'Verification Center',Icon:ShieldCheck}]},
] as const;
const pages=groups.flatMap(g=>[...g.items]);
type Page=typeof pages[number]['id'];
const locationPage=():Page=>pages.find(x=>x.id===window.location.hash.slice(1))?.id??'overview';
const research:{branch:string;result:string;state:State;page:Page}[]=[
 {branch:'01 / Parked route',result:'งบเวลา +13 s ในแบบจำลอง reduced; ตรวจ null boundary แยก',state:'Mathematically Verified',page:'chronology'},
 {branch:'02 / Misner–AdS',result:'ลำดับการรับ null echo และขีดตัดความโค้งใน exact background',state:'Numerically Supported',page:'quantum'},
 {branch:'03 / KG wave probe',result:'ทดสอบเงื่อนไข eikonal จาก blueshift ด้วยสอง solver',state:'Numerically Supported',page:'discovery'},
 {branch:'04 / Semiclassical backreaction',result:'ยังไม่คำนวณ ⟨Tμν⟩ren และไม่สรุป chronology protection',state:'Pending Independent Review',page:'council'},
];
function Overview({p,r,catalog}:{p:Input;r:ModelRoute;catalog:Catalog|undefined}){
 const probe=useAsset<ProbeData>('/workspace/results/misner_probe_summary.json','json');
 const base=engine.route();
 const baseline=Object.keys(p).every(key=>p[key as keyof Input]===engine.DEFAULT[key as keyof Input]);
 return <VStack gap={5}>
  <header className="overview-title"><VStack gap={1}>
   <HStack gap={2} align="center" className="wrap"><Text type="code" className="eyebrow">01 / RESEARCH OVERVIEW</Text><span className="rule-chip">GENERAL RELATIVITY · QFT</span></HStack>
   <Heading level={1} type="display-2" className="page-title">Causality workbench<span className="title-period">.</span></Heading>
   <Text as="p" color="secondary" className="page-deck">สำรวจว่าเส้นเหตุ–ผลเริ่มปิดตรงไหน และแบบจำลองยังน่าเชื่อถือถึงจุดนั้นหรือไม่</Text>
  </VStack><HStack gap={1} className="wrap"><Jump to="chronology" label="เปิด Simulator" primary/><Jump to="verification" label="ตรวจหลักฐาน"/></HStack></header>
  <section className="columns overview-grid">
   <Panel code="01 / LIVE TELEMETRY" title="Spacetime trajectory" tag={<span className="rule-chip">t–x / EXTERIOR CHART</span>}>
    <Minkowski route={r} compact/>
    <PlotLegend keys={[{className:'lilac dashed',label:'จับคู่ผ่านคอ'},{className:'gold',label:'ขากลับภายนอก'},{className:'mint',label:'รอที่ A / ขอบแสง'}]}/>
   </Panel>
   <Panel code="02 / TEMPORAL BUDGET" title="Mouth A · return" tag={<span className="rule-chip">{baseline?'BASELINE':'CUSTOM'}</span>}>
    <VStack gap={3} className="hero-instrument">
     <div className="hero-reading" data-testid="overview-budget"><span>{signed(r.H)}</span><small> s</small></div>
     <VStack gap={1}><Text as="p" color="secondary">{r.H>engine.EPS?'กลับถึง A ก่อนเหตุการณ์ออกใน chart ภายนอก':r.H<-engine.EPS?'กลับถึง A หลังเหตุการณ์ออกใน chart ภายนอก':'กลับถึงเหตุการณ์ออกพอดีในแบบจำลอง'}</Text>
     <Status state="Mathematically Verified"/></VStack>
     <div className="hero-pairs">
      <Metric label="A / BASELINE" value={signed(base.H)} unit="s"/>
      <Metric label="NULL MARGIN" value={signed(r.Hnull)} unit="s"/>
     </div>
     <p className="scope-note">ค่าเวลาเกิดจากแบบจำลองที่กำหนดรูหนอนไว้ล่วงหน้า ไม่ใช่หลักฐานว่ามีรูหนอนหรือ CTC ในธรรมชาติ</p>
    </VStack>
   </Panel>
  </section>
  <section className="columns overview-lower">
   <Panel code="03 / EVIDENCE REGISTER" title="Research branches">
    <div className="table-scroll"><Table density="compact" idKey={x=>x.branch} data={research} columns={[
     {key:'branch',header:'BRANCH',renderCell:x=><SourceLink href={'#'+x.page} label={x.branch}/>},
     {key:'result',header:'SCOPE'},
     {key:'state',header:'EVIDENCE',renderCell:x=><Status state={x.state}/>},
    ]}/></div>
   </Panel>
   <Panel code="04 / NEW BENCHMARK" title="Misner KG wave probe" tag={<GitBranch size={16} aria-hidden/>}>
    <AssetView asset={probe}>{d=><VStack gap={2}>
     <Text as="p" color="secondary">ยิ่งใกล้รอบสุดท้าย local frequency ยิ่งสูงขึ้น แต่ไม่รับประกันว่า eikonal error จะลดเป็นศูนย์อย่างสม่ำเสมอในโหมดที่ทดสอบ</Text>
     <Metric label="MAX SOLVER DISAGREEMENT" value={exp(d.both_formulations_max_mode_abs_agreement_v)}/>
     <SourceLink href="#discovery" label="อ่าน derivation และผลดิบ"/>
    </VStack>}</AssetView>
   </Panel>
  </section>
  <footer className="workspace-footer"><Text type="code" color="secondary">CHRONOS-X / LOCAL RESEARCH WORKSTATION</Text><Text type="supporting" color="secondary">{catalog?catalog.papers.length+' PDFs · '+catalog.docs.length+' research documents · '+catalog.results.length+' datasets/logs':'กำลังโหลดแค็ตตาล็อกหลักฐาน'}</Text></footer>
 </VStack>;
}
export default function App(){
 const [page,setPage]=useState<Page>(locationPage),[p,set]=useState(initial);
 const {data:catalog}=useAsset<Catalog>('/workspace/catalog.json','json');
 const r=useMemo(()=>engine.route(p),[p]);
 const update=(next:Partial<Input>)=>set(old=>{const x={...old,...next};return {...x,nullThroat:Math.min(x.nullThroat,x.throat)};});
 useEffect(()=>{
  const onHash=()=>{setPage(locationPage());window.scrollTo({top:0,behavior:'instant'});};
  const onKey=(e:KeyboardEvent)=>{if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='k'){e.preventDefault();window.location.hash='literature';if(locationPage()==='literature')window.setTimeout(()=>document.querySelector<HTMLInputElement>('input[type=search], input[placeholder]')?.focus(),75);}};
  window.addEventListener('hashchange',onHash);window.addEventListener('keydown',onKey);
  return ()=>{window.removeEventListener('hashchange',onHash);window.removeEventListener('keydown',onKey);};
 },[]);
 useEffect(()=>{document.title='CHRONOS-X · '+pages.find(x=>x.id===page)?.label;},[page]);
 const side=<SideNav header={<SideNavHeading heading="CHRONOS-X" superheading="PROJECT CHRONOS" subheading="Research workbench" icon={<Orbit size={24}/>} headingHref="#overview"/>}
  footer={<section className="nav-footer"><HStack align="center" gap={1}><StatusDot variant="success" label="Local snapshot"/><Text type="supporting" size="xsm">LOCAL SNAPSHOT</Text></HStack></section>}>
  {groups.map(g=><SideNavSection key={g.label} title={g.label}>{g.items.map(x=><SideNavItem key={x.id} label={x.label} href={'#'+x.id} isSelected={page===x.id} icon={<x.Icon size={16}/>} />)}</SideNavSection>)}
 </SideNav>;
 const top=<TopNav label="แถบเครื่องมือ" heading={<a className="top-brand" href="#overview"><Orbit size={21} aria-hidden/> CHRONOS<span>‑X</span></a>}
  startContent={<Text type="code" color="secondary" className="top-crumb">/ &nbsp; {pages.find(x=>x.id===page)?.label.toUpperCase()}</Text>}
  endContent={<HStack gap={2} align="center"><span className="top-status"><StatusDot variant="success" label="Local workspace"/> LOCAL</span><Button href="#literature" size="sm" variant="secondary" icon={<Search size={15}/>} label="ค้นคลังเปเปอร์" tooltip="ค้นคลังเปเปอร์ · Ctrl+K"/></HStack>}/>;
 const caseProps={p,update,reset:()=>set(initial())};
 const view={overview:<Overview p={p} r={r} catalog={catalog}/>,chronology:<Chronology {...caseProps}/>,spacetime:<Spacetime {...caseProps}/>,explorer:<Explorer {...caseProps}/>,quantum:<Quantum {...caseProps}/>,
  theory:<Theory {...caseProps} catalog={catalog}/>,discovery:<Discovery catalog={catalog}/>,council:<Council catalog={catalog}/>,literature:<Literature catalog={catalog}/>,verification:<Verify catalog={catalog}/>};
 return <AppShell topNav={top} sideNav={side} height="auto" variant="wash"><section className="workspace" key={page} data-workspace={page}>{view[page]}</section></AppShell>;
}
