import type { ReactNode } from 'react';
import { Button } from '@astryxdesign/core/Button';
import { Heading, Text } from '@astryxdesign/core/Text';
import { VStack, HStack } from '@astryxdesign/core/Layout';
import { StatusDot } from '@astryxdesign/core/StatusDot';
import { Slider } from '@astryxdesign/core/Slider';
import { SegmentedControl, SegmentedControlItem } from '@astryxdesign/core/SegmentedControl';
import { Link } from '@astryxdesign/core/Link';
import katex from 'katex';
import { ArrowUpRight, FileText } from 'lucide-react';
import ReactMarkdown from 'react-markdown';
import remarkGfm from 'remark-gfm';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';
import { useAsset, type Asset, type Doc } from './data';

export type State = 'Mathematically Verified'|'Numerically Supported'|'Hypothesis'|'Speculative'|'Rejected'|'Pending Independent Review';
const tones:Record<State,'success'|'warning'|'error'|'accent'|'neutral'>={'Mathematically Verified':'success','Numerically Supported':'accent','Hypothesis':'warning','Speculative':'neutral','Rejected':'error','Pending Independent Review':'warning'};
export function Status({state}:{state:State}){ return <HStack gap={1} align="center" className="status"><StatusDot variant={tones[state]} label={state}/><Text type="supporting" size="xsm">{state}</Text></HStack>; }
export function PageHeader({index,section,title,summary,action}:{index:string;section:string;title:string;summary:string;action?:ReactNode}){
 return <header className="page-header"><VStack gap={1}><Text type="code" className="eyebrow">{index} / {section}</Text><Heading level={1} type="display-2" className="page-title">{title}</Heading><Text as="p" color="secondary" className="page-deck">{summary}</Text></VStack>{action}</header>;
}
export function Panel({code,title,tag,children,naked=false}:{code:string;title:string;tag?:ReactNode;children:ReactNode;naked?:boolean}){
 return <section className={'instrument '+(naked?'flat':'')}><header className="instrument-head"><VStack gap={0.5}><Text type="code" className="eyebrow">{code}</Text><Heading level={2}>{title}</Heading></VStack>{tag}</header>{children}</section>;
}
export function Metric({label,value,unit,note,tone}:{label:string;value:ReactNode;unit?:string;note?:string;tone?:string}){
 return <section className="metric"><Text type="code" size="xsm" color="secondary">{label}</Text><HStack gap={1} align="end"><strong className={'metric-number '+(tone||'')}>{value}</strong>{unit&&<Text color="secondary" type="supporting">{unit}</Text>}</HStack>{note&&<Text type="supporting" color="secondary">{note}</Text>}</section>;
}
export function Jump({to,label,primary=false}:{to:string;label:string;primary?:boolean}){ return <Button href={'#'+to} label={label} variant={primary?'primary':'secondary'} icon={<ArrowUpRight size={16}/>}/>;}
export function SourceLink({href,label='เปิดหลักฐาน',external=false}:{href:string;label?:string;external?:boolean}){return <Link href={href} {...(external?{target:'_blank',rel:'noreferrer'}:{})}>{label}</Link>;}
export function Control({label,value,min,max,step=1,unit='',digits=2,change}:{label:string;value:number;min:number;max:number;step?:number;unit?:string;digits?:number;change:(v:number)=>void}){
 return <Slider label={label} value={value} min={min} max={Math.max(max,min+step)} step={step} onChange={change} valueDisplay="text" formatValue={v=>v.toFixed(digits)+(unit?' '+unit:'')}/>;
}
export function Choices({label,value,set,options}:{label:string;value:string;set:(v:string)=>void;options:{id:string;label:string}[]}){
 return <SegmentedControl label={label} value={value} onChange={set} size="sm">{options.map(x=><SegmentedControlItem key={x.id} value={x.id} label={x.label}/>)}</SegmentedControl>;
}
export function Formula({math,display=true}:{math:string;display?:boolean}){
 const source=katex.renderToString(math,{displayMode:display,throwOnError:false,strict:'ignore',trust:false});
 return <figure className="equation" aria-label="สมการ"><section dangerouslySetInnerHTML={{__html:source}}/></figure>;
}
export function AssetView<T>({asset,children}:{asset:Asset<T>;children:(data:T)=>ReactNode}){
 if(asset.loading)return <Text role="status" color="secondary">กำลังอ่าน snapshot ที่บันทึกบนเครื่อง…</Text>;
 if(!asset.data)return <Text role="status" color="secondary">{asset.error?'อ่านหลักฐานไม่ได้: '+asset.error:'ยังไม่มีข้อมูลที่ผ่านการตรวจสำหรับมุมมองนี้'}</Text>;
 return children(asset.data);
}
export function DocsPicker({docs,selected,set}:{docs:Doc[];selected:string;set:(id:string)=>void}){
 return <HStack gap={1} className="wrap">{docs.map(d=><Button key={d.id} label={d.id.replace(/[_-]/g,' ').toUpperCase()} size="sm" variant={d.id===selected?'primary':'secondary'} icon={<FileText size={14}/>} onClick={()=>set(d.id)}/>)}</HStack>;
}
function normalizeMath(md:string){
 let fence=false;return md.split('\n').map(l=>{
  if(/^(?:~~~|[\x60]{3})/.test(l.trim()))fence=!fence;
  return fence?l:l.replace(/\\\(/g,'$').replace(/\\\)/g,'$').replace(/^\s*\\[\[\]]\s*$/,'$$$$');
 }).join('\n');
}
export function Document({doc,compact=false}:{doc:Doc|undefined;compact?:boolean}){
 const asset=useAsset(doc?.path);
 return <AssetView asset={asset}>{md=><article className={"document "+(compact?'limited':'')}>
   <ReactMarkdown remarkPlugins={[remarkGfm,remarkMath]} rehypePlugins={[rehypeKatex]}
    urlTransform={(url)=>{if(url.startsWith('#')||/^https?:\/\//i.test(url))return url;return doc?.links.find(l=>l.source===url)?.target??'#document-reference';}}
    components={{h1:({children})=><h3>{children}</h3>,h2:({children})=><h4>{children}</h4>,h3:({children})=><h5>{children}</h5>,
      img:({alt})=><Text type="supporting" color="secondary">{alt||'ภาพในต้นฉบับ'}</Text>,
      a:({href,children})=><Link href={href??'#document-reference'} {...(/^https?:\/\//.test(href??'')?{target:'_blank',rel:'noreferrer'}:{})}>{children}</Link>}}>
      {normalizeMath(md)}
    </ReactMarkdown>
    <footer id="document-reference"><SourceLink href={doc!.path} label="เปิดต้นฉบับ Markdown"/></footer>
   </article>}</AssetView>;
}
