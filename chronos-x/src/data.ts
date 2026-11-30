import {useEffect,useState} from 'react';
export type Relation = {paperId:string;kind:'comparison'|'co-topic'|'citation';evidence:string};
export type Paper = {id:string;title:string;authors:string[];year:number;doi:string|null;path:string;source:string;version:string;pages:number;bytes:number;sha256:string;topics:string[];relationships:Relation[]};
export type Doc = {id:string;title:string;path:string;bytes:number;sha256:string;links:{source:string;target:string|null}[]};
export type Evidence = {id:string;title:string;path:string;format:string;bytes:number;sha256:string};
export type Catalog={schemaVersion:number;papers:Paper[];docs:Doc[];results:Evidence[];topics?:unknown};
export type Threshold={kmax:number|null;n:number;critical_mu:number;ratio_to_previous:number|null;leading_asymptotic_mu:number;r_edge:number};
export type PhaseRow={mu:number;kmax:number|null;theta:number;count:number;status:string;time:number|null};
export type MisnerData={source:string;phase_rows:number;darboux_count_confirmed:number;normalization:{period:number;alpha:number;r_start:number};thresholds:Threshold[];example:{mu:number;receiver_time_to_singular_limit:number;same_observer:Record<string,{status:string;received_k?:number;receiver_elapsed_proper_time:number|null}>};validation:Record<string,unknown>};
export type Batch={baseline:{impulsive:{budget_s:number;lag_s:number};finite:{budget_s:number;lag_s:number}};exploration:{grid:Record<string,number>;lhs:Record<string,number>;fixed_pareto_count:number;exploratory_pareto_count:number};local_uncertainty:{spearman_budget:Record<string,number>;budget_s_quantiles:Record<string,number>};physical_bridge_gates:Record<string,string>;validation:Record<string,unknown>};
export type EllisData={source_doi:string;actual_regular_series:string[];cleared_residual_low_to_high:string[];finite_box_lowest_omega_squared:{halfwidth_b0:number;cells:number;mu_b0:number;ell:number;lambda_b0_squared:number}[];scope:string};
export type Asset<T>={data?:T;error?:string;loading:boolean};
const session = new Map<string,unknown>();
export function useAsset<T=string>(url:string|undefined,format:'json'|'text'='text'):Asset<T>{
 const [state,setState]=useState<Asset<T>>({loading:!!url});
 useEffect(()=>{
  if(!url){setState({loading:false});return;}
  const key=format+':'+url;
  if(session.has(key)){setState({data:session.get(key) as T,loading:false});return;}
  const controller=new AbortController();
  setState({loading:true});
  fetch(url,{signal:controller.signal}).then(async r=>{
   if(!r.ok)throw new Error('HTTP '+r.status);
   if(format==='json')return r.json() as Promise<T>;
   const t=await r.text();
   if(t.trimStart().startsWith('<!doctype html>'))throw new Error('ไม่พบไฟล์ต้นทางใน snapshot');
   return t as T;
  }).then(d=>{if(!controller.signal.aborted){session.set(key,d);setState({data:d,loading:false});}},
       e=>{if(!controller.signal.aborted)setState({error:e instanceof Error?e.message:String(e),loading:false});});
  return ()=>controller.abort();
 },[url,format]);
 return state;
}
export function csvRows(text:string){
 // Published machine CSVs in these views are numeric or controlled identifiers; quoted fields stay intact.
 const read=(s:string)=>{const out:string[]=[];let a='',quoted=false;for(let i=0;i<s.length;i++){const c=s[i];if(c==='"'){if(quoted&&s[i+1]==='"'){a+='"';i++;}else quoted=!quoted;}else if(c===','&&!quoted){out.push(a);a='';}else a+=c;}out.push(a);return out;};
 const [head,...lines]=text.trim().split(/\r?\n/);const keys=read(head.replace(/^\uFEFF/,''));
 return lines.map(line=>Object.fromEntries(read(line).map((x,i)=>[keys[i],x])));
}
export const parsePhase=(s:string):PhaseRow[]=>csvRows(s).map(x=>({mu:+x.mu,kmax:x.kmax?+x.kmax:null,theta:+x.theta,count:+x.echo_count_strict,status:x.first_echo_status,time:x.first_echo_receiver_proper_time?+x.first_echo_receiver_proper_time:null}));
export const fromDOI=(doi:string)=>'https://doi.org/'+doi;
export function downloadJSON(value:unknown,name:string){
 const url=URL.createObjectURL(new Blob([JSON.stringify(value,null,2)],{type:'application/json'}));
 const a=document.createElement('a');a.href=url;a.download=name;a.click();
 window.setTimeout(()=>URL.revokeObjectURL(url),1500);
}
