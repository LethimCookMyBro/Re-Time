(() => {
'use strict';
const m=window.Chronos, $=id=>document.getElementById(id);
const C='#7ce6ff', W='#d1e3fb', V='#c2a3ff', A='#ffb970', G='#75edbd', dim='#8097b3', bg='#091220', rule='#1b2c43';
const p={...m.DEFAULT};
const fmt=(x,n=2)=>Math.abs(x)<1e-8?(0).toFixed(n):x.toFixed(n);
const signed=(x,n=2)=>Math.abs(x)<1e-8?(0).toFixed(n):(x>0?'+':'−')+Math.abs(x).toFixed(n);
const gS=(x,n=3)=>x.toPrecision(n);
const chunks=[
 ['sliders',[
  ['v','ความเร็วปาก A ตอนเตรียม','c',0,.98,.001,3],['T','เวลาเตรียม T','s',15,900,.05,2],
  ['L','ระยะปาก A ↔ B','light-s',1,300,.1,1],['throat','เวลาข้ามคอ เส้นทางที่เลือก','s',.1,150,.1,1],
  ['u','ความเร็วผู้เดินทางขากลับ','c',.05,.999,.001,3]
 ]],
 ['accelControl',[['accel','เพดาน proper acceleration / c','s⁻¹',0,.5,.001,3]]],
 ['advanced',[
  ['nullThroat','เวลาเร็วสุดผ่านคอ (สมมติ)','s',0,150,.1,1],['dwell','ช่วงจอดเทียบศักย์ T_g','s',0,600,1,0],
  ['lapse','lapse ratio α_A / α_B','',.1,1.35,.01,2],['park','ปาก A จอดนิ่งก่อนออก','s',0,1200,1,0]
 ]],
 ['shellControls',[
  ['compactness','ความกะทัดรัด GM/(ac²)','',0,.49,.001,3],
  ['radius','รัศมีคอ a','m',1,1000,1,0],['eta','ความชันสมการสถานะ η','',-1,8,.01,2]
 ]]
];
const inputs=new Map();
for(const [target,rows] of chunks){
 for(const [key,name,unit,min,max,step,prec] of rows){
  const row=document.createElement('div');row.className='input-line';
  row.innerHTML='<label for="'+key+'"><span>'+name+'</span><output id="'+key+'Out" for="'+key+'"></output></label><input type="range" id="'+key+'" min="'+min+'" max="'+max+'" step="'+step+'" value="'+p[key]+'">';
  $(target).append(row);inputs.set(key,{unit,prec,min,max,step});
  $(key).addEventListener('input',()=>{
   p[key]=Number($(key).value);
   if(key==='throat'&&p.nullThroat>p.throat) apply('nullThroat',p.throat);
   if(key==='nullThroat'&&p.nullThroat>p.throat) apply('nullThroat',p.throat);
   queue(true);
  });
 }
}
function apply(key,val){
 if(key==='profile'){p.profile=val;$('profile').value=val;}
 else {$(key).value=String(val); p[key]=Number($(key).value);}
}
function controls(){
 $('nullThroat').max=p.throat;
 $('accelControl').hidden=p.profile!=='bounded';
 for(const [key,{unit,prec}] of inputs){
  $(key+'Out').textContent=fmt(p[key],prec)+(unit?' '+unit:'');
 }
}
let r, phase=0, playStart=null, anim=null, dirty=false, sweep=null, scanKey='', tick=null, lastAnnounce='';
const line=(x1,y1,x2,y2,stroke,width=1,dash='',attr='')=>'<line x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+'" stroke="'+stroke+'" stroke-width="'+width+'" '+(dash?'stroke-dasharray="'+dash+'" ':'')+attr+'/>';
const label=(x,y,s,fill=W,attr='')=>'<text x="'+x+'" y="'+y+'" fill="'+fill+'" font-size="12" font-family="system-ui,sans-serif" '+attr+'>'+s+'</text>';
const dot=(x,y,fill,radius=5)=>'<circle cx="'+x+'" cy="'+y+'" fill="'+fill+'" r="'+radius+'"/>';
const base=(w,h)=>'<rect width="'+w+'" height="'+h+'" fill="'+bg+'"/>';
const marker=(id,fill)=>'<marker id="'+id+'" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0 0L10 5L0 10Z" fill="'+fill+'"/></marker>';
const arr=id=>'marker-end="url(#'+id+')"';
const fillUR=(x,y,txt)=>label(x,y,txt,dim,'text-anchor="end"');
const niceStep= (range, target=6)=>{const y=range/target, d=10**Math.floor(Math.log10(y));return [1,2,5,10].map(z=>z*d).find(z=>z>=y);};
function phaseInfo(){
 if(phase<.28){const q=phase/.28; return [p.L*q,r.exit*q,phase<.02?'A · ออกเดินทาง':'A → B · ผ่านคอ (chart แยก)',V];}
 if(phase<.77||r.H<=m.EPS||!r.parkedRoute){const q=Math.min(1,(phase-.28)/.49); return [p.L*(1-q),r.exit+q*r.duration,q===1?'A · กลับถึง':'B → A · ขากลับภายนอก',A];}
 const q=(phase-.77)/.23;
 return [0,r.arrival*(1-q),q>=.999?'A · วงปิด':'A · รอให้ถึงเวลาออก',G];
}
let project=null,timeX=null;
function diagram(){
 const minT=Math.min(0,r.exit,r.arrival,r.nullExit), maxT=Math.max(0,r.exit,r.arrival,r.nullArrival);
 const h=Math.max(30,maxT-minT), w=Math.max(25,p.L);
 const xtA=-w*.22, xtB=p.L+w*.28, tmid=(maxT+minT)/2;
 const S=Math.min(700/(xtB-xtA),370/(h*1.22)), xm=(xtA+xtB)/2;
 const X=x=>400+(x-xm)*S,Y=t=>238-(t-tmid)*S;
 project={X,Y};
 const tLo=tmid-198/S,tHi=tmid+198/S,xLo=xm-354/S,xHi=xm+354/S;
 let g=base(800,480)+'<defs><clipPath id="planeClip"><rect x="48" y="40" width="704" height="396"/></clipPath>'+
 marker('arrowC',A)+marker('arrowV',V)+marker('arrowG',G)+'</defs>';
 const step=niceStep(tHi-tLo);
 for(let j=Math.ceil(tLo/step)*step;j<tHi;j+=step){g+=line(48,Y(j),752,Y(j),j===0?'#3c5268':rule)+label(41,Y(j)+4,fmt(j,Math.abs(step)<1?1:0),dim,'text-anchor="end"');}
 const dx=niceStep(xHi-xLo);
 for(let j=Math.ceil(xLo/dx)*dx;j<xHi;j+=dx){g+=line(X(j),40,X(j),436,rule)+label(X(j),455,fmt(j,0),dim,'text-anchor="middle"');}
 const cone=$('cone').value,cx=cone==='exit'?p.L:0,ct=cone==='exit'?r.exit:cone==='arrival'?r.arrival:0;
 const R=(tHi-tLo)+(xHi-xLo);
 g+='<g clip-path="url(#planeClip)">';
 for(const sign of [1,-1]){
  g+='<path d="M'+X(cx)+' '+Y(ct)+' L'+X(cx-R)+' '+Y(ct+sign*R)+' L'+X(cx+R)+' '+Y(ct+sign*R)+' Z" fill="'+G+'" opacity=".042"/>';
  for(const side of [1,-1])g+=line(X(cx),Y(ct),X(cx+side*R),Y(ct+sign*R),G,1.3,'5 5','opacity=".75"');
 }
 g+=line(X(0),40,X(0),436,C,1.4,'','opacity=".6"')+line(X(p.L),40,X(p.L),436,C,1.4,'','opacity=".6"');
 const proof=dot(X(0),Y(r.nullArrival),G,3.5);
 g+=line(X(p.L),Y(r.nullExit),X(0),Y(r.nullArrival),G,1.4,'2 6')+proof;
 g+=line(X(0),Y(0),X(p.L),Y(r.exit),V,2.5,'8 6',arr('arrowV'));
 g+=line(X(p.L),Y(r.exit),X(0),Y(r.arrival),A,3,'',arr('arrowC'));
 if(r.H>m.EPS&&r.parkedRoute)g+=line(X(0),Y(r.arrival),X(0),Y(0),G,4,'',arr('arrowG'));
 g+=dot(X(0),Y(0),C)+dot(X(p.L),Y(r.exit),V)+dot(X(0),Y(r.arrival),A);
 g+='<circle id="movingDot" r="9" stroke="#091220" stroke-width="2"/></g>';
 g+=label(12,25,'t ↑ (s)',dim)+fillUR(750,473,'x (light-seconds) →')+label(X(0),29,'A',C,'text-anchor="middle"')+label(X(p.L),29,'B',C,'text-anchor="middle"');
 $('diagram').innerHTML=g;
}
function timeline(){
 const l=Math.min(0,r.exit,r.arrival,r.nullArrival),u=Math.max(0,r.exit,r.arrival,r.nullArrival),gap=Math.max(10,(u-l)*.12);
 const lo=l-gap,hi=u+gap,X=t=>90+760*(t-lo)/(hi-lo);
 timeX=X;
 let g=base(900,205)+'<defs>'+marker('tlV',V)+marker('tlA',A)+marker('tlG',G)+'</defs>';
 const tick=niceStep(hi-lo,8);
 for(let t=Math.ceil(lo/tick)*tick;t<=hi;t+=tick){g+=line(X(t),39,X(t),168,rule)+label(X(t),186,fmt(t,0),dim,'text-anchor="middle"');}
 for(const [id,y] of [['A',69],['B',141]])g+=line(73,y,864,y,C,1.4,'','opacity=".5"')+label(44,y+4,id,C);
 g+=line(X(0),69,X(r.exit),141,V,2.5,'7 5',arr('tlV'))+line(X(r.exit),141,X(r.arrival),69,A,3,'',arr('tlA'));
 if(r.H>m.EPS&&r.parkedRoute)g+=line(X(r.arrival),69,X(0),69,G,4,'',arr('tlG'));
 g+=dot(X(0),69,C)+dot(X(r.arrival),69,A)+dot(X(r.exit),141,V)+dot(X(r.nullArrival),69,G,3);
 if(Math.abs(X(0)-X(r.arrival))>95)g+=label(X(0),58,'ออก',C,'text-anchor="middle"')+label(X(r.arrival),53,'กลับถึง',A,'text-anchor="middle"');
 else g+=label(X(0),45,'ออก / กลับถึง',C,'text-anchor="middle"');
 g+=label(X(r.exit),160,'ออกจากคอ',V,'text-anchor="middle"')+label(53,27,'เวลา t (s) →',dim)+ '<circle id="timelineDot" r="7" stroke="#091220" stroke-width="2"/>';
 $('timeline').innerHTML=g;
}
function markerPosition(){
 const [x,t,txt,col]=phaseInfo(), e=$('movingDot'), n=$('timelineDot');
 if(e){e.setAttribute('cx',project.X(x));e.setAttribute('cy',project.Y(t));e.setAttribute('fill',col);}
 if(n){n.setAttribute('cx',timeX(t));n.setAttribute('cy',69+72*x/p.L);n.setAttribute('fill',col);}
 $('stage').textContent=txt;
 $('progress').value=Math.round(1000*phase);
}
function stop(){
 if(anim!==null)cancelAnimationFrame(anim);
 anim=null;playStart=null;$('play').textContent='▶ เล่นเส้นทาง';
}
function animate(now){
 if(playStart===null)playStart=now-phase*5200;
 phase=Math.min(1,(now-playStart)/5200);markerPosition();
 if(phase<1)anim=requestAnimationFrame(animate);else stop();
}
const outcome={
 closed:['เส้นทางปิดได้ในต้นแบบ','ถึง A ก่อนออก: รอตามนาฬิกา A แล้วปิดลูปได้'],
 open:['เส้นทางที่เลือกยังไม่ปิด','ถึง A หลังออก: ไม่ได้แปลว่ากาลอวกาศทั้งหมดไม่มี CTC'],
 equal:['ชนขอบ H ≈ 0','กลับถึงเหตุการณ์เดิม: ปิดได้หากช่วงที่กำหนดเป็น timelike จริง']
};
function showPhysics(){
 const s=m.shell(p.compactness,p.radius,p.eta);
 const gt=(label,value,tone)=>'<div><dt>'+label+'</dt><dd class="gate-'+tone+'">'+value+'</dd></div>';
 $('gateRows').innerHTML=gt('Surface density aσ',gS(s.sigmaA,4)+' geom.','fail')+
 gt('Density σ ในหน่วย SI',gS(s.sigmaSI,4)+' J/m²','fail')+
 gt('Tangential test a(σ+p)',gS(s.tangentialA,4)+' · '+(s.tangentialNEC?'ผ่าน':'ไม่ผ่าน'),s.tangentialNEC?'pass':'fail')+
 gt('4D radial NEC (distributional)',s.radialNEC?'ผ่าน':'ไม่ผ่าน · σ < 0',s.radialNEC?'pass':'fail')+
 gt('WEC / DEC',s.wec?'ยังต้องตรวจ DEC':'ไม่ผ่าน · σ < 0',s.wec?'na':'fail')+
 gt('Linear radial test a²V″',gS(s.vppA2,4)+' · '+(s.stable?'มี restoring term':s.vppA2 < -m.EPS?'ไม่เสถียร':'ต้องตรวจอันดับสูงขึ้น'),s.stable?'pass':'fail')+
 gt('สมมติฐาน 0 ≤ η ≤ 1',s.closureRange?'อยู่ในช่วงตรวจ':'นอกช่วงตรวจ',s.closureRange?'pass':'na')+
 gt('Static optical transit · R = 3a สองฝั่ง',gS(s.staticOptical3a,3)+' s · ไม่ใช้แทน t_throat อัตโนมัติ','na')+
 gt('Static radial ANEC / Killing E',gS(s.radialANECPerE,3)+' m⁻¹ · ติดลบ','fail')+
 gt('QEI / Hadamard / global horizon','ยังไม่ได้คำนวณใน metric ของเส้นทาง','na');
}
function heat(){
 const cv=$('heat'),ctx=cv.getContext('2d'),Ww=cv.width,Hh=cv.height;
 const b={x:68,y:16,w:Ww-94,h:Hh-66};
 const X=v=>b.x+b.w*(v-.05)/.93,Y=T=>b.y+b.h*(900-T)/885;
 const nx=55,ny=40;
 ctx.fillStyle=bg;ctx.fillRect(0,0,Ww,Hh);
 for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
  const v=.05+.93*(i+.5)/nx,T=900-885*(j+.5)/ny;
  const q=m.route({...p,v,T}),z=Math.min(1,Math.abs(q.H)/150);
  ctx.fillStyle=q.H>0?'hsl(187 67% '+(21+23*z)+'%)':'hsl(26 65% '+(15+20*z)+'%)';
  ctx.fillRect(b.x+i*b.w/nx,b.y+j*b.h/ny,b.w/nx+.7,b.h/ny+.7);
 }
 ctx.save();ctx.beginPath();ctx.rect(b.x,b.y,b.w,b.h);ctx.clip();
 for(const isNull of [true,false]){
  ctx.strokeStyle=isNull?G:'#fff';ctx.lineWidth=isNull?2:2.4;ctx.setLineDash(isNull?[6,4]:[]);
  ctx.beginPath();let began=false;
  for(let i=0;i<=120;i++){
   const v=.05+.93*i/120,t=m.threshold(v,p,isNull);
   if(t===null){began=false;continue;}
   if(began)ctx.lineTo(X(v),Y(t));else{ctx.moveTo(X(v),Y(t));began=true;}
  }ctx.stroke();
 }
 ctx.setLineDash([]);ctx.strokeStyle='#fff';ctx.lineWidth=2.4;
 const x=X(p.v),y=Y(p.T);
 ctx.beginPath();ctx.moveTo(x-7,y-7);ctx.lineTo(x+7,y+7);ctx.moveTo(x+7,y-7);ctx.lineTo(x-7,y+7);ctx.stroke();ctx.restore();
 ctx.fillStyle=dim;ctx.font='14px system-ui';ctx.textAlign='center';
 for(const v of [.1,.3,.5,.7,.9])ctx.fillText(v.toFixed(1),X(v),Hh-25);
 ctx.fillText('v / c →',Ww-56,Hh-8);
 ctx.textAlign='right';for(const t of [100,250,400,550,700,850])ctx.fillText(String(t),b.x-9,Y(t)+5);
 ctx.fillText('T (s)',b.x-10,21);
 return b;
}
function pareto(){
 const f=sweep.front, minY=Math.min(0,...f.map(k=>k.H)),maxY=Math.max(1,...f.map(k=>k.H)),maxX=Math.max(.01,...f.map(k=>k.K));
 const X=x=>53+395*x/maxX,Y=y=>192-165*(y-minY)/(maxY-minY);
 let g=base(480,242)+line(52,21,52,193,dim)+line(52,193,454,193,dim);
 for(let i=0;i<=4;i++){const yy=minY+(maxY-minY)*i/4,xx=maxX*i/4;g+=line(53,Y(yy),450,Y(yy),rule)+label(49,Y(yy)+4,fmt(yy,0),dim,'text-anchor="end"')+label(X(xx),210,fmt(xx,2),dim,'text-anchor="middle"');}
 g+=line(52,Y(0),454,Y(0),G,1.2,'4 4')+label(17,19,'H (s)',dim)+fillUR(455,230,'K / (mc²)');
 g+='<polyline fill="none" stroke="'+C+'" stroke-width="2.6" points="'+f.map(q=>X(q.K)+','+Y(q.H)).join(' ')+'"/>';
 for(let i=0;i<f.length;i+=Math.max(1,Math.floor(f.length/12)))g+=dot(X(f[i].K),Y(f[i].H),C,2.5);
 if(r.kinetic<=maxX&&r.H>=minY&&r.H<=maxY)g+=dot(X(r.kinetic),Y(r.H),A,5);
 $('pareto').innerHTML=g;
}
function runScan(){
 sweep=m.scan(p);scanKey=JSON.stringify(p);
 const n=(v)=>v.toLocaleString('en-US'), a=sweep;
 const stat=(l,v)=>'<div><small>'+l+'</small><strong>'+v+'</strong></div>';
 $('scanMetrics').innerHTML=stat('ทดสอบทั้งหมด',n(a.count))+stat('ปิดได้ตามเส้นทาง',n(a.routeClosed))+stat('ผ่านทุก gate ใน shell นี้',n(a.passedAll));
 $('scanNote').textContent='H สูงสุด '+signed(a.best.H)+' s ในช่วงที่สแกน · มี '+n(a.coneOpen)+' จุดที่ route ยังไม่ปิดแต่ null envelope เป็นบวก · '+n(a.parkedClosed)+' จุดปิดและอยู่ในช่วงจอดนิ่ง · Pareto คง T = '+fmt(p.T)+' s; K/(mc²) ไม่ใช่พลังงานสร้างรูหนอน';
 $('export').disabled=false; pareto();
}
let plotBox=null;
function queue(clear=false){
 if(clear){dirty=true;if(phase!==0||anim!==null){stop();phase=0;}}
 if(tick!==null)return;
 tick=requestAnimationFrame(()=>{tick=null;render();});
}
function render(){
 r=m.route(p); controls();
 $('score').className='score '+r.status;
 const announce=signed(r.H);
 if(announce!==lastAnnounce){$('budget').textContent=announce;lastAnnounce=announce;}
 $('routeStatus').textContent=r.parkedRoute?outcome[r.status][0]:'อยู่นอกช่วงจอดนิ่ง';$('scoreNote').textContent=r.parkedRoute?outcome[r.status][1]:'H เป็นเพียงการคาดต่อ: บางเหตุการณ์อยู่ก่อนช่วงที่ปากจอด ต้องแก้ปัญหาวิ่งสกัดปากที่เคลื่อนที่';
 $('offset').textContent=fmt(r.offset)+' s';$('nullVal').textContent=signed(r.Hnull)+' s';$('proper').textContent=fmt(r.travelerProper)+' s';
 const border=m.threshold(p.v,p);
 $('threshold').textContent='ขอบเส้นทาง T = '+(border===null?'ไม่มีค่าจำกัด':fmt(border)+' s');
 $('eventCards').innerHTML=[['A · ออก','0.00'],['B · ออกจากคอ',signed(r.exit)],['A · กลับถึง',signed(r.arrival)]].map(([a,b])=>'<div><small>'+a+'</small><strong>'+b+' s</strong></div>').join('');
 $('setupNote').textContent='ปาก A เคยเดินทางและนาฬิกาดิบช้ากว่า B '+signed(r.offset)+' s; ตั้งหน้าปัด A = 0 ที่เวลาออกโดยไม่เปลี่ยนการจับคู่ · ช่วงคงที่เริ่มที่ t = '+signed(-p.park,0)+' s · null envelope '+(r.parkedNull?'อยู่ในช่วงจอด':'อยู่นอกช่วงจอด')+' และไม่ใช่ global chronology horizon';
 $('heatNote').textContent='ความเร็วแกนอยู่ในช่วง 0.05c–0.98c; โปรไฟล์ปัจจุบัน: '+(p.profile==='ideal'?'ideal coast':'finite acceleration; v จริงสูงสุด '+fmt(r.movement.peak,3)+'c');
 diagram();timeline();markerPosition();
 if(dirty||!plotBox){showPhysics();plotBox=heat();dirty=false;}
 if(sweep&&scanKey!==JSON.stringify(p)){
  $('export').disabled=true;
  $('scanNote').textContent='พารามิเตอร์เปลี่ยนแล้ว · สถิติและ Pareto ยังเป็นผลจากการสแกนครั้งก่อน กดสแกนเพื่ออัปเดต';
 }else if(sweep){$('export').disabled=false;pareto();}
}
$('profile').addEventListener('change',()=>{p.profile=$('profile').value;queue(true);});
$('cone').addEventListener('change',()=>{diagram();markerPosition();});
$('play').addEventListener('click',()=>{
 if(anim!==null){stop();return;}
 if(phase>=1)phase=0;
 $('play').textContent='Ⅱ หยุด';anim=requestAnimationFrame(animate);
});
$('progress').addEventListener('input',()=>{stop();phase=Number($('progress').value)/1000;markerPosition();});
$('reset').addEventListener('click',()=>{
 // Reset group constraints before assigning the recorded null delay.
 $('nullThroat').max=150;
 for(const [key,val] of Object.entries(m.DEFAULT))apply(key,val);
 $('cone').value='exit';stop();phase=0; render();plotBox=heat();runScan();
});
$('heat').addEventListener('click',e=>{
 const k=$('heat'), b=plotBox, rect=k.getBoundingClientRect();
 const x=(e.clientX-rect.left)*k.width/rect.width,y=(e.clientY-rect.top)*k.height/rect.height;
 if(x<b.x||x>b.x+b.w||y<b.y||y>b.y+b.h)return;
 apply('v',.05+.93*(x-b.x)/b.w);apply('T',900-885*(y-b.y)/b.h);queue(true);
});
$('heat').addEventListener('keydown',e=>{
 if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key))return;
 e.preventDefault();
 if(e.key==='ArrowLeft')apply('v',p.v-.01);
 if(e.key==='ArrowRight')apply('v',p.v+.01);
 if(e.key==='ArrowUp')apply('T',p.T+5);
 if(e.key==='ArrowDown')apply('T',p.T-5);
 queue(true);
});
$('scan').addEventListener('click',()=>{render();runScan();});
$('export').addEventListener('click',()=>{
 if(!sweep||scanKey!==JSON.stringify(p))return;
 const b=new Blob([JSON.stringify({model:'CHRONOS static browser benchmark v1',units:'s, light-s, speed/c; K/(mc²)',parameters:p,baseline:r,...sweep},null,2)],{type:'application/json'});
 const a=document.createElement('a'),url=URL.createObjectURL(b);a.href=url;a.download='chronos_sweep.json';a.click();setTimeout(()=>URL.revokeObjectURL(url),1500);
});
render();runScan();
})();
