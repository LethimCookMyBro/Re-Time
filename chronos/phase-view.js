(() => {
'use strict';
const d=window.CHRONOS_PHASE,$=k=>document.getElementById(k);
if(!d){$('phaseFlag').textContent='เปิดผลจาก Python ก่อนสร้าง phase-data.js';return;}
const full=d.cells[''], cut10=d.cells['10000.0'], U=' L₃/c';
const mu=$('muPhase'),cut=$('curvatureCut');
mu.max=full.length-1;
mu.value=String(Math.max(0,full.findIndex(r=>r[0]>=.02)));
const style={bg:'#091220',axis:'#6d88a6',text:'#d1e3fb',cyan:'#7ce6ff',amber:'#ffb970',green:'#75edbd'};
function draw(){
 const vals=d.cells[cut.value], i=Number(mu.value), sample=vals[i];
 $('muOut').textContent=sample[0].toExponential(2);
 $('echoCount').textContent=sample[1];$('echoAngle').textContent=(sample[2]/d.normalization.period).toFixed(4)+' รอบ';
 const colors={'':style.cyan,'100.0':style.amber,'10000.0':style.green};
 const x=n=>64+92*(n-1),y=q=>29+(Math.min(18,Math.max(0,-Math.log10(q))))*13.4;
 let g='<rect width="610" height="310" rx="10" fill="'+style.bg+'"/>';
 const text=(X,Y,s,col=style.axis,a='start')=>'<text x="'+X+'" y="'+Y+'" fill="'+col+'" text-anchor="'+a+'" font-size="12">'+s+'</text>';
 for(let k=0;k<=18;k+=3){const Y=y(10**-k);g+='<path d="M55 '+Y+'H572" stroke="#273a51"/>'+text(46,Y+4,'10^−'+k,style.axis,'end');}
 for(let j=1;j<=6;j++)g+=text(x(j),292,String(j),style.text,'middle');
 g+=text(11,17,'μ (log)')+text(570,305,'n →',style.axis,'end');
 for(const group of ['', '10000.0','100.0']){
  const threshold=d.thresholds.filter(t=>(t[0]===null?'':t[0].toFixed(1))===group&&t[2]>=1e-18);
  const color=colors[group], width=group===cut.value?3:1.4;
  g+='<polyline fill="none" stroke="'+color+'" stroke-width="'+width+'" points="'+threshold.map(t=>x(t[1])+','+y(t[2])).join(' ')+'"/>';
  for(const t of threshold)g+='<circle cx="'+x(t[1])+'" cy="'+y(t[2])+'" r="3" fill="'+color+'"/>';
 }
 g+='<path d="M55 '+y(sample[0])+'H572" stroke="#f8edff" stroke-width="1.5" stroke-dasharray="3 5"/>';
 $('phaseChart').innerHTML=g;
 const ex=d.example,s=d.scaling;
 $('phaseExample').textContent='กรณีอ้างอิง μ = 0.02: echo แรก '+ex.same_observer.None.receiver_elapsed_proper_time.toFixed(6)+U+
  ', endpoint '+ex.receiver_time_to_singular_limit.toFixed(6)+U+'; ไม่พบ echo แรกก่อน diagnostic cut K = 10,000.';
 $('phaseScaling').textContent='ตรวจ double scaling ที่ n = 8, δ = 1: s/μ = '+Number(s.observer_time_remaining_over_mu).toFixed(10)+'; analytic limit '+Number(s.predicted_limit).toFixed(10)+'.';
 $('ellisFlag').textContent='Eq. (41) residual = −2x² · c₃ = '+d.ellis.c3+' · ตรวจกริด '+d.ellis.cases+' ชุด';
}
mu.addEventListener('input',draw);cut.addEventListener('change',draw);
draw();
})();
