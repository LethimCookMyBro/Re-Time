(() => {
'use strict';
const $=id=>document.getElementById(id);
const L=60,R=2,u=.8,d=2,offset=74;
const fmt=n=>(Math.abs(n)<.005?'0.00':(n>0?'+':'−')+Math.abs(n).toFixed(2));
function draw(){
 const phi=Number($('apAngle').value),r=phi*Math.PI/180,theta=(Math.PI-r)/2;
 const chord=L-2*R*Math.sin(r/2),H=offset-d-chord/u, x0=113,x1=529,y=109,scale=(x1-x0)/L, rad=R*scale;
 const ax=x0+rad*Math.cos(theta),bx=x1+rad*Math.cos(theta+r),ay=y-rad*Math.sin(theta);
 $('apAngleOut').textContent=phi+'°';
 $('apScore').textContent=fmt(H)+' s'; $('apScore').className=H>0?'cyan':'amber';
 $('apDistance').textContent=chord.toFixed(2)+' light-s';
 $('apDiagram').innerHTML='<rect width="642" height="214" rx="12" fill="#091220"/><defs><marker id="aPhi" markerWidth="7" markerHeight="7" refX="8" refY="5" viewBox="0 0 10 10" orient="auto"><path d="M0 0L10 5L0 10Z" fill="#ffb970"/></marker></defs>'+
 '<path d="M42 '+y+'H597" stroke="#233752" stroke-dasharray="4 5"/>'+
 '<line x1="'+bx+'" y1="'+ay+'" x2="'+ax+'" y2="'+ay+'" stroke="#ffb970" stroke-width="3" marker-end="url(#aPhi)"/>'+
 '<circle cx="'+x0+'" cy="'+y+'" r="'+rad+'" stroke="#7ce6ff" fill="#16243c" stroke-width="2"/>'+
 '<circle cx="'+x1+'" cy="'+y+'" r="'+rad+'" stroke="#c2a3ff" fill="#221a39" stroke-width="2"/>'+
 '<path d="M'+bx+' '+(ay-2)+' Q321 17 '+ax+' '+(ay-2)+'" fill="none" stroke="#c2a3ff" stroke-dasharray="6 6"/>'+
 '<circle cx="'+ax+'" cy="'+ay+'" r="4" fill="#f7ecff"/><circle cx="'+bx+'" cy="'+ay+'" r="4" fill="#f7ecff"/>'+
 '<text x="321" y="40" text-anchor="middle" fill="#c2a3ff" font-size="14">A → B · จับคู่จุดผ่านคอ</text>'+
 '<text x="321" y="145" text-anchor="middle" fill="#ffb970" font-size="14">B → A · คอร์ดภายนอกที่สั้นที่สุด</text>'+
 '<text x="'+x0+'" y="177" text-anchor="middle" fill="#7ce6ff" font-size="15">Mouth A</text>'+
 '<text x="'+x1+'" y="177" text-anchor="middle" fill="#c2a3ff" font-size="15">Mouth B</text>';
}
$('apAngle').addEventListener('input',draw);
$('apAligned').addEventListener('click',()=>{$('apAngle').value=0;draw();});
$('apFlipped').addEventListener('click',()=>{$('apAngle').value=180;draw();});
draw();
})();
