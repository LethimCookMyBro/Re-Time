'use strict';
// Chrome/Edge headless CDP smoke test. Node 22+, no third-party packages.
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {spawn}=require('node:child_process'),{pathToFileURL}=require('node:url'),assert=require('node:assert/strict');
const pause=(ms)=>new Promise(r=>setTimeout(r,ms));
const browser=process.env.CHRONOS_BROWSER||[
  'C:\\Program Files\\Google\\Chrome\\Application\\chrome.exe',
  'C:\\Program Files (x86)\\Microsoft\\Edge\\Application\\msedge.exe'
].find(x=>fs.existsSync(x));
async function main(){
  assert.ok(browser,'Set CHRONOS_BROWSER to a Chromium executable.');
  const profile=fs.mkdtempSync(path.join(os.tmpdir(),'chronos-cdp-'));
  const child=spawn(browser,['--headless=new','--disable-gpu','--disable-extensions','--disable-background-networking','--disable-component-update','--no-first-run','--remote-debugging-port=0','--user-data-dir='+profile,'about:blank'],{windowsHide:true,stdio:'ignore'});
  let ws;
  try{
    const portFile=path.join(profile,'DevToolsActivePort');
    for(let i=0;i<100&&!fs.existsSync(portFile);i++)await pause(80);
    assert.ok(fs.existsSync(portFile),'Browser did not start CDP');
    const port=fs.readFileSync(portFile,'utf8').split(/\r?\n/)[0];
    const tabs=await fetch('http://127.0.0.1:'+port+'/json/list').then(r=>r.json());
    ws=new WebSocket(tabs.find(t=>t.type==='page').webSocketDebuggerUrl);
    await new Promise((resolve,reject)=>{ws.addEventListener('open',resolve,{once:true});ws.addEventListener('error',reject,{once:true});});
    const messages=new Map(),errs=[]; let id=0;
    ws.addEventListener('message',ev=>{
      const j=JSON.parse(ev.data);
      if(j.method==='Runtime.exceptionThrown')errs.push(j.params.exceptionDetails.text);
      if(j.id&&messages.has(j.id)){const [ok,bad]=messages.get(j.id);messages.delete(j.id); if(j.error)bad(new Error(j.error.message));else ok(j.result);}
    });
    const send=(method,params={})=>new Promise((ok,bad)=>{
      const k=++id;messages.set(k,[ok,bad]);ws.send(JSON.stringify({id:k,method,params}));
      const to=setTimeout(()=>{if(messages.delete(k))bad(new Error(method+' timed out'));},8000);to.unref();
    });
    const evalPage=async expression=>{
      const q=await send('Runtime.evaluate',{expression,returnByValue:true,awaitPromise:true});
      if(q.exceptionDetails)throw new Error(q.exceptionDetails.exception?.description||q.exceptionDetails.text);
      return q.result.value;
    };
    const waitFor=async (expr)=>{
      for(let i=0;i<50;i++){try{if(await evalPage(expr))return;}catch{} await pause(70);}
      throw new Error('UI timeout: '+expr);
    };
    const set=async (key,value,event='input')=>{
      await evalPage('(()=>{const x=document.getElementById('+JSON.stringify(key)+');x.value='+JSON.stringify(value)+';x.dispatchEvent(new Event('+JSON.stringify(event)+',{bubbles:true}));})()');
      await pause(80);
    };
    const t=(s)=>'document.getElementById('+JSON.stringify(s)+').textContent';
    await send('Runtime.enable');
    await send('Page.enable');
    await send('Emulation.setDeviceMetricsOverride',{width:1440,height:1000,deviceScaleFactor:1,mobile:false});
    await send('Page.navigate',{url:pathToFileURL(path.join(__dirname,'index.html')).href});
    await waitFor("document.getElementById('movingDot') && document.getElementById('pareto').querySelector('polyline')");
    const baseline=await evalPage("['budget','offset','nullVal','proper','threshold'].map(id=>document.getElementById(id).textContent)");
    assert.deepEqual(baseline.slice(0,4),['+13.00','90.00 s','+29.00 s','45.00 s']);
    assert.match(baseline[4],/192\.50/);
    assert.ok(await evalPage("document.getElementById('eventCards').textContent.includes('−13.00')"));
    const checks=['default +13, threshold 192.50 s, -13 arrival, chronology panel'];
    await set('T','180');assert.equal(await evalPage(t('budget')),'−5.00');assert.match(await evalPage(t('scanNote')),/ครั้งก่อน/);
    await set('T','192.5');assert.equal(await evalPage(t('budget')),'0.00');assert.equal(await evalPage("document.getElementById('score').className"),'score equal');
    await set('T','225');
    await set('profile','bounded','change');assert.ok(await evalPage("!document.getElementById('accelControl').hidden"));assert.notEqual(await evalPage(t('budget')),'+13.00');
    await set('accel','0');assert.equal(await evalPage(t('budget')),'−77.00');
    await evalPage("document.getElementById('reset').click()");assert.equal(await evalPage(t('budget')),'+13.00');
    checks.push('slider crosses positive, negative, equality; finite-acceleration mode; reset');
    await evalPage("document.getElementById('play').click()");await pause(240);
    assert.ok(await evalPage("Number(document.getElementById('progress').value)>0"));
    await set('progress','1000');assert.match(await evalPage(t('stage')),/วงปิด/);
    await set('cone','departure','change');
    await set('eta','5');assert.match(await evalPage(t('gateRows')),/restoring term/);assert.match(await evalPage(t('gateRows')),/radial NEC.*ไม่ผ่าน/);
    await evalPage("document.getElementById('heat').focus()");
    await send('Input.dispatchKeyEvent',{type:'keyDown',key:'ArrowUp',code:'ArrowUp',windowsVirtualKeyCode:38});await send('Input.dispatchKeyEvent',{type:'keyUp',key:'ArrowUp',code:'ArrowUp',windowsVirtualKeyCode:38});
    await waitFor("document.getElementById('T').value==='230'");
    await evalPage("document.getElementById('scan').click()");assert.match(await evalPage(t('scanMetrics')),/3,721/);
    assert.ok(await evalPage("!document.getElementById('export').disabled"));
    await evalPage("window.exportCheck=null; const original=URL.createObjectURL; URL.createObjectURL=function(b){b.text().then(t=>window.exportCheck=JSON.parse(t));return original.call(this,b)};HTMLAnchorElement.prototype.click=function(){if(this.download)window.exportName=this.download}; document.getElementById('export').click();");
    await waitFor("window.exportCheck?.model && window.exportName==='chronos_sweep.json'");
    assert.equal(await evalPage("window.exportCheck.points.length"),3721);
    checks.push('live animation and scrub, selectable cone, radial vs stability gates, heatmap keyboard, live sweep and JSON export');
    await evalPage("document.getElementById('reset').click();document.documentElement.style.scrollBehavior='auto'; window.scrollTo(0,0);");
    await evalPage("document.getElementById('apFlipped').click()");
    assert.equal(await evalPage(t('apScore')),'+2.00 s');
    await evalPage("document.getElementById('apAligned').click()");
    assert.equal(await evalPage(t('apScore')),'−3.00 s');
    checks.push('finite-aperture orientation toggles H from -3 s to +2 s');
    await evalPage("window.scrollTo(0,0)");
    await waitFor("document.getElementById('phaseChart').querySelector('polyline')");
    const phasePoint=await evalPage("document.getElementById('muPhase').value");
    await set('muPhase','0');
    const allEchoes=Number(await evalPage(t('echoCount')));
    await set('curvatureCut','100.0','change');
    const cutEchoes=Number(await evalPage(t('echoCount')));
    assert.ok(allEchoes>cutEchoes&&cutEchoes>0);
    assert.match(await evalPage(t('ellisFlag')),/−2x²/);
    checks.push('physical phase data loaded; curvature window reduces echo count; Eq. 41 audit displayed');
    if(process.env.CHRONOS_PHASE_SCREEN){
      await set('muPhase',phasePoint);
      await set('curvatureCut','10000.0','change');
      await evalPage("window.scrollTo(0,document.getElementById('phase-study').getBoundingClientRect().top+scrollY-80)");
      await pause(100);
      const shot=await send('Page.captureScreenshot',{format:'png',captureBeyondViewport:false});
      fs.writeFileSync(process.env.CHRONOS_PHASE_SCREEN,Buffer.from(shot.data,'base64'));
    }
    await evalPage("window.scrollTo(0,0)");
    if(process.env.CHRONOS_SCREEN){
      const s=await send('Page.captureScreenshot',{format:'png',captureBeyondViewport:false});fs.writeFileSync(process.env.CHRONOS_SCREEN,Buffer.from(s.data,'base64'));
    }
    await send('Emulation.setDeviceMetricsOverride',{width:390,height:844,deviceScaleFactor:1,mobile:true});
    await pause(140);
    const layout=await evalPage("({window:innerWidth,scroll:document.documentElement.scrollWidth,grid:getComputedStyle(document.querySelector('.lab-grid')).gridTemplateColumns})");
    assert.ok(layout.scroll<=layout.window+1,JSON.stringify(layout));assert.equal(layout.grid.trim().split(/\s+/).length,1);
    assert.deepEqual(errs,[]);
    checks.push('390 px mobile layout fits viewport; no uncaught JS exceptions');
    console.log(JSON.stringify({status:'PASS',baseline,layout,checks},null,2));
  } finally { if(ws)ws.close(); if(child.exitCode===null)child.kill(); }
}
main().catch(e=>{console.error(e.stack);process.exitCode=1;});
