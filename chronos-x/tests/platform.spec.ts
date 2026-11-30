import {test,expect,chromium,type Page} from '@playwright/test';
import {mkdir} from 'node:fs/promises';
import {resolve} from 'node:path';

const screenshots=resolve('evidence','screenshots');
const pages=[
 ['overview','Causality workbench'],['spacetime','Spacetime Laboratory'],['theory','Theory Builder'],
 ['chronology','Chronology Simulator'],['explorer','Parameter Space Explorer'],['quantum','Quantum & Stability Laboratory'],
 ['discovery','Discovery Center'],['council','Scientific Council'],['literature','Literature Explorer'],['verification','Verification Center'],
] as const;
async function open(page:Page,slug:string){
 await page.goto('/#'+slug);
 await expect(page.locator('[data-workspace="'+slug+'"]')).toBeVisible();
}
async function shot(page:Page,name:string,fullPage=true){
 await mkdir(screenshots,{recursive:true});
 await page.evaluate(()=>document.fonts.ready);
 await page.screenshot({path:resolve(screenshots,name+'.png'),fullPage,animations:'disabled'});
}
test('desktop shell and all ten research workspaces render from navigation',async({page})=>{
 const errors:string[]=[];
 page.on('pageerror',e=>errors.push(e.message));
 await open(page,'overview');
 await expect(page.getByTestId('overview-budget')).toHaveText('+13.00 s');
 for(const [i,[slug,title]] of pages.entries()){
  if(i>0){
   const navLabel=title==='Quantum & Stability Laboratory'?'Quantum & Stability':title;
   await page.getByRole('link',{name:navLabel,exact:true}).first().click();
  }
  await expect(page.locator('[data-workspace="'+slug+'"]').getByRole('heading',{level:1,name:new RegExp(title)})).toBeVisible();
  await expect(page.getByText('กำลังอ่าน snapshot ที่บันทึกบนเครื่อง…')).toHaveCount(0);
  await expect(page.getByText(/อ่านหลักฐานไม่ได้|ไม่พบไฟล์ต้นทาง/)).toHaveCount(0);
  expect(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),slug).toBe(true);
  if(slug==='literature')expect(await page.locator('.catalog-scroll').evaluate(e=>e.scrollWidth<=e.clientWidth+1)).toBe(true);
  await shot(page,String(i+1).padStart(2,'0')+'-'+slug, false);
 }
 expect(errors).toEqual([]);
});
test('chronology crosses closed / equality / open with the canonical initial values',async({page})=>{
 await open(page,'chronology');
 await expect(page.getByText('+13.00',{exact:true})).toBeVisible();
 await expect(page.getByText(/ค่าขอบ T = 192.50 s/)).toBeVisible();
 const t=page.getByRole('slider',{name:'เวลาเตรียม T',exact:true});
 await t.focus();
 await page.getByRole('button',{name:/ตั้ง T ที่ขอบ 192.50 s/}).click();
 await expect(page.locator('.metric-strip').getByText('0.00',{exact:true})).toBeVisible();
 await expect(page.getByText(/ขอบ H = 0/)).toBeVisible();
 await t.press('ArrowLeft');
 await expect(page.getByText('−0.02',{exact:true})).toBeVisible();
 await t.press('Home');
 await expect(page.getByText('−71.00',{exact:true})).toBeVisible();
 await expect(page.getByRole('img',{name:/กราฟเวลา A และ B/})).toBeVisible();
 await page.getByRole('button',{name:'คืนค่า +13 s'}).click();
 await expect(page.getByText('+13.00',{exact:true})).toBeVisible();
 const seeker=page.getByRole('slider',{name:'ลำดับการเดินทาง',exact:true});
 await seeker.press('End');
 await expect(page.getByText(/วงสมมติปิดที่ A/)).toBeVisible();
 await page.getByRole('button',{name:'เล่นเส้นทาง'}).click();
 await expect(page.getByRole('button',{name:'หยุด'})).toBeVisible();
 await page.getByRole('button',{name:'หยุด'}).click();
 await page.getByText('พารามิเตอร์ขั้นสูง').click();
 const park=page.getByRole('slider',{name:'ช่วงจอดนิ่งก่อนออก'});
 await park.press('Home');
 await expect(page.getByText('เส้นทางอยู่นอกช่วงจอดนิ่ง',{exact:true})).toBeVisible();
 await page.getByRole('radio',{name:'Finite acceleration'}).click();
 await expect(page.getByRole('slider',{name:/เพดาน proper acceleration/})).toBeVisible();
});
test('real WebGL scenes and static aperture counterexample are interactive',async({page})=>{
 await open(page,'spacetime');
 await page.getByRole('radio',{name:'Spacetime 3D'}).click();
 const canvas=page.getByTestId('spatial-canvas');
 await expect(canvas).toBeVisible({timeout:20000});
 await canvas.focus();
 await canvas.press('ArrowLeft');
 await canvas.press('+');
 await shot(page,'11-spacetime-webgl',false);
 await page.getByRole('radio',{name:'Throat embedding'}).click();
 await expect(page.locator('[data-scene=throat]')).toBeVisible();
 await expect(canvas).toBeVisible();
 await shot(page,'12-throat-webgl',false);
 await page.getByRole('button',{name:'หันเข้าหากัน 180°'}).click();
 await expect(page.getByText('+2.00 s',{exact:true})).toBeVisible();
});
test('phase map, canonical sweep, keyboard movement and freshness guard',async({page})=>{
 await open(page,'explorer');
 await expect(page.getByText(/จุดที่ตรวจด้วย Darboux checks/)).toBeVisible();
 await page.getByRole('radio',{name:'K < 100',exact:true}).click();
 await expect(page.getByRole('slider',{name:/เลือกจุด μ/})).toBeVisible();
 const scan=page.getByRole('button',{name:/สแกน 3,721 จุด/});
 await scan.click();
 const exportButton=page.getByRole('button',{name:'ส่งออก sweep JSON'});
 await expect(exportButton).toBeEnabled();
 const dl=page.waitForEvent('download');await exportButton.click();
 expect((await dl).suggestedFilename()).toBe('chronos-x-sweep.json');
 await page.getByRole('img',{name:/Heatmap v/}).press('ArrowLeft');
 await expect(exportButton).toBeDisabled();
 await expect(page.getByText(/สถิติจากการสแกนก่อนเปลี่ยนพารามิเตอร์/)).toBeVisible();
 await scan.click();await expect(exportButton).toBeEnabled();
});
test('research workflows show real documents, PDF bytes, network and reproduced evidence',async({page})=>{
 await open(page,'theory');
 await page.getByRole('button',{name:'Finite-band scalar probe'}).click();
 await expect(page.locator('.katex')).toHaveCount(1);
 await page.getByRole('button',{name:'เปิดอนุพันธ์ต้นฉบับ'}).click();
 await expect(page.getByRole('link',{name:'เปิดต้นฉบับ Markdown'})).toHaveAttribute('href',/MISNER_PROBE/);
 await open(page,'discovery');
 await page.getByRole('button',{name:'Rejected',exact:true}).click();
 await expect(page.getByRole('button',{name:/zero Taylor coefficient/})).toBeVisible();
 await open(page,'council');
 await page.getByRole('button',{name:'RESEARCH LOG',exact:true}).click();
 await expect(page.getByRole('link',{name:'เปิดต้นฉบับ Markdown'})).toHaveAttribute('href',/RESEARCH_LOG/);
 await open(page,'literature');
 await page.getByRole('textbox',{name:'ค้นคลังเปเปอร์'}).fill('senjaya');
 await expect(page.getByText('1/29 รายการ')).toBeVisible();
 await page.locator('table').getByRole('link').first().click();
 await expect(page).toHaveURL(/\?paper=.+#literature/);
 const link=page.getByRole('link',{name:'เปิด PDF ออฟไลน์'});
 const href=await link.getAttribute('href');
 expect(href).toMatch(/[Ss]enjaya/);
 const response=await page.request.get(href!);
 expect(response.ok()).toBe(true);
 expect((await response.body()).subarray(0,5).toString()).toBe('%PDF-');
 await page.getByRole('radio',{name:'Citation network'}).click();
 await expect(page.getByRole('img',{name:/โครงข่ายเปเปอร์/})).toBeVisible();
 await shot(page,'13-literature-network',false);
 await page.getByRole('radio',{name:'Gap Matrix'}).click();
 await expect(page.getByRole('heading',{name:'Research Gap Matrix',exact:true}).first()).toBeVisible();
 await open(page,'verification');
 await expect(page.getByText(/Ran 47 tests/)).toBeVisible();
 await expect(page.locator('.katex')).toHaveCount(1);
 await expect(page.getByText('3.478e-8',{exact:false}).or(page.getByText('MAX |Δv| (SOLVER PAIR)',{exact:true}))).toBeVisible();
});
test('compact viewport opens and closes the Astryx navigation; headings and controls fit',async({browser})=>{
 const context=await browser.newContext({viewport:{width:390,height:844},isMobile:true,hasTouch:true,deviceScaleFactor:1,baseURL:'http://127.0.0.1:4179'});
 const page=await context.newPage();
 await open(page,'overview');
 expect(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1)).toBe(true);
 await shot(page,'14-mobile-overview',false);
 const toggle=page.getByRole('button',{name:/menu|navigation|เมนู/i}).first();
 await expect(toggle).toBeVisible();await toggle.tap();
 await page.getByRole('link',{name:'Chronology Simulator',exact:true}).tap();
 await expect(page.getByRole('heading',{level:1,name:'Chronology Simulator'})).toBeVisible();
 if(await page.getByRole('dialog').isVisible())await page.keyboard.press('Escape');
 await expect(page.getByRole('dialog')).toHaveCount(0);
 expect(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1)).toBe(true);
 await shot(page,'15-mobile-chronology',false);
 await context.close();
});


test('physical evidence view separates excluded and inconclusive ring cases',async({page})=>{
 await open(page,'discovery');
 await expect(page.getByText(/ตัดแหล่งที่มีความหนาแน่นพลังงานไม่ติดลบ/)).toBeVisible();
 await expect(page.getByText(/2\.347118/)).toBeVisible();
 await expect(page.getByText(/Maeda · ทวนข้อมูล 604 จุด/)).toContainText('หน้าปัดปาก 1');
 await expect(page.getByText(/Maeda · ทวนข้อมูล 604 จุด/)).toContainText('+3.965102');
 await expect(page.getByText(/นาฬิกาภายนอก · กรณีเดียวกันต่ำสุด/)).toContainText('4.318419 เทียบสถิต 4.314888');
 await expect(page.getByText(/กรณี Abel vacuum/)).toContainText('70.71%');
 await expect(page.getByRole('link',{name:'หลักฐานนาฬิกาภายนอกและขอบ stress'})).toHaveAttribute('href','/workspace/docs/DRIVEN_CLOCK_GATE.md');
 await page.getByRole('slider',{name:/เลือกกรณีท่อ/}).press('End');
 await expect(page.getByText(/ขอบนี้ยังตัดสินไม่ได้/)).toBeVisible();
 await expect(page.getByRole('link',{name:/PTB: ผลวิเคราะห์นาฬิกาจริง/})).toBeVisible();
 await shot(page,'16-physical-gates',true);
});

test('FKZ finite-core report shows the source gate separately from the pulse',async({page})=>{
 await open(page,'discovery');
 await page.getByRole('button',{name:'FKZ finite core: matter obstruction'}).click();
 await expect(page.getByText(/พัลส์ Maxwell เป็น forward control/).last()).toBeVisible();
 const data=page.getByRole('link',{name:'ผลคำนวณ FKZ JSON'});
 await expect(data).toHaveAttribute('href','/workspace/results/fkz_finite_core.json');
 const response=await page.request.get('/workspace/results/fkz_finite_core.json');
 expect(response.ok()).toBe(true);
 expect((await response.json()).unshifted_maxwell_cap.fraction).toBeCloseTo(.09405,5);
});

test('without WebGL 2 the meaningful 2D view is still available',async()=>{
 const browser=await chromium.launch({channel:'chrome',args:['--disable-webgl','--disable-gpu']});
 try{
  const page=await browser.newPage({baseURL:'http://127.0.0.1:4179'});
  await open(page,'spacetime');
  await page.getByRole('radio',{name:'Spacetime 3D'}).click();
  await expect(page.getByTestId('spatial-fallback')).toContainText('WebGL 2');
  await page.getByRole('radio',{name:'Minkowski 2D'}).click();
  await expect(page.getByRole('img',{name:/Minkowski t–x/})).toBeVisible();
 }finally{await browser.close();}
});

