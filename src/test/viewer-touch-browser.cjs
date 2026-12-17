const { spawn }=require('node:child_process');
const { mkdtempSync, rmSync } = require('node:fs');
const { tmpdir } = require('node:os');
const { resolve } = require('node:path');
const { pathToFileURL } = require('node:url');
const assert=require('node:assert/strict');
// A separate Chrome profile; only file URLs in this checkout are loaded.
const profile = mkdtempSync(resolve(tmpdir(), 'calabi-chrome-'));
const browser = spawn(process.env.CHROME_BIN || 'google-chrome', [
    '--headless', '--no-sandbox', '--disable-dev-shm-usage',
    '--enable-unsafe-swiftshader', '--use-angle=swiftshader',
    '--remote-debugging-pipe', '--user-data-dir=' + profile, 'about:blank',
], { stdio: ['ignore', 'ignore', 'inherit', 'pipe', 'pipe'] });
let closed = false;
browser.on('error', (error) => { console.error(error); process.exitCode = 1; });
browser.on('close', () => { closed = true; rmSync(profile, { recursive: true, force: true }); });
for (const pipe of [browser.stdio[3], browser.stdio[4]]) {
    pipe.on('error', (error) => {
        if (!closed && error.code !== 'ECONNRESET' && error.code !== 'EPIPE') {
            console.error(error);
            process.exitCode = 1;
        }
    });
}
let next=1, buffer=''; const pending=new Map();
function send(method,params={},sessionId) {
  const id=next++; browser.stdio[3].write(JSON.stringify({id,method,params,sessionId})+'\0');
  return new Promise((resolve,reject)=>pending.set(id,{resolve,reject}));
}
browser.stdio[4].setEncoding('utf8').on('data',data=>{
  buffer+=data;
  while(buffer.includes('\0')){
    const i=buffer.indexOf('\0'), message=JSON.parse(buffer.slice(0,i));
    buffer=buffer.slice(i+1);
    if(!pending.has(message.id))continue;
    const { resolve,reject }=pending.get(message.id);pending.delete(message.id);
    message.error?reject(new Error(JSON.stringify(message.error))):resolve(message.result);
  }
});
(async()=>{
  const { targetId }=await send('Target.createTarget',{url:'about:blank'});
  const { sessionId }=await send('Target.attachToTarget',{targetId,flatten:true});
  const s=(method,params)=>send(method,params,sessionId);
  await s('Page.enable');
  await s('Emulation.setDeviceMetricsOverride',{width:411,height:680,deviceScaleFactor:1,mobile:true});
  await s('Emulation.setTouchEmulationEnabled',{enabled:true,maxTouchPoints:2});
  await s('Page.addScriptToEvaluateOnNewDocument',{source:`
    const originalGet=WebGLRenderingContext.prototype.getUniformLocation;
    const originalUniform=WebGLRenderingContext.prototype.uniform2f;
    const locations=new WeakSet();
    WebGLRenderingContext.prototype.getUniformLocation=function(program,name) {
      const loc=originalGet.call(this,program,name);
      if(loc && name==='u_mouse')locations.add(loc);
      return loc;
    };
    WebGLRenderingContext.prototype.uniform2f=function(loc,x,y) {
      if(locations.has(loc)) window.cameraForTest=[x,y];
      return originalUniform.call(this,loc,x,y);
    };
  `});
  await s('Page.navigate', { url: pathToFileURL(resolve(__dirname, '../../web/index.html')).href });
  async function val(expression){
    const rr=await s('Runtime.evaluate',{expression,returnByValue:true,awaitPromise:true});
    assert.ok(!rr.exceptionDetails,JSON.stringify(rr.exceptionDetails));return rr.result.value;
  }
  async function poll(expression) {
    const v=await val(`new Promise(resolve=>{let n=0;function check(){if((${expression}) || ++n>90)resolve(${expression});else requestAnimationFrame(check);}check();})`);
    assert.ok(v,expression);
  }
  await poll('!!window.cameraForTest');
  const initial=await val('window.cameraForTest.slice()');
  const xy=await val(`(()=>{const r=document.querySelector('#webgl-canvas').getBoundingClientRect();return [Math.max(15,Math.round(r.left+r.width*0.35)),Math.max(40,Math.min(500,Math.round(r.top+r.height*0.5)))];})()`);
  const touch=(type,points)=>s('Input.dispatchTouchEvent',{type,touchPoints:points.map(([x,y])=>({x,y,id:0}))});
  let [x,y]=xy;
  await touch('touchStart',[[x,y]]);
  for(const dx of [18,40,65])await touch('touchMove',[[x+dx,y]]);
  await touch('touchEnd',[]);
  await poll(`window.cameraForTest[0]>${initial[0]+0.05}`);
  const touched=await val('window.cameraForTest.slice()');
  assert.equal(touched[1],initial[1]);
  const before=await val('window.scrollY');
  await touch('touchStart',[[x,y]]);
  for(const dy of [24,55,90,125])await touch('touchMove',[[x,y-dy]]);
  await touch('touchEnd',[]);
  await poll(`window.scrollY>${before}`);
  assert.deepEqual(await val('window.cameraForTest.slice()'),touched);
  const action=await val("getComputedStyle(document.querySelector('#webgl-canvas')).touchAction");
  assert.match(action,/pan-y/);
  console.log('Real Chromium touch: horizontal swipe rotated, vertical swipe scrolled without rotating; '+action);
  // Start from the preceding link and tab into the canvas in document order.
  await val("document.querySelector('.preview-context a').focus()");
  const key=(type,key,code,windowsVirtualKeyCode)=>s('Input.dispatchKeyEvent',{type,key,code,windowsVirtualKeyCode});
  async function press(name, code) {
    await key('keyDown',name,name,code);
    await key('keyUp',name,name,code);
  }
  await press('Tab',9);
  assert.equal(await val('document.activeElement.id'),'webgl-canvas');
  assert.equal(await val("document.activeElement.matches(':focus-visible')"),true);
  const keyboardStart=await val('window.cameraForTest.slice()');
  await press('ArrowRight',39);
  await press('ArrowUp',38);
  await poll(`window.cameraForTest[0]>${keyboardStart[0]} && window.cameraForTest[1]>${keyboardStart[1]}`);
  await press('Tab',9);
  assert.equal(await val('document.activeElement.id'),'slider-psi');
  console.log('Real Chromium keyboard: Tab focused the surface, arrows orbited, Tab continued to the slider.');


  const failing = await send('Target.createTarget',{url:'about:blank'});
  const attached = await send('Target.attachToTarget',{targetId:failing.targetId,flatten:true});
  const f = (method,params)=>send(method,params,attached.sessionId);
  await f('Page.enable');
  await f('Page.addScriptToEvaluateOnNewDocument',{source:`
    const compile = WebGLRenderingContext.prototype.getShaderParameter;
    WebGLRenderingContext.prototype.getShaderParameter = function(shader, query) {
      if (query === this.COMPILE_STATUS) {
        window.compileFailureInjected = true;
        return false;
      }
      return compile.call(this,shader,query);
    };
    const paint = CanvasRenderingContext2D.prototype.fillRect;
    CanvasRenderingContext2D.prototype.fillRect = function(...args) {
      if (this.canvas.id === 'chart-convergence') window.referenceChartDrawn = true;
      return paint.apply(this,args);
    };
  `});
  await f('Page.navigate',{url:pathToFileURL(resolve(__dirname,'../../web/index.html')).href});
  const fallback = await f('Runtime.evaluate',{expression:`
    new Promise(resolve => {
      const state = () => ({
        injected: !!window.compileFailureInjected,
        fallback: document.getElementById('webgl-status')?.hidden === false,
        disabled: ['slider-psi','slider-slice','select-color']
          .every(id => document.getElementById(id)?.disabled === true),
        chart: !!window.referenceChartDrawn,
      });
      let frames = 0;
      function check() {
        const current = state();
        if ((current.injected && current.fallback && current.disabled && current.chart) || ++frames > 90) {
          resolve(current);
        } else {
          requestAnimationFrame(check);
        }
      }
      check();
    })`,returnByValue:true,awaitPromise:true});
  assert.ok(!fallback.exceptionDetails,JSON.stringify(fallback.exceptionDetails));
  assert.deepEqual(fallback.result.value,{injected:true,fallback:true,disabled:true,chart:true});
  console.log('Real Chromium shader failure: fallback visible, controls disabled, reference chart drawn.');

})().catch((error) => { console.error(error); process.exitCode = 1; }).finally(() => browser.kill());
setTimeout(() => {
    if (!closed) {
        console.error('Browser replay timed out');
        browser.kill('SIGKILL');
        process.exitCode = 1;
    }
}, 45_000).unref();
