// Offline data-flow check only: no browser, rendering, network or external plotting code.
const fs = require('fs');
const vm = require('vm');
const assert = require('assert');
const source = fs.readFileSync(process.argv[2], 'utf8');
const payload = source.match(/<script type="application\/json" id="f450-recorded-field-data">([\s\S]*?)<\/script>/)[1];
const code = source.match(/<script>\s*([\s\S]*?)<\/script>/)[1];
const data = JSON.parse(payload);
const controls = {};
for (const [key, value] of Object.entries({flight:'51',view:'field',scope:'powered',count:'',selected:''})) {
  controls[key] = {value, textContent:'', listeners:{}, addEventListener(name, fn) {this.listeners[name]=fn;}};
}
let last;
const plot = { events:{}, on(name, fn) {this.events[name]=fn;} };
const root = {clientWidth:736, querySelector(selector) {
  if(selector==='.field-plot') return plot;
  const key=selector.match(/data-field="([^"]+)"/)[1];
  assert(controls[key], 'Missing control '+key);return controls[key];
}, appendChild() {}};
global.document = { documentElement:{}, getElementById(id) {
  if(id==='f450-recorded-field-map') return root;
  if(id==='f450-recorded-field-data') return {textContent:payload};
  throw Error('Unknown element '+id);
}, createElement() {return {style:{},remove(){}};} };
global.getComputedStyle = () => ({color:'rgb(90,90,90)',fontSize:'14px'});
global.MutationObserver = class {observe(){}};
global.window = {addEventListener(){},Plotly:{react:async(_plot,traces,layout)=>{
  assert.equal(traces[1].x.length,traces[1].y.length);assert.equal(traces[1].x.length,traces[1].z.length);
  last={traces,layout};
}}};
global.Plotly=window.Plotly;
vm.runInThisContext(code);
const tick=()=>new Promise(resolve=>setImmediate(resolve));
async function change(key,value) {controls[key].value=value;controls[key].listeners.change();await tick();}
(async()=>{
  await tick();
  const count=(flight,powered)=>data[flight].points.filter(r=>!powered||r[data[flight].keys.indexOf('fully_powered')]).length;
  assert.equal(last.traces[1].x.length,count('51',true));
  await change('flight','50');assert.equal(last.traces[1].x.length,count('50',true));
  await change('scope','whole');assert.equal(last.traces[1].x.length,count('50',false));
  await change('view','height');assert.equal(last.layout.scene.zaxis.title.text,'Pressure altitude · m');
  assert.equal(last.layout.scene.aspectmode,'data');
  await change('flight','51');await change('view','field');assert.equal(last.traces[1].x.length,count('51',false));
  plot.events.plotly_click({points:[{customdata:last.traces[1].customdata[0]}]});
  assert(controls.selected.textContent.includes('reported GPS accuracy'));
  root.clientWidth=320;await change('scope','powered');assert.equal(last.traces[1].marker.size,3);
  console.log('PASS: flight, whole-record scope, vertical axis, point details and narrow-width data flow. Browser rendering not tested.');
})().catch(error=>{console.error(error);process.exitCode=1;});
