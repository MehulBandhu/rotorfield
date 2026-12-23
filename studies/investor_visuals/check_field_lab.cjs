// Run with Node 18+ from the repository. Optional argument is the repeat count.
// All cases use the identical display raster that runs in the interactive reader.
'use strict';
const assert = require('node:assert/strict');
const {Worker, isMainThread, workerData, parentPort} = require('node:worker_threads');
require('../../docs/field-lab/survey.js');
require('../../docs/field-lab/engine.js');
const {map, make, run, sample, pitch} = globalThis.RFMatch;

require('../../docs/field-lab/graphics.js');
require('../../docs/field-lab/context.js');
require('../../docs/field-lab/flight.js');
require('../../docs/field-lab/spins.js');
require('../../docs/field-lab/sequence.js');
function flightTest(){
  const {at,make:plan,camera,field}=RFFlight;
  const surface={altitude:(x,y)=>2+.04*Math.sin(x*.3+y*.1)};
  const close=(a,b,tol=1e-8)=>assert.ok(Math.abs(a-b)<tol,a+' != '+b);
  for(let x=0;x<=100;x++)for(let y=0;y<=100;y++)assert.equal(field(x,y),sample(x,y));
  for(const n of [20,30,40]){
    const r=make(n,RFMatch.example.route),flight=plan(r);
    for(const noise of [5,15,30]){
      const record=RFMatch.acquire(r,noise,RFMatch.example.noise);
      const matched=RFMatch.locate(r,record);
      // A seek must not consume any new random numbers or redraw the errors.
      assert.strictEqual(record.observed,matched.observed);
      assert.strictEqual(record.clean,matched.clean);
      for(let i=n-1;i>=0;i--){
        const t=flight.finish-(n-1-i)*.36,p=at(flight,t);
        assert.equal(p.index,i);
        close(p.metres,i*pitch);
        close(p.x,r.points[i].x);close(p.y,r.points[i].y);
        close(record.clean[i],field(p.x,p.y));
        const pulse=RFFilm.pulse(t-flight.shift,record.observed[p.index]);
        close(pulse.field-RFMatch.receiver.base,matched.observed[i]);
        for(const [w,h] of [[1000,500],[420,720]]){
          const lens=camera(surface,flight,t,w,h),q=lens.project(r.points[i]);
          close(q.x,lens.cx);close(q.y,lens.cy);
          assert.ok(q.x>.1*w && q.x<.9*w && q.y>.1*h && q.y<.9*h);
          if(t>=4.4){
            for(const station of r.points){
              const marker=lens.project(station);
              assert.ok(marker.x>0 && marker.x<w && marker.y>0 && marker.y<h);
            }
          }
          const focus=lens.ray(lens.cx,lens.cy);
          close(focus.x,p.x);close(focus.y,p.y);
        }
      }
    }
  }
}

function referenceTest() {
  for(let b=-300;b<300;b++){
    for(let c=0;c<3;c++) assert.ok(RFArt.tint(b,c)<RFArt.tint(b+1,c));
  }
  for (const b of [42100, 42892.61, 43000, 43534.751, 43900]) {
    const v=RFFilm.pulse(RFFilm.length,b-RFMatch.receiver.base);
    assert.equal(v.read,RFMatch.receiver.capture);
    assert.equal(v.charge,RFMatch.receiver.polarise);
    assert.equal(v.f,RFMatch.receiver.gamma*b);
    assert.equal(v.envelope,Math.exp(-v.read/RFMatch.receiver.T2));
    assert.ok(Math.abs(RFMatch.readField(b)-b)<1e-7);
  }
  assert.equal(map.values.length, map.w * map.h);
  assert.throws(() => make(1, 0));
  assert.throws(() => run(make(20, 4), 0, 0));
  for (let i = 0; i < map.values.length; i++) {
    assert.equal(sample(i%map.w, Math.floor(i/map.w)), map.values[i]);
  }
  const route = make(20, 20261223), sigma = 15, seed = 4191;
  const result = run(route, sigma, seed);
  assert.deepEqual(result.observed,run(route,sigma,seed).observed);
  const {starts, frames, observed} = result;
  assert.equal(frames[0].count95,starts.length);
  assert.equal(frames[0].top,1/starts.length);
  for (const [i,frame] of frames.entries()) {
    // Recompute each prefix directly with one shared nuisance offset.
    const ll = starts.map(start => {
      const residual = route.offsets.slice(0,i+1).map((p,j) =>
        observed[j] - sample(start.x + p.x, start.y + p.y));
      const mean = residual.reduce((a,b) => a+b,0) / residual.length;
      return -residual.reduce((a,b) => a + (b-mean)**2,0)/(2*sigma*sigma);
    });
    const peak = Math.max(...ll);
    const norm = ll.reduce((a,b) => a+Math.exp(b-peak),0);
    for (let j = 0; j < starts.length; j++) {
      assert.ok(Math.abs(frame.probs[j] - Math.exp(ll[j]-peak)/norm) < 4e-8);
    }
    assert.ok(Math.abs(frame.top-1/norm) < 1e-11);
    assert.equal(frame.probs.filter(p => p>=frame.cutoff).length,frame.count95);
    assert.ok(frame.mass95 >= 0.95);
    const before = frame.probs.reduce((s,p) => p>frame.cutoff ? s+p : s,0);
    assert.ok(before < 0.95);
    assert.ok(Math.abs(frame.probs.reduce((s,p) => s+p,0)-1) < 1e-6);
    const fittedResidual = observed.slice(0,i+1).reduce((a,b,k) => a+b-frame.fitted[k],0);
    assert.ok(Math.abs(fittedResidual)/(i+1) < 0.0001);
  }
  // Changing the final reading cannot affect any earlier posterior.
  const changed = make(20,20261223);
  changed.points[19] = changed.points[0];
  const alternate = run(changed,sigma,seed);
  for(let i=0;i<19;i++) assert.deepEqual(frames[i].probs,alternate.frames[i].probs);
  assert.notDeepEqual(frames[19].probs,alternate.frames[19].probs);
}

function simulate(n, count) {
  const cases = [5,15,30].map(sigma => ({n,sigma,count,exact:0,within200:0,covered:0,
    high:0,wrongHigh:0,errors:[],best:[],candidates:[]}));
  for(let trial=0;trial<count;trial++) {
    const route = make(n,trial);
    assert.equal(route.length,(n-1)*pitch);
    const flight=RFFlight.make(route);
    for(const [i,p] of route.points.entries()){
      const q=RFFlight.at(flight,flight.finish-(n-1-i)*.36);
      assert.equal(q.index,i);
      assert.ok(Math.hypot(q.x-p.x,q.y-p.y)<1e-9);
      assert.ok(Math.abs(RFFlight.field(q.x,q.y)-sample(p.x,p.y))<1e-8);
    }
    for (let k=1;k<n;k++) {
      const a=route.points[k-1],b=route.points[k];
      assert.ok(Math.abs(Math.hypot(a.x-b.x,a.y-b.y)*map.dx-pitch)<1e-8);
    }
    for (const c of cases) {
      const r=run(route,c.sigma,0x19e + trial);
      const f=r.frames[n-1];
      assert.deepEqual(r.starts[r.truthIndex],route.points[0]);
      assert.ok(Number.isFinite(f.error) && f.top>0 && f.top<=1);
      c.candidates.push(r.starts.length);
      c.exact+=f.error===0;
      c.within200+=f.error<=200;
      c.covered+=f.probs[r.truthIndex]>=f.cutoff;
      c.high+=f.top>=0.95;
      c.wrongHigh+=f.top>=0.95 && f.error!==0;
      c.errors.push(f.error);
      c.best.push(f.top);
    }
  }
  return cases.map(({errors,best,candidates,...c}) => {
    const sorted=errors.sort((a,b)=>a-b);
    return {...c,meanTop:+(best.reduce((a,b)=>a+b,0)/count).toFixed(4),
      p95m:+sorted[Math.ceil(0.95*count)-1].toFixed(1),
      minStarts:Math.min(...candidates),maxStarts:Math.max(...candidates)};
  });
}
if (isMainThread) {
  const count=Number(process.argv[2] || 100);
  assert.ok(Number.isInteger(count) && count>=1);
  referenceTest();flightTest();
  console.log('Projection, route, sample, waveform and recording handoff checks passed.');
  console.log('Marginal likelihood, normalization, offset, prefix and tie checks passed.');
  Promise.all([20,30,40].map(n => new Promise((resolve,reject) => {
    new Worker(__filename,{workerData:{n,count}}).on('message',resolve).on('error',reject);
  }))).then(rows => console.table(rows.flat())).catch(e => {throw e;});
} else parentPort.postMessage(simulate(workerData.n,workerData.count));
