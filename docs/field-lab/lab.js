(() => {
  'use strict';
  const $=id=>document.getElementById(id);
  const ui=$('lab'), embedded=window.self!==window.top;
  const reduce=matchMedia('(prefers-reduced-motion: reduce)');
  if(embedded)document.body.classList.add('embedded');
  const media=globalThis.RFImages||{};
  const version=document.currentScript?.src ? new URL(document.currentScript.src).search : '';
  const source=name=>media[name]||name+version;
  function load(name) {const im=new Image();im.src=source(name);return im}
  const sheets=(name,n)=>Array.from({length:n},(_,i)=>load(name+i+'.webp'));
  const images={
    plane:$('plan').querySelector('img'),ring:load('toroid.svg'),height:load('land-height.png')
  };
  const create=(w,h)=>{
    const c=document.createElement('canvas');c.width=w;c.height=h;return c;
  };
  let loaded=0,total=0,pending=false,cuts=[],upgrade;
  const measureLabel=$('measure').firstChild;
  function loading(value) {
    pending=value;
    $('measure').disabled=value;
    $('measure').setAttribute('aria-busy',String(value));
    measureLabel.nodeValue=value?'Loading '+loaded+'/'+total:'Measure ';
  }
  function waitFor(assets) {
    const foreground=!images.surface;
    if(foreground)total+=assets.length;
    return Promise.all(assets.map(im=>new Promise(resolve=>{
      function complete(){
        if(foreground){
          loaded++;
          if(pending)loading(true);
        }
        resolve();
      }
      if(im.complete)complete();
      else im.onload=im.onerror=complete;
    })));
  }
  // Same frame indices as the full sheets. Keep the hero and zoom sharp.
  function unpack(sheet){
    const s=sheet.naturalWidth/4;
    function crop(x,y,cols=1){
      const out=create(s*cols,s);
      out.getContext('2d').drawImage(sheet,x*s,y*s,out.width,s,0,0,out.width,s);
      return out;
    }
    const shots=Array.from({length:9},(_,i)=>crop(i%3,Math.floor(i/3)));
    return {
      land:crop(3,0),air:shots.slice(0,6),tiles:shots.slice(6),
      lens:[crop(0,3,2),crop(2,3,2)],detail:{95:crop(3,1),24:crop(3,2)}
    };
  }
  function install(shots){
    const surface=RFFlight.landscape(shots.land,images.height,create);
    Object.assign(images,shots,{surface});
    RFFilm.hero($('hero'),images,flight);
  }
  async function fullSize(){
    const land=load('land.webp'),air=sheets('air',6),tiles=sheets('macro',3),lens=sheets('lens',2);
    const assets=[land,...air,...tiles,...lens];
    await waitFor(assets);
    if(assets.some(im=>!im.naturalWidth))throw new Error('Incomplete flight images');
    // Decode the imminent frames first to limit mobile memory use.
    await Promise.all([land.decode(),air[0].decode(),air[1].decode()]);
    const apply=()=>{
      install({land,air,tiles,lens,detail:null});
      cuts=[
        ...air.map((im,i)=>[.42+3.98*16*i/95,im]),
        ...tiles.map((im,i)=>[i?7.1+2.18*16*i/47:6.54,im]),
        ...lens.map((im,i)=>[i?9.42+1.53*16*i/31:9.38,im])
      ];
    };
    // Never rebuild the terrain or change resolutions in the middle of a shot.
    if(mode==='film')upgrade=apply;
    else apply();
  }
  async function start(){
    // The offline bundle already has all the full-resolution sheets.
    const preview=globalThis.RFImages?null:load('preview.webp');
    await waitFor([images.plane,images.ring,images.height,preview].filter(Boolean));
    await images.height.decode();
    if(!preview?.naturalWidth)return fullSize();
    install(unpack(preview));
    // A failed background transfer leaves the complete preview playable.
    fullSize().catch(()=>{});
  }
  const opening=start().catch(()=>{
    set('context','Terrain unavailable. Reload the experiment to restore the flight view.');
  });
  // Start decoding the next sheet shortly before it enters the view.
  let lastTime=-1;
  function prepareFrames(t){
    const then=t+.47;
    for(const [start,im] of cuts){
      if(start>lastTime && start<=then && start>t)im.decode().catch(()=>{});
    }
    lastTime=then;
  }
  RFSpins.prepare($('scene').getContext('2d'));
  const terrain=document.createElement('canvas');
  terrain.width=terrain.height=1200;
  RFArt.relief(terrain);
  let timeline,flight,recording;
  const rnd=()=>crypto.getRandomValues(new Uint32Array(1))[0];
  const readInput=group=>+document.querySelector('input[name="'+group+'"]:checked').value;
  const set=(id,text)=>{if($(id).textContent!==String(text))$(id).textContent=text};
  const format=n=>n.toLocaleString('en-US');
  const percent=p=>p>.999?'>99.9%':p<.001?'<0.1%':(100*p).toFixed(1)+'%';
  const example=RFMatch.example;
  let mode='ready',routeSeed=example.route,noiseSeed=example.noise,path,run,time=0,step=0,paused=true,last=0;
  let animation=0,session=0,drawn=-1;
  function announce(text){set('status',text)}
  function view(kind) {
    mode=ui.dataset.mode=kind;
    if(kind==='ready'&&upgrade){upgrade();upgrade=null}
    ui.querySelector('.filmtrans').hidden=kind!=='film';
    ui.querySelector('.transport').hidden=kind!=='match';
    $('film').hidden=kind!=='film';$('setup').hidden=kind==='match';
    $('results').hidden=kind!=='match';$('reset').hidden=kind==='ready';
    if(kind==='film'){
      $('setup').inert=true;
      $('field').parentElement.setAttribute('aria-hidden','true');
    } else {
      $('setup').inert=false;
      $('field').parentElement.removeAttribute('aria-hidden');
    }
  }
  function stop(){cancelAnimationFrame(animation);last=0}
  // Exact grid matches per 1,000 trials of check_field_lab.cjs, paired by noise level.
  const hits={20:{5:998,15:813,30:406},30:{5:999,15:928,30:634},40:{5:1000,15:975,30:792}};
  function conditions(){
    const count=hits[readInput('points')][readInput('noise')];
    set('context',format(count)+' of 1,000 simulated paths matched the right 200 m cell at these settings.');
  }
  function routeDraw(animate) {
    if(pending)loading(false);
    stop();session++;view('ready');paused=true;run=null;
    const n=readInput('points');path=RFMatch.make(n,routeSeed);
    flight=RFFlight.make(path);
    timeline=RFFilm.length+flight.shift;
    recording=null;
    if(images.surface)RFFilm.hero($('hero'),images,flight);
    const km=(path.length/1000).toFixed(2);
    set('distance',km+' km');
    conditions();
    $('field').setAttribute('aria-label','A '+km+' km path with '+n+' readings on the GSI Block 8 map. North is up.');
    const start=performance.now();
    const draw=now=>{
      const u=animate&&!reduce.matches?RFArt.ramp(0,680,now-start):1;
      RFArt.field($('field'),terrain,path,null,-1,1,u);
      if(u<1)animation=requestAnimationFrame(draw);
    };
    draw(start);announce('Path ready. '+n+' readings over '+km+' kilometres.');
  }
  function button(id,playing,label) {
    const b=$(id),name=(playing?'Pause ':'Play ')+label;
    if(b.title===name&&b.hasChildNodes())return;
    b.title=name;b.setAttribute('aria-label',name);
    b.innerHTML='<svg aria-hidden="true" viewBox="0 0 20 20"><path d="'+(playing?'M4 3h4v14H4zm8 0h4v14h-4z':'M5 2.5v15L17 10Z')+'"/></svg>';
  }
  function positionFilm() {
    const frame=$('filmStage'),c=$('scene');
    if(!frame.offsetWidth||!frame.offsetHeight)return;
    const d=Math.min(2,2400/frame.offsetWidth,1600/frame.offsetHeight);
    const w=Math.round(frame.offsetWidth*d),h=Math.round(frame.offsetHeight*d);
    if(w!==c.width||h!==c.height){c.width=w;c.height=h}
  }
  function paintFilm(){
    const t=time-flight.shift, pos=RFFlight.at(flight,time);
    const flying=time<flight.finish+.46;
    prepareFrames(time<4.6?time:t);
    const i=pos.index;
    if($('signal').classList.contains('route')!==flying)$('signal').classList.toggle('route',flying);
    const v=RFFilm.pulse(t,recording.observed[i]);
    const signed=RFFlight.signed;
    const [stage,title,meter,sub,context]=flying?
      ['01  /  04','Flight',signed(recording.observed[i])+' nT','Reading '+(i+1)+' / '+path.n,
       'Lighter blues indicate a stronger field. Each dot marks a reading.']:
      RFFilm.telemetry(t,v);
    if($('phase').textContent!==title)announce(title+'. '+context);
    set('stageNum',stage);set('phase',title);set('meter',meter);set('submeter',sub);set('context',context);
    $('clock').value=Math.round(1000*time/timeline);
    $('clock').style.setProperty('--progress',(100*time/timeline)+'%');
    $('clock').setAttribute('aria-valuetext',title+', '+meter+', reading '+(i+1)+' of '+path.n);
    RFFilm.scene($('scene'),images,t,v,flight);
    $('signal').hidden=!flying&&(t<RFFilm.on||t>=RFFilm.release&&t<RFFilm.record);
    const wave=$('wave');
    const desiredWidth=flying?Math.round(RFArt.clip(148*wave.clientWidth/Math.max(1,wave.clientHeight),320,2200)):1000;
    if(wave.width!==desiredWidth)wave.width=desiredWidth;
    if(flying){
      set('chartName','Map '+signed(recording.clean[i])+' nT');
      set('chartValue',(i*RFMatch.pitch/1000).toFixed(2)+' km');
      $('wave').setAttribute('aria-label','North-up flight track, mapped field in amber and readings in white.');
      RFArt.recording($('wave'),terrain,path,recording,pos);
    } else if(!$('signal').hidden){
      const coil=t>=RFFilm.record;
      set('chartName',coil?'Coil voltage · 3 ms':'Net magnetisation');
      set('chartValue',coil?v.field.toFixed(1)+' nT':(100*v.A).toFixed(1)+'% of equilibrium');
      $('wave').setAttribute('aria-label','Polarisation and coil signal at the last station.');
      RFFilm.renderWave($('wave'),t,v);
    }
  }
  let sweep=-1;
  function paintMatch(force=false){
    const idx=Math.min(path.n-1,Math.floor(step)),f=run.frames[idx],fin=idx===path.n-1;
    // Draw the candidate paths during the first few updates. The slider always
    // shows the full selected step, even when playback is paused mid-sweep.
    const grow=!paused&&!reduce.matches&&idx<4;
    const progress=grow?RFArt.ramp(0,.85,step-idx):1;
    const tick=Math.round(progress*(idx===0?28:12));
    if(idx===drawn&&!force&&sweep===tick)return;
    RFArt.field($('field'),terrain,path,run,idx,progress);
    sweep=tick;
    if(idx===drawn&&!force)return;
    drawn=idx;
    const bounds=RFArt.plot($('curve'),run,idx);
    set('hi',bounds.high);set('lo',bounds.low);
    set('step',(idx+1)+' / '+path.n);
    set('resultTitle',fin?(f.error===0?'Cell matched':'Cell missed'):'Map matching');
    set('prob',percent(f.top));set('count',format(f.count95));
    set('thirdLabel',fin?'Grid error':'All starts');
    set('third',fin?format(Math.round(f.error))+' m':format(run.starts.length));
    set('again',fin?'Replay':'Show result');set('rate','σ '+readInput('noise')+' nT');
    $('scrub').value=idx+1;
    $('scrub').style.setProperty('--progress',(100*idx/(path.n-1))+'%');
    $('scrub').setAttribute('aria-valuetext',(idx+1)+' of '+path.n+' readings');
    const summary=fin?(f.error===0?'The estimated and actual starts share a 200 m grid cell.':'The amber estimate missed the white start by '+format(Math.round(f.error))+' m.'):
      idx===0?'One reading fits every start because the sensor offset is unknown.':
      'White dots cover 95% of the probability. Amber marks the leading path.';
    set('context',summary);
    $('field').setAttribute('aria-label',summary+' '+f.count95+' candidate '+(f.count95===1?'start':'starts')+' in the 95% set.');
    if(idx===0)announce('Searching '+format(run.starts.length)+' possible starts.');
    if(fin)announce(summary+' Top cell probability '+percent(f.top)+'.');
  }
  function finish(){step=path.n-1;stop();paused=true;button('pauseMatch',false,'matching');paintMatch(true)}
  function match(startPaused=false){
    stop();run??=RFMatch.locate(path,recording);view('match');drawn=-1;step=0;paused=startPaused;
    $('scrub').max=path.n;
    button('pauseMatch',!paused,'matching');paintMatch();
    if(!paused)animation=requestAnimationFrame(loop);
  }
  function loop(now) {
    if(paused)return;
    const dt=last===0?0:Math.min(.09,(now-last)*.001);last=now;
    if(mode==='film'){
      time+=dt;
      if(time>=timeline){match();return}
      paintFilm();
    } else if(mode==='match'){
      const interval=step<1 ? 1.25 : step<4 ? .59 : .255;
      step+=dt/interval;
      if(step>=path.n-1){finish();return}
      paintMatch();
    } else return;
    animation=requestAnimationFrame(loop);
  }
  function pause(value) {
    stop();paused=value;
    if(mode==='film')button('pause',!paused,'measurement');
    if(mode==='match')button('pauseMatch',!paused,'matching');
    if(!paused&&mode!=='ready')animation=requestAnimationFrame(loop);
  }
  async function measure(){
    // Keep the selected route visible while a cold cache fills. The film's
    // play, seek and keyboard handlers must not run before its images arrive.
    if(pending)return;
    const id=++session;
    loading(true);
    announce('Loading the flight. It will start when the images are ready.');
    await opening;
    if(id!==session)return;
    loading(false);
    stop();
    run=null;recording=RFMatch.acquire(path,readInput('noise'),noiseSeed);
    if(!images.surface||!images.plane.naturalWidth){
      match(true);
      const notice='Flight images unavailable. Press Play to match the readings, or reload to retry the flight.';
      set('context',notice);announce(notice);
      return;
    }
    time=0;paused=true;view('film');positionFilm();
    if(embedded&&!expanded)window.parent.postMessage({type:'rotorfield-view'},'*');
    paintFilm();pause(reduce.matches);
  }
  $('new').onclick=()=>{routeSeed=rnd();noiseSeed=rnd();routeDraw(true)};
  $('points').onchange=()=>routeDraw(true);
  $('error').onchange=conditions;
  $('measure').onclick=measure;
  $('reset').onclick=()=>{
    routeSeed=example.route;noiseSeed=example.noise;
    for(const radio of ui.querySelectorAll('input[type=radio]'))radio.checked=radio.defaultChecked;
    routeDraw(false);
  };
  $('back').onclick=()=>routeDraw(false);
  $('skip').onclick=()=>match(reduce.matches);
  $('pause').onclick=()=>pause(!paused);
  $('pauseMatch').onclick=()=>{
    if(step>=path.n-1)match();else pause(!paused);
  };
  $('again').onclick=()=>step>=path.n-1?match():finish();
  $('clock').oninput=e=>{pause(true);time=timeline*Number(e.target.value)/1000;paintFilm()};
  $('scrub').oninput=e=>{pause(true);step=Number(e.target.value)-1;paintMatch()};
  document.addEventListener('visibilitychange',()=>{last=0});
  // A window-sized fallback also works in embedded browsers without fullscreen support.
  let expanded=false;
  function resizeScreen(active){
    expanded=active;
    document.body.classList.toggle('expanded',active);
    const toggle=$('expand');
    toggle.setAttribute('aria-pressed',String(active));
    toggle.title=active?'Exit full screen':'Full screen';
    toggle.setAttribute('aria-label',toggle.title);
    toggle.querySelector('span').textContent=active?'Exit':'Full screen';
    if(embedded)window.parent.postMessage({type:'rotorfield-expand',active:active&&!document.fullscreenElement},'*');
    if(mode==='film'){positionFilm();paintFilm()}
  }
  async function changeScreen(){
    if(expanded){
      if(document.fullscreenElement)await document.exitFullscreen();
      else resizeScreen(false);
      return;
    }
    if(document.fullscreenEnabled && document.documentElement.requestFullscreen){
      try {await document.documentElement.requestFullscreen();return} catch { /* use page view */ }
    }
    resizeScreen(true);
  }
  $('expand').onclick=changeScreen;
  document.addEventListener('fullscreenchange',()=>resizeScreen(!!document.fullscreenElement));
  window.addEventListener('message',e=>{
    if(embedded && e.source===window.parent && e.data?.type==='rotorfield-collapse')resizeScreen(false);
  });
  document.addEventListener('keydown',e=>{
    if(e.key==='Escape'&&expanded){if(!document.fullscreenElement)resizeScreen(false);return}
    if(e.code==='Space' && mode!=='ready' && !e.target.closest('input,button') && !e.repeat){
      e.preventDefault();
      if(mode==='match'&&step>=path.n-1)match();else pause(!paused);
    }
    if(e.key==='Escape'&&mode!=='ready'){routeDraw(false);$('measure').focus({preventScroll:true})}
  });
  new ResizeObserver(()=>{
    if(embedded&&!expanded)window.parent.postMessage({type:'rotorfield-height',height:Math.ceil(ui.getBoundingClientRect().height)},'*');
  }).observe(ui);
  new ResizeObserver(()=>{
    if(mode==='film'){positionFilm();paintFilm()}
  }).observe($('filmStage'));
  routeDraw(false);
})();
