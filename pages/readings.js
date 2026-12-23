// Add a keyboard and pointer readout to the two measured flight traces.
(() => {
  const plot = document.querySelector('img[src$="/vector-flight.webp"]');
  if (!plot) return;
  whenNear(plot,async()=>{
    // Keep the figure usable if the measurements are unavailable.
    try {
      const reply=await fetch('docs/evidence/rf-readings.csv');
      if(!reply.ok)return;
      const rows=(await reply.text()).trim().split(/\r?\n/).slice(1).map(row=>row.split(',').map(Number));
      if(rows.some(r=>r.length!==8||!r.every(Number.isFinite)))return;
      if([19.65,55.05].every(t=>rows.some(r=>r[0]===t)))enhance(rows);
    } catch { /* The static plot and source link remain available. */ }
  },1000);
  function enhance(rows){
    const wrap=document.createElement('div');
    wrap.style.cssText='position:relative;background:#0d1117;margin-bottom:14px;line-height:1.45;color:#c3d1df';
    plot.replaceWith(wrap);
    const panel=document.createElement('div');
    panel.style.cssText='position:relative;cursor:crosshair;touch-action:pan-y';
    const result=document.createElement('output');
    result.style.cssText='display:flex;flex-wrap:wrap;justify-content:center;gap:4px 16px;padding:8px 10px 12px;font:12px/1.55 ui-monospace,monospace;border-top:1px solid #263140';
    plot.style.display='block';
    panel.append(plot);
    wrap.append(panel,result);
    function marker(css) {
      const e=document.createElement('span');
      e.style.cssText='position:absolute;pointer-events:none;'+css;
      panel.append(e);
      return e;
    }
    const guide=marker('top:7.1%;height:77.3%;width:1px;background:#d2e4fc77;transform:translateX(-.5px)');
    const dots=['#e88980','#88b9ec'].map(color=>marker('width:7px;height:7px;background:'+color+';border-radius:50%;border:1px solid white;box-shadow:0 0 0 2px #0d1117aa;transform:translate(-50%,-50%)'));
    const passes=[19.65,55.05].map(length=>{
      const series=rows.filter(r=>r[0]===length);
      return {series,mean:[5,7].map(k=>series.reduce((sum,r)=>sum+r[k],0)/series.length)};
    });
    let col=0,index=0;
    function show(which,i) {
      col=which;
      const p=passes[col], end=col?55.05:20;
      index=Math.max(0,Math.min(i,p.series.length-1));
      const v=p.series[index],pos=100*(.098+col*.466+v[1]/end*.414)+'%';
      guide.style.left=pos;
      for (let j=0;j<2;j++){
        const deviation=v[5+2*j]-p.mean[j];
        dots[j].style.left=pos;
        dots[j].style.top=(100*((j?.6595:.2555)-.1845*deviation/(j?120:3000)))+'%';
      }
      const labels=[v[1].toFixed(3)+' s',...['X','Y','Z'].map((axis,k)=>axis+' '+v[k+2].toFixed(2)+' µT'),
        'Raw '+v[5].toFixed(1)+' nT','Cal. '+v[7].toFixed(1)+' nT'];
      result.replaceChildren(...labels.map((label,k)=>{
        const s=document.createElement('span');
        s.textContent=label;
        s.style.whiteSpace='nowrap';
        if(k>=4) s.style.color=k===4?'#e88980':'#88b9ec';
        return s;
      }));
      panel.setAttribute('aria-label', v[0]+' s · '+labels.join(', '));
    }
    function locate(e){
      const box=panel.getBoundingClientRect();
      const x=(e.clientX-box.left)/box.width;
      const side=x>.538?1:0, portion=(x-.098-side*.466)/.414;
      if (portion<0||portion>1) return;
      const t=portion*(side?55.05:20), data=passes[side].series;
      let lo=0, hi=data.length-1;
      while(lo<hi){
        const mid=Math.floor((lo+hi)/2);
        if(data[mid][1]<t) lo=mid+1;
        else hi=mid;
      }
      if(lo>0 && t-data[lo-1][1]<data[lo][1]-t) lo--;
      show(side,lo);
    }
    panel.tabIndex=0;
    panel.addEventListener('pointermove',locate);
    panel.addEventListener('pointerdown',locate);
    panel.addEventListener('keydown',e=>{
      if(!['ArrowLeft','ArrowRight','Home','End'].includes(e.key))return;
      e.preventDefault();
      if(e.key==='Home')return show(0,0);
      if(e.key==='End')return show(1,passes[1].series.length-1);
      const step=e.key==='ArrowRight'?1:-1, next=index+step;
      if(next<0 && col===1)show(0,passes[0].series.length-1);
      else if(next>=passes[col].series.length && col===0)show(1,0);
      else show(col,next);
    });
    show(0, Math.floor(passes[0].series.length/2));
  }
})();
