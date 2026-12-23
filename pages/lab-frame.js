(() => {
  const frame=document.getElementById('path-finder');
  window.addEventListener('message',e=>{
    if(e.origin!==location.origin||e.source!==frame.contentWindow)return;
    if(e.data?.type==='rotorfield-view'){
      const r=frame.getBoundingClientRect();
      if(r.top<50||r.bottom>innerHeight){
        const top=Math.max(52,(innerHeight-r.height+48)/2);
        window.scrollBy({top:r.top-top,behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'});
      }
      return;
    }
    if(e.data?.type==='rotorfield-expand'){
      document.documentElement.classList.toggle('film-expanded',!!e.data.active);
      return;
    }
    if(e.data?.type!=='rotorfield-height'||document.documentElement.classList.contains('film-expanded'))return;
    const height=Number(e.data.height);
    if(height>285&&height<1850)frame.style.height=Math.ceil(height)+'px';
  });
  document.addEventListener('keydown',e=>{
    if(e.key==='Escape'&&document.documentElement.classList.contains('film-expanded')){
      frame.contentWindow.postMessage({type:'rotorfield-collapse'},location.origin);
    }
  });
  frame.addEventListener('load',()=>{
    document.documentElement.classList.remove('film-expanded');
    const lab=frame.contentDocument?.querySelector('#lab');
    if(lab)frame.style.height=lab.offsetHeight+'px';
  });
})();
