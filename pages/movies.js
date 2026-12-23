// Load each poster on approach. Respect manual pauses and reduced motion.
(() => {
  const reduced=matchMedia('(prefers-reduced-motion: reduce)');
  for(const film of document.querySelectorAll('video[data-poster]')){
    whenNear(film,()=>{film.poster=film.dataset.poster});
    if(!('IntersectionObserver' in window))continue;
    let visible=false,started=false,resume=false;
    function sync(){
      if(!visible||document.hidden){
        if(!film.paused){resume=true;film.pause()}
      }else if(!reduced.matches&&(!started||resume)){
        resume=false;started=true;
        film.play().catch(()=>{});
      }
    }
    film.addEventListener('play',()=>{started=true;resume=false});
    const watch=new IntersectionObserver(([entry])=>{
      visible=entry.isIntersecting&&(visible||entry.intersectionRatio>=.4);
      sync();
    },{threshold:[0,.4]});
    watch.observe(film);
    document.addEventListener('visibilitychange',sync);
  }
})();
