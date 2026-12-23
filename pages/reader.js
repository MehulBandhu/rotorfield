// Shared by the overview, the timeline and the measurement plots.
function whenNear(element,callback,margin=500) {
  if(!('IntersectionObserver' in window)){callback();return}
  const observer=new IntersectionObserver(([entry])=>{
    if(!entry.isIntersecting)return;
    observer.disconnect();
    callback();
  },{rootMargin:margin+'px 0px'});
  observer.observe(element);
}
let aircraftRequest;
function aircraftReady(){
  if(!aircraftRequest)aircraftRequest=import('./docs/timeline/airframe.js')
    .catch(error=>{aircraftRequest=null;throw error});
  return aircraftRequest;
}
for(const slot of document.querySelectorAll('.motion-slot')){
  whenNear(slot,()=>slot.replaceWith(slot.querySelector('template').content),520);
}
