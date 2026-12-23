const list=document.querySelector('#rotorfield+p+ol');
if(!list||!window.RFMatch?.map)return;
const links=Array.from(list.querySelectorAll('a'));
if(links.length!==figures.length)return;
const canvas=document.createElement('canvas'),ctx=canvas.getContext('2d');
if(!ctx)return;
const wrap=document.createElement('div'),preview=document.createElement('button');
const cloud=cloudRenderer(ctx);
const reduced=matchMedia('(prefers-reduced-motion: reduce)'),day=matchMedia('(prefers-color-scheme:light)');
const names=['Earth’s magnetic field','The PPM-Lite prototype','The quadcopter and boom','The miniature toroidal sensor','A route over the GSI map','A neural network','The survey aircraft'];
let wanted=-1,current=-1,start=0,last=0,clock=0,frame=0,visible=true,timer;
function render(now) {
  frame=0;
  if(!visible||document.hidden)return;
  const t=reduced.matches?1:clamp((now-start)/685);
  if(t<1||now-last>48||!last){
    if(last)clock+=min(80,now-last)*.001;
    cloud.draw(t,reduced.matches?0:clock,day.matches);
    last=now;
  }
  if(!reduced.matches)queue();
}
function queue() {
  if(!frame&&visible&&!document.hidden)frame=requestAnimationFrame(render);
}
function activate(i) {
  clearTimeout(timer);
  wanted=i;
  if(i===current)return;
  if(i===figures.length-1&&!window.RotorFieldExterior){
    aircraftReady().then(()=>{if(wanted===i)activate(i)}).catch(()=>{});
    return;
  }
  cloud.select(i);
  start=performance.now();
  current=i;
  for(const row of list.children)row.toggleAttribute('data-active',row===links[i].parentElement);
  for(const a of links)a.toggleAttribute('data-active',a===links[i]);
  preview.setAttribute('aria-label',names[i]+'. Show next illustration');
  last=0;
  queue();
}
function fit(){
  const w=min(760,round(preview.clientWidth*min(2,max(1.5,devicePixelRatio||1))));
  if(!w)return;
  if(canvas.width!==w||canvas.height!==w)canvas.width=canvas.height=w;
  last=0;
  queue();
}
function hover(e){
  if(e.pointerType==='touch')return;
  const a=e.target.closest('a')||e.target.closest('li')?.querySelector('a');
  if(!a)return;
  const index=links.indexOf(a);
  clearTimeout(timer);
  if(index>=0)timer=setTimeout(()=>activate(index),55);
}
// Warm the last shape while the reader is exploring the other links.
list.addEventListener('pointerenter',()=>aircraftReady().catch(()=>{}),{once:true});
list.addEventListener('pointerover',hover);
list.addEventListener('pointerleave',()=>clearTimeout(timer));
list.addEventListener('focusin',e=>{
  const index=links.indexOf(e.target);
  if(index>=0)activate(index);
});
preview.type='button';
preview.title='Show next illustration';
preview.addEventListener('click',()=>activate((current+1)%links.length));
list.setAttribute('role','list');
wrap.className='rf-overview';
canvas.setAttribute('aria-hidden','true');
preview.append(canvas);
list.before(wrap);
wrap.append(list,preview);
activate(0);
fit();
if('ResizeObserver' in window)new ResizeObserver(fit).observe(preview);
else addEventListener('resize',fit);
if('IntersectionObserver' in window)new IntersectionObserver(([entry])=>{
  visible=entry.isIntersecting;
  if(visible)fit();
}).observe(wrap);
for(const opt of [day,reduced])opt.addEventListener('change',fit);
document.addEventListener('visibilitychange',fit);
addEventListener('pageshow',fit);
