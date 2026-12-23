// One small, self-contained set of all the shots for cold starts.
// Run after rendering the full-resolution sheets. Requires @napi-rs/canvas and cwebp.
const {createCanvas,loadImage}=require('@napi-rs/canvas');
const {execFileSync}=require('node:child_process');
const root=__dirname+'/../../docs/field-lab/';
async function build(){
  const s=640, canvas=createCanvas(4*s,4*s), ctx=canvas.getContext('2d');
  ctx.imageSmoothingEnabled=true;
  ctx.imageSmoothingQuality='high';
  for(let i=0;i<9;i++){
    const sheet=await loadImage(root+(i<6?'air'+i:'macro'+(i-6))+'.webp');
    ctx.drawImage(sheet,i%3*s,Math.floor(i/3)*s,s,s);
    // Keep extra resolution for the closing zoom and static survey preview.
    if(i===5||i===1){
      const w=sheet.width/4,j=i===5?15:8;
      ctx.drawImage(sheet,j%4*w,Math.floor(j/4)*w,w,w,3*s,i===5?s:2*s,s,s);
    }
  }
  ctx.drawImage(await loadImage(root+'land.webp'),3*s,0,s,s);
  for(let i=0;i<2;i++)ctx.drawImage(await loadImage(root+'lens'+i+'.webp'),2*i*s,3*s,2*s,s);
  execFileSync('cwebp',['-quiet','-q','72','-alpha_q','40','-m','6','-o',root+'preview.webp','--','-'],{input:await canvas.encode('png')});
}
build().catch(e=>{console.error(e);process.exitCode=1});
