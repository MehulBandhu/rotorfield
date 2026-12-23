// Rebuild the GitHub README fallbacks with Node, @napi-rs/canvas and img2webp.
// The point clouds and transforms are shared with the interactive overview.
const fs=require('node:fs');
const path=require('node:path');
const {execFileSync}=require('node:child_process');
const {createCanvas}=require('@napi-rs/canvas');
require('../docs/field-lab/survey.js');
require('../docs/timeline/airframe.js');

const source=['land','quad','figures','render']
  .map(name=>fs.readFileSync(path.join(__dirname,name+'.js'),'utf8')).join('\n');
const {cloudRenderer,figures}=new Function(source+'\nreturn {cloudRenderer,figures};')();
const dest=path.join(__dirname,'../docs/assets');
const width=440,height=390,steps=13;
function render(day,dir){
  const name=day?'light':'dark';
  const cloud=createCanvas(width,width),fx=cloudRenderer(cloud.getContext('2d'));
  const output=createCanvas(width,height),ctx=output.getContext('2d');
  ctx.fillStyle=day?'#ffffff':'#0d1117';
  const frames=['-loop','0','-lossy','-m','4'];
  // One long frame per pose keeps the loops small. Interpolate only while
  // changing shape, including the transition back to Earth at the seam.
  function frame(i,j){
    const pose=i+j/steps;
    fx.draw(j?j/steps:1,2.5*Math.sin(2*Math.PI*pose/figures.length),day);
    ctx.fillRect(0,0,width,height);
    ctx.drawImage(cloud,0,(height-width)/2);
    if(!i&&!j){
      const still=path.join(dest,'overview-still'+(day?'-light':'')+'.webp');
      fs.writeFileSync(still,output.toBuffer('image/webp',93));
    }
    const file=path.join(dir,i+'-'+j+'.png');
    fs.writeFileSync(file,output.toBuffer('image/png'));
    frames.push('-d',j?'50':'1200','-q',j?'64':'86',file);
  }
  fx.select(0);
  for(let i=0;i<figures.length;i++){
    frame(i,0);
    fx.select((i+1)%figures.length);
    for(let j=1;j<steps;j++)frame(i,j);
  }
  const target=path.join(dest,'overview-'+name+'.webp');
  execFileSync('img2webp',[...frames,'-o',target],{stdio:'inherit'});
}
const tmp=fs.mkdtempSync(path.join(require('node:os').tmpdir(),'loop-'));
try {
  render(false,tmp);
  render(true,tmp);
} finally {
  fs.rmSync(tmp,{recursive:true,force:true});
}
