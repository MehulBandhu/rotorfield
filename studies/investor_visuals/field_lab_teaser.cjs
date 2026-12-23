// Text-free film for the README. Requires @napi-rs/canvas and img2webp.
// node studies/investor_visuals/field_lab_teaser.cjs
// Optional: pass --film to emit a 1920x960 25 fps H.264 study as well (requires FFmpeg).
const {createCanvas,loadImage}=require('@napi-rs/canvas');
const {once}=require('node:events');
const {spawn,execFileSync}=require('node:child_process');
const fs=require('node:fs');
const d=process.cwd()+'/docs/field-lab/';
const out=process.cwd()+'/tmp/field-teaser';
fs.mkdirSync(out,{recursive:true});
for(const a of ['survey','engine','graphics','context','flight','spins','sequence'])require(d+a+'.js');

async function render(){
  const {ramp}=RFArt;
  const route=RFMatch.make(30,RFMatch.example.route),flight=RFFlight.make(route);
  const recording=RFMatch.acquire(route,15,RFMatch.example.noise);
  let run;
  const terrain=RFArt.relief(createCanvas(1200,1200)),board=createCanvas(1000,1000);
  const plane=await loadImage(d+'aircraft.svg'),ring=await loadImage(d+'toroid.svg');
  const series=(prefix,n)=>Promise.all(Array.from({length:n},(_,i)=>loadImage(d+prefix+i+'.webp')));
  const images={plane,ring,tiles:await series('macro',3),air:await series('air',6),lens:await series('lens',2)};
  images.surface=RFFlight.landscape(await loadImage(d+'land.webp'),await loadImage(d+'land-height.png'),createCanvas);
  const shot=createCanvas(1920,960),c=shot.getContext('2d');
  const sm=createCanvas(1000,500),ctx=sm.getContext('2d');
  const hero=createCanvas(900,450),plot=createCanvas(900,340);
  RFFilm.hero(hero,images,flight);
  const duration=RFFilm.length+flight.shift;
  function compose(t){
    if(t<duration){
      const elapsed=t-flight.shift,station=RFFlight.at(flight,t);
      RFFilm.scene(shot,images,elapsed,RFFilm.pulse(elapsed,recording.observed[station.index]),flight);
    }else{
      run??=RFMatch.locate(route,recording);
      const u=t-duration;
      const f=u<1.3?-1:Math.min(29,Math.floor((u-1.3)*6.2));
      const progress=f===0?ramp(1.3,1.46,u):1;
      RFArt.field(board,terrain,route,run,f,progress,ramp(0,1.06,u));
      c.fillStyle='#10161c';c.fillRect(0,0,1920,960);
      c.drawImage(board,0,0,960,960);
      c.drawImage(hero,1070,94,740,370);
      if(f>=0){
        RFArt.plot(plot,run,f);
        c.drawImage(plot,1046,538,788,298);
      }
    }
    const fade=Math.max(1-ramp(0,.32,t),1-ramp(0,.45,Math.abs(t-duration)),ramp(duration+7,duration+7.6,t));
    if(fade>0){c.globalAlpha=fade;c.fillStyle='#0c0c0b';c.fillRect(0,0,1920,960);c.globalAlpha=1}
  }
  compose(7.95);
  fs.writeFileSync('docs/assets/field-lab.png',shot.toBuffer('image/png'));
  const movie=process.argv.includes('--film');
  const encoder=movie && spawn('ffmpeg',['-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgba','-s','1920x960',
    '-r','25','-i','-','-pix_fmt','yuv420p','-c:v','libx264','-threads','4','-crf','18','-maxrate','11000k','-bufsize','16000k','-preset','medium','-movflags','+faststart',
    '-metadata','title=RotorField | Flight over Block 8',
    '-metadata','comment=Simulated flight over GSI Block 8 with NASA SRTM elevations. Western texture derived from Sentinel-2 cloudless by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2016). https://s2maps.eu/ CC BY 4.0 https://creativecommons.org/licenses/by/4.0/',
    'docs/field-lab/RotorField-Flight.mp4'],{stdio:['pipe','ignore','inherit']});
  const files=[];
  for(let i=0;i<(duration+7.6)*25;i+=movie?1:2){
    compose(i/25);
    if(movie&&!encoder.stdin.write(shot.data()))await once(encoder.stdin,'drain');
    if(i%2)continue;
    ctx.drawImage(shot,0,0,1000,500);
    const name=out+'/f'+String(i).padStart(4,'0')+'.png';
    fs.writeFileSync(name,sm.toBuffer('image/png'));
    files.push(name);
  }
  if(movie){
    const done=once(encoder,'close');
    encoder.stdin.end();
    if((await done)[0])throw Error('Video encoding failed');
  }
  execFileSync('img2webp',['-loop','0','-lossy','-d','80','-q','77','-m','2',...files,'-o','docs/assets/field-lab.webp'],{stdio:'inherit'});
}
render().catch(e=>{console.error(e);process.exitCode=1});
