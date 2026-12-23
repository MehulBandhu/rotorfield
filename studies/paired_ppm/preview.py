from figure import *
# WebP for GitHub, H.264 for the review. Avoid GIF palette banding.
w,h=960,540
p=subprocess.Popen(['ffmpeg','-loglevel','error','-i',str(OUT/'ppm-drift.mp4'),'-vf','fps=10,scale=960:540:flags=lanczos','-pix_fmt','rgb24','-f','rawvideo','-'],stdout=subprocess.PIPE)
def getframe():
    b=p.stdout.read(w*h*3)
    assert len(b)==w*h*3
    return Image.frombytes('RGB',(w,h),b)
first=getframe()
first.save(OUT/'ppm-drift.webp',save_all=True,append_images=[getframe() for _ in range(239)],format='WEBP',loop=0,method=4,quality=87,duration=100)
assert p.wait()==0
im=Image.open(OUT/'ppm-drift.webp')
print('frames',im.n_frames)
total=0
for i in range(im.n_frames):
    im.seek(i);im.load();total+=im.info.get('duration',0)
print('milliseconds',total)
assert total==24000
im.save(R/'poster-check.png')
