from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[2]
A, E = ROOT / "docs/assets", ROOT / "docs/evidence"
BG, LINE, WHITE, MUTE = "#0b1024", "#293550", "#f4f7ff", "#aab9d6"
CYAN, ROSE, GOLD = "#63e5d1", "#ff978a", "#ffd48a"
CM = LinearSegmentedColormap.from_list("rock", ["#87e7e4","#3fa3b6","#305585","#182449","#784367","#e97e74","#ffdb9e"])


def data(name):
    return pd.read_csv(E / (name+".csv"))


@lru_cache(None)
def font(size, kind):
    sans = Path("/System/Library/Fonts/HelveticaNeue.ttc")
    mono = Path("/System/Library/Fonts/Menlo.ttc")
    if sans.exists():
        return ImageFont.truetype(str(mono if kind == "m" else sans), size, index=int(kind == "b"))
    from matplotlib.font_manager import FontProperties, findfont
    return ImageFont.truetype(findfont(FontProperties(family="DejaVu Sans Mono" if kind=="m" else "DejaVu Sans",
                                                        weight="bold" if kind=="b" else "normal")), size)


class Plate:
    def __init__(self, height, tag, title, label, scale=2):
        self.s = scale
        self.im = Image.new("RGB", (1000*scale, height*scale), BG)
        self.draw = ImageDraw.Draw(self.im)
        self.txt(36, 31, tag.upper(), 14, CYAN, "m")
        self.txt(964, 31, label.upper(), 14, MUTE, "m", "rm")
        self.line([(36, 52), (964, 52)], LINE)
        if title:
            self.txt(35, 85, title, 26, WHITE, "b")

    def txt(self, x, y, text, size=16, color=WHITE, kind="", anchor="lm"):
        self.draw.text((x*self.s,y*self.s), str(text), font=font(round(size*self.s),kind), fill=color, anchor=anchor)

    def line(self, pts, color=LINE, width=1):
        self.draw.line([(round(x*self.s),round(y*self.s)) for x,y in pts], fill=color, width=max(1,round(width*self.s)),joint="curve")

    def dot(self, x, y, r, color, edge=None, w=1):
        self.draw.ellipse(tuple(round(v*self.s) for v in (x-r,y-r,x+r,y+r)), fill=color,outline=edge,width=round(w*self.s))

    def layer(self, grid, x, y):
        self.im.paste(Image.fromarray(grid.astype("uint8")), (int(self.s*x),int(self.s*y)))

    def save(self, name):
        self.im.save(A/(name+".png"), optimize=True)

    def key(self,x,y,name,col):
        self.line([(x,y),(x+24,y)],col,3)
        self.txt(x+33,y,name,16,col)

    def bar(self,x,y,length,low,high):
        a = np.linspace(0,1,length*self.s)
        self.layer(np.tile(CM(a,bytes=True)[None,:,:3],(8*self.s,1,1)),x,y)
        self.txt(x,y+22,low,14,MUTE,"m")
        self.txt(x+length,y+22,high,14,MUTE,"m","rm")

    def axes(self, box, xlim, ylim, xt, yt, xlab, ylab):
        x,y,w,h = box
        X = lambda v:x+w*(v-xlim[0])/(xlim[1]-xlim[0])
        Y = lambda v:y+h-h*(v-ylim[0])/(ylim[1]-ylim[0])
        for v in yt:
            self.line([(x,Y(v)),(x+w,Y(v))],LINE)
            self.txt(x-12,Y(v),f"{v:,}",14,MUTE,"m","rm")
        for v in xt:
            self.txt(X(v),y+h+20,v,14,MUTE,"m","mm")
        self.txt(x,y-25,ylab,16,WHITE,"b")
        self.txt(x+w/2,y+h+48,xlab,15,MUTE,"","mm")
        return X,Y


def gif(frames, name, ms=100, hold=2000):
    frames[0].save(A/(name+".gif"), save_all=True, append_images=frames[1:], loop=0, optimize=True,
                   duration=[ms]* (len(frames)-1)+[hold],disposal=1)


def drift():
    p=Plate(431,"03   /   Position error","How much does a magnetic reading help?","Replay    /    Simulation")
    a=data("inertial-windows").groupby("horizon_s").error_vs_gps_m
    x,y=p.axes((90,165,340,184),(0,60),(0,300),[0,10,20,30,40,50,60],[0,100,200,300],"Seconds since last GPS fix","Flight logs   /   median error vs GPS (m)")
    m=a.median()
    p.line(list(zip(x(m.index),y(m))),ROSE,2.7)
    for t,v in m.items():
        p.dot(x(t),y(v),4,ROSE,BG)
    p.txt(411,176,"254 m",18,ROSE,"b","rm")
    p.txt(90,104+10,"F450    /    six flight recordings",14,MUTE,"m")
    p.line([(493,115),(493,379)],LINE)
    d=data("gsi-long-routes")
    d=d[d.motion=="ground speed"].groupby("km")[["dr_m","mag_m"]].median()
    p.txt(570,114,"GSI    /    100 simulated routes",14,MUTE,"m")
    x,y=p.axes((570,165,365,184),(10,50),(0,1000),[10,25,50],[0,250,500,750,1000],"Distance along route (km)","Ground speed + heading   /   median error (m)")
    for series,c in [(d.dr_m,ROSE),(d.mag_m,CYAN)]:
        p.line(list(zip(x(series.index),y(series))),c,2.7)
        for t,v in series.items():
            p.dot(x(t),y(v),5,c,BG)
    p.txt(920,163,"942 m",18,ROSE,"b","rm")
    p.txt(920,323,"19 m",18,CYAN,"b","rm")
    p.key(578,183,"Motion only",ROSE)
    p.key(578,208,"With magnetics",CYAN)
    p.save("position-error")

    p=Plate(440,"S1   /   F450 assumptions","Inertial drift still dominates the five-kilometre routes","Simulation")
    a=data("gsi-through-time")
    x,y=p.axes((86,145,850,215),(0,1010),(0,12),[0,200,400,600,800,1000],[0,3,6,9,12],"Elapsed time (s)","Median horizontal error (km)   /   same 30 routes")
    for key,col in [("inertial_m",ROSE),("aided_m",CYAN)]:
        p.line(list(zip(x(a.t_s),y(a[key]/1000))),col,2.4)
    p.key(100,177,"Inertial only",ROSE)
    p.key(100,205,"Inertial + magnetic",CYAN)
    p.save("f450-inertial")

    p=Plate(455,"S2   /   Flight plan","A second way to estimate position","240 simulated replays")
    d=data("gsi-plan-comparison")
    p.key(518,85,"Schedule only",ROSE)
    p.key(715,85,"Schedule + magnetic",CYAN)
    p.txt(955,129,"Wins / 40",15,MUTE,"m","rm")
    for v in range(0,61,10):
        p.line([(270+v*9,147),(270+v*9,380)],LINE)
        p.txt(270+v*9,130,v,14,MUTE,"m","mm")
    for i,((r,s),a) in enumerate(d.groupby(["radius_m","scenario"],sort=False)):
        yy=168+i*37+(14 if i>=3 else 0)
        p.txt(38,yy,f"{r/1000:g} km",15,MUTE,"m")
        p.txt(118,yy,s.capitalize(),16)
        l,h=a.median_enroute_error_m.iloc[:2]
        p.line([(270+l*9,yy),(270+h*9,yy)],WHITE,1.6)
        for v,c in [(l,ROSE),(h,CYAN)]:
            p.dot(270+v*9,yy,6,c,BG)
        p.txt(270+l*9+13,yy,f"{l:.1f}",15,ROSE,"m")
        p.txt(270+h*9-13,yy,f"{h:.1f}",15,CYAN,"m","rm")
        p.txt(926,yy,int(a.paired_median_better_than_plan_count.iloc[1]),17,WHITE,"m","mm")
    p.txt(270,415,"Median en-route error (m)    /    circle radius at left",15,MUTE)
    p.save("plan-replay")


def terrace():
    from scipy.interpolate import LinearNDInterpolator
    a=data("terrace-grid")
    b=a[a.snr>=3]
    p=Plate(474,"05   /   Terrace","A field survey on a seven-metre baseline","PPM-Lite    /    Measured")
    xx,yy=np.meshgrid(np.linspace(0,7,700),np.linspace(6,0,600))
    v=LinearNDInterpolator(b[["x_m","y_m"]],b.field_nT)(xx,yy)
    z=CM((v-38800)/3000,bytes=True)[:,:,:3].copy()
    z[~np.isfinite(v)] = (18,27,51)
    p.layer(z,77,123)
    for r in a.itertuples():
        x,y=77+r.x_m*50,423-r.y_m*50
        if r.snr>=3:
            p.dot(x,y,4,WHITE if r.ok else BG,WHITE,1.5)
        else:
            p.line([(x-3,y-3),(x+3,y+3)],MUTE,1.5)
            p.line([(x-3,y+3),(x+3,y-3)],MUTE,1.5)
    for n in range(8):
        p.txt(77+50*n,447,f"{n} m" if n==7 else n,14,MUTE,"m","mm")
    for n in range(7):
        p.txt(59,423-50*n,f"{n} m" if n==6 else n,14,MUTE,"m","rm")
    p.txt(504,129,"49 of 56 readings",22,WHITE,"b")
    p.txt(504,162,"met the original signal-to-noise cutoff.",17,MUTE)
    p.bar(505,195,407,"38,800 nT","41,800 nT")
    p.txt(504,274,"Firmware quality flag",17,WHITE,"b")
    p.dot(512,307,4,WHITE,WHITE)
    p.txt(533,307,"33 passed",16)
    p.dot(512,337,4,BG,WHITE,1.5)
    p.txt(533,337,"16 flagged, kept in the original grid",16)
    p.txt(512,369,"×",21,MUTE,"","mm")
    p.txt(533,369,"7 below cutoff, excluded",16)
    p.txt(504,423,"Colour between points is interpolated.",16,MUTE)
    p.save("terrace-grid")


def flight():
    d=data("flight-tl-traces")
    traces=[]
    for f, group in d.groupby("flight"):
        a=group.ellipsoid38
        b=group.residual_TL_static47
        traces.append((f,group.t-group.t.min(),a,b))
    frames=[]
    for step in range(76):
        p=Plate(438,"07   /   Tolles–Lawson","The same samples before and after correction","Recorded flights    /    Replay",1)
        p.key(42,123,"Static calibration",ROSE)
        p.key(270,123,"Static + Flight 47 correction",CYAN)
        for j,(f,t,a,b) in enumerate(traces):
            x0=94+j*486
            hi=20 if j==0 else 55
            ticks=[0,5,10,15,20] if j==0 else [0,15,30,45,55]
            x,y=p.axes((x0,196,360,158),(0,hi),(41890,42260),ticks,[41900,42000,42100,42200],"Seconds above 10 m",f"Flight {f}    /    field (nT)")
            n=max(2,round(len(a)*step/75))
            for val,c in [(a,ROSE),(b,CYAN)]:
                assert val.min()>41890 and val.max()<42260, (val.min(),val.max())
                p.line(list(zip(x(t[:n]),y(val[:n]))),c,1)
            p.txt(x0+360,171,f"{a.std()/b.std():.2f}× lower SD",15,WHITE,"b","rm")
        frames.append(p.im)
    gif(frames,"flight-transfer",100,2500)
    frames[-1].save(A/"flight-transfer.png")


def altitude():
    from pyproj import Transformer
    p=Plate(477,"08   /   Height and location","What the drone recorded","Flight 45    /    Four field sites")
    a=data("flight45-scalar-1s")
    for j,(field,limits,ticks,title,col) in enumerate([("mean_nt",(41930,42015),[41940,41970,42000],"Corrected field (nT)    /    1 s means",CYAN),("height_m",(0,18),[0,8,16],"Lidar clearance (m)",WHITE)]):
        x,y=p.axes((110,145+156*j,420,104),(30,125),limits,[30,60,90,120] if j else [],ticks,"Flight 45   /   time (s)" if j else "",title)
        for _,g in a.groupby((a.t.diff()>1.1).cumsum()):
            p.line(list(zip(x(g.t),y(g[field]))),col,2)
    p.line([(566,114),(566,419)],LINE)
    d=data("flight44-47-sites")
    e,n=Transformer.from_crs(4326,32643,always_xy=True).transform(d.longitude,d.latitude)
    p.txt(608,121,"Four sites    /    2 s means (nT)",16,WHITE,"b")
    for j in range(4):
        p.line([(609+110*j,149),(609+110*j,413)],LINE)
        p.line([(609,149+88*j),(939,149+88*j)],LINE)
    for k,r in enumerate(d.itertuples()):
        xx,yy=628+(e[k]-min(e))*.208,168+(max(n)-n[k])*.208
        co=CYAN if r.qualifies else GOLD
        p.dot(xx,yy,5,co,BG)
        p.txt(xx+12,yy,f"{r.flight}   {r.tl_mean_nt:,.0f}",15,co,"m")
    p.line([(622,386),(705,386)],WHITE,2)
    p.txt(620,365,"400 m",14,WHITE,"m")
    p.txt(939,435,"North up   /   46 was moving",14,MUTE,"m","rm")
    p.save("height-sites")


def precession():
    a=data("terrace-grid").iloc[0]
    f=a.freq_Hz
    frames=[]
    for i in range(85):
        p=Plate(408,"05b   /   Proton precession","How a frequency becomes a field reading","Model    /    Logged frequency",1)
        p.txt(36,127,"Net magnetisation",16,MUTE,"m")
        p.txt(372,127,"Illustrative coil voltage",16,MUTE,"m")
        p.txt(964,127,f"{f:,.2f} Hz",18,WHITE,"b","rm")
        phase=i/84*3*2*np.pi
        p.line([(164,317),(164,152)],MUTE,1.5)
        p.line([(159,163),(164,152),(169,163)],MUTE,1.5)
        p.txt(178,159,"B",16,MUTE,"b")
        t=np.linspace(0,2*np.pi,240)
        p.line(list(zip(164+98*np.cos(t),214+25*np.sin(t))),LINE,2)
        x,y=164+98*np.cos(phase),214+25*np.sin(phase)
        p.line([(164,301),(x,y)],CYAN,3)
        p.dot(x,y,5,CYAN)
        x0=372
        p.line([(x0,241),(955,241)],LINE)
        for k in range(4):
            xx=x0+192*k
            p.line([(xx,166),(xx,316)],LINE)
            p.txt(xx,337,f"{1000*k/f:.3f}",14,MUTE,"m","mm")
        u=np.linspace(0,phase,550)
        amp=np.cos(u)*np.exp(-u/(2*np.pi*f*a.t_decay_ms/1000))
        p.line(list(zip(x0+192*u/(2*np.pi),241-69*amp)),GOLD,2.3)
        p.dot(x0+192*phase/(2*np.pi),241-69*amp[-1],4,GOLD)
        p.txt(36,376,f"{f:,.2f} Hz   ÷   42.5764 Hz/µT   ≈   {a.field_nT/1000:.3f} µT",17,WHITE,"m")
        p.txt(964,376,"Time (ms)   /   slowed down",14,MUTE,"m","rm")
        frames.append(p.im)
    gif(frames,"proton-signal",80,1300)
    frames[-1].save(A/"proton-signal.png")


if __name__ == "__main__":
    drift()
    terrace()
    flight()
    altitude()
    precession()
