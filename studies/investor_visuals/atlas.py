from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import netCDF4
import rasterio
from pyproj import Transformer
from scipy.ndimage import map_coordinates
from plates import Plate, CM, BG, MUTE, WHITE, CYAN, GOLD, A, E, gif
import pandas as pd


def shores(path):
    with netCDF4.Dataset(path) as f:
        v = {k:np.array(x[:]) for k,x in f.variables.items()}
    dx = v["Relative_longitude_from_SW_corner_of_bin"].view("uint16") / 65535
    dy = v["Relative_latitude_from_SW_corner_of_bin"].view("uint16") / 65535
    size = int(v["Bin_size_in_minutes"][0])/60
    n = int(360/size)
    lines = []
    for i,(offset,count) in enumerate(zip(v["Id_of_first_segment_in_a_bin"],v["N_segments_in_a_bin"])):
        for j in range(offset,offset+count):
            poly = v["Id_of_GSHHS_ID"][j]
            code = v["Embedded_npts_levels_exit_entry_for_a_segment"][j]
            if v["The_km_squared_area_of_polygons"][poly]<1600 or (code>>6)&7 not in (1,5):continue
            start = v["Id_of_first_point_in_a_segment"][j]
            sl = slice(start,start+(code>>9))
            lines.append(np.deg2rad(np.array([(i%n+dx[sl])*size,90-(i//n+1-dy[sl])*size])))
    return lines


def world(field, coast):
    p=Plate(448,"01   /   Earth’s magnetic anomalies",None,"NOAA    /    EMAG2v3   ·   4 km")
    shores_ll=shores(coast)
    for cx,lon,lat in [(180,-86,14),(500,30,18),(820,139,5)]:
        lon0,lat0=np.radians([lon,lat])
        r=145
        yy,xx=np.mgrid[r*p.s:-r*p.s:-1,-r*p.s:r*p.s]/(p.s*r)
        rho=xx**2+yy**2
        zz=np.sqrt(np.clip(1-rho,0,1))
        la=np.arcsin(np.clip(zz*np.sin(lat0)+yy*np.cos(lat0),-1,1))
        lo=lon0+np.arctan2(xx,zz*np.cos(lat0)-yy*np.sin(lat0))
        grid=map_coordinates(field, [(90+np.degrees(la))*30-.5,(np.degrees(lo)%360)*30-.5],order=1,mode="nearest")
        colour=CM(.5+.5*np.arcsinh(grid/60)/np.arcsinh(350/60),bytes=True)[:,:,:3].copy()
        colour[~np.isfinite(grid)]=(58,68,90)
        colour[rho>1]=(11,16,36)
        p.layer(colour,cx-r,215-r)
        def line(lons,lats,c,w):
            u=np.cos(lats)*np.sin(lons-lon0)
            v=np.cos(lat0)*np.sin(lats)-np.sin(lat0)*np.cos(lats)*np.cos(lons-lon0)
            z=np.sin(lat0)*np.sin(lats)+np.cos(lat0)*np.cos(lats)*np.cos(lons-lon0)
            visible=np.where(z>0)[0]
            for part in np.split(visible,np.flatnonzero(np.diff(visible)!=1)+1):
                if len(part)>1:p.line(list(zip(cx+r*u[part],215-r*v[part])),c,w)
        for deg in range(0,360,30):
            line(np.full(181,np.radians(deg)),np.radians(np.arange(-90,91)),"#394361",.5)
        for deg in range(-60,61,30):
            line(np.radians(np.arange(361)),np.full(361,np.radians(deg)),"#394361",.5)
        for lons,lats in shores_ll: line(lons,lats,"#c5cfe3",.62)
        p.dot(cx,215,r,None,"#7083a6",.9)
    p.txt(36,401,"Field anomaly   /   nanotesla",16,WHITE,"b")
    p.bar(340,388,320,"−350"," +350")
    p.txt(500,410,"0",14,MUTE,"m","mm")
    p.txt(964,401,"2′ grid · gaps in grey",15,MUTE,"m","rm")
    p.save("earth-field")


def demo(emag,gsi):
    forward=Transformer.from_crs(4326,32643,always_xy=True)
    inverse=Transformer.from_crs(32643,4326,always_xy=True)
    cx,cy=forward.transform(76.770023,13.772638)
    cy += 12000
    with rasterio.open(gsi) as f:
        assert f.crs.to_epsg()==32643
        i,j=f.index(cx,cy)
        window=rasterio.windows.Window(j-520,i-520,1040,1040)
        raster=f.read(1,window=window,masked=True).filled(np.nan)
        tr=f.window_transform(window)
    def lookup(x,y,source):
        if source=="GSI":
            col,row=(~tr)*(cx+x,cy+y)
            return map_coordinates(raster,[row-.5,col-.5],order=1)
        lon,lat=inverse.transform(cx+x,cy+y)
        return map_coordinates(emag,[(lat+90)*30-.5,lon*30-.5],order=1)

    off=np.arange(-500,501,250)
    tile=np.array([(u,v) for i,v in enumerate(off[::-1]) for u in (off if i%2==0 else off[::-1])])
    centers=np.arange(-10000,10001,200)
    x,y=np.meshgrid(centers,centers[::-1])
    tx,ty=2600,-1800
    truth=lookup(tile[:,0]+tx,tile[:,1]+ty,"GSI")
    obs=truth+np.random.default_rng(20261221).normal(0,21,len(tile))
    result=[]
    frames=[]
    canvas=Plate(507,"02   /   One square kilometre","Which part of the map fits?","Bayesian match    /    Simulation",1)
    for idx,source in enumerate(["EMAG2","GSI"]):
        x0=36+320*idx
        size=290
        pg=np.linspace(-10100,10100,size)
        v=lookup(*np.meshgrid(pg,pg[::-1]),source)
        pred=np.array([lookup(x+u,y+w,source) for u,w in tile])
        assert np.isfinite(pred).all()
        grid=CM(.5+.43*np.clip((v-np.median(v))/(np.std(v)*2),-1,1),bytes=True)[:,:,:3]
        canvas.layer(grid,x0,153)
        canvas.txt(x0,128,source+("    /    4 km" if not idx else "    /    80 m AGL"),16,WHITE,"b")
        weights=[]
        for n in range(1,26):
            diff=obs[:n,None,None]-pred[:n]
            residual=np.square(diff-diff.mean(0)).sum(0)
            logw=-residual/(2*21**2)
            weight=np.exp(logw-logw.max())
            weight/=weight.sum()
            order=np.argsort(-weight.ravel())
            count=1+np.searchsorted(weight.ravel()[order].cumsum(),.95)
            mask=weight>=weight.ravel()[order[count-1]]
            result.append(dict(map=source,n=n,candidates=int(mask.sum()),true_center_in_set=bool(mask[(x==tx)&(y==ty)][0]),
                               best_rms_nT=np.sqrt(residual.min()/n),true_weight=weight[(x==tx)&(y==ty)][0]))
            weights.append((mask,weight))
        if idx==0:both=[weights]
        else:both.append(weights)
    pd.DataFrame(result).to_csv(E/"tile-search.csv",index=False,float_format="%.8g")
    canvas.txt(687,128,"Simulated survey",16,WHITE,"b")
    canvas.txt(687,353,"Gold marks the centres",16,MUTE)
    canvas.txt(687,376,"accounting for 95% of the",16,MUTE)
    canvas.txt(687,399,"weight, including ties.",16,MUTE)
    canvas.txt(687,429,"+   Actual centre",16,CYAN,"b")
    canvas.txt(963,85,"20 × 20 km search",16,MUTE,"m","rm")
    from copy import copy
    from PIL import ImageDraw
    for n in range(1,26):
        p=copy(canvas)
        p.im=canvas.im.copy()
        p.draw=ImageDraw.Draw(p.im)
        for idx,weights in enumerate(both):
            x0=36+320*idx
            mask,w=weights[n-1]
            X=lambda u:x0+size*(u+10100)/20200
            Y=lambda v:153+size*(10100-v)/20200
            if mask.sum()>350:
                yi,xi=np.mgrid[:size,:size]
                active=mask[(yi*101//size),(xi*101//size)]
                glow=np.asarray(p.im)[153:153+size,x0:x0+size].copy()
                glow[active]=glow[active]*.59+np.array([255,208,105])*.41
                glow[active & (((yi+xi)%8)==0)]=[255,220,145]
                p.layer(glow,x0,153)
            else:
                for u,v in zip(x[mask],y[mask]):
                    p.dot(X(u),Y(v),1.9,GOLD)
            px,py=X(tx),Y(ty)
            for c,l in [(BG,5),(CYAN,2)]:
                p.line([(px-7,py),(px+7,py)],c,l)
                p.line([(px,py-7),(px,py+7)],c,l)
            p.txt(x0,471,f"{mask.sum():,} centres",17,GOLD,"b")
        p.txt(962,128,f"{n:02} / 25",16,CYAN,"m","rm")
        loc=[(760+u*.136,240-w*.136) for u,w in tile]
        for u,v in loc:p.dot(u,v,3,"#354164")
        if n>1:p.line(loc[:n],CYAN,1.5)
        for u,v in loc[:n]:p.dot(u,v,3,CYAN)
        p.dot(*loc[n-1],5,WHITE)
        p.txt(855,236,"1 × 1 km",16,MUTE,"m")
        p.txt(687,471,"Same readings on both maps",16,WHITE,"b")
        frames.append(p.im)
    gif(frames,"tile-search",320,2700)
    frames[-1].save(A/"tile-search.png")


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("emag_npz",type=Path)
    parser.add_argument("gsi_tiff",type=Path)
    parser.add_argument("gshhs_low",type=Path)
    args=parser.parse_args()
    a=np.load(args.emag_npz)["data"].reshape(5400,10800,5)
    assert np.allclose(a[0,:2,0],[1/60,3/60]) and np.isclose(a[0,0,1],-90+1/60)
    z=a[:,:,3].copy()
    del a
    z[z >= 99990]=np.nan
    world(z,args.gshhs_low)
    demo(z,args.gsi_tiff)
