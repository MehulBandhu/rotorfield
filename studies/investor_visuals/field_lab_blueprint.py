"""Draft orthographic views from assembled STL components, with a proposed boom and coil.

Pass AIRFRAME_STL and TOROID_STL through the environment. Run at the repository
root with NumPy and Shapely 2.1+. Only the two transparent SVGs are written.
Contours use horizontal projections of upper surfaces. The propellers, hub
details, sensor mounting and partially drawn winding are schematic. The fine
station lines indicate the projected skin and do not depict internal ribs.
"""
from pathlib import Path
import numpy as np
from shapely import polygons, union_all,affinity,LineString
from math import cos,sin,pi
import os
cad=Path(os.environ.get('AIRFRAME_STL',Path.home()/'projects/testbed-wing/out/stl_aircraft'))
former=Path(os.environ.get('TOROID_STL',Path.home()/'Downloads/toroid_former_v7.stl'))
def triangles(p):
    return np.fromfile(p,offset=84,dtype=[('n','<f4',3),('v','<f4',(3,3)),('s','<u2')])['v'].astype(float)
def project(a):
    n=np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0])
    xy=a[n[:,2]>1e-7,:,:2]
    return union_all(polygons(xy),grid_size=.1).buffer(.22).buffer(-.22).simplify(.28)
def segs(sh):
    if sh.geom_type in ['LineString','LinearRing','Polygon']:return [sh]
    if hasattr(sh,'geoms'):return sum([segs(x) for x in sh.geoms],[])
    return []

dest=Path('docs/field-lab')
def fmt(x):return f'{x:.2f}'.rstrip("0").rstrip(".")
def xy(p):return " ".join(fmt(x) for x in p)
def outline(p,close=True):return 'M'+'L'.join(xy(x) for x in p)+('Z' if close else '')
def trace(geom,holes=True):
    lines=[]
    for sh in segs(geom):
        if sh.is_empty:continue
        if sh.geom_type=='Polygon':
            lines.append(outline(sh.exterior.coords[:-1]))
            if holes:
                for ring in sh.interiors:
                    if ring.length>8:lines.append(outline(ring.coords[:-1]))
        elif sh.length>1:lines.append(outline(sh.coords,False))
    return ''.join(lines)
def begin(width,height):
    global svg,add
    svg=[]
    add=svg.append
    add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" fill="none" stroke-linecap="round" stroke-linejoin="round" fill-rule="evenodd">')
def finish(file):
    add('</svg>')
    (dest/file).write_text('\n'.join(svg)+'\n')
def paint(color,w,op,fill):
    return f'stroke="{color}" stroke-width="{w}" opacity="{op}" fill="{fill}"'
def line(d,color='#d8d8d5',w=1.6,op=1,fill='none',extra=''):
    if d:add(f'<path d="{d}" {paint(color,w,op,fill)}{extra}/>')
def part(k,*args,**kwargs):
    line(trace(shapes[k]),*args,**kwargs)
def circ(x,y,r,c,w=1.5,op=1,f='none'):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" {paint(c,w,op,f)}/>')
def grad(name,stops,orientation='x'):
    t='linearGradient' if orientation in ['x','y'] else 'radialGradient'
    params={'x':'','y':' x1="0" x2="0" y1="0" y2="1"','r':''}[orientation]
    add(f'<{t} id="{name}"{params}>')
    for v,c,opacity in stops:add(f'<stop offset="{v}" stop-color="#{c}" stop-opacity="{opacity}"/>')
    add(f'</{t}>')
def rib_outline(geom,rows,frac,trans=False):
    pts=[]
    for y in rows:
        ln=LineString([(y,-800),(y,800)]) if trans else LineString([(-10,y),(1702,y)])
        q=geom.intersection(ln)
        if q.is_empty:continue
        x1,y1,x2,y2=q.bounds
        pts.append([x1+(x2-x1)*frac,y1+(y2-y1)*frac])
    return outline(LineString(pts).simplify(.35).coords,False)
def transverse(obj,rows,trans=False):
    lines=[]
    for y in rows:
        ln=LineString([(y,-800),(y,800)]) if trans else LineString([(-10,y),(1702,y)])
        lines.append(trace(obj.intersection(ln)))
    return ''.join(lines)
def wing(side):
    add(f'<g transform="scale(1 {side})">')
    # Use the actual assembly on each side, including its asymmetric joiners.
    tag='L' if side<0 else 'R'
    def profile(k):
        return affinity.scale(shapes[k.replace('_R','_'+tag)],1,side,origin=(0,0))
    def layer(k,*style):
        line(trace(profile(k)),*style)
    plan=union_all([profile('wing_R'+str(i)) for i in range(1,5)]+[profile('aileron_R3')]).buffer(1.7).buffer(-1.7).simplify(.45)
    line(trace(plan,False),'#cbcbc8',3,.95,'url(#aero)')
    for i in range(1,5):
        layer('wing_R'+str(i),'#c8c8c5',1.55,.75)
    line(transverse(plan,np.arange(85,735,29.5)),'#b6b6b3',1.05,.38)
    line(transverse(plan,np.arange(86.7,735,59)),'#aaaaa7',1,.22)
    for f in [.042,.098,.18,.61,.77,.922]:
        line(rib_outline(plan,np.arange(58,750,2),f),'#cbcbc8',1.12,.42)
    line(rib_outline(plan,np.arange(58,750,2),.27),'#d9d9d6',1.6,.69)
    line(rib_outline(plan,np.arange(58,750,2),.314),'#cdcdca',1.2,.65)
    layer('aileron_R3','#e4e4e1',2,.95,'url(#hatched)')
    line('M441.5 474L422 717','#e8e8e5',1.5,.8)
    line('M292 637L478 637 M292 646L477 646','#c6c6c3',1.1,.8)
    line('M298 717L467 717 M300 722L466 722','#cfcfcc',1.4,.7)
    line('M290 617L479 617 M291 622L479 622','#e5e5e2',1,.4)
    layer('joiner_R','#d4d4d1',1.1,.55,'#333330')
    layer('wing_servo_frame_R','#cacac7',1.4,.65,'#2e2e2b')
    layer('wing_servo_cover_R','#dbdbd8',1.5,.65)
    line('M402 507L445 514 M402 510L445 517','#d4d4d1',1,.76)
    layer('wing_root_plate_R','#e7e7e4',2,.91)
    for y in [122,196,361,418,615,671]:
        circ(353,y,2.4,'#dfdfdc',1,.8)
    # Invisible mechanisms are ghosted through the upper skin.
    layer('nacelle_fairing_lower_R','#afafac',1.5,.7)
    layer('nacelle_fairing_upper_R','#ebebe8',2.4,.95,'url(#pod)')
    layer('cartridge_R','#bdbdba',1.3,.65)
    line('M223 215H270 M223 255H270 M234 214V256 M275 214V256 M290 214V256 M367 214V256 M396 214V256','#d1d1ce',1.5,.65)
    line('M226 235H404','#c4c4c1',1,.66,extra=' stroke-dasharray="9 6"')
    for x in [221,282,392]:
        for y in [219,251]:circ(x,y,2,'#ebebe8',1.2,.9)
    # The schematic 258 mm propellers share the hub radius and location of the airframe film.
    add('<g transform="translate(184 235)">')
    for flip in [1,-1]:
        add(f'<g transform="scale({flip} {flip})">')
        line('M-5 8 Q-11 32 -9 65 Q-9 94 -3 126 C-1 131 2 130 4 125 C8 88 9 49 5 8Z','#c7c7c4',1.85,.91,'#3d3d3a')
        line('M-4 27 Q-5 94 0 125 M-4 103H6 M-3 108H6','#d5d5d2',1,.69)
        add('</g>')
    line('M-18 0 Q-16-13 1-14.8L31-15V15L1 14.8Q-16 13-18 0Z','#e6e6e3',2,.98,'url(#pod)')
    line('M8-15V15 M13-15V15 M22-15V15 M-5 0H32','#dbdbd8',1.5,.95)
    add('</g></g>')
def tail(side):
    add(f'<g transform="scale(1 {side})">')
    tag='L' if side<0 else 'R'
    mir=lambda g:affinity.scale(g,1,side,origin=(0,0))
    side1=mir(shapes['vtail_'+tag])
    side2=mir(shapes['ruddervator_'+tag])
    plan=side1.union(side2).buffer(2).buffer(-2).simplify(.32)
    line(trace(plan,False),'#e3e3e0',2.4,.95,'url(#aero)')
    line(transverse(plan,np.arange(24,194,22)),'#c0c0bd',1,.55)
    for f in [.055,.18,.29,.52,.91]:
        line(rib_outline(plan,np.arange(10,205,2),f),'#c1c1be',1.16,.48)
    line(trace(side1),'#bebebb',1.8,.9)
    line(trace(side2),'#dfdfdc',2,.96,'url(#hatched)')
    line(trace(mir(shapes['vtail_root_plate_'+tag])),'#bcbcb9',1.25,.6)
    add('</g>')
def aircraft():
    begin(1760,1600)
    add('<defs>')
    grad('aero',[(0,'518eb2',.58),(.05,'28628f',.64),(.29,'17456a',.67),(.65,'153756',.69),(1,'1a4f75',.62)])
    grad('pod',[(0,'143c60',1),(.15,'4f8db7',.87),(.46,'1f4d72',.85),(.84,'123653',.9),(1,'39739d',1)],'y')
    grad('body',[(0,'4483a8',.63),(.12,'1b4e72',.67),(.46,'10314b',.71),(.86,'123451',.78),(1,'5893be',.51)],'y')
    grad('cyan',[(0,'85faf4',.15),(.79,'64f1e5',.18),(1,'70fbeb',.04)],'r')
    add('<pattern id="hatched" width="8" height="8" patternUnits="userSpaceOnUse"><path d="M0 8L8 0 M-4 4L4 -4 M4 12L12 4" stroke="#bdbdba" stroke-width="1.5" opacity=".55"/></pattern>')
    add('</defs>')
    add('<g transform="translate(1700 800) scale(-1 1)">')
    for side in [1,-1]:wing(side)
    for side in [1,-1]:tail(side)
    # Contours of the main body, with segmented battery, hatch and tray outlines.
    bnames=['nose_bumper','fus_nose','nose_ring','fus_main','fus_cone1','fus_cone2','fus_cone3']
    body=union_all([shapes[k] for k in bnames]).buffer(1.6).buffer(-1.6).simplify(.25)
    line(trace(body),'#f3f3f0',2.9,.96,'url(#body)')
    for k in bnames:part(k,'#cfcfcc',1.55,.82)
    for frac in [.055,.123,.23,.769,.877,.945]:
        line(rib_outline(body,np.arange(1,1120,3),frac,True),'#bdbdba',1.1,.59)
    line(transverse(body,np.arange(32,1115,34),True),'#b2b2af',1.2,.37)
    line('M0 0H1235','#e0e0dd',1.3,.75,extra=' stroke-dasharray="26 7 4 7"')
    for k in ['payload_tray','battery_pad','battery_stop','spine_bulkhead','tail_servo_tray','tail_bulkhead','keel_strip_main','keel_strip_tail','fc_plate','root_block']:
        part(k,'#aeaeab',1.2,.63)
    for k in ['nose_ring','nose_bumper','hatch_top','tail_hatch']:
        part(k,'#e4e4e1',1.9,.92,'url(#pod)')
    for k in ['hatch_latch','hatch_catch','hatch_tongues','tail_hatch_latch','tail_hatch_catch','xt60_frame']:
        part(k,'#dfdfdc',1.5,.83)
    for a in [306,384]:
        for b in [-18,18]:circ(a,b,2.7,'#d5d5d2',1.4,.72)
    for a in [478,645,662,866,883]:
        arr=LineString([(a,-80),(a,80)]).intersection(body)
        line(trace(arr),'#e2e2df',1,.78)
    line('M1091-8H1167L1179-5H1597V5H1179L1167 8H1091Z','#d1d1ce',2,.98,'#353532')
    line('M1101 0H1598','#b9b9b6',1.2,.86)
    for x in [1100,1112,1124,1160,1176,1202,1222,1552,1563,1574]:
        w=10 if x<=1160 else 7
        line(f'M{x} {-w}h6v{2*w}h-6Z','#e8e8e5',1.4,.92,'#575754')
    line('M1576 -6 L1599 -16 M1576 6 L1599 16','#e2e2df',2,.96)
    # Proposed sensor, centred 500.2 mm aft of the end of the fuselage.
    add('<g transform="translate(1620 0)">')
    circ(0,0,25.6,'#e4e4e1',2.9,1,'url(#cyan)')
    circ(0,0,21,'#d3d3d0',1,.86)
    circ(0,0,11.2,'#eaeae7',2,.95,'#232320')
    for a in np.arange(0,2*pi,pi/14):
        line('M'+xy((12*cos(a),12*sin(a)))+'L'+xy((24*cos(a),24*sin(a))),'#dbdbd8',1.25,.9)
    add('</g></g>')
    finish('aircraft.svg')


def toroid():
    v=triangles(former).reshape(-1,3)
    np.testing.assert_allclose(np.ptp(v,axis=0),[51.2,51.2,24.4],atol=.01)
    rad=np.linalg.norm(v[:,:2],axis=1)
    rmin,rmax=rad.min(),rad.max()
    scale=460/rmax
    # The front groove straddles the mean radius of the V7 former.
    mid=(rmin+rmax)/2
    np.testing.assert_allclose([rmin,mid],[11.2,18.4],atol=.001)
    begin(1000,1000)
    add('<defs>')
    grad('shell',[(0,'061c2f',.91),(.435,'0b1930',.96),(.46,'1f4360',.91),(.64,'38698b',.91),(.68,'79acca',.91),(.702,'496f91',.94),(.726,'3b5b78',.96),(.75,'81afca',.9),(.773,'4680a0',.95),(.863,'254968',.94),(.98,'133451',.94),(1,'29537a',.94)],'r')
    grad('coil',[(0,'5d8392',1),(.05,'6aa8b7',1),(.31,'98e7ef',1),(.42,'b0f2f0',1),(.51,'6dafbb',1),(.61,'8ed4dd',1),(.8,'639cba',1),(.94,'5983a2',1),(1,'6799b8',1)])
    grad('wire',[(0,'9bdfeb',.85),(.16,'d9f6ff',1),(.4,'efffff',1),(.7,'7fccec',1),(.94,'7ebece',.9),(1,'89ebef',1)])
    grad('fluid',[(0,'3ddacc',.38),(.45,'429acf',.34),(.56,'226087',.94),(.71,'16506c',.95),(.88,'0b3656',.94),(.98,'39b9ca',.94),(1,'296886',.8)],'r')
    add('</defs>')
    add('<g transform="translate(500 500)">')
    def pt(r,a):return xy((r*cos(a*pi/180),r*sin(a*pi/180)))
    def arc(r,a,b):
        return 'M'+pt(r,a)+f'A{fmt(r)} {fmt(r)} 0 {1 if abs(b-a)>180 else 0} {int(b>a)} '+pt(r,b)
    def sector(ri,ro,a,b):
        return arc(ri,a,b)+'L'+arc(ro,b,a)[1:]+'Z'
    def ring(r):return arc(r,0,180)+arc(r,180,360)[arc(r,180,360).index('A'):]+'Z'
    ri=rmin*scale
    line(ring(460)+ring(ri),'#eaeae7',3,.98,'url(#shell)')
    for r in [11.35,11.54,16.98,17.22,18.03,18.775,19.57,19.82,25.22,25.48]:
        circ(0,0,fmt(r*scale),'#e0e0dd',1.9,.68)
    circ(0,0,fmt(mid*scale),'#20201d',10,.95)
    circ(0,0,fmt(mid*scale),'#6d6d6a',3,.95)
    # Open quadrant depicting the proposed liquid sample and the wall in section.
    line(sector(ri+2,458,-42,42),'#cfcfcc',2.1,1,'#3c3c39')
    line(sector(12.4*scale,24.4*scale,-42,42),'#c7c7c4',2.4,.86,'url(#fluid)')
    for r in [211,448]:
        for a in np.arange(-41,41,2.7 if r<250 else 1.5):
            line('M'+pt(r-8,a)+'L'+pt(r+8,a+1.2),'#d8d8d5',1,.64)
    for a in [-42,42]:
        line('M'+pt(ri,a)+'L'+pt(460,a),'#f3f3f0',2.8,.99)
    for r in [258,284,310,336,362,388,414]:
        line(arc(r,-42,42),'#bcbcb9',1,.28)
    for a in range(-36,40,6):
        line('M'+pt(224,a)+'L'+pt(436,a),'#ccccc9',1,.27)
    # Winding count is illustrative. One side remains open to show the shell.
    for i in range(79):
        a=80+2.58*i
        add(f'<g transform="rotate({fmt(a)})">')
        line('M201 0Q207 -3 235 -4L438-8Q461-8 460-7L460 7Q449 9 437 8L235 4Q207 3 201 0Z','#2c2c29',1.45,.98,'url(#coil)')
        line('M202 0 Q207 -1.6 231 -2.2L436 -4 Q456 -4.4 459 -2.5','url(#wire)',1.9,.96)
        line('M211 2.3 L434 5.3 Q458 5.9 459 4','#3b3b38',2.2,.69)
        line('M317 -4 L318 4 M353 -6 L354 6','#f6f6f3',1.1,.84)
        add('</g>')
    for angle in [46,50,54,58,62,66,70,74,78]:
        for sign in [-1,1]:
            a=angle*sign
            line('M'+pt(ri,a)+'L'+pt(310,a)+' M'+pt(355,a)+'L'+pt(460,a),'#e4e4e1',1.18,.42)
    for a in [65,69]:
        line('M'+pt(328,a)+'L'+pt(459,a),'#181815',9,.98)
        line('M'+pt(328,a+.8)+'L'+pt(459,a+.64),'#e2e2df',1.6,.85)
    circ(0,0,460,'#d9d9d6',2,.93)
    circ(0,0,fmt(ri),'#efefec',2.5,.93)
    add('</g>')
    finish('toroid.svg')


if __name__ == "__main__":
    if not (cad.is_dir() and former.is_file()):
        raise SystemExit("Set AIRFRAME_STL to the assembled parts folder and TOROID_STL to the V7 file.")
    shapes={f.stem:project(triangles(f)) for f in sorted(cad.glob("*.stl"))}
    dest.mkdir(exist_ok=True,parents=True)
    aircraft()
    toroid()
