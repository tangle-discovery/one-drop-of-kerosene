#!/usr/bin/env python
"""Parametric teaching model of the F-1 engine (outside form and arrangement; not manufacturing data).

Units mm. z=0 at the throat plane, +z forward to the gimbal. Turbopump on +X, axis parallel to z.
No. 1 side (gas generator) is -Y, No. 2 side (engine control valve) is +Y, as in R-3896-1 para 1-6.

  python f1.py            build everything -> out/f1_core.glb, out/f1_rest.glb, out/f1_web.glb, out/f1.glb, out/f1.step, out/parts.json
  python f1.py --web      only the page model
  python f1.py --only lox-volute,shaft      rebuild a few parts, reuse the rest

The CAD file: `gunzip -k cad/out/f1.step.gz`, then open f1.step in any CAD program that reads STEP (47 named parts, mm). To rebuild it, run
`python cad/f1.py`, which rewrites out/f1.step and the fine out/f1.glb (neither is in the repository), then `gzip -9n -k cad/out/f1.step`.
"""
import sys, os, math, json, struct, time, argparse
from dataclasses import dataclass
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(HERE))
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.interpolate import PchipInterpolator
import spec
from build123d import *
I=25.4; PI=math.pi; S=spec.v

@dataclass
class P:
    """Every main dimension, mm. Comment = p published, m measured off a picture (sources/geometry.csv), a assumed."""
    # --- thrust chamber
    area_throat: float = S('area_throat')*I*I   # p
    eps_exit: float = S('eps_exit')             # p
    eps_tubes: float = S('eps_tubes')           # p
    z_gimbal: float = 58.0*I        # m  +/-3 in from photographs; 57.90 printed on the general configuration drawing
    z_exit: float = S('z_exit')*I   # p  215.50 in below the gimbal centre (MAN fig 2-22)
    z_joint: float = -92.0*I        # p  150.00 in below the gimbal centre (MAN fig 2-22)
    z_tubes_end: float = S('z_exit_tubes')*I    # m  +/-3 in
    z_bif: float = S('z_bifurcation')*I   # m  3:1 plane on the NASA 1993 wall, +/-1 in ("approximately 30 in" in MAN p34)
    z_inj: float = S('z_injector')*I  # m  injector face +/-3 in
    z_flange: float = 40.5*I        # m  top of the chamber body +/-1 in
    t_inj_fl: float = 1.0*I         # m
    r_inj: float = S('d_injector_face')/2*I  # p
    r_fl: float = 22.0*I            # p  injector 44 in across
    n_tubes: int = int(S('n_primary'))  # p
    d_prim: float = S('d_primary')*I    # p
    d_sec: float = S('d_secondary')*I   # p
    t_tube: float = S('t_tube')*I       # p
    tube_deep: float = 0.0          # a  0 = round, as wide as the pitch (same as analysis/thermal); 1 = stock perimeter kept, so deep and narrow at the throat
    n_shingle: int = 23             # p
    r_jacket: float = 20.75*I       # m  measured 20.6 +/-0.35; round tubes reach 20.2
    r_fman: float = 24.6*I          # m  fuel manifold ring centreline
    a_fman: float = 2.95*I          # m
    # --- turbopump
    tp_x: float = 50.0*I            # p  MAN fig 2-21
    z_lox_face: float = 58.81*I     # p
    z_fuel_face: float = 52.84*I    # p
    y_fuel_in: float = 25.86*I      # p
    d_lox_in: float = 16.12*I       # p
    d_fuel_in: float = 11.76*I      # p
    d_fuel_fl: float = 14.75*I      # p
    d_imp_lox: float = 19.5*I       # p
    d_imp_fuel: float = 22.85*I     # p
    d_ind_lox: float = 15.3*I       # m
    d_ind_fuel: float = 15.4*I      # m  MAN fig 1-19, scale from the wheel tip
    z_lox_out: float = 49.8*I       # m  +/-1 in
    z_fuel_out: float = 36.3*I      # m  +/-1 in
    off_lox: float = 13.1*I         # m
    off_fuel: float = 14.5*I        # m
    y_outlet: float = 18.5*I        # m  outlet flange face
    d_tpitch: float = S('d_turb_pitch')*I   # p  SP-8110
    h_b1: float = S('h_blade_1')*I          # p
    h_b2: float = S('h_blade_2')*I          # p
    h_st: float = S('h_stator')*I           # p
    w_blade: float = S('w_blade')*I         # p
    tip: float = S('turb_tip_clearance')*I  # p
    n_b1: int = int(S('n_blades_1'))        # p
    n_b2: int = int(S('n_blades_2'))        # p
    n_nv: int = int(S('n_nozzle_vanes'))    # p
    n_sv: int = int(S('n_stator_vanes'))    # p
    z_turb_out: float = -2.7*I      # m
    z_torus: float = 13.7*I         # m
    r_torus: float = 16.2*I         # m  MAN fig 1-19, scale from the second wheel tip (39.1 in)
    a_torus: float = 3.0*I          # m
    d_shaft: float = 3.2*I          # m  pump end; 4.4 in at the turbine; 5.0 over the sleeves
    t_disc1: float = 1.25*I         # m  MAN fig 1-19 +/-0.25 in: near-flat plates bolted below the shaft end
    t_disc2: float = 1.15*I         # m
    # --- valves and ducts
    y_valve: float = 41.5*I         # m
    r_lox_duct: float = 3.35*I      # m  (bore, from 7.5 in outside and the published line weight) valve bore 8 in published
    r_fuel_duct: float = 2.5*I      # m  (bore, same way) valve bore 6 in published
    z_fuel_run: float = 13.2*I      # m  lowest reach of the fuel duct
    # --- hot side
    hx_x2: float = 60.0*I           # m
    hx_z2: float = -56.5*I          # m
    man_a0: float = 10.75*I         # m  section half height, inlet side
    man_a1: float = 4.85*I          # m  far side
    man_r0: float = 72.3*I          # m  outer reach, inlet side
    man_r1: float = 61.4*I          # m
    # --- mounts
    r_act: float = 50.0*I           # p
    z_act: float = 9.1*I            # p
    z_pin: float = 18.8*I           # m
    @property
    def rt(s): return math.sqrt(s.area_throat/PI)
    def r_eps(s,e): return s.rt*math.sqrt(e)
    @property
    def dx(s): return s.tp_x-50*I
    def wall(s):
        """inner wall r(z), mm: spec.contour() (digitised NASA 1993 wall), radii scaled with the throat, extension stretched with its length"""
        if '_w' not in s.__dict__:
            z,r=spec.contour(480); z=z*1000; r=r*1000*s.rt/(spec.r_eps(1)*1000); zj=s.z_joint
            r=np.where(z>16*I,np.minimum(r,s.r_inj),r); z=np.where(z<zj,zj+(z-zj)*(s.z_exit-zj)/(S('z_exit')*I-zj),z)
            z=np.concatenate([[s.z_flange+20*I],z]); r=np.concatenate([[r[0]],r]); o=np.argsort(z); z,r=z[o],r[o]; k=np.concatenate([[True],np.diff(z)>1e-6])
            s._w=PchipInterpolator(z[k],r[k])
        return s._w
    def tube_wh(s,z,sec=None):
        """outside width and depth of a tube: width is the pitch; round unless tube_deep asks for a share of the stock perimeter"""
        w=float(s.wall()(z)); n,d=(2*s.n_tubes,s.d_sec) if (z<=s.z_bif if sec is None else sec) else (s.n_tubes,s.d_prim)
        k=2*math.tan(PI/n); h=d
        for _ in range(40): b=(w+h/2)*k; h=b+max(0,PI*(d-b)/2)*s.tube_deep
        return b,h
    def r_out(s,z): return float(s.wall()(z))+s.tube_wh(z)[1]
    def fi(s): return 17.2*I,26.2*I          # fuel inlet flange (y,z) on the pump
    def gg(s):
        x,y=s.tp_x-26*I,-25.4*I; L=math.hypot(s.tp_x-x,y); return x,y,((s.tp_x-x)/L,-y/L)
    def man(s,th):
        """exhaust manifold section at angle th from the pump side: half height, zc, rc"""
        f=((1+math.cos(th))/2)**.8; a=s.man_a1+(s.man_a0-s.man_a1)*f
        d=s.r_out(s.z_tubes_end)-56.35*I
        return a,s.z_joint+.25*I+a,s.man_r1+(s.man_r0-s.man_r1)*f-a+d
    def hx(s):
        z0,z1=s.z_turb_out,s.hx_z2; L=z0-z1; X=s.tp_x; x2=s.hx_x2+s.dx; D=x2-X
        return [(z0,X,19.9*I),(z0-.14*L,X,20.6*I),(z0-.40*L,X+.14*D,20.6*I),(z0-.58*L,X+.48*D,15.9*I),(z0-.70*L,X+.73*D,13.1*I),(z0-.90*L,X+.97*D,12.7*I),(z1,x2,12.2*I)]
    def zt(s): z=s.z_torus; return z-6.4*I,z-8.3*I,z-10.2*I   # wheel 1, stator, wheel 2 centre planes

# ---------------------------------------------------------------- helpers
C3=(Align.CENTER,Align.CENTER,Align.MIN)
def rev(pts,x=0,y=0):
    q=[]
    for a,b in pts:
        if not q or math.hypot(a-q[-1][0],b-q[-1][1])>1e-6: q.append((float(a),float(b)))
    return Pos(x,y,0)*revolve(make_face(Plane.XZ*Polyline(*q,close=True)),Axis.Z)
def ring(ro,ri,z0,z1,x=0,y=0):
    s=Pos(x,y,z0)*Cylinder(ro,z1-z0,align=C3)
    return s-Pos(x,y,z0-1)*Cylinder(ri,z1-z0+2,align=C3) if ri>0 else s
def tor(R,a,z,x=0,y=0): return Pos(x,y,z)*Torus(R,a)
V=lambda *p: Vector(*p)
def frame(p,d):
    d=V(*d).normalized(); ref=V(0,0,1) if abs(d.Z)<.9 else V(1,0,0)
    return Plane(origin=V(*p),x_dir=ref.cross(d),z_dir=d)
def rod(p,q,r,r2=None):
    p,q=V(*p),V(*q); L=(q-p).length; pl=frame(tuple(p),tuple(q-p))
    return pl*(Cylinder(r,L,align=C3) if r2 is None else Cone(r,r2,L,align=C3))
def path(pts,rad):
    pts=[V(*p) for p in pts]; rad=rad if isinstance(rad,(list,tuple)) else [rad]*(len(pts)-2)
    E=[]; cur=pts[0]
    for i in range(1,len(pts)-1):
        a=(pts[i-1]-pts[i]).normalized(); b=(pts[i+1]-pts[i]).normalized()
        ang=PI-math.acos(max(-1,min(1,a.dot(b)))); r=rad[i-1]
        if ang<1e-3: continue
        lim=.49*min((pts[i-1]-pts[i]).length*(2 if i==1 else 1),(pts[i+1]-pts[i]).length*(2 if i==len(pts)-2 else 1))
        r=min(r,lim/math.tan(ang/2)); t=r*math.tan(ang/2); s=pts[i]+a*t; e=pts[i]+b*t
        m=pts[i]+(a+b).normalized()*(r/math.cos(ang/2)-r)
        if (s-cur).length>1e-3: E.append(Line(cur,s))
        E.append(ThreePointArc(s,m,e)); cur=e
    if (pts[-1]-cur).length>1e-3: E.append(Line(cur,pts[-1]))
    return Wire(E)
def solid(pts,rad,r):
    w=path(pts,rad); return sweep(Plane(origin=w@0,z_dir=w%0)*Circle(r),path=w)
def pipe(pts,rad,ro,ri): return solid(pts,rad,ro)-solid(pts,rad,ri)
def flange(p,d,ro,ri,t,n=0,rb=None,db=12):
    """disc starting at p, growing along d, with n bolt heads on its far face"""
    pl=frame(p,d); s=pl*(Cylinder(ro,t,align=C3)-Pos(0,0,-1)*Cylinder(ri,t+2,align=C3))
    if not n: return [s]
    b=extrude(RegularPolygon(db*.9,6),db*.8)
    return [s]+[pl*Pos(rb*math.cos(k*2*PI/n),rb*math.sin(k*2*PI/n),t)*b for k in range(n)]
def solids(o):
    if o is None: return []
    if isinstance(o,(list,tuple)): return [s for x in o for s in solids(x)]
    return list(o.solids())
def fuse(L):
    q=L[0]
    for k in L[1:]: q=q+k
    return q
class Inst:
    """a shared shape repeated at Locations, plus an optional one-off base"""
    def __init__(s,shape,locs,base=None): s.shape,s.locs,s.base=shape,locs,base

# ---------------------------------------------------------------- thrust chamber
def z_pad(p): return p.z_flange+p.t_inj_fl+6.3*I
def gimbal(p):
    z=p.z_gimbal; zt=z_pad(p); o=[]
    o.append(rev([(0,zt),(8.4*I,zt),(8.4*I,zt+1.3*I),(5.2*I,zt+2.2*I),(4.4*I,z-3.4*I),(3.9*I,z-1.6*I),(0,z-1.6*I)]))
    o.append(Pos(0,0,z)*Sphere(3.0*I)-ring(5*I,0,z+1.2*I,z+5*I)-ring(5*I,0,z-6*I,z-1.6*I))
    for s in (1,-1):
        o.append(Rot(0,0,45)*Pos(s*4.7*I,0,z-2.4*I)*Box(1.6*I,3.2*I,5.0*I)); o.append(Rot(0,0,135)*Pos(s*4.7*I,0,z-1.0*I)*Box(1.6*I,3.2*I,4.4*I))
    top=ring(7.0*I,2.0*I,z+1.2*I,z+2.6*I)-[Rot(0,0,k*45+22.5)*Pos(5.8*I,0,z+2*I)*Cylinder(.5*I,4*I) for k in range(8)]
    o.append(top)
    for a in (0,90,180,270): o.append(Rot(0,0,a+45)*Pos(5.2*I,0,z+2.95*I)*Box(2.6*I,1.7*I,.7*I))
    hb=extrude(RegularPolygon(.62*I,6),.7*I); o+=[Pos(7.3*I*math.cos(a),7.3*I*math.sin(a),zt+1.3*I)*hb for a in [(k+.5)*PI/4 for k in range(8)]]
    return o
def lox_dome(p):
    """after the Rocketdyne cross-section: a thick web over the injector plenum, a ring channel fed by the two inlets, slanted holes between.
    Known fault: the kernel flags one face of the ring channel as invalid once the slanted holes cut it; volume and export are unaffected"""
    zj=p.z_flange+p.t_inj_fl; z1=z_pad(p); R=p.r_fl; Rc,ac=14.1*I,2.6*I; zc=zj+4.75*I
    b=rev([(0,zj),(R,zj),(R,zj+1.0*I),(20.3*I,zj+1.0*I),(17.2*I,zj+2.7*I),(Rc+ac*.7,zc),(Rc,zc),(Rc-1.2*I,z1),(0,z1)])+tor(Rc,ac+.45*I,zc)
    a=np.linspace(0,1,9); under=[(.7*I+(17.6-.7)*I*f,zj+(3.0*I*math.sin(PI*min(f/.94,1)**.85))) for f in a]
    b=b-rev([(.7*I,zj-1)]+under[1:-1]+[(17.6*I,zj+.01),(17.6*I,zj-1)])
    zv=p.z_lox_out; yf=30.6*I; out,ins=[],[]; pl=lambda s,y,z:Plane(origin=(0,s*y,z),x_dir=(1,0,0),z_dir=(0,s,0))
    Q=[(13.2*I,zc+.2*I,8.6*I,3.0*I),(17.2*I,zc+.9*I,7.6*I,3.6*I),(22.5*I,zv-.8*I,5.6*I,4.5*I),(27*I,zv,4.7*I,4.6*I),(yf,zv,4.7*I,4.69*I)]
    for s in (1,-1):
        out.append(loft([pl(s,y,z)*Ellipse(rx,rz) for y,z,rx,rz in Q])); ins.append(loft([pl(s,y,z)*Ellipse(rx-.55*I,rz-.55*I) for y,z,rx,rz in Q])+rod((0,s*(yf-1),zv),(0,s*(yf+9),zv),4.1*I))
    b=fuse([b]+out)-ring(50*I,0,zj-10*I,zj)-ring(10.7*I,0,z1,z1+20*I)-tor(Rc,ac,zc)
    for q in ins: b=b-q
    n=28; b=b-[Rot(0,0,360/n*(k+.5))*rod((Rc-.3*I+.0*I,0,zc-1.2*I),(10.6*I if k%2 else 13.6*I,0,zj+1.2*I),.85*I) for k in range(n)]
    o=[b]
    for s in (1,-1): o+=flange((0,s*yf,zv),(0,-s,0),6.6*I,4.72*I,1.0*I,20,5.85*I,14)
    hb=extrude(RegularPolygon(.5*I,6),.6*I)
    o+=[Pos(21.2*I*math.cos(a),21.2*I*math.sin(a),zj+1.02*I)*hb for a in [k*2*PI/64 for k in range(64)]]
    o+=[Pos(9.7*I*math.cos(a),9.7*I*math.sin(a),z1)*hb for a in [(k+.5)*2*PI/16 for k in range(16)]]
    return o
# injector face, centre outward: (radius in, propellant, orifices, orifice diameter in). Published pattern drawing (heroicrelics.org
# f-1-injector-orifices.jpg, after the JANNAF review of F-1 combustion instability); ring diameters read off the scan, +/-0.06 in
RINGS=[(.957,'f',18,.199),(1.558,'o',18,.242),(2.123,'f',18,.281),(2.623,'o',18,.209),
 (3.86,'o',24,.209),(4.40,'f',40,.281),(4.93,'o',48,.242),(5.49,'f',48,.281),(6.05,'o',64,.242),(6.61,'f',64,.281),(7.17,'o',72,.242),(7.73,'f',72,.281),(8.29,'o',88,.242),(8.85,'f',88,.281),(9.42,'o',72,.209),
 (11.72,'o',80,.209),(12.21,'f',112,.281),(12.77,'o',128,.242),(13.33,'f',128,.281),(13.89,'o',144,.242),(14.45,'f',144,.281),(15.01,'o',144,.242),(15.51,'f',144,.281),(16.07,'o',160,.242),(16.63,'f',160,.281),(17.19,'o',176,.242),(17.75,'f',176,.281),(18.31,'o',192,.209),(18.87,'f',192,.228)]
BAF=(3.24*I,10.57*I); RD=.54*I      # circular baffle radii; radial pitch of the rings
# section drawing f-1-injector-cut-away.jpg (scaled from its 19.5 in radius) and MAN: 32 radial fuel passages, stepped
Z_FEED=1.95*I; N_FEED=32; T_RING=.31*I; Z_GRV=.87*I      # height of the passages, copper ring thickness, top of the ring grooves, above the face
FEED=((19.6,14.3,.73,1),(14.31,7.5,.50,1),(7.51,4.2,.37,2),(4.21,.9,.37,4))     # from, to, bore radius (in), every n-th passage goes this far (last two: assumed)
def n_feed(q): return N_FEED//next(e for a,b,r,e in FEED if q>=b*I or b<1)
def feed_r(q): return next(r for a,b,r,e in FEED if q>=b*I or b<1)*I
def injector(p,plain=False):
    """dished steel plate. LOX comes down between the 32 radial fuel passages (drawn as slots, really rows of drilled holes).
    One eighth is cut and repeated: eight touching sectors stand for the one forging; plain = outside form and passage mouths only, for the web model"""
    zf=p.z_flange; zi=p.z_inj; zt=zf+p.t_inj_fl; Ri=p.r_inj-1; zd=min(max(zi+3.0*I,zt-.3*I),zi+3.8*I); zm=zi+Z_FEED; d=RD; g=zi+T_RING+.02*I; zg=zi+Z_GRV
    top=[(Ri,g),(Ri,zf+.01),(p.r_fl,zf+.01),(p.r_fl,zt-.01),(17.6*I,zt-.01),(17.4*I,min(zd+.2*I,zt-.02)),(17.2*I,zd),(0,zd)]
    if plain: return rev([(0,g)]+top)-[Rot(0,0,360/N_FEED*k)*rod((Ri+5,0,zm),(14.3*I,0,zm),.73*I) for k in range(N_FEED)]
    low=[(0,g)]
    for q,_,_,_ in RINGS: low+=[(q*I-.22*d,g),(q*I-.22*d,zg),(q*I+.22*d,zg),(q*I+.22*d,g)]
    b=make_face(Plane.XZ*Polyline(*[(x,z) for x,z in low+top],close=True)); b=Rot(0,0,-22.5)*revolve(b,Axis.Z,45); cuts=[]; at=lambda n:[a for a in (360/n*k for k in range(-n,n)) if -22.4<a<22.4]
    for a in at(N_FEED):                     # stepped passages; the inner reaches exist on every second and fourth
        k=round(a/11.25); prof=[(0,Ri+5),(.73*I,Ri+5),(.73*I,14.3*I),(.50*I,14.3*I),(.50*I,7.5*I)]; e=7.5
        if k%2==0: prof+=[(.37*I,7.5*I)]; e=1.6 if k%4==0 else 4.2; prof+=[(.37*I,e*I)]
        prof+=[(0,e*I)]; c=revolve(make_face(Plane.XZ*Polyline(*prof,close=True)),Axis.Z); cuts.append(Rot(0,0,a)*Pos(0,0,zm)*Rot(0,90,0)*c)
    for q,kd,_,_ in RINGS:
        q*=I; n=n_feed(q); w=2*feed_r(q)+.24*I
        if q<2*I or q>17.4*I and kd=='o': continue
        if kd=='f': cuts+=[Rot(0,0,a)*Pos(q,0,(zg-1+zm)/2)*Box(.236*I,min(1.3*I,2*feed_r(q)*.85),zm-zg+1) for a in at(n)]
        else:
            f=make_face(Plane.XZ*Polyline((q-.2*d,zg-1),(q+.2*d,zg-1),(q+.2*d,zt+1),(q-.2*d,zt+1),close=True)); web=math.degrees(2*math.asin(min(w/2/q,.9)))*.5; e=[-22.5-1e-9]+at(n)+[22.5]; full=360/n
            for a0,a1 in [(a+web,a+full-web) for a in (full*k for k in range(-n,n))]:
                a0,a1=max(a0,-22.3),min(a1,22.3)
                if a1-a0>1.5: cuts.append(Rot(0,0,a0)*revolve(f,Axis.Z,a1-a0))
    b=solids(b-cuts); assert len(b)==1 and b[0].is_valid,'eighth of the injector'; r=b[0]
    return [Solid(r.wrapped.Moved(Rot(0,0,45*k).wrapped)) for k in range(8)]
def _ringset(p,kd):
    return [ring(q*I+.46*RD,q*I-.46*RD,p.z_inj,p.z_inj+T_RING) for q,k,_,_ in RINGS if k==kd]
def baffles(p):
    """two circular and twelve radial blades: 13 compartments"""
    zi=p.z_inj-.02*I; h=3.7*I; t=.6*I; r1,r2,r3=*BAF,p.r_inj-.3*I
    bl=lambda a,ra,rb: Rot(0,0,a)*Pos((ra+rb)/2,0,zi-h/2)*Box(rb-ra,t,h)
    return fuse([ring(r1+.32*I,r1-.32*I,zi-h,zi+T_RING),ring(r2+.55*I,r2-.55*I,zi-h,zi+T_RING)]+[bl(45+90*k,r1,r2) for k in range(4)]+[bl(22.5+45*k,r2,r3) for k in range(8)])
def fuel_manifold(p):
    zf=p.z_flange; z=p.z_fuel_out; ri=p.r_out(z)+.06*I; R,a=p.r_fman,p.a_fman; zb=z-3.3*I; yf=31.0*I
    b=rev([(ri,zb),(ri+.75*I,zb),(ri+.75*I,z-2.2*I),(R-a*.6,z-2.2*I),(R-a*.6,z+2.2*I),(ri+.75*I,z+2.2*I),(ri+.75*I,zf-1.4*I),(p.r_fl,zf-1.2*I),(p.r_fl,zf-.01),(ri,zf-.01)])+tor(R,a,z)
    for s in (1,-1): b=b+rod((0,s*R,z),(0,s*yf,z),3.5*I,3.4*I)
    b=b-tor(R,a-.38*I,z)-(ring(R,ri-1,z-.6*I,z+.6*I))
    for s in (1,-1): b=b-rod((0,s*R,z),(0,s*(yf+5),z),2.55*I,3.0*I)
    o=[b]
    for s in (1,-1): o+=flange((0,s*yf,z),(0,-s,0),4.9*I,3.46*I,.9*I,16,4.3*I,11)
    return o
def _tube_secs(p,zs,n,off=0.0,shrink=0.0):
    """section frames normal to the wall for one tube of a ring of n, centred on angle off"""
    W=p.wall(); out=[]; ca,sa=math.cos(off),math.sin(off)
    for z in zs:
        b,h=p.tube_wh(z,n>p.n_tubes); r=float(W(z)); m=float(W(z,1)); L=math.hypot(1,m); nr,nz=1/L,-m/L
        c=(r+nr*h/2,z+nz*h/2); b2=2*c[0]*math.tan(PI/n)*.998-2*shrink; h2=h-2*shrink
        out.append((Plane(origin=(c[0]*ca,c[0]*sa,c[1]),x_dir=(-sa,ca,0),z_dir=(m/L*ca,m/L*sa,1/L)),b2,max(h2,b2*1.0005)))
    return out
def _sec_pts(pl,b,h,m):
    """closed curve through m points: superellipse where the tube is squeezed, ellipse where it is round"""
    e=2/2.6 if h>b*1.06 else 1.0; q=[]
    for k in range(m):
        c,s=math.cos(2*PI*k/m),math.sin(2*PI*k/m); f=lambda u:math.copysign(abs(u)**e,u) if abs(u)>1e-9 else 0
        q.append(pl.from_local_coords((b/2*f(c),h/2*f(s),0)))
    return q
def _loft_tube(secs): return Solid.make_loft([Wire([Spline(*_sec_pts(pl,b,h,16),periodic=True)]) for pl,b,h in secs],ruled=False)
def zs_prim(p): return [p.z_flange-.9*I]+[z*I for z in range(36,-24,-2)]+[p.z_bif]      # every 2 in: with wider gaps the smooth surface swung 5 in off the wall at the top
def zs_sec(p): return [p.z_bif-.01*I]+list(np.linspace(p.z_bif,p.z_tubes_end,13)[1:])
def _hollow(p,zs,n,off=0.0):
    """tube with a real bore: the bore solid runs a little past both ends so the cut is clean"""
    o=_loft_tube(_tube_secs(p,zs,n,off)); q=_tube_secs(p,zs,n,off,p.t_tube)
    q[0]=(q[0][0].offset(1.0*(1 if zs[0]>zs[-1] else -1)),)+q[0][1:]; q[-1]=(q[-1][0].offset(-1.0*(1 if zs[0]>zs[-1] else -1)),)+q[-1][1:]
    v=np.array([tuple(x) for x in o.tessellate(.2,.3)[0]]); far=(np.hypot(v[:,0],v[:,1])-[p.r_out(z) for z in np.clip(v[:,2],p.z_tubes_end,p.z_flange)]).max(); assert far<.3*I,f'tube leaves the wall by {far:.0f} mm'
    r=o-_loft_tube(q); assert r.volume<.4*o.volume,'tube bore was not cut'
    return r
def primary(p):
    zs=zs_prim(p); n=p.n_tubes
    return Inst(_hollow(p,zs,n),[Rot(0,0,360/n*k) for k in range(n)])
def secondary(p):
    """one instance = the pair that one primary tube splits into"""
    zs=zs_sec(p); n=2*p.n_tubes
    return Inst([_hollow(p,zs,n,s*PI/n) for s in (1,-1)],[Rot(0,0,360/p.n_tubes*k) for k in range(p.n_tubes)])
def jacket(p):
    """shell with box-section weld bands; the space between it and the waist of the tubes is left open (assumed)"""
    z0,z1=-7.6*I,p.z_fuel_out-3.35*I; R=p.r_jacket; t=.5*I; Z=np.linspace(z1,z0,30)
    ins=[(max(p.r_out(z)+.05*I,R-t if -5.5*I<z<29*I else 0),z) for z in Z]
    b=rev(ins+[(max(R,r+.42*I),z) for r,z in ins[::-1]])     # flares with the tubes at its lower edge
    for zc,w in ((-1.0*I,8*I),(25.0*I,7*I)):       # outrigger weld bands, faceted like the photograph
        b=b+((Pos(0,0,zc-w/2)*extrude(RegularPolygon(23.4*I,12,major_radius=False,rotation=15),w)-ring(R-.1*I,0,zc-w,zc+w))-ring(22.95*I,R-.05*I,zc-w/2+.45*I,zc+w/2-.45*I))
    for z in (4.6*I,14.3*I): b=b+ring(22.4*I,R-.1*I,z-.2*I,z+.2*I)
    return b
BANDS=[(79.7,0),(75.7,0),(71.6,0),(68.7,1),(63.2,1),(58.4,1),(53.4,1),(48.5,1),(43.3,1),(38.3,1),(34.1,1),(29.7,1),(25.7,1),(21.6,1),(17.6,0),(14.8,0),(11.7,0),(8.4,0),(5.4,0),(2.9,0)]
def _hat(a,b,z,w,h,t):
    """thin formed band: outer line less the same line drawn in by t; a,b = radius at its upper and lower edge"""
    f=lambda u:a+(b-a)*u; o=[(f(0)+t,z+w/2),(f(.12)+t,z+w*.38),(f(.26)+h,z+w*.24),(f(.74)+h,z-w*.24),(f(.88)+t,z-w*.38),(f(1)+t,z-w/2)]
    i=[(f(1),z-w/2),(f(.90),z-w*.40),(f(.76)+h-t,z-w*.26),(f(.24)+h-t,z+w*.26),(f(.10),z+w*.40),(f(0),z+w/2)]
    return rev(o+i)
def hatbands(p):
    """3 flat straps, 11 hat sections, 6 flat straps, heights measured off the bare-chamber photograph"""
    o=[]
    for hh,hat in BANDS:
        z=p.z_tubes_end+hh*I; w=(1.7 if hat else 1.3)*I; g=.05*I; a,b=p.r_out(z+w/2)+g,p.r_out(z-w/2)+g
        o.append(_hat(a,b,z,w,1.05*I,.16*I) if hat else rev([(b,z-w/2),(a,z+w/2),(a+.2*I,z+w/2),(b+.2*I,z-w/2)]))
    return o
def return_manifold(p):
    z=p.z_tubes_end; zj=p.z_joint+.03*I; ri=float(p.wall()(z)); ro=p.r_out(z)+.5*I; t=.28*I
    return rev([(ri,z-.05*I),(ro,z-.05*I),(ro,zj),(ri+.1*I,zj)])-rev([(ri+t,z+1),(ro-.6*I,z+1),(ro-.6*I,zj+t),(ri+t,zj+t)])
# ---------------------------------------------------------------- hot gas
def _env_r(p,z,g):
    """radius the exhaust manifold must stay outside of: tubes, and the return-manifold ring below their ends"""
    return p.r_out(max(z,p.z_tubes_end))+g+(.6*I if z<=p.z_tubes_end+.05*I else 0)
def _man_sec(p,th,d,off=0.0,cut=0.0):
    """D-shaped section at angle th: circle of radius a-d+off, flat where it sits against the chamber.
    returns (plane, face, flat line radius at zc)"""
    a,zc,rc=p.man(th); R=a-d+off; g=.12*I+d-cut
    m=(p.r_out(p.z_tubes_end)-p.r_out(p.z_tubes_end+16*I))/(-16*I)      # slope dr/dz of the wall here
    c=max(_env_r(p,z,g)-m*(z-zc) for z in np.linspace(zc-a,zc+a,25))-rc   # line x = c + m*y in section axes
    B=c*m; A=1+m*m; D=B*B-A*(c*c-R*R); y1=(-B-math.sqrt(D))/A; y2=(-B+math.sqrt(D))/A
    q1,q2=(c+m*y1,y1),(c+m*y2,y2)
    pl=Plane(origin=(rc*math.cos(th),rc*math.sin(th),zc),x_dir=(math.cos(th),math.sin(th),0),z_dir=(math.sin(th),-math.cos(th),0))
    f=make_face([ThreePointArc(q1,(R,0),q2),Line(q2,q1)])
    return pl,pl*f,rc+c
def exhaust_manifold(p):
    t=.125*I; N=11; xb=p.hx_x2+p.dx; zt=p.hx_z2; T=np.linspace(0,PI,N)
    half=lambda d: loft([_man_sec(p,th,d)[1] for th in T])
    zc=p.man(0)[1]; rl=_man_sec(p,0,0)[2]; xo=sum(p.man(0)[::2])-.4*I; rn=(xo-rl-.5*I)/2; xn=xo-rn
    neck=lambda d,e: loft([Pos(xb,0,zt+e)*Circle(12.2*I-d),Pos(xb+.08*(xn-xb),0,zt-6*I)*Circle(12.0*I-d),Pos(xn,0,zc)*Circle(rn-d)])
    H,h=half(0),half(t)
    A=(H+mirror(H,Plane.XZ)+neck(0,0)); B=(h+mirror(h,Plane.XZ)+neck(t,1))
    W0,zj=_wj(p),p.z_joint; rA,rB=W0+SLOT[0],W0+SLOT[1]
    o=[A-B-ring(rB,rA,zj-1*I,zj+1.5*I)]                     # slot all round, over the mouth of the extension
    o.append(rev([(rB,zj+.02*I),(W0+3.0*I,zj+.02*I),(W0+3.0*I,zj+.24*I),(rB+.14*I,zj+.24*I),(rB+.14*I,zj+1.3*I),(rB,zj+1.3*I)]))   # adapter flange
    for k in range(15):      # expansion-joint bands (15 published)
        th=math.radians(24+k*(360-48)/14); w=.9*I
        big=_man_sec(p,th,0,.5*I); sm=_man_sec(p,th,0,.012*I,.6*I)
        o.append(extrude(big[1],w/2,both=True)-extrude(sm[1],w,both=True))
    return o+flange((xb,0,zt),(0,0,-1),13.4*I,12.22*I,.7*I)
SLOT=(.42*I,1.20*I)     # gas passage at the joint, outside the first shingle line (the published wall steps out here)
def _wj(p): return float(p.wall()(p.z_joint-.6*I))
def nozzle_extension(p):
    W=p.wall(); z0=p.z_joint; z1=p.z_exit; n=p.n_shingle; t=.06*I; H=(z0-z1)/n; o=[]
    def outr(z): u=min(1,(z0-z)/(5*I)); return max(float(W(z)),_wj(p) if z>z0-.6*I else 0)+(.85*(1-.5*(z0-z)/(z0-z1))*u+(1-u)*1.20)*I    # the gap narrows towards the exit
    zz=[z0-.01*I,z0-2.5*I]+list(np.linspace(z0-5*I,z1,12)); o.append(rev([(outr(z),z) for z in zz]+[(outr(z)+t,z) for z in zz[::-1]]))
    for k in range(n):       # hot wall: overlapping shingles, each open at its lower edge
        a=z0-k*H; b=max(a-H*1.12,z1); A,B=(_wj(p) if k==0 else float(W(a)))+.30*I,float(W(b))+.02*I
        o.append(rev([(A,a-.02*I),(B,b),(B+t,b),(A+t,a-.02*I)]))
    for k in range(1,12):    # outside stiffener bands
        z=z0+(z1-z0)*k/12; w=1.8*I; o.append(_hat(outr(z+w/2)+t+.03*I,outr(z-w/2)+t+.03*I,z,w,1.05*I,.07*I))
    w0=_wj(p); o.append(ring(w0+3.0*I,w0+1.2*I+t+.01*I,z0-.7*I,z0)); o.append(ring(w0+.28*I,w0-1.1*I,z0-.14*I,z0))
    r=outr(z1)+t; o.append(rev([(outr(z1+3.2*I)+t+.02*I,z1+3.2*I),(r+1.7*I,z1+2.6*I),(r+1.7*I,z1),(r+1.5*I,z1),(r+1.5*I,z1+2.45*I),(outr(z1+2.9*I)+t+.02*I,z1+2.9*I)])); o.append(ring(r+1.49*I,r+.02*I,z1,z1+.2*I))
    return o
def heat_exchanger(p):
    Q=p.hx(); z0,z1=Q[0][0],Q[-1][0]; L=z0-z1; X=p.tp_x; x2=Q[-1][1]
    body=lambda t: loft([Pos(x,0,z)*Circle(r-t) for z,x,r in Q])
    o=[body(0)-body(.13*I)]; zz=[q[0] for q in Q][::-1]
    fx=PchipInterpolator(zz,[q[1] for q in Q][::-1]); fr=PchipInterpolator(zz,[q[2] for q in Q][::-1])
    for k in range(10): z=z0-L*(.70+.019*k); o.append(Pos(float(fx(z)),0,z)*Rot(0,8,0)*(Torus(float(fr(z))+.38*I,.32*I)-Torus(float(fr(z))+.38*I,.24*I)))   # bellows
    z=z0-.27*L; o.append(ring(float(fr(z))+.9*I,float(fr(z))+.06*I,z-.4*I,z+.4*I,float(fx(z))))
    o+=flange((X,0,z0),(0,0,-1),22.25*I,19.95*I,.9*I,36,21.3*I,12); o+=flange((x2,0,z1),(0,0,1),13.4*I,12.25*I,.7*I)
    for k in range(5): z=z0-.09*L-k*2.1*I; o+=[tor(q*I,.55*I,z,float(fx(z)))-tor(q*I,.45*I,z,float(fx(z))) for q in (17.2,14.6)]  # helium coils
    for k in range(9): z=z0-.40*L-k*2.2*I; o.append(tor(float(fr(z))-2.6*I,.75*I,z,float(fx(z)))-tor(float(fr(z))-2.6*I,.65*I,z,float(fx(z))))  # LOX coils
    for a,f in ((150,.15),(210,.15),(130,.33),(230,.33)):
        c,s=math.cos(math.radians(a)),math.sin(math.radians(a)); z=z0-f*L; x,r=float(fx(z)),float(fr(z)); q=lambda k:(x+(r+k*I)*c,(r+k*I)*s,z)
        o.append((rod(q(-.1),q(2.6),1.3*I)+rod(q(2.6),q(3.2),2.2*I))-rod(q(-.5),q(3.4),.8*I))
    return o
# ---------------------------------------------------------------- turbopump
def _scroll(p,zc,r0,amax,off,rd,d,ext):
    """two 180-degree scrolls and their tangential outlets, clockwise seen from +z; d = metal thickness"""
    n=8; secs=[]
    for i in range(n+1):
        f=i/n; th=math.radians(186*(1-f)); a=amax*math.sqrt(.06+.94*f); rc=r0+a*.8+(off-r0-amax*.8)*f
        secs.append(Plane(origin=(rc*math.cos(th),rc*math.sin(th),zc),x_dir=(math.cos(th),math.sin(th),0),z_dir=(math.sin(th),-math.cos(th),0))*Circle(a+d))
    pl=lambda y:Plane(origin=(off,-y,zc),x_dir=(1,0,0),z_dir=(0,-1,0))
    s=loft(secs)+loft([pl(0)*Circle(amax+d),pl(p.y_outlet)*Circle(rd+d)])
    if ext: s=s+rod((off,-p.y_outlet+1,zc),(off,-p.y_outlet-5,zc),rd)
    return [s,Rot(0,0,180)*s]
def lox_volute(p):
    z=p.z_lox_out; R=p.d_imp_lox/2; ri=p.d_lox_in/2; t=.5*I; zt=p.z_lox_face-1.36*I; zb=z-4.0*I
    a=(z,R+1.0*I,2.75*I,p.off_lox,p.r_lox_duct)
    b=rev([(4.3*I,zb),(R+1.8*I,zb),(R+2.6*I,z-2.4*I),(R+2.6*I,z+2.6*I),(10.4*I,z+4.4*I),(10.4*I,zt),(4.3*I,zt)])
    b=fuse([b]+_scroll(p,*a,t,0))
    b=b-rev([(0,zb-1),(4.2*I,zb-1),(4.2*I,z-2.4*I),(R+.3*I,z-2.4*I),(R+.3*I,z-1.05*I),(R+1.7*I,z-1.0*I),(R+1.7*I,z+1.0*I),(R+.3*I,z+1.05*I),(R+.3*I,z+1.8*I),(ri+.1*I,z+4.4*I),(ri,zt+5),(0,zt+5)])
    for q in _scroll(p,*a,0,1): b=b-q
    b=b-[Rot(0,0,15*k)*Pos(10.6*I,0,z+6.0*I)*Rot(0,90,0)*Cylinder(1.0*I,1.8*I) for k in range(24)]
    o=[b]
    for s in (1,-1): o+=flange((s*p.off_lox,-s*p.y_outlet,z),(0,s,0),5.9*I,p.r_lox_duct+t+.02*I,1.0*I,20,5.1*I,12)
    return [Pos(p.tp_x,0,0)*q for q in o]
def _fi_dir(): return math.cos(math.radians(14)),math.sin(math.radians(14))
def inlet_sec(p,y):
    """fuel inlet branch at distance y from the pump axis: centre height, half width, half height. Round at the flange, a wide oval where it meets the plenum, so that it stays below the inducer (assumed)"""
    yi,zi=p.fi(); u=np.clip((yi-y)/(yi-10.8*I),0,1); w=u*u*(3-2*u); r=p.d_fuel_in/2; return zi*(1-w)+22.95*I*w,r+(7.2*I-r)*w,r+(3.3*I-r)*w
def _inlet_loft(p,s,t):
    yi,zi=p.fi(); c,sn=_fi_dir(); q=[Plane(origin=(0,s*y,float(inlet_sec(p,y)[0])),x_dir=(1,0,0),z_dir=(0,s,0))*Ellipse(float(inlet_sec(p,y)[1])+t,float(inlet_sec(p,y)[2])+t) for y in np.linspace(8.6*I,yi-2.8*I,5)]
    e=p.d_fuel_in/2+t; return loft(q+[Plane(origin=(0,s*yi,zi),x_dir=(1,0,0),z_dir=(0,s*c,sn))*Ellipse(e,e*.99999)])      # the last section leans with the flange
def fuel_volute(p):
    z=p.z_fuel_out; R=p.d_imp_fuel/2; t=.5*I; zt=p.z_lox_out-4.05*I; zb=17.95*I; rI=p.d_fuel_in/2
    a=(z,R+.6*I,2.45*I,p.off_fuel,p.r_fuel_duct); yi,zi=p.fi(); c,sn=_fi_dir()
    # bearing housing, impeller casing, inlet plenum
    b=rev([(4.02*I,zt),(8.6*I,zt),(8.6*I,zt-.9*I),(6.2*I,zt-1.3*I),(6.2*I,z+3.1*I),(R+1.6*I,z+2.4*I),(R+1.6*I,z-2.6*I),(11.6*I,z-4.6*I),(12.4*I,z-8*I),(12.2*I,zb),(4.1*I,zb),(4.1*I,z-10.4*I),(4.02*I,z)])
    b=fuse([b]+_scroll(p,*a,t,0))
    for s in (1,-1): b=b+(_inlet_loft(p,s,.5*I)-ring(10*I,0,0,60*I))
    b=b-rev([(3.9*I,z+2.2*I),(R+.3*I,z+1.9*I),(R+.3*I,z+.9*I),(R+1.5*I,z+.85*I),(R+1.5*I,z-.85*I),(R+.3*I,z-.9*I),(10.1*I,z-2.6*I),(8.6*I,z-4.6*I),(7.78*I,z-5.6*I),(7.78*I,z-9.2*I),(8.4*I,z-9.6*I),(11.2*I,z-9.9*I),(11.0*I,zb+.65*I),(4.6*I,zb+.5*I),(4.6*I,z-10.7*I),(4.0*I,z-10.7*I),(3.9*I,z-6*I)])
    for q in _scroll(p,*a,0,1): b=b-q
    for s in (1,-1): b=b-(_inlet_loft(p,s,0)-ring(9.2*I,0,0,60*I))-rod((0,s*(yi-.2*I*c),zi-.2*I*sn),(0,s*(yi+5*c),zi+5*sn),rI)
    b=b-ring(4.0*I,0,0,z+3*I)
    o=[b]
    for s in (1,-1):
        o+=flange((s*p.off_fuel,-s*p.y_outlet,z),(0,s,0),4.8*I,p.r_fuel_duct+t+.02*I,.9*I,18,4.05*I,11)
        o+=flange((0,s*yi,zi),(0,-s*c,-sn),7.4*I,rI+.52*I,.8*I,20,6.9*I,10)
    return [Pos(p.tp_x,0,0)*q for q in o]
RS=2.5*I     # sleeve radius under seals and bearings
def shaft(p):
    X=p.tp_x; r=p.d_shaft/2; rb=2.2*I; zt=p.z_lox_face-1.2*I; zl=p.zt()[0]+p.t_disc1/2+.01*I; z4=22.0*I
    s=rev([(.7*I,zl),(3.5*I,zl),(3.5*I,zl+.75*I),(rb,zl+1.1*I),(rb,z4),(r+.25*I,z4),(r+.25*I,46.0*I),(r,46.0*I),(r,zt-1.6*I),(r+.45*I,zt-1.6*I),(r+.45*I,zt-.6*I),(r*.7,zt),(.7*I,zt)],X)
    return [s,ring(RS,rb+.005*I,zl+1.4*I,z4-.02*I,X),ring(RS,r+.255*I,z4,p.z_fuel_out-9.45*I,X),ring(RS,r+.255*I,p.z_fuel_out+1.75*I,45.98*I,X)]
def _bearing(X,z,ri,ro,w,n,roller=False):
    b=.2*(ro-ri); m=(ro+ri)/2; el=Cylinder(b,w*.8) if roller else Sphere(b)
    return [ring(ri+.29*(ro-ri),ri,z-w/2,z+w/2,X),ring(ro,ro-.29*(ro-ri),z-w/2,z+w/2,X)]+[Pos(X+m*math.cos(a),m*math.sin(a),z)*el for a in [k*2*PI/n for k in range(n)]]
def bearing12(p): return _bearing(p.tp_x,43.4*I,RS+.1,3.98*I,1.1*I,14)+_bearing(p.tp_x,41.4*I,RS+.1,3.98*I,1.1*I,14)
def bearing3(p): return _bearing(p.tp_x,20.6*I,RS+.1,3.98*I,1.3*I,18,True)
def vane_th(r,r0,R,turn): return math.radians(turn)*(max(r-r0,0)/(R-r0))**.85
def _vane(r0,r1,turn,th,z0,z1,a0=0,ra=None):
    """prism on the spiral theta(r); ra starts a splitter part way out on the same spiral"""
    pts=[]; N=11; ra=ra or r0
    for side in (1,-1):
        L=[]
        for i in range(N): r=ra+(r1-ra)*i/(N-1); a=math.radians(a0)+vane_th(r,r0,r1,turn)+side*th/2/r; L.append((r*math.cos(a),r*math.sin(a)))
        pts+=L if side==1 else L[::-1]
    return Pos(0,0,z0)*extrude(make_face(Polyline(*pts,close=True)),z1-z0)
def imp_curves(R,rh,re,w,h,n=11):
    """hub and shroud lines (r,z), eye to tip: quarter ellipses, axial at the eye, radial at the tip"""
    a=[PI/2*i/(n-1) for i in range(n)]; r1=rh+.75*I
    return [(r1+(R-r1)*(1-math.cos(q)),-w/2+(h+w/2)*(1-math.sin(q))) for q in a],[(re+(R-re)*(1-math.cos(q)),w/2+(h-w/2)*(1-math.sin(q))) for q in a]
def _impeller(R,rh,re,w,h,nv,turn,split=0):
    """shrouded wheel, eye toward +z, tip passage of width w centred on z=0"""
    R1=R-1; H,Sh=imp_curves(R1,rh,re,w,h); t=.3*I
    hub=rev([(rh,-w/2-.8*I),(R1,-w/2-.4*I)]+H[::-1]+[(rh,h)])
    off=[]
    for i,(r,z) in enumerate(Sh):
        q=PI/2*i/(len(Sh)-1); off.append((r+t*math.cos(q),z+t*math.sin(q)))
    sh=rev(Sh+off[::-1]); e=.05*I
    env=rev([(r-e*math.cos(PI/2*i/10),z-e*math.sin(PI/2*i/10)) for i,(r,z) in enumerate(H[1:],1)][::-1][0:]+[(r+e*math.cos(PI/2*i/10),z+e*math.sin(PI/2*i/10)) for i,(r,z) in enumerate(Sh[1:],1)])
    vs=[_vane(rh+.3*I,R1-.5,turn,.3*I,-w/2-.1*I,h,360/nv*k) for k in range(nv)]+[_vane(rh+.3*I,R1-.5,turn,.26*I,-w/2-.1*I,h,360/nv*(k+.5),R*.68) for k in range(split)]
    return [hub,sh]+[solids(v&env) for v in vs]
# looking from +z the shaft turns clockwise; vanes lean back, i.e. trail counter-clockwise with radius
def lox_impeller(p): return [Pos(p.tp_x,0,p.z_lox_out)*s for s in solids(_impeller(p.d_imp_lox/2,p.d_shaft/2+.01*I,7.3*I,1.9*I,3.9*I,6,105))]
def fuel_impeller(p): return [Pos(p.tp_x,0,p.z_fuel_out)*Rot(180,0,0)*s for s in solids(_impeller(p.d_imp_fuel/2,p.d_shaft/2+.26*I,7.3*I,1.6*I,5.5*I,6,-105,6))]
def _inducer(ri,ro,L,nb,turn):
    rh=ri+.75*I; o=[ring(rh,ri,0,L)]; n=13; t=.24*I
    for k in range(nb):
        secs=[]
        for i in range(n):
            f=i/(n-1); th=math.radians(360/nb*k+turn*f); z=.3*I+(L-.6*I)*f; u=rh-.05*I
            secs.append(Plane(origin=(u*math.cos(th),u*math.sin(th),z),x_dir=(math.cos(th),math.sin(th),0),z_dir=(-math.sin(th),math.cos(th),0))*Pos((ro-u)/2,0)*Rectangle(ro-u,t))
        o.append(loft(secs,ruled=True))
    return o
def lox_inducer(p):
    z0=p.z_lox_out+3.95*I; L=max(p.z_lox_face-1.25*I-1.65*I-z0,1.5*I); return [Pos(p.tp_x,0,z0)*s for s in solids(_inducer(p.d_shaft/2+.01*I,p.d_ind_lox/2,L,3,-200))]
def fuel_inducer(p): return [Pos(p.tp_x,0,p.z_fuel_out-5.55*I)*Rot(180,0,0)*s for s in solids(_inducer(p.d_shaft/2+.26*I,p.d_ind_fuel/2,3.8*I,3,200))]
def lox_inlet(p):
    X=p.tp_x; z1=p.z_lox_face; b=ring(10.4*I,p.d_lox_in/2,z1-1.35*I,z1,X)
    return b-[Pos(X+9.25*I*math.cos(a),9.25*I*math.sin(a),z1)*Cylinder(.22*I,1.2*I) for a in [k*2*PI/36 for k in range(36)]]
def fuel_elbow(p,s):
    X=p.tp_x; yi,zi=p.fi(); c,sn=_fi_dir(); r=p.d_fuel_in/2; g=.05*I; y0=p.y_fuel_in; w=.5*I
    A=(X,s*y0,p.z_fuel_face); C=(X,s*(yi+g*c),zi+g*sn); L=12.2*I; B=(X,s*(yi+L*c),zi+L*sn)
    o=[pipe([A,B,C],9.5*I,r+w,r)]
    return o+flange(A,(0,0,-1),p.d_fuel_fl/2,r+w+.02*I,.8*I)+flange(C,(0,s*c,sn),7.4*I,r+w+.02*I,.8*I,20,6.95*I,9)
GG_R=3.6*I; GG_L=21.3*I     # combustor bore, distance of its flange from the pump axis
def turbine_manifold(p):
    X=p.tp_x; z=p.z_torus; R,a=p.r_torus,p.a_torus; t=.3*I; _,_,d=p.gg(); zw1,zs,zw2=p.zt(); rp=p.d_tpitch/2
    r0,r1=rp-p.h_b1/2,rp+p.h_b1/2; ze=zw1+p.w_blade/2+.12*I      # nozzle exit plane
    q=lambda k:(-k*d[0],-k*d[1],0)
    st=rod(q(R+.5*I),q(GG_L-1.4*I),2.55*I,GG_R+.35*I)+rod(q(GG_L-1.41*I),q(GG_L-.05*I),GG_R+.35*I); si=rod(q(R-.1*I),q(GG_L-1.4*I),2.25*I,GG_R)+rod(q(GG_L-1.41*I),q(GG_L+5),GG_R)
    zn0=ze-z
    b=(Torus(R,a)+st+ring(r1+.3*I,r0-.3*I,zn0,.6*I))-Torus(R,a-t)-si-ring(r1,r0,zn0-5,-.2*I)
    o=[Pos(X,0,z)*b]; o+=flange((X-(GG_L-.05*I)*d[0],-(GG_L-.05*I)*d[1],z),(d[0],d[1],0),5.2*I,GG_R+.37*I,.7*I,18,4.6*I,10)
    v=extrude(make_face(Polyline((-.75*I,.55*I),(-.2*I,.32*I),(.35*I,.05*I),(.75*I,-.45*I),(.70*I,-.52*I),(.2*I,-.16*I),(-.3*I,.05*I),(-.8*I,.35*I),close=True)),p.h_b1-.02*I)
    vane=Pos(r0+.01*I,0,ze+.85*I)*Rot(0,90,0)*v
    rc=rp+p.h_b2/2+p.tip; zo=p.z_turb_out; r1c=r1+p.tip            # casing: steps over wheel 1, stator, wheel 2
    o.append(rev([(rc,zo+.05*I),(rc+.35*I,zo+.05*I),(rc+.35*I,ze+.3*I),(r1+.32*I,ze+.3*I),(r1+.32*I,ze-.02*I),(r1c,ze-.02*I),(r1c,zw1-.8*I),(rc,zw1-.8*I)],X))
    o+=flange((X,0,zo+.02*I),(0,0,1),22.25*I,rc+.36*I,.9*I,36,21.3*I,12)
    # bearing carrier and support cone to the fuel pump, diaphragm to the hot-gas seal
    T=tor(R,a+.01*I,z,X)
    o.append(rev([(3.99*I,17.94*I),(12.2*I,17.94*I),(R,z+a+.3*I),(R+.5*I,z+a-.2*I),(R-.8*I,z+a-.6*I),(8*I,16.9*I),(5.0*I,16.7*I),(3.99*I,16.7*I)],X)-T)
    o.append(rev([(RS+.03*I,z+1.2*I),(8*I,z+1.0*I),(R-a+.1*I,z+.4*I),(R-a+.1*I,z-.2*I),(8*I,z+.5*I),(RS+.03*I,z-.1*I)],X)-T)
    o.append(ring(4.09*I,3.99*I,17.95*I,21.6*I,X))
    return Inst([vane],[Pos(X,0,0)*Rot(0,0,360/p.n_nv*k) for k in range(p.n_nv)],base=o)
def _blade(c,hgt,camber,th,flip):
    """impulse bucket: crescent section (axial chord c) running radially from r=0 to hgt"""
    N=7; A=[];B=[]
    for i in range(N): s=-1+2*i/(N-1); A.append((c/2*s,camber*(1-s*s)+th*.5*(1-s*s)+.02*I)); B.append((c/2*s,camber*(1-s*s)-th*.5*(1-s*s)-.02*I))
    if flip: A=[(x,-y) for x,y in A]; B=[(x,-y) for x,y in B]
    return Rot(0,90,0)*extrude(make_face(Polyline(*(A+B[::-1]),close=True)),hgt)
def _wheel(p,zc,n,h,flip,td,side):
    """plate disc with no bore, bolted under the shaft end; side = +1/-1 carries half of the curvic coupling below/above"""
    X=p.tp_x; R=p.d_tpitch/2+h/2; rr=R-h; c=p.w_blade; w=td/2; zm=p.zt()[1]
    disc=rev([(0,zc-w),(rr-1.5*I,zc-w*.92),(rr-.8*I,zc-c/2),(rr,zc-c/2),(rr,zc+c/2),(rr-.8*I,zc+c/2),(rr-1.5*I,zc+w*.92),(0,zc+w)],X)
    disc=disc+(ring(8.3*I,7.1*I,zm+.01*I,zc,X) if side>0 else ring(8.3*I,7.1*I,zc,zm-.01*I,X))
    b=_blade(c*.97,h-.1*I,.36*I,.2*I,flip); b=Pos(rr+.003*I,-.18*I*(-1 if flip else 1),zc)*b
    return Inst([b],[Pos(X,0,0)*Rot(0,0,360/n*k) for k in range(n)],base=[disc,ring(R,R-.09*I,zc-c/2,zc+c/2,X)])
def wheel1(p): return _wheel(p,p.zt()[0],p.n_b1,p.h_b1,False,p.t_disc1,1)
def wheel2(p): return _wheel(p,p.zt()[2],p.n_b2,p.h_b2,False,p.t_disc2,-1)
def turb_stator(p):
    X=p.tp_x; z=p.zt()[1]; rp=p.d_tpitch/2; ro=rp+p.h_st/2; ri=rp-p.h_st/2; rc=rp+p.h_b2/2+p.tip-.01*I; w=1.0*I; n=p.n_sv
    b=_blade(w*.95,p.h_st-.02*I,.28*I,.13*I,True)
    return Inst([Pos(ri+.01*I,.14*I,z)*b],[Pos(X,0,0)*Rot(0,0,360/n*k) for k in range(n)],base=[ring(rc,ro,z-w/2,z+w/2,X),ring(ri,ri-.35*I,z-w/2,z+w/2,X)])
# ---------------------------------------------------------------- gas generator
def gas_generator(p):
    x,y,d=p.gg(); z=p.z_torus; X=p.tp_x; g=GG_L; E=(X-g*d[0],-g*d[1],z); zt=27.0*I; R=GG_R
    o=[pipe([(x,y,zt),(x,y,z),E],7.0*I,R+.35*I,R)]
    o+=flange(E,(-d[0],-d[1],0),5.2*I,R+.37*I,.7*I,18,4.6*I,10)+flange((x,y,zt),(0,0,-1),6.4*I,R+.37*I,.8*I,20,5.7*I,12)
    o.append(ring(6.4*I,0,zt+.02*I,zt+2.4*I,x,y)-ring(4.2*I,2.2*I,zt+.9*I,zt+1.9*I,x,y)-ring(1.6*I,0,zt+1.2*I,zt+3*I,x,y))
    o.append(ring(3.3*I,1.5*I,zt+2.41*I,zt+3.4*I,x,y)); return o
def gg_valve(p):
    x,y,d=p.gg(); z=30.42*I; zc=z+3*I
    b=fuse([Pos(x,y,zc)*Sphere(3.0*I)-ring(4*I,0,z-2*I,z+.8*I,x,y),rod((x,y-1*I,zc),(x-1*I,y-7.6*I,zc),2.4*I),rod((x-1*I,y-7.6*I,zc),(x-1.2*I,y-9*I,zc),1.7*I),rod((x+1*I,y+2.6*I,zc),(x+5.4*I,y+2.6*I,zc),1.9*I),Pos(x-2.2*I,y-3.2*I,zc+1.8*I)*Box(3*I,3*I,2.6*I),rod((x+1*I,y+1*I,zc+1*I),(x+1*I,y+1*I,zc+3.4*I),1.5*I)])
    return [ring(3.3*I,1.5*I,z,z+.8*I,x,y),b]
def _gg_pts(p):
    """centre lines from the No. 2 side ducts to the ball valve, in flow order"""
    x,y,_=p.gg(); zc=33.42*I; X=p.tp_x; yv=p.y_valve; xo=X-p.off_fuel
    F=[(xo-p.r_fuel_duct-.38*I,yv,26*I),(xo-7*I,yv,26*I),(xo-7*I,yv,38.5*I),(X-17*I,34*I,42.9*I),(X-17*I,y+2.6*I,42.9*I),(X-17*I,y+2.6*I,zc),(x+5.45*I,y+2.6*I,zc)]
    zl=p.z_lox_out; q=X-21.6*I
    L=[(q-8*I,yv,zl-p.r_lox_duct-.44*I),(q-8*I,yv,42.6*I),(q-2*I,33*I,44.8*I),(q,24*I,45.4*I),(q,-15*I,45.4*I),(x+1*I,y+1*I,45.4*I),(x+1*I,y+1*I,zc+3.45*I)]
    return F,L
def gg_lines(p):
    F,L=_gg_pts(p); return [pipe(F,2.6*I,1.3*I,1.125*I),pipe(L,2.0*I,.9*I,.75*I)]
# ---------------------------------------------------------------- valves and ducts
def lox_valve(p,s):
    y=p.y_valve; z=p.z_lox_out; f=30.65*I; q=lambda x,r,x2,r2=None:rod((x*I,s*y,z),(x2*I,s*y,z),r*I,None if r2 is None else r2*I)
    b=fuse([q(-6.6,5.9,6.0),q(6.0,5.9,8.4,4.5),q(8.4,4.5,10.0),rod((0,s*(y-4*I),z),(0,s*f,z),4.6*I)])
    b=b-fuse([q(-3.4,5.2,5.9),q(5.8,4.0,10.2),rod((0,s*(y-1*I),z),(0,s*(f-5),z),4.0*I)])
    b=fuse([b,q(-12,3.9,-6.6),q(-12.9,4.4,-12),q(-18.4,2.6,-12.9),q(-20,1.7,-18.4)])
    o=[b,fuse([q(-3.4,2.2,2.0),q(2.0,4.5,3.0,3.8)])]
    return o+flange((0,s*f,z),(0,s,0),6.6*I,4.62*I,1.0*I,20,5.85*I,14)+flange((10*I,s*y,z),(-1,0,0),5.8*I,4.52*I,.9*I,20,5.2*I,10)
def fuel_valve(p,s):
    y=p.y_valve-2.2*I; z=p.z_fuel_out; f=31.05*I; q=lambda a,r,b,r2=None:rod((0,s*a,z),(0,s*b,z),r*I,None if r2 is None else r2*I)
    b=fuse([q(f,3.5,34*I),q(34*I,4.6,y+4*I),rod((0,s*y,z),(0,s*y,z-6.4*I),3.5*I)])
    b=b-fuse([q(f-5,3.0,34.6*I),q(34.5*I,4.0,y+3.1*I),rod((0,s*y,z),(0,s*y,z-6.5*I),3.0*I)])
    b=fuse([b,q(y+4*I,3.2,y+6.4*I),q(y+6.4*I,1.9,y+8*I)]); o=[b,fuse([q(y-2.9*I,2.4,y-1.9*I,3.2),q(y-1.9*I,1.4,y+3.2*I)])]
    return o+flange((0,s*f,z),(0,s,0),4.9*I,3.52*I,.9*I,16,4.3*I,11)+flange((0,s*y,z-6.4*I),(0,0,1),4.8*I,3.52*I,.8*I,16,4.2*I,11)
def _lox_pts(p,s):
    xo=p.tp_x+(p.off_lox if s<0 else -p.off_lox); z=p.z_lox_out; g=.05*I
    return [(xo,s*(p.y_outlet+g),z),(xo,s*p.y_valve,z),(10*I+g,s*p.y_valve,z)]
def _fuel_pts(p,s):
    xo=p.tp_x+(p.off_fuel if s<0 else -p.off_fuel); z=p.z_fuel_out; y=p.y_valve; yv=y-2.2*I; g=.05*I; zr=p.z_fuel_run
    return [(xo,s*(p.y_outlet+g),z),(xo,s*y,z),(xo,s*y,zr),(0,s*yv,zr),(0,s*yv,z-6.4*I-g)]
def lox_duct(p,s):
    r=p.r_lox_duct; w=.42*I; Q=_lox_pts(p,s); o=[pipe(Q,7.2*I,r+w,r)]
    o+=flange(Q[0],(0,s,0),5.9*I,r+w+.02*I,1.0*I,20,5.1*I,12)+flange(Q[-1],(1,0,0),5.8*I,r+w+.02*I,.9*I,20,5.2*I,10)
    xm=.5*(Q[1][0]+Q[2][0])-2*I
    for k in range(4): x=xm+k*1.1*I; o.append(rod((x,s*p.y_valve,Q[0][2]),(x+.6*I,s*p.y_valve,Q[0][2]),r+w+.55*I)-rod((x-5,s*p.y_valve,Q[0][2]),(x+.6*I+5,s*p.y_valve,Q[0][2]),r+w+.01*I))
    return o
def fuel_duct(p,s):
    r=p.r_fuel_duct; w=.36*I; Q=_fuel_pts(p,s); o=[pipe(Q,5.6*I,r+w,r)]
    return o+flange(Q[0],(0,s,0),4.8*I,r+w+.02*I,.9*I,18,4.05*I,11)+flange(Q[-1],(0,0,-1),4.8*I,r+w+.02*I,.8*I,16,4.2*I,11)
# ---------------------------------------------------------------- mounts, controls
def _strut(a,b,r):
    """tube with necked ends"""
    a,b=V(*a),V(*b); q=lambda f:tuple(a+(b-a)*f); return fuse([rod(q(0),q(.2),.95*I,r),rod(q(.2),q(.8),r),rod(q(.8),q(1),r,.95*I)])-rod(q(.2),q(.8),r-.4*I)
def _pad(a,s,z,w=2.3*I):
    """foot on the faceted band: where the strut starts (inside the foot, clear of the jacket) and the foot"""
    c=math.radians(a); n=(math.cos(c),s*math.sin(c)); R=23.75*I/math.cos(((c+PI/12)%(PI/6))-PI/12)
    return ((R+.95*I)*n[0],(R+.95*I)*n[1],z),rod((R*n[0],R*n[1],z),((R+1.2*I)*n[0],(R+1.2*I)*n[1],z),w)
def outrigger_gimbal(p):
    r=[]; h=math.sqrt(.5)
    for s in (1,-1):
        n=(-h,s*h); t=(p.r_act*n[0],p.r_act*n[1],p.z_act); e=(t[0]-n[0]*2.6*I,t[1]-n[1]*2.6*I,t[2]); q=[]
        for a,z in ((119,-1.0*I),(151,-1.0*I),(119,25.0*I),(151,25.0*I)): A,pad=_pad(a,s,z); q+=[_strut(A,e,1.7*I),pad]
        q.append(Pos(*e)*Rot(0,90,45)*Sphere(2.8*I))      # turned so that its seam misses the struts: otherwise STEP loses a third of the part
        for k in (1,-1): q.append(Pos(t[0]-n[1]*k*1.6*I,t[1]+n[0]*k*1.6*I,t[2])*Rot(0,0,math.degrees(math.atan2(n[1],n[0])))*Box(5.2*I,1.0*I,4.0*I))
        r.append(fuse(q)-rod((t[0]-n[1]*5*I,t[1]+n[0]*5*I,t[2]),(t[0]+n[1]*5*I,t[1]-n[0]*5*I,t[2]),.8*I))
    return r
def outrigger_pump(p):
    r=[]
    for s in (1,-1):
        t=(p.tp_x,s*24.6*I,p.z_pin); q=[]
        for a,z in ((25,-1.0*I),(62,-1.0*I),(62,25.0*I)) if s>0 else ((45,-1.0*I),(20,25.0*I),(42,25.0*I)):      # No. 1 side: moved to clear the gas generator (assumed)
            A,pad=_pad(a,s,z); q+=[_strut(A,(t[0]-1*I,t[1],t[2]),1.5*I),pad]
        q.append(rod((t[0],s*23.1*I,t[2]),(t[0],s*26.6*I,t[2]),2.3*I)); r.append(fuse(q)-rod((t[0],s*18*I,t[2]),(t[0],s*28*I,t[2]),1.0*I))
    return r
def hypergol(p):
    z=p.z_fuel_out-1*I; x=-p.r_fman-p.a_fman-2.6*I; zt=p.z_flange+p.t_inj_fl
    b=fuse([rod((x,-9*I,z),(x,5.5*I,z),1.7*I),rod((x,5.5*I,z),(x,7*I,z),2.4*I),Pos(x,-10.5*I,z)*Box(4.4*I,4.2*I,4.8*I),rod((x,-12*I,z),(x,-17*I,z),1.4*I),Pos(x+1.6*I,-2*I,z)*Box(1.6*I,4*I,2.2*I)])-rod((x,-8*I,z),(x,5*I,z),1.2*I)
    return [b,pipe([(x,-10*I,z+2.42*I),(x,-10*I,zt+4.4*I),(-19.0*I,-7.2*I,zt+4.4*I)],1.6*I,.5*I,.38*I)]
def control_valve(p):
    x,y=20.5*I,31.5*I; z=4.0*I
    q=fuse([Box(7*I,5*I,9*I),Pos(0,0,5.4*I)*Box(5*I,4*I,2.4*I),Pos(2*I,0,-5.5*I)*Cylinder(1.3*I,3*I),Pos(-2*I,0,-5.5*I)*Cylinder(1.3*I,3*I),Pos(4.6*I,0,1.6*I)*Rot(0,90,0)*Cylinder(1.4*I,3.4*I),Pos(4.6*I,0,-2.2*I)*Rot(0,90,0)*Cylinder(1.4*I,3.4*I)])
    return [Pos(x,y,z)*Rot(0,0,math.degrees(math.atan2(y,x))-90)*q]
def interface_panel(p):
    X=p.tp_x; z0=p.z_lox_face+.3*I; z1=p.z_gimbal+9.12*I; L=51.75*I; R=15.4*I
    pl=lambda k,z,H: Pos(X,0,z)*extrude(SlotOverall(L+2*R+2*k,2*R+2*k,rotation=90),H)
    pan=pl(0,z0,z1-z0)-pl(-.25*I,z0+.5*I,z1-z0+2)-ring(10.9*I,0,z0-5,z0+30,X)-[ring(8.0*I,0,z0-5,z0+30,X,s*p.y_fuel_in) for s in (1,-1)]
    o=[pan,pl(.6*I,z1-.6*I,.5*I)-pl(.01*I,z1-I,2*I)]
    for y,zz in ((-35.3,57.3),(-33.2,59.4),(-30.8,61.3),(-17.6,62.5),(-16.2,58.5),(-15.7,37.5),(-8.9,37.8),(8.1,37.8),(11.1,40.9),(15.7,37.75),(16.9,40.9),(21.2,37.75),(21.1,61.6)):   # receptacles, MAN fig 2-21
        o.append(Pos(p.dx+zz*I,-y*I,z0+.51*I)*Cylinder(.8*I,2.2*I,align=C3))
    o.append(ring(12.4*I,10.45*I,z0-1.3*I,z0-.01*I,X)); return o

# id -> (builder, material, density kg/m3, colour, web tolerance mm)
ST,IN,AL,CU,SS,RE,HA=(7850,8250,2780,8940,7930,8250,8890)
PARTS={
'gimbal':(gimbal,'alloy steel',ST,'7d8288',2),
'lox-dome':(lox_dome,'steel or nickel alloy (inferred from its weight)',SS,'b9c0c6',2.5),
'injector':(injector,'stainless steel',SS,'8f959b',2),
'injector-rings-lox':(lambda p:_ringset(p,'o'),'copper',CU,'c77b43',2),
'injector-rings-fuel':(lambda p:_ringset(p,'f'),'copper',CU,'d79a63',2),
'baffles':(baffles,'copper',CU,'b8683a',2),
'fuel-manifold':(fuel_manifold,'Inconel X-750',IN,'9aa0a4',2.5),
'primary-tubes':(primary,'Inconel X-750',IN,'c9b79a',1),
'secondary-tubes':(secondary,'Inconel X-750',IN,'cfc0a6',1),
'jacket':(jacket,'Inconel X-750',IN,'777d83',2.5),
'hatbands':(hatbands,'Inconel X-750',IN,'8b9095',3),
'return-manifold':(return_manifold,'Inconel X-750',IN,'868b8f',3),
'exhaust-manifold':(exhaust_manifold,'Hastelloy C',HA,'a59e95',5),
'nozzle-extension':(nozzle_extension,'Hastelloy C',HA,'8e8a86',4),
'lox-valve-1':(lambda p:lox_valve(p,-1),'aluminium alloy',AL,'c3c9ce',2.5),
'lox-valve-2':(lambda p:lox_valve(p,1),'aluminium alloy',AL,'c3c9ce',2.5),
'fuel-valve-1':(lambda p:fuel_valve(p,-1),'aluminium alloy',AL,'bfb9a4',2.5),
'fuel-valve-2':(lambda p:fuel_valve(p,1),'aluminium alloy',AL,'bfb9a4',2.5),
'lox-duct-1':(lambda p:lox_duct(p,-1),'aluminium alloy',AL,'d3dade',2.5),
'lox-duct-2':(lambda p:lox_duct(p,1),'aluminium alloy',AL,'d3dade',2.5),
'fuel-duct-1':(lambda p:fuel_duct(p,-1),'aluminium alloy',AL,'cfc6a8',2.5),
'fuel-duct-2':(lambda p:fuel_duct(p,1),'aluminium alloy',AL,'cfc6a8',2.5),
'lox-inlet':(lox_inlet,'aluminium alloy',AL,'c6cdd2',2.5),
'fuel-inlet-elbow-1':(lambda p:fuel_elbow(p,-1),'aluminium alloy',AL,'c9c1a6',2.5),
'fuel-inlet-elbow-2':(lambda p:fuel_elbow(p,1),'aluminium alloy',AL,'c9c1a6',2.5),
'lox-inducer':(lox_inducer,'K-Monel',8440,'9fb4c4',1.5),
'lox-impeller':(lox_impeller,'aluminium alloy',AL,'a9c3d6',1.5),
'lox-volute':(lox_volute,'aluminium alloy',AL,'b4bcc3',2.5),
'fuel-inducer':(fuel_inducer,'aluminium alloy',AL,'cdb985',1.5),
'fuel-impeller':(fuel_impeller,'aluminium alloy',AL,'d6bf80',1.5),
'fuel-volute':(fuel_volute,'aluminium alloy',AL,'b7b3a3',2.5),
'shaft':(shaft,'alloy steel',ST,'73797f',1.5),
'bearing-1-2':(bearing12,'bearing steel',ST,'dfe3e6',1.5),
'bearing-3':(bearing3,'bearing steel',ST,'dfe3e6',1.5),
'turbine-manifold':(turbine_manifold,'Rene 41',RE,'8c8178',2.5),
'turbine-wheel-1':(wheel1,'Rene 41',RE,'9b9189',1.5),
'turbine-stator':(turb_stator,'Rene 41',RE,'857b73',1.5),
'turbine-wheel-2':(wheel2,'Rene 41',RE,'9b9189',1.5),
'gas-generator':(gas_generator,'Hastelloy C',HA,'93887e',2.5),
'gg-valve':(gg_valve,'aluminium alloy',AL,'b5bbc0',2),
'gg-lines':(gg_lines,'stainless steel',SS,'aab0b5',2),
'heat-exchanger':(heat_exchanger,'Hastelloy C',HA,'9a948d',3),
'hypergol-manifold':(hypergol,'stainless steel',SS,'9ba1a6',2),
'control-valve':(control_valve,'aluminium alloy',AL,'8fa0ad',2),
'outrigger-pump':(outrigger_pump,'alloy steel',ST,'868c91',2.5),
'outrigger-gimbal':(outrigger_gimbal,'alloy steel',ST,'868c91',2.5),
'interface-panel':(interface_panel,'aluminium alloy',AL,'b0b7bd',2.5),
}
ROTOR=['shaft','lox-inducer','lox-impeller','fuel-inducer','fuel-impeller','turbine-wheel-1','turbine-wheel-2']
# ---------------------------------------------------------------- meshing and GLB
def _bolt(s): return s.volume<9000 and len(s.faces())==8
def mesh(sh,tol,ang,light=False):
    big=[s for s in sh if not _bolt(s)] if light else []
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.BRepTools import BRepTools
    from OCP.TopLoc import TopLoc_Location
    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_REVERSED
    Pn,Nn,In,Fn=[],[],[],[]; n0=0; nf=0
    for s in sh:
        if light and _bolt(s):          # a bolt head is 6 sides and one end; the hidden end is dropped
            hx=[f for f in s.faces() if len(f.edges())==6]; hx.sort(key=lambda f:any(b.is_inside(f.center()+f.normal_at()*.5) for b in big)); top=hx[0]; d=top.normal_at(); h=(hx[0].center()-hx[1].center()).length
            c=top.center(); e=[(q.to_tuple() if hasattr(q,'to_tuple') else tuple(q)) for q in (Vector(*tuple(v)) for v in top.vertices())]; u=(V(*e[0])-c).normalized(); w=d.cross(u)
            e=[max(e,key=lambda q:(V(*q)-c).normalized().dot(u*math.cos(k*PI/3)+w*math.sin(k*PI/3))) for k in range(6)]; C=np.array(tuple(c)); Dn=np.array(tuple(d)); E_=np.array(e); rad=(E_-C)/np.linalg.norm(E_[0]-C)
            v=np.concatenate([E_,E_-Dn*h]); nn=np.concatenate([rad*.75+Dn*.66,rad]); k=[(0,i,i+1) for i in range(1,5)]+[t for i in range(6) for t in ((i,i+6,(i+1)%6+6),(i,(i+1)%6+6,(i+1)%6))]
            Pn.append(v);Nn.append(nn/np.linalg.norm(nn,axis=1,keepdims=True));In.append(np.array(k)+n0); Fn.append(np.full(len(k),nf)); nf+=1; n0+=12; continue
        BRepTools.Clean_s(s.wrapped); BRepMesh_IncrementalMesh(s.wrapped,tol,False,ang,False)
        for f in s.faces():
            loc=TopLoc_Location(); t=BRep_Tool.Triangulation_s(f.wrapped,loc)
            if t is None: continue
            tr=loc.Transformation(); v=[]
            for i in range(t.NbNodes()): q=t.Node(i+1).Transformed(tr); v.append((q.X(),q.Y(),q.Z()))
            v=np.array(v); k=np.array([t.Triangle(i+1).Get() for i in range(t.NbTriangles())],int)-1
            if f.wrapped.Orientation()==TopAbs_REVERSED: k=k[:,::-1]
            _,inv=np.unique(np.round(v,2),axis=0,return_inverse=True); inv=np.asarray(inv).ravel()   # weld seams inside one face
            fn=np.cross(v[k[:,1]]-v[k[:,0]],v[k[:,2]]-v[k[:,0]]); acc=np.zeros((inv.max()+1,3))
            for j in range(3): np.add.at(acc,inv[k[:,j]],fn)
            nn=acc[inv]; l=np.linalg.norm(nn,axis=1,keepdims=True); l[l==0]=1
            Pn.append(v);Nn.append(nn/l);In.append(k+n0); Fn.append(np.full(len(k),nf)); nf+=1; n0+=len(v)
    return (np.concatenate(Pn)/1000).astype('f4'),np.concatenate(Nn).astype('f4'),np.concatenate(In).astype('u4'),np.concatenate(Fn)
class GLB:
    def __init__(s):
        s.b=bytearray(); s.g=dict(asset=dict(version='2.0',generator='cad/f1.py'),scene=0,scenes=[dict(nodes=[])],nodes=[],meshes=[],materials=[],accessors=[],bufferViews=[],extensionsUsed=['KHR_mesh_quantization'],extensionsRequired=['KHR_mesh_quantization'])
    def acc(s,a,ct,ty,target,**k):
        while len(s.b)%4: s.b.append(0)
        bv=dict(buffer=0,byteOffset=len(s.b),byteLength=a.nbytes,target=target)
        if a.ndim>1: bv['byteStride']=a.shape[1]*a.itemsize
        s.b+=a.tobytes(); s.g['bufferViews'].append(bv); s.g['accessors'].append(dict(bufferView=len(s.g['bufferViews'])-1,componentType=ct,count=len(a),type=ty,**k)); return len(s.g['accessors'])-1
    def mesh(s,m,mat,name):
        v,n,i=m[:3]; q=np.zeros((len(n),4),'i1'); q[:,:3]=np.round(n*127); small=len(v)<65535; ps=v.dtype==np.uint16; v3=v[:,:3]/65535. if ps else v
        pr=dict(attributes=dict(POSITION=s.acc(v,5123 if ps else 5126,'VEC3',34962,min=[float(x) for x in v3.min(0)] if not ps else [int(x) for x in v[:,:3].min(0)],max=[float(x) for x in v3.max(0)] if not ps else [int(x) for x in v[:,:3].max(0)],**(dict(normalized=True) if ps else {})),NORMAL=s.acc(q,5120,'VEC3',34962,normalized=True)),
            indices=s.acc(i.ravel().astype('u2' if small else 'u4'),5123 if small else 5125,'SCALAR',34963),material=mat)
        s.g['meshes'].append(dict(name=name,primitives=[pr])); return len(s.g['meshes'])-1
    def part(s,name,base,inst,locs,col,extras):
        c=[round((int(col[i:i+2],16)/255)**2.2,4) for i in (0,2,4)]
        s.g['materials'].append(dict(name=name,doubleSided=True,pbrMetallicRoughness=dict(baseColorFactor=[*c,1],metallicFactor=.6,roughnessFactor=.45))); mt=len(s.g['materials'])-1
        nd=dict(name=name,extras=extras); s.g['nodes'].append(nd); s.g['scenes'][0]['nodes'].append(len(s.g['nodes'])-1)
        nd['children']=[]
        if base is not None:      # 16-bit positions: scale and offset sit on an inner node, so the named node stays an identity
            v,n_,i_=base[:3]; lo=v.min(0); k=float((v.max(0)-lo).max()); q=np.zeros((len(v),4),'u2'); q[:,:3]=np.round((v-lo)/k*65535)
            s.g['nodes'].append(dict(mesh=s.mesh((q,n_,i_),mt,name),translation=[float(x) for x in lo],scale=[k,k,k])); nd['children'].append(len(s.g['nodes'])-1)
        if inst is not None:
            im=s.mesh(inst,mt,name+'-one')
            for t,q in locs:
                e=dict(mesh=im)
                if max(map(abs,t))>1e-9: e['translation']=[round(x,6) for x in t]
                if abs(q[2])>1e-12: e['rotation']=[round(x,7) for x in q]
                s.g['nodes'].append(e); nd['children'].append(len(s.g['nodes'])-1)
    def save(s,fn):
        while len(s.b)%4: s.b.append(0)
        s.g['buffers']=[dict(byteLength=len(s.b))]; j=json.dumps(s.g,separators=(',',':')).encode(); j+=b' '*(-len(j)%4)
        with open(fn+'.tmp','wb') as f: f.write(struct.pack('<III',0x46546C67,2,28+len(j)+len(s.b))+struct.pack('<II',len(j),0x4E4F534A)+j+struct.pack('<II',len(s.b),0x004E4942)+bytes(s.b))
        os.replace(fn+'.tmp',fn)
def loc_tq(l):
    p=l.position; a=math.radians(l.orientation.Z)/2; return [p.X/1000,p.Y/1000,p.Z/1000],[0,0,math.sin(a),math.cos(a)]
def web_tube(p,kind,m=8):
    """light mesh of the tube(s) from the same sections as the CAD, inside and outside skins"""
    jobs=[(zs_prim(p),p.n_tubes,0)] if kind=='primary-tubes' else [(zs_sec(p),2*p.n_tubes,s*PI/2/p.n_tubes) for s in (1,-1)]
    Vv,N,K=[],[],[]; b0=0
    for zs,n,off in jobs:
        for sh in (0,p.t_tube):
            Q=_tube_secs(p,zs,n,off,sh); g=np.array([(q.X,q.Y,q.Z) for pl,b,h in Q for q in _sec_pts(pl,b,h,m)])/1000; t=[]
            for i in range(len(Q)-1):
                for k in range(m):
                    a,b_,c,d=i*m+k,i*m+(k+1)%m,(i+1)*m+(k+1)%m,(i+1)*m+k; t+=[(a,b_,c),(a,c,d)]
            t=np.array(t); fn=np.cross(g[t[:,1]]-g[t[:,0]],g[t[:,2]]-g[t[:,0]])
            cen=np.repeat(np.array([tuple(q[0].origin) for q in Q])/1000,m,0)
            if ((fn*(g[t].mean(1)-cen[t[:,0]])).sum()<0)!=bool(sh): t=t[:,::-1]; fn=-fn
            nn=np.zeros_like(g)
            for j in range(3): np.add.at(nn,t[:,j],fn)
            nn/=np.linalg.norm(nn,axis=1,keepdims=True); Vv.append(g);N.append(nn);K.append(t+b0); b0+=len(g)
    return np.concatenate(Vv).astype('f4'),np.concatenate(N).astype('f4'),np.concatenate(K).astype('u4')
BUILD=os.path.join(HERE,'out','brep'); WEB_ANG=.75
WEB={'heat-exchanger':(9,1.6),'nozzle-extension':(6,.9),'hatbands':(7,.9),'bearing-1-2':(4,1.6),'bearing-3':(4,1.6),'injector-rings-lox':(4,.8),'injector-rings-fuel':(4,.8),'injector':(4,.8),'exhaust-manifold':(7,.8),'gg-lines':(3,1.1),'lox-volute':(5,.95),'fuel-volute':(5,.95),'lox-dome':(5,.95),'turbine-manifold':(6,1.1),'outrigger-gimbal':(4,1.1),'outrigger-pump':(4,1.1),'lox-inlet':(4,1.6),'fuel-manifold':(4,.9),'lox-duct-1':(4,.9),'lox-duct-2':(4,.9),'fuel-duct-1':(4,.9),'fuel-duct-2':(4,.9)}
def shape_of(name,p):
    o=PARTS[name][0](p); return o if isinstance(o,Inst) else solids(o)
def izz(sl,X):
    """volume moment about the line x=X, y=0 parallel to z, mm^5"""
    from OCP.GProp import GProp_GProps; from OCP.BRepGProp import BRepGProp; from OCP.gp import gp_Ax1,gp_Pnt,gp_Dir
    t=0
    for s in sl: g=GProp_GProps(); BRepGProp.VolumeProperties_s(s.wrapped,g); t+=g.MomentOfInertia(gp_Ax1(gp_Pnt(X,0,0),gp_Dir(0,0,1)))
    return t
class Watch(P):
    """a P that notes which dimensions a builder reads"""
    def __init__(s,p): s.__dict__.update(p.__dict__); s.__dict__.pop('_w',None); s.__dict__['_used']=set()
    def __getattribute__(s,k):
        d=object.__getattribute__(s,'__dict__')
        if k in P.__dataclass_fields__ and '_used' in d and not d.get('_quiet'): d['_used'].add(k)
        return object.__getattribute__(s,k)
    def wall(s):
        d=s.__dict__; d['_used']|={'area_throat','z_joint','r_inj','z_flange'}; q=d.get('_quiet'); d['_quiet']=True      # z_exit only stretches the wall below z_joint: the extension reads it by itself
        try: return P.wall(s)
        finally: d['_quiet']=q
def _work(a):
    name,p,web,full,save,bdir=a; t=time.time(); c0=time.process_time(); r=dict(id=name)
    try:
        w=Watch(p); o=shape_of(name,w); r['uses']=sorted(w.__dict__['_used']); tol=PARTS[name][4]
        base,one,n=(solids(o.base),solids(o.shape),len(o.locs)) if isinstance(o,Inst) else (o,[],0)
        if n: r['locs']=[loc_tq(l) for l in o.locs]
        r['vol']=sum(s.volume for s in base)+n*sum(s.volume for s in one); r['nsol']=len(base)+n*len(one); al=base+one
        r['valid']=all(s.is_valid for s in al); r['neg']=any(s.volume<=0 for s in al)
        if name in ROTOR: r['izz']=izz(base,p.tp_x)+n*izz(one,0)      # blade instances are built about the origin
        bb=[s.bounding_box() for s in base+[l*s for s in one for l in (o.locs if n else [])[::max(1,n//24)]]]
        r['bb']=[min(b.min.X for b in bb),min(b.min.Y for b in bb),min(b.min.Z for b in bb),max(b.max.X for b in bb),max(b.max.Y for b in bb),max(b.max.Z for b in bb)]
        tube=name.endswith('tubes')
        wt,wa=WEB.get(name,(tol*1.5,WEB_ANG))
        if web:
            import light
            if name in light.BASE: b=light.BASE[name](p)[0]; bo=[x for x in base if _bolt(x)]; b=light.out([b[:3]]+([mesh(bo+[x for x in base if not _bolt(x)][:0],wt,wa,True)[:3]] if bo else []),1.)
            elif name=='injector': b=mesh(solids(injector(p,True)),4,.75,True)
            else: b=mesh(base,wt,wa,True) if base else None
            r['web']=b,((light.one(p,name) or mesh(one,2,1.4)[:3]) if one else None)
        if full: r['full']=(mesh(base,tol/3,.3) if base else None),((web_tube(p,name,16) if tube else mesh(one,tol/4,.4)[:3]) if one else None)
        if save:
            os.makedirs(bdir,exist_ok=True)
            for k,L in (('base',base),('one',one)):
                fn=f'{bdir}/{name}.{k}.brep'
                if L: export_brep(Compound(children=[Solid(s.wrapped) for s in L]),fn)
                elif os.path.exists(fn): os.remove(fn)
    except Exception as e:
        import traceback; r['err']=repr(e)+traceback.format_exc()[-900:]
    r['t']=time.time()-t; r['cpu']=time.process_time()-c0; return r
def build_all(p,names=None,web=True,full=False,save=False,procs=3,bdir=BUILD):
    import multiprocessing as mp
    names=names or list(PARTS); slow=['injector','exhaust-manifold','secondary-tubes','lox-volute','fuel-volute','lox-dome','heat-exchanger','primary-tubes','turbine-manifold','outrigger-gimbal']
    order=sorted(names,key=lambda n:slow.index(n) if n in slow else 99)
    with mp.get_context('fork').Pool(procs) as pool: R={}; [(R.__setitem__(r['id'],r),print('.',r['id'],round(r['t']),'s',flush=True)) for r in pool.imap_unordered(_work,[(n,p,web,full,save,bdir) for n in order])]
    return {n:R[n] for n in names}
REST={'injector','injector-rings-lox','injector-rings-fuel','baffles','lox-inducer','lox-impeller','fuel-inducer','fuel-impeller','shaft','bearing-1-2','bearing-3','turbine-wheel-1','turbine-stator','turbine-wheel-2'}
SHELL={'lox-duct-1','lox-duct-2','fuel-duct-1','fuel-duct-2','fuel-inlet-elbow-1','fuel-inlet-elbow-2','lox-valve-1','lox-valve-2','fuel-valve-1','fuel-valve-2','gas-generator','gg-lines','gg-valve','outrigger-gimbal','outrigger-pump','hypergol-manifold','return-manifold','gimbal','jacket','fuel-manifold','interface-panel','control-valve'}      # inner skins left out of the web model
def split_seen(R,p):
    """web meshes in two groups: what shows from outside, and the rest. Whole CAD faces are kept or moved, judged from 90 directions"""
    import light
    T=[];own=[]
    for n,r in R.items():
        b,o=r['web']
        if b: T.append(b[0][b[2]]); own.append((n,len(b[2])))
        if o:
            for t,q in r['locs']: a=2*math.atan2(q[2],q[3]); c,s=math.cos(a),math.sin(a); T.append((o[0]@np.array([[c,s,0],[-s,c,0],[0,0,1]])+t)[o[2]]); own.append((None,len(o[2])))
    v=light.seen(np.concatenate(T).astype(float)); k=0; core={};rest={}
    pick=lambda b,m:(lambda u,i:(b[0][u],b[1][u],i.reshape(-1,3).astype('u4')))(*np.unique(b[2][m],return_inverse=True))
    vis={}
    for n,c in own:
        if n: vis[n]=v[k:k+c]
        k+=c
    for n,r in R.items():
        b,o=r['web']; L=r.get('locs')
        if n in REST: rest[n]=(b,o,L); continue
        if b and len(b)>3:
            f=np.zeros(b[3].max()+1); np.add.at(f,b[3],vis[n]); m=f[b[3]]>=3; core[n]=(pick(b,m),o,L)
            if n not in SHELL and (~m).any(): rest[n+'+inside']=(pick(b,~m),None,None)
        else: core[n]=(b,o,L)
    if 'heat-exchanger' in core: rest['heat-exchanger+inside']=(light.coils(p),None,None)
    if 'turbine-manifold' in core: b,o,L=core['turbine-manifold']; core['turbine-manifold']=(b,None,None); i=rest.get('turbine-manifold+inside',(None,))[0]; rest['turbine-manifold+inside']=(i,o,L)
    return core,rest
def write_parts(Q,fn):
    g=GLB(); tri={}
    for n,(b,o,L) in Q.items(): i=n.split('+')[0]; tri[n]=(len(b[2]) if b else 0)+(len(o[2])*len(L) if o else 0); g.part(n,b,o,L,PARTS[i][3],dict(id=i,material=PARTS[i][1]))
    g.save(fn); return tri,len(g.g['meshes'])
def write_glb(R,fn,key):
    g=GLB(); tri=0
    for n,r in R.items():
        if key not in r: continue
        b,o=r[key]; tri+=(len(b[2]) if b else 0)+(len(o[2])*len(r['locs']) if o else 0); g.part(n,b,o,r.get('locs'),PARTS[n][3],dict(id=n,material=PARTS[n][1]))
    g.save(fn); return tri
def placed(n,r,bdir=BUILD):
    """solids of a part in engine position, from the saved breps"""
    k=[]; b=f'{bdir}/{n}.base.brep'; o=f'{bdir}/{n}.one.brep'
    if os.path.exists(b): k+=list(import_brep(b).solids())
    if os.path.exists(o):
        Q=list(import_brep(o).solids())
        for t,q in r['locs']:
            L=Pos(t[0]*1000,t[1]*1000,t[2]*1000)*Rot(0,0,math.degrees(2*math.atan2(q[2],q[3]))); k+=[Solid(s.wrapped.Moved(L.wrapped)) for s in Q]
    return k
def export_step_all(R,fn): export_step(Compound(label='F-1',children=[Compound(label=n,children=placed(n,r)) for n,r in R.items()]),fn)
# ---------------------------------------------------------------- flow paths for the page
def paths(p):
    """centre lines in flow order, metres, with the open area at each point where the model or a published size gives it"""
    X=p.tp_x; ci=lambda r:PI*r*r; out=[]
    def put(id,fluid,Q,A,note=''):
        assert len(Q)==len(A),(id,len(Q),len(A)); out.append(dict(id=id,fluid=fluid,note=note,points=[[round(float(c)/1000,5) for c in q] for q in Q],area_m2=[round(float(a)/1e6,6) for a in A]))
    def samp(pts,rad,n): w=path(pts,rad); return [tuple(w@(i/(n-1))) for i in range(n)]
    def spiral(z,r0,off,a0,s,n=9):
        """clockwise seen from +z, from entry angle a0 to the outlet angle (0 for No. 1, 180 deg for No. 2)"""
        t1=0 if s<0 else PI
        while a0<=t1+.1: a0+=2*PI
        q=[]
        for i in range(n): f=i/(n-1); th=a0+(t1-a0)*f; r=r0+(off-r0)*f; q.append((X+r*math.cos(th),r*math.sin(th),z))
        return q
    yv=p.y_valve; zj=p.z_flange+p.t_inj_fl; grow=[.06+.94*i/8 for i in range(9)]
    for s,k in ((-1,'1'),(1,'2')):
        z=p.z_lox_out; R=p.d_imp_lox/2; a0=PI if s<0 else 0; e=lambda r,zz:(X+r*math.cos(a0),r*math.sin(a0),zz)
        Q=[e(4.5*I,p.z_lox_face+6*I),e(4.5*I,p.z_lox_face),e(4.8*I,z+4*I),e(5.2*I,z+1.8*I),e(7.5*I,z+.3*I),e(R,z)]
        A=[ci(p.d_lox_in/2)/2]*2+[(ci(p.d_ind_lox/2)-ci(2.26*I))/2]*2+[2*PI*7.5*I*2.2*I/2,2*PI*R*1.9*I/2]
        Q+=spiral(z,R+1.5*I,p.off_lox,a0,s); A+=[ci(2.75*I)*g for g in grow]
        Q+=samp(_lox_pts(p,s),7.2*I,12); A+=[ci(p.r_lox_duct)]*12
        Q+=[(5*I,s*yv,z),(1*I,s*(yv-1*I),z),(0,s*33*I,z),(0,s*28*I,z),(0,s*20*I,zj+4.6*I),(0,s*15*I,zj+3.2*I),(0,s*14*I,p.z_inj+.2*I)]; A+=[ci(4*I)]*4+[2*ci(3*I)]*3
        put('lox-'+k,'lox',Q,A)
        z=p.z_fuel_out; R=p.d_imp_fuel/2; yi,zi=p.fi(); c,sn=_fi_dir(); L=12.2*I; a0=PI/2*s; e=lambda r,zz:(X+r*math.cos(a0),r*math.sin(a0),zz)
        Q=samp([(X,s*p.y_fuel_in,p.z_fuel_face+6*I),(X,s*(yi+L*c),zi+L*sn),(X,s*yi,zi)],9.5*I,12)+[e(9*I,zi-1.5*I),e(5.2*I,z-6.6*I),e(4.7*I,z-3.4*I),e(5.2*I,z-1.8*I),e(8*I,z-.3*I),e(R,z)]
        A=[ci(p.d_fuel_in/2)]*13+[(ci(p.d_ind_fuel/2)-ci(2.46*I))/2]*3+[2*PI*8*I*2*I/2,2*PI*R*1.6*I/2]
        Q+=spiral(z,R+1.2*I,p.off_fuel,a0,s); A+=[ci(2.45*I)*g for g in grow]
        Q+=samp(_fuel_pts(p,s),5.6*I,18); A+=[ci(p.r_fuel_duct)]*18; v=yv-2.2*I
        Q+=[(0,s*v,z-2*I),(0,s*(v-2*I),z),(0,s*31*I,z),(0,s*p.r_fman,z)]; A+=[ci(3*I)]*3+[2*ci(p.a_fman-.38*I)]
        put('fuel-'+k,'rp1',Q,A)
    W=p.wall()
    def tubeA(z): b,h=p.tube_wh(z); b-=2*p.t_tube; h-=2*p.t_tube; return (PI*b*b/4+b*(h-b))*(1 if z>=p.z_bif else 2)
    zs=[p.z_flange-.9*I]+[z*I for z in (31,25,20,16,12,8,4,0,-4,-8,-12,-17,-22)]+[p.z_bif]+zs_sec(p)[1:]; mid=lambda z,th:((lambda r:(r*math.cos(th),r*math.sin(th),z))(float(W(z))+p.tube_wh(z)[1]/2))
    put('tube-down','rp1',[mid(z,0) for z in zs],[tubeA(z) for z in zs],'one primary tube and the pair it splits into; half the tubes flow down')
    put('tube-up','rp1',[mid(z,2*PI/p.n_tubes) for z in zs[::-1]],[tubeA(z) for z in zs[::-1]],'the neighbour, returning to the injector')
    F,L=_gg_pts(p); x,y,d=p.gg(); zc=33.42*I
    put('gg-fuel','rp1',samp(F,2.6*I,24)+[(x+2*I,y+2.6*I,zc),(x,y,zc-1*I),(x,y,28*I)],[ci(1.125*I)]*27)
    put('gg-lox','lox',samp(L,2.0*I,24)+[(x+1*I,y+1*I,zc),(x,y,zc-1*I),(x,y,28*I)],[ci(.75*I)]*27)
    g=samp([(x,y,27*I),(x,y,p.z_torus),(X-GG_L*d[0],-GG_L*d[1],p.z_torus)],7*I,8); rp=p.d_tpitch/2; an=lambda h:2*PI*rp*h; zw1,zst,zw2=p.zt(); ph=math.atan2(-d[1],-d[0])
    e=lambda r,z,a:(X+r*math.cos(a),r*math.sin(a),z); H=p.hx()
    Q=g+[e(p.r_torus+2*I,p.z_torus,ph)]+[e(p.r_torus,p.z_torus,ph+a) for a in (.5,1.0,1.5)]+[e(rp,z,ph+1.5+.12*i) for i,z in enumerate((zw1+1.6*I,zw1,zst,zw2,zw2-2*I))]
    A=[ci(GG_R)]*8+[ci(2.25*I)]+[2*ci(p.a_torus-.3*I)]*3+[an(p.h_b1),an(p.h_b1),an(p.h_st),an(p.h_b2),an(p.h_b2)]; a=ph+2.0
    for i,(z,xc,r) in enumerate(H): Q.append((xc+.55*r*math.cos(a)*(1-i/9),.55*r*math.sin(a)*(1-i/9),z)); A.append(ci(r-.16*I))
    put('hot-gas','exhaust',Q,A,'area is the whole annulus or duct at each station')
    for nm,s in (('left',-1),('right',1)):
        Q=[(p.hx_x2+p.dx,0,p.hx_z2)]; A=[ci(12*I)]
        for i in range(25): a,zc,rc=p.man(PI*i/24); Q.append((rc*math.cos(PI*i/24),s*rc*math.sin(PI*i/24),zc)); A.append(.80*ci(a-.14*I))
        put('exhaust-wrap-'+nm,'exhaust',Q,A,'left = No. 1 side (-Y); area is the section less about 20% taken by the chamber wall')
    return out
def jacket_fill(p):
    """liquid the cooling jacket holds, m3: tubes (to their ends, 2.1 in above the injector face), return manifold, inlet manifold ring"""
    def area(z,sec): b,h=p.tube_wh(z,sec); b-=2*p.t_tube; h-=2*p.t_tube; return PI*b*b/4+b*(h-b)
    W=p.wall(); v=0
    for z0,z1,n,sec in ((p.z_flange-.9*I,p.z_bif,p.n_tubes,False),(p.z_bif,p.z_tubes_end,2*p.n_tubes,True)):
        z=np.linspace(z0,z1,400); f=[area(q,sec)*math.hypot(1,float(W(q,1))) for q in z]; v+=n*abs(np.trapezoid(f,z))
    ri=float(W(p.z_tubes_end))+.28*I; ro=p.r_out(p.z_tubes_end)-.1*I; return dict(tubes=v/1e9,return_manifold=PI*(ro*ro-ri*ri)*(p.z_tubes_end-p.z_joint-.31*I)/1e9,inlet_ring=2*PI*p.r_fman*PI*(p.a_fman-.38*I)**2/1e9)
def report(R):
    for n,r in R.items():
        if 'err' in r: print('ERR ',n,r['err']); continue
        print(f"{n:20s} {r['t']:5.1f}s n={r['nsol']:4d} {r['vol']/1e6:8.2f} L {r['vol']*1e-9*PARTS[n][2]:7.1f} kg  bb(in) "+' '.join(f'{x/I:6.1f}' for x in r['bb'])+('' if r['valid'] else ' INVALID')+(' NEGVOL' if r['neg'] else ''))
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--web',action='store_true',help='light model only'); ap.add_argument('--only',help='rebuild these parts and reuse the last build of the rest'); ap.add_argument('-j',type=int,default=3); a=ap.parse_args()
    import pickle
    t=time.time(); p=P(); full=not a.web; names=a.only.split(',') if a.only else None; R=build_all(p,names,True,full,True,a.j); report(R); out=HERE+'/out/'; cache=lambda n:f'{BUILD}/{n}.pkl'
    for n,r in R.items():
        if 'err' not in r: pickle.dump(r,open(cache(n),'wb'))
    if names:
        for n in PARTS:
            if n not in R and os.path.exists(cache(n)): R[n]=pickle.load(open(cache(n),'rb'))
        R={n:R[n] for n in PARTS if n in R}
    ok=[r for r in R.values() if 'bb' in r]; print('bbox in',[round(min(r['bb'][i] for r in ok)/I,1) for i in range(3)]+[round(max(r['bb'][i+3] for r in ok)/I,1) for i in range(3)])
    if len(ok)==len(PARTS):
        core,rest=split_seen(R,p); js={}
        for nm,q in (('f1_core',core),('f1_rest',rest),('f1_web',{**core,**rest})):
            tr,nme=write_parts(q,out+nm+'.new'); js[nm]=dict(triangles=sum(tr.values()),meshes=nme,bytes=os.path.getsize(out+nm+'.new'),parts=tr); print(nm,round(js[nm]['bytes']/1e6,3),'MB',js[nm]['triangles'],'triangles drawn,',nme,'meshes')
        wrong=[n for n,r in R.items() for m in [r['web'][0]] if m and any(abs(float(q)*1000-r['bb'][i+k])>40 for k,e in ((0,m[0].min(0)),(3,m[0].max(0))) for i,q in enumerate(e)) and not r['web'][1]]      # light mesh and solid must fill the same box
        if wrong: print('NOT SAVED, light mesh differs from the solid:',wrong)
        else:
            for nm in js: os.replace(out+nm+'.new',out+nm+'.glb')
        print(sorted(js['f1_web']['parts'].items(),key=lambda x:-x[1])); json.dump(js,open(out+'triangles.json','w'),indent=1)
        fp=out+'paths.json'; keep=[q for q in json.load(open(fp)) if q['id']=='drop'] if os.path.exists(fp) else []      # "drop" belongs to ride.py
        json.dump(paths(p)+keep,open(fp+'.tmp','w'),separators=(',',':')); os.replace(fp+'.tmp',fp)
        json.dump({n:{k:r[k] for k in ('vol','nsol','bb','valid','locs','izz','uses','cpu') if k in r} for n,r in R.items()},open(out+'parts.json','w'))
        q={n:round(R[n]['izz']*1e-15*PARTS[n][2],3) for n in ROTOR if 'izz' in R[n]}; print('rotor Izz kg m2',q,round(sum(q.values()),2))
        if full:
            if all('full' in r for r in R.values()): tr,_=write_parts({n:(*r['full'],r.get('locs')) for n,r in R.items()},out+'f1.glb'); print('full',os.path.getsize(out+'f1.glb')/1e6,'MB',sum(tr.values()),'triangles drawn')
            else: print('no f1.glb: some cached parts have no fine mesh, run without --only')
            export_step_all(R,out+'f1.step'); print('step',os.path.getsize(out+'f1.step')/1e6,'MB')
    else: print('not exported: missing',[n for n in PARTS if n not in R or 'bb' not in R[n]])
    print(f'{time.time()-t:.0f}s')
    if any('err' in r for r in R.values()): sys.exit(1)
if __name__=='__main__': main()
