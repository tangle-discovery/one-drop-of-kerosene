"""Hot-gas side unit: double-wall combustor, gored elbow, face head, two-ball valve with actuator, two lines from the +y ducts.
Envelope, joint and line centres from layout.py. Every inside detail here is assumed, drawn to look right in a cut."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *
m=Mod('gasgen',cut='y:-645.2')
from scipy.spatial import ConvexHull
x0,y0=GG['x'],GG['y']; d=GG['d']; ANG=math.degrees(math.atan2(d[1],d[0])); G0=T(x0,y0,0); RL=R('z',ANG); L=G0@RL; ZT=GG['z_top']; ZC=GG['z_valve']; ZJ=Z_TORUS; J=JOINTS['gg-turbine']; XJ=math.hypot(J['p'][0]-x0,J['p'][1]-y0)
RB=GG['bore_r']; RI,RO=101.0,105.0; BR=165.0; ZE=ZJ+BR          # jacket shell radii, bend radius, top of the bend  # assumed
rod=lambda p,q,r,r2=None,seg=0: move(cyl(r,float(np.linalg.norm(V(*q)-V(*p))),r2,seg),at(p,V(*q)-V(*p)))
cp=lambda r,a,z: V(r*math.cos(math.radians(a)),r*math.sin(math.radians(a)),z)      # cylinder coordinates in the local frame (local +x along the outlet)
def cpath(q,step=10):
    o=[cp(*q[0])]
    for a,b in zip(q[:-1],q[1:]):
        n=max(1,int(abs(b[1]-a[1])/step)); o+=[cp(*(V(*a)+(V(*b)-V(*a))*k/n)) for k in range(1,n+1)]
    return o
RADIAL=lambda r,a,z,F=L: F@at(cp(r,a,z),(math.cos(math.radians(a)),math.sin(math.radians(a)),0),(0,0,1))
def wire_between(A,B,dd,F,z,name='lockwire'):
    p=(F@np.array([A[0],A[1],z,1.]))[:3]; q=(F@np.array([B[0],B[1],z,1.]))[:3]; u=q-p; Lw=np.linalg.norm(u); u/=Lw; return p+u*dd*.72,q-u*dd*.72
_w={}
def lw(p,q,r=.55):
    p,q=V(*p),V(*q); l=round(float(np.linalg.norm(q-p)),0); 
    if l<3: return
    _w.setdefault((l,r),[]).append(at((p+q)/2,(q-p),(0,0,1) if abs((q-p)[2])<l*.8 else None))
def boltrow(pre,dd,grip,pts,F,head='12',wire=True,nuts=True,mat='bolt'):
    t=dd*.14; A=[F@T(x,y,0) for x,y in pts]; m.add(pre+'-washer',washer(dd),'stainless',A); m.add(pre+'-bolt',bolt(dd,grip+2*t if nuts else grip+t,head),mat,[a@T(0,0,t) for a in A])
    if nuts: B=[a@T(0,0,-grip)@R('x',180) for a in A]; m.add(pre+'-washer',washer(dd),'stainless',B); m.add(pre+'-nut',nut(dd),mat,[b@T(0,0,t) for b in B])
    if wire:
        for k in range(0,len(pts)-1,2): lw(*wire_between(pts[k],pts[k+1],dd,F,t+dd*.55))
circ=lambda n,r,s=0: [(r*math.cos(math.radians(s+360*k/n)),r*math.sin(math.radians(s+360*k/n))) for k in range(n)]
def holes(pts,r,z0,z1): return Manifold.batch_boolean([cyl(r,z1-z0,seg=12,z=z0).translate((x,y,0)) for x,y in pts],_ADD)
from manifold3d import OpType; _ADD=OpType.Add
# ================================================================ combustor (local frame L, axis z)
NB,RBC,DB=20,144.8,12; TOPB=circ(NB,RBC,0); FR=162.6
# liner: three lapped rings, film slots at every lap, longitudinal ribs between liner and shell
SIDE=[(-60,590),(-140,590)]; SENS=[(-38,592),(-168,592),(118,592),(62,592)]
LR=[(667,616),(622,563),(569,ZE+.2)]
def liner(zu,zl):
    b=rev([(RB,zl),(RB+2.4,zl),(RB+2.4,zu-18),(RB+5.6,zu-13),(RB+5.6,zu),(RB+3.2,zu),(RB+3.2,zu-12.5),(RB,zu-17.5)],96)
    H=[box(9,5,3).translate((RB+3.4,0,zu-15.4)).rotate((0,0,k*10)) for k in range(36)]; return b-Manifold.batch_boolean(H,_ADD)
for k,(a,b) in enumerate(LR):
    m.add('liner-ring',liner(a,b),'hot',L,'inner wall with film slots at the lap'); lo=max(b+7,LR[k+1][0]+2 if k<2 else 0); m.add('spacer-rib',box(RI-RB-2.4,3.2,a-19-lo,.5),'hot',[L@R('z',9+15*q)@T((RI+RB+2.4)/2,0,(a-19+lo)/2) for q in range(24)],'holds the liner off the shell')
m.add('jacket-shell',ring(RO,RI,ZE,ZT-20.3,96)-Manifold.batch_boolean([move(cyl(r_,30,seg=16,z=-15),RADIAL(RO,a,z,np.eye(4))) for r_,Q_ in ((9.3,SIDE),(5.2,SENS)) for a,z in Q_]+[cyl(5,30,seg=10,z=95).rotate((0,90,0)).rotate((0,0,k*30+15)).translate((0,0,640)) for k in range(12)],_ADD),'hot',L,'outer wall')
m.add('seam-bead',bead([cp(RO,-160,z) for z in np.linspace(ZE+4,ZT-24,30)],3),'braze',L)
def hat(r,w,h,t=2.5): return rev([(r,-w),(r+t,-w),(r+t,-w*.55),(r+h,-w*.42),(r+h,w*.42),(r+t,w*.55),(r+t,w),(r,w),(r,w*.45),(r+h-t,w*.3),(r+h-t,-w*.3),(r,-w*.45)],96)
m.add('shell-band',hat(RO,15,9),'hot',[L@T(0,0,z) for z in (545,)]); 
for z in (545-15.5,545+15.5): m.add('band-bead',bead(arc(RO+.6,0,360,z)[:-1],2.2,True),'braze',L)
# ring manifold round the shell top, feeds the jacket
tm=rev([(RO-.2,622),(RO+3,622)]+[(RO+3+17*math.sin(t),640-18*math.cos(t)) for t in np.linspace(.15,PI-.15,12)]+[(RO+3,658),(RO-.2,658),(RO-.2,655)]+[(RO-.2+15*math.sin(t)*1.0,640+15*math.cos(t)) for t in np.linspace(.12,PI-.12,10)]+[(RO-.2,625)],96); m.add('jacket-manifold',tm,'hot',L,'spreads the coolant round the shell')
for z in (621.4,658.6): m.add('manifold-bead',bead(arc(RO+1.6,0,360,z)[:-1],2.6,True),'braze',L)
m.add('top-flange',flange(FR,RI,20.3,NB,RBC,DB+1,1.8,scallop=5).translate((0,0,ZT-20.3)),'machined',L,'carries the head'); m.add('flange-bead',bead(arc(RO+1.5,0,360,ZT-21.5)[:-1],2.8,True),'braze',L)
# ---------------------------------------------------------------- head: gasket, plate, face rings, dome
m.add('head-gasket',gasket(132,RI+2,1.5).translate((0,0,ZT)),'copper',L)
fr=[(9+9.0*k) for k in range(9)]; plate=rev([(0,ZT-9),(RB-.8,ZT-9),(RB-.8,ZT+1.5),(FR-1.8,ZT+1.5),(FR,ZT+3.3),(FR,ZT+17.7),(FR-1.8,ZT+19.5),(0,ZT+19.5)],96)-holes(TOPB,DB/2+.5,ZT,ZT+22)
plate=plate-Manifold.batch_boolean([ring(r+2.2,r-2.2,ZT-10,ZT-2,64) for r in fr]+[cyl(2.4,40,seg=8,z=ZT-5).translate((r*math.cos(t),r*math.sin(t),0)) for i,r in enumerate(fr) for t in np.linspace(0,2*PI,max(4,int(r/6)),endpoint=False) if not 56<r<70],_ADD); m.add('face-plate',plate,'machined',L,'closes the top, carries the copper rings')
for r in fr:
    n=max(6,int(2*PI*r/7)); q=ring(r+3.9,r-3.9,ZT-15,ZT-9.05,max(24,segs(r)))+ring(r+2.1,r-2.1,ZT-9.1,ZT-6,max(24,segs(r))); H=[cyl(.9,20,seg=6,z=-10).rotate((0,s*18,0)).translate((r+s*1.6,0,ZT-12)).rotate((0,0,360*k/n)) for k in range(n) for s in(-1,1)] if r>5 else []
    m.add('face-ring',q-Manifold.batch_boolean(H,_ADD),'copper',L)
m.add('dome-gasket',gasket(132,122,1.2).translate((0,0,ZT+19.5)),'copper',L); ZD=ZT+20.7; ZP=772.7
FO=(-20,80)      # second passage, off the axis, feeds the outer ring of the dome
def hull2(r1,c1,r2,c2,inset=0):
    P=np.array([(c1[0]+(r1-inset)*math.cos(t),c1[1]+(r1-inset)*math.sin(t)) for t in np.linspace(0,2*PI,48,endpoint=False)]+[(c2[0]+(r2-inset)*math.cos(t),c2[1]+(r2-inset)*math.sin(t)) for t in np.linspace(0,2*PI,36,endpoint=False)]); return P[ConvexHull(P).vertices]
PAD=lambda ins=0: hull2(76,(4,-6),50,FO,ins)
def spaced(P,n,s0=0):
    Q=np.vstack([P,P[:1]]); c=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]); s=(np.arange(n)/n+s0)%1*c[-1]; return [(float(np.interp(q,c,Q[:,0])),float(np.interp(q,c,Q[:,1]))) for q in s]
VB=spaced(PAD(11),10,.03)
out=rev([(0,ZD),(FR-1.8,ZD),(FR,ZD+1.8),(FR,ZD+15.5),(FR-1.8,ZD+17.3),(133,ZD+17.3),(129,ZD+20),(125,ZD+32),(113,ZD+44),(94,ZD+51),(0,ZD+51)],96)
rib=extr([(104,ZD+17),(157,ZD+17),(157,ZD+20),(127,ZD+45),(104,ZD+50)],7,z=-3.5).rotate((90,0,0))
bosses=[(18*q+9,s) for q,s in ((11,1),(13,1),(16,1),(2,1),(6,1))]     # local degrees
out=union(out,[rib.rotate((0,0,18*k+9+ANG)) for k in range(20)],extr(PAD(),ZP-ZD-20,z=ZD+20),[move(cyl(13,24,z=-8),RL@at(cp(119,a,ZD+36),cp(1,a,.9))) for a,_ in bosses])
cav=union(rev([(0,ZD-1),(57,ZD-1),(57,ZD+15),(46,ZD+31),(30,ZD+41),(0,ZD+45)],64),cyl(19,90,z=ZD),rev([(71,ZD-1),(118,ZD-1),(118,ZD+15),(110,ZD+26),(80,ZD+29),(71,ZD+23)],80),cyl(25,60,z=ZD+22).translate((*FO,0)),move(holes(TOPB,DB/2+.5,ZD-2,ZD+30),RL),holes(VB,4.6,ZP-14,ZP+5),[move(cyl(5,40,seg=10,z=-22),RL@at(cp(119,a,ZD+36),cp(1,a,.9))) for a,_ in bosses])
m.add('head-dome',out-cav,'cast',G0,'two chambers over the face plate'); m.add('divider-seal',ring(66,62,ZD-1.2,ZD+.2,48),'teflon',L)
boltrow('head',DB,ZD+17.3-(ZT-20.3),TOPB,L@T(0,0,ZD+17.3))
# hex plugs, two sensors and fittings on the dome bosses
hexplug=union(extr(poly(6,9.5),8,z=2),cyl(10.5,2),cyl(5,14,seg=12,z=-13),cyl(6,1.2,seg=16,z=9.8)); DBM=[L@at(cp(119,a,ZD+36),cp(1,a,.9))@T(0,0,16) for a,_ in bosses]; m.add('boss-plug',hexplug,'stainless',[DBM[k] for k in (1,3,4)]); m.add('plug-seal',ring(12,5.1,-1.0,0,16),'copper',DBM)
# ================================================================ elbow: gores, liner, beads, straight leg to the turbine
th=np.radians(np.linspace(180,270,7)); arcp=[V(BR+BR*math.cos(t),0,ZE+BR*math.sin(t)) for t in th]; XE=XJ-19.5
def tubeXZ(ro,ri,ext=0): P=np.array([V(0,0,ZE+60)]+arcp+[V(XE,0,ZJ)]) ; Q=P.copy(); Q[0][2]+=1; Q[-1][0]+=1; m_=64; c=lambda r:[(r*math.cos(2*PI*k/m_),r*math.sin(2*PI*k/m_)) for k in range(m_)]; return (sweep(P,c(ro))-sweep(Q,c(ri))).trim_by_plane((0,0,-1),-ZE-ext)
def gores(s):
    o=[]
    for a in th[1:]:
        n=(-math.sin(a),0,math.cos(a)); n=(math.sin(a)*-1,0,math.cos(a)); off=BR*n[0]+ZE*n[2]; p,q=s.split_by_plane(n,off); lo,hi=(p,q)
        first,rest=(p,q) if p.bounding_box()[5]>q.bounding_box()[5] else (q,p); o.append(first); s=rest
    o.append(s); return o
for k,s in enumerate(gores(tubeXZ(RO,RI))): m.add('elbow-gore' if k<6 else 'outlet-pipe',s,'hot',L,'mitred shell')
for k,s in enumerate(gores(tubeXZ(RB+2.4,RB))): m.add('elbow-liner' if k<6 else 'outlet-liner',s,'hot',L,'inner wall of the bend')
def ringat(t,r,n=60): c=V(BR+BR*math.cos(t),0,ZE+BR*math.sin(t)); u=V(math.cos(t),0,math.sin(t)); return [c+r*(math.cos(q)*u+math.sin(q)*V(0,1,0)) for q in np.linspace(0,2*PI,n,endpoint=False)]
for t in th: m.add('gore-bead',bead(ringat(t,RO+.6),4.2,True),'braze',L,'weld between gores'); [m.add('gore-bead-side',bead([q_+V(-math.sin(t),0,math.cos(t))*s_*4.6-(q_-V(BR+BR*math.cos(t),0,ZE+BR*math.sin(t)))*.007 for q_ in ringat(t,RO+.6)],2.9,True),'tube_inconel',L,'outer runs of the weld, browned') for s_ in (-1,1)]
spr=ring(RI,RB+2.4,-2,2,64)-Manifold.batch_boolean([cyl(2.6,20,seg=8,z=-10).translate(((RI+RB+2.4)/2,0,0)).rotate((0,0,k*20)) for k in range(18)],_ADD)
m.add('spacer-ring',spr,'hot',[L@at(V(BR+BR*math.cos(t),0,ZE+BR*math.sin(t)),(-math.sin(t),0,math.cos(t))) for t in (th[:-1]+th[1:])/2]+[L@at((x,0,ZJ),(1,0,0)) for x in (205,265,325)],'holds the liner off the shell')
F=L@at((XJ,0,ZJ),(1,0,0),(0,0,1)); m.add('outlet-flange',flange(J['r'],RI-1,18,J['n'],J['rb'],J['db']+1,1.6).translate((0,0,-19.5)),'machined',F,'joins the turbine'); m.add('outlet-gasket',gasket(105,RB+5,1.5).translate((0,0,-1.5)),'copper',F)
m.add('bellmouth-lip',rev([(RB,-34),(RB+2.4,-34),(RB+3,-20),(RI-1.2,-9),(RI-1.2,-1.6),(RB+4,-1.6),(RB+1,-12),(RB,-22)],80),'hot',F,'flared end of the liner'); m.add('flange-bead',bead(arc(RO+1.5,0,360,-20.6)[:-1],2.8,True),'braze',F)
TT=18.0; OB=circ(J['n'],J['rb'],0); boltrow('outlet',J['db'],19.5+TT,OB,F@T(0,0,-19.5)@R('x',180)@T(0,0,0))
if __name__=='__main__' and os.environ.get('STEP')=='1': m.save()

# ================================================================ two-ball valve (frame G0: global directions, origin on the combustor axis)
OA=V(25.4,0,ZC); OB_=V(25.4,78,ZC); rA,bA,rB,bB=28.5,19.0,40.0,28.6; XF=GG_FUEL_LINE[-1][0]-x0-2.4; ZL=GG_LOX_LINE[-1][2]-15   # ball centres and radii  # assumed
H=Manifold.batch_hull; bl=lambda c,r,n=40: ball(r,n).translate(tuple(c)); zb=ZP+1.5
m.add('valve-gasket',(extr(PAD(2),1.5,z=ZP)-cyl(22,9,z=ZP-2)-cyl(28,9,z=ZP-2).translate((*FO,0))-holes(VB,5.4,ZP-3,ZP+5)),'copper',G0)
wx=lambda x,yc,zc,r,w: rod((x-w/2,yc,zc),(x+w/2,yc,zc),r,seg=48); wy=lambda y,xc,zc,r,w: rod((xc,y-w/2,zc),(xc,y+w/2,zc),r,seg=48)
body=union(extr(PAD(.0),14,z=zb),H([bl(OA,45),cyl(40,2,z=zb+12).translate((14,-2,0))]),H([bl(OB_,54),cyl(46,2,z=zb+12).translate((-6,79,0))]),H([bl((-18,79,ZC-8),36),cyl(38,2,z=zb+12).translate((-14,80,0))]),H([bl(OA,38),bl(OB_,40)]),
 rod((25.4,78,ZC),(XF-14,78,ZC),38.5),rod((25.4,0,ZC),(25.4,0,ZL-8),29.5),rod((25.4,-20,ZC),(25.4,-60,ZC),30),rod((25.4,100,ZC),(25.4,133,ZC),33),
 wy(-13,25.4,ZC,50,6),wy(13,25.4,ZC,50,6),wx(58,78,ZC,54,6),wx(76,78,ZC,51,6),wx(94,78,ZC,49,6),wx(2,78,ZC,58,6),extr([(30,zb+10),(74,zb+10),(XF-16,ZC-36),(XF-16,ZC-20),(30,ZC-20)],7).rotate((90,0,0)).translate((0,81.5,0)),extr([(-20,ZC),(-20,ZC+30),(8,ZC+58),(25,ZL-12),(25,ZC)],6).rotate((90,0,0)).translate((0,3,0)),extr([(26,ZC),(26,ZL-12),(43,ZC+52),(70,ZC+26),(70,ZC)],6).rotate((90,0,0)).translate((0,3,0)),
 move(cyl(13,20,z=40),at(OB_,(-.45,.25,.8))),move(cyl(11,18,z=40),at(OB_,(.55,.35,.75))),move(cyl(10,18,z=36),at(OA,(-.75,-.35,.45))),move(cyl(10,18,z=36),at(OA,(.8,-.5,.25))))
body=body.trim_by_plane((0,0,1),zb); fi=at((XF,78,ZC),(-1,0,0)); li=at((25.4,0,ZL),(0,0,-1)); bn=at((25.4,-62,ZC),(0,1,0)); ec=at((25.4,133,ZC),(0,-1,0))
body=union(body,move(cyl(51,13,seg=64),fi),move(cyl(40,12,seg=56),li),move(cyl(44,11,seg=56),bn),move(cyl(37,9,seg=48),ec))
FB,LB,BB,EB=circ(8,43.5,22.5),circ(8,33,22.5),circ(8,37.5,22.5),circ(6,29,0)
cv=union(bl(OA,29.6),cyl(29.7,67,z=-33.5).translate(tuple(OA)),bl(OB_,41),rod(OB_-V(42,0,0),OB_+V(42,0,0),41.2),cyl(bA,120,z=ZC).translate((25.4,0,0)),rod(OA-V(0,0,30),(13,0,ZC-52),bA),bl((13,0,ZC-52),bA,40),rod((13,0,ZC-52),(0,0,ZP-1),bA),rod(OB_,(XF+3,78,ZC),bB),rod((-20,78,ZC),(8,78,ZC),30),bl((-20,79,ZC),30),cyl(26,ZC-ZP+2,z=ZP-1).translate((*FO,0)),
 rod((25.4,-64,ZC),(25.4,135,ZC),10.6),rod((25.4,-64,ZC),(25.4,-36,ZC),17),rod((25.4,122,ZC),(25.4,135,ZC),17),holes(VB,5.6,ZP,ZP+18),move(holes(FB,4.6,-1,14),fi),move(holes(LB,4.1,-1,13),li),move(holes(BB,4.1,-1,12),bn),move(holes(EB,3,-1,16),ec))
# spot faces so that nuts and heads sit flat
cv=union(cv,holes(VB,11.5,zb+14,zb+30),move(holes(FB,9.4,13,24),fi),move(holes(LB,8.6,12,22),li),move(holes(BB,8.4,11,19),bn))
m.add('valve-body',body-cv,'cast',G0,'casting round both balls')
boltrow('valve',10,14,VB,G0@T(0,0,zb+14),nuts=False)
FA=G0@at(OA,(0,0,-1),(1,0,0)); FBx=G0@at(OB_,(-1,0,0),(0,0,1))
def ballpart(r,b,F,ys):
    s=ball(r,56)-cyl(b,r*3,z=-r*1.5,seg=48); Q=np.linalg.inv(F)@G0
    for a,e in ys: s=s-move(box(8.2,e-a,17,.3),Q@T(25.4,(a+e)/2,ZC))
    return s
m.add('valve-ball',ballpart(rA,bA,FA,[(-31,-22),(22,31)]),'ground',FA,'turns to close the first passage'); m.add('valve-ball',ballpart(rB,bB,FBx,[(36,46),(110,120)]),'ground',FBx,'turns to close the second passage')
def seat(r,b,ro): z=math.sqrt(r*r-(b+4)**2); return [('ball-seat',rev([(b+.5,z-5),(ro,z-5),(ro,z+6),(b+.5,z+6)],48)-ball(r+.05,56),'teflon'),('seat-carrier',rev([(b+.2,z+6.1),(ro,z+6.1),(ro,z+12),(b+4,z+12),(b+.2,z+10)],48),'stainless')]
for r,b,ro,F_ in ((rA,bA,29.6,FA),(rB,bB,41.0,FBx)): m.group(seat(r,b,ro),[F_,F_@R('x',180)],job='seals on the ball')
stem=lambda a,b,ta=0,tb=0: union(rod((25.4,a+(8 if ta else 0),ZC),(25.4,b-(8 if tb else 0),ZC),10.4),*[box(8,9.5,16.6,.3).translate((25.4,y,ZC)) for q,y in ((ta,a+4.6),(tb,b-4.6)) if q])
m.add('drive-stem',stem(-126,-22.2,0,1),'ground',G0,'turns the first ball'); m.add('link-stem',stem(22.2,46,1,1),'ground',G0,'couples the two balls'); m.add('end-stem',stem(110,132,1,0),'ground',G0,'carries the far ball')
for y in (-38.5,-43,-47.5): m.add('stem-seal',ring(16.9,10.45,-2,2,32),'teflon',G0@at((25.4,y,ZC),(0,1,0)))
m.add('stem-bushing',ring(16.9,10.45,-6,6,32)-ring(12,10,-1,1,32),'bronze',[G0@at((25.4,-56,ZC),(0,1,0)),G0@at((25.4,128,ZC),(0,1,0))])
m.add('end-cover',flange(37,0.1,8,6,29,6.6,1.2)+cyl(14,12,seg=6)+cyl(20,10,19),'machined',G0@at((25.4,134.2,ZC),(0,1,0))); m.add('cover-gasket',ring(36,17.5,0,1.2,40)-holes(EB,3.3,-1,3),'copper',G0@at((25.4,133,ZC),(0,1,0))); boltrow('cover',6,18,EB,G0@at((25.4,142.2,ZC),(0,1,0)),nuts=False)
VBM=[at(OB_,(-.45,.25,.8))@T(0,0,60),at(OB_,(.55,.35,.75))@T(0,0,58),at(OA,(-.75,-.35,.45))@T(0,0,54),at(OA,(.8,-.5,.25))@T(0,0,54)]
plug2=union(extr(poly(6,8),7,z=1.6),cyl(8.8,1.7),cyl(4.4,1.2,seg=12,z=8.4)); m.add('valve-plug',plug2,'stainless',[G0@M for M in VBM])
# ================================================================ actuator: cylinder across the stem, piston one side, spring the other
ZA=ZC+28; YA=-98.0; AX=lambda x,s=1: G0@at((x,YA,ZA),(s,0,0),(0,0,1)); sq=slab(70,70,9); TR=[(sx*27,sy*27) for sx in(-1,1) for sy in(-1,1)]
hs=union(box(51,46,ZA+31-(ZC-31),5).translate((25.4,YA,(ZA+ZC)/2)),*[move(extr(sq,8),at((x,YA,ZA),(1,0,0),(0,0,1))) for x in(-2,45)],rod((25.4,-74,ZC),(25.4,-63,ZC),44),box(51,46,3,1).translate((25.4,YA,ZC-10)),box(51,46,3,1).translate((25.4,YA,ZC-22)))
hs=hs-union(box(39,38,ZA+22-(ZC-25),4).translate((25.4,YA-3,(ZA+ZC)/2-2)),rod((-9,YA,ZA),(60,YA,ZA),12.4),rod((25.4,-140,ZC),(25.4,-60,ZC),10.7),rod((25.4,-140,ZC),(25.4,-108,ZC),17),move(holes(TR,3.6,-9,60),at((0,YA,ZA),(1,0,0),(0,0,1))),move(holes(BB,4.1,-1,14),at((25.4,-62,ZC),(0,-1,0))))
m.add('drive-housing',hs,'cast',G0,'holds the gear and the rack'); boltrow('housing',8,22,BB,G0@at((25.4,-74,ZC),(0,-1,0))); m.add('mount-shim',ring(43,17.6,0,1,48)-holes(BB,4.3,-1,3),'stainless',G0@at((25.4,-63,ZC),(0,1,0)))
GN=16; mod=36/GN; gt=[(rr*math.cos(2*PI*(k+f)/GN),rr*math.sin(2*PI*(k+f)/GN)) for k in range(GN) for f,rr in ((-.27,15.4),(-.13,20),(.13,20),(.27,15.4))]; m.add('drive-gear',(extr(gt,20)+cyl(14,25))-cyl(10.45,40,z=-2)-box(5,5,60).translate((10.4,0,0)),'steel',G0@at((25.4,-90,ZC),(0,-1,0),(0,0,1)),'turns the stem'); m.add('gear-key',box(4.8,4.6,18,.4),'steel',G0@at((25.4,-100,ZC),(0,-1,0),(0,0,1))@T(10.4,0,0))
pit=PI*mod; rr0=ZC+18-ZA; rk=(cyl(12,121,seg=32,z=-37).rotate((0,90,0))).trim_by_plane((0,0,1),rr0+2.7)+Manifold.batch_boolean([extr([(-pit*.36,2.8),(-pit*.14,-2.0),(pit*.14,-2.0),(pit*.36,2.8)],17,z=-8.5).rotate((90,0,0)).translate((25.4+(k+.5)*pit,0,rr0)) for k in range(-5,5)],_ADD)
rk=union(rk,rod((-37,0,0),(-27,0,0),11.9),rod((62,0,0),(84,0,0),8)); m.add('piston-rack',rk,'ground',G0@T(0,YA,ZA),'slides, turns the gear')
m.add('piston',rev([(12.1,0),(25.6,0),(26.3,1),(26.3,3),(23,3),(23,6),(26.3,6),(26.3,9),(23,9),(23,12),(26.3,12),(26.3,14),(25.6,15),(12.1,15)],56),'aluminium',AX(65)); m.add('piston-ring',ring(26.55,23.1,.1,2.9,56),'teflon',[AX(68),AX(74)])
cap=lambda dome: union(extr(sq,11),cyl(26.5,4,z=-4,seg=56),*([rev([(0,10),(24,10),(20,17),(9,20),(0,20)],40)] if dome else [cyl(14,17,seg=6),cyl(22,14,20)]))-holes(TR,3.6,-9,60)-cyl(23,7,z=-6)
m.add('cylinder-barrel',ring(31,26.7,0,43.9,56)+ring(33,30,18,24,56),'machined',AX(53.1)); m.add('cylinder-barrel',ring(31,26.7,0,84.9,56)+ring(33,30,18,24,56)+ring(33,30,60,66,56),'machined',AX(-2.1,-1)); m.add('barrel-seal',ring(26.7,24.8,.2,2.6,40),'rubber',[AX(90),AX(-80,-1)])
m.add('cylinder-end-cap',cap(0),'machined',AX(97)); m.add('spring-end-cap',cap(1),'cast',AX(-87,-1))
def rods(xa,xb,s):
    l=abs(xb-xa); m.add('tie-rod',cyl(3.45,l+16,seg=12,z=-8),'stainless',[AX(xa,s)@T(a,b,0) for a,b in TR])
    for x,q in ((xa,-s),(xb,s)): m.add('tie-rod-washer',washer(7),'stainless',[AX(x,q)@T(a,b,0) for a,b in TR]); m.add('tie-rod-nut',nut(7)-cyl(3.46,12,seg=12,z=-1),'bolt',[AX(x,q)@T(a,b,1) for a,b in TR])
rods(45,108,1); rods(6,-98,-1)
def coil(r,w,h,n): t=np.linspace(0,n*2*PI,int(n*20)+1); return sweep(np.stack([r*np.cos(t),r*np.sin(t),w+(h-2*w)*np.clip((t-2)/(n*2*PI-4),0,1)],1),[(w*math.cos(q),w*math.sin(q)) for q in np.arange(8)*PI/4])
m.add('return-spring',coil(20,2.7,44,6.5),'steel',AX(-41,-1),'pushes the piston back'); m.add('spring-seat',rev([(0,0),(25,0),(25,3),(16.5,3),(16.5,10),(0,10)],40),'machined',AX(-37.2,-1))
m.add('gear-cover',extr(slab(ZA+31-(ZC-31),51,6),6),'machined',G0@at((25.4,YA-23,(ZA+ZC)/2),(0,-1,0),(0,0,1)))
CB=[(y,sx*20.5) for sx in(-1,1) for y in(-38,-13,13,38)]; boltrow('gear-cover',5,10,CB,G0@at((25.4,YA-29,(ZA+ZC)/2),(0,-1,0),(0,0,1)),head='cap',nuts=False)
# position switch box on the cover, dial and plug
SF=G0@at((25.4,YA-29.1,ZC-2),(0,-1,0),(1,0,0)); m.add('switch-box',box(40,46,22,3,True)-box(33,39,30,2,True).translate((0,0,3)),'painted_grey',SF,'tells the panel where the balls stand'); m.add('switch-lid',box(41,47,3.5,1.2,True),'aluminium',SF@T(0,0,22.2)); m.add('switch-lid-screw',bolt(3.5,9,'pan',8),'bolt',[SF@T(a,b,25.7) for a in(-16,16) for b in(-19,0,19)])
m.add('switch-block',box(13,22,9,.8,True),'ceramic',[SF@T(s*8,-4,3.05) for s in(-1,1)]); m.add('dial-plate',cyl(11,1.2,seg=40)+Manifold.batch_boolean([box(2.4,.7,.5).translate((9,0,1.3)).rotate((0,0,k*18)) for k in range(11)],_ADD),'plate',SF@T(0,2,25.75)); m.add('dial-pointer',extr([(-3,-2.5),(8.5,-.5),(8.5,.5),(-3,2.5)],1.2)+cyl(3,3,seg=12),'red',SF@T(0,2,27.2)@R('z',35))
PF=G0@at((25.4,YA-40.1,ZC-25),(0,0,-1),(1,0,0)); m.add('receptacle',extr(slab(22,20,2),2.5)+cyl(8.6,9,seg=24),'connector',PF); m.add('receptacle-screw',bolt(2.5,2.5,'pan',8),'bolt',[PF@T(a,b,2.5) for a in(-8.8,8.8) for b in(-7.6,7.6)]); m.group(plug(9,30),PF@T(0,0,5))
if __name__=='__main__' and os.environ.get('STEP')=='2': m.save()

# ================================================================ side bosses with capped plugs, sensors, leads, shelf of plugs
bs=union(rev([(9.4,-2.8),(21,-2.8),(21,3),(18,9),(18,20),(9.4,20)],32),extr(poly(6,19.5),7,z=13)-cyl(9.4,30,seg=24)); SM=[RADIAL(RO,a,z) for a,z in SIDE]; m.add('side-boss',bs,'machined',SM,'welded to the shell'); m.add('boss-bead',bead(arc(20.6,0,360,2.2,n=25)[:-1],2.4,True),'braze',SM)
m.add('side-plug',union(cyl(9.2,25,seg=24,z=-3.8),extr(poly(6,15),9,z=21.6),cyl(16,1.5,z=20.1),cyl(8,14,seg=20,z=30)),'stainless',SM); kn=extr([(r_*math.cos(2*PI*i/36),r_*math.sin(2*PI*i/36)) for i in range(36) for r_ in [13.2 if i%2 else 12.3]],15); m.add('plug-cap',(kn+rev([(0,14),(12,14),(10,17),(0,17)],36)+ring(4.5,2,17,20,16))-cyl(8.2,13.5,z=-1),'aluminium',[M@T(0,0,31.2) for M in SM])
def ringcable(p,q,sag,r=.8,n=14): p,q=V(*p),V(*q); t=np.linspace(0,1,n)[:,None]; return sweep(p+(q-p)*t+V(*sag)*(4*t*(1-t)),[(r*math.cos(k*PI/3),r*math.sin(k*PI/3)) for k in range(6)])
LUG=RADIAL(RO,0,0,np.eye(4)); 
for a,z in SIDE:
    s_=1 if a>-100 else -1; m.add('cap-lanyard',ringcable(cp(RO+50,a,z),cp(RO+7,a+s_*10,z-22),V(*cp(20,a+s_*20,0))+V(0,0,-6)),'braid',L); m.add('lanyard-lug',box(3,8,12,.8).translate((0,0,5))-cyl(1.6,9,seg=10,z=-4).rotate((0,90,0)).translate((0,0,7)),'stainless',RADIAL(RO,a+s_*10,z-22)@T(1.5,0,0))
SS=[RADIAL(RO,a,z) for a,z in SENS]; m.add('sensor-boss',rev([(5.3,-1.5),(13,-1.5),(13,4),(11,9),(5.3,9)],28),'machined',SS); m.add('boss-bead',bead(arc(13,0,360,.8,n=19)[:-1],1.8,True),'braze',SS); m.add('sensor-seal',ring(9.5,5.3,9,10,20),'copper',SS)
m.add('sensor-body',union(cyl(5.1,13,seg=16,z=-3),extr(poly(6,9.6),8,z=10.05),cyl(7,17,seg=20,z=18),ring(8,6,22,24,20),ring(8,6,28,30,20),cyl(5,6,seg=16,z=35)),'stainless',SS,'reads the shell')
SH=[139,153,167,181]; sec=lambda r0_,r1_,a0,a1,h,z,H=(): (rev([(r0_,0),(r1_,0),(r1_,h),(r0_,h)],96,a1-a0).rotate((0,0,a0)).translate((0,0,z)))
shelf=union(sec(131,171,131,189,3,634),sec(168,171,131,189,14,634),*[box(4,22,46,.8).translate((165.0,0,657)).rotate((0,0,a)) for a in(137,160,183)])-Manifold.batch_boolean([cyl(7.2,12,seg=20,z=630).translate(tuple(cp(150,a,0))) for a in SH],_ADD)
m.add('plug-shelf',shelf,'aluminium',L,'holds the four sensor plugs'); m.add('shelf-screw',bolt(6,9,'pan'),'bolt',[RADIAL(167.2,a,z) for a in(137,160,183) for z in(676,)])
for a in SH: PM=L@at(cp(150,a,633.8),(0,0,-1),cp(1,a,0)); m.add('shelf-jam-nut',extr(poly(6,10.5),3.5)-cyl(6.9,9,seg=20,z=-2),'connector',L@T(*cp(150,a,637.2))); m.add('shelf-receptacle',ring(6.8,3,-14,1.5,20)+ring(9,3,0,2,24),'connector',PM); m.group(plug(7.2,22),PM@T(0,0,2.2))
ZQ=633.8-24.5
LEAD=[[(147,-38,592),(158,-38,592),(150,-47,572),(127,-62,567),(127,-160,567),(150,-179,575),(150,-179,ZQ)],[(147,-168,592),(158,-168,592),(164,-180,585),(150,-193,580),(150,-193,ZQ)],[(147,118,592),(158,118,592),(158,128,582),(150,139,582),(150,139,ZQ)],[(147,62,592),(158,62,592),(150,72,572),(127,85,567),(127,140,567),(150,153,575),(150,153,ZQ)]]
for q in LEAD: m.group([(n_.replace('hose','lead'),s_,t_) for n_,s_,t_ in hose(cpath(q),3.0,10)],L)
for a in (-75,-110,-150,100,125): m.group([(n_.replace('clamp','lead-clip'),s_,t_) for n_,s_,t_ in pclamp(3.05,8,9,3)],L@at(cp(127,a,567),cp(1,a+90,0),(0,0,-1)))
# ================================================================ data plates (60 x 26) riveted on stand-offs
def plate_on(M,seed,w=62,h=26):
    m.group(dataplate(w,h,1.2,seed),M@T(0,0,5)); m.add('plate-standoff',cyl(2.6,5+w*w/8/110*.5 if 0 else 5,seg=12),'stainless',[M@T(a*(w/2-4),b*(h/2-4),0) for a in(-1,1) for b in(-1,1)])
UPV=lambda a: V(-math.sin(math.radians(a)),math.cos(math.radians(a)),0)
MP=L@at(cp(RO+4.6,-99,592),cp(1,-99,0),UPV(-99)); plate_on(MP,3); m.add('plate-foot',box(9,20,5.6,.6).translate((0,0,-2.7))-move(cyl(RO,200,z=-100,seg=96),np.linalg.inv(MP)@L@T(0,0,592)),'hot',[MP@T(a*27,0,0) for a in(-1,1)][:0] or MP@T(0,0,0))
# ================================================================ quilted half-shells on the outlet leg, straps, lacing
def quilt(ri_,ro_,x0_,x1_,a0,a1,nx,na,amp=1.6,per=(13,9)):
    xs=np.linspace(x0_,x1_,nx); o=[]
    for t in np.linspace(a0,a1,na):
        c,s=math.cos(math.radians(t)),math.sin(math.radians(t)); arcL=math.radians(t)*ro_
        u=(xs/per[0]+arcL/per[0]); w=(xs/per[0]-arcL/per[0]); h=amp*np.sqrt(np.abs(np.sin(PI*u)*np.sin(PI*w))); h[0]=h[-1]=0
        o.append([(x,(ro_+q)*c,(ro_+q)*s) for x,q in zip(xs,h)]+[(x,ri_*c,ri_*s) for x in xs[::-1]])
    return loft(o)
XA,XB=194,312; Fz=L@T(0,0,ZJ)
for a0,a1 in ((1.0,179.0),(181.0,359.0)): m.add('quilt-half-shell',quilt(RO+.8,RO+11,XA+7,XB-7,a0,a1,46,92),'foil',Fz,'keeps the heat in')
for x in (XA,XB-7): m.add('quilt-end-binding',move(ring(RO+12.4,RO+.8,0,7,80),at((x,0,0),(1,0,0))),'cloth',Fz)
sbx=lambda x: Fz@at((x,0,0),(1,0,0),(0,-1,0))
for x in (XA+25,(XA+XB)/2,XB-25): m.add('quilt-strap',ring(RO+13.9,RO+13.0,-7,7,80),'stainless',sbx(x)); m.add('strap-buckle',union(box(4,24,17,1).translate((RO+16,0,0)),cyl(3,21,seg=12,z=-10.5).translate((RO+19,-7,0))),'stainless',sbx(x)@R('z',20)); m.add('strap-screw',bolt(5,3,'cap'),'bolt',sbx(x)@R('z',20)@at((RO+18,6,0),(1,0,0)))
hk=cyl(3.2,1.2,seg=14)+cyl(1.4,5,seg=10)+cyl(3,1.2,seg=14,z=4.4)
hkx=[x for x in np.linspace(XA+12,XB-12,9)]; HP=[]
for sd in (-1,1):
    row=[]
    for i,x in enumerate(hkx):
        for up in (1,-1): M=at((x,sd*(RO+11.6)*math.cos(.085),up*(RO+11.6)*math.sin(.085)),(0,sd,0),(0,0,1)); HP.append(Fz@M); row.append((x,sd*(RO+15),up*(RO+11.6)*math.sin(.085)))
    z_=[row[0]]; 
    for i in range(1,len(hkx)): z_+=[row[2*i+(i%2)]]
    y_=[row[1]]+[row[2*i+((i+1)%2)] for i in range(1,len(hkx))]
    for w_,dy in ((z_,0),(y_,1.4)): m.add('quilt-lacing',sweep(np.array(w_)+V(0,sd*dy,0),[(.7*math.cos(k*PI/3),.7*math.sin(k*PI/3)) for k in range(6)]),'stainless',Fz)
m.add('lacing-hook',hk,'stainless',HP)
# ================================================================ support band on the outlet, two adjustable braces up to the top flange
XS=333.0; SB=L@at((XS,0,ZJ),(1,0,0),(0,0,1)); bnd=ring(RO+6,RO+.2,-11,11,80); ear=union(*[box(16,7,22,1).translate((RO+13,s_*6.5,0)) for s_ in(-1,1)]); ears=union(ear.rotate((0,0,90)),ear.rotate((0,0,-90))); slit=union(box(60,6,40).translate((0,RO,0)).rotate((0,0,0)) if 0 else box(6,60,40).translate((0,RO+10,0)),box(6,60,40).translate((0,-RO-10,0)))
cl=Manifold(); TB=[]
for s_ in (-1,1):
    for q in (-1,1): cl+=extr([(RO-8,-9),(RO+18,-9),(RO+31,-4),(RO+31,4),(RO+18,9),(RO-8,9)],4,z=-2).rotate((90,0,0)).translate((0,s_*50+q*7,0))
cl=cl-cyl(RO+3,60,z=-30,seg=80)
band=(bnd+ears+cl)-slit-Manifold.batch_boolean([move(cyl(4.2,60,seg=12,z=-30),at((0,s_*(RO+13),0),(1,0,0))) for s_ in(-1,1)]+[cyl(4.1,30,seg=12,z=-15).rotate((90,0,0)).translate((RO+25,s_*50,0)) for s_ in(-1,1)],_ADD)
m.add('support-band',band.trim_by_plane((1,0,0),0),'machined',SB,'carries the braces'); m.add('support-band',band.trim_by_plane((-1,0,0),0),'machined',SB)
for s_ in (-1,1): boltrow('band',8,20,[(0,0)],SB@at((10,s_*(RO+13),0),(1,0,0)),wire=False,head='hex')
for a in (18,-18):
    lug=union(box(12,34,18,1.2).translate((FR+5.4,0,ZT-11)),*[extr([(FR-1,ZT-12),(FR+11,ZT-12),(FR+11,640),(FR+7,636),(FR+1,636),(FR-1,640)],4,z=-2).rotate((90,0,0)).translate((0,q*7,0)) for q in(-1,1)])-cyl(4.1,40,seg=12,z=-20).rotate((90,0,0)).translate((FR+5,0,645)); m.add('brace-lug',lug,'machined',L@R('z',a))
    pt=L@R('z',a)@V(FR+5,0,645,1); pb=SB@V(RO+25,50*(1 if a>0 else -1)*1.0,0,1); 
    ybs=[(SB@V(RO+25,s_*50,0,1))[:3] for s_ in(-1,1)]; pb=min(ybs,key=lambda q: np.linalg.norm(q-pt[:3])); pt=pt[:3]; u=pb-pt; ln=float(np.linalg.norm(u)); hd=(L@V(0,1,0,0))[:3]; BM=at(pt,u,hd)
    eye=lambda: (cyl(10.5,9,seg=28,z=-4.5)-cyl(4.1,20,seg=16,z=-9)).rotate((0,90,0))
    m.add('rod-end',union(eye(),cyl(6.5,20,5.2,seg=16,z=8)),'steel',[BM,BM@T(0,0,ln)@R('x',180)]); m.add('brace-rod',cyl(5,ln/2-24-26,seg=16,z=28),'steel',[BM,BM@T(0,0,ln)@R('x',180)]); m.add('brace-turnbuckle',(extr(poly(6,10.5),56)^rev([(0,0),(9,0),(11,3),(11,53),(9,56),(0,56)],24))-cyl(5.02,80,seg=16,z=-5)-cyl(2,40,seg=10,z=-20).rotate((90,0,0)).translate((0,0,28)),'stainless',BM@T(0,0,ln/2-28)); m.add('brace-jam-nut',extr(poly(6,9.3),6)-cyl(5.02,20,seg=16,z=-5),'bolt',[BM@T(0,0,ln/2-34.6),BM@T(0,0,ln/2+28.6),BM@T(0,0,28.2),BM@T(0,0,ln-34.2)])
    for c_,v_ in ((pt,(L@R('z',a)@V(0,1,0,0))[:3]),(pb,hd)): PN=at(c_,v_); m.add('clevis-pin',cyl(3.95,28,seg=16,z=-12)+cyl(6.5,3,seg=20,z=-15),'ground',PN); m.add('pin-washer',ring(7,4.1,9.4,10.6,18),'stainless',PN); m.add('split-pin',union(cyl(1.1,15,seg=8,z=-7.5).rotate((0,90,0)),torus(2.4,1.0,14,8).rotate((90,0,0)).translate((-9.4,0,0)),cyl(.8,6,seg=6).rotate((0,120,25)).translate((7,0,0))),'stainless',PN@T(0,0,12.8))
# ================================================================ drain under the bend, clipped below the outlet, red cap
td=math.radians(247.5); dd_=V(math.cos(td),0,math.sin(td)); pd=V(BR,0,ZE)+dd_*(BR+RO); DM=L@at(pd,dd_)
m.add('drain-boss',rev([(4.6,-6),(16,-6),(16,3),(12,10),(4.6,10)],28)-move(ball(1),T(0,0,-50)),'machined',DM); m.add('boss-bead',bead(arc(16,0,360,.6,n=23)[:-1],2.0,True),'braze',DM); m.add('drain-union',(extr(poly(6,11),7,z=10.05)+cyl(7,16,seg=20,z=10.05))-cyl(4,40,seg=12),'stainless',DM); m.group(bnut(6),DM@T(0,0,39)@R('x',180))
e0=pd+dd_*38; DP=[e0,e0+dd_*14,V(60,-30,205),V(150,-62,212),V(338,-62,222),V(338,-100,232)]; m.add('drain-tube',pipe(DP,6,4.4,20),'stainless',L); qe=V(338,-62,222)
HB=L@at((XS-40,-62,219.6),(1,0,0),(0,0,1)); m.group(pclamp(6.05,11,16,5),HB); m.add('drain-hanger',extr([(12,0),(16.5,0),(16.5,14),(12,14)],12,z=-6) if 0 else box(3,14,40,.6).translate((0,0,20)),'aluminium',L@T(XS-40,-57.4,236))
m.add('red-cap',rev([(0,0),(9,0),(9,16),(7,18),(0,18)],24)-cyl(6.1,12,z=-1)+ring(10.4,8.8,2,4,24),'red',L@at(V(338,-100,232)-V(0,-1,.263)/1.034*6,(0,-1,.263)))
# red tag on a wire from the first boss cap
tg=cp(RO+58,-62,560); TGM=L@at(cp(RO+56,-62,556),cp(1,-62,0),(0,0,1)); m.add('safety-tag',extr(slab(72,34,4),1.4,[(31,0,3)])+Manifold.batch_boolean([box(3,w_,.5).translate((x_,o_,1.6)) for x_,w_,o_ in ((18,24,0),(10,18,-2),(3,26,0),(-5,14,3),(-12,22,0),(-20,20,-1))],_ADD),'red',TGM@T(-38,0,0)); m.add('tag-eyelet',ring(4.6,2.6,-.4,1.9,18),'stainless',TGM@T(-7,0,0)); m.add('tag-wire',ringcable(cp(RO+50,-60,586),cp(RO+57,-62,548),cp(6,-55,0),.7),'stainless',L); m.add('tag-wire',ringcable(cp(RO+50,-60,586),cp(RO+55.5,-62,548),cp(-6,-55,0),.7),'stainless',L)
if __name__=='__main__' and os.environ.get('STEP')=='3': [m.add('lockwire',lockwire((-l/2,0,0),(l/2,0,0),r),'stainless',[M@R('y',-90) for M in A]) for (l,r),A in _w.items()]; m.save()

# ================================================================ the two lines from the +y ducts (global coordinates)
FP=[V(*q) for q in GG_FUEL_LINE]; LP=[V(*q) for q in GG_LOX_LINE]; yf=y0+78.0
FP[4][1]=FP[5][1]=FP[6][1]=yf; FP[6][0]=x0+XF+1.5; LP[5]=V(x0+25.4,y0,LP[5][2]); LP[6]=V(x0+25.4,y0,ZL+1.5)     # last legs moved by up to 26 mm to meet the valve
RIG=[]
def line(nm,pts,ro,ri,br,joints,bels,Rf,rb_,nb,db_,sleeves,first,last):
    P=bend(pts,br,8); S=length(P); C=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); pt=lambda q: np.array([np.interp(q,C,P[:,k]) for k in range(3)])
    def sub(a,b): return np.vstack([pt(a)[None],P[(C>a+.5)&(C<b-.5)],pt(b)[None]])
    def seg(a,b,o,i): Q=sub(a,b); W=Q.copy(); u=Q[0]-Q[1]; v=Q[-1]-Q[-2]; W[0]=W[0]+u/np.linalg.norm(u); W[-1]=W[-1]+v/np.linalg.norm(v); return sweep(Q,o)-sweep(W,i)
    near=lambda q: float(C[0]+min(((np.linalg.norm(pt(s_)-V(*q)),s_) for s_ in np.linspace(0,S,500)))[1]); fr=lambda q: along(P,q)[0]
    t=11.0; js=[near(q) if not np.isscalar(q) else q for q in joints]; bs_=[near(q) for q in bels]; bl_=88.0
    cuts=sorted([(first,first)]+[(j-.75,j+.75) for j in js]+[(b-bl_/2,b+bl_/2) for b in bs_]+[(S-last,S)]); 
    for (a0,a),(b,b1) in zip(cuts[:-1],cuts[1:]): m.add(nm+'-pipe',seg(a,b,ro,ri),'stainless',None,'one length of the line')
    fl=flange(Rf,ro+.05,t,nb,rb_,db_+1,1.4,scallop=3); ends=[(q-.75,-1) for q in js]+[(q+.75,1) for q in js]+[(S,-1)]
    m.add(nm+'-flange',fl,'machined',[fr(max(q,.01))@(R('x',180) if s_<0 else T()) for q,s_ in ends]); m.add('line-weld',bead(arc(ro+1.2,0,360,t+.8)[:-1],2.5,True),'braze',[fr(max(q,.01))@(R('x',180) if s_<0 else T()) for q,s_ in ends])
    m.add(nm+'-gasket',gasket(rb_-db_*.6,ri+.5,1.5),'copper',[fr(q)@T(0,0,-.75) for q in js]+[fr(S)])
    for q in js: boltrow(nm+'-joint',db_,2*t+1.5,circ(nb,rb_,180/nb),fr(q)@T(0,0,t+.75))
    for b in bs_:
        B=fr(b-bl_/2); n_=8; m.add('line-bellows',bellows(ri,ro-ri+6.5,8.0,n_,1.1),'stainless',B@T(0,0,12),'lets the line move'); cf=flange(ro+17,ri,5,3,ro+10,6.4,1)+ring(ro+3.4,ri+.0,4.8,12,48); m.add('bellows-cuff',cf+ring(ro+3.4,ro+.05,-12,.2,48),'machined',[B,B@T(0,0,bl_)@R('x',180)])
        m.add('bellows-liner',ring(ri-.4,ri-1.6,6,bl_-14,48),'stainless',B); A=[B@T(x,y,0) for x,y in circ(3,ro+10)]; m.add('limit-rod',cyl(3,bl_+22,seg=10,z=-11),'stainless',A); m.add('limit-rod-nut',nut(6)-cyl(3.02,9,seg=10,z=-1),'bolt',[a@M for a in A for M in (T(0,0,5.1),R('x',180),T(0,0,bl_-5.1)@R('x',180),T(0,0,bl_))])
        for z_ in (-12.5,bl_+12.5): m.add('line-weld',bead(arc(ro+1.2,0,360,0)[:-1],2.2,True),'braze',B@T(0,0,z_))
    for q,w_ in sleeves:
        c_=near(q); Q=sub(c_-w_/2,c_+w_/2); k=int(w_/5); Q=np.stack([np.linspace(Q[0][j],Q[-1][j],k) for j in range(3)],1); m_=40; o_=[((ro+4.6+.55*(-1)**j)*math.cos(2*PI*j/m_),(ro+4.6+.55*(-1)**j)*math.sin(2*PI*j/m_)) for j in range(m_)]
        m.add('line-sleeve',sweep(Q,o_,twist=w_/(ro*9)*360)-sweep(np.stack([Q[0]-(Q[1]-Q[0])*.2,Q[-1]+(Q[1]-Q[0])*.2]),ro+.1),'braid',None,'woven jacket'); M=fr(c_-w_/2); m.add('sleeve-collar',ring(ro+7.4,ro+.1,-3,13,48)+ring(ro+8.6,ro+5,2,4.5,48)+ring(ro+8.6,ro+5,7,9.5,48),'stainless',[M,M@T(0,0,w_)@R('x',180)])
    return P,S,near,fr
YB=[560,300,-10,-215]        # y of the brackets that tie the two lines together
FL=line('wide-line',FP,R_GG_FUEL,28.6,70,[38,(838.2,430,1089.7),(838.2,-330,1089.7)],[(838.2,205,1089.7),(723.9,1054.1,850)],52,43.5,8,8,[((838.2,95,1089.7),130),((838.2,-125,1089.7),110)],3,0)
LL=line('narrow-line',LP,R_GG_LOX,19,62,[(594.4,946,1110),(721.4,400,1153.2),(721.4,-300,1153.2)],[(721.4,185,1153.2)],41,33,8,7,[((721.4,90,1153.2),120),((721.4,-110,1153.2),120)],3,0)
for P_,r_ in ((FL,R_GG_FUEL),(LL,R_GG_LOX)): w_=13 if r_>30 else 6; m.add('line-root',rev([(r_+.05,0),(r_+w_,0),(r_+w_,3),(r_+4,12),(r_+.05,12)],48),'machined',P_[3](3.5),'spreads the load into the duct'); m.add('line-weld',bead(arc(r_+w_-1,0,360,0)[:-1],2.6,True),'braze',P_[3](3.9))
boltrow('wide-end',8,11+1.5+13,FB,G0@at((XF+12.5,78,ZC),(1,0,0))); boltrow('narrow-end',7,11+1.5+12,LB,G0@at((25.4,0,ZL+12.5),(0,0,1)))
# tie brackets: a loop clamp on each line, a bar between, a block for the small tubes riding on the bar
uL=V(116.8,0,-63.5); DL=float(np.linalg.norm(uL)); uL/=DL; nL=V(-uL[2],0,uL[0]); 
def lowclamp(r,w,e,d_,extra):
    q=pclamp(r,w,e,d_); t=max(1.0,r*.07); c=max(1.5,r*.14); ro=r+c+t; g=t+.4; q[2]=('clamp-screw',move(bolt(d_,2*g+d_*1.1+extra),at((ro+e*.55,g+extra+.05,0),(0,1,0))),'bolt'); return q,ro+e*.55,g
cL,eL,gL=lowclamp(R_GG_LOX+.05,20,22,7,3.2); cF,eF,gF=lowclamp(R_GG_FUEL+.05,22,22,7,3.2); hb=max(gL,gF)
tubes=[-24,-8,8,24]; mid=(eL+DL-eF)/2                      # four small tubes between the lines
for y in YB:
    BL=np.eye(4); BL[:3,0]=uL; BL[:3,1]=nL; BL[:3,2]=np.cross(uL,nL); BL[:3,3]=(721.4,y,1153.2); BFu=BL@T(DL,0,0)@R('y',180); m.group(cL,BL); m.group(cF,BFu)
    bar=move(extr(slab(DL-eF-eL+22,22,4),3),at((mid,gF+.05,0),(0,1,0),(1,0,0)))-move(cyl(3.7,30,seg=12,z=-9),at((eL,0,0),(0,1,0)))-move(cyl(3.7,30,seg=12,z=-9),at((DL-eF,0,0),(0,1,0))); m.add('line-tie-bar',bar+box(DL-eF-eL-16,7,2.5,.5).translate((mid,gF-3.4,9)),'aluminium',BL,'ties the two lines together')
KP=[(5.1,),(5.1,)]
CBK=[]
tz=gF+3.1+9.0; TX=[mid+q for q in (-19.5,-6.5,6.5,19.5)]; rt=5.0      # 10 mm tubes
tp=lambda i,y,dz=0,dx=0: V(721.4,y,1153.2)+uL*(TX[i]+dx)+nL*(tz+dz)
if TX:
    b=box(56,15.6,16,1.0); H_=Manifold.batch_boolean([cyl(rt+1.1,40,z=-20,seg=18).translate((q,0,0)) for q in (-19.5,-6.5,6.5,19.5)]+[move(cyl(2.1,40,seg=10,z=-20),at((q,0,0),(0,1,0))) for q in (-13,0,13)],_ADD); b=b-H_
    MB=[]
    for y in YB: BL=np.eye(4); BL[:3,0]=uL; BL[:3,1]=nL; BL[:3,2]=np.cross(uL,nL); BL[:3,3]=(721.4,y,1153.2); MB.append(BL@T(mid,tz,0))
    m.add('tube-block-upper',b.trim_by_plane((0,1,0),.2),'aluminium',MB,'holds four small tubes'); m.add('tube-block-lower',b.trim_by_plane((0,-1,0),.2),'aluminium',MB); m.add('tube-grommet',ring(rt+1.1,rt,-9.5,9.5,18),'rubber',[M@T(q,0,0) for M in MB for q in (-19.5,-6.5,6.5,19.5)]); m.add('tube-block-screw',bolt(4,17,'cap'),'bolt',[M@at((q,7.85,0),(0,1,0)) for M in MB for q in (-13,0,13)])
g2l=lambda *q: V(x0+q[0],y0+q[1],q[2])
fit_=bnut(rt)
def tube(pts,r=rt,rb=24,e0=True,e1=True,mat='stainless',kind='small-tube'):
    m.add(kind,pipe(pts,r,0 if r<5 else r-1.0,rb),mat); P=[V(*q) for q in pts]
    for e,a,b in ((e0,P[0],P[1]),(e1,P[-1],P[-2])):
        if e: m.group(bnut(r),at(a,a-b))
    W=bend(pts,rb); S_=length(W); q_=max(4,r*.6)
    for f in ((S_*.5-2*q_,S_*.5+2*q_) if S_<400 else (95,S_-95)): m.add('colour-band',ring(r+.5,r+.02,-q_,q_,16),'boot',along(W,f)[0])
    return W
Y0=610.0
def dom(i): a=bosses[i][0]; return RL[:3,:3]@cp(119,a,ZD+36),RL[:3,:3]@(cp(1,a,.9)/math.sqrt(1.81))
fd=(extr(poly(6,10),7,z=.05)+cyl(7,15,seg=18,z=.05))-cyl(3.4,40,seg=12,z=-3); 
for i in (0,2): m.add('dome-union',fd+cyl(5,12,seg=12,z=-11.9)-cyl(3.4,60,seg=12,z=-20),'stainless',DBM[i])
q0,u0=dom(0); q2,u2=dom(2); st=16+15+rt*2.9
tube([tp(3,Y0),tp(3,-400),g2l(148,-52,1090),g2l(148,-52,q2[2]+44),g2l(*(q2+u2*(st+16))),g2l(*(q2+u2*st))])
tube([tp(0,Y0),tp(0,-420),g2l(118,-64,1118),g2l(-134,-64,985),g2l(-134,-86,q0[2]+40),g2l(*(q0+u0*(st+18))),g2l(*(q0+u0*st))])
# two lines to the actuator: head port on top of the end cap, vent port on the spring end
prt=(extr(poly(6,8.6),6)+cyl(6.2,14,seg=16))-cyl(3.4,40,seg=10,z=-2); pr=V(102.5,YA,ZA+35.1); ps=V(-93.5,YA,ZA+35.1); m.add('port-union',prt,'stainless',[G0@T(*pr),G0@T(*ps)])
tube([tp(2,Y0),tp(2,-410),g2l(102.5,YA,1125),g2l(*(pr+V(0,0,14+rt*2.9)))]); tube([tp(1,Y0),tp(1,-430),g2l(72,YA-14,1100),g2l(-93.5,YA-14,1000),g2l(-93.5,YA,960),g2l(*(ps+V(0,0,14+rt*2.9)))])
m.add('tube-end-cap',extr(poly(6,rt*1.7),12,z=rt*2.95)+cyl(4,3,seg=12,z=rt*2.95+11.5),'stainless',[at(tp(i,Y0),(0,1,0)) for i in range(4)])
def foot_clip(c_,r,u,dist,ax):
    q,e_,g_=lowclamp(r,11 if r<7 else 14,13,5,3.0); M=at(c_,ax,u); m.group([(n_.replace('clamp','tube-clip'),a_,b_) for n_,a_,b_ in q],M); x_=e_-6; sl=dist-x_
    if sl>8: m.add('tube-post',union(box(sl,3,12,.6).translate((x_+sl/2,g_+1.55,0)),box(3,22,18,.6).translate((dist-1.2,g_+1.55,0)))-move(cyl(2.7,20,seg=10,z=-9),at((e_,0,0),(0,1,0))),'hot',M,'holds the tube off the shell')
def stay(p_,rp,q_,rq,ax,dd_=5):
    p_,q_=V(*p_),V(*q_); D_=float(np.linalg.norm(q_-p_)); M=at(p_,ax,q_-p_); a_,ea,ga=lowclamp(rp,13,17,dd_,3.2); b_,eb,gb=lowclamp(rq,11,14,dd_,3.2); m.group([(n_.replace('clamp','stay-clamp'),x_,y_) for n_,x_,y_ in a_],M); m.group([(n_.replace('clamp','tube-clip'),x_,y_) for n_,x_,y_ in b_],M@T(D_,0,0)@R('y',180))
    g_=max(ga,gb); mi=(ea+D_-eb)/2; m.add('stay-bar',move(extr(slab(D_-ea-eb+15,14,4),3),at((mi,g_+.05,0),(0,1,0),(1,0,0)))-move(cyl(2.7,30,seg=10,z=-9),at((ea,0,0),(0,1,0)))-move(cyl(2.7,30,seg=10,z=-9),at((D_-eb,0,0),(0,1,0))),'aluminium',M,'braces the tube to the line')
# jacket feed: two 16 mm tubes from the ring manifold to the outlet leg, two 12 mm tubes round the shell
rj=8.0
for sg in (-1,1):
    a=sg*98; pa=cp(RO+19.5,a,640); ua=cp(1,a,0); JM=L@at(pa,ua); m.add('jacket-union',rev([(rj-2,-3),(14,-3),(14,2),(11,8),(rj-2,8)],24)+extr(poly(6,14),7,z=8)-cyl(rj-2,40,seg=16,z=-9),'machined',JM); e=pa+ua*(15+rj*2.9); X1=355-6
    pb=V(178,sg*(RO+34),ZJ+42) ; pe=V(178,sg*(RO+1),ZJ+30); ue=V(0,math.cos(math.radians(16))*sg,math.sin(math.radians(16))); pe=V(178,0,ZJ)+ue*(RO+.5); m.add('outlet-union',rev([(rj-2,-3),(14,-3),(14,2),(11,8),(rj-2,8)],24)+extr(poly(6,14),7,z=8)-cyl(rj-2,40,seg=16,z=-9),'machined',L@at(pe,ue)); f=pe+ue*(15+rj*2.9)
    pts=[e,e+ua*18,V(18*1.0,sg*168,520) if 0 else V(e[0]+6,sg*182,560),V(110,sg*182,430),f+ue*20,f]; Q=[(L@V(*q,1))[:3] for q in pts]; tube(Q,rj,34)
    PJ=bend(Q,34); lp=[(np.linalg.inv(L)@V(*q_,1))[:3] for q_ in PJ]; dn=np.concatenate([np.linspace(0,1,9)[:,None]*(b_-a_)+a_ for a_,b_ in zip(lp[:-1],lp[1:])]); ix=min(range(len(dn)//5,len(dn)*4//5),key=lambda k_: abs(math.hypot(dn[k_][0]-BR,dn[k_][2]-ZE)-BR)); c_=dn[ix]; tn=dn[ix+3]-dn[ix-3]; foot_clip((L@V(*c_,1))[:3],rj+.05,(L@V(0,-sg,0,0))[:3],abs(c_[1])-RO,(L@V(*tn,0))[:3])
# bypass tube loops: from the side of the head plate down to the sensor side, clipped to the band
for a,b,z1 in ((28,75,520),(-22,-30,520),(205,232,560)):
    p1=cp(RO+19.5,a,640); u1=cp(1,a,0); m.add('manifold-tap',(rev([(3.4,-3),(10,-3),(10,2),(8,6),(3.4,6)],20)+extr(poly(6,9.5),6,z=6))-cyl(3.4,30,seg=10,z=-9),'machined',[L@at(p1,u1),L@at(cp(RO,b,z1),cp(1,b,0))]); e=RO+19.5+12+rt*2.9; g=RO+12+rt*2.9
    q=[(e,a,640),(e+17,a,640),(e+17,a+(b-a)*.3,(640+z1)/2),(e+4,b,z1),(g+10,b,z1),(g,b,z1)]; W=tube([(L@V(*w_,1))[:3] for w_ in cpath(q)],rt,18); M=along(W,length(W)*.62)[0]; c_=(np.linalg.inv(L)@M[:,3])[:3]; rr_=math.hypot(c_[0],c_[1]); foot_clip(M[:3,3],rt+.05,(L@V(-c_[0]/rr_,-c_[1]/rr_,0,0))[:3],rr_-RO,M[:3,2])
# moulded boots on the plugs, lead from the switch box
def boot(r,Lb,rc): # elbow boot: cuff over the plug, bend, ribbed nose
    P=bend([(0,0,0),(0,0,Lb*.70),(Lb*.62,0,Lb)],r*1.3,12); b=sweep(P,r,np.linspace(1,rc/r*1.35,len(P))); return union(b,ring(r*1.12,r*.6,0,r*.45,28),*[move(torus(rc*1.36,rc*.36,18,8),at(P[-1]+(P[-2]-P[-1])/np.linalg.norm(P[-2]-P[-1])*k,P[-1]-P[-2])) for k in (2,6,10)]),P
PS=union([q_[1] for q_ in plug(9,30)]).translate((0,0,5)); bt,BP=boot(11.6,50,3.6); PB=PF@T(0,0,14.8)@R('z',200); ue_=(BP[-1]-BP[-2])/np.linalg.norm(BP[-1]-BP[-2]); lead_in=move(cyl(3.75,24,seg=16,z=-14.2),at(BP[-1],ue_))+move(cyl(5.1,10,seg=16,z=-15.2),at(BP[-1],ue_))
m.add('plug-boot',bt-move(PS,np.linalg.inv(PB)@PF)-lead_in,'boot',PB,'keeps water out of the plug'); e=(PB@V(*(BP[-1]-ue_*15),1))[:3]; ub=(PB@V(*ue_,0))[:3]
m.group([(n_.replace('hose','switch-lead'),s_,t_) for n_,s_,t_ in hose([e,e+ub*34,g2l(-70,-150,ZC-66),g2l(-128,-104,ZC-50),g2l(-140,-60,ZC-20),g2l(-150,10,ZC+30)],3.6,22)])
sb=rev([(3.2,37),(3.2,31.8),(4.25,31.8),(4.25,24.3),(2,24.3),(2,8.0),(10,8),(10.2,9),(10.2,11.5),(9.4,12),(9.4,21),(6.6,27),(6.6,28.5),(7.2,29),(7.2,30.5),(6,31),(6,32.5),(6.6,33),(6.6,34.5),(5.4,37)],24)-union([q_[1] for q_ in plug(7.2,22)]); m.add('plug-boot',sb,'boot',[L@at(cp(150,a,633.8),(0,0,-1),cp(1,a,0))@T(0,0,2.2) for a in SH])
m.add('sensor-boot',rev([(7.05,31),(9,31),(9.4,32),(9.4,34),(8.6,35),(8.2,41),(7,43),(7,44.5),(6,45),(6,48),(4.3,48),(4.3,41.2),(5.05,41.2),(5.05,35.05),(7.05,35.05)],24),'boot',SS)
# stays from the two uprights to the small tubes
NL=lambda z: g2l(25.4,0,z)
for z in (992,1052): stay(NL(z),R_GG_LOX+.05,g2l(102.5,YA,z),rt+.05,(0,0,1))
for z in (1012,1066): stay(NL(z),R_GG_LOX+.05,g2l(148,-52,z),rt+.05,(0,0,1))
# two props from the narrow line down to the ring manifold of the chamber
man_=torus(FMAN['r'],FMAN['a']+.4,120,40).translate((0,0,FMAN['z']))
for y in (18,-238):
    ra=FMAN['r']+53; xf=math.sqrt(ra*ra-y*y); ft=V(xf,y,FMAN['z']+53.6); top=V(721.4,y,1153.2); u=(ft-top)/np.linalg.norm(ft-top); q,e_,g_=lowclamp(R_GG_LOX+.05,18,22,7,3.2); M=at(top,(0,1,0),u); m.group([(n_.replace('clamp','prop-clamp'),a_,b_) for n_,a_,b_ in q],M); D_=float(np.linalg.norm(ft-top)); nf=V(xf/ra*.7071,y/ra*.7071,.7071)
    prop=union(box(26,4,18,.6).translate((e_+3,g_+2.1,0)),rod((e_+13,g_+2.1,0),(e_+30,g_*.5,0),6.5,8),rod((e_+28,g_*.5,0),(D_-26,0,0),8),rod((D_-28,0,0),(D_-14,0,0),8,6.5))-move(cyl(3.7,30,seg=12,z=-9),at((e_,0,0),(0,1,0)))
    wf=(M@V(D_-14.5,0,0,1))[:3]; FM=at(ft,nf); m.add('prop-ball',move(ball(9,24),T(D_-14.5,0,0))-prop,'ground',M); m.add('line-prop',prop,'steel',M,'carries the lines on the ring manifold')
    m.add('prop-foot',move(cyl(22,22,seg=32,z=-16),FM)+move(cyl(14,18,seg=28,z=-14),at(wf,-u))-man_-ball(9.05,24).translate(tuple(wf))-move(cyl(9.3,30,10.5,20),at(wf,-u)),'machined',None,'stands on the ring manifold'); boltrow('prop-foot',5,8,circ(4,18,45),FM@T(0,0,6),nuts=False,wire=False)
# data plates strapped to the lines, one on the spring barrel
def pipe_plate(c_,ax,r,dr,seed):
    c_,dr,ax=V(*c_),V(*dr),V(*ax); dr=dr-ax*(dr@ax); dr/=np.linalg.norm(dr); M=at(c_+dr*(r+3.4),dr,ax); plate_on(M,seed); m.add('plate-foot',box(62,24,8,.8).translate((0,0,-4))-move(cyl(r+.95,200,seg=48,z=-100),np.linalg.inv(M)@at(c_,ax)),'aluminium',M); m.add('plate-strap',ring(r+.9,r+.04,-4,4,48),'stainless',[at(c_+ax*q_,ax) for q_ in (-22,22)])
pipe_plate((FP[4][0],yf,970),(0,0,1),R_GG_FUEL,(.766,-.643,0),11); pipe_plate((838.2,-425,1089.7),(0,-1,0),R_GG_FUEL,(.8,0,.35),13); pipe_plate((721.4,-395,1153.2),(0,-1,0),R_GG_LOX,(.3,0,.95),14)
plate_on(G0@at((-44,YA-29.6,ZA),(0,-1,0),(1,0,0)),5)
if __name__=='__main__': [m.add('lockwire',lockwire((-l/2,0,0),(l/2,0,0),r),'stainless',[M@R('y',-90) for M in A]) for (l,r),A in _w.items()]; m.save()
