"""First-row blade airfoil: extruded crescent, root clamped, spin + shroud pull + tangential gas load. CalculiX C3D20R structured."""
import subprocess, json, numpy as np, common as C, tube_ccx as T
W=T.W
def outline(n):
    s=C.blade_section(); x=C.BW/2*np.sin(np.linspace(-1,1,2*n+1)*np.pi/2)     # stations clustered to the edges; centroid stacked on the radial line y=0
    return x,np.interp(x,s['x'],s['y1'])-s['yc'],np.interp(x,s['x'],s['y2'])-s['yc']
ZF=.35      # compare clear of the clamp (0.35 of span, 19 mm up a 38 mm wide section)
def run(nx,ny,nz,name='blade'):
    b=C.blade_loads(); A=C.A713; x,y1,y2=outline(nx); N={};P=[]
    for i in range(2*nx+1):
        for j in range(2*ny+1):
            for k in range(2*nz+1):
                if (i%2)+(j%2)+(k%2)>1: continue
                N[i,j,k]=len(P)+1; P.append((len(P)+1,x[i],y1[i]+(y2[i]-y1[i])*j/(2*ny),C.RT+C.H*k/(2*nz)))
    o=['*NODE,NSET=NALL']+['%d,%.9e,%.9e,%.9e'%p for p in P]+['*ELEMENT,TYPE=C3D20R,ELSET=EALL'];e=0;tip=[];con=[]
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                e+=1;a,c,d=2*i,2*j,2*k;q=[(a,c,d),(a+2,c,d),(a+2,c+2,d),(a,c+2,d),(a,c,d+2),(a+2,c,d+2),(a+2,c+2,d+2),(a,c+2,d+2),(a+1,c,d),(a+2,c+1,d),(a+1,c+2,d),(a,c+1,d),(a+1,c,d+2),(a+2,c+1,d+2),(a+1,c+2,d+2),(a,c+1,d+2),(a,c,d+1),(a+2,c,d+1),(a+2,c+2,d+1),(a,c+2,d+1)]
                ids=[str(N[z]) for z in q]; o.append('%d,'%e+','.join(ids[:15])+',\n'+','.join(ids[15:]))
                if k==nz-1: tip.append(e)
                if j==0: con.append(e)
    Atip=np.trapezoid(y2[::2]-y1[::2],x[::2]); base=[N[q] for q in N if q[2]==0]; pg=b['F_tan']/(C.BW*C.H)
    o+=['*NSET,NSET=BASE']+['%d,'%n for n in base]+['*MATERIAL,NAME=A','*ELASTIC','%.4e,%.2f'%(A['E'],A['nu']),'*DENSITY','%.1f'%A['rho'],'*SOLID SECTION,ELSET=EALL,MATERIAL=A','*BOUNDARY','BASE,1,3','*STEP','*STATIC','*DLOAD','EALL,CENTRIF,%.6e,0.,0.,0.,1.,0.,0.'%C.OMEGA**2]
    o+=['%d,P2,%.5e'%(q,-b['F_sh']/Atip) for q in tip]+['%d,P3,%.5e'%(q,pg) for q in con]+['*NODE FILE','U','*EL FILE','S','*END STEP']
    open(f'{W}/{name}.inp','w').write('\n'.join(o)+'\n'); q=subprocess.run(['ccx','-i',name],cwd=W,capture_output=True,text=True)
    if 'Job finished' not in q.stdout: raise RuntimeError(q.stdout[-1500:])
    X,S=T.frd(f'{W}/{name}.frd'); sg=[s[1] for s in S if s[0]=='STRESS'][-1]
    lev=[n for n in sg if abs(X[n][2]-(C.RT+.35*C.H))<C.H*.03]; zz=np.unique([round(X[n][2],7) for n in lev]); z0=zz[np.argmin(abs(zz-(C.RT+.35*C.H)))]; lev=[n for n in lev if abs(X[n][2]-z0)<1e-6]
    return dict(z_over_H=(z0-C.RT)/C.H,max_zz=max(sg[n][2] for n in lev)/1e6,min_zz=min(sg[n][2] for n in lev)/1e6,clamp_vm=max(T.vm(sg[n]) for n in base if n in sg)/1e6,elements=e)
def hand(zf=.35):
    b=C.blade_loads(); s=b['sec']; r0=C.RT+zf*C.H; rt=C.RT+C.H; A=s['A']; pull=C.A713['rho']*A*C.OMEGA**2*(rt**2-r0**2)/2+b['F_sh']; Mb=b['F_tan']*(1-zf)**2*C.H/2
    # airfoil centroid line is radial, so spin adds no bending; gas load in +y on the concave face
    return dict(centrifugal=pull/A/1e6,bend_edges=Mb*s['yc']/s['I']/1e6,bend_back=-Mb*s['ytop']/s['I']/1e6,max_zz=(pull/A+Mb*s['yc']/s['I'])/1e6,min_zz=(pull/A-Mb*s['ytop']/s['I'])/1e6)
if __name__=='__main__':
    print('root',hand(0)); print('0.35H',hand())
    for a in ((6,1,10),(10,2,10),(20,3,20)): print(a,run(*a))
