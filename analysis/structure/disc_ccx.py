"""First-stage turbine disc, CalculiX CAX8: spin, blade rim pull, thermal gradient. Structured mesh following PROF."""
import subprocess, os, sys, json, numpy as np, common as C, tube_ccx as T
W=T.W
def run(nr,nz,thermal=True,spin=1.0,name='disc',nb=119):
    rs=[p[0] for p in C.PROF]; r=[]
    for a,b in zip(rs[:-1],rs[1:]): k=max(1,round(nr*(b-a)/(rs[-1]-rs[0]))); r+=list(np.linspace(a,b,k,endpoint=False))
    r.append(rs[-1]); r=np.array(r); R=np.empty(2*len(r)-1); R[::2]=r; R[1::2]=(r[1:]+r[:-1])/2; N={};P=[]
    for i,a in enumerate(R):
        for j in range(2*nz+1):
            if i%2 and j%2: continue
            h=C.hdisc(a); N[i,j]=len(P)+1; P.append((len(P)+1,a,h*(j/(2*nz)-.5)))
    o=['*NODE,NSET=NALL']+['%d,%.9e,%.9e,0.'%p for p in P]+['*ELEMENT,TYPE=CAX8,ELSET=EALL'];e=0;rim=[]
    for i in range(len(r)-1):
        for j in range(nz):
            e+=1;a,b=2*i,2*j;o.append('%d,'%e+','.join(str(N[q]) for q in((a,b),(a+2,b),(a+2,b+2),(a,b+2),(a+1,b),(a+2,b+1),(a+1,b+2),(a,b+1))))
            if i==len(r)-2: rim.append(e)
    M=C.R41; mid=N[0,nz] if (0,nz) in N else N[0,0]
    o+=['*MATERIAL,NAME=R41','*ELASTIC']+['%.5e,%.3f,%.1f'%(E,M['nu'],t) for E,t in zip(M['E'],M['T'])]+['*DENSITY','%.1f'%M['rho'],'*EXPANSION,ZERO=%.1f'%C.T0]+['%.4e,%.1f'%(a,t) for a,t in zip(M['a'],M['Ta'])]
    o+=['*SOLID SECTION,ELSET=EALL,MATERIAL=R41','*INITIAL CONDITIONS,TYPE=TEMPERATURE','NALL,%.1f'%C.T0,'*BOUNDARY','%d,2,2'%mid,'*STEP','*STATIC','*TEMPERATURE']+['%d,%.3f'%(n,C.Tdisc(a) if thermal else 600.) for n,a,z in P]
    b=C.blade_loads(); p=b['rim']*nb*spin**2/(2*np.pi*C.RIM*C.hdisc(C.RIM))
    o+=['*DLOAD','EALL,CENTRIF,%.6e,0.,0.,0.,0.,1.,0.'%((C.OMEGA*spin)**2)]+['%d,P2,%.6e'%(e,-p) for e in rim]+['*NODE FILE','U,NT','*EL FILE','S','*END STEP']
    open(f'{W}/{name}.inp','w').write('\n'.join(o)+'\n'); q=subprocess.run(['ccx','-i',name],cwd=W,capture_output=True,text=True)
    if 'Job finished' not in q.stdout: raise RuntimeError(q.stdout[-1500:])
    X,S=T.frd(f'{W}/{name}.frd'); sg=[s[1] for s in S if s[0]=='STRESS'][-1]; u=[s[1] for s in S if s[0]=='DISP'][-1]
    pick=lambda a,z=0.:min((n for n in sg if abs(X[n][2])<1e-9),key=lambda n:abs(X[n][0]-a)+abs(X[n][1]-z)); n0=pick(C.PROF[0][0]); n1=pick(C.RIM); nw=pick(8.0*C.IN)
    # section-average hoop over nodes on mid-plane weighted by thickness
    ln=sorted([n for n in sg if abs(X[n][2])<1e-9 and abs(X[n][1])<1e-9],key=lambda n:X[n][0]); rr=np.array([X[n][0] for n in ln]); hh=C.hdisc(rr); av=np.trapezoid(np.array([sg[n][2] for n in ln])*hh,rr)/np.trapezoid(hh,rr)
    return dict(bore_hoop=sg[n0][2]/1e6,bore_vm=T.vm(sg[n0])/1e6,web_radial=sg[nw][0]/1e6,web_hoop=sg[nw][2]/1e6,rim_hoop=sg[n1][2]/1e6,avg_hoop=av/1e6,rim_growth_mm=u[n1][0]*1e3,vm_max=max(T.vm(s) for s in sg.values())/1e6,elements=e)
if __name__=='__main__':
    for a,b in ((20,2),(40,4),(80,8),(160,12)): print(a,b,json.dumps(run(a,b),default=float))
    print('no thermal gradient',json.dumps(run(80,8,thermal=False),default=float)); print('109 blades',json.dumps(run(80,8,nb=109),default=float))
