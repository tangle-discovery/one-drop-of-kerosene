"""Tube crown at the throat in CalculiX: own structured CPE8 half ring, coupled heat + stress, elastic then cyclic plastic."""
import subprocess, os, sys, numpy as np, common as C, json
W=os.environ.get('F1_WORK','/tmp/f1work'); os.makedirs(W,exist_ok=True)
def deck(L,nth,nr,plastic,name,scaleU=None,back=150.):
    ro,ri=L['ro'],L['ri']; N={}; n=0; P=[]
    for j in range(2*nth+1):
        for i in range(2*nr+1):
            if i%2 and j%2: continue
            n+=1; th=np.pi*j/(2*nth); r=ri+(ro-ri)*i/(2*nr); N[i,j]=n; P.append((n,r*np.sin(th),r*np.cos(th)))
    o=['*NODE,NSET=NALL']+['%d,%.10e,%.10e,0.'%p for p in P]+['*ELEMENT,TYPE=CPE8,ELSET=EALL']; e=0; face_in=[];face_out=[]
    for j in range(nth):
        for i in range(nr):
            e+=1; a,b=2*i,2*j   # order counter-clockwise in x=r sin, y=r cos: go inner->outer reversed theta
            c=[(a,b),(a,b+2),(a+2,b+2),(a+2,b),(a,b+1),(a+1,b+2),(a+2,b+1),(a+1,b)]
            p=[P[N[q]-1][1:] for q in c[:4]]; ar=sum(p[k][0]*p[(k+1)%4][1]-p[(k+1)%4][0]*p[k][1] for k in range(4))
            if ar>0: ids=[N[q] for q in c]; fin,fout=1,3
            else: ids=[N[q] for q in (c[0],c[3],c[2],c[1],c[7],c[6],c[5],c[4])]; fin,fout=4,2
            o.append('%d,'%e+','.join(map(str,ids)))
            tm=np.pi*(j+.5)/nth
            if i==0: face_in.append((e,fin))
            if i==nr-1: face_out.append((e,fout,tm))
    sym=[N[i,j] for i in range(2*nr+1) for j in (0,2*nth) if (i,j) in N]
    dg=lambda j:180*j/(2*nth); side=[N[2*nr,j] for j in range(2*nth+1) if abs(dg(j)-90)<=8 ]; bk=[N[2*nr,j] for j in range(2*nth+1) if dg(j)>=back]
    st=lambda s,x:['*NSET,NSET='+s]+['%d,'%q for q in x]
    o+=st('SYM',sym)+st('SIDE',side)+st('BACK',bk); X=C.X
    o+=['*MATERIAL,NAME=X750','*ELASTIC']+['%.5e,%.3f,%.2f'%(E,X['nu'],T) for E,T in zip(X['E'],X['T'])]+['*EXPANSION,ZERO=%.1f'%C.T0]+['%.5e,%.2f'%(a,T) for a,T in zip(X['a'],X['Ta'])]+['*CONDUCTIVITY']+['%.4f,%.2f'%(k,T) for k,T in zip(X['k'],X['Ta'])]
    if plastic:
        o+=['*PLASTIC,HARDENING=KINEMATIC']
        for T,sy,su in zip(X['Ty'],X['sy'],X['su']): o+=['%.5e,0.,%.2f'%(sy,T),'%.5e,0.15,%.2f'%(max(su,sy*1.02),T)]
    o+=['*SOLID SECTION,ELSET=EALL,MATERIAL=X750','1.','*INITIAL CONDITIONS,TYPE=TEMPERATURE','NALL,%.1f'%C.T0,'*BOUNDARY','SYM,1,1','SIDE,1,1','BACK,2,2']
    def step(on):
        z=['*STEP,INC=200'+(',NLGEOM=NO' if False else ''),'*UNCOUPLED TEMPERATURE-DISPLACEMENT,STEADY STATE',('.1,1.,1e-5,.25' if plastic else '1.,1.'),'*FILM,OP=NEW']
        z+=['%d,F%d,%.3f,%.4e'%(e,f,L['Tb'] if on else C.T0,L['hc']) for e,f in face_in]
        U=scaleU or L['U']
        if on: z+=['%d,F%d,%.2f,%.4e'%(e,f,L['Taw'],U*np.cos(t)**.5) for e,f,t in face_out if t<np.pi/2]
        z+=['*DLOAD,OP=NEW']+['%d,P%d,%.5e'%(e,f,L['pc'] if on else 0.) for e,f in face_in]+['%d,P%d,%.5e'%(e,f,L['pg'] if on else 0.) for e,f,t in face_out if t<np.pi/2]
        crown=['*NODE PRINT,NSET=NALL,FREQUENCY=1000','NT,U','*EL PRINT,ELSET=EALL,FREQUENCY=1000']
        return z+['*NODE FILE,FREQUENCY=1000','U,NT','*EL FILE,FREQUENCY=1000,POSITION=AVERAGED AT NODES'.replace(',POSITION=AVERAGED AT NODES',''),'S,E'+(',PEEQ' if plastic else ''),'*END STEP']
    for on in ((1,0,1) if plastic else (1,)): o+=step(on)
    open(f'{W}/{name}.inp','w').write('\n'.join(o)+'\n')
    r=subprocess.run(['ccx','-i',name],cwd=W,capture_output=True,text=True)
    if 'Job finished' not in r.stdout: raise RuntimeError(r.stdout[-1500:])
    return frd(f'{W}/{name}.frd')
def frd(fn):
    """minimal ASCII .frd reader: coordinates and list of (label, {node:values})"""
    X={};S=[];cur=None;mode=None
    for l in open(fn):
        if l.startswith('    2C'): mode='n';continue
        if l.startswith('    3C'): mode='e';continue
        if l.startswith(' -4'): cur=(l.split()[1],{});S.append(cur);mode='r';continue
        if l.startswith(' -3'): mode=None;continue
        if l.startswith(' -1') and mode in('n','r'):
            n=int(l[3:13]); v=[float(l[13+12*k:25+12*k]) for k in range((len(l.rstrip('\n'))-13)//12)]
            (X if mode=='n' else cur[1])[n]=v
    return X,S
def vm(s): return (0.5*((s[0]-s[1])**2+(s[1]-s[2])**2+(s[2]-s[0])**2)+3*(s[3]**2+s[4]**2+s[5]**2))**.5
def crown(X,S,L,k=-1):
    lab=lambda n:[s[1] for s in S if s[0]==n][k]; sg,T=lab('STRESS'),lab('NDTEMP'); r={}
    for nm,R in (('outer',L['ro']),('inner',L['ri'])):
        n=min(X,key=lambda q:abs(X[q][0])+abs(X[q][1]-R)); s=sg[n]; r[nm]=dict(T=T[n][0],hoop=s[0]/1e6,axial=s[2]/1e6,vm=vm(s)/1e6)
    # membrane hoop through the crown thickness (nodes on theta=0), trapezoid
    q=sorted([n for n in sg if abs(X[n][0])<1e-9 and X[n][1]>0 and abs(X[n][2])<1e-9],key=lambda n:X[n][1]); y=np.array([X[n][1] for n in q]); h=np.array([sg[n][0] for n in q]); r['membrane_hoop']=float(np.trapezoid(h,y)/(y[-1]-y[0]))/1e6
    r['vm_max']=max(vm(s) for s in sg.values())/1e6; return r
if __name__=='__main__':
    L=C.tube_load(); out={}
    for nth,nr in ((24,2),(48,3),(96,6),(192,8)):
        X,S=deck(L,nth,nr,False,f'te{nth}'); out[f'{nth}x{nr}']=c=crown(X,S,L); print(nth,nr,json.dumps(c,default=float))
    X,S=deck(L,96,6,False,'tb',back=120.); print('back support from 120 deg',crown(X,S,L))
    json.dump(out,open(W+'/tube_ccx.json','w'),default=float)
