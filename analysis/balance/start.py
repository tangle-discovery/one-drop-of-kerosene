"""F-1 start, lumped: rotor + four liquid lines + gas generator + chamber, integrated in time.
A consistency check on the steady state (time marching, SI units; it shares coefficients with balance.py, so it has to land there) and the source of the page's animation.
The ORDER of events and their rough times are those of NASA's public histories (SP-4206; Biggs, NTRS 20100027316).
Valve strokes here are ASSUMED round numbers, not engine settings. The moments when the fire starts and the fuel valves move are fixed numbers from an
earlier run of this model. What set them off in the real engine is left out on purpose. This engine last flew in 1973. It is history, not an instruction."""
import sys, json, pathlib, math
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[2]; sys.path[:0]=[str(ROOT),str(pathlib.Path(__file__).parent)]
from spec import v, PSI, LBM, HP, IN
import balance as B
psi=PSI; W0=v('rpm')*2*math.pi/60; PA=101325.
rf,ro=808.,1140.
mf0,mo0,gf0,go0=[x*LBM for x in (1636.,3933.,118.,49.)]; auxf,hx=2*LBM,4*LBM
Pc0,Pg0=v('pc_injector')*psi,v('gg_pc')*psi; pif,pio=v('fuel_pin')*psi,v('lox_pin')*psi
Pf0,Po0=v('fuel_pout')*psi,v('lox_pout')*psi; Tq0=v('turb_bhp')*HP/W0; TqF,TqO=v('fuel_bhp')*HP/W0,v('lox_bhp')*HP/W0
RMF,RMO=(Pf0-Pc0)/mf0**2,(Po0-Pc0)/mo0**2; RGF,RGO=(Pf0-Pg0)/gf0**2,(Po0-Pg0)/go0**2
# assumed physical constants (each labelled here)
I_ROT=29.5        # kg m2, computed from the CAD solids (range 20 to 45 with their uncertainty). Not fitted.
T_BREAK=150.      # N m bearing and seal drag, assumed (published hand-turning torque limit 27 N m)
VCH,VGG=1.45,0.06 # m3 chamber and gas generator plus turbine manifold volume, estimated from geometry
LF_,LO_=140.,110. # line inertance L/A, 1/m, estimated from duct lengths and bores
GLY=105*0.0037854*1050   # kg of glycol/water prefill, published 105 gal
def dp(L,Q0,mfrac,n,ref):    # pump pressure rise with the published curve shape, normalised to the published point
    N=n*v('rpm'); Q=mfrac*(B.qf0 if ref=='f' else B.qo0)
    return B.head(L,Q0,Q,N)
hF1,hO1=dp(B.LF,B.QF,1,1,'f'),dp(B.LO,B.QO,1,1,'o')
def tq(q,n,k):  # Euler torque: rises with speed, falls with flow; negative when flow drives the rotor
    return ((1+k)*q*n-k*q*q)+0.25*max(0.,n-q)**2   # last term: disc friction and churning at shut-off, assumed 25 %
TWARM=0.81       # s, gas generator and turbine-manifold warm-up: THE ONE FITTED NUMBER, set so 99 % speed falls at the published 5.2 s
TG=1.0          # s, gas generator valve: assumed, after oxygen flow has begun to turn the pump (order from Biggs)
KE=0.45         # flow part of the ideal head at design point, assumed from impeller geometry
T_IGN,T_LIT,T_FUEL=2.3376,2.4378,2.438   # s: igniter opens, chamber lights, fuel valves move. Fixed moments of this model, not settings of the engine
def ramp(t,t0,d): return min(1.,max(0.,(t-t0)/d)) if t0 is not None else 0.
def run(dt=2e-4,t_end=9.0,t_cut=None,inertia=1.0,twarm=None,tg=None):
    tw=TWARM if twarm is None else twarm
    n=0.;mf=mo=gf=go=0.;Pc=PA;Pg=PA;Tg=300.;gly=GLY; ev={}
    tL,tG=0.15,TG if tg is None else tg; tH=tF=None; dL,dG,dF=0.45,0.20,0.65; rows=[]; k=0; lit=False; ggl=False
    A0=lambda x:max(x,1e-3)
    ev['LOX valves open']=tL; ev['Gas generator valve opens']=tG
    steps=int(t_end/dt)
    for i in range(steps+1):
        t=i*dt
        c=lambda a,d:1-ramp(t,t_cut+a,d) if t_cut is not None else 1.
        yL=ramp(t,tL,dL)*c(.12,.25); yG=ramp(t,tG,dG)*c(0.,.10); yF=ramp(t,tF,dF)*c(.30,.6)
        qf=(mf+gf+auxf*n)/(mf0+gf0+auxf); qo=(mo+go+hx*n)/(mo0+go0+hx)
        Pf=pif+(Pf0-pif)*dp(B.LF,B.QF,qf,n,'f')/hF1; Po=pio+(Po0-pio)*dp(B.LO,B.QO,qo,n,'o')/hO1
        if tH is None and t>T_IGN-1e-9: tH=t; ev['Igniter opens']=t
        if not lit and t>T_LIT-1e-9: lit=True; ev['Chamber lights']=t
        if tF is None and t>T_FUEL-1e-9: tF=t; ev['Fuel valves told to open']=t
        # chamber: burning only once lit; glycol first
        ig=(12*LBM if lit and yL>0 else 0.)     # a small first flow, assumed
        fuel=(mf if gly<=0 else 0.)+ig; wat=mf if gly>0 else 0.
        mr=mo/max(fuel+0.35*wat,1e-6)
        x=max(0.,1-abs(math.log(max(mr,1e-3)/2.4))*(.30 if mr>2.4 else .75))   # c* droop off mixture, assumed shape
        cs=(v('cstar')*.3048)*max(.22,x)*(1-.10*(gly>0)) if lit else 180.
        At=v('area_throat')*IN**2*Pc0/ (v('pc_stag')*psi) * ((v('pc_stag')*psi)/Pc0)
        Pst=Pc*B.K_ST; out=At*max(Pst-PA*(.95 if Pc<2*PA else 0.),0.)/cs
        RT=(3500*8314/22. if lit else 200*8314/32.)
        minj=mo+fuel+wat; vis=minj if lit else 0.35*minj       # unlit LOX partly flashes
        tauc=VCH/(RT)*cs/At
        Pss=max(PA,(vis*cs/At+(PA*.95 if Pc<2*PA else 0))/B.K_ST); Pc+=(Pss-Pc)*(1-math.exp(-dt/max(tauc,1e-3)))
        # gas generator
        mg=gf+go; mrg=go/max(gf,1e-6)
        if not ggl and gf>.5 and go>.2: ggl=True; ev['Gas generator lights']=t
        burn=min(1.,max(0.,(mrg-.08)/.12)) if ggl else 0.   # no oxygen, no gas: kerosene alone gives no power (assumed cut-in mixture)
        Tgs=min(1250.,max(500.,(v('turb_tin')+459.67)/1.8+B.DTDMR/1.8*(mrg-49/118.))) if burn>0 else 300.
        Tg+=(Tgs-Tg)*(1-math.exp(-dt/tw))
        Tn=(v('turb_tin')+459.67)/1.8
        Pgs=max(PA,Pg0*burn*mg/(gf0+go0)*math.sqrt(Tg/Tn)); Pg+=(Pgs-Pg)*(1-math.exp(-dt/.012))
        Pe=max(PA,v('turb_pout')*psi*burn*mg/(gf0+go0)*math.sqrt(Tg/Tn)); pr=max(Pg/Pe,1.)
        av=lambda T,p:T*(1-p**(-.115)); a=av(Tg,pr)/av(Tn,v('gg_pc')/v('turb_pout'))
        u=.189/.236*n/max(math.sqrt(a),1e-3) if a>1e-4 else 2.; u0=.189/.236
        Tt=Tq0*burn*(mg/(gf0+go0))*math.sqrt(max(a,0))*(2-min(u,2.))/(2-u0)
        Tp=TqF*tq(qf,n,KE)+TqO*tq(qo,n,KE)
        dr=T_BREAK*math.tanh(n*300) if n>0 else 0
        if n<=0 and Tt-Tp<T_BREAK: dn=0
        else: dn=(Tt-Tp-dr)/(I_ROT*inertia*W0)
        if n*v('rpm')>700 and 'Rotor passes 700 rpm' not in ev: ev['Rotor passes 700 rpm']=t
        # lines
        def line(m,Pu,Pd,R,L,y):
            if y<=0.001: return 0.
            Re=R*(1+0.12*(1/y**2-1)); acc=(Pu-Pd-Re*m*abs(m))/L; g=2*Re*abs(m)/L
            return max(0.,m+dt*acc/(1+dt*g))
        F_=(B.CF0*Pst*v('area_throat')/psi+B.FEXH*mg/(gf0+go0)-B.AEEFF*14.696) if Pc>8*PA else max(0,(Pst-PA)/psi*v('area_throat')*1.1)
        F_=max(0.,F_)
        if i%int(round(.02/dt))==0:
            rows.append([t,n*v('rpm'),mo,mf,go,gf,Pc/1e5,Pg/1e5,Po/1e5,Pf/1e5,Tg,F_*4.448/1e6,Tt*n*W0/1e6,yL,yG,yF,max(gly,0)/GLY])
        mf=line(mf,Pf,Pc,RMF,LF_,yF);mo=line(mo,Po,Pc,RMO,LO_,yL);gf=line(gf,Pf,Pg,RGF,LF_*6,yG);go=line(go,Po,Pg,RGO,LO_*9,yG)
        if gly>0:
            gly-=mf*dt
            if gly<=0: ev['Glycol gone, RP-1 burning']=t
        n=max(0.,n+dn*dt)
        if F_>.9*v('thrust_sl') and '90 % thrust' not in ev: ev['90 % thrust']=t
        if n>.99 and '99 % speed' not in ev: ev['99 % speed']=t
        if t_cut is not None and t>t_cut and n<.02 and 'Rotor stopped' not in ev: ev['Rotor stopped']=t-t_cut
    return np.array(rows),ev
COL=['t','rpm','lox_kg_s','fuel_kg_s','gg_lox','gg_fuel','pc_bar','pgg_bar','po_bar','pf_bar','tgg_K','thrust_MN','turb_MW','yLOX','yGG','yFUEL','glycol']
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as ex:
        fs=[ex.submit(run),ex.submit(run,1e-4),ex.submit(run,2e-4,13.0,9.0)]; (r,e),(r2,e2),(rc,ec)=[f.result() for f in fs]
    for k,t in e.items(): print(f'{t:6.2f} s  {k}   (half step: {e2.get(k,float("nan")):.2f})')
    L=dict(zip(COL,r[-1])); print({k:round(float(x),2) for k,x in L.items()}); r35=float(np.interp(12.5,rc[:,0],rc[:,1])); print('rpm 3.5 s after cut-off: %.0f (published: stopped)'%r35)
    json.dump(dict(cols=COL,events=e,events_half_step=e2,events_cut=ec,rpm_3p5s_after_cutoff=r35,steady=L,rows=[[float('%.4g'%x) for x in q] for q in rc.tolist()]),open(pathlib.Path(__file__).parent/'start.json','w'),default=float)
