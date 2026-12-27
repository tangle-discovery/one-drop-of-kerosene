"""What kind of clock could break four F-1 oxygen-pump vanes within 2.8 s of the same moment of a run?
A question about the record of an engine that flew in 1967. Nothing here is advice. Run: python clock.py (one process, seconds).
Every input is published (P), measured (M), computed (C) or assumed (A); see IN below, which is written to result.json.
Corrected after our reviewer attacked it: two new clocks, a fairer price for hindsight, a zero-width resonance, and a test of what sets the size of the jolt."""
import json, os, math
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); rng=np.random.default_rng(110)
T4=np.array([110.2,110.5,107.7,109.0]); W=float(np.ptp(T4)); SD=float(T4.std(ddof=1)); MEAN=float(T4.mean())
IN={}
def inp(k,v,kind,src): IN[k]=dict(value=v,kind=kind,source=src); return v
MPR='MPR-SAT-V-66-1, Saturn V Quarterly Progress Report, printed 30, https://digitalprojects.uah.edu/items/show/10479'
inp('break_times_s',T4.tolist(),'P','Biggs, NASA SP-2009-4545, slide 14 (printed 112)')
inp('tests_to_31Mar66',[1416,103504,489,167],'P',MPR+': tests, seconds, tests for full duration (length not printed for this total), tests over 160 s')
inp('tests_Q1_1966',[249,14045,77],'P',MPR+': tests, seconds, tests of 150 s or more')
N,S,FULL=1416-249,103504-14045,489-77
inp('tests_to_31Dec65',[N,S,FULL],'C','by subtraction: development tests only; covers all four breaks and stops 17 days after the last')
inp('test_list_spring_1963',dict(planned_s=[150]*11+[10]*3+[15,30],longest_actual_s=151.4,ended_for_shortage_of_LOX_at_s=147.2),'P','F-1 engine testing, 20 March to 19 April 1963, with the memo of 25 April 1963, https://digitalprojects.uah.edu/items/show/11064, PDF p5 and p6; 16 legible runs on stands 1A, 1B-1 and 1B-2, parts of both pages blanked')
FULL_MEAN=inp('mean_full_run_s',[151,165],'A','a third of the full runs passed 160 s; mission length was 150, later 165 s (Biggs)')
band=lambda x:dict(p05=float(np.quantile(x,.05)),median=float(np.median(x)),p95=float(np.quantile(x,.95)))
def one_in(p): return float('inf') if p<=0 else 1/p

# what scatter do four numbers allow? chi-squared, 3 degrees of freedom
chi=np.sort((rng.standard_normal((400000,3))**2).sum(1)); sd_lo,sd_hi=[SD*math.sqrt(3/np.quantile(chi,q)) for q in (.95,.05)]
x_=np.arange(-9,9,.002); ph_=np.exp(-x_**2/2)/math.sqrt(2*math.pi); PH=(np.cumsum(ph_)-ph_/2)*.002; w_=np.concatenate([[0],np.geomspace(1e-4,12,500)])
z4p=np.array([4*(ph_*(np.interp(x_+w,x_,PH,right=1)-PH)**3).sum()*.002 for w in w_])      # chance that four normal numbers lie within w, by adding up the integral
z4q=lambda q:float(np.interp(q,z4p,w_))
def p_within(sd): return np.interp(W/np.maximum(np.asarray(sd,float),1e-9),w_,z4p)

# ---- run lengths: how many tests were still running at second t ----
t=np.arange(0,166,.1)+.05
def still_running(shape,full_mean):
    """share of tests still running at t. The 412 full runs are printed; how the 755 shorter ones were spread is not, so three shapes with the printed mean"""
    rest=(S-FULL*full_mean)/(N-FULL)
    if shape=='exponential':      # cut at 150 s, mean matched
        lo,hi=1,500
        for _ in range(60):
            m=(lo+hi)/2; mean=m-150/(math.exp(150/m)-1); lo,hi=(m,hi) if mean<rest else (lo,m)
        s=(np.exp(-t/m)-math.exp(-150/m))/(1-math.exp(-150/m))
    elif shape=='short and long':  # most very short, the others spread evenly to 150 s
        a=(rest-10)/(75-10); s=(1-a)*np.clip(1-t/20,0,1)+a*np.clip(1-t/150,0,1)
    elif shape=='many near 110':   # as many as the printed seconds allow, if the other short tests lasted 5 s
        a=(rest-5)/(110-5); s=(1-a)*(t<5)+a*(t<110+1e-6)
    s=np.where(t<150,s,0)
    e=(full_mean-150); f=np.where(t<150,1,np.exp(-(t-150)/e))
    return (FULL*f+(N-FULL)*s)/N,rest
def chance(dens):
    f=dens/dens.sum()/.1; F=np.concatenate([[0],np.cumsum(f)*.1]); g=np.arange(len(F))*.1
    Fw=np.interp(t+W,g,F); four=float(4*(f*(Fw-np.interp(t,g,F))**3).sum()*.1)
    fourth=float(np.interp(110.5,g,F)-np.interp(107.7,g,F)); near=float(np.interp(MEAN+W,g,F)-np.interp(MEAN-W,g,F))
    return dict(four_within_W=four,four_one_in=one_in(four),fourth_inside_first_three=fourth,fourth_one_in=one_in(fourth),fourth_within_W_of_mean_one_in=one_in(near))
R={}
dens={}
for sh in ('exponential','short and long','many near 110'):
    for fm in FULL_MEAN: dens[f'{sh}, full runs average {fm} s'],rest=still_running(sh,fm)
dens['only the full runs, 150 s']=(t<150)*1.; dens['only the last 100 s of full runs']=((t<150)&(t>50))*1.
R['chance']={k:chance(d) for k,d in dens.items()}
# look-elsewhere: any four of n breaks, and k kinds of coincidence that would have been told just as gladly
nb=inp('breaks_to_choose_from',[4,5],'P','4 vane breaks (Biggs); 5 = three explosions put down to fatigue and two early wheel failures (Bostwick, AIAA 68-569, printed 10-11)')
kk=inp('other_coincidences_as_striking',[3,30],'A','a guess: same stand, date, wheel age, serial number, thrust, another engine or part')
d=dens['exponential, full runs average 151 s']; F=np.cumsum(d)/d.sum(); look={}
for n in range(nb[0],nb[1]+1):
    x=np.sort(np.interp(rng.random((500000,n)),F,t),axis=1); p=float((x[:,3:]-x[:,:n-3]).min(1).__le__(W).mean())
    look[n]=dict(any_four_of_n=p,one_in=one_in(p),with_k=[one_in(1-(1-p)**k) for k in kk])
R['look_elsewhere']=look
def between(a,b): return one_in(float(np.interp(b,t,F)-np.interp(a,t,F)))
three=T4[:3].mean()
R['fourth_alone']={}
for nm,dd in (('mixed',d),('full runs only',dens['only the full runs, 150 s'])):
    F=np.cumsum(dd)/dd.sum(); R['fourth_alone'][nm]=dict(as_near_the_mean_of_three_as_it_was=between(three-abs(T4[3]-three),three+abs(T4[3]-three)),inside_the_first_three=between(107.7,110.5),within_3_s_of_any=between(104.7,113.5))
F=np.cumsum(d)/d.sum()

# ---- 2 fatigue: seconds add up over many runs ----
sg=inp('fatigue_scatter_dex',[.1,.5],'P/A','NACA TN 3019 printed 13: 3 and 4 % of the mean for steels, aluminium 24S and 75S called comparable; read as of log10(cycles) that is about 0.2; widened both ways for a casting')
lf=inp('typical_wheel_life_s',[500,6000],'A','fourth wheel had 5,000 s (Biggs, printed 24); the other three are not known')
def runs(n,shape_dens):      # run lengths drawn from the survival curve
    q=rng.random(n); s=np.minimum.accumulate(shape_dens)/shape_dens[0]; return np.interp(-q,-s,t)
def fatigue(M,sig,n=120000):
    L=runs(n*4,d); c=np.concatenate([[0],np.cumsum(L)]); start=rng.integers(0,n,60000)      # each wheel begins somewhere in a long list of runs
    life=M*10**(sig*rng.standard_normal(60000)); end=c[start]+np.minimum(life,c[-1]*.2); i=np.searchsorted(c,end)-1; ph=end-c[i]
    h=np.histogram(ph,np.arange(0,166.05,.1))[0].astype(float); h=np.convolve(h,np.ones(21)/21,'same'); return chance(h[:len(t)])['four_within_W']
fr=[fatigue(M,s) for M in (500,1500,5000) for s in (.1,.2,.5)]      # sig: scatter in tenfolds
base=R['chance']['exponential, full runs average 151 s']['four_within_W']
R['adding_up']=dict(four_one_in=[one_in(max(fr)),one_in(min(fr))],ratio_to_chance=[min(fr)/base,max(fr)/base],
    if_damage_ran_x_times_faster_at_150_s={x:[one_in(chance(dd*float(x)**(np.minimum(t,150)/150))['four_within_W']) for dd in (d,dens['only the full runs, 150 s'])] for x in (3,10,100,1000)})

# ---- 2b a crack begun by the start of the last run, then grown by steady running until it breaks near 110 s
cg_=inp('repeatability_of_growth',[.05,.2],'A','wheel-to-wheel scatter of the time a crack takes to grow, as a share of that time')
R['begun_by_the_start']={f'{100*x:.0f} %':one_in(float(p_within(x*MEAN))) for x in (.03,.05,.07,.1,.2)}

# ---- 3 heat soaking in ----
def nist(c,T): x=math.log10(T); return 10**sum(a*x**i for i,a in enumerate(c))
AL=([.07918,1.0957,-.07277,.08084,.02803,-.09464,.04179,-.00571],[46.6467,-314.292,866.662,-1298.3,1162.27,-637.795,210.351,-38.3094,2.96344])
SS=([-1.4087,1.3982,.2543,-.6260,.2334,.4256,-.4658,.1650,-.0199],[22.0061,-127.5528,303.647,-381.0098,274.0328,-112.9212,24.7593,-2.239153])
alpha={m:[nist(c[0],T)/(rho*nist(c[1],T)) for T in (90,290)] for m,c,rho in (('aluminium',AL,2700),('stainless',SS,7900))}
inp('diffusivity_m2_s',alpha,'P/A','NIST cryogenic fits for 6061-T6 and 304 at 90 and 290 K, standing in for the cast wheel (TENS-50, SP-8052 ref 57) and the steel shaft; densities are handbook values')
I=.0254
parts=inp('soak_lengths_m',{'vane, half thickness':(.15*I,'aluminium'),'wheel hub, half depth':(1.5*I,'aluminium'),'volute wall':(.5*I,'aluminium'),'casing, thickest section':(2.6*I,'aluminium'),
  'shaft radius at the wheel':(1.6*I,'stainless'),'shaft, bearing to wheel':(.15,'stainless'),'shaft, turbine to wheel':(1.06,'stainless')},'M','our own model, cad/f1.py and parts.json, scaled from drawings; no printed thickness')
def slab(Fo,n=60): k=np.arange(n)+.5; return 1-2*np.sum((-1)**np.arange(n)/(k*math.pi)*np.exp(-(k*math.pi)**2*Fo))      # far face of a slab, 0 to 1
Fo=np.logspace(-2.3,1,1500); G=np.array([slab(f) for f in Fo]); fo=lambda th:np.interp(th,G,Fo)
soak={}
for k,(L,m) in parts.items(): soak[k]=[float(L*L/max(alpha[m])*fo(.1)),float(L*L/min(alpha[m])*fo(.9))]
nn=20000; th=rng.uniform(.1,.9,nn); lu=lambda a,b:np.exp(rng.uniform(math.log(a),math.log(b),nn))
sL=lu(*inp('part_to_part_length_scatter',[.002,.02],'A','machined to cast')); sa=lu(*inp('diffusivity_scatter',[.005,.05],'A','heat to heat')); sT=lu(*inp('start_and_end_temperature_scatter',[.01,.05],'A','share of the whole temperature step; chill time and test history differ'))
dl=(np.log(fo(np.minimum(th+.01,.99)))-np.log(fo(th-.01)))/.02
sd_h=MEAN*np.sqrt((2*sL)**2+sa**2+(dl*sT)**2); ph=p_within(sd_h)
R['heat']=dict(time_to_10_and_90_percent_s=soak,scatter_s=band(sd_h),chance_within_W=band(ph),share_of_choices_at_least_1_in_10=float((ph>=.1).mean()),share_below_1_in_100=float((ph<.01).mean()),
  note='only when the part, material and threshold happen to give 110 s, and if the vane breaks at once when the temperature is reached')

# ---- 4 slow drift through a resonance ----
rpm0=5492.2; cP=inp('speed_per_inlet_pressure_pct_per_pct',.0234,'P','R-3896-1 fig 3-43 (PDF p245), at 65 psia'); cR=inp('speed_per_lox_density_pct_per_pct',.8233,'P','same table')
bal=[r for r in json.load(open(os.path.join(HERE,'..','balance','results.json')))['influence'] if r['output'] in ('rpm','speed')]
ours=[r for r in bal if 'pi' in r['input'] or 'po' in r['input'] or 'lox' in r['input'].lower()]
psi=lu(*inp('inlet_pressure_fall_psi_per_s',[.02,.4],'A','a stand tank held at steady pressure and draining: 0.5 psi for each foot of level')); warm=lu(*inp('lox_density_fall_over_run_pct',[.02,.6],'A','bulk warming of about 0.05 to 1.5 K by the end of a 150 s run'))
tr=inp('thrust_trend_near_110_s_pct_per_s',.0066,'M','read off R-3896-1 fig 3-44B (PDF p247), about 100 lb each second; flight engines F-2066 on'); vt=inp('speed_change_per_thrust_change',.66,'P','ratio of the two in the turbine-efficiency column of fig 3-43')
rate=np.hypot(psi/65*100*cP/100*rpm0, warm/150*cR/100*rpm0)+tr*vt/100*rpm0*(rng.random(nn)<.5)
zt=lu(*inp('blade_damping_ratio',[.005,.08],'P','NASA MSFC, Estimating Inducer Blade Damping in Water, NTRS 20200001004, p 8: below 1 % to over 8 %'))
sN=lu(*inp('wheel_to_wheel_scatter_speed_and_tone',[.003,.03],'A','engine speed setting plus natural frequency of a cast vane'))*rpm0
cross=2*zt*rpm0/rate; sd_r=np.hypot(sN/rate,cross/math.sqrt(12)); pr=p_within(sd_r)
R['resonance']=dict(rpm_per_psi=cP/65*rpm0,our_balance=ours,drift_rpm_in_W=band(rate*W),resonance_width_rpm=band(2*zt*rpm0),seconds_to_cross=band(cross),scatter_s=band(sd_r),chance_within_W=band(pr),share_below_1_in_100=float((pr<.01).mean()),share_at_least_1_in_10=float((pr>=.1).mean()),
  if_it_had_no_width=dict(share_below_1_in_100=float((p_within(sN/rate)<.01).mean()),wheels_must_match_to_pct_of_speed=[float(100*np.quantile(rate,q)*W/z4q(.1)/rpm0) for q in (.5,.95)]))
# a tone in the liquid (feed line, cavity) that follows inlet pressure, not speed
q_=rng.uniform(*inp('tone_follows_pressure_to_the_power',[.5,2],'A','bubbly line or cavity'),nn); go=psi/lu(*inp('inlet_pressure_psia',[20,65],'P/A','65 is printed (R-3896-1 p207); lower on a draining stand'))*q_
R['liquid_tone']={f'scatter of tone and speed {a} to {b}':(lambda x:dict(one_in_middle=one_in(float(np.median(x))),share_at_least_1_in_10=float((x>=.1).mean()),share_below_1_in_100=float((x<.01).mean())))(p_within(lu(a,b)/go)) for a,b in ((.003,.03),(.01,.05))}
IN['liquid_tone_scatter']=dict(value=[[.003,.03],[.01,.05]],kind='A',source='share of the tone')

# a falling inlet pressure that crosses a threshold, such as the start of heavy cavitation
pt=p_within(lu(*inp('threshold_pressure_scatter_psi',[.5,5],'A','pump to pump and test to test'))/psi)
R['inlet_pressure_threshold']=dict(chance_within_W=band(pt),share_below_1_in_100=float((pt<.01).mean()),share_at_least_1_in_10=float((pt>=.1).mean()))

# ---- 5a a jolt at a set second of every run: how big must it be to catch the crack? ----
# Damage is counted in seconds of ordinary running. A jolt of load r lasting tau adds tau*r^m, and it breaks a crack early, at 1/r^2 of its last size.
# Four wheels share one choice of inputs, so the chance for all four is worked out choice by choice.
ns=2000; pick=lambda k,a,b,log=True:(np.exp(rng.uniform(math.log(a),math.log(b),ns)) if log else rng.uniform(a,b,ns))
c=np.concatenate([[0],np.cumsum(runs(200000,d))]); gaps=np.diff(c[:-1][np.diff(c)>MEAN]); gs=np.sort(gaps); cg=np.concatenate([[0],np.cumsum(gs)])
exps=inp('fatigue_exponent',[[3,10],[3,20]],'A','3 to 5 for crack growth; whole life of a casting up to 10, or 20'); flaws=inp('first_crack_over_last',[[.003,.2],[.003,.5]],'A','casting flaw to critical size; the wider range allows a crack that began half grown'); jl=inp('jolt_length_s',[.5,3],'A','no longer than the spread of the four times')
rs=np.concatenate([np.arange(1.01,2,.02),np.arange(2,10,.1)])
def sizes(me,fl):
    m=pick('m',*me,log=False); a0=pick('a',*fl); M=pick('M',500,6000); tau=pick('t',*jl); A=[]
    for r in rs:
        q=1-m/2; q=np.where(abs(q)<1e-6,1e-6,q); span=M*(r**(-2*q)-1)/(a0**q-1); k=np.searchsorted(gs,span); short=(cg[k]+span*(len(gs)-k))/len(gs)      # mean of min(span, gap)
        add=tau*r**m; A.append(np.clip((add+short)/(gaps.mean()+add),0,1)**4)
    A=np.array(A); need=lambda p:np.where((A>=p).any(0),rs[(A>=p).argmax(0)],np.inf); n1=need(.1)
    return dict(load_times_normal_for_1_in_10=band(n1),load_times_normal_for_even_odds=band(need(.5)),share_where_20_pct_extra_is_enough=float((n1<=1.2).mean()),share_where_5_pct_extra_is_enough=float((n1<=1.05).mean()))
R['jolt']=dict(steady_seconds_between_jolts=float(gaps.mean()),by_range={f'exponent {a[0]}-{a[1]}, first crack {b[0]}-{b[1]} of the last':sizes(a,b) for a in exps for b in flaws},
  timer=dict(assumed_scatter_s=[.05,.5],chance_spread_as_wide_as_seen=float(1-p_within(.5)),chance_within_W=float(p_within(.5))),
  person_with_a_clock=dict(assumed_scatter_s=[.5,2],chance_within_W=[float(p_within(.5)),float(p_within(2.))]))
R['heat']['largest_change_in_W_share_of_whole']=float((np.gradient(G,np.log(Fo))).max()*W/MEAN)
# does it matter who does the ordinary damage? the wheel's whole life is held, and starts take over the share 1-phi
def ledger(mm,aa,H,r,phi,n=1200):
    q=1-mm/2; f=(r**(-2*q)-1)/(aa**q-1); L=runs(100000,d); step=(1-phi)*L.mean()/H; hit=k=0
    for _ in range(n):
        D=1-4*f-(10+3*rng.random())*L.mean()/H
        while True:
            x=L[k%len(L)]; k+=1; D+=step
            if D>=1: break
            if x>MEAN:
                D+=phi*MEAN/H
                if D>=1: break
                if D>=1-f: hit+=1; break
                D+=phi*(x-MEAN)/H
            else: D+=phi*x/H
            if D>=1: break
    return hit/n
R['jolt']['caught_if_steady_running_does_only_this_share']={f'exponent {a[0]}, first crack {a[1]} of the last, life {a[2]} s, load {a[3]}':{ph:ledger(*a,ph) for ph in (1,.1,.01)} for a in ((6,.03,2500,2.),(6,.03,2500,1.05),(3,.5,5000,1.05))}
# the formula against a plain step-by-step run of single wheels, one choice of inputs
def walk(mm,aa,MM,tt,r,n=6000):
    L0=runs(500000,d); hit=0; k=0
    q=1-mm/2; span=MM*(r**(-2*q)-1)/(aa**q-1)
    for _ in range(n):
        D=0.; life=MM*10**(.2*rng.standard_normal())+span+tt*r**mm      # long enough to meet a jolt
        while True:
            x=L0[k%len(L0)]; k+=1
            if x<=MEAN:
                D+=x
                if D>=life: break
                continue
            if D+MEAN>=life: break
            D+=MEAN+tt*r**mm
            if D>=life-span: hit+=1; break
            D+=x-MEAN
            if D>=life: break
    return hit/n
def formula(mm,aa,MM,tt,r):
    q=1-mm/2; span=MM*(r**(-2*q)-1)/(aa**q-1); add=tt*r**mm; return float((add+np.minimum(span,gaps).mean())/(gaps.mean()+add))
R['jolt']['check']=[dict(m=a[0],first_over_last=a[1],life_s=a[2],length_s=a[3],load=a[4],formula=formula(*a),step_by_step=walk(*a)) for a in ((6,.03,2500,1.5,2.),(4,.05,3000,2.,2.5),(8,.02,5000,1.,1.8))]
inp('timer_scatter_s',[.05,.5],'A','electrical sequencer; 0.5 to 2 s for a person following a clock')
# ---- 5b runs planned to end near 110 s, vanes breaking at cutoff ----
rest5=S-FULL*FULL_MEAN[0]-(N-FULL)*5; n110=min(N-FULL,rest5/(MEAN-5)); q_all=n110/N; q_long=n110/(n110+FULL); pl=IN['test_list_spring_1963']['value']['planned_s']; long63=sum(x>=100 for x in pl)
R['planned_end']=dict(most_tests_near_110=n110,share_of_all_cutoffs=q_all,share_of_long_cutoffs=q_long,all_four_one_in=[one_in(q_all**4),one_in(q_long**4)],share_of_long_cutoffs_needed_for_1_in_10=.1**.25,
  spring_1963=dict(runs=len(pl),planned_near_110=sum(100<=x<=120 for x in pl),planned_100_s_or_more=long63,largest_share_of_long_runs_not_excluded_95pct=1-.05**(1/long63)),note='upper limit from printed totals for the whole programme to the end of 1965; the mix in the months of the first three breaks is not known')
# ---- 6 a measured quantity of propellant ----
sq=np.hypot(lu(*inp('flow_scatter_run_to_run',[.003,.03],'A','engine and test settings')),lu(*inp('loaded_or_starting_level_scatter',[.002,.02],'A','tank level at start')))*MEAN; pq=p_within(sq)
R['quantity']=dict(scatter_s=band(sq),chance_within_W=band(pq),share_at_least_1_in_10=float((pq>=.1).mean()),share_below_1_in_100=float((pq<.01).mean()),note='needs the same quantity on each stand, and then a jolt as in 5a')
out=dict(observed=dict(spread_s=W,mean_s=MEAN,sd_s=SD,sd_percent=100*SD/MEAN,clock_scatter_allowed_90pct_s=[sd_lo,sd_hi]),results=R,inputs=IN)
json.dump(out,open(os.path.join(HERE,'result.json'),'w'),indent=1,default=float)
if __name__=='__main__': print(json.dumps(dict(observed=out['observed'],results=R),indent=1,default=float))
