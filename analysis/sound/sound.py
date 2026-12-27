"""What an F-1 should sound like, from computed numbers. Writes recipe.json (read by page/src/sound.js as well, so page and check share
one recipe), results.json, sound.wav (not committed) and sound.png.   Run: python analysis/sound/sound.py
Sources: SP-8072 = NASA SP-8072 (1971), archive.org NASA_NTRS_Archive_19710023719. KRAMER = F. Kramer, NASA MSFC, May 1966,
"Predicted acoustical performance of the S-IC sound suppressor", archive.org NASA_NTRS_Archive_19660014564."""
import sys, json, math, pathlib
import numpy as np
HERE=pathlib.Path(__file__).resolve().parent; ROOT=HERE.parents[1]; sys.path.insert(0,str(ROOT))
from spec import v, IN, LBF, LBM, PSI, r_eps
# faired curve of SP-8072 fig 5 (report p8, PDF p16), read by eye to about 0.5 dB: Strouhal number, dB of power per unit Strouhal number
ST=[.002,.003,.005,.007,.01,.015,.02,.03,.05,.07,.1,.15,.2,.3,.5,.7,1,1.5,2,3,5]
DB=[-.5,2.9,6.5,8.5,10,10.9,11.1,10.6,9.1,7.5,5.5,3,.7,-2.3,-7,-10,-13.3,-17,-19.4,-22.7,-27]
# KRAMER fig 1 (report p7, PDF p13): five F-1s in one stage on the test stand, run S-IC-08, 18 June 1965. Octave bands, dB re 1e-13 W
KF=[1,2,4,8,16,31.5,63,125,250,500,1000,2000,4000,8000]; KL=[190.2,197,203.2,207.1,208,206,200,195.5,193.1,190.9,186,182.5,176.2,173]; KTOT=213.
# First sideways note of the chamber, PUBLISHED: J. C. Oefelein and V. Yang, J. Propulsion and Power 9(5), 1993. "The typical 500 Hz characteristic of the PFRT configuration"
# (printed 667); 500 Hz again for the flight-rating injector (671). Both have the 13-compartment baffle that flew. Rounded in the paper; no figure is given for the flight injector itself.
# Our own sum gives 727 and is wrong. It is kept beside it as computed_hz, never played. See mode.py
CHAMBER_NOTE=500.
def curve(st):
    """SP-8072 fig 5, straight lines in log Strouhal, carried on at the end slopes"""
    x=np.log10(np.maximum(st,1e-6)); X=np.log10(ST); y=np.interp(x,X,DB)
    y=np.where(x<X[0],DB[0]+(x-X[0])*(DB[1]-DB[0])/(X[1]-X[0]),y); return np.where(x>X[-1],DB[-1]+(x-X[-1])*(DB[-1]-DB[-2])/(X[-1]-X[-2]),y)
def recipe():
    st=json.load(open(ROOT/'analysis/balance/start.json')); L=st['steady']; c=json.load(open(ROOT/'analysis/gas/combustion.json'))['chamber']
    de=2*r_eps(16); Ae=math.pi*de*de/4; md=v('mdot_total')*LBM; U=(v('thrust_vac')*LBF-v('p_exit')*PSI*Ae)/md     # mean speed at the exit, from published thrust, pressure and flow
    a=math.sqrt(c['gamma_s']*8314.46/c['M']*c['T_K']); D=v('d_injector_face')*IN; f1T=1.8412*a/(math.pi*D)
    z=v('rpm')/60
    T=lambda id,n,what,src,kind,out,liq:dict(id=id,per_turn=n,what=what,source=src,kind=kind,hz_at_rated=n*z,out=out,liquid=liq)
    tones=[T('shaft',1,'shaft, once a turn','rpm: R-3896-1 p207','computed',.20,.5),
     T('inducers',3,'both inducers, 3 blades','3 is ASSUMED: SP-8052 sec. 2.1.14 calls three the preferred number; our CAD uses it','computed from an assumed count',.16,.5),
     T('impellers',6,'both impellers, 6 vanes','SP-8109 (NTRS 19740020848), table of pumps and fig 18','computed',.35,1.),
     T('splitters',12,'fuel impeller, 6 vanes and 6 splitters','SP-8109 fig 18 (an experimental F-1 impeller); in our CAD','computed',.15,.3),
     T('turbine-2',v('n_blades_2'),'second turbine wheel, 109 blades','SP-8110 Table IV p31','computed',.05,.0),
     T('turbine-1',v('n_blades_1'),'first turbine wheel, 119 blades','SP-8110 Table IV p31','computed',.07,.0)]
    return dict(about='Written by analysis/sound/sound.py. hz values are computed, except the chamber note, which is published; every level, width and envelope is drawn (chosen by ear and for safety).',
     full=dict(rpm=v('rpm'),thrust_MN=L['thrust_MN'],pc_bar=L['pc_bar']),
     jet=dict(st=ST,db=DB,U=U,d=de,hz_peak=.02*U/de,power_W=.005*.5*md*U*U,source='SP-8072 fig 5 and p7-8'),
     tones=tones,mode=dict(hz=CHAMBER_NOTE,kind='published',source='Oefelein and Yang 1993, printed 667 and 671',computed_hz=f1T,q=9,sound_speed=a,diameter=D,what='chamber, first sideways (tangential) mode'),
     cutoff_t=9.0,
     level=dict(jet=.15,crackle=.035,mode=.018,tones=.05,rush=.06,event=.16,air_in_liquid=.35,frozen=.22),
     lowpass=dict(outside=16000,fire=16000,liquid_air=300,liquid_metal=1400),
     highpass=28,crackle=dict(per_s=70,rise_ms=.15,fall_ms=[.4,2.5]),rush=dict(st=.2,min_hz=90,max_hz=1800),ceiling=.5,soft_start_s=1.5)
def fold(slow):
    """(rate, octaves): pitch falls by slow, then goes up by whole octaves until it is within one octave of the true pitch"""
    if not math.isfinite(slow) or slow<=1: return 1.,0
    k=math.floor(math.log2(slow)); return 2.**k/slow,k
def jet_noise(R,n,fs,rng,hp=None):
    f=np.fft.rfftfreq(n,1/fs); J=R['jet']; hp=R['highpass'] if hp is None else hp
    A=10**(curve(f*J['d']/J['U'])/20); A[0]=0
    if hp: A=A*(f>=hp)
    x=np.fft.irfft(A*np.exp(2j*np.pi*rng.random(len(f))),n); return x/x.std()
def crackle(R,n,fs,rng):
    """skewed shock fronts: a fast rise, a slower fall, zero mean; count and widths are drawn"""
    x=np.zeros(n); C=R['crackle']
    for _ in range(int(C['per_s']*n/fs)):
        T=(C['fall_ms'][0]+(C['fall_ms'][1]-C['fall_ms'][0])*rng.random())*fs/1e3; m=int(8*T); t=np.arange(m)/T; i=rng.integers(n); np.add.at(x,(i+np.arange(m))%n,min(3,-math.log(1-rng.random()+1e-9))*(1-t)*np.exp(-t)*(1-np.exp(-np.arange(m)/(C['rise_ms']*fs/1e3))))
    return x/x.std()
def bands(x,fs,cf):
    P=np.abs(np.fft.rfft(x))**2; f=np.fft.rfftfreq(len(x),1/fs); return np.array([P[(f>=c/2**.5)&(f<c*2**.5)].sum() for c in cf])
def octave_prediction(R,n_eng):
    """octave-band sound power, dB re 1e-13 W, for n engines: SP-8072 fig 5 shape, 0.5 % of exhaust power (p7), cluster diameter d*sqrt(n)"""
    J=R['jet']; d=J['d']*math.sqrt(n_eng); W=J['power_W']*n_eng; out=[]
    s=np.logspace(-4,2,6001); norm=np.trapezoid(10**(curve(s)/10),s)
    for c in KF: q=np.linspace(c/2**.5,c*2**.5,200)*d/J['U']; out.append(10*math.log10(W*np.trapezoid(10**(curve(q)/10),q)/norm/1e-13))
    return out,10*math.log10(W/1e-13),float(norm)
def render(R,secs=16.,fs=44100,where='outside',slow=1.,t0=0.,frozen_after=None,seed=1):
    """one continuous take from the start table. Same recipe as page/src/sound.js, plain numpy."""
    from scipy.signal import butter,sosfilt,iirpeak,lfilter
    rng=np.random.default_rng(seed); n=int(secs*fs); ts=np.arange(n)/fs; te=t0+ts/slow
    S=json.load(open(ROOT/'analysis/balance/start.json')); rows=np.array(S['rows'],float); C=S['cols']; col=lambda k:np.interp(te,rows[:,0],rows[:,C.index(k)])
    rate,_=fold(slow); F,LV,LP=R['full'],R['level'],R['lowpass']; liq=where=='liquid'
    rp=col('rpm')/F['rpm']; th=np.clip(col('thrust_MN')/F['thrust_MN'],0,1.1); pc=np.clip((col('pc_bar')-1.013)/F['pc_bar'],0,1.1)
    def stretch(x): i=(np.arange(n)*rate)%len(x); k=i.astype(int); w=i-k; return x[k]*(1-w)+x[(k+1)%len(x)]*w
    air=LV['jet']*np.sqrt(th)*stretch(jet_noise(R,2**18,fs,rng))+LV['crackle']*th*stretch(crackle(R,2**18,fs,rng))*(1 if not liq else 0)
    b,a=iirpeak(R['mode']['hz']*rate,R['mode']['q'],fs); m=lfilter(b,a,rng.standard_normal(n)); air=air+LV['mode']*pc*m/m.std()*(3 if where=='fire' else 1)
    tot=np.zeros(n)
    for T in R['tones']:
        ph=2*np.pi*np.cumsum(T['per_turn']*col('rpm')/60*rate)/fs; tot+=T['liquid' if liq else 'out']*np.sin(ph)*(T['per_turn']*col('rpm')/60*rate<20000)
    metal=LV['tones']*rp**2*tot
    ev=np.zeros(n)
    for name,q in list(S['events'].items())+[('Cut-off, gas generator valve shuts',R['cutoff_t'])]:
        if not any(k in name for k in ('alve','ypergol','lights')) or 'generator lights' in name: continue
        i=int((q-t0)*slow*fs)
        if not 0<=i<n: continue
        big=2. if 'Chamber' in name else 1.; d=.12*big/rate; m=min(n-i,int(6*d*fs)); u=np.arange(m)/fs; f0,f1=(95,48) if big==1 else (70,34)
        ev[i:i+m]+=big*np.sin(2*np.pi*rate*np.cumsum(f1+(f0-f1)*np.exp(-u/(.4*d)))/fs)*np.exp(-u/d)*np.minimum(1,u/.004)
        if 'ypergol' in name: ev[i:i+m]+=1.2*sosfilt(butter(2,2500,fs=fs,output='sos'),rng.standard_normal(m))*np.exp(-u/(.03/rate))*np.minimum(1,u/.002)
    air=air+LV['event']*ev
    if liq:
        air=LV['air_in_liquid']*sosfilt(butter(2,LP['liquid_air'],fs=fs,output='sos'),air); metal=sosfilt(butter(2,LP['liquid_metal'],fs=fs,output='sos'),metal)
        q=col('fuel_kg_s')/740.; sp=12*q; fc=np.clip(R['rush']['st']*40/.018*rate,R['rush']['min_hz'],R['rush']['max_hz']); b,a=iirpeak(fc,1.,fs); w=lfilter(b,a,rng.standard_normal(n)); w/=w.std()
        pulse=.5+.5*np.sin(2*np.pi*np.cumsum(6*col('rpm')/60/slow)/fs); metal=metal+LV['rush']*np.minimum(1,sp/12)*w*(.05+pulse)
    x=(air+metal)*np.minimum(1,ts/R['soft_start_s'])
    x=sosfilt(butter(2,R['highpass'],btype='high',fs=fs,output='sos'),x)
    return R['ceiling']*np.tanh(x/R['ceiling'])
def peak_near(x,fs,f,rel=.03):
    X=np.abs(np.fft.rfft(x*np.hanning(len(x))))**2; q=np.fft.rfftfreq(len(x),1/fs); m=(q>f*(1-rel))&(q<f*(1+rel)); i=np.flatnonzero(m)[np.argmax(X[m])]; return float(q[i]),float(10*np.log10(X[i]/np.median(X[m])))
def main(write=True):
    R=recipe(); fs=44100
    if write: json.dump(R,open(HERE/'recipe.json','w'),indent=1)
    oct5,tot5,norm=octave_prediction(R,5); oct1,tot1,_=octave_prediction(R,1)
    err=[a-b for a,b in zip(oct5,KL)]
    x=render(R,14.,fs); steady=x[int(6.5*fs):int(8.9*fs)]; liq=render(R,8.,fs,'liquid',40.,6.)
    from scipy.stats import skew
    # tones are checked with the roar taken out, then looked for again in the full mix
    st=json.load(open(ROOT/'analysis/balance/start.json')); rpm=np.interp(8.,[r[0] for r in st['rows']],[r[1] for r in st['rows']])
    import copy; Q=copy.deepcopy(R); Q['level'].update(jet=0,crackle=0,mode=0,event=0); pure=render(Q,3.,fs,t0=6.5)[int(.6*fs):]; found=[]
    for T in R['tones']:
        want=T['per_turn']*rpm/60; f,h=peak_near(pure,fs,want,.03); _,hm=peak_near(steady,fs,want,.015); found.append(dict(id=T['id'],intended_hz=want,found_hz=f,above_floor_db=h,above_roar_db=hm))
    cf=np.array([31.5,63,125,250,500,1000,2000,4000]); jn=jet_noise(R,2**19,fs,np.random.default_rng(3),0); B=10*np.log10(bands(jn,fs,cf)); W=np.array(oct1)[5:13]; shape=(B-B.mean())-(W-W.mean())
    out=dict(jet_peak_hz=R['jet']['hz_peak'],exit_speed=R['jet']['U'],exit_diameter=R['jet']['d'],sound_power_one_dB=tot1,curve_area=norm,
     five_engines=dict(freq=KF,ours=oct5,measured=KL,error_db=err,overall_ours=tot5,overall_measured=KTOT,rms_error_db=float(np.sqrt(np.mean(np.square(err))))),
     tones=found,noise_shape_error_db=[float(q) for q in shape],mode_hz=R['mode']['hz'],mode_kind='published',mode_computed_hz=R['mode']['computed_hz'],mode_error_pct=100*(R['mode']['computed_hz']/R['mode']['hz']-1),peak=float(np.abs(x).max()),rms_dbfs=float(20*np.log10(steady.std())),
     share_above_150hz=float(bands(steady,fs,[150*2**(k+.5) for k in range(7)]).sum()/bands(steady,fs,[20*2**(k+.5) for k in range(10)]).sum()),
     crackle_skewness=float(skew(crackle(R,2**18,fs,np.random.default_rng(5)))),
     liquid=dict(slow=40,rate=fold(40.)[0],octaves=fold(40.)[1],pulse_hz=6*rpm/60/40,peak=float(np.abs(liq).max()),rms_dbfs=float(20*np.log10(liq[fs*2:].std()))))
    return R,out,x,liq,fs
def picture(R,o,x,liq,fs):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy.io import wavfile
    wavfile.write(HERE/'sound.wav',fs,(np.concatenate([x,np.zeros(fs//2),liq])*32767).astype(np.int16))
    fig,ax=plt.subplots(1,2,figsize=(13,5),gridspec_kw=dict(width_ratios=[1.5,1]))
    ax[0].specgram(x+1e-9,NFFT=4096,Fs=fs,noverlap=3072,cmap='magma',vmin=-130,vmax=-45); ax[0].set(yscale='log',ylim=(28,16000),xlabel='seconds after start',ylabel='Hz',title='Rendered start, outside, true speed')
    S=json.load(open(ROOT/'analysis/balance/start.json')); r=np.array(S['rows'])
    for T in R['tones']: k=r[:,1]>300; ax[0].plot(r[k,0],T['per_turn']*r[k,1]/60,':',c='w',lw=.7); ax[0].text(9.2,T['hz_at_rated']*1.05,T['what'],color='w',fontsize=7)
    f=o['five_engines']; ax[1].semilogx(f['freq'],f['measured'],'o-',c='#222',label='Five F-1s measured, 1965 (NASA, Kramer fig. 1)'); ax[1].semilogx(f['freq'],f['ours'],'s--',c='#c8501e',label='Five F-1s predicted, nothing fitted'); ax[1].set(xlabel='octave band, Hz',ylabel='sound power, dB re 1e-13 W',title='Prediction against measurement'); ax[1].grid(alpha=.3); ax[1].legend(fontsize=8,loc='lower center')
    fig.tight_layout(); fig.savefig(HERE/'sound.png',dpi=80)
if __name__=='__main__':
    R,o,x,liq,fs=main(); json.dump(o,open(HERE/'results.json','w'),indent=1); picture(R,o,x,liq,fs); print(json.dumps(o,indent=None,default=float)[:4000])
