"""Heat gauge C26-106 on the Saturn V base, all 13 flights: when does it go cold, when does it leap back, and which clock do the two keep?

Input: points I picked by eye off the printed charts, in pixels of an enlarged page, with the chart's own grid lines beside them (CHART), and the
height, time and pressure figures of the published flight reports (EVENTS, T512, T513). No scan is needed or included. Run: python -I coldgauge.py
Rules are those of PREDICTION.md, committed before any curve was measured. Everything marked "after the fact" was thought of later.
"""
import json, os, sys
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
# ---------------------------------------------------------------- the charts: x of the 0,10,20.. km lines at the zero line and at the top line; y of the W/cm2 lines
CHART={
 'hb1':dict(src='CR-61390 (NTRS 19720023245) fig 4.5-9 left, printed 4-101',x0=[98,320,543,765,988],xt=[88,314,532,758,982],y={25:60,20:282,15:502,10:725,5:930,0:1155,-5:1375}),
 'hb2':dict(src='CR-61390 (NTRS 19720023245) fig 4.5-9 right, printed 4-101',x0=[103,325,548,770,994],xt=[95,320,542,762,985],y={25:65,20:285,15:510,10:730,5:948,0:1165,-5:1390}),
 '507':dict(src='AS-507 flight report fig 14-1, printed 14-2',x0=[92,294,496,702,905],xt=[84,290,493,697,900],y={30:68,25:273,20:480,15:684,10:890,5:1097,0:1303,-5:1505}),
 '508':dict(src='AS-508 flight report fig 13-1, printed 13-2',x0=[52,247,443,637],xt=[48,237,433,629],y={30:252,25:450,20:646,15:841,10:1036,5:1232,0:1427,-5:1620}),
 '509':dict(src='AS-509 flight report fig 13-1, printed 13-2',x0=[60,281,489,696,910],xt=[57,279,488,697,909],y={25:193,20:402,15:612,10:824,5:1034,0:1248,-5:1455}),
 '510':dict(src='AS-510 flight report fig 13-1, printed 13-2',x0=[1115,1318,1514,1710,1904],xt=[1096,1299,1496,1692,1888],y={30:52,25:250,20:448,15:640,10:835,5:1028,0:1224,-5:1420}),
 '511':dict(src='AS-511 flight report fig 13-1, printed 13-2',x0=[78,265,452,637,824],xt=[72,258,445,630,817],y={30:90,25:275,20:462,15:650,10:835,5:1023,0:1210,-5:1395}),
 '512':dict(src='AS-512 flight report fig 13-1, printed 13-4',x0=[940,1142,1349,1557],xt=[938,1134,1343,1556],y={30:88,25:292,20:502,15:705,10:912,5:1114,0:1328}),
 '513':dict(src='SA-513 flight report fig 12-1, printed 12-2',x0=[60,246,422,598],xt=[55,240,417,592],y={35:32,30:209,25:385,20:563,15:739,10:918,5:1097,0:1276,-5:1451}),
}
S=lambda s:[tuple(map(float,p.split(','))) for p in s.split()]
CURVE={
 501:('hb1',S('100,900 185,895 210,930 240,980 262,1030 300,1050 330,1000 350,960 356,1010 357,1060 358,1113 372,1145 400,1150 470,1145 545,1138 565,1135 610,1135 630,1156 643,1130 646,1020 650,930 655,800 662,720 675,695 695,710 715,690 740,680 770,695')),
 502:('hb1',S('100,900 140,905 185,900 210,930 240,980 262,1030 266,1105 290,1108 315,1105 325,1050 335,980 360,950 375,970 388,1040 402,1125 430,1163 450,1150 465,1120 490,1113 515,1090 530,1040 542,1030 560,1055 580,1055 590,1000 595,930 598,740 605,520 617,460 640,475 660,490 680,540 700,590 720,620 760,645')),
 503:('hb1',S('100,900 130,890 150,860 165,820 182,790 195,850 200,980 210,1060 225,1120 245,1150 280,1160 300,1175 315,1130 330,1010 345,930 375,870 390,790 405,680 418,550 428,460 438,510 450,580 460,590 480,570 500,510 520,400 535,310 548,260 565,255 580,320 600,390 615,430 635,410 655,440 675,425 695,410 715,430 740,490 760,570')),
 504:('hb2',S('108,870 125,860 145,950 148,1000 160,1030 195,1050 203,1090 210,1127 230,1125 250,1133 290,1138 320,1133 327,1100 340,1075 395,1070 405,1110 420,1150 432,1155 440,1100 445,1040 455,1030 470,1090 520,1070 560,1083 600,1077 615,1050 622,990 624,948 626,800 630,660 637,590 645,680 648,750 655,850 662,925 670,870 680,720 690,620 710,590 730,583 750,600 770,630')),
 505:('hb2',S('108,870 125,850 135,900 145,950 165,950 180,910 200,900 232,905 240,980 246,1010 260,970 290,960 315,1000 328,980 340,1060 350,1115 365,1130 380,1145 388,1060 395,950 410,820 425,700 438,685 450,700 458,850 462,1000 475,1110 490,1085 515,1085 522,1140 533,1163 539,1060 542,948 546,500 550,250 563,90 575,180 590,300 600,440 610,480 633,462 650,490 665,430 680,360 697,340 715,380 735,480 765,545')),
 506:('507',S('100,1040 170,1000 180,965 200,970 215,1030 235,1010 260,1050 270,1090 285,1050 297,1000 315,1030 335,1060 355,1065 380,1080 392,1110 400,1220 410,1250 425,1250 440,1235 455,1215 464,1097 468,950 473,750 477,580 488,520 492,400 500,330 515,300 530,440 545,525 570,560 600,575 620,610 640,660 660,705 690,700')),
 507:('507',S('100,1040 150,1045 175,1010 190,970 205,975 215,1040 240,1075 265,1110 300,1140 330,1147 345,1110 358,1000 368,945 376,1000 382,1070 390,1110 397,1240 402,1290 412,1262 428,1275 440,1300 447,1240 455,1180 459,1097 460,700 463,250 475,95 490,80 505,150 520,300 530,420 545,520 565,535 590,505 610,480 625,560 660,640 690,690')),
 508:('508',S('58,1240 65,1290 78,1325 92,1308 98,1330 118,1362 140,1358 165,1380 215,1388 245,1395 265,1407 272,1380 290,1260 305,1200 315,1170 325,1200 335,1260 348,1350 355,1362 380,1340 400,1325 420,1300 430,1320 441,1355 447,1300 452,1232 456,1000 461,800 466,730 480,770 505,800 525,830 560,808 580,825 600,885 625,920')),
 509:('509',S('70,960 90,1000 100,1095 125,1125 140,1170 170,1205 200,1240 240,1255 255,1275 290,1295 310,1298 318,1250 325,1180 330,1080 333,1034 340,900 348,830 370,740 390,690 415,640 430,600 445,510 455,400 465,250 482,135 495,230 510,330 525,420 540,500 555,570 575,590 598,530 615,560 640,610 660,660 680,740 700,775')),
 510:('510',S('1118,1040 1140,990 1160,960 1185,905 1200,880 1210,920 1222,1030 1228,1130 1236,1205 1250,1225 1262,1170 1272,1040 1285,945 1297,980 1315,1040 1325,1000 1340,900 1355,840 1375,835 1390,900 1403,1030 1412,1130 1425,1180 1440,1210 1455,1210 1468,1232 1476,1215 1480,1028 1481,600 1484,350 1494,125 1505,220 1520,330 1535,430 1555,500 1580,570 1605,570 1625,550 1640,545 1660,570 1690,600 1720,650')),
 511:('511',S('85,1020 110,985 125,960 145,905 163,880 180,900 205,925 230,945 250,975 275,970 300,992 318,985 330,940 340,860 350,870 353,1000 358,1100 363,1173 375,1190 395,1190 410,1212 420,1160 425,1080 429,1023 435,700 440,300 450,140 465,220 480,280 495,370 510,480 530,550 560,580 580,590 595,650 615,700 645,715')),
 512:('512',S('945,1115 960,1080 985,1035 1000,990 1015,960 1035,952 1055,975 1075,1010 1085,1060 1092,1110 1098,1160 1105,1220 1120,1262 1140,1272 1165,1260 1195,1235 1230,1218 1255,1220 1275,1240 1285,1285 1300,1300 1315,1285 1325,1230 1330,1160 1335,1114 1345,900 1355,720 1367,650 1385,610 1410,580 1440,575 1465,600 1480,650 1510,680 1545,720')),
 513:('513',S('62,1085 75,1115 95,1135 105,1060 115,1010 130,950 150,930 165,960 175,1020 190,1050 205,1030 235,1045 250,1030 275,1018 295,1030 305,1080 315,1150 325,1195 338,1240 355,1268 365,1255 375,1180 382,1097 390,870 397,730 405,500 413,350 420,290 432,300 440,380 455,500 470,570 500,570 515,640 540,730 570,790')),
}
# the same flight read a second time off another report's chart: (flight, chart, what, x, y)
AGAIN=[(506,(800,[90,275,460,644],[82,268,452,636],{5:1021,0:1210}),'leap',436,1021,'AS-506 fig 17-2'),(506,'508','leap',415,1232,'AS-508 fig 13-1'),
 (507,'508','leap',404,1232,'AS-508 fig 13-1'),(507,'508','fall',347,1388,'AS-508 fig 13-1'),(508,'509','leap',494,1034,'AS-509 fig 13-1'),(508,'509','fall',258,1205,'AS-509 fig 13-1'),
 (509,'510','leap',1361,1028,'AS-510 fig 13-1'),(509,'510','fall',1205,1185,'AS-510 fig 13-1'),(511,'512','leap',1325,1114,'AS-512 fig 13-1'),(511,'512','fall',1254,1285,'AS-512 fig 13-1')]
AS503_TIME=dict(fall_s=55.6,leap_s=71.9,low=-0.55,src='D5-15796-1 (NTRS 20160013592) fig 4-29, printed 4-47, drawn against seconds')
# second total gauge, C149-106, on the other side of the base: (falls below 1, climbs back through 2.5) km; None = never went cold
C149={506:None,507:(12.6,21.9),508:(8.7,18.3),509:(20.0,23.6),510:(13.0,22.5),511:(16.2,21.3),513:(15.3,21.9)}
# neighbours at the same place on the base shield, read off the same reports at one height inside or at the end of the cold spell: (km, glow-only gauge C61 W/cm2, gas probe C50 K)
NEXTDOOR={501:(20,7.6,400),502:(19,21,710),503:(8,6.3,340),504:(20,19,780),505:(19,22,760),506:(17,None,700),507:(17,None,710),509:(11,None,430),510:(17,None,670),511:(17,None,610)}
SPIKE={507:(44.9,44.7),508:(42.6,43.5),509:(43.7,43.0),510:(47.0,46.8),511:(44.6,45.4),512:(45.8,47.0),513:(61.3,62.4)}   # centre engine cutoff: where the chart's spike starts, and the published height
# flame_width.py at five heights: height km, pressure kPa, metres behind the exit where one flame alone is as wide as half the engine spacing (2.31 m), its radius 10 m behind the exit
FLAME=[(5,54.0,'2.30 m at its widest near the exit: just short',1.94),(11.5,21.0,1.26,3.24),(19,6.5,.97,4.75),(25,2.5,.69,5.79)]
# ---------------------------------------------------------------- published flight events: (Mach 1 s, km), (max dynamic pressure s, km, N/cm2), (centre engine cutoff s, km); section 4 of each report
EVENTS={501:((61.4,7.35),(78.4,13.26,3.437),(135.5,49.64)),502:((60.5,7.14),(75.2,12.00,3.755),(144.72,56.07)),503:((61.48,7.35),(78.9,13.43,3.720),(125.93,41.48)),
 504:((68.2,7.86),(85.5,13.76,3.020),(134.34,41.6)),505:((66.8,7.86),(82.6,13.22,3.324),(135.16,43.39)),506:((66.3,7.8),(83.0,13.6,3.52),(135.2,44.0)),
 507:((66.1,7.8),(81.1,12.8,3.27),(135.24,44.7)),508:((68.4,8.1),(81.3,12.5,3.12),(135.18,43.5)),509:((68.0,8.0),(81.0,12.3,3.14),(135.14,43.0)),
 510:((65.0,7.8),(82.0,13.7,3.68),(135.96,46.8)),511:((67.5,7.9),(86.0,14.3,3.48),(137.85,45.4)),512:((67.5,7.99),(82.5,13.06,3.36),(139.30,47.0)),513:((61.0,7.70),(73.5,12.03,3.25),(140.72,62.4))}
NAME={501:'Apollo 4',502:'Apollo 6',503:'Apollo 8',504:'Apollo 9',505:'Apollo 10',506:'Apollo 11',507:'Apollo 12',508:'Apollo 13',509:'Apollo 14',510:'Apollo 15',511:'Apollo 16',512:'Apollo 17',513:'Skylab'}
# one-second tables: seconds, earth-fixed speed m/s, height m. D5-15560-12 (NTRS 19760012111) and D5-15560-13 (NTRS 19760006057), table B-III
T512=np.array([(50,190.8,3907),(52,204.0,4283),(54,217.8,4680),(56,232.2,5100),(58,247.4,5545),(60,263.1,6013),(62,279.6,6506),(64,296.7,7024),(66,314.4,7568),(67.5,328.2,7992),(70,352.0,8731),(72,371.8,9352),(74,392.5,9999),(76,414.1,10674),(78,436.7,11376),(80,460.2,12107),(82.5,491.1,13060),(84,510.4,13653),(86,537.1,14470),(88,564.8,15316),(90,593.7,16191),(92,623.7,17095),(94,654.9,18027),(96,687.3,18988),(98,720.9,19977),(100,755.7,20995),(102,791.8,22040),(104,829.2,23113),(106,867.9,24215),(108,907.8,25344),(110,949.0,26502),(115,1057.7,29522),(120,1175.1,32729),(125,1301.7,36134),(130,1438.3,39742),(135,1585.6,43560)])
T513=np.array([(46,202.1,4007),(48,216.0,4413),(50,230.4,4844),(52,245.5,5301),(54,261.2,5785),(56,277.5,6297),(58,294.6,6837),(60,312.1,7405),(61,321.2,7700),(63,339.6,8313),(65,358.6,8954),(67,378.5,9626),(69,399.3,10329),(71,420.9,11063),(73.5,449.4,12027),(75,467.1,12631),(77,491.7,13466),(79,517.4,14336),(81,544.1,15241),(83,571.9,16184),(85,600.8,17164),(87,630.9,18181),(89,662.2,19238),(91,694.7,20333),(93,728.4,21469),(94,745.7,22052),(96,781.3,23249),(98,818.1,24488),(100,856.1,25769),(102,895.5,27094),(104,936.1,28461),(110,1066.2,32832)])
def air(h):
    """US Standard Atmosphere 1976, 0 to 47 km: pressure Pa, speed of sound m/s"""
    H=6356766*np.asarray(h,float)/(6356766+np.asarray(h,float)); g=9.80665/287.053
    T=np.select([H<11000,H<20000,H<32000],[288.15-.0065*H,216.65+0*H,216.65+.001*(H-20000)],228.65+.0028*(H-32000)); T=np.maximum(T,1)
    p=np.select([H<11000,H<20000,H<32000],[101325*(np.maximum(288.15-.0065*H,1)/288.15)**(g/.0065),22632.06*np.exp(-g*(H-11000)/216.65),5474.889*(np.maximum(216.65+.001*(H-20000),1)/216.65)**(-g/.001)],868.0187*(np.maximum(228.65+.0028*(H-32000),1)/228.65)**(-g/.0028))
    return p,np.sqrt(1.4*287.053*T)
def when(f,h,base=None):
    """seconds at which flight f passed height h km: a one-second table (mean of the two) shifted to agree with the flight's own three published points"""
    if f==512 and base is None: return np.interp(h,T512[:,2]/1e3,T512[:,0])
    if f==513 and base is None: return np.interp(h,T513[:,2]/1e3,T513[:,0])
    a=[]
    for T,g in ((T512,512),(T513,513)):
        if base and g!=base: continue
        hh=np.r_[T[:,2]/1e3,EVENTS[g][2][1]]; tt=np.r_[T[:,0],EVENTS[g][2][0]]; k=np.argsort(hh); i=lambda q:np.interp(q,hh[k],tt[k])
        A=[(e[1],e[0]) for e in EVENTS[f] if e[1]<=max(50,hh.max())]; d=[t-i(q) for q,t in A]; a.append(i(h)+np.interp(h,[q for q,_ in A],d))
    return np.mean(a,0)
HH=np.arange(4,30,.01)
TT={f:when(f,HH) for f in CURVE}
def mach(f):
    """rough Mach number against HH: speed from the climb rate scaled off a one-second table, tied to the published Mach 1 and to Mach at maximum dynamic pressure, still standard air above 20 km. Good to about 0.1"""
    T=T513 if f in(501,502,503,513) else T512; V=np.interp(HH,T[:,2]/1e3,T[:,1]); tb=np.interp(HH,T[:,2]/1e3,T[:,0]); V=V*np.gradient(tb)/np.gradient(TT[f]) if f not in(512,513) else V
    M=V/air(HH*1e3)[1]; (t1,h1),(tq,hq,q),_=EVENTS[f]; k1=1/np.interp(h1,HH,M); kq=np.sqrt(q*1e4/(.7*air(hq*1e3)[0]))/np.interp(hq,HH,M); return M*np.interp(HH,[h1,hq,20],[k1,kq,1])
def cal(c,x,y):
    if isinstance(c,tuple): _,x0,xt,yy=c
    else: x0,xt,yy=CHART[c]['x0'],CHART[c]['xt'],CHART[c]['y']
    v=sorted(yy); w=np.interp(-y,[-yy[k] for k in v],v); lo,hi=yy[0],yy[max(yy)]; s=(lo-y)/(lo-hi) if not isinstance(c,tuple) else (1210-y)/1148
    n=min(len(x0),len(xt)); g=[x0[i]+(xt[i]-x0[i])*s for i in range(n)]; j=int(np.clip(np.searchsorted(g,x)-1,0,n-2)); return 10*(j+(x-g[j])/(g[j+1]-g[j])),w
def events(P):
    """rules of PREDICTION.md: fall = start of the longest stretch below 1 W/cm2; leap = next climb through 5 that stays above 5 (to the end of the hump); low = lowest value of the cold spells"""
    h,w=map(np.array,zip(*P)); H=np.arange(max(h.min(),2.),h.max(),.01); W=np.interp(H,h,w); c=W<1; marked=False
    if not c.any(): c=W<W.min()+.35; marked=True
    d=np.diff(np.r_[0,c.astype(int),0]); a,b=np.where(d==1)[0],np.where(d==-1)[0]; k=np.argmax(b-a); up=[i for i in range(b[k],len(W)) if W[i]>=5 and W[i:].min()>=4.99]
    i=up[0]; below=np.where(W[:i]>=5)[0]; return dict(fall=round(float(H[a[k]]),1),end=round(float(H[b[k]-1]),1),leap=round(float(H[i]),1),low=round(float(W[(H<H[i])].min()),1),peak=round(float(W.max()),0),spells=[[round(float(H[p]),1),round(float(H[q-1]),1)] for p,q in zip(a,b) if q-p>30],never_below_1=marked,last_drop=round(float(H[below[-1]]),1) if len(below) else None)
R={}; PTS={}
for f,(c,P) in CURVE.items(): PTS[f]=[cal(c,*p) for p in P]; R[f]=events(PTS[f]); R[f].update(name=NAME[f],chart=CHART[c]['src'])
rep=[]
for f,c,what,x,y,src in AGAIN: rep.append(dict(flight=f,what=what,first=R[f][what],again=round(cal(c,x,y)[0],1),again_from=src))
inv=lambda f,t:float(np.interp(t,TT[f],HH)); rep+= [dict(flight=503,what=k,first=R[503][k],again=round(inv(503,AS503_TIME[k+'_s']),1),again_from=AS503_TIME['src']) for k in('fall','leap')]
err={w:float(np.sqrt(np.mean([(r['first']-r['again'])**2 for r in rep if r['what']==w])/2)) for w in('fall','leap')}
axis=np.array([a-b for a,b in SPIKE.values()]); err['axis_rms_km_at_centre_cutoff']=float(np.sqrt(np.mean(axis**2)))
F=sorted(CURVE); M={f:mach(f) for f in F}; at=lambda A,h:np.array([np.interp(h[i],HH,A[f]) for i,f in enumerate(F)])
iqr=lambda x,ax=-1:np.subtract(*np.percentile(x,[75,25],axis=ax))/1.349
def resid(h,idx):
    """seconds by which each event misses the moment its flight reached the middle value of the clock"""
    h=np.asarray(h); t=np.array([np.interp(h[i],HH,TT[F[j]]) for i,j in enumerate(idx)]); m=np.array([np.interp(h[i],HH,M[F[j]]) for i,j in enumerate(idx)]); hm,mm=np.median(h),np.median(m)
    return dict(height=t-np.array([np.interp(hm,HH,TT[F[j]]) for j in idx]),seconds=t-np.median(t),mach=t-np.array([np.interp(mm,M[F[j]],TT[F[j]]) for j in idx]))
for f in F: R[f]['second_gauge_leap']=C149[f][1] if C149.get(f) else None
SPIKED=[f for f in F if (R[f]['last_drop'] or 0)>13]
rng=np.random.default_rng(26106); OUT={}
def test(key,err_km,keep=None,n=2000):
    idx0=[i for i,f in enumerate(F) if keep is None or f in keep]; h0=np.array([R[F[i]][key] for i in idx0],float); r=resid(h0,idx0); o={c:dict(sd_s=round(float(v.std(ddof=1)),1),middle_half_s=round(float(iqr(v)),1)) for c,v in r.items()}
    win={'sd':np.zeros(3),'mid':np.zeros(3)}; hs={'sd':0,'mid':0}
    for _ in range(n):
        k=rng.integers(0,len(idx0),len(idx0)); q=resid(np.clip(h0[k]+rng.normal(0,err_km,len(k)),4.1,29.5),[idx0[i] for i in k]); v=np.array(list(q.values()))
        for nm,s in (('sd',v.std(1)),('mid',iqr(v))): win[nm][s.argmin()]+=1; hs[nm]+=s[0]<s[1]
    o['redraws_height_beats_seconds']={a:round(b/n,2) for a,b in hs.items()}; o['redraws_won']={a:dict(zip(r,[round(float(x)/n,2) for x in b])) for a,b in win.items()}
    o['middle']=dict(height_km=round(float(np.median(h0)),1),pressure_kPa=round(float(air(np.median(h0)*1e3)[0]/1e3),1),range_km=[float(h0.min()),float(h0.max())],pressure_range_kPa=[round(float(air(q*1e3)[0]/1e3),1) for q in(h0.max(),h0.min())]); return o
if __name__=='__main__':
    for i,f in enumerate(F):
        for w in('fall','leap'): h=R[f][w]; R[f][w+'_s']=round(float(np.interp(h,HH,TT[f])),1); R[f][w+'_mach']=round(float(np.interp(h,HH,M[f])),2); R[f][w+'_kPa']=round(float(air(h*1e3)[0]/1e3),1)
    chk=dict(seconds_table_512_from_513=round(float(np.abs(when(512,HH[(HH>5)&(HH<25)],513)-TT[512][(HH>5)&(HH<25)]).max()),1),seconds_table_513_from_512=round(float(np.abs(when(513,HH[(HH>5)&(HH<25)],512)-TT[513][(HH>5)&(HH<25)]).max()),1))
    e=err['leap']; OUT=dict(rule='PREDICTION.md, commit 8c31262',flights={str(f):R[f] for f in F},read_twice=rep,reading_error_km={k:round(v,2) for k,v in err.items()},trajectory_check_s=chk,
      leap=test('leap',max(err['leap'],.3)),fall=test('fall',max(err['fall'],.3)),
      after_the_fact=dict(note='seven flights picked by shape: a spike above 5 W/cm2, a second drop above 13 km, then the leap',flights=SPIKED,leap=test('leap',.3,SPIKED),second_drop_through_5=test('last_drop',.3,SPIKED),second_gauge_C149_leap=test('second_gauge_leap',.4,[f for f in C149 if C149[f]])),
      reading_at_17_km={str(f):round(float(np.interp(17,*map(np.array,zip(*PTS[f])))),1) for f in F},
      second_gauge_C149=C149,one_flame=FLAME,next_door=NEXTDOOR,centre_cutoff_axis_check=SPIKE,curves={str(f):[[round(a,2),round(b,2)] for a,b in PTS[f]] for f in F})
    for f in F: print(f,{k:v for k,v in R[f].items() if k not in('chart','name')})
    for r in rep: print(r)
    print(OUT['reading_error_km'],chk)
    for k in('leap','fall'): print(k,json.dumps(OUT[k]))
    print(json.dumps(OUT['after_the_fact']))
    if '--write' in sys.argv: json.dump(OUT,open(os.path.join(HERE,'result.json'),'w'),indent=1)
    if '--write' in sys.argv:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12}); fig,ax=plt.subplots(figsize=(11,6.6),dpi=130); ink,soft='#191919','#666666'
        grp={'early':((503,509),'#f47230'),'late':((501,502,504),'#00b894'),'mid':((505,506,507,508,510,511,512,513),'#257de0')}
        for g in('mid','late','early'):
            for f in grp[g][0]:
                h,w=map(np.array,zip(*PTS[f])); k=h<=29; ax.plot(h[k],w[k],color=grp[g][1],lw=1.4 if g=='mid' else 2.2,alpha=.75 if g=='mid' else 1,solid_joinstyle='round'); ax.plot(R[f]['leap'],5,'o',ms=8,color=grp[g][1],mec='white',mew=1.6,zorder=5)
        ax.axhspan(-2,1,color='#efefef',zorder=0); ax.text(.2,-1.45,'cold: below 1 W/cm2',color=soft,fontsize=11)
        ax.annotate('Apollo 8 leaps\nat 11 km',(11.2,5),(6.0,13.5),color=ink,arrowprops=dict(arrowstyle='-',color=soft,lw=.8)); ax.annotate('Apollo 14\nat 12.5 km',(12.6,9.5),(9.3,18.5),color=ink,arrowprops=dict(arrowstyle='-',color=soft,lw=.8))
        ax.annotate('eight flights\nat 18 to 20.5 km',(18.75,25),(13.2,26.3),color=ink,arrowprops=dict(arrowstyle='-',color=soft,lw=.8)); ax.annotate('Apollo 6, 9 and 4\nat 22 to 25 km',(24.8,5),(25.3,1.9),color=ink,arrowprops=dict(arrowstyle='-',color=soft,lw=.8))
        ax.set_xlim(0,29.2); ax.set_ylim(-2,31.5); ax.set_xlabel('height above the ground, km'); ax.set_ylabel('reading, W/cm2'); ax.grid(color='#e6e6e6',lw=.7); ax.set_axisbelow(True)
        for s in('top','right'): ax.spines[s].set_visible(False)
        ax.set_title('Heat gauge C26-106 on all 13 Saturn V flights: it goes cold, then leaps back',loc='left',fontsize=14,color=ink); fig.text(.01,.008,'Redrawn by eye from the printed charts of the flight reports. Dots: where each curve climbs through 5 W/cm2 to stay.',fontsize=9.5,color=soft)
        fig.tight_layout(rect=(0,.025,1,1)); fig.savefig(os.path.join(HERE,'thirteen.png'))
