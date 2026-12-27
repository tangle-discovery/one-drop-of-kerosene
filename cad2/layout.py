"""One layout for the whole engine. Units mm. z up the engine axis to the gimbal, throat plane z=0, turbopump on +x.
No. 1 side (gas generator) is -y, No. 2 side (control valve) is +y. The camera usually stands at +x, -y.
Main dimensions are the published ones of cad/f1.py (see its comments: p published, m measured off pictures, a assumed). Lanes and zones are ours, drawn so that builders fit."""
import json,os,math,numpy as np
_b=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'base.json'))); I=25.4; val=_b['vals']
_z=np.array(_b['z']); _w=np.array(_b['wall']); _k=[i for i,q in enumerate(_b['outer']) if q]; _zo=_z[_k]; _o=np.array([_b['outer'][i] for i in _k]); _tw=np.array([_b['tubes'][i] for i in _k])
def wall(z): return np.interp(z,_z,_w)             # hot-gas wall radius, -4003 (exit) to 1028.7
def tubes_out(z): return np.interp(z,_zo,_o)       # outside of the tube bundle, valid for z >= -2286
def tube_wh(z): return np.interp(z,_zo,_tw[:,0]),np.interp(z,_zo,_tw[:,1])      # outside width (round the engine) and depth of one tube
# --- thrust chamber
Z_GIMBAL=1473.2; Z_FLANGE=1028.7; Z_DOME=1054.1; Z_PAD=1214.1; Z_FACE=952.5      # gimbal centre; top of chamber body; injector/dome joint; gimbal seat on the dome; injector face
Z_BIF=-619.8; Z_TUBE_END=-2286.0; Z_JOINT=-2336.8; Z_EXIT=-4003.0; N_TUBES=178   # 178 primary tubes above the split, 356 secondary below
R_FACE=495.3; R_FLANGE=558.8; R_JACKET=527.0; JACKET=(-193,829)                  # jacket shell outside radius and its two ends
BANDS=[(Z_TUBE_END+h*I,hat) for h,hat in ((79.7,0),(75.7,0),(71.6,0),(68.7,1),(63.2,1),(58.4,1),(53.4,1),(48.5,1),(43.3,1),(38.3,1),(34.1,1),(29.7,1),(25.7,1),(21.6,1),(17.6,0),(14.8,0),(11.7,0),(8.4,0),(5.4,0),(2.9,0))]     # tube bands: hat sections 43 wide, 31 high (hat=1); flat straps 33 wide, 5 thick
def outside(z):                                    # outermost chamber surface that others must clear
    return np.maximum(tubes_out(z)+33,np.where((np.asarray(z)>JACKET[0]-30)&(np.asarray(z)<JACKET[1]),R_JACKET+45,0))
FMAN=dict(r=624.8,a=75,z=885)                      # fuel manifold ring round the chamber top (outside radius 700); two inlets at +-y
WELD_BANDS=[(-25,101,594),(635,89,594)]            # faceted 12-sided bands on the jacket: z centre, half height, flat radius; outrigger feet stand on them
# --- turbopump: axis parallel to z through (1270,0)
PX=1270.0; Z_LOX=1264.9; Z_FUEL=922.0; Z_LOXFACE=1493.8; Z_TORUS=348.0; R_TORUS=411.5; A_TORUS=76.2; Z_TURB_OUT=-68.6
PUMP=dict(lox_case_r=316,lox_scroll_r=480,lox_z=(1163,1459),fuel_case_r=331,fuel_scroll_r=500,fuel_z=(456,1162),imp_lox=247.7,imp_fuel=290.2,ind_lox=194.3,ind_fuel=195.6,bore_lox_in=409.4,shaft_r=40.6)
TURB=dict(pitch_r=443.2,h1=63.1,h2=107.3,z1=185.4,zs=137.2,z2=88.9,w=val['w_blade'],n1=int(val['n_b1']),n2=int(val['n_b2']),ns=int(val['n_sv']),nn=int(val['n_nv']),casing_r=505)
GG=dict(x=_b['gg'][0][0],y=_b['gg'][0][1],d=_b['gg'][1],bore_r=91.4,z_top=685.8,z_valve=848.9)     # combustor stands here, turns through an elbow and runs along d into the turbine manifold
HX=_b['hx']                                        # heat exchanger shell sections: (z, x of centre, radius), y=0, top to bottom
MAN={int(k):v for k,v in _b['man'].items()}        # exhaust manifold section by angle from +x: [half height, z of centre, radius of centre]
def man(deg): d=abs((deg+180)%360-180); k=sorted(MAN); return [float(np.interp(d,k,[MAN[q][j] for q in k])) for j in range(3)]
# --- centre lines of the big lines. 1 = -y side, 2 = +y side
LOX_DUCT={s:_b['lox'][s] for s in '12'}; FUEL_DUCT={s:_b['fuel'][s] for s in '12'}; R_LOX_DUCT=(95.8,85.1); R_FUEL_DUCT=(72.6,63.5)     # outside, bore
LOX_BEND=183; FUEL_BEND=142; GG_FUEL_LINE,GG_LOX_LINE=_b['gg_pts']; R_GG_FUEL=33; R_GG_LOX=22.9
VALVE_Y=1054.1; LOX_VALVE=(0,VALVE_Y,Z_LOX); FUEL_VALVE=(0,998.2,Z_FUEL)                         # +-y
PANEL=dict(x=PX,z=(1501.4,1704.8),straight=1314.5,r=391.2)                                      # interface panel: stadium pan, long axis along y, round ends
TRUNNION=[(-898,s*898,231) for s in(-1,1)]; PUMP_PIN=[(PX,s*624.8,477.5) for s in(-1,1)]; ACT_TOP=[(-640,s*640,1760) for s in(-1,1)]      # actuator lower pins, turbopump support pins, actuator upper pins
CONTROL_VALVE=(520.7,800.1,101.6); HYPERGOL=(-768,0,896.6)
# --- joints: (centre, axis pointing downstream, flange radius, bolts, bolt-circle radius, bolt size). Each side makes its own flange up to the joint plane; `owner` also makes gasket, bolts, nuts, lockwire
_gl=(PX-541*GG['d'][0],-541*GG['d'][1],Z_TORUS); _s,_c=math.sin(math.radians(14)),math.cos(math.radians(14))
JOINTS={
 'dome-injector':dict(p=(0,0,Z_DOME),d=(0,0,-1),r=R_FLANGE,n=64,rb=538.5,db=16,owner='dome',sides=('dome','dome')),
 'injector-chamber':dict(p=(0,0,Z_FLANGE),d=(0,0,-1),r=R_FLANGE,n=64,rb=538.5,db=16,owner='dome',sides=('dome','chamber')),
 'gimbal-dome':dict(p=(0,0,Z_PAD),d=(0,0,1),r=272,n=16,rb=246.4,db=20,owner='mounts',sides=('dome','mounts')),
 'lox-valve-dome':[dict(p=(0,s*777.9,Z_LOX),d=(0,-s,0),r=167.6,n=20,rb=148.6,db=13,owner='ducts',sides=('ducts','dome')) for s in(-1,1)],
 'fuel-valve-manifold':[dict(p=(0,s*788.7,Z_FUEL),d=(0,-s,0),r=124.5,n=16,rb=109.2,db=11,owner='ducts',sides=('ducts','chamber')) for s in(-1,1)],
 'lox-pump-outlet':[dict(p=(PX-s*332.7,s*469.9,Z_LOX),d=(0,s,0),r=149.9,n=20,rb=129.5,db=12,owner='ducts',sides=('pump','ducts')) for s in(-1,1)],
 'fuel-pump-outlet':[dict(p=(PX-s*368.3,s*469.9,Z_FUEL),d=(0,s,0),r=121.9,n=18,rb=102.9,db=11,owner='ducts',sides=('pump','ducts')) for s in(-1,1)],
 'fuel-inlet':[dict(p=(PX,s*436.9,665.5),d=(0,-s*_c,-_s),r=188,n=20,rb=175.3,db=11,owner='ducts',sides=('ducts','pump')) for s in(-1,1)],
 'fuel-inlet-top':[dict(p=(PX,s*656.8,1342.1),d=(0,0,-1),r=187.3,n=24,rb=175,db=10,owner='panel',sides=('panel','ducts')) for s in(-1,1)],
 'lox-inlet':dict(p=(PX,0,Z_LOXFACE),d=(0,0,-1),r=264.2,n=36,rb=235,db=11,owner='panel',sides=('panel','pump')),
 'pump-turbine':dict(p=(PX,0,456),d=(0,0,-1),r=310,n=30,rb=295,db=12,owner='turbine',sides=('pump','turbine')),
 'gg-turbine':dict(p=_gl,d=(*GG['d'],0),r=132,n=18,rb=116.8,db=11,owner='gasgen',sides=('gasgen','turbine')),
 'turbine-hx':dict(p=(PX,0,Z_TURB_OUT),d=(0,0,-1),r=565,n=36,rb=541,db=13,owner='hx',sides=('turbine','hx')),
 'hx-manifold':dict(p=(1524,0,-1435.1),d=(0,0,-1),r=340,n=60,rb=325,db=11,owner='exhaust',sides=('hx','exhaust')),
 'manifold-nozzle':dict(p=(0,0,Z_JOINT),d=(0,0,-1),r=1545,n=90,rb=1528,db=11,owner='nozzle',sides=('exhaust','nozzle')),
}
# --- lanes: where the thin stuff runs. angles in degrees from +x, counter-clockwise from above. r = distance from the engine axis
LANES={
 'lines':dict(rings=[dict(z=(60,150),r=(600,660),a=(60,300)),dict(z=(420,520),r=(560,650),a=(60,300)),dict(z=(-420,-330),r='outside(z)+15..70',a=(100,260))],uprights=[dict(a=a,r=(605,700),z=(-150,790)) for a in(80,112,180,222,250,285)],also='down the chamber at 150 and 205 degrees to the exhaust manifold, standing 20..70 off outside(z); along the ducts, 15..60 off their skin, on the side away from +z'),
 'wiring':dict(trunk='from the panel plugs (PANEL, x 1430..1600, |y|<450, z 1500) down behind the pump at x 780..880, |y| 230..420, then round the chamber',rings=[dict(z=(250,350),r=(600,690),a=(55,305)),dict(z=(690,770),r=(560,640),a=(60,300)),dict(z=(-300,-220),r='outside(z)+15..60',a=(80,280))],uprights=[dict(a=a,r=(610,720),z=(-300,1000)) for a in(68,96,160,196,238,268,300)],also='to every sensor boss on the pump, valves and gas generator; stay 20 or more off hot parts'),
}
OWNERS='chamber dome pump turbine gasgen hx exhaust nozzle ducts mounts lines wiring panel blankets'.split()
def polar(r,deg,z): a=math.radians(deg); return np.array([r*math.cos(a),r*math.sin(a),z])
