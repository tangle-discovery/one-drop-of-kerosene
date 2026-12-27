"""The whole engine at full thrust, as a photograph. Shape: our own CAD (cad/out/f1.glb, made by cad/f1.py). Drawn by hand: the stand, the lamps, the vapour, the metal's marks, and the look of the flame inside our computed outline.
  blender -b -t 0 -P renders/hero.py -- render out.exr width samples seed        one noisy pass; as many as you like, each with its own seed
  blender -b -P renders/hero.py -- develop out.png pass1.exr pass2.exr ...       averages the passes, removes noise, develops
  blender -b -P renders/hero.py -- save hero.blend"""
import bpy,sys,math,os,json,random
from mathutils import Vector,Matrix
H=os.environ.get("F1ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__))); A=sys.argv[sys.argv.index('--')+1:]; mode=A[0]
bpy.ops.wm.read_factory_settings(use_empty=True); sc=bpy.context.scene
def develop(out,files):
    sc.use_nodes=True; t=sc.node_tree; t.nodes.clear(); L=t.links; im=[bpy.data.images.load(os.path.abspath(f)) for f in files]; w,h=0,0; av={}
    for k,i in enumerate(im):
        n=t.nodes.new('CompositorNodeImage'); n.image=i
        o={'c':next(s for s in n.outputs if s.name in('Noisy Image','Combined')),'a':next(s for s in n.outputs if s.name=='Denoising Albedo'),'n':next(s for s in n.outputs if s.name=='Denoising Normal')}
        for q,s in o.items():
            if q in av: m=t.nodes.new('CompositorNodeMixRGB'); m.inputs[0].default_value=1/(k+1); L.new(av[q],m.inputs[1]); L.new(s,m.inputs[2]); av[q]=m.outputs[0]
            else: av[q]=s
    d=t.nodes.new('CompositorNodeDenoise'); d.use_hdr=True; L.new(av['c'],d.inputs[0]); L.new(av['n'],d.inputs[1]); L.new(av['a'],d.inputs[2])
    g=t.nodes.new('CompositorNodeGlare'); g.glare_type='FOG_GLOW'; g.quality='HIGH'; g.threshold=1.6; g.size=9; g.mix=-.80; L.new(d.outputs[0],g.inputs[0])
    ld=t.nodes.new('CompositorNodeLensdist'); ld.inputs[1].default_value=0; ld.inputs[2].default_value=.004; L.new(g.outputs[0],ld.inputs[0]); c=t.nodes.new('CompositorNodeComposite'); L.new(ld.outputs[0],c.inputs[0])
    import re; hdr=open(files[0],'rb').read(4000); i=hdr.find(b'dataWindow\0box2i\0'); x0,y0,x1,y1=__import__('struct').unpack('<4i',hdr[i+21:i+37]); sc.render.resolution_x,sc.render.resolution_y=x1-x0+1,y1-y0+1
    cam=bpy.data.objects.new('c',bpy.data.cameras.new('c')); sc.collection.objects.link(cam); sc.camera=cam
    look(); sc.render.engine='BLENDER_WORKBENCH'; sc.render.filepath=os.path.abspath(out); sc.render.image_settings.file_format='JPEG' if out.endswith('jpg') else 'PNG'; sc.render.image_settings.quality=93; bpy.ops.render.render(write_still=True)
def look():
    sc.view_settings.view_transform='AgX'; sc.view_settings.look='AgX - Medium High Contrast'; sc.view_settings.exposure=float(os.environ.get('EXP','0'))
if mode=='develop': develop(A[1],A[2:]); sys.exit()
import time; T0=time.time()
def lap(x): print('LAP',x,round(time.time()-T0,1),flush=True)
# ---------------------------------------------------------------- the engine: every solid of the CAD, untouched
bpy.ops.import_scene.gltf(filepath=f'{H}/cad/out/f1.glb'); turn=Matrix.Rotation(-math.pi/2,4,'X')
for o in [o for o in bpy.data.objects if not o.parent]: o.matrix_world=turn@o.matrix_world
import re; parts=[o for o in bpy.data.objects if o.type=='MESH']; pid=lambda o: re.sub(r'\.\d+$','',o.data.materials[0].name if o.data.materials else o.name)
for o in parts:
    me=o.data; me.polygons.foreach_set('use_smooth',[True]*len(me.polygons)); 
    if len(me.polygons)>0: me.set_sharp_from_angle(angle=math.radians(32))
N=lambda t,k,**v: (lambda n:[setattr(n,a,b) for a,b in v.items()] and n or n)(t.nodes.new(k))
def ramp(t,fac,stops,mode='LINEAR'):
    r=t.nodes.new('ShaderNodeValToRGB'); r.color_ramp.interpolation=mode; e=r.color_ramp.elements
    while len(e)<len(stops): e.new(.5)
    for q,(p,c) in zip(e,stops): q.position=p; q.color=(*c,1) if len(c)==3 else c
    t.links.new(fac,r.inputs[0]); return r.outputs[0]
def math_(t,op,a,b=None,c=None,clamp=False):
    n=t.nodes.new('ShaderNodeMath'); n.operation=op; n.use_clamp=clamp
    for i,v in enumerate((a,b,c)):
        if v is None: continue
        if hasattr(v,'node'): t.links.new(v,n.inputs[i])
        else: n.inputs[i].default_value=v
    return n.outputs[0]
def noise(t,vec,scale,detail=6,rough=.6,stretch=(1,1,1),dist=0):
    m=t.nodes.new('ShaderNodeMapping'); m.inputs['Scale'].default_value=stretch; t.links.new(vec,m.inputs[0]); n=t.nodes.new('ShaderNodeTexNoise'); n.inputs['Scale'].default_value=scale; n.inputs['Detail'].default_value=detail; n.inputs['Roughness'].default_value=rough; n.inputs['Distortion'].default_value=dist; t.links.new(m.outputs[0],n.inputs['Vector']); return n.outputs[0]
def mixc(t,f,a,b,blend='MIX'):
    m=t.nodes.new('ShaderNodeMix'); m.data_type='RGBA'; m.blend_type=blend; S=[s for s in m.inputs if s.enabled]
    for s,v in zip((m.inputs[0],m.inputs[6],m.inputs[7]),(f,a,b)):
        if hasattr(v,'node'): t.links.new(v,s)
        else: s.default_value=v if s is m.inputs[0] else (*v,1)
    return m.outputs[2]
def metal(name,base,rough,tint=None,frost=0,cast=0,bevel=0,soot=.35,paint=None):
    """real metal: uneven sheen, marks of handling, bright worn edges, dirt run down by water, frost where the oxygen is"""
    m=bpy.data.materials.new(name); m.use_nodes=True; t=m.node_tree; b=t.nodes['Principled BSDF']; g=t.nodes.new('ShaderNodeNewGeometry'); P=g.outputs['Position']
    big=noise(t,P,2.3,8,.62); fine=noise(t,P,38,5,.7); run=noise(t,P,5,6,.6,(1.6,1.6,.16)); col=ramp(t,big,[(.28,tuple(c*.72 for c in base)),(.72,base)])
    if tint: col=mixc(t,math_(t,'MULTIPLY',ramp(t,noise(t,P,1.5,4,.55,(1,1,.8)),[(.30,(0,0,0)),(.55,(1,1,1))]),.9),col,ramp(t,noise(t,P,.9,6,.6),tint),'MIX')
    dirt=ramp(t,run,[(.46,(0,0,0)),(.70,(1,1,1))]); col=mixc(t,math_(t,'MULTIPLY',dirt,soot),col,(.035,.026,.02))
    edge=ramp(t,g.outputs['Pointiness'],[(.505,(0,0,0)),(.56,(1,1,1))]); col=mixc(t,math_(t,'MULTIPLY',edge,.55),col,tuple(min(1,c*1.35+.08) for c in base))
    R=math_(t,'ADD',rough-.13,math_(t,'MULTIPLY',math_(t,'ADD',math_(t,'MULTIPLY',fine,.45),math_(t,'MULTIPLY',big,.55)),.36)); R=math_(t,'SUBTRACT',R,math_(t,'MULTIPLY',edge,.08)); R=math_(t,'ADD',R,math_(t,'MULTIPLY',dirt,.22*soot),clamp=True); M=1.0
    h=math_(t,'ADD',math_(t,'MULTIPLY',fine,.35+cast),math_(t,'MULTIPLY',noise(t,P,140,3,.6),.25+1.4*cast)); bu=t.nodes.new('ShaderNodeBump'); bu.inputs['Strength'].default_value=.10+.35*cast; bu.inputs['Distance'].default_value=.004; t.links.new(h,bu.inputs['Height'])
    if bevel: v=t.nodes.new('ShaderNodeBevel'); v.samples=3; v.inputs[0].default_value=bevel; t.links.new(v.outputs[0],bu.inputs['Normal'])
    if frost:
        up=math_(t,'MULTIPLY_ADD',t.nodes.new('ShaderNodeSeparateXYZ').outputs[2] if 0 else noise(t,P,3.1,9,.66),1,0); f=ramp(t,up,[(.60-.22*frost,(0,0,0)),(.72-.22*frost,(1,1,1))]); col=mixc(t,f,col,(.80,.86,.92)); R=mixc(t,f,R,(.85,.85,.85)); M=math_(t,'SUBTRACT',1,f); bu.inputs['Strength'].default_value=.4
    t.links.new(col,b.inputs['Base Color']); t.links.new(R,b.inputs['Roughness']); t.links.new(bu.outputs[0],b.inputs['Normal'])
    if hasattr(M,'node'): t.links.new(M,b.inputs['Metallic'])
    else: b.inputs['Metallic'].default_value=M
    return m
straw=[(.32,(.55,.42,.24)),(.44,(.50,.27,.13)),(.55,(.30,.17,.24)),(.66,(.18,.22,.38)),(.8,(.50,.45,.38))]      # colours steel takes when heated
MAT={'tube':metal('tubes',(.62,.52,.40),.30,straw,soot=.30),'band':metal('bands',(.50,.46,.42),.34,straw,bevel=.003,soot=.4),'ext':metal('extension',(.42,.36,.31),.42,straw,bevel=.004,soot=.55),'hot':metal('hot section',(.46,.40,.35),.38,straw,bevel=.004,soot=.45),
 'cast':metal('castings',(.66,.67,.68),.42,cast=.6,bevel=.006,soot=.32),'steel':metal('machined',(.62,.62,.64),.24,bevel=.005,soot=.22),'cold':metal('oxygen side',(.68,.70,.72),.36,frost=.62,cast=.3,bevel=.005,soot=.12),'pipe':metal('pipes',(.64,.63,.62),.26,bevel=.003,soot=.25)}
def kind(n):
    if 'tubes' in n: return 'tube'
    if 'hatband' in n or 'jacket' in n: return 'band'
    if n=='nozzle-extension': return 'ext'
    if any(x in n for x in('exhaust-manifold','heat-ex','turbine','gas-gen')): return 'hot'
    if n.startswith('lox') : return 'cold'
    if any(x in n for x in('volute','valve','manifold')): return 'cast'
    if any(x in n for x in('duct','lines','elbow')): return 'pipe'
    return 'steel'
for o in parts: k=kind(pid(o)); o.data.materials.clear(); o.data.materials.append(MAT[k])
lap('engine')
# ---------------------------------------------------------------- the stand: drawn, not from the CAD
def simple(name,c,r,metallic=0,rust=0,bump=.3,scale=6):
    m=bpy.data.materials.new(name); m.use_nodes=True; t=m.node_tree; b=t.nodes['Principled BSDF']; P=t.nodes.new('ShaderNodeNewGeometry').outputs['Position']; n=noise(t,P,scale*.25,9,.65); st=noise(t,P,1.1,8,.6,(1.2,1.2,.10)); col=ramp(t,n,[(.3,tuple(x*.6 for x in c)),(.7,c)])
    if rust: col=mixc(t,ramp(t,noise(t,P,2.6,10,.7),[(.52-.1*rust,(0,0,0)),(.62,(1,1,1))]),col,(.16,.065,.028))
    col=mixc(t,math_(t,'MULTIPLY',ramp(t,st,[(.48,(0,0,0)),(.68,(1,1,1))]),.6),col,tuple(x*.25 for x in c)); t.links.new(col,b.inputs['Base Color']); b.inputs['Metallic'].default_value=metallic; t.links.new(math_(t,'MULTIPLY_ADD',n,.4,r-.2,clamp=True),b.inputs['Roughness'])
    bu=t.nodes.new('ShaderNodeBump'); bu.inputs['Strength'].default_value=bump; bu.inputs['Distance'].default_value=.02; t.links.new(noise(t,P,scale*5,8,.7),bu.inputs['Height']); t.links.new(bu.outputs[0],b.inputs['Normal']); return m
CON=simple('concrete',(.15,.145,.135),.82,bump=.35,scale=4); STE=simple('stand steel',(.13,.135,.14),.55,.35,rust=.8,scale=5); RAIL=simple('rail paint',(.55,.36,.05),.5,0,rust=.4,scale=9); DARK=simple('dark',(.03,.03,.03),.7)
POOL={}       # everything drawn by hand is gathered here, one mesh per material
def put(m,vs,fs): v,f=POOL.setdefault(m.name,([],[])); n=len(v); v.extend(vs); f.extend([tuple(n+k for k in q) for q in fs])
def _cube():
    c=[(x,y,z) for x in (-1,1) for y in (-1,1) for z in (-1,1)]; vs=[(q,a) for q in c for a in range(3)]; ix={k:i for i,k in enumerate(vs)}; F=[]
    for a in range(3):
        o=[k for k in range(3) if k!=a]
        for s in (-1,1): r=[q for q in c if q[a]==s]; r.sort(key=lambda q: math.atan2(q[o[1]],q[o[0]])); r=r if (s>0)==(a!=1) else r[::-1]; F.append([ix[q,a] for q in r])
    for a in range(3):
        o=[k for k in range(3) if k!=a]
        for s in (-1,1):
            for u in (-1,1):
                e=[q for q in c if q[o[0]]==s and q[o[1]]==u]; F.append([ix[e[0],o[0]],ix[e[1],o[0]],ix[e[1],o[1]],ix[e[0],o[1]]])
    for q in c: F.append([ix[q,0],ix[q,1],ix[q,2]])
    return vs,F
CV,CF=_cube()
def box(loc,size,m,rot=(0,0,0),bev=.008):
    from mathutils import Euler
    M=Euler(rot).to_matrix(); l=Vector(loc); h=[x/2 for x in size]; b=min(bev,min(h)*.4); put(m,[tuple(l+M@Vector([s*(h[k]-(0 if k==a else b)) for k,s in enumerate(q)])) for q,a in CV],CF)
def rod(a,b,r,m,seg=16):
    a,b=Vector(a),Vector(b); d=(b-a).normalized(); x=d.orthogonal().normalized(); y=d.cross(x); R=[x*math.cos(2*math.pi*i/seg)*r+y*math.sin(2*math.pi*i/seg)*r for i in range(seg)]
    put(m,[tuple(a+v) for v in R]+[tuple(b+v) for v in R],[(i,(i+1)%seg,seg+(i+1)%seg,seg+i) for i in range(seg)]+[tuple(range(seg))[::-1],tuple(range(seg,2*seg))])
def cone(z0,r0,z1,r1,m,seg=72): put(m,[(r*math.cos(2*math.pi*i/seg),r*math.sin(2*math.pi*i/seg),z) for z,r in((z0,r0),(z1,r1)) for i in range(seg)],[(i,(i+1)%seg,seg+(i+1)%seg,seg+i) for i in range(seg)]+[tuple(range(seg))[::-1],tuple(range(seg,2*seg))])
def pour():
    for n,(v,f) in POOL.items():
        me=bpy.data.meshes.new(n); me.from_pydata(v,[],f); me.update(); me.polygons.foreach_set('use_smooth',[True]*len(me.polygons)); me.set_sharp_from_angle(angle=math.radians(35)); me.materials.append(bpy.data.materials[n]); sc.collection.objects.link(bpy.data.objects.new(n,me))
def ibeam(a,b,h,w,m,up=(0,0,1)):
    a,b=Vector(a),Vector(b); d=(b-a); L=d.length; x=d.normalized(); z=Vector(up); z=(z-x*z.dot(x)).normalized(); y=z.cross(x); q=Matrix((x,y,z)).transposed().to_euler()
    for off,s in ((z*(h/2-.012),(L,w,.024)),(z*-(h/2-.012),(L,w,.024)),(Vector((0,0,0)),(L,.016,h-.04))): box((a+b)/2+off,s,m,q,.004)
random.seed(4)
# view: x to the pumps. The lens stands out along +x, -y; "back" is the way it looks
az=math.radians(float(os.environ.get('AZ','-40'))); out_=Vector((math.cos(az),math.sin(az),0)); side=Vector((-out_.y,out_.x,0)); W=lambda s,d,z: side*s-out_*d+Vector((0,0,z))      # s right, d away from the lens, z up
def wall():
    yaw=math.atan2(side.y,side.x)
    for i in range(-7,8):
        for k in range(-5,4): box(W(i*2.44,7.6+random.uniform(0,.012),k*2.44+.3),(2.425,.4,2.425),CON,(0,0,yaw),.012)
        for k in range(-5,4):
            for dx in (-.8,.8):
                for dz in (-.8,.8): rod(W(i*2.44+dx,7.36,k*2.44+.3+dz),W(i*2.44+dx,7.44,k*2.44+.3+dz),.022,DARK,10)
wall(); V=Vector((0,0,1))
for s in (-4.9,4.9):
    for d in (3.4,): ibeam(W(s,d,-14),W(s,d,9),.44,.42,STE,side)
    ibeam(W(s,-1.6,2.50),W(s,7.4,2.50),.26,.30,STE)
for z in (-4.7,3.3): ibeam(W(-15,3.4,z),W(15,3.4,z),.5,.3,STE)
for a,b in ((-4.9,4.9),(4.9,-4.9)): ibeam(W(a,3.6,-4.5),W(b,3.6,2.7),.2,.2,STE,out_)
# what the engine pushes against: a heavy frame over the gimbal
for d in (-1.0,1.0): ibeam(W(-5.2,d,2.96),W(5.2,d,2.96),.66,.36,STE)
cone(1.80,.52,2.62,1.30,STE); [box((math.cos(k*math.pi/6)*(.52+.39),math.sin(k*math.pi/6)*(.52+.39),2.21),(.05,.035,.86),STE,(0,math.radians(43.5),k*math.pi/6),.004) for k in range(12)]; cone(1.78,.60,1.86,.60,STE); rod((0,0,1.55),(0,0,1.86),.24,MAT['steel'],48)
for i in range(12): c,s_=math.cos(i*math.pi/6),math.sin(i*math.pi/6); rod((.37*c,.37*s_,1.78),(.37*c,.37*s_,1.83),.03,MAT['steel'],6)
for (x,y) in ((.96,-.83),(.96,.83)): [rod((x+.34,y*.80,1.68),(x+.34,y*.80,4.4),.20,MAT['pipe'],48),rod((x+.34,y*.80,1.70),(x+.34,y*.80,1.76),.29,MAT['steel'],48),rod((x+.34,y*.80,2.30),(x+.34,y*.80,2.36),.27,MAT['steel'],48)]      # feed lines run on up from the interface panel
# a walkway with rails 1.07 m high, and a ladder: something the size of people
def walkway(s0,s1,d,z):
    for q in (0,.9): ibeam(W(s0,d+q,z-.1),W(s1,d+q,z-.1),.2,.09,STE)
    n=int((s1-s0)/.055)
    for i in range(n): box(W(s0+(i+.5)*(s1-s0)/n,d+.45,z+.012),(.006,.9,.03),STE,(0,0,math.atan2(side.y,side.x)),0)
    for q in (0,.9):
        for i in range(int((s1-s0)/1.2)+1): rod(W(s0+i*1.2,d+q,z),W(s0+i*1.2,d+q,z+1.07),.021,RAIL)
        for h in (.55,1.07): rod(W(s0,d+q,z+h),W(s1,d+q,z+h),.021,RAIL)
        box(W((s0+s1)/2,d+q,z+.06),((s1-s0),.006,.1),RAIL,(0,0,math.atan2(side.y,side.x)),0)
walkway(-15,-2.55,4.3,-1.35); walkway(2.6,15,4.3,-1.35)
for s in (-13.2,-8.6,-4.9,4.9,8.6,13.2): ibeam(W(s,4.2,-1.56),W(s,7.4,-1.56),.2,.14,STE); rod(W(s,4.4,-1.6),W(s,7.4,-3.2),.045,STE)
for q in (-.22,.22): rod(W(-3.4+q,4.1,-14),W(-3.4+q,4.1,-.2),.024,RAIL)
for i in range(46): rod(W(-3.62,4.1,-13.8+i*.3),W(-3.18,4.1,-13.8+i*.3),.013,RAIL,10)
# hard hat left on the rail post, as on the page the glove
bpy.ops.mesh.primitive_uv_sphere_add(radius=.13,location=W(4.95,4.28,-.20),segments=40,ring_count=20); hat=bpy.context.object; hat.scale=(1.12,.92,.86); HAT=bpy.data.materials.new('hat'); HAT.use_nodes=True; HAT.node_tree.nodes['Principled BSDF'].inputs['Base Color'].default_value=(.85,.83,.78,1); HAT.node_tree.nodes['Principled BSDF'].inputs['Roughness'].default_value=.25; hat.data.materials.append(HAT); bpy.ops.object.shade_smooth()
# ---------------------------------------------------------------- light
def emitter(o,c,s): m=bpy.data.materials.new('e'); m.use_nodes=True; t=m.node_tree; t.nodes.clear(); e=t.nodes.new('ShaderNodeEmission'); e.inputs[0].default_value=(*c,1); e.inputs[1].default_value=s; q=t.nodes.new('ShaderNodeOutputMaterial'); t.links.new(e.outputs[0],q.inputs[0]); o.data.materials.append(m)
fire=float(os.environ.get('FIRE','62')); bpy.ops.mesh.primitive_cone_add(radius1=1.55,radius2=1.35,depth=6.4,location=(0,0,-9.1),vertices=48); fl=bpy.context.object; emitter(fl,(1,.47,.14),fire); fl.visible_camera=False      # the flame's light, standing where its bright part is
bpy.ops.mesh.primitive_cylinder_add(radius=1.6,depth=1.1,location=(0,0,-5.2),vertices=48,end_fill_type='NOTHING'); f2=bpy.context.object; emitter(f2,(1,.42,.13),fire*.35); f2.visible_camera=False
def area(loc,to,size,power,col,spread=180,y=None):
    l=bpy.data.lights.new('a','AREA'); l.energy=power; l.size=size; l.color=col; l.spread=math.radians(spread)
    if y: l.shape='RECTANGLE'; l.size_y=y
    o=bpy.data.objects.new('a',l); o.location=loc; o.rotation_euler=(Vector(to)-Vector(loc)).to_track_quat('-Z','Y').to_euler(); sc.collection.objects.link(o); return o
cold=float(os.environ.get('COLD','1')); top_=(.4,-.3,.2)
area(W(-7.5,-6.0,5.2),top_,1.4,430*cold,(.60,.77,1),38); area(W(5.2,5.4,4.4),(.4,0,.2),.8,420*cold,(.70,.84,1),70)
area(W(-5.5,-3.2,-1.2),(0,0,-1.6),.5,150*cold,(.62,.78,1),120,6.5)          # a long cold strip, for the edge of light on tubes and bell
area(W(3.4,-6.5,-9.2),(0,0,-2.2),5,800,(1,.52,.20),120); area(W(5.6,-1.6,-4.6),(0,0,-2.2),.7,190,(1,.55,.24),140,5)      # fire thrown back by the ground and the wall
lp=W(6.35,6.9,3.55); bpy.ops.mesh.primitive_uv_sphere_add(radius=.075,location=lp); emitter(bpy.context.object,(.86,.93,1),260); rod(lp+Vector((0,0,.08)),lp+Vector((0,0,.5)),.03,STE)
pour()
w=bpy.data.worlds.new('w'); sc.world=w; w.use_nodes=True; w.node_tree.nodes['Background'].inputs[0].default_value=(.10,.14,.22,1); w.node_tree.nodes['Background'].inputs[1].default_value=.035
# ---------------------------------------------------------------- the flame: outline from our gas solution (web.json, sea level), its inside drawn from firing photographs
B=json.load(open(f'{H}/analysis/gas/web.json'))['plumes']['sea_level']['boundary']; ZE=-4.0; top,bot=ZE+.05,ZE-10.5
def vapour():
    bpy.ops.mesh.primitive_cube_add(size=2,location=W(1.0,.9,-.2)); o=bpy.context.object; o.scale=(2.2,2.0,2.7); m=bpy.data.materials.new('vapour'); m.cycles.volume_step_rate=2.4; m.use_nodes=True; t=m.node_tree; t.nodes.clear(); P=t.nodes.new('ShaderNodeNewGeometry').outputs['Position']; tc=t.nodes.new('ShaderNodeTexCoord'); ln=t.nodes.new('ShaderNodeVectorMath'); ln.operation='LENGTH'; t.links.new(tc.outputs['Object'],ln.inputs[0])
    fall=ramp(t,ln.outputs['Value'],[(.25,(1,1,1)),(.98,(0,0,0))]); n=noise(t,P,1.5,9,.66,(1,1,.75),.9); d=math_(t,'MULTIPLY',math_(t,'MULTIPLY',ramp(t,n,[(.50,(0,0,0)),(.74,(1,1,1))]),fall),float(os.environ.get('VAP','.85')))
    s=t.nodes.new('ShaderNodeVolumeScatter'); s.inputs[0].default_value=(.93,.95,1,1); t.links.new(d,s.inputs[1]); s.inputs[2].default_value=.35; k=t.nodes.new('ShaderNodeOutputMaterial'); t.links.new(s.outputs[0],k.inputs['Volume']); o.data.materials.append(m); o.visible_shadow=o.visible_diffuse=o.visible_glossy=False
def steam():
    bpy.ops.mesh.primitive_cube_add(size=2,location=W(0,1.2,-7.7)); o=bpy.context.object; o.rotation_euler=(0,0,math.atan2(side.y,side.x)); o.scale=(9.5,4.2,3.6); m=bpy.data.materials.new('steam'); m.cycles.volume_step_rate=3.2; m.use_nodes=True; t=m.node_tree; t.nodes.clear(); P=t.nodes.new('ShaderNodeNewGeometry').outputs['Position']; tc=t.nodes.new('ShaderNodeTexCoord'); x=t.nodes.new('ShaderNodeSeparateXYZ'); t.links.new(tc.outputs['Object'],x.inputs[0])
    n=noise(t,P,.50,9,.58,(1,1,1.05),.25); lift=math_(t,'MULTIPLY',math_(t,'ABSOLUTE',x.outputs[0]),.26); f=math_(t,'SUBTRACT',math_(t,'ADD',n,lift),math_(t,'MULTIPLY_ADD',x.outputs[2],.34,.50)); d=math_(t,'MULTIPLY',ramp(t,f,[(.10,(0,0,0)),(.17,(1,1,1))]),3.2)
    s=t.nodes.new('ShaderNodeVolumeScatter'); s.inputs[0].default_value=(.86,.84,.82,1); t.links.new(d,s.inputs[1]); s.inputs[2].default_value=.2; k=t.nodes.new('ShaderNodeOutputMaterial'); t.links.new(s.outputs[0],k.inputs['Volume']); o.data.materials.append(m); o.visible_shadow=o.visible_diffuse=o.visible_glossy=False
if os.environ.get('VAP')!='0': vapour(); steam()
def flame():
    bpy.ops.mesh.primitive_cylinder_add(radius=2.9,depth=top-bot,location=(0,0,(top+bot)/2),vertices=40); o=bpy.context.object; m=bpy.data.materials.new('flame'); m.use_nodes=True; t=m.node_tree; t.nodes.clear(); P=t.nodes.new('ShaderNodeNewGeometry').outputs['Position']; x=t.nodes.new('ShaderNodeSeparateXYZ'); t.links.new(P,x.inputs[0])
    r=math_(t,'SQRT',math_(t,'ADD',math_(t,'POWER',x.outputs[0],2),math_(t,'POWER',x.outputs[1],2))); s=math_(t,'SUBTRACT',ZE,x.outputs[2]); u=math_(t,'DIVIDE',s,10.5,clamp=True)
    c=t.nodes.new('ShaderNodeFloatCurve'); q=c.mapping.curves[0]; pts=[(max(0,(ZE-z)/10.5 if z<0 else 0),rr/2.6) for z,rr in zip(B['z'],B['r'])]; pts=[p for p in pts if p[0]<=1][::max(1,len(pts)//14)]
    while len(q.points)<len(pts)+0: q.points.new(.5,.5)
    for a,p in zip(q.points,sorted(pts)): a.location=p
    c.mapping.update(); t.links.new(u,c.inputs['Value']); R=math_(t,'MULTIPLY',c.outputs[0],2.6)
    n1=noise(t,P,1.5,5,.62,(1,1,.30),.6); n2=noise(t,P,4.6,4,.66,(1,1,.22),.4); n3=noise(t,P,11,3,.6,(1,1,.18)); wob=math_(t,'ADD',math_(t,'MULTIPLY',math_(t,'SUBTRACT',n1,.5),.95),math_(t,'MULTIPLY_ADD',math_(t,'SUBTRACT',n2,.5),.46,math_(t,'MULTIPLY',math_(t,'SUBTRACT',n3,.5),.26))); amp=ramp(t,u,[(0,(.05,.05,.05)),(.045,(.30,.30,.30)),(.12,(.80,.80,.80)),(.30,(1,1,1))])
    rho=math_(t,'ADD',math_(t,'DIVIDE',r,R),math_(t,'MULTIPLY',wob,amp))
    # dark sleeve: cool sooty turbine gas on the outside, torn open further down
    keep=math_(t,'SUBTRACT',ramp(t,u,[(0,(.80,.80,.80)),(.08,(.66,.66,.66)),(.24,(.26,.26,.26)),(.45,(0,0,0))]),math_(t,'MULTIPLY',ramp(t,n2,[(.40,(0,0,0)),(.62,(1,1,1))]),ramp(t,u,[(.0,(.30,.30,.30)),(.13,(.95,.95,.95))])),clamp=True)
    skin=math_(t,'MULTIPLY',ramp(t,math_(t,'MULTIPLY',rho,.5),[(.36,(0,0,0)),(.445,(1,1,1)),(.50,(1,1,1)),(.53,(0,0,0))]),keep)
    inside=ramp(t,math_(t,'MULTIPLY',rho,.5),[(.0,(1,1,1)),(.40,(.9,.9,.9)),(.515,(0,0,0))]); edge=math_(t,'MULTIPLY',ramp(t,math_(t,'MULTIPLY',rho,.5),[(.40,(0,0,0)),(.48,(1,1,1)),(.545,(0,0,0))]),ramp(t,u,[(.06,(0,0,0)),(.34,(1,1,1))]))
    hot=math_(t,'MULTIPLY',inside,ramp(t,u,[(0,(.15,.15,.15)),(.06,(.27,.27,.27)),(.16,(.74,.74,.74)),(.30,(1.0,1.0,1.0))])); hot=math_(t,'MULTIPLY',hot,math_(t,'MULTIPLY_ADD',math_(t,'MULTIPLY',n3,n1),3.4,.10)); hot=math_(t,'ADD',hot,math_(t,'MULTIPLY',edge,math_(t,'MULTIPLY_ADD',n2,1.2,.1)))
    col=ramp(t,math_(t,'MULTIPLY',hot,.62),[(0,(1,.17,.003)),(.16,(1,.32,.008)),(.36,(1,.52,.035)),(.66,(1,.72,.16)),(1,(1,.86,.42))]); em=t.nodes.new('ShaderNodeEmission'); t.links.new(col,em.inputs[0]); t.links.new(math_(t,'MULTIPLY',math_(t,'POWER',hot,1.5),float(os.environ.get('GLOW','19'))),em.inputs[1])
    ab=t.nodes.new('ShaderNodeVolumeAbsorption'); ab.inputs[0].default_value=(.42,.17,.06,1); t.links.new(math_(t,'ADD',math_(t,'MULTIPLY',skin,11),math_(t,'MULTIPLY',inside,.9)),ab.inputs[1]); a=t.nodes.new('ShaderNodeAddShader'); t.links.new(em.outputs[0],a.inputs[0]); t.links.new(ab.outputs[0],a.inputs[1]); k=t.nodes.new('ShaderNodeOutputMaterial'); t.links.new(a.outputs[0],k.inputs['Volume']); o.data.materials.append(m)
    o.visible_shadow=o.visible_diffuse=o.visible_glossy=False; m.cycles.volume_sampling='DISTANCE' if hasattr(m.cycles,'volume_sampling') else None
flame(); lap('scene')
# ---------------------------------------------------------------- lens and film
cam=bpy.data.cameras.new('c'); co=bpy.data.objects.new('c',cam); sc.collection.objects.link(co); sc.camera=co; dist=15.5; eye=W(-1.15,-dist,-4.6); tgt=W(-.95,0,-2.45); co.location=eye; co.rotation_euler=(tgt-eye).to_track_quat('-Z','Y').to_euler(); cam.lens=34; cam.dof.use_dof=True; cam.dof.focus_distance=(eye-Vector((.9,-.8,.2))).length; cam.dof.aperture_fstop=.32
sc.render.engine='CYCLES'; C=sc.cycles; C.device='CPU'; C.max_bounces=5; C.diffuse_bounces=2; C.glossy_bounces=4; C.transparent_max_bounces=8; C.volume_bounces=0; C.volume_step_rate=float(os.environ.get('STEP','.35')); C.volume_max_steps=160; C.sample_clamp_indirect=4; C.blur_glossy=.6; C.caustics_reflective=C.caustics_refractive=False; C.use_adaptive_sampling=True; C.adaptive_threshold=.02; C.use_light_tree=True
sc.render.film_transparent=False; sc.render.use_persistent_data=False; look()
if mode=='save': bpy.ops.wm.save_as_mainfile(filepath=os.path.abspath(A[1]),compress=True); sys.exit()
wd,spp,seed=int(A[2]),int(A[3]),int(A[4]); sc.render.resolution_x=wd; sc.render.resolution_y=int(wd*.64); C.samples=spp; C.seed=seed; C.use_denoising=False; sc.view_layers[0].cycles.denoising_store_passes=True
sc.render.image_settings.file_format='OPEN_EXR_MULTILAYER'; sc.render.image_settings.color_depth='16'; sc.render.filepath=os.path.abspath(A[1]); bpy.ops.render.render(write_still=True); print('saved',A[1],flush=True)
