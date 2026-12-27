"""Pictures of the dense F-1 (cad2). Every solid in cad2/out/*.npz becomes one mesh, every placement one linked object.
  blender -b -t 0 -P renders/scene.py -- <shot> <out.png|jpg> <width> <samples> [seed]
Several outdoor shots in one go load the engine once: scene.py -- hero,firing,close_pump <directory> <width> <samples>. Add _wide to a shot for a 16:10 frame.
shots: hero stand firing cutaway exploded close_pump close_head close_gasgen close_nozzle swatch
The engine comes from the solids; the hall, the lamps, marks on the metal and the inside of the flame are drawn by hand.
cutaway needs the files of renders/cut.py first (python renders/cut.py)."""
import bpy,sys,math,os,json,random,time
import numpy as np
from mathutils import Vector,Matrix,Euler
T0=time.time(); H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); A=sys.argv[sys.argv.index('--')+1:]; SHOTS,OUTF,WD,SPP=A[0].split(','),os.path.abspath(A[1]),*(([int(x) for x in A[2:4]]) if A[0]!='develop' else (0,0)); SHOT=SHOTS[0]; SEED=int(A[4]) if len(A)>4 and SHOT!='develop' else 1
DATA=os.environ.get('CADOUT') or f'{H}/cad2/out'; E=lambda k,d: float(os.environ.get(k,d)); NEAR=any(q.startswith('close') or q=='swatch' for q in SHOTS); CUTD=os.environ.get('CUTOUT',os.path.join(os.path.dirname(os.path.abspath(__file__)),'cut')); CLOSE=NEAR; TINY=E('TINY',0 if NEAR else 4)
def lap(*x): print('LAP',*x,round(time.time()-T0,1),flush=True)
bpy.ops.wm.read_factory_settings(use_empty=True); sc=bpy.context.scene
def film(noisy,normal,albedo,mixin):
    """clean, a trace of glow, a trace of grain left in"""
    t=sc.node_tree; L=t.links; d=t.nodes.new('CompositorNodeDenoise'); d.use_hdr=True; L.new(noisy,d.inputs[0]); L.new(normal,d.inputs[1]); L.new(albedo,d.inputs[2]); mx=t.nodes.new('CompositorNodeMixRGB'); mx.inputs[0].default_value=mixin; L.new(d.outputs[0],mx.inputs[1]); L.new(noisy,mx.inputs[2]); gl=t.nodes.new('CompositorNodeGlare'); gl.glare_type='FOG_GLOW'; gl.quality='HIGH'; gl.threshold=2.2; gl.size=7; gl.mix=-.97; L.new(mx.outputs[0],gl.inputs[0]); k=t.nodes.new('CompositorNodeComposite'); L.new(gl.outputs[0],k.inputs[0])
def look(): sc.view_settings.view_transform='AgX'; sc.view_settings.look='AgX - Medium High Contrast'; sc.view_settings.exposure=E('EXP',0)
if SHOT=='develop':     # develop out.jpg pass1.exr pass2.exr ...
    import struct; files=[os.path.abspath(x) for x in A[2:]]; sc.use_nodes=True; t=sc.node_tree; t.nodes.clear(); av={}
    for k,fn in enumerate(files):
        n=t.nodes.new('CompositorNodeImage'); n.image=bpy.data.images.load(fn); o={'c':next(q for q in n.outputs if q.name in('Noisy Image','Combined')),'a':next(q for q in n.outputs if q.name=='Denoising Albedo'),'n':next(q for q in n.outputs if q.name=='Denoising Normal')}
        for q,v in o.items():
            if q in av: m=t.nodes.new('CompositorNodeMixRGB'); m.inputs[0].default_value=1/(k+1); t.links.new(av[q],m.inputs[1]); t.links.new(v,m.inputs[2]); av[q]=m.outputs[0]
            else: av[q]=v
    film(av['c'],av['n'],av['a'],E('GRAIN',.10)); hdr=open(files[0],'rb').read(4000); i=hdr.find(b'dataWindow\0box2i\0'); x0,y0,x1,y1=struct.unpack('<4i',hdr[i+21:i+37]); sc.render.resolution_x,sc.render.resolution_y=x1-x0+1,y1-y0+1; c=bpy.data.objects.new('c',bpy.data.cameras.new('c')); sc.collection.objects.link(c); sc.camera=c; look(); sc.render.engine='BLENDER_WORKBENCH'; sc.render.filepath=OUTF; sc.render.image_settings.file_format='JPEG' if OUTF.endswith('jpg') else 'PNG'; sc.render.image_settings.quality=92; bpy.ops.render.render(write_still=True); sys.exit()
# ================================================================ shader helpers
def ramp(t,fac,stops,mode='LINEAR'):
    r=t.nodes.new('ShaderNodeValToRGB'); r.color_ramp.interpolation=mode; e=r.color_ramp.elements
    while len(e)<len(stops): e.new(.5)
    for q,(p,c) in zip(e,stops): q.position=p; q.color=(c,c,c,1) if not hasattr(c,'__len__') else (*c,1)
    t.links.new(fac,r.inputs[0]); return r.outputs[0]
def math_(t,op,a,b=None,c=None,clamp=False):
    n=t.nodes.new('ShaderNodeMath'); n.operation=op; n.use_clamp=clamp
    for i,v in enumerate((a,b,c)):
        if v is None: continue
        if hasattr(v,'node'): t.links.new(v,n.inputs[i])
        else: n.inputs[i].default_value=v
    return n.outputs[0]
def vec(t,op,a,b=None,out=0,scale=None):
    n=t.nodes.new('ShaderNodeVectorMath'); n.operation=op
    for i,v in enumerate((a,b)):
        if v is None: continue
        if hasattr(v,'node'): t.links.new(v,n.inputs[i])
        else: n.inputs[i].default_value=v
    if scale is not None:
        if hasattr(scale,'node'): t.links.new(scale,n.inputs['Scale'])
        else: n.inputs['Scale'].default_value=scale
    return n.outputs['Value' if out else 'Vector']
def noise(t,v,scale,detail=4,rough=.6,stretch=None,dist=0):
    if stretch: v=vec(t,'MULTIPLY',v,stretch)
    n=t.nodes.new('ShaderNodeTexNoise'); n.inputs['Scale'].default_value=scale; n.inputs['Detail'].default_value=detail; n.inputs['Roughness'].default_value=rough; n.inputs['Distortion'].default_value=dist; t.links.new(v,n.inputs['Vector']); return n.outputs[0]
def mixc(t,f,a,b,blend='MIX'):
    m=t.nodes.new('ShaderNodeMix'); m.data_type='RGBA'; m.blend_type=blend
    for i,v in zip((0,6,7),(f,a,b)):
        if hasattr(v,'node'): t.links.new(v,m.inputs[i])
        else: m.inputs[i].default_value=v if i==0 else (*v,1)
    return m.outputs[2]
def obattr(t,name): n=t.nodes.new('ShaderNodeAttribute'); n.attribute_type='OBJECT'; n.attribute_name=name; return n.outputs['Vector']
HEAT=[(.30,(.36,.335,.295)),(.44,(.37,.31,.21)),(.54,(.27,.19,.12)),(.62,(.20,.15,.13)),(.69,(.17,.15,.18)),(.78,(.19,.20,.245)),(.90,(.33,.31,.285))]       # colours steel takes when heated: straw, brown, violet, blue, grey; muted
def full(name,base,rough,metal=1.,cast=0.,turned=0.,heat=0.,stain=.55,edge=.6,bevel=.0014,var=.16,cloud=.22,chip=None,weave=0.,crinkle=0.,streak=0.,coat=0.,worn=(.70,.69,.67),grime=(.020,.016,.012),rv=.16):
    """one real surface. Rays from the lens see all of it; reflected rays see a plain version (cheap)."""
    m=bpy.data.materials.new(name); m.use_nodes=True; t=m.node_tree; L=t.links; t.nodes.clear(); out=t.nodes.new('ShaderNodeOutputMaterial'); b=t.nodes.new('ShaderNodeBsdfPrincipled'); s=t.nodes.new('ShaderNodeBsdfPrincipled'); lp=t.nodes.new('ShaderNodeLightPath'); mx=t.nodes.new('ShaderNodeMixShader')
    L.new(lp.outputs['Is Camera Ray'],mx.inputs[0]); L.new(s.outputs[0],mx.inputs[1]); L.new(b.outputs[0],mx.inputs[2]); L.new(mx.outputs[0],out.inputs[0])
    s.inputs['Base Color'].default_value=(*[c*.85 for c in base],1); s.inputs['Roughness'].default_value=min(1,rough+.08); s.inputs['Metallic'].default_value=metal
    g=t.nodes.new('ShaderNodeNewGeometry'); P=g.outputs['Position']; oi=t.nodes.new('ShaderNodeObjectInfo'); rnd=oi.outputs['Random']
    big=noise(t,P,3.1,3,.62); fine=noise(t,P,47,3,.68); k=math_(t,'MULTIPLY_ADD',rnd,2*var,1-var); k=math_(t,'MULTIPLY',k,math_(t,'MULTIPLY_ADD',math_(t,'SUBTRACT',big,.5),2.6*cloud,1)); col=vec(t,'SCALE',base,scale=k)
    if heat:
        f=math_(t,'ADD',math_(t,'MULTIPLY',noise(t,P,1.15,3,.55,(1,1,1.5)),1.15),math_(t,'MULTIPLY_ADD',rnd,.14,-.13)); col=mixc(t,heat,col,ramp(t,f,HEAT))
    if streak: col=mixc(t,math_(t,'MULTIPLY',ramp(t,noise(t,P,9,3,.65,(1,1,.05)),[(.45,0),(.70,1)]),streak),col,tuple(c*.35 for c in base))
    if metal>.5 and not crinkle: wp=ramp(t,noise(t,vec(t,'ADD',vec(t,'SCALE',t.nodes.new('ShaderNodeTexCoord').outputs['Object'],scale=1),vec(t,'SCALE',(9.37,4.11,6.73),scale=rnd)),13,2,.5),[(.50,0),(.68,1)]); col=mixc(t,math_(t,'MULTIPLY',wp,.38),col,mixc(t,1.,col,(.80,.62,.43),'MULTIPLY'))
    # crease dirt: dust and old oil sit where faces meet
    ao=t.nodes.new('ShaderNodeAmbientOcclusion'); ao.samples=1; ao.inputs['Distance'].default_value=.035 if CLOSE else .05; dirt=ramp(t,math_(t,'ADD',math_(t,'SUBTRACT',1,ao.outputs['AO']),math_(t,'MULTIPLY_ADD',fine,.7,-.35)),[(.30,0),(.80,1)]); dirt=math_(t,'MULTIPLY',dirt,stain); smear=math_(t,'MULTIPLY',ramp(t,noise(t,P,6.5,4,.7,(1.3,1.3,.5)),[(.54,0),(.72,1)]),.30*stain); dirt=math_(t,'ADD',dirt,smear,clamp=True)
    N=g.outputs['Normal']; R=math_(t,'MULTIPLY_ADD',math_(t,'SUBTRACT',fine,.5),rv,rough); R=math_(t,'MULTIPLY_ADD',math_(t,'SUBTRACT',big,.5),rv*1.3,R); M=metal
    if bevel and NEAR:
        v=t.nodes.new('ShaderNodeBevel'); v.samples=1; v.inputs[0].default_value=bevel if CLOSE else bevel*2.2; N0=N; N=v.outputs[0]
        if edge: ed=ramp(t,math_(t,'SUBTRACT',1,vec(t,'DOT_PRODUCT',N0,N,1)),[(.012,0),(.09,1)]); ed=math_(t,'MULTIPLY',ed,ramp(t,fine,[(.38,.15),(.58,1)])); e=math_(t,'MULTIPLY',ed,edge); col=mixc(t,e,col,worn); R=math_(t,'MULTIPLY_ADD',e,-.12,R); M=math_(t,'MAXIMUM',metal,e) if metal<1 else 1.
    if chip:       # paint gone in spots down to metal
        cf=ramp(t,noise(t,P,21,4,.72),[(.655,0),(.67,1)]); col=mixc(t,cf,col,chip); M=math_(t,'MAXIMUM',M,cf)
    col=mixc(t,math_(t,'MULTIPLY',dirt,.85),col,grime); R=math_(t,'MULTIPLY_ADD',dirt,.25,R,clamp=True); M=math_(t,'MULTIPLY',M,math_(t,'MULTIPLY_ADD',dirt,-.8,1))
    h=[]; tc=t.nodes.new('ShaderNodeTexCoord').outputs['Object']
    if cast>=.8 and NEAR: gp=ramp(t,noise(t,P,26,1,.5),[(.635,0),(.675,1)]); R=math_(t,'MULTIPLY_ADD',gp,-.15,R); col=mixc(t,math_(t,'MULTIPLY',gp,.45),col,tuple(min(1,c*1.6) for c in base))
    if cast: h.append((noise(t,P,330 if CLOSE else 160,2,.62),cast)); h.append((noise(t,P,55,2,.5),cast*1.2))
    if turned:      # tool rings round the part's own axis (axis and centre are worked out from its shape on loading)
        ax=obattr(t,'ax'); d=vec(t,'SUBTRACT',tc,obattr(t,'ct')); rad=vec(t,'SUBTRACT',d,vec(t,'SCALE',ax,scale=vec(t,'DOT_PRODUCT',d,ax,1))); r=vec(t,'LENGTH',rad,out=1); z=vec(t,'DOT_PRODUCT',d,ax,1); cx=t.nodes.new('ShaderNodeCombineXYZ'); L.new(r,cx.inputs[0]); L.new(z,cx.inputs[1]); n=noise(t,cx.outputs[0],900 if CLOSE else 350,2,.7); h.append((n,turned)); tg=vec(t,'CROSS_PRODUCT',ax,rad); vt=t.nodes.new('ShaderNodeVectorTransform'); vt.vector_type='VECTOR'; vt.convert_from='OBJECT'; vt.convert_to='WORLD'; L.new(tg,vt.inputs[0]); L.new(vt.outputs[0],b.inputs['Tangent']); b.inputs['Anisotropic'].default_value=.55; R=math_(t,'MULTIPLY_ADD',math_(t,'SUBTRACT',n,.5),.12,R)
    if weave:       # over-under wires at 45 degrees, laid on by the way the face looks
        kf=math.pi/(.0026 if NEAR else .02)*.707; sx=t.nodes.new('ShaderNodeSeparateXYZ'); L.new(tc,sx.inputs[0]); X,Y,Z=sx.outputs; nn=t.nodes.new('ShaderNodeSeparateXYZ'); tn=t.nodes.new('ShaderNodeTexCoord').outputs['Normal']; L.new(vec(t,'ABSOLUTE',tn),nn.inputs[0]); a1=a2=None
        for (u,v_),nw in (((Y,Z),nn.outputs[0]),((X,Z),nn.outputs[1]),((X,Y),nn.outputs[2])):
            p1=math_(t,'SINE',math_(t,'MULTIPLY',math_(t,'ADD',u,v_),kf)); p2=math_(t,'SINE',math_(t,'MULTIPLY',math_(t,'SUBTRACT',u,v_),kf)); ov=math_(t,'GREATER_THAN',math_(t,'MULTIPLY',p1,p2),0); q=math_(t,'ADD',math_(t,'MULTIPLY',math_(t,'ABSOLUTE',p1),ov),math_(t,'MULTIPLY',math_(t,'ABSOLUTE',p2),math_(t,'SUBTRACT',1,ov))); w6=math_(t,'POWER',nw,6); q=math_(t,'MULTIPLY',q,w6); a1=q if a1 is None else math_(t,'ADD',a1,q); a2=w6 if a2 is None else math_(t,'ADD',a2,w6)
        wv=math_(t,'DIVIDE',a1,math_(t,'MAXIMUM',a2,1e-4)); h.append((wv,weave*.6)); col=mixc(t,ramp(t,wv,[(.1,.65),(.6,0)]),col,tuple(c*.25 for c in base))
    if crinkle:     # crumpled film: flat facets with sharp folds, three sizes
        tilt=None
        for size,am in ((.022,.34),(.008,.40),(.0035,.28)): v=t.nodes.new('ShaderNodeTexVoronoi'); v.inputs['Scale'].default_value=1/size; L.new(P,v.inputs['Vector']); q=vec(t,'SCALE',vec(t,'SUBTRACT',v.outputs['Color'],(.5,.5,.5)),scale=am); tilt=q if tilt is None else vec(t,'ADD',tilt,q)
        N=vec(t,'NORMALIZE',vec(t,'ADD',g.outputs['Normal'],tilt)); h.append((math_(t,'ABSOLUTE',math_(t,'SUBTRACT',noise(t,P,30,2,.5,None,1.2),.5)),4.))
    if not h: h.append((fine,.25))
    s0=None
    for a,k in h: q=math_(t,'MULTIPLY',a,k); s0=q if s0 is None else math_(t,'ADD',s0,q)
    bu=t.nodes.new('ShaderNodeBump'); bu.inputs['Strength'].default_value=.55 if CLOSE else .35; bu.inputs['Distance'].default_value=.0009 if CLOSE else .0016; L.new(s0,bu.inputs['Height']); L.new(N,bu.inputs['Normal']); L.new(bu.outputs[0],b.inputs['Normal'])
    L.new(col,b.inputs['Base Color']); L.new(R,b.inputs['Roughness'])
    if hasattr(M,'node'): L.new(M,b.inputs['Metallic'])
    else: b.inputs['Metallic'].default_value=M
    if coat: b.inputs['Coat Weight'].default_value=coat; b.inputs['Coat Roughness'].default_value=.25
    return m
# ================================================================ one surface per MATS name, some with a variant by subsystem. Colours and roughness: table at the end of cad2/LOOK.md, sampled from photographs
D=dict; RED=(.45,.045,.02)
SPEC=D(
 cast=D(base=(.45,.47,.47),rough=.56,cast=.9,stain=.6,bevel=.003,edge=.35),
 pump_cast=D(base=(.22,.225,.25),rough=.55,cast=1.,stain=.75,bevel=.003,edge=.4),
 cast_dome=D(base=(.48,.47,.45),rough=.42,cast=.4,stain=.55,bevel=.003,edge=.4,cloud=.35),
 jacket=D(base=(.27,.25,.22),rough=.42,cast=.3,stain=.55,edge=.4,cloud=.3,heat=.15),
 machined=D(base=(.60,.60,.595),rough=.36,turned=.5,stain=.5,edge=.45),
 ground=D(base=(.68,.68,.68),rough=.22,turned=.12,stain=.25,edge=.3,cloud=.1),
 steel=D(base=(.44,.445,.46),rough=.38,cast=.25,stain=.6,edge=.5),
 black_steel=D(base=(.03,.03,.035),rough=.35,turned=.25,stain=.35,edge=.95,worn=(.45,.45,.45),bevel=.002),
 silver_paint=D(base=(.50,.51,.53),rough=.40,cast=.3,stain=.55,edge=.2,cloud=.18),
 bolt=D(base=(.36,.355,.35),rough=.32,stain=.6,edge=.6,var=.30,cloud=.1,bevel=.0009),
 tube_inconel=D(base=(.24,.22,.195),rough=.46,heat=.14,stain=.75,edge=0,bevel=0,var=.22,streak=.35),
 braze=D(base=(.21,.175,.125),rough=.44,heat=.3,cast=.3,stain=.5,edge=0,bevel=0),
 hot=D(base=(.33,.31,.28),rough=.40,heat=.34,cast=.18,stain=.6,edge=.35,bevel=.002,streak=.35,cloud=.4,var=.25),
 bronzed=D(base=(.30,.285,.262),rough=.40,heat=.40,cast=.12,stain=.75,edge=.35,bevel=.002,cloud=.45,streak=.3,var=.30),
 shingle=D(base=(.165,.148,.128),rough=.44,heat=.14,cast=.22,stain=.5,edge=.35,streak=.6,cloud=.4,var=.25),
 hoop=D(base=(.40,.375,.34),rough=.46,heat=.12,stain=.55,edge=.5,streak=.25), band=D(base=(.36,.34,.31),rough=.43,heat=.12,stain=.6,edge=.5,cloud=.25,var=.10),
 copper=D(base=(.62,.30,.16),rough=.28,stain=.45,edge=.3), bronze=D(base=(.50,.34,.17),rough=.30,turned=.3,stain=.4,edge=.4),
 stainless=D(base=(.42,.40,.365),rough=.40,stain=.45,edge=.35,var=.16,bevel=.0009), aluminium=D(base=(.46,.46,.44),rough=.40,stain=.5,edge=.45,cast=.12),
 bright=D(base=(.62,.61,.59),rough=.13,stain=.35,edge=.3),
 painted_grey=D(base=(.24,.26,.28),rough=.48,metal=0.,stain=.55,edge=.55,cast=.25,chip=(.45,.45,.45)), painted_blue=D(base=(.21,.24,.31),rough=.48,metal=0.,stain=.5,edge=.5,cast=.25,chip=(.45,.45,.45),coat=.15), painted_white=D(base=(.62,.64,.60),rough=.48,metal=0.,stain=.55,edge=.35,chip=(.40,.40,.40)),
 red=D(base=RED,rough=.48,metal=0.,stain=.45,edge=.2,worn=(.55,.25,.2),coat=.15), boot=D(base=RED,rough=.55,metal=0.,stain=.45,edge=0,bevel=0,cast=.3),
 rubber=D(base=(.025,.025,.03),rough=.62,metal=0.,stain=.35,edge=0,bevel=0,cast=.3,grime=(.07,.062,.05)), teflon=D(base=(.66,.65,.60),rough=.40,metal=0.,stain=.4,edge=0,bevel=0),
 braid=D(base=(.52,.51,.49),rough=.35,weave=1.2,stain=.75,edge=0,bevel=0),
 cable=D(base=(.025,.025,.03),rough=.52,metal=0.,stain=.35,edge=0,bevel=0,var=.4,grime=(.08,.07,.055)), cable_tan=D(base=(.40,.30,.17),rough=.55,metal=0.,stain=.55,edge=0,bevel=0,var=.25), tape=D(base=(.50,.48,.44),rough=.66,metal=0.,stain=.7,edge=0,bevel=0,cast=.4),
 connector=D(base=(.13,.14,.04),rough=.38,metal=.5,stain=.4,edge=.7),
 foil=D(base=(.55,.45,.28),rough=.22,crinkle=1.,stain=.35,edge=0,bevel=0,cloud=.12), cloth=D(base=(.42,.37,.28),rough=.85,metal=0.,weave=1.,stain=.6,edge=0,bevel=0),
 plate=D(base=(.60,.60,.58),rough=.30,stain=.95,edge=.3,cast=.1), glass=D(base=(.35,.45,.45),rough=.06,metal=0.,stain=.2,edge=0), ceramic=D(base=(.70,.68,.62),rough=.30,metal=0.,stain=.3,edge=0), gold=D(base=(.70,.48,.18),rough=.22,stain=.2,edge=0),
 white_wrap=D(base=(.62,.64,.60),rough=.80,metal=0.,stain=.6,edge=0,bevel=0,cast=.7,cloud=.14,streak=.12), stencil=D(base=(.02,.02,.02),rough=.6,metal=0.,stain=.1,edge=0,bevel=0),
 structural=D(base=(.17,.175,.17),rough=.55,metal=0.,stain=.7,edge=.35,cast=.3,cloud=.35,streak=.5,chip=(.12,.055,.03),worn=(.15,.08,.05)), galvanised=D(base=(.42,.43,.44),rough=.50,stain=.6,edge=.2,cloud=.35,cast=.3,streak=.35), corrugated=D(base=(.36,.37,.37),rough=.50,metal=.7,stain=.6,edge=0,bevel=0,cloud=.35,cast=.3,streak=.6), fire_red=D(base=(.36,.022,.015),rough=.42,metal=0.,stain=.6,edge=.2,cloud=.25,streak=.4,chip=(.10,.05,.03),worn=(.4,.2,.15)), yellow_paint=D(base=(.56,.36,.04),rough=.48,metal=0.,stain=.6,edge=.4,cloud=.25,streak=.3,chip=(.12,.06,.03),worn=(.2,.12,.08)), deck=D(base=(.15,.145,.135),rough=.72,metal=0.,stain=.6,edge=.2,cast=1.,cloud=.6,streak=0), lamp=D(base=(.75,.78,.78),rough=.10,metal=0.,stain=.2,edge=0,coat=.6), rope=D(base=(.30,.22,.13),rough=.85,metal=0.,weave=.8,stain=.6,edge=0,bevel=0),
 cutred=D(base=(.40,.022,.012),rough=.36,metal=0.,stain=.12,edge=0,bevel=0,var=.05,cloud=.08,coat=.35), cutbare=D(base=(.66,.655,.64),rough=.22,turned=.2,stain=.12,edge=0,bevel=0,var=.05,cloud=.06))
_M={}
def mat(k):
    if k not in _M: _M[k]=full(k,**SPEC.get(k,SPEC['steel']))
    return _M[k]
def pick(mod,name,m):
    if m=='cast': return 'pump_cast' if mod in('pump','turbine') else 'cast_dome' if mod=='dome' else 'jacket' if mod=='chamber' else 'cast'
    if m=='steel' and mod=='mounts': return 'black_steel' if any(q in name for q in('gimbal','yoke','jaw')) else 'silver_paint'
    if mod=='nozzle' and m in('hot','stainless','steel') : return 'hoop'
    if mod=='chamber': 
        if any(q in name for q in('band','hat','strap','finger','bow')) and m in('hot','steel','stainless','tube_inconel'): return 'band'
        if 'jacket' in name or m=='hot': return 'jacket'
    if mod=='exhaust' and m=='hot': return 'bronzed'
    if m=='stainless' and any(q in name for q in('shell','barrel')): return 'bright'
    return m
# ================================================================ loading the solids
def mkmesh(name,v,f,mats,ix=None):
    me=bpy.data.meshes.new(name); n=len(f); me.vertices.add(len(v)); me.vertices.foreach_set('co',(v*.001).astype('f4').ravel()); me.loops.add(3*n); me.loops.foreach_set('vertex_index',f.astype('i4').ravel()); me.polygons.add(n); me.polygons.foreach_set('loop_start',np.arange(0,3*n,3,dtype='i4')); me.polygons.foreach_set('use_smooth',np.ones(n,bool))
    for m in mats: me.materials.append(m)
    if ix is not None: me.polygons.foreach_set('material_index',ix.astype('i4'))
    me.update(calc_edges=True); me.set_sharp_from_angle(angle=math.radians(32)); f=f[::max(1,n//4000)]; p=v[f]*.001; c=p.mean(1); a=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)+1e-12; o=(c*a[:,None]).sum(0)/a.sum(); q=c-o; w,e=np.linalg.eigh((q*a[:,None]).T@q); i=2 if abs(w[1]-w[0])<.12*w[1] and w[2]>w[1]*1.05 else 0
    if abs(w[2]-w[1])<.12*w[2]: i=0
    me['ax']=[float(x) for x in e[:,i]]; me['ct']=[float(x) for x in o]; return me
PLACED,STAND,HALLO,SHIFT=[],[],[],[]
OFFS={}      # exploded: subsystem -> shift in m, or a function of the placement centre
ENG=bpy.data.collections.new('engine'); sc.collection.children.link(ENG); BB=[np.full(3,1e9),np.full(3,-1e9)]; TOPZ=[1.6]; COUNT=[0,0]
KEY={}
def load(only=None,skip=()):
    for fn in sorted(os.listdir(DATA)) if os.path.isdir(DATA) else []:
        if not fn.endswith('.npz') or '.tmp' in fn: continue
        mod=fn[:-4]
        if only and mod not in only or mod in skip: continue
        try:
            z=np.load(f'{DATA}/{fn}'); meta=json.loads(str(z['meta']))
            for k,q in enumerate(meta['parts']):
                v,f,X=z[f'v{k}'],z[f'f{k}'],z[f'm{k}']
                if len(f)==0 or len(X)==0 or not np.isfinite(v).all(): continue
                if TINY and np.linalg.norm(np.ptp(v,axis=0))<TINY*1.8: continue       # too small to see from 50 m
                key=pick(mod,q['name'],q['mat']); ms=[mat(key)]; ix=None
                me=mkmesh(f"m{len(bpy.data.meshes):06d}",v,f,ms,ix); c=v.mean(0); lo,hi=v.min(0),v.max(0); C8=np.array([[x,y,w] for x in(lo[0],hi[0]) for y in(lo[1],hi[1]) for w in(lo[2],hi[2])])
                X=X.astype(float); CC=X[:,:3,:3]@c+X[:,:3,3]; W8=(np.einsum('nij,kj->nki',X[:,:3,:3],C8)+X[:,None,:3,3])*.001; X[:,:3,3]*=.001; n0=COUNT[0]; off=OFFS.get(mod)
                if mod!='stand': BB[0]=np.minimum(BB[0],W8.min((0,1))); BB[1]=np.maximum(BB[1],W8.max((0,1)))
                if mod=='mounts': h=np.hypot(CC[:,0],CC[:,1])<150; TOPZ.extend([float(W8[h][:,:,2].max())] if h.any() else [])
                for jj,M in enumerate(X.tolist()): o=bpy.data.objects.new(f'p{COUNT[0]:06d}',me); o.matrix_world=Matrix(M); ENG.objects.link(o); KEY[mod,k,jj]=o; COUNT[0]+=1; (STAND if mod=='stand' else PLACED).append(o)
                if off is not None: SHIFT.extend(zip(PLACED[-len(X):],[off(q) for q in CC] if callable(off) else [off]*len(X)))
                COUNT[1]+=len(f)*len(X)
        except Exception as x: print('SKIP',fn,repr(x)[:200],flush=True); continue
        lap('loaded',mod,COUNT)
CUTS,GONE=[],[]
def load_cut():
    """the pieces renders/cut.py sliced, and which whole ones to hide for them"""
    for fn in sorted(os.listdir(CUTD)):
        if not fn.endswith('.npz') or '.tmp' in fn: continue
        try:
            mod=fn[:-4]; z=np.load(f'{CUTD}/{fn}'); meta=json.loads(str(z['meta'])); GONE.extend(KEY[mod,int(a),int(b)] for a,b in z['gone'] if (mod,int(a),int(b)) in KEY)
            for k,q in enumerate(meta['parts']):
                v,f=z[f'v{k}'],z[f'f{k}']; key=pick(mod,q['name'],q['mat']); me=mkmesh(f'c{len(CUTS):05d}',v,f,[mat(key),mat('cutbare' if q['mat'] in('ground','bolt','copper','bronze','gold','machined') else key if q['mat'] in('rubber','boot','teflon','cable','cable_tan','tape','braid','foil','cloth','ceramic','glass') else 'cutred')],z[f'c{k}']); o=bpy.data.objects.new(me.name,me); o.location.z=-4000; ENG.objects.link(o); CUTS.append(o)
        except Exception as x: print('SKIP cut',fn,repr(x)[:200],flush=True)
    lap('cut pieces',len(CUTS),'hidden',len(GONE))
# ================================================================ things drawn by hand: the hall
def simple(name,c,r,metallic=0,rust=0,bump=.3,scale=6,drip=.6):
    m=bpy.data.materials.new(name); m.use_nodes=True; t=m.node_tree; b=t.nodes['Principled BSDF']; P=t.nodes.new('ShaderNodeNewGeometry').outputs['Position']; n=noise(t,P,scale*.25,7,.65); st=noise(t,P,1.1,6,.6,(1.2,1.2,.10)); col=ramp(t,n,[(.3,tuple(x*.6 for x in c)),(.7,c)])
    if rust: col=mixc(t,ramp(t,noise(t,P,2.6,8,.7),[(.54-.1*rust,0),(.64,1)]),col,(.13,.055,.025))
    col=mixc(t,math_(t,'MULTIPLY',ramp(t,st,[(.48,0),(.68,1)]),drip),col,tuple(x*.25 for x in c)); t.links.new(col,b.inputs['Base Color']); b.inputs['Metallic'].default_value=metallic; t.links.new(math_(t,'MULTIPLY_ADD',n,.4,r-.2,clamp=True),b.inputs['Roughness'])
    bu=t.nodes.new('ShaderNodeBump'); bu.inputs['Strength'].default_value=bump; bu.inputs['Distance'].default_value=.012; t.links.new(noise(t,P,scale*5,6,.7),bu.inputs['Height']); t.links.new(bu.outputs[0],b.inputs['Normal']); return m
def floormat():
    m=bpy.data.materials.new('floor'); m.use_nodes=True; t=m.node_tree; b=t.nodes['Principled BSDF']; P=t.nodes.new('ShaderNodeNewGeometry').outputs['Position']; a=noise(t,P,.55,8,.66); f=noise(t,P,13,6,.72); sp=noise(t,P,1.7,8,.62,None,1.1); col=ramp(t,a,[(.30,(.060,.058,.055)),(.70,(.150,.146,.138))]); col=mixc(t,ramp(t,f,[(.35,0),(.75,.55)]),col,(.19,.18,.165)); col=mixc(t,ramp(t,sp,[(.57,0),(.66,.75)]),col,(.022,.020,.018)); t.links.new(col,b.inputs['Base Color'])
    R=math_(t,'ADD',ramp(t,a,[(.36,.20),(.62,.46)]),math_(t,'MULTIPLY_ADD',f,.34,-.12)); R=math_(t,'SUBTRACT',R,ramp(t,sp,[(.58,0),(.68,.13)]),clamp=True); t.links.new(R,b.inputs['Roughness']); bu=t.nodes.new('ShaderNodeBump'); bu.inputs['Strength'].default_value=.25; bu.inputs['Distance'].default_value=.004; t.links.new(f,bu.inputs['Height']); t.links.new(bu.outputs[0],b.inputs['Normal']); return m
CON=simple('concrete',(.15,.145,.135),.82,bump=.35,scale=4); STE=simple('stand steel',(.10,.105,.11),.5,.4,rust=.55,scale=5); RAIL=simple('rail paint',(.55,.34,.04),.45,0,rust=.25,scale=9,drip=.4); DARK=simple('dark',(.03,.03,.03),.7); GREEN=simple('hall paint',(.13,.17,.15),.55,0,rust=.1,scale=3); FLOOR=floormat(); LINE=simple('floor line',(.50,.33,.05),.5,0,rust=0,scale=30,drip=0); CHEST=simple('chest',(.30,.025,.018),.35,0,rust=.0,scale=3,drip=.2)
POOL={}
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
    M=(rot if isinstance(rot,Euler) else Euler(rot)).to_matrix(); l=Vector(loc); h=[x/2 for x in size]; b=min(bev,min(h)*.4); put(m,[tuple(l+M@Vector([s*(h[k]-(0 if k==a else b)) for k,s in enumerate(q)])) for q,a in CV],CF)
def rod(a,b,r,m,seg=16):
    a,b=Vector(a),Vector(b); d=(b-a).normalized(); x=d.orthogonal().normalized(); y=d.cross(x); R=[x*math.cos(2*math.pi*i/seg)*r+y*math.sin(2*math.pi*i/seg)*r for i in range(seg)]
    put(m,[tuple(a+v) for v in R]+[tuple(b+v) for v in R],[(i,(i+1)%seg,seg+(i+1)%seg,seg+i) for i in range(seg)]+[tuple(range(seg))[::-1],tuple(range(seg,2*seg))])
def cone(z0,r0,z1,r1,m,seg=72,c=(0,0)): put(m,[(c[0]+r*math.cos(2*math.pi*i/seg),c[1]+r*math.sin(2*math.pi*i/seg),z) for z,r in((z0,r0),(z1,r1)) for i in range(seg)],[(i,(i+1)%seg,seg+(i+1)%seg,seg+i) for i in range(seg)]+[tuple(range(seg))[::-1],tuple(range(seg,2*seg))])
def pour():
    for n,(v,f) in POOL.items():
        me=bpy.data.meshes.new(n); me.from_pydata(v,[],f); me.update(); me.polygons.foreach_set('use_smooth',[True]*len(me.polygons)); me.set_sharp_from_angle(angle=math.radians(35)); me['ax']=[0.,0.,1.]; me['ct']=[0.,0.,0.]; me.materials.append(bpy.data.materials[n]); sc.collection.objects.link(bpy.data.objects.new(n,me))
def ibeam(a,b,h,w,m,up=(0,0,1)):
    a,b=Vector(a),Vector(b); d=(b-a); L=d.length; x=d.normalized(); z=Vector(up); z=(z-x*z.dot(x)).normalized(); y=z.cross(x); q=Matrix((x,y,z)).transposed().to_euler()
    for off,s in ((z*(h/2-.012),(L,w,.024)),(z*-(h/2-.012),(L,w,.024)),(Vector((0,0,0)),(L,.016,h-.04))): box((a+b)/2+off,s,m,q,.004)
random.seed(4)
HZ=math.radians(-40)
def frame_(a): o=Vector((math.cos(a),math.sin(a),0)); return o,Vector((-o.y,o.x,0))
out_,side=frame_(HZ); yaw=math.atan2(side.y,side.x); W=lambda s,d,z: side*s-out_*d+Vector((0,0,z))      # hall axes: s right, d away from the lens, z up
AZS={}
def aim(shot):       # lens axes of a shot
    global o2,s2,L_
    o2,s2=frame_(math.radians(E('AZ',AZS.get(shot.replace('_wide',''),-40)))); L_=lambda s,d,z: s2*s-o2*d+Vector((0,0,z))
aim(SHOT)
def emitter(o,c,s): m=bpy.data.materials.new('e'); m.use_nodes=True; t=m.node_tree; t.nodes.clear(); e=t.nodes.new('ShaderNodeEmission'); e.inputs[0].default_value=(*c,1); e.inputs[1].default_value=s; q=t.nodes.new('ShaderNodeOutputMaterial'); t.links.new(e.outputs[0],q.inputs[0]); o.data.materials.append(m)
def walkway(s0,s1,d,z):
    for q in (0,.9): ibeam(W(s0,d+q,z-.1),W(s1,d+q,z-.1),.2,.09,STE)
    n=int((s1-s0)/.055)
    for i in range(n): box(W(s0+(i+.5)*(s1-s0)/n,d+.45,z+.012),(.006,.9,.03),STE,(0,0,yaw),0)
    for q in (0,.9):
        for i in range(int((s1-s0)/1.2)+1): rod(W(s0+i*1.2,d+q,z),W(s0+i*1.2,d+q,z+1.07),.021,RAIL)
        for h in (.55,1.07): rod(W(s0,d+q,z+h),W(s1,d+q,z+h),.021,RAIL)
        box(W((s0+s1)/2,d+q,z+.06),((s1-s0),.006,.1),RAIL,(0,0,yaw),0)
def area(loc,to,size,power,col,spread=180,y=None):
    l=bpy.data.lights.new('a','AREA'); l.energy=power; l.size=size; l.color=col; l.spread=math.radians(spread)
    if y: l.shape='RECTANGLE'; l.size_y=y
    o=bpy.data.objects.new('a',l); o.location=loc; o.rotation_euler=(Vector(to)-Vector(loc)).to_track_quat('-Z','Y').to_euler(); sc.collection.objects.link(o); return o
def hall(floor,back=7.6,hang=True):
    for i in range(-9,10):
        for k in range(-7,5): box(W(i*2.44,back+random.uniform(0,.012),k*2.44+.3),(2.425,.4,2.425),CON,(0,0,yaw),.012)
        for k in range(-3,4):
            for dx in (-.8,.8):
                for dz in (-.8,.8): rod(W(i*2.44+dx,back-.24,k*2.44+.3+dz),W(i*2.44+dx,back-.16,k*2.44+.3+dz),.022,DARK,10)
    for s in (-14.5,-9.7,-4.9,4.9,9.7,14.5): ibeam(W(s,back-3.2,-14),W(s,back-3.2,9),.44,.42,STE,side)
    for z in (-4.35 if floor is None else floor+3.4,3.3): ibeam(W(-19,back-3.2,z),W(19,back-3.2,z),.5,.3,STE)
    for a,b in ((-4.9,4.9),(4.9,-4.9)): ibeam(W(a,back-3.0,-4.3),W(b,back-3.0,2.7),.2,.2,STE,out_)
    walkway(-15,-2.55,back-2.3,-1.35); walkway(2.6,15,back-2.3,-1.35)
    for s in (-13.2,-8.6,-4.9,4.9,8.6,13.2): ibeam(W(s,back-2.4,-1.56),W(s,back,-1.56),.2,.14,STE); rod(W(s,back-2.2,-1.6),W(s,back,-3.2),.045,STE)
    for q in (-.22,.22): rod(W(-3.4+q,back-2.5,-14),W(-3.4+q,back-2.5,-.2),.024,RAIL)
    for i in range(46): rod(W(-3.62,back-2.5,-13.8+i*.3),W(-3.18,back-2.5,-13.8+i*.3),.013,RAIL,10)
    for z,r,m in((-.35,.11,STE),(-.62,.07,STE),(-.82,.05,RAIL),(1.9,.16,STE)): rod(W(-19,back-.42,z),W(19,back-.42,z),r,m,18); [box(W(s,back-.3,z),(.06,.35,r*2.6),STE,(0,0,yaw)) for s in range(-18,19,2)]       # hall pipes along the wall
    if hang:       # heavy frame over the gimbal; the engine hangs from it by its own gimbal seat
        zt=max(TOPZ)
        for d in (-1.0,1.0): ibeam(W(-7,d,zt+1.36),W(7,d,zt+1.36),.66,.36,STE)
        for s in (-4.9,4.9): ibeam(W(s,-1.6,zt+.90),W(s,back,zt+.90),.26,.30,STE)
        cone(zt+.09,.50,zt+1.02,1.25,STE); cone(zt,.56,zt+.09,.56,STE); [box((math.cos(k*math.pi/6)*(.50+.40),math.sin(k*math.pi/6)*(.50+.40),zt+.55),(.05,.035,.96),STE,(0,math.radians(39),k*math.pi/6),.004) for k in range(12)]
        for i in range(12): c,s_=math.cos(i*math.pi/6+.13),math.sin(i*math.pi/6+.13); rod((.44*c,.44*s_,zt-.04),(.44*c,.44*s_,zt+.13),.026,STE,6)
    if floor is not None:
        put(FLOOR,[tuple(W(a,b,floor)) for a,b in((-23,-21),(23,-21),(23,9),(-23,9))],[(0,1,2,3)])
        for i in range(-7,8): box(W(i*3.05,-6,floor+.0006),(.012,30,.001),DARK,(0,0,yaw),0)
        for i in range(-6,3): box(W(0,i*3.05+.6,floor+.0006),(46,.012,.001),DARK,(0,0,yaw),0)
        for s in (-3.1,3.1): box(W(s,-6,floor+.0012),(.09,30,.0015),LINE,(0,0,yaw),0)
        box(W(0,3.3,floor+.0012),(12,.09,.0015),LINE,(0,0,yaw),0)
        # tool chest, drums, work stairs: ordinary things of known size
        q=W(4.0,3.6,floor); box(q+Vector((0,0,.55)),(1.1,.55,.9),CHEST,(0,0,yaw+.12)); [box(q+out_*.285+Vector((0,0,.22+.14*k)),(1.0,.02,.125),CHEST,(0,0,yaw+.12)) for k in range(6)]; [rod(q+out_*.31+side*-.3+Vector((0,0,.25+.14*k)),q+out_*.31+side*.3+Vector((0,0,.25+.14*k)),.007,STE,8) for k in range(6)]
        for s,d in((-5.6,3.2),(-6.3,3.0),(6.2,3.9)): p=W(s,d,0); cone(floor,.29,floor+.88,.29,GREEN,40,(p.x,p.y)); [cone(floor+z,.302,floor+z+.02,.302,GREEN,40,(p.x,p.y)) for z in(.01,.29,.58,.86)]
        for s in(-4.6,-3.9):
            rod(W(s,1.2,floor),W(s,3.2,floor+2.2),.03,RAIL); rod(W(s,1.2,floor+1.0),W(s,3.2,floor+3.2),.022,RAIL); [rod(W(s,1.2+.5*k,floor+.55*k),W(s,1.2+.5*k,floor+.55*k+1.0),.018,RAIL) for k in range(5)]
        for k in range(1,9): box(W(-4.25,1.2+.25*k,floor+.272*k),(.7,.24,.03),STE,(0,0,yaw))
# ================================================================ the flame (firing only): outline from our gas solution, its inside drawn after firing photographs
def tube_(r,h,z,ends=True,n=48):       # made by hand: Blender's own operators walk over every object each time
    p=[(r*math.cos(2*math.pi*i/n),r*math.sin(2*math.pi*i/n),z+q*h/2) for q in(-1,1) for i in range(n)]; f=[(i,(i+1)%n,n+(i+1)%n,n+i) for i in range(n)]+([tuple(range(n))[::-1],tuple(range(n,2*n))] if ends else []); me=bpy.data.meshes.new('t'); me.from_pydata(p,[],f); me.update(); o=bpy.data.objects.new('t',me); sc.collection.objects.link(o); return o
def flame():
    """the sooty film under the bell: starts at the lip, 1.25 lips wide 3 m down. Solid inside, so each point shows its own colour; loose and dark at the edge"""
    ZE=-4.0; R0=E('RLIP',1.80); bot=-10.2; o=tube_(2.75,ZE-bot,(ZE+bot)/2); m=bpy.data.materials.new('flame'); m.use_nodes=True; t=m.node_tree; t.nodes.clear(); L=t.links; P=t.nodes.new('ShaderNodeNewGeometry').outputs['Position']; x=t.nodes.new('ShaderNodeSeparateXYZ'); L.new(P,x.inputs[0]); s=math_(t,'SUBTRACT',ZE,x.outputs[2]); r=math_(t,'SQRT',math_(t,'ADD',math_(t,'POWER',math_(t,'ABSOLUTE',x.outputs[0]),2),math_(t,'POWER',math_(t,'ABSOLUTE',x.outputs[1]),2)))
    u=math_(t,'DIVIDE',s,6,clamp=True); wide=math_(t,'MULTIPLY_ADD',math_(t,'POWER',math_(t,'DIVIDE',s,3,clamp=True),.85),.22,1); Rf=math_(t,'MULTIPLY',wide,R0); inv=math_(t,'DIVIDE',1,Rf); c=t.nodes.new('ShaderNodeCombineXYZ'); L.new(math_(t,'MULTIPLY',x.outputs[0],inv),c.inputs[0]); L.new(math_(t,'MULTIPLY',x.outputs[1],inv),c.inputs[1]); L.new(math_(t,'MULTIPLY',s,.11),c.inputs[2]); Q=c.outputs[0]
    ns=noise(t,Q,5.2,3,.55); nf=noise(t,Q,19,4,.70,(1,1,1.1)); nb=noise(t,P,2.1,7,.70,(1,1,.42),.9); nl=noise(t,P,.8,2,.5,(1,1,.6))
    amp=ramp(t,u,[(0,.03),(.03,.20),(.12,.62),(.36,1)]); wob=math_(t,'ADD',math_(t,'MULTIPLY',math_(t,'SUBTRACT',nb,.5),1.45),math_(t,'MULTIPLY_ADD',math_(t,'SUBTRACT',nf,.5),.42,math_(t,'MULTIPLY',math_(t,'SUBTRACT',nl,.5),.35))); rho=math_(t,'ADD',math_(t,'DIVIDE',r,Rf),math_(t,'MULTIPLY',wob,amp)); rh=math_(t,'MULTIPLY',rho,.5)
    dens=math_(t,'MULTIPLY',ramp(t,rh,[(.40,1),(.455,.42),(.495,.16),(.535,0)]),E('DENS',20))
    C=ramp(t,u,[(0,(.62,.185,.052)),(.10,(.50,.146,.040)),(.28,(.29,.086,.022)),(.50,(.20,.060,.014)),(.75,(.26,.075,.016))]); pale=ramp(t,ns,[(.50,0),(.64,1)]); C=mixc(t,math_(t,'MULTIPLY',pale,math_(t,'MULTIPLY_ADD',nf,1.3,.15)),C,(1.0,.42,.13)); C=mixc(t,math_(t,'MULTIPLY',ramp(t,nf,[(.36,1),(.52,0)]),.55),C,(.10,.030,.006)); C=mixc(t,math_(t,'MULTIPLY',ramp(t,nb,[(.34,1),(.48,0)]),math_(t,'MULTIPLY',amp,.6)),C,(.085,.030,.010)); C=mixc(t,ramp(t,rh,[(.41,0),(.485,1)]),C,(.10,.043,.022))
    hot=math_(t,'MULTIPLY',ramp(t,u,[(.40,0),(.56,.62),(.70,1)]),ramp(t,math_(t,'ADD',math_(t,'MULTIPLY',ns,.5),math_(t,'MULTIPLY',nb,.5)),[(.43,0),(.56,1)])); hot=math_(t,'MULTIPLY',hot,ramp(t,rh,[(.34,1),(.46,0)])); em=t.nodes.new('ShaderNodeEmission'); L.new(mixc(t,hot,C,(1,.60,.14)),em.inputs[0]); L.new(math_(t,'MULTIPLY',dens,math_(t,'MULTIPLY_ADD',hot,3.4,1)),em.inputs[1])
    ab=t.nodes.new('ShaderNodeVolumeAbsorption'); ab.inputs[0].default_value=(0,0,0,1); L.new(dens,ab.inputs[1]); a=t.nodes.new('ShaderNodeAddShader'); L.new(em.outputs[0],a.inputs[0]); L.new(ab.outputs[0],a.inputs[1]); k=t.nodes.new('ShaderNodeOutputMaterial'); L.new(a.outputs[0],k.inputs['Volume']); o.data.materials.append(m); o.visible_shadow=o.visible_diffuse=o.visible_glossy=False; m.cycles.volume_step_rate=E('STEP',.09); m.cycles.volume_sampling='DISTANCE'
# ================================================================ the shots
cam=bpy.data.cameras.new('c'); co=bpy.data.objects.new('c',cam); sc.collection.objects.link(co); sc.camera=co
def lens(eye,tgt,mm,f,focus=None):
    eye,tgt=Vector(eye),Vector(tgt); co.location=eye; co.rotation_euler=(tgt-eye).to_track_quat('-Z','Y').to_euler(); cam.lens=mm; cam.sensor_fit='AUTO'; cam.dof.use_dof=True; cam.dof.aperture_fstop=f; cam.dof.focus_distance=(eye-Vector(focus or tgt)).length; cam.dof.aperture_blades=9; cam.clip_end=200
def sky():
    """bright overcast afternoon: pale sky, a lighter patch where the sun stands behind thin cloud, hazy hills, dark ground"""
    w=bpy.data.worlds.new('w'); sc.world=w; w.use_nodes=True; t=w.node_tree; b=t.nodes['Background']; g=t.nodes.new('ShaderNodeTexCoord').outputs['Generated']; x=t.nodes.new('ShaderNodeSeparateXYZ'); t.links.new(g,x.inputs[0]); z=x.outputs[2]; h=math_(t,'MULTIPLY_ADD',z,.5,.5)
    cl=noise(t,g,2.2,5,.55,(1,1,3.2),.4); C=ramp(t,h,[(.0,(.075,.066,.055)),(.506,(.64,1.0,1.25)),(.62,(.62,.96,1.24)),(1,(.72,1.02,1.32))]); C=mixc(t,math_(t,'MULTIPLY',ramp(t,cl,[(.36,1),(.60,0)]),ramp(t,h,[(.50,.10),(.53,.55)])),C,(.44,.66,.84))
    # the land below: fields and scrub 40 m down, fading into haze; a low line of trees and hills on the horizon
    gp=vec(t,'SCALE',vec(t,'MULTIPLY',g,(1,1,0)),scale=math_(t,'DIVIDE',.4,math_(t,'MAXIMUM',math_(t,'MULTIPLY',z,-1),.0015))); n1=noise(t,gp,.9,7,.68); n2=noise(t,gp,.16,3,.5); land=mixc(t,ramp(t,n2,[(.44,0),(.54,1)]),(.17,.150,.095),(.27,.235,.165)); land=mixc(t,ramp(t,n1,[(.50,0),(.56,1)]),land,(.040,.052,.032)); C=mixc(t,math_(t,'LESS_THAN',z,0),C,mixc(t,ramp(t,math_(t,'MULTIPLY',z,-5),[(0,.88),(.05,.70),(.18,.42),(.5,.16),(1,.05)]),land,(.47,.62,.71)))
    far=math_(t,'MULTIPLY_ADD',noise(t,g,5,4,.55,(1,1,0)),.040,-.0135); C=mixc(t,math_(t,'MULTIPLY',math_(t,'LESS_THAN',z,far),math_(t,'GREATER_THAN',z,0)),C,(.52,.75,.89)); trees=math_(t,'MULTIPLY_ADD',noise(t,g,60,6,.75,(1,1,0)),.0105,-.0010); C=mixc(t,math_(t,'MULTIPLY',math_(t,'LESS_THAN',z,trees),math_(t,'GREATER_THAN',z,-.0012)),C,(.42,.56,.65))
    d=(W(-.86,-.44,E('SUNZ',.23))).normalized(); s=vec(t,'DOT_PRODUCT',g,tuple(d),1); C=mixc(t,ramp(t,s,[(.70,0),(.90,.35),(1,1)]),C,(2.8,2.75,2.6)); t.links.new(C,b.inputs[0]); t.links.new(math_(t,'MULTIPLY_ADD',t.nodes.new('ShaderNodeLightPath').outputs['Is Camera Ray'],1-E('SKY',.5),E('SKY',.5)),b.inputs[1])
    l=bpy.data.lights.new('sun','SUN'); l.energy=E('SUN',7.); l.angle=math.radians(2.2); l.color=(1,.93,.83); o=bpy.data.objects.new('sun',l); o.rotation_euler=(-d).to_track_quat('-Z','Y').to_euler(); sc.collection.objects.link(o)
def longlens(tall=11,cz=-2.7,cx=.25): # 50 m away, level, just over the lip; the frame is 11 m tall and shifted up, so uprights stay upright
    o,r=frame_(math.radians(E('HAZ',-45))); H_=tall; eye=o*50+Vector((0,0,-3.7)); co.location=eye; co.rotation_euler=(-o).to_track_quat('-Z','Y').to_euler(); cam.lens=165; cam.sensor_fit='VERTICAL'; cam.sensor_height=165*H_/50; cam.clip_end=500; cam.shift_y=(cz+3.7)/H_; cam.shift_x=cx/H_; cam.dof.use_dof=True; cam.dof.aperture_fstop=8; cam.dof.focus_distance=49.
FLAME=[]; MOVED=[False,False,False]
def away(o,yes): o.location.z+=-4000 if yes else 4000       # hiding costs 4 ms an object in Blender, moving it out of the picture nothing
def fire_on():
    n=len(bpy.data.objects); old=set(bpy.data.objects); flame(); k=E('FIRE',1.); f=tube_(1.7,2.6,-5.4,False); emitter(f,(1,.36,.09),2.2*k); f.visible_camera=False; f=tube_(1.9,3.4,-9.2); emitter(f,(1,.50,.16),11*k); f.visible_camera=False; FLAME.extend(set(bpy.data.objects)-old)
HERO=[6.75,-1.06,.12]
VIEW={'close_pump':((1.33,-.55,.70),4.0,.35,90,8),'close_head':((.12,-.35,1.22),4.2,1.15,66,8),'close_gasgen':((.95,-.62,.50),3.4,.40,75,8),'close_nozzle':((1.42,-.75,-2.28),3.0,.35,60,8)}       # target m, distance, height over it, lens mm, f-stop
AZS={'cutaway':-45,'exploded':-68,'close_pump':-30,'close_head':-62,'close_gasgen':-62,'close_nozzle':-28}
def camera(shot):
    aim(shot); wide=shot.endswith('_wide'); shot=shot.replace('_wide',''); a={'hero':1.25,'stand':1.25,'cutaway':1.25,'exploded':.72,'firing':1.25,'swatch':.62}.get(shot,.75); cam.shift_x=cam.shift_y=0; cam.sensor_height=24; cam.sensor_width=36
    if shot=='stand': longlens()
    elif shot=='firing': longlens(8.4,-2.15,.12)
    elif shot=='hero': longlens(*HERO)
    elif shot=='swatch': lens((.0,-2.6,1.35),(0,-.05,.0),42,8)
    elif shot=='cutaway': longlens(*HERO)
    elif shot=='exploded': lens(L_(-.75,-19.5,-.6),L_(-.75,0,-1.45),50,4,(0,-1.0,0))
    else:
        T=VIEW[shot]; g=Vector(T[0]); lens(g+o2*T[1]*E('DK',1)+Vector((0,0,T[2])),g,T[3],T[4],g+o2*.45)
    for o in FLAME: o.hide_render=shot!='firing'
    y=shot=='cutaway'
    if y!=MOVED[1]:
        MOVED[1]=y
        for o in GONE: away(o,y)
        for o in CUTS: away(o,not y)
    x=shot=='exploded'
    for o in HALLO: o.hide_render=not x
    if HALLO:
        if x!=MOVED[2]:
            MOVED[2]=x
            for o in STAND: away(o,x)
    if x!=MOVED[0]:
        MOVED[0]=x
        for o,d in SHIFT: o.location=o.location+Vector(d)*(1 if x else -1)
    h=WD*(1 if wide else a); sc.render.resolution_y=int(h)//2*2; sc.render.resolution_x=int(h*1.6)//2*2 if wide else WD
sky()
if SHOT=='swatch': load(); hall(-.35,hang=False)
else:
    area((9.,-9.,-2.6),(.4,0,.9),7,E('CARD',380),(1,.96,.90),120,4)
    # everything in one go: stand for the outdoor shots, the yard for `exploded`; each hidden from the other
    if 'exploded' in SHOTS:
        y=lambda a: (lambda c: np.array(a if c[1]<0 else (a[0],-a[1],a[2]))); f=lambda *a: np.array(a,float)
        OFFS.update(mounts=f(0,0,2.1),dome=f(0,0,1.05),exhaust=f(0,0,-1.55),nozzle=f(0,0,-2.6),panel=f(1.9,0,1.9),pump=f(1.9,0,.9),turbine=f(1.9,0,.05),hx=f(1.9,0,-.85),gasgen=f(2.6,-1.9,.2),ducts=y((.5,-1.7,.6)),lines=f(-2.7,0,.35),wiring=f(-4.6,0,.35),blankets=f(-3.4,0,-2.4))
    load(only=os.environ['ONLY'].split(',') if 'ONLY' in os.environ else None,skip=('stand',) if SHOTS==['exploded'] else ())
    if any(q.startswith('firing') for q in SHOTS): fire_on()
    if 'cutaway' in SHOTS: load_cut()
    if 'exploded' in SHOTS: n=set(bpy.data.objects); hall(-7.35,10.5,hang=False); pour(); HALLO.extend(set(bpy.data.objects)-n); POOL.clear()
pour(); lap('scene',COUNT,'top',max(TOPZ),'box',BB[0].round(2),BB[1].round(2))
# ================================================================ film: render, clean, develop
sc.render.engine='CYCLES'; C=sc.cycles; C.device='CPU'; C.max_bounces=4 if NEAR else 3; C.diffuse_bounces=1; C.glossy_bounces=3 if NEAR else 2; C.transmission_bounces=2; C.transparent_max_bounces=4; C.volume_bounces=0; C.volume_step_rate=1; C.volume_max_steps=160; C.sample_clamp_indirect=4; C.sample_clamp_direct=30; C.blur_glossy=.6; C.caustics_reflective=C.caustics_refractive=False; C.use_adaptive_sampling=True; C.adaptive_threshold=.03; C.adaptive_min_samples=4; C.use_light_tree=True; C.samples=SPP; C.seed=SEED; C.use_denoising=False; sc.view_layers[0].cycles.denoising_store_passes=True
sc.render.use_persistent_data=len(SHOTS)>1; look(); EXR=os.environ.get('EXR')
if not EXR: sc.use_nodes=True; sc.node_tree.nodes.clear(); rl=sc.node_tree.nodes.new('CompositorNodeRLayers'); film(rl.outputs.get('Noisy Image') or rl.outputs['Image'],rl.outputs['Denoising Normal'],rl.outputs['Denoising Albedo'],E('GRAIN',.10))
sc.render.image_settings.quality=92
def shoot(q,fn,wd=0,spp=0):
    global WD
    WD=wd or WD; C.samples=spp or SPP; camera(q); sc.render.image_settings.file_format='OPEN_EXR_MULTILAYER' if EXR else 'JPEG' if fn.endswith('jpg') else 'PNG'; sc.render.filepath=os.path.abspath(fn); bpy.ops.render.render(write_still=True); lap('saved',fn)
Q=os.environ.get('SERVE')       # a folder: stay alive and run each .py file put there, so the engine is loaded once while light and camera are worked out
if Q:
    lap('serving')
    while not os.path.exists(Q+'/stop'):
        for fn in sorted(x for x in os.listdir(Q) if x.endswith('.py')):
            src=open(f'{Q}/{fn}').read(); os.rename(f'{Q}/{fn}',f'{Q}/{fn}.done'); print('RUN',fn,flush=True)
            try: exec(src,globals())
            except Exception as x: print('ERR',repr(x),flush=True)
        time.sleep(.5)
else:
    for q in SHOTS: shoot(q,OUTF if len(SHOTS)==1 else os.path.join(OUTF,q+(f'_{SEED}.exr' if EXR else '.jpg')))
