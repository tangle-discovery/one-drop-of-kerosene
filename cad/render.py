"""Pictures of the engine in a dark test stand (light is invented, shape is the CAD).
  blender -b -t 3 -P cad/render.py -- <out folder> [hero,pump,bell] [samples] [height]        reads out/f1_core.glb + f1_rest.glb"""
import bpy,sys,math,os
from mathutils import Vector,Matrix
H=os.path.dirname(os.path.abspath(__file__)); a=sys.argv[sys.argv.index('--')+1:]; out=a[0]; views=(a[1] if len(a)>1 else 'hero').split(','); spp=int(a[2]) if len(a)>2 else 40; high=int(a[3]) if len(a)>3 else 1200
bpy.ops.wm.read_factory_settings(use_empty=True)
for f in ('f1_core','f1_rest'): bpy.ops.import_scene.gltf(filepath=f'{H}/out/{f}.glb')
for o in [o for o in bpy.data.objects if not o.parent]: o.matrix_world=Matrix.Rotation(-math.pi/2,4,'X')@o.matrix_world      # glTF import turns the axes; put z up again
LOOK={'steel':(.50,.50,.52,.32),'tube':(.62,.55,.47,.30),'cast':(.62,.63,.64,.42),'hot':(.30,.27,.25,.45),'copper':(.75,.42,.26,.35)}
KIND={'copper':('rings','baffles'),'tube':('-tubes',),'hot':('nozzle','exhaust','heat-ex','turbine','gas-gen'),'cast':('volute','valve','duct','inlet','interface','control')}
for m in bpy.data.materials:
    if not m.use_nodes: continue
    k=next((k for k,v in KIND.items() if any(x in m.name for x in v)),'steel'); r,g,b,q=LOOK[k]; n=next((n for n in m.node_tree.nodes if n.type=='BSDF_PRINCIPLED'),None)
    if not n: continue
    n.inputs['Base Color'].default_value=(r,g,b,1); n.inputs['Metallic'].default_value=.95; n.inputs['Roughness'].default_value=q
    no=m.node_tree.nodes.new('ShaderNodeTexNoise'); no.inputs['Scale'].default_value=9; no.inputs['Detail'].default_value=6; mr=m.node_tree.nodes.new('ShaderNodeMapRange'); mr.inputs['To Min'].default_value=q-.12; mr.inputs['To Max'].default_value=q+.16; tc=m.node_tree.nodes.new('ShaderNodeNewGeometry')
    L=m.node_tree.links; L.new(tc.outputs['Position'],no.inputs['Vector']); L.new(no.outputs[0],mr.inputs['Value']); L.new(mr.outputs[0],n.inputs['Roughness'])      # uneven sheen, drawn
sc=bpy.context.scene
def mat(n,c,r,metal=0): m=bpy.data.materials.new(n); m.use_nodes=True; b=m.node_tree.nodes['Principled BSDF']; b.inputs['Base Color'].default_value=(*c,1); b.inputs['Roughness'].default_value=r; b.inputs['Metallic'].default_value=metal; return m
def box(loc,size,m): bpy.ops.mesh.primitive_cube_add(size=1,location=loc); o=bpy.context.object; o.scale=size; o.data.materials.append(m); return o
con=mat('concrete',(.09,.09,.095),.55); ste=mat('stand',(.05,.055,.06),.5,.8)
box((0,0,-4.75),(30,30,.1),con); box((-6,0,0),(.3,30,14),con)
for y in (-4,4):
    for x in (-3.6,3.6):
        if (x,y)!=(3.6,-4): box((x,y,0),(.45,.45,14),ste)        # the near column would stand in front of the lens
    box((0,y,2.35),(8,.35,.5),ste)
def area(loc,to,size,power,col): l=bpy.data.lights.new('a','AREA'); l.energy=power; l.size=size; l.color=col; o=bpy.data.objects.new('a',l); o.location=loc; o.rotation_euler=(Vector(to)-Vector(loc)).to_track_quat('-Z','Y').to_euler(); sc.collection.objects.link(o)
c=(.3,0,-1.2); area((5.5,-6.5,4.5),c,2.2,1500,(1,.86,.70)); area((-4.5,-5,1),c,1.2,420,(.55,.72,1)); area((-3.5,5.5,3.5),c,1.6,1500,(.60,.78,1)); area((4.5,4.5,-3.5),c,1.2,300,(1,.62,.35)); area((0,0,-4.5),(0,0,0),1.2,130,(1,.75,.5))
w=bpy.data.worlds.new('w'); sc.world=w; w.use_nodes=True; w.node_tree.nodes['Background'].inputs[0].default_value=(.02,.025,.035,1); w.node_tree.nodes['Background'].inputs[1].default_value=.6
sc.render.engine='CYCLES'; sc.cycles.samples=spp; sc.cycles.use_denoising=True; sc.cycles.max_bounces=5; sc.render.threads_mode='FIXED'; sc.render.threads=3; sc.view_settings.view_transform='AgX'; sc.view_settings.look='AgX - Medium High Contrast' if 'AgX - Medium High Contrast' in [x.name for x in sc.view_settings.bl_rna.properties['look'].enum_items] else 'None'
V={'hero':((6.4,-7.6,-2.6),(.30,0,-1.12),45,.78),'pump':((4.4,-4.0,1.9),(.75,0,.55),52,1.25),'bell':((1.5,-2.6,-4.55),(.05,0,-1.2),24,1.0)}
cam=bpy.data.cameras.new('c'); co=bpy.data.objects.new('c',cam); sc.collection.objects.link(co); sc.camera=co
for v in views:
    p,t,f,asp=V[v]; co.location=p; co.rotation_euler=(Vector(t)-Vector(p)).to_track_quat('-Z','Y').to_euler(); cam.lens=f; sc.render.resolution_y=high; sc.render.resolution_x=int(high*asp); sc.render.filepath=f'{out}/preview_{v}.png'; bpy.ops.render.render(write_still=True); print('saved',v,flush=True)
