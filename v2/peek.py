# blender -b -P v2/peek.py -- modules out.png view [cx,cy,cz,size]     a quick picture for builders, not for show
import bpy,sys,os,json,numpy as np
from mathutils import Matrix,Vector
a=sys.argv[sys.argv.index("--")+1:]; H=os.path.dirname(os.path.abspath(__file__)); O=os.path.expanduser(os.environ.get("V2_OUT") or "~/v2/out"); view=a[2] if len(a)>2 else "quarter"
bpy.ops.wm.read_factory_settings(use_empty=True); sc=bpy.context.scene; C=dict(carbon=(.03,.03,.03,.3,0),carbon_edge=(.05,.05,.05,.5,0),al_black=(.03,.03,.035,.35,.8),steel_black=(.05,.05,.05,.4,.7),copper=(.6,.25,.1,.3,1),brass=(.6,.4,.12,.3,1),bronze=(.45,.28,.1,.35,1),pcb=(.01,.05,.03,.35,0),pcb_gold=(.7,.45,.1,.3,1),chip=(.02,.02,.02,.4,0),plastic_black=(.04,.04,.045,.5,0),plastic_white=(.7,.7,.68,.5,0),nylon=(.12,.12,.13,.7,0),rubber=(.02,.02,.02,.7,0),rubber_orange=(.7,.15,.02,.5,0),paint_orange=(.8,.16,.02,.4,0),silicone=(.3,.3,.32,.6,0),cell_wrap=(.03,.16,.3,.35,0),kapton=(.5,.22,.03,.3,0),cable_red=(.5,.02,.02,.45,0),cable_blue=(.02,.08,.4,.45,0),cable_orange=(.7,.2,.02,.45,0),cable_black=(.02,.02,.02,.45,0),fabric=(.2,.2,.21,.9,0),foam=(.1,.1,.1,.9,0),label=(.75,.75,.72,.5,0),braid_nylon=(.05,.05,.05,.7,0),heatshrink=(.03,.03,.03,.4,0),spring_paint=(.25,.25,.27,.3,.6),ptfe=(.8,.8,.8,.4,0),ceramic=(.45,.33,.2,.5,0),glass=(.5,.6,.65,.1,0),led=(.9,.9,.7,.3,0)); MT={}
def mat(n):
    if n not in MT:
        c=C.get(n) or (C["copper"] if n.startswith("copper") else (.62,.62,.64,.3,1)); m=bpy.data.materials.new(n); m.use_nodes=True; nt=m.node_tree; b=nt.nodes["Principled BSDF"]; b.inputs["Base Color"].default_value=(*c[:3],1); b.inputs["Roughness"].default_value=c[3]; b.inputs["Metallic"].default_value=c[4]
        if view=="cut":
            o=[x for x in nt.nodes if x.type=="OUTPUT_MATERIAL"][0]; N=nt.nodes.new; g=N("ShaderNodeNewGeometry"); s=N("ShaderNodeSeparateXYZ"); l=N("ShaderNodeMath"); l.operation="LESS_THAN"; l.inputs[1].default_value=-.00002; nt.links.new(g.outputs["Position"],s.inputs[0]); nt.links.new(s.outputs[1],l.inputs[0]); e=N("ShaderNodeEmission"); e.inputs[0].default_value=(*[min(1,x*1.1+.10) for x in c[:3]],1); e.inputs[1].default_value=.8; q=N("ShaderNodeMixShader"); nt.links.new(g.outputs["Backfacing"],q.inputs[0]); nt.links.new(b.outputs[0],q.inputs[1]); nt.links.new(e.outputs[0],q.inputs[2]); w=N("ShaderNodeMixShader"); nt.links.new(l.outputs[0],w.inputs[0]); nt.links.new(q.outputs[0],w.inputs[1]); nt.links.new(N("ShaderNodeBsdfTransparent").outputs[0],w.inputs[2]); nt.links.new(w.outputs[0],o.inputs[0])
        MT[n]=m
    return MT[n]
lo=np.full(3,1e9); hi=-lo
for M in (sorted(f[:-5] for f in os.listdir(H+"/out") if f.endswith(".json")) if a[0]=="all" else a[0].split(",")):
    if not os.path.exists(f"{O}/{M}.npz"): print("not there yet:",M); continue
    Z=np.load(f"{O}/{M}.npz")
    for p in json.load(open(f"{H}/out/{M}.json"))["parts"]:
        i=p["id"]
        if i+":v" not in Z or p["id"] in os.environ.get("HIDE","").split(","): continue
        V,Nn,F=Z[i+":v"]*.001,Z[i+":n"],Z[i+":f"]; F=F[(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2])]; me=bpy.data.meshes.new(i); me.vertices.add(len(V)); me.vertices.foreach_set("co",V.ravel()); me.loops.add(F.size); me.loops.foreach_set("vertex_index",F.ravel()); me.polygons.add(len(F)); me.polygons.foreach_set("loop_start",np.arange(0,F.size,3,dtype="i4")); me.polygons.foreach_set("loop_total",np.full(len(F),3,"i4")); me.update(); me.polygons.foreach_set("use_smooth",np.ones(len(F),bool)); me.normals_split_custom_set_from_vertices(Nn.tolist()); me.materials.append(mat(p["mat"]))
        for t in np.array(p["T"]).reshape(-1,3,4):
            o=bpy.data.objects.new(i,me); m=np.eye(4); m[:3]=t; m[:3,3]*=.001; o.matrix_world=Matrix(m.tolist()); bpy.context.collection.objects.link(o); q=V@t[:,:3].T+t[:,3]*.001; lo=np.minimum(lo,q.min(0)); hi=np.maximum(hi,q.max(0))
c=(lo+hi)/2; R=float((hi-lo).max())*1.12
if len(a)>3: x=[float(v)/1000 for v in a[3].split(",")]; c=np.array(x[:3]); R=x[3]
d=Vector(dict(side=(0,-1,0),cut=(.12,-1,.10),left=(0,1,0),front=(1,0,0),back=(-1,0,0),quarter=(.75,-1,.25),top=(.05,-.05,1),under=(.3,-.3,-1)).get(view,(.75,-1,.25))).normalized(); at=Vector(c.tolist()); cam=bpy.data.cameras.new("c"); cam.type="ORTHO"; cam.ortho_scale=R; cam.clip_end=50; o=bpy.data.objects.new("c",cam); o.location=at+d*3; o.rotation_euler=(-d).to_track_quat("-Z","Y").to_euler(); bpy.context.collection.objects.link(o); sc.camera=o
s=d.cross(Vector((0,0,1))).normalized()
for v,e,z in((d+s*-.8+Vector((0,0,.9)),70,1.),(d+s*1.4+Vector((0,0,.1)),22,1.6),(-d*.6+Vector((0,0,1.2)),60,1.)):
    l=bpy.data.lights.new("l","AREA"); l.size=z; l.energy=e*1.0; q=bpy.data.objects.new("l",l); q.location=at+v.normalized()*2; q.rotation_euler=(-v).to_track_quat("-Z","Y").to_euler(); bpy.context.collection.objects.link(q)
w=bpy.data.worlds.new("w"); sc.world=w; w.use_nodes=True; w.node_tree.nodes["Background"].inputs[0].default_value=(.42,.44,.47,1); w.node_tree.nodes["Background"].inputs[1].default_value=.6
r=sc.render; r.engine="CYCLES"; y=sc.cycles; y.samples=6; y.use_denoising=True; y.max_bounces=2; y.transparent_max_bounces=32; r.threads_mode="FIXED"; r.threads=2; r.resolution_x=r.resolution_y=int(os.environ.get("PX","620")); r.filepath=os.path.abspath(a[1]); sc.view_settings.view_transform="AgX"; bpy.ops.render.render(write_still=True)
