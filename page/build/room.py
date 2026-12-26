"""The workshop of the pictures, for the page: a picture of the empty room as it stands behind the leg, and the light that falls on the leg.
  blender -b -P page/build/room.py -- OUTDIR x0 y0 z0 x1 y1 z1 [samples]          the six numbers: the box round the standing leg, mm (page/build.mjs gives them)
Room, lamps and lens are those of v2/shoot.py, taken from its own functions; nothing is set up a second time here.
OUTDIR/plate.npy (linear light, half floats), seen.png (the same through the pictures' film), light.npy (all round the leg, lamps included), room.json (where the lens stood)."""
import sys,os,json
import numpy as np
ARG=sys.argv[sys.argv.index("--")+1:]; DEST=os.path.abspath(ARG[0]); BOX=[float(q) for q in ARG[1:7]]; SPP=int(ARG[7]) if len(ARG)>7 else 64; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE)); sys.argv=sys.argv[:sys.argv.index("--")+1]+["none",DEST,"400","8"]; os.makedirs(DEST,exist_ok=True)
src=open(ROOT+"/v2/shoot.py").read(); cut="os.makedirs(DEST,exist_ok=True)\nbpy.ops.wm.read_factory_settings"
if src.count(cut)!=1: sys.exit("v2/shoot.py has changed at its end: room.py must be fitted to it again")
G={"__file__":ROOT+"/v2/shoot.py","__name__":"shoot"}; exec(compile(src.split(cut)[0],"v2/shoot.py","exec"),G); import bpy; from mathutils import Vector,Matrix
from math import radians,pi
bpy.ops.wm.read_factory_settings(use_empty=True); G["ML"],G["MC"]=G["library"](); sc=bpy.context.scene
c=dict(G["S"]["hero"],az=-80,el=1.,lens=70,f=2.8,asp=.8,fill=.28,grow=(300,0,30,450,280,60),margin=.97)                                  # the frame of the pictures of the leg standing in the workshop
g=np.array(c["grow"],"f8"); b=(np.array(BOX[:3])-g[:3],np.array(BOX[3:])+g[3:]); az,el=radians(c["az"]),radians(c["el"]); C,E,D,fw,r,u=G["frame"](b,az,el,c["lens"],c["asp"],c["margin"]); G["hall"](az+pi/2); G["shopwork"](az+pi/2)
k=c["lk"]; H=np.array([fw[0],fw[1],0]); H/=np.linalg.norm(H); Z=np.array([0,0,1.]); at=lambda s,bk,up:C+(r*s+H*bk+Z*up)*k; lamp=G["lamp"]; mine=[]
key=lamp(at(-1.38,.02,.50),C,(1.2*k,1.8*k),62*k*k*c.get("key",1.),(1.,.965,.92),.97); rims=[lamp(at(.95,1.05,.25),C,(.16*k,1.7*k),30*k*k*c.get("rim",1.),(.95,.975,1.)),lamp(at(-1.0,1.15,.35),C,(.14*k,1.6*k),9*k*k*c.get("rim2",1.),(1.,.98,.95))]
no=bpy.data.collections.new("norim"); no.objects.link(bpy.data.objects["floor"]); no.collection_objects[0].light_linking.link_state="EXCLUDE"
for q in rims: q.light_linking.receiver_collection=no
top=lamp(at(.15,.25,1.5),C,(.9*k,.5*k),9*k*k,(1.,.985,.96)); front=lamp(at(.60,-1.9,.40),C,(.9*k,1.2*k),34*k*k*c["front"],(1.,.98,.95),.97); G["flag"](at(-.30,-1.6,.1),r,Z,.42*k,1.9*k); G["flag"](at(.95,-.75,.1),r,Z,.30*k,1.9*k)
wd=bpy.data.worlds.new("w"); sc.world=wd; wd.use_nodes=True; bg=wd.node_tree.nodes["Background"]; bg.inputs[0].default_value=(.95,.97,1.,1); bg.inputs[1].default_value=c["fill"]; MW=Matrix.Translation((C[0],C[1],0))@Matrix.Rotation(az+pi/2,4,"Z"); wall=lamp(MW@Vector((-1.2,1.0,2.9)),MW@Vector((.1,3.0,.9)),(1.6,.5),c["wall"],(1.,.955,.89),0)
rr=sc.render; rr.engine="CYCLES"; cy=sc.cycles; cy.samples=SPP; cy.use_adaptive_sampling=True; cy.adaptive_threshold=.008; cy.use_denoising=True; cy.denoiser="OPENIMAGEDENOISE"; cy.max_bounces=10; cy.diffuse_bounces=4; cy.glossy_bounces=6
if os.environ.get("FARM"): import farm_gpu; farm_gpu.on()
def camera(loc,rot,**kw):
    d=bpy.data.cameras.new("c"); [setattr(d,q,v) for q,v in kw.items()]; o=bpy.data.objects.new("c",d); o.location=loc; o.rotation_euler=rot; bpy.context.collection.objects.link(o); sc.camera=o; d.clip_start=.02; return d
def shot(name,w,h):
    rr.resolution_x,rr.resolution_y,rr.resolution_percentage=w,h,100; f=rr.image_settings; f.file_format="OPEN_EXR"; f.color_depth="32"; f.color_mode="RGB"; rr.filepath=f"{DEST}/{name}.exr"; bpy.ops.render.render(write_still=True); im=bpy.data.images.load(rr.filepath); im.colorspace_settings.name="Non-Color"; a=np.empty(w*h*im.channels,"f4"); im.pixels.foreach_get(a); a=a.reshape(h,w,-1)[::-1,:,:3]; np.save(f"{DEST}/{name}.npy",a.astype("f2")); os.remove(rr.filepath); return a
# the empty room, much wider than the picture, from the picture's own place and sharpness
rot=Vector(fw).to_track_quat("-Z","Y").to_euler(); W,HT,F=3200,2400,24.; cam=camera(E,rot,lens=F,sensor_width=36,sensor_fit="HORIZONTAL"); front_=min((np.array([(x,y,z) for x in BOX[0::3] for y in BOX[1::3] for z in BOX[2::3]])*.001-E)@fw); cam.dof.use_dof=True; cam.dof.focus_distance=front_+(D-front_)*.55; cam.dof.aperture_fstop=c["f"]*F/c["lens"]
a=shot("plate",W,HT); sc.view_settings.view_transform="AgX"; sc.view_settings.look="AgX - Medium High Contrast"; f=rr.image_settings; f.file_format="PNG"; f.color_depth="8"; rr.resolution_percentage=25; rr.filepath=DEST+"/seen.png"; bpy.ops.render.render(write_still=True)
# the light round the leg: seen from its middle, with the lamps
for o in(key,*rims,top,front): o.visible_camera=True
wall.visible_camera=True; cam=camera(C,(pi/2,0,0),type="PANO"); cam.panorama_type="EQUIRECTANGULAR"; cy.samples=max(SPP,128); l=shot("light",1024,512)
json.dump(dict(about="made by page/build/room.py from v2/shoot.py",eye=E.tolist(),look=np.asarray(fw).tolist(),up=np.asarray(u).tolist(),right=np.asarray(r).tolist(),tan=[18/F,18/F*HT/W],size=[W,HT],middle=C.tolist(),dist=float(D),lens=c["lens"],shot=dict(tan=[36*c["asp"]/2/c["lens"],18/c["lens"]]),wall=float(3.2),az=float(az),key=[float(q) for q in at(-1.38,.02,.50)],wallmax=float(a.max()),lightmax=float(l.max())),open(DEST+"/room.json","w"),indent=1); print("ROOM DONE",a.mean(),a.max(),l.mean(),l.max(),flush=True)
