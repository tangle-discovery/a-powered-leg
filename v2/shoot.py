"""Pictures of the leg, made from the builders' own solids with Blender Cycles.
  blender -b -P v2/shoot.py -- hero,cutaway,exploded,close_knee,close_drive,close_boards,close_ankle OUTDIR [width] [samples] [seconds per picture]
  python v2/shoot.py post in.png out.jpg          (film grain, a little lens fall-off, JPEG)
Reads V2_OUT/<module>.npz (meshes, mm) and v2/out/<module>.json (where every piece goes). The bench, the wall and the lamps are not part of the model.
The cutaway is a real cut at y=0: meshes are clipped and the cut faces are capped and shown as lapped metal."""
import sys,os,json,re
import numpy as np
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=os.environ.get("V2_OUT") or os.path.expanduser("~/v2/out"); JS=os.environ.get("V2_JS") or R+"/v2/out"
if "post" in sys.argv:
    from PIL import Image,ImageFilter
    i=sys.argv.index("post"); a=np.asarray(Image.open(sys.argv[i+1]).convert("RGB")).astype("f4")/255; h,w=a.shape[:2]; fine=np.asarray(Image.open(sys.argv[i+1]).convert("RGB").filter(ImageFilter.GaussianBlur(1.1))).astype("f4")/255; a=(a+(a-fine)*.55).clip(0,1); rg=np.random.default_rng(3+int((re.search(r"_(\d+)\.png$",sys.argv[i+1]) or [0,0])[1]))      # a film's pictures do not share their grain
    g=np.asarray(Image.fromarray((np.clip(a-.80,0,1)*5*255).clip(0,255).astype("u1")).filter(ImageFilter.GaussianBlur(w*.006))).astype("f4")/255; a=1-(1-a)*(1-.07*g)          # a trace of glare round the brightest edges
    y,x=np.mgrid[0:h,0:w]; r2=((x/w-.5)**2+(y/h-.5)**2); a*=(1-.22*r2)[...,None]
    n=np.asarray(Image.fromarray(rg.normal(128,40,(h,w)).clip(0,255).astype("u1")).filter(ImageFilter.GaussianBlur(min(.55*w/900,.75)))).astype("f4")/128-1; n/=n.std(); lum=a.mean(2)
    for c,k in((0,1.00016),(2,.99984)): a[...,c]=np.asarray(Image.fromarray(a[...,c]).transform((w,h),Image.AFFINE,(1/k,0,w/2*(1-1/k),0,1/k,h/2*(1-1/k)),Image.BICUBIC))      # red and blue are not quite the same size
    amp=.0022+.0085*np.sqrt((lum*(1-lum)).clip(0,.25)); a=a+(n*amp)[...,None]
    for c,g_ in((0,.45),(1,.20),(2,.60)): a[...,c]+=rg.normal(0,1,(h,w))*amp*g_      # the colour noise of a sensor at ISO 400: strongest in blue, amounts by eye
    Image.fromarray((a.clip(0,1)*255+.5).astype("u1")).save(sys.argv[i+2],quality=93,subsampling=0); sys.exit()
# ================================================================ pose: plain numbers, no Blender, so that anybody can check it
def layout():
    import importlib.util as u
    q=u.spec_from_file_location("layout",R+"/v2/layout.py"); L=u.module_from_spec(q); sys.dont_write_bytecode=True; q.loader.exec_module(L); return L
def _tr(x,z): m=np.eye(4); m[0,3]=x; m[2,3]=z; return m
def _ry(t): m=np.eye(4); m[0,0]=m[2,2]=np.cos(t); m[0,2]=np.sin(t); m[2,0]=-np.sin(t); return m       # +t tips the top forward (+x)
def _ab(x,z,t): return _tr(x,z)@_ry(t)@_tr(-x,-z)
def pose(kn,an,tilt=None):
    """Where every moving group stands. kn: knee bent, degrees (0 to 120). an: shin forward over the foot, degrees (-20 to 20). tilt: shin forward of plumb, degrees; left out, the foot is flat.
    Returns {group: 4x4}, mm, in leg coordinates turned about the ankle axis. The drives follow: each housing turns about its trunnion until it points at its eye, each rod keeps its eye on the pin."""
    L=layout(); d=np.radians; tilt=an if tilt is None else tilt; G=dict(shank=np.eye(4),thigh=_ab(0,L.KNEE_Z,-d(kn)),foot=_ab(0,L.ANKLE_Z,-d(an)))
    for b,r,(ex,ez),(tx,tz),z,th in(("kbody","krod",L.K_EYE,L.K_TRUN,L.KNEE_Z,kn),("abody","arod",L.A_EYE,L.A_TRUN,L.ANKLE_Z,an)):
        x1,_,z1,_=_ab(0,z,-d(th))@[ex,0,ez,1]; t=np.arctan2(x1-tx,z1-tz)-np.arctan2(ex-tx,ez-tz); G[b]=_ab(tx,tz,t); G[r]=_tr(x1,z1)@_ry(t)@_tr(-ex,-ez)
    P=_ab(0,L.ANKLE_Z,d(tilt)); return {k:P@m for k,m in G.items()}
SPIN={"kbody":((r"hub|hub_spacer|back_iron|magnet|taper_sleeve|tab_washer|lock_nut|washer_shaft|bearing_shim|pull_inner|screw|rear_inner|rear_sleeve|disc_ring|friction_disc|disc_carrier|disc_key|magnet_cup|encoder_magnet",1.),(r"needle|needle_cage",.5),(r"pull_ball|pull_cage",.41),(r"rear_ball|rear_cage",.42)),
      "abody":((r"hub|back_iron|magnet|taper_sleeve|tab_washer|lock_nut|washer_shaft|bearing_shim|pull_inner|screw|enc_holder|enc_magnet",1.),(r"needle|needle_cage",.5),(r"pull_ball|pull_cage",.41))}      # what turns with each ball screw, and how much of its turn: needles half, balls by their bearing's own rolling (1-d/D cos a)/2, contact angle 25 degrees assumed
def turning(grp,pid): return next((f for w,f in SPIN.get(grp,()) if re.fullmatch(w,pid)),0.)
def drives(kn,an):
    """How far each screw has turned since the neutral pose, radians about its own axis, from the rod's travel and the lead. Minus: right-hand thread, the nut comes out while the screw turns backwards (measured on the solids: the balls keep the same 0.07 mm to the groove at every travel; the other way round they cut 1.1 mm into it)"""
    L=layout(); G=pose(kn,an,0.); z={}
    for b,r,e,t,D_,l0,q in(("kbody","krod",L.K_EYE,L.K_TRUN,L.K_DIR,L.K_LEN,L.KD),("abody","arod",L.A_EYE,L.A_TRUN,L.A_DIR,L.A_LEN,L.AD)): x=G[r]@[e[0],0,e[1],1]; u=np.array([D_[0],0,D_[1]],"f8"); z[b]=(-2*np.pi*(float(np.hypot(x[0]-t[0],x[2]-t[1]))-l0)/q["lead"],np.array([t[0],0,t[1]],"f8"),u/np.linalg.norm(u))
    return z
def about(o,u,t):                                              # turned by t about the line through o along u
    K=np.array([[0,-u[2],u[1]],[u[2],0,-u[0]],[-u[1],u[0],0]]); m=np.eye(4); m[:3,:3]+=np.sin(t)*K+(1-np.cos(t))*K@K; m[:3,3]=o-m[:3,:3]@o; return m
def turns(files):
    """python v2/shoot.py turns MOTION.json ...: how far each screw turns from one picture of a computed motion to the next (60 a second)"""
    for f in files:
        q=json.load(open(f))["angles"]; T=np.array([[drives(k,a)[d][0]/(2*np.pi) for d in("kbody","abody")] for k,a in zip(q["knee_L"],q["ankle_L"])]); d=abs(np.diff(T,axis=0)); print("%s: %d pictures; most turns between two: knee %.2f at %d, ankle %.2f at %d"%(os.path.basename(f),len(T),d[:,0].max(),d[:,0].argmax(),d[:,1].max(),d[:,1].argmax()))
def checkpose():
    """Measures on the meshes, not on the layout: do the bush in each drive's eye and the pin it turns on stay in one place, does the housing stay on its trunnion, does the rod stay in line with its housing?"""
    L=layout(); Z={}
    def mid(mod,i,ends=False):                                 # middle of a piece in x and z, neutral pose
        if mod not in Z: Z[mod]=(np.load(f"{OUT}/{mod}.npz"),{p["id"]:p for p in json.load(open(f"{JS}/{mod}.json"))["parts"]})
        z,j=Z[mod]; m=np.array(j[i]["T"][0],"f8").reshape(3,4); v=z[i+":v"]@m[:,:3].T+m[:,3]; return np.r_[(v.min(0)+v.max(0))/2,1.],j[i]["group"]
    pin,gp=mid("knee","crank_pin"); bush,gb=mid("kdrive","eye_bush"); fp,ga=mid("ankle","fork_pin"); ring,gr=mid("spring","eye_ring"); kt,g1=mid("kdrive","trunnion_sleeve"); at,g2=mid("adrive","trunnion_pin"); print("groups:",gp,gb,"|",ga,gr,"|",g1,g2)
    d=lambda a,b:float(np.hypot(a[0]-b[0],a[2]-b[2])); worst=0.; tk=np.array([L.K_TRUN[0],0,L.K_TRUN[1],1]); ta=np.array([L.A_TRUN[0],0,L.A_TRUN[1],1]); print(f"neutral: knee pin to bush {d(pin,bush):.4f}  ankle pin to eye ball {d(fp,ring):.4f}  knee trunnion to layout {d(kt,tk):.4f}  ankle {d(at,ta):.4f} mm"); rng={"k":[],"a":[]}
    for kn in range(0,121,10):
        for an in range(-20,21,5):
            G=pose(kn,an,7.); u=lambda g,c:G[g][:3,:3]@np.r_[c[0],0,c[1]]; line=lambda g,r,c,t:np.linalg.norm(np.cross(u(g,c),u(r,c)))+abs(np.cross((G[r]@np.r_[(pin if r=="krod" else fp)[:3],1]-G["shank"]@t)[:3]/200,u(g,c))[1])
            e=[d(G["thigh"]@pin,G["krod"]@bush),d(G["foot"]@fp,G["arod"]@ring),d(G["kbody"]@kt,G["shank"]@tk),d(G["abody"]@at,G["shank"]@ta),200*line("kbody","krod",L.K_DIR,tk),200*line("abody","arod",L.A_DIR,ta)]; worst=max(worst,*e)
            rng["k"].append(d(G["krod"]@bush,G["shank"]@tk)-L.K_LEN); rng["a"].append(d(G["arod"]@ring,G["shank"]@ta)-L.A_LEN)
    print(f"117 poses, knee 0 to 120, ankle -20 to 20: worst miss of pin, trunnion or line {worst:.4f} mm"); print(f"rod travel, knee {min(rng['k']):.1f} to {max(rng['k']):.1f} (layout {L.KD['travel']}), ankle {min(rng['a']):.1f} to {max(rng['a']):.1f} (layout {L.AD['travel']})"); return worst
if "turns" in sys.argv[1:2]: turns(sys.argv[2:]); sys.exit(0)
if "checkpose" in sys.argv: sys.exit(0 if checkpose()<.05 else 1)
import bpy
from math import radians,sin,cos,atan2,pi,tan
from mathutils import Vector,Matrix
from mathutils.geometry import delaunay_2d_cdt
ARG=sys.argv[sys.argv.index("--")+1:]; SHOTS=ARG[0].split(","); DEST=ARG[1]; W=int(ARG[2]) if len(ARG)>2 else 900; SPP=int(ARG[3]) if len(ARG)>3 else 32; SEC=float(ARG[4]) if len(ARG)>4 else 100
MODS="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()
# ================================================================ materials: metres, linear colour
class Mt:
    def __init__(s,name,col,rough,metal=0.,bevel=.00025,**k):
        s.m=m=bpy.data.materials.new(name); m.use_nodes=True; s.t=m.node_tree; s.b=s.t.nodes["Principled BSDF"]; s.set(Base_Color=(*col,1),Roughness=rough,Metallic=metal,**k); s.nrm=None
        if bevel: n=s.n("ShaderNodeBevel"); n.samples=2; n.inputs[0].default_value=bevel; s.nrm=n.outputs[0]; s.l(s.nrm,s.b.inputs["Normal"]); s.l(s.nrm,s.b.inputs["Coat Normal"])
    def set(s,**k):
        for q,v in k.items(): s.b.inputs[q.replace("_"," ")].default_value=v
    def n(s,t,**k):
        n=s.t.nodes.new(t)
        for q,v in k.items():
            if hasattr(n,q): setattr(n,q,v)
            else: n.inputs[q.replace("_"," ")].default_value=v
        return n
    def l(s,x,y): s.t.links.new(x,y)
    def x(s,op,*a):                                            # arithmetic
        q=s.n("ShaderNodeMath",operation=op)
        for i,z in enumerate(a):
            if isinstance(z,(int,float)): q.inputs[i].default_value=z
            else: s.l(z,q.inputs[i])
        return q.outputs[0]
    def xyz(s,v): q=s.n("ShaderNodeSeparateXYZ"); s.l(v,q.inputs[0]); return q.outputs
    def vec(s,*a):
        q=s.n("ShaderNodeCombineXYZ")
        for i,z in enumerate(a):
            if isinstance(z,(int,float)): q.inputs[i].default_value=z
            else: s.l(z,q.inputs[i])
        return q.outputs[0]
    def co(s,scale=(1,1,1)):
        c=s.n("ShaderNodeTexCoord"); p=s.n("ShaderNodeMapping"); p.inputs["Scale"].default_value=scale; s.l(c.outputs["Object"],p.inputs[0]); o=s.n("ShaderNodeObjectInfo"); a=s.n("ShaderNodeVectorMath",operation="ADD"); s.l(p.outputs[0],a.inputs[0]); s.l(s.vec(o.outputs["Random"],0,0),a.inputs[1]); return a.outputs[0]
    def flat(s):                                               # two coordinates in the plane of the face, whichever way it looks
        c=s.n("ShaderNodeTexCoord"); p=s.xyz(c.outputs["Object"]); n=[s.x("ABSOLUTE",q) for q in s.xyz(c.outputs["Normal"])]; z=s.x("GREATER_THAN",n[2],s.x("MAXIMUM",n[0],n[1])); xx=s.x("GREATER_THAN",n[0],n[1]); mix=lambda f,a,b:s.x("ADD",s.x("MULTIPLY",a,s.x("SUBTRACT",1.,f)),s.x("MULTIPLY",b,f)); return mix(z,mix(xx,p[0],p[1]),p[0]),mix(z,p[2],p[1]),z
    def ramp(s,f,lo,hi,a0,a1):
        r=s.n("ShaderNodeMapRange"); s.l(f,r.inputs[0])
        for i,z in enumerate((lo,hi,a0,a1)): r.inputs[1+i].default_value=z
        return r.outputs[0]
    def noise(s,scale,detail=5.,rough=.6,stretch=(1,1,1)): q=s.n("ShaderNodeTexNoise",Scale=scale,Detail=detail,Roughness=rough); s.l(s.co(stretch),q.inputs["Vector"]); return q.outputs[0]
    def rough(s,f,lo,hi,a0,a1): s.l(s.ramp(f,lo,hi,a0,a1),s.b.inputs["Roughness"]); return s
    def worn(s,lo,hi,scale=70.): return s.rough(s.noise(scale,6.,.68),.36,.66,lo,hi)
    def bump(s,h,dist,strength=1.):
        q=s.n("ShaderNodeBump"); q.inputs["Strength"].default_value=strength; q.inputs["Distance"].default_value=dist; s.l(h,q.inputs["Height"])
        if s.nrm: s.l(s.nrm,q.inputs["Normal"])
        s.nrm=q.outputs[0]; s.l(s.nrm,s.b.inputs["Normal"]); return s
    def mix(s,f,c0,c1,to="Base Color"):
        q=s.n("ShaderNodeMix",data_type="RGBA"); s.l(f,q.inputs["Factor"])
        for i,c in ((6,c0),(7,c1)):
            if isinstance(c,tuple): q.inputs[i].default_value=(*c,1)
            else: s.l(c,q.inputs[i])
        if to: s.l(q.outputs[2],s.b.inputs[to])
        return q.outputs[2]
    def edge(s,lo=.03,hi=.20):                                 # 1 on a worn edge: where the rounded normal leaves the true one
        b=[q for q in s.t.nodes if q.type=="BEVEL"][0]; g=s.n("ShaderNodeNewGeometry"); d=s.n("ShaderNodeVectorMath",operation="DOT_PRODUCT"); s.l(b.outputs[0],d.inputs[0]); s.l(g.outputs["Normal"],d.inputs[1]); e=s.x("SUBTRACT",1.,d.outputs["Value"]); return s.x("MULTIPLY",s.ramp(e,lo,hi,0.,1.),s.ramp(s.noise(420.,5.,.7),.42,.60,0.,1.))
def process(s,lines=1.,aniso=1.,coat=False):
    """The marks each part's own process leaves, weighted by the numbers of renders/marks.py that hang on the object (mka: turn, mill, grind; mkb: roll, blast, mould; mkc: oil, dust, peen).
    turned: a groove every .12 mm round the axis. milled: arcs .35 apart on flat faces. ground: fine scratches of uneven depth round the axis or along the face. rolled: a faint grain along the sheet. blasted: small dents. peened: round dimples .15 mm across (assumed: no intensity is given yet), under the coat only (coat=True); they take away every line and the way of the shine.
    Gives a height in micrometres and sets the way the highlight is drawn out. Everything in metres."""
    at=lambda n:s.n("ShaderNodeAttribute",attribute_type="OBJECT",attribute_name=n).outputs
    def vm(op,p,q):
        k=s.n("ShaderNodeVectorMath",operation=op); s.l(p,k.inputs[0])
        if isinstance(q,tuple): k.inputs[1].default_value=q
        else: s.l(q,k.inputs[1])
        return k.outputs["Value" if op in("DOT_PRODUCT","LENGTH") else "Vector"]
    A,M_=s.x("ADD",0.,0.),lambda a,b:s.x("MULTIPLY",a,b); mix=lambda f,a,b:s.x("ADD",M_(a,s.x("SUBTRACT",1.,f)),M_(b,f)); one=lambda w,k:(lambda q:(s.l(M_(w,k),q.inputs["W"]),q.outputs[0])[1])(s.n("ShaderNodeTexNoise",noise_dimensions="1D",Scale=1.,Detail=3.,Roughness=.7))
    P=s.n("ShaderNodeTexCoord").outputs["Object"]; ax=at("axd")["Vector"]; trn=at("trn")["Fac"]; a=s.xyz(at("mka")["Vector"]); b=s.xyz(at("mkb")["Vector"]); pn=s.xyz(at("mkc")["Vector"])[2] if coat else 0.; un=s.x("SUBTRACT",1.,pn); d=vm("SUBTRACT",P,at("axo")["Vector"]); h=vm("DOT_PRODUCT",d,ax); c=vm("CROSS_PRODUCT",ax,d); q=s.x("ADD",h,M_(vm("LENGTH",c,(0,0,0)),1.37))      # q grows along a cylinder and also outwards on its end face
    u,v,_=s.flat(); du=s.x("ADD",u,.31); dv=s.x("ADD",v,-.17); arc=s.x("SQRT",s.x("ADD",M_(du,du),M_(dv,dv)))
    saw=lambda w,pitch:(lambda f:M_(f,f))(s.x("ABSOLUTE",M_(s.x("SUBTRACT",s.x("FRACT",M_(w,1/pitch)),.5),2.)))                       # round-nosed tool: hollows with sharp ridges between them
    turn=M_(M_(a[0],trn),s.x("ADD",M_(saw(q,.00012),1.3),M_(one(q,9e3),.7))); mill=M_(s.x("MAXIMUM",M_(a[1],s.x("SUBTRACT",1.,trn)),M_(M_(a[0],s.x("SUBTRACT",1.,trn)),.6)),s.x("ADD",M_(saw(arc,.00035),1.1),M_(one(arc,6e3),.8)))
    grind=M_(M_(a[2],one(mix(trn,v,q),5.5e4)),.9); roll=M_(M_(b[0],one(v,2.2e4)),.7); n=s.n("ShaderNodeTexNoise",Scale=6500.,Detail=1.5); s.l(P,n.inputs["Vector"]); blast=M_(M_(b[1],n.outputs[0]),4.); H=s.x("ADD",s.x("ADD",turn,mill),s.x("ADD",s.x("ADD",grind,roll),blast)); H=M_(M_(H,lines),un)
    if coat: k=s.n("ShaderNodeTexVoronoi",feature="SMOOTH_F1",Scale=6600.,Smoothness=.35); s.l(P,k.inputs["Vector"]); H=s.x("ADD",H,M_(M_(pn,k.outputs["Distance"]),4.))
    along=s.x("MINIMUM",s.x("ADD",M_(s.x("ADD",a[0],a[2]),trn),M_(b[0],.0)),1.); t=s.n("ShaderNodeVectorTransform",vector_type="VECTOR",convert_from="OBJECT",convert_to="WORLD"); s.l(vm("ADD",c,(1e-6,2e-6,1e-6)),t.inputs[0]); s.l(t.outputs[0],s.b.inputs["Tangent"]); s.l(M_(M_(along,un),.55*aniso),s.b.inputs["Anisotropic"]); s.b.inputs["Anisotropic Rotation"].default_value=.25
    return H,s.x("ADD",M_(b[1],.10),M_(pn,.28))                         # height, and how much rougher the blasted skin is
def oiled(s):                                                  # grease or oil where the record puts it: a thin uneven film over the metal
    c=s.xyz(s.n("ShaderNodeAttribute",attribute_type="OBJECT",attribute_name="mkc").outputs["Vector"]); s.l(s.x("MULTIPLY",c[0],s.ramp(s.noise(160.,4.,.6),.40,.62,.15,1.)),s.b.inputs["Coat Weight"]); s.b.inputs["Coat Roughness"].default_value=.07; s.b.inputs["Coat IOR"].default_value=1.47; q=s.n("ShaderNodeBump"); q.inputs["Strength"].default_value=.35; q.inputs["Distance"].default_value=.00012; s.l(s.noise(420.,2.),q.inputs["Height"]); s.l(q.outputs[0],s.b.inputs["Coat Normal"])
def machined(name,col,lo,hi,pitch=.0003,depth=.0000022,bevel=.0003):     # bare metal: satin, the lines of its own process, edges rubbed bright
    s=Mt(name,col,.3,1.,bevel); H,dull=process(s); e=s.edge(.02,.16); big=s.noise(45.,3.,.55); fine=s.noise(700.,3.,.6)
    s.l(s.x("ADD",s.x("SUBTRACT",s.x("MULTIPLY",s.ramp(big,.3,.7,lo+(hi-lo)*.25,hi-(hi-lo)*.25),s.ramp(fine,.3,.7,.92,1.08)),s.x("MULTIPLY",e,lo*.5)),dull),s.b.inputs["Roughness"]); s.mix(e,col,tuple(min(1.,c*1.45) for c in col)); s.bump(H,.000001,.8); oiled(s); return s
def grain(name,col,rough,h,scale,metal=0.,bevel=.0003,strength=.5,**k): s=Mt(name,col,rough,metal,bevel,**k); s.bump(s.noise(scale,2.,.5),h,strength); return s
def scuffs(s):                                                 # worn by trousers, table legs, kerbs: short scratches in a few groups, most of them low down
    z=s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"])[2]; low=s.ramp(z,.10,.30,1.,.12); k=0.
    for a,b in((1.1,.3),(-.5,.9),(.15,1.4)): u,v,_=s.flat(); w=s.x("MULTIPLY",s.x("SUBTRACT",s.noise(14.,1.),.5),.012); u=s.x("ADD",u,w); v=s.x("SUBTRACT",v,w); q=s.n("ShaderNodeTexNoise",Scale=1.,Detail=2.,Distortion=.25); s.l(s.vec(s.x("MULTIPLY",s.x("ADD",u,s.x("MULTIPLY",v,b)),85.),s.x("MULTIPLY",s.x("SUBTRACT",v,s.x("MULTIPLY",u,a)),1700.),a*9.),q.inputs["Vector"]); k=s.x("MAXIMUM",k,s.ramp(q.outputs[0],.69,.76,0.,1.))
    k=s.x("MULTIPLY",s.x("MULTIPLY",k,low),s.ramp(s.noise(22.,2.,.5),.60,.68,0.,1.)); s.bump(s.x("SUBTRACT",1.,k),.000012,.5); return k
def paint(name,col,lo,hi,coat):                                # sprayed satin paint: slight orange peel, scratches down to a dark primer
    s=Mt(name,col,.4,0.,.0005,Coat_Weight=coat[0],Coat_Roughness=coat[1]); s.nrm=None; b=[q for q in s.t.nodes if q.type=="BEVEL"][0]; b.samples=4; b.inputs[0].default_value=.0005; s.nrm=b.outputs[0]; s.worn(lo,hi,60.); s.bump(s.noise(19.,2.,.45),.0011,.16); s.bump(s.noise(650.,2.,.5),.000035,.5); s.l(s.nrm,s.b.inputs["Coat Normal"]); k=s.x("MULTIPLY",scuffs(s),.40); tone=s.mix(s.ramp(s.noise(9.,4.,.6),.3,.7,0.,1.),tuple(q*.93 for q in col),tuple(q*1.06 for q in col),None); s.mix(k,tone,(.075,.072,.068)); return s
def anod(name,col,lo,hi,bare,wear=True,metal=0.,amount=.35):
    s=Mt(name,col,.4,metal,.00028,IOR=1.52); H,dull=process(s,.8,.8,coat=True); s.l(s.x("ADD",s.ramp(s.noise(60.,6.,.68),.36,.66,lo,hi),s.x("MULTIPLY",dull,.4)),s.b.inputs["Roughness"]); s.bump(H,.000001,.8)      # the oxide follows the lines beneath it
    wearmark=scuffs(s) if name=="al_titan" else 0.
    if wear: e=s.x("MAXIMUM",s.x("MULTIPLY",s.edge(),amount),s.x("MULTIPLY",wearmark,.28)); s.mix(e,col,bare); s.l(s.x("MAXIMUM",e,metal),s.b.inputs["Metallic"])
    return s
def braid(name,c0,c1,metal,rough,pitch):                       # crossed strands
    s=Mt(name,c0,rough,metal,0); u,v,_=s.flat(); k=2*pi/pitch; p=s.x("SINE",s.x("MULTIPLY",s.x("ADD",u,v),k)); q=s.x("SINE",s.x("MULTIPLY",s.x("SUBTRACT",u,v),k)); h=s.x("ADD",s.x("MULTIPLY",s.x("MULTIPLY",p,q),.5),.5); s.mix(h,c0,c1); s.bump(h,pitch*.18,.9); return s
def carbon(name):
    tow=.0020; s=Mt(name,(.012,.012,.013),.34,0.,.00025,Coat_Weight=1.,Coat_Roughness=.045,Coat_IOR=1.55); c=s.n("ShaderNodeTexCoord"); p=s.xyz(c.outputs["Object"]); nz=s.x("ABSOLUTE",s.xyz(c.outputs["Normal"])[2]); fl=s.n("ShaderNodeAttribute",attribute_type="OBJECT",attribute_name="flat").outputs["Fac"]; f=s.x("MULTIPLY",fl,s.x("GREATER_THAN",nz,.27)); mix=lambda a,b:s.x("ADD",s.x("MULTIPLY",a,s.x("SUBTRACT",1.,f)),s.x("MULTIPLY",b,f)); wv=s.xyz(s.n("ShaderNodeAttribute",attribute_type="OBJECT",attribute_name="wv").outputs["Vector"])      # wv: which way this part narrows, its mean radius: the cloth then runs over a dome without a seam
    px=s.x("ADD",p[0],.011); ang=s.x("ARCTAN2",p[1],px); rad=s.x("SQRT",s.x("ADD",s.x("MULTIPLY",px,px),s.x("MULTIPLY",p[1],p[1]))); u=s.x("DIVIDE",mix(s.n("ShaderNodeAttribute",attribute_type="GEOMETRY",attribute_name="cu").outputs["Fac"],p[0]),tow); v=s.x("DIVIDE",mix(s.x("SUBTRACT",p[2],s.x("MULTIPLY",rad,wv[0])),p[1]),tow)
    t=s.x("LESS_THAN",s.x("FRACT",s.x("MULTIPLY",s.x("ADD",s.x("FLOOR",u),s.x("FLOOR",v)),.25)),.5); fu=s.x("SUBTRACT",s.x("FRACT",u),.5); fv=s.x("SUBTRACT",s.x("FRACT",v),.5); m4=lambda z:s.x("SUBTRACT",1.,s.x("POWER",s.x("ABSOLUTE",s.x("MULTIPLY",z,2.)),4.)); pick=lambda a_,b_:s.x("ADD",s.x("MULTIPLY",a_,t),s.x("MULTIPLY",b_,s.x("SUBTRACT",1.,t))); q4=lambda a_,b_:s.x("FRACT",s.x("MULTIPLY",s.x("ADD",s.x("FLOOR",a_),b_),.25))
    along=pick(s.x("SUBTRACT",s.x("MULTIPLY",q4(u,v),2.),.5),s.x("SUBTRACT",s.x("MULTIPLY",q4(v,u),2.),1.5)); h=s.x("MULTIPLY",m4(pick(fu,fv)),m4(along))      # a tow: flat crown, round sides, diving under its neighbours at both ends of a float two tows long
    st=s.n("ShaderNodeTexNoise",Scale=1.,Detail=2.,Roughness=.6); s.l(s.vec(s.x("MULTIPLY",pick(u,v),34.),s.x("MULTIPLY",pick(v,u),.55),s.x("MULTIPLY",t,7.)),st.inputs["Vector"]); fib=st.outputs[0]      # bundles of fibres along each tow
    s.mix(s.ramp(fib,.3,.7,0.,1.),(.009,.009,.010),(.024,.025,.027)); s.l(s.ramp(fib,.3,.7,.42,.30),s.b.inputs["Roughness"]); keep=s.nrm; s.l(s.x("MULTIPLY",s.ramp(h,0.,.35,.30,1.),s.ramp(fib,.28,.72,.28,.72)),s.b.inputs["Specular IOR Level"]); s.bump(s.x("ADD",h,s.x("MULTIPLY",fib,.10)),.00010,.22); tv=s.n("ShaderNodeVectorTransform",vector_type="VECTOR",convert_from="OBJECT",convert_to="WORLD"); s.l(s.vec(s.x("MULTIPLY",p[1],-1.),px,1e-5),tv.inputs[0]); s.l(tv.outputs[0],s.b.inputs["Tangent"]); s.b.inputs["Anisotropic"].default_value=.82; s.l(s.x("MULTIPLY",t,.25),s.b.inputs["Anisotropic Rotation"])      # warp and weft mirror the lamp in two directions: that is what makes the pattern of real cloth
    q=s.n("ShaderNodeBump"); q.inputs["Strength"].default_value=.10; q.inputs["Distance"].default_value=.0006; s.l(s.noise(38.,2.),q.inputs["Height"]); s.l(keep,q.inputs["Normal"]); s.l(q.outputs[0],s.b.inputs["Coat Normal"]); return s
def laid(name):                                                # a 2x2 twill pressed flat in its mould, on the cloth map of its part, under a clear coat of its own. Fibres mirror like brushed metal: dull across, sharp along, so a whole tow lights up or goes dark by the way it runs. The cloth has no relief: a mould has pressed it, only the bundles' lie differs
    tow=.0020; s=Mt(name,(.012,.012,.013),.30,0.,.00025,Coat_Weight=1.,Coat_Roughness=.035,Coat_IOR=1.55); uv=s.xyz(s.n("ShaderNodeUVMap",uv_map="cloth").outputs[0]); keep=s.nrm
    def ns(a,b,c=0.,d=2.): q=s.n("ShaderNodeTexNoise",Scale=1.,Detail=d,Roughness=.55); s.l(s.vec(a,b,c),q.inputs["Vector"]); return q.outputs[0]
    def one(w): q=s.n("ShaderNodeTexWhiteNoise",noise_dimensions="1D"); s.l(w,q.inputs["W"]); return q.outputs["Value"]
    mul=lambda a,b:s.x("MULTIPLY",a,b); add=lambda a,b:s.x("ADD",a,b); sub=lambda a,b:s.x("SUBTRACT",a,b); fl=lambda a:s.x("FLOOR",a); fr=lambda a:s.x("FRACT",a); ab=lambda a:s.x("ABSOLUTE",a)
    wav=lambda c:add(mul(sub(ns(mul(uv[0],28.),mul(uv[1],28.),c),.5),.9),mul(sub(ns(mul(uv[0],160.),mul(uv[1],160.),c+5.),.5),.26))      # nobody lays a cloth dead straight: slow drift, small wobble, in tows
    u=add(s.x("DIVIDE",uv[0],tow),wav(0.)); v=add(s.x("DIVIDE",uv[1],tow),wav(11.))
    t=s.x("LESS_THAN",fr(mul(add(fl(u),fl(v)),.25)),.5); pick=lambda a,b:add(mul(a,t),mul(b,sub(1.,t))); q4=lambda a,b:fr(mul(add(fl(a),b),.25))
    fa,fb=pick(u,v),pick(v,u); idn=add(fl(fa),mul(t,997.)); r1,r2,r3=one(idn),one(add(idn,.37)),one(add(idn,.71))      # each tow has its own width, lie and shine, all the way along
    ac=mul(sub(fr(fa),.5),2.); al=mul(pick(sub(mul(q4(u,v),2.),.5),sub(mul(q4(v,u),2.),1.5)),2.); p5=lambda z,e:s.x("POWER",ab(z),e)      # t=1: warp, runs along v; t=0: weft. A float is two tows long: -1 to 1 along and across it
    fib=ns(mul(fa,26.),mul(fb,.30),mul(t,7.)); fine=ns(mul(fa,95.),mul(fb,.7),add(mul(t,7.),3.),1.); f=add(mul(fib,.55),mul(fine,.45)); s.mix(s.ramp(f,.35,.65,0.,1.),(.008,.008,.0085),(.015,.0155,.0165))
    s.l(add(add(.30,mul(sub(r1,.5),.07)),mul(sub(f,.5),.10)),s.b.inputs["Roughness"])
    rag=mul(sub(ns(mul(fa,3.),mul(fb,5.),4.,1.),.5),.16); slit=s.ramp(add(add(ab(ac),rag),mul(r2,.05)),.90,1.03,1.,.55); dive=s.ramp(add(p5(al,3.),mul(rag,.8)),.55,1.05,1.,.62)      # resin stands dark in the thin gaps and where a tow dives under its neighbour
    s.l(mul(mul(slit,dive),mul(add(.46,mul(r3,.24)),add(.60,mul(f,.80)))),s.b.inputs["Specular IOR Level"])
    tn=s.n("ShaderNodeTangent",direction_type="UV_MAP",uv_map="cloth"); s.l(tn.outputs[0],s.b.inputs["Tangent"]); s.b.inputs["Anisotropic"].default_value=.80; s.l(add(mul(sub(1.,t),.25),add(mul(sub(r2,.5),.022),mul(sub(ns(mul(fb,.35),idn,9.,0.),.5),.020))),s.b.inputs["Anisotropic Rotation"])
    vm=lambda op,*q:(lambda k:([s.l(x,k.inputs[n]) for n,x in enumerate(q)],k.outputs[0])[1])(s.n("ShaderNodeVectorMath",operation=op)); sc=lambda x,w:(lambda k:(s.l(x,k.inputs[0]),s.l(w,k.inputs["Scale"]),k.outputs[0])[2])(s.n("ShaderNodeVectorMath",operation="SCALE")); T=tn.outputs[0]; B=vm("CROSS_PRODUCT",keep,T)      # a float bends over its neighbours like a shallow bridge, .05 high on 4 long, and lights up only where it leans the right way. Reckoned as a direction, not as a height: a height jumps at every edge of a tow and draws a bright rim there
    lean=mul(al,add(.055,mul(r1,.025))); roll=add(mul(sub(r3,.5),.04),mul(sub(f,.5),.07)); du=add(mul(lean,sub(1.,t)),mul(roll,t)); dv=add(mul(lean,t),mul(roll,sub(1.,t))); s.l(vm("NORMALIZE",vm("ADD",keep,vm("ADD",sc(T,du),sc(B,dv)))),s.b.inputs["Normal"])
    h=add(mul(ns(mul(uv[0],38.),mul(uv[1],38.),2.,.4),.00060),mul(ns(mul(uv[0],240.),mul(uv[1],240.),4.,0.),.000006)); q=s.n("ShaderNodeBump"); q.inputs["Strength"].default_value=.14; q.inputs["Distance"].default_value=1.; s.l(h,q.inputs["Height"]); s.l(keep,q.inputs["Normal"]); s.l(q.outputs[0],s.b.inputs["Coat Normal"]); return s      # the clear coat: rubbed and polished, it flows a little and knows nothing of the weave
def layered(name,c0,c1,pitch,rough,metal,axis=None):           # stacked sheets or plies seen on edge
    s=Mt(name,c0,rough,metal,.0001); c=s.n("ShaderNodeTexCoord"); z=s.xyz(c.outputs["Object"])[2 if axis is None else axis]; w=s.x("ADD",s.x("MULTIPLY",s.x("SINE",s.x("MULTIPLY",s.x("ADD",z,s.x("MULTIPLY",s.noise(60.,2.),.0002)),2*pi/pitch)),.5),.5); s.mix(w,c0,c1); s.bump(w,pitch*.12,.6); return s
def pcb():
    s=Mt("pcb",(.010,.014,.013),.36,0.,.00012,Coat_Weight=.55,Coat_Roughness=.16); u,v,_=s.flat(); d=s.n("ShaderNodeTexVoronoi",distance="CHEBYCHEV",feature="F1",Scale=430.); s.l(s.vec(u,v,0.),d.inputs["Vector"]); w=s.x("FRACT",s.x("MULTIPLY",d.outputs["Distance"],2.6)); e=s.x("MULTIPLY",s.ramp(w,.40,.46,0.,1.),s.ramp(w,.70,.76,1.,0.)); s.mix(e,(.007,.0105,.010),(.022,.034,.030)); s.bump(e,.000035,.8); return s
def pane(name,c,rough,ior):                                    # a thin pane: light goes straight through, tinted, and the surface mirrors a little. (True refraction would leave everything behind it unlit here)
    s=Mt(name,c,rough,0.,0); o=[q for q in s.t.nodes if q.type=="OUTPUT_MATERIAL"][0]; t=s.n("ShaderNodeBsdfTransparent"); t.inputs[0].default_value=(*(q**.5 for q in c),1); g=s.n("ShaderNodeBsdfGlossy",Roughness=rough); f=s.n("ShaderNodeFresnel",IOR=ior); m=s.n("ShaderNodeMixShader"); s.l(f.outputs[0],m.inputs[0]); s.l(t.outputs[0],m.inputs[1]); s.l(g.outputs[0],m.inputs[2]); w=s.n("ShaderNodeBsdfDiffuse"); w.inputs[0].default_value=(.42,.40,.37,1); k=s.n("ShaderNodeMixShader"); s.l(s.x("ADD",s.x("MULTIPLY",s.ramp(s.noise(1900.,1.,.5),.755,.80,0.,1.),.07),s.ramp(s.noise(35.,4.,.6),.40,.70,.0,.008)),k.inputs[0]); s.l(m.outputs[0],k.inputs[1]); s.l(w.outputs[0],k.inputs[2]); s.l(k.outputs[0],o.inputs[0]); return s      # single specks of dust and a thin veil
def knit(name,col):                                            # the sleeve round the socket's neck: plain knit, wales up the leg, pulled unevenly, with a stitched hem at both ends (z 557 and 622 mm)
    s=Mt(name,col,.9,0.,.0008,Sheen_Weight=.4,Sheen_Roughness=.45); p=s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"]); a=s.x("MULTIPLY",s.x("ARCTAN2",p[1],p[0]),.037); mul=lambda a,b:s.x("MULTIPLY",a,b); add=lambda a,b:s.x("ADD",a,b); sub=lambda a,b:s.x("SUBTRACT",a,b)
    u=add(a,mul(sub(s.noise(26.,3.),.5),.0042)); v=add(p[2],mul(sub(s.noise(31.,3.,.5),.5),.0050)); fu=sub(s.x("FRACT",s.x("DIVIDE",u,.00135)),.5); leg=s.x("ABSOLUTE",fu); st=s.x("FRACT",add(s.x("DIVIDE",v,.00100),mul(leg,1.5)))
    yarn=mul(s.x("SINE",mul(st,pi)),s.x("SINE",mul(s.x("FRACT",mul(leg,2.)),pi))); yarn=s.x("POWER",s.x("MAXIMUM",yarn,0.),.55); hair=s.noise(1900.,3.,.6); e=s.x("MINIMUM",sub(p[2],.557),sub(.622,p[2])); dash=mul(mul(s.ramp(s.x("ABSOLUTE",sub(e,.0052)),.0002,.0008,1.,0.),s.x("LESS_THAN",s.x("FRACT",s.x("DIVIDE",a,.0031)),.68)),1.); hem=s.ramp(e,.0050,.0060,1.,0.)
    s.mix(add(mul(yarn,.6),mul(hair,.4)),tuple(c*.42 for c in col),tuple(min(1,c*1.12) for c in col)); s.bump(add(yarn,mul(hair,.25)),.00030,.7); s.bump(mul(hem,.0007),1.,.6); return s
def webbing(name,col):                                         # narrow woven tape: cords of warp side by side, each going over and under; 8 wide across x, its length runs along z and round the folds along y
    s=Mt(name,col,.62,0.,0,Sheen_Weight=.25,Sheen_Roughness=.4); p=s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"]); mul=lambda a,b:s.x("MULTIPLY",a,b); add=lambda a,b:s.x("ADD",a,b); sub=lambda a,b:s.x("SUBTRACT",a,b)
    u=s.x("DIVIDE",add(p[0],mul(sub(s.noise(210.,2.),.5),.00010)),.00050); v=s.x("DIVIDE",add(add(p[2],p[1]),mul(sub(s.noise(170.,2.),.5),.00016)),.00125); q=s.x("FLOOR",u); a=s.x("FRACT",add(v,mul(s.x("FRACT",mul(q,.5)),1.)))
    cord=s.x("POWER",s.x("SINE",mul(s.x("FRACT",u),pi)),.7); over=s.x("POWER",s.x("SINE",mul(a,pi)),.45); h=mul(cord,over); fil=s.n("ShaderNodeTexNoise",Scale=1.,Detail=1.); s.l(s.vec(mul(p[0],16000.),mul(add(p[2],p[1]),900.),q),fil.inputs["Vector"])
    s.mix(add(mul(h,.75),mul(fil.outputs[0],.25)),tuple(c*.40 for c in col),tuple(min(1.,c*1.25) for c in col)); s.bump(add(h,mul(fil.outputs[0],.10)),.00016,.7); return s
def handled(s,spots):                                          # traces of hands where hands go (x, |y|, z, reach, mm in the leg): the skin's grease wipes the matt surface smoother, in smears with fine ridges; and a breath of dust in the corners. Little: seen in the light's reflection, not as dirt
    mul=lambda a,b:s.x("MULTIPLY",a,b); add=lambda a,b:s.x("ADD",a,b); sub=lambda a,b:s.x("SUBTRACT",a,b); o=s.n("ShaderNodeTexCoord").outputs["Object"]; p=s.xyz(o); near=0.
    for x,y,z,R_ in spots:
        d=add(add(s.x("POWER",sub(p[0],x*.001),2.),s.x("POWER",sub(s.x("ABSOLUTE",p[1]),y*.001),2.)),s.x("POWER",sub(p[2],z*.001),2.)); near=s.x("MAXIMUM",near,s.ramp(s.x("SQRT",d),R_*.00035,R_*.001,1.,0.))
    smear=s.n("ShaderNodeTexNoise",Scale=1.,Detail=3.,Roughness=.5,Distortion=.5); s.l(s.vec(mul(add(p[0],mul(p[2],.4)),110.),0.,mul(sub(p[2],mul(p[0],.4)),60.)),smear.inputs["Vector"]); ridge=s.n("ShaderNodeTexWave",Scale=330.,Distortion=9.,Detail=1.); s.l(o,ridge.inputs["Vector"])
    g=mul(near,s.ramp(smear.outputs[0],.40,.72,0.,1.)); i=s.b.inputs["Roughness"]; was=i.links[0].from_socket if i.is_linked else i.default_value; new=sub(was,mul(g,add(.018,mul(ridge.outputs["Fac"],.008))))
    ao=s.n("ShaderNodeAmbientOcclusion",samples=3); ao.inputs["Distance"].default_value=.0022; du=mul(s.ramp(ao.outputs["AO"],.35,.75,1.,0.),s.ramp(s.noise(140.,5.,.7),.42,.66,0.,.16)); c=s.b.inputs["Base Color"]; base=c.links[0].from_socket if c.is_linked else tuple(c.default_value)[:3]; s.mix(du,base,(.30,.28,.25)); s.l(add(new,mul(du,1.2)),i)
def used(s,glossy=False,use=None):
    """What a season in a workshop leaves outside: fine wood dust that lies on what looks up, in corners and low on the foot; single specks; on the highest rims, which touch bench and floor when the leg is laid down, crossing hairlines; on lacquer the prints of fingers where hands take hold. How much hangs on the object: use (0: a part inside), proud (how far out its rim stands, m). Amounts chosen by eye beside photographs of worn legs"""
    mul=lambda a,b:s.x("MULTIPLY",a,b); add=lambda a,b:s.x("ADD",a,b); sub=lambda a,b:s.x("SUBTRACT",a,b); at=lambda n:s.n("ShaderNodeAttribute",attribute_type="OBJECT",attribute_name=n).outputs["Fac"]; use=at("use") if use is None else use; g=s.n("ShaderNodeNewGeometry").outputs; up=s.xyz(g["Normal"])[2]; pz=s.xyz(g["Position"])[2]; o=s.n("ShaderNodeTexCoord").outputs["Object"]; p=s.xyz(o)
    clump=s.ramp(s.noise(48.,6.,.68),.40,.68,.12,1.); gr=s.ramp(s.noise(2300.,2.,.75),.44,.62,.25,1.); ao=s.n("ShaderNodeAmbientOcclusion",samples=3); ao.inputs["Distance"].default_value=.0028; nook=s.ramp(ao.outputs["AO"],.38,.80,1.,0.); low=s.ramp(pz,.0,.17,1.,0.)
    d=mul(clump,mul(gr,add(add(mul(s.ramp(up,.30,.98,0.,1.),.20),mul(nook,.22)),mul(low,.20)))); v=s.n("ShaderNodeTexVoronoi",Scale=240.); s.l(o,v.inputs["Vector"]); c=s.xyz(v.outputs["Color"]); speck=mul(s.ramp(sub(v.outputs["Distance"],mul(c[1],.075)),0.,.015,1.,0.),mul(s.x("GREATER_THAN",c[0],.90),s.ramp(up,-.5,.7,.15,.9))); d=mul(use,s.x("MAXIMUM",d,mul(speck,.55)))
    k=0.; w=sub(s.x("ABSOLUTE",p[1]),at("proud")); rim=mul(s.x("GREATER_THAN",at("proud"),.001),s.ramp(w,-.0016,-.0002,0.,1.))
    for a,b,f in((.35,3400.,3.),(-1.1,2900.,5.),(-.15,3100.,9.)): q=s.n("ShaderNodeTexNoise",Scale=1.,Detail=1.,Distortion=.2); s.l(s.vec(mul(add(p[0],mul(p[2],a)),19.),mul(sub(p[2],mul(p[0],a)),b/(1+a*a)**.5),f),q.inputs["Vector"]); k=s.x("MAXIMUM",k,s.ramp(q.outputs[0],.72,.80,0.,1.))
    k=mul(mul(use,rim),mul(k,s.ramp(s.noise(60.,3.),.42,.62,.05,.34)))
    B=s.b.inputs; now=lambda i:B[i].links[0].from_socket if B[i].is_linked else B[i].default_value
    base=now("Base Color"); base=base if B["Base Color"].is_linked else tuple(base)[:3]; m=s.mix(k,base,(.16,.155,.15),None); s.mix(d,m,(.33,.285,.225)); r=now("Roughness"); s.l(s.x("MINIMUM",add(add(r,mul(k,.12)),mul(d,1.3)),1.),B["Roughness"]); keep=s.x("MAXIMUM",sub(1.,mul(d,2.2)),0.)
    for i in("Metallic","Coat Weight"):
        z=now(i)
        if B[i].is_linked or z>0: s.l(mul(z,keep),B[i])
    if glossy:                                                 # four fingers and a thumb, 9 to 13 wide, ridges .5 apart: seen only where a light is mirrored
        hand=0.
        for x_,y_,z_,R_ in((20.,40.,455.,45.),(-45.,40.,385.,50.),(25.,75.,690.,70.),(-60.,60.,720.,60.),(30.,35.,215.,40.)): e=add(add(s.x("POWER",sub(p[0],x_*.001),2.),s.x("POWER",sub(s.x("ABSOLUTE",p[1]),y_*.001),2.)),s.x("POWER",sub(p[2],z_*.001),2.)); hand=s.x("MAXIMUM",hand,s.ramp(s.x("SQRT",e),R_*.0006,R_*.001,1.,0.))
        v=s.n("ShaderNodeTexVoronoi",Scale=52.,Randomness=.8); s.l(s.vec(p[0],p[1],mul(p[2],.72)),v.inputs["Vector"]); c=s.xyz(v.outputs["Color"]); tip=mul(s.x("GREATER_THAN",c[0],.45),s.ramp(add(v.outputs["Distance"],mul(sub(s.noise(420.,2.),.5),.10)),.16,.34,1.,0.)); ridge=add(.55,mul(s.x("SINE",mul(add(v.outputs["Distance"],mul(s.noise(70.,2.),.35)),52./.00050*.019)),.45)); wipe=s.ramp(s.noise(16.,3.,.6),.50,.66,0.,1.); haze=s.ramp(s.noise(7.,4.,.6),.35,.70,.0,.018)
        s.l(add(add(now("Coat Roughness"),haze),mul(use,mul(hand,add(mul(mul(tip,ridge),.16),mul(wipe,.030))))),B["Coat Roughness"])
    return s
def fabric(name,col,pitch):
    s=Mt(name,col,.9,0.,0,Sheen_Weight=.4,Sheen_Roughness=.45); u,v,_=s.flat(); k=2*pi/pitch; h=s.x("ADD",s.x("MULTIPLY",s.x("MULTIPLY",s.x("SINE",s.x("MULTIPLY",u,k)),s.x("SINE",s.x("MULTIPLY",v,k))),.5),.5); s.mix(h,tuple(c*.45 for c in col),col); s.bump(h,pitch*.3,.8); return s
FIN=json.load(open(R+"/renders/materials.json"))["finishes"]; col=lambda n:tuple(FIN[n]["linear"]); lo_=lambda n:FIN[n]["rough"][0]; hi_=lambda n:FIN[n]["rough"][1]      # colours and roughness: renders/materials.py, shared with the page
MOULD="plastic_black plastic_white nylon rubber rubber_orange silicone silicone_dark".split(); BARE="al_milled ti steel steel_ground brass bronze copper_bar".split()
def library():
    M={}
    bump_={"steel_black":2600.,"al_bead":3200.,"plastic_black":2600.,"nylon":2600.,"rubber":1500.,"rubber_orange":1500.,"foam":1400.,"chip":6000.}; deep={"al_bead":.00003,"plastic_black":.00002,"nylon":.00005,"rubber":.00004,"rubber_orange":.00003,"foam":.0005,"chip":.000012}
    for n,f in FIN.items():
        c,lo,hi=col(n),lo_(n),hi_(n); met=f["metal"]; k={}
        if "coat" in f: k.update(Coat_Weight=f["coat"][0],Coat_Roughness=f["coat"][1])
        if "ior" in f: k["IOR"]=f["ior"]
        if "sss" in f: k.update(Subsurface_Weight=f["sss"][0],Subsurface_Scale=f["sss"][1])
        if "transmission" in f: k["Transmission_Weight"]=f["transmission"]
        if n in BARE: M[n]=machined(n,c,lo,hi,bevel=.0002 if n.startswith("steel") else .0003)
        elif "edge" in f: M[n]=anod(n,c,lo,hi,tuple(f["edge"]["linear"]),True,met,f["edge"]["amount"]); M[n].set(**k)
        elif n in("carbon","carbon_satin"): M[n]=laid(n) if n=="carbon" else carbon(n); M[n].set(Coat_Weight=f["coat"][0],Coat_Roughness=f["coat"][1]); n=="carbon_satin" and (M[n].set(Specular_IOR_Level=.26),setattr(M[n].b.inputs["Anisotropic"],"default_value",.60))
        elif n=="carbon_edge": M[n]=layered(n,(.010,.010,.011),(.055,.055,.057),.00028,hi,0.)
        elif n=="laminations": M[n]=layered(n,(.12,.125,.14),(.34,.34,.35),.00035,hi,1.)
        elif n in("pane_smoke","pane_clear"): M[n]=pane(n,c,hi,f["ior"])
        elif n=="pcb": M[n]=pcb()
        elif n=="paint_titan": M[n]=paint(n,c,lo,hi,f["coat"])
        elif n=="fabric": M[n]=fabric(n,c,.0009); M["cuff_knit"]=knit("cuff_knit",c); M["webbing"]=webbing("webbing",tuple(k*.55 for k in c)); M["stray"]=Mt("stray",tuple(min(1.,k*1.9+.03) for k in c),.6,0.,0,Sheen_Weight=.5); M["thread"]=Mt("thread",tuple(min(1.,k*2.1) for k in c),.55,0.,0,Sheen_Weight=.3)
        elif n=="braid_steel": M[n]=braid(n,(.14,.14,.14),(.62,.61,.60),1.,hi,.0011)
        elif n=="braid_nylon": M[n]=braid(n,(.004,.004,.004),(.034,.034,.036),0.,hi,.0012)
        elif n in bump_: M[n]=grain(n,c,(lo+hi)/2,deep[n],bump_[n],met,.00008 if n=="chip" else .0003,**k)
        else: M[n]=Mt(n,c,(lo+hi)/2,met,0 if n in("copper_wire","label","grease","heatshrink") or n.startswith("cable") else .0001 if n in("solder","nickel","ceramic","kapton") else .0003,**k)
        if hi>lo and n not in("carbon","carbon_satin","paint_titan") and "edge" not in f and n not in BARE: M[n].worn(lo,hi,{"copper_wire":240.,"solder":800.,"pcb_gold":300.,"nickel":200.}.get(n,90. if met else 200.))
    for n in("paint_titan","plastic_black"): handled(M[n],((2.,50.,452.,24.),(-26.,48.,468.,15.),(-14.,55.,492.,20.),(-24.,50.,250.,26.)))
    for n in MOULD:                                            # where the two halves of the mould met: a line .12 wide and .02 proud, round the middle of the part
        s=M[n]; at=lambda q:s.n("ShaderNodeAttribute",attribute_type="OBJECT",attribute_name=q).outputs["Vector"]; d=s.n("ShaderNodeVectorMath",operation="SUBTRACT"); s.l(s.n("ShaderNodeTexCoord").outputs["Object"],d.inputs[0]); s.l(at("prt"),d.inputs[1]); k=s.n("ShaderNodeVectorMath",operation="DOT_PRODUCT"); s.l(d.outputs[0],k.inputs[0]); s.l(at("prn"),k.inputs[1])
        s.bump(s.x("MULTIPLY",s.ramp(s.x("ABSOLUTE",k.outputs["Value"]),.00002,.00007,1.,0.),s.xyz(at("mkb"))[2]),.00002,1.)
    s=M["rubber"]; ao=s.n("ShaderNodeAmbientOcclusion",samples=6,only_local=True); ao.inputs["Distance"].default_value=.004; nook=s.x("MULTIPLY",s.ramp(ao.outputs["AO"],.30,.78,1.,0.),s.x("MULTIPLY",s.ramp(s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"])[2],layout().FLOOR_Z*.001+.007,layout().FLOOR_Z*.001+.013,1.,0.),s.ramp(s.noise(130.,4.,.6),.30,.62,.25,.85)))
    w=s.x("MULTIPLY",s.xyz(s.n("ShaderNodeAttribute",attribute_type="OBJECT",attribute_name="mkc").outputs["Vector"])[1],s.x("MULTIPLY",s.ramp(s.noise(55.,7.,.72),.38,.66,0.,1.),s.ramp(s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"])[2],layout().FLOOR_Z*.001+.002,layout().FLOOR_Z*.001+.011,.50,.07))); w=s.x("MAXIMUM",w,nook); s.mix(w,col("rubber"),(.150,.138,.118)); s.l(s.ramp(w,0.,.8,lo_("rubber"),.95),s.b.inputs["Roughness"])      # the sole has been on the ground
    for n in("carbon","carbon_satin","paint_titan","plastic_black","al_black","al_titan","al_bead","al_milled","steel_black","rubber","foam","silicone_dark"):
        if n in M: used(M[n],n=="carbon")
    s=M["cell_wrap"]; s.bump(s.noise(150.,3.,.5,(1,1,.12)),.0002,.25); s=M["kapton"]; s.bump(s.noise(260.,3.),.00008,.4); s=M["heatshrink"]; s.bump(s.noise(420.,3.),.0002,.3); M["led"].set(Emission_Color=(*FIN["led"]["emission"][0],1),Emission_Strength=FIN["led"]["emission"][1])
    def sec(name,col,metal,rough=.40):                         # a face cut with a saw and then lapped: satin, half metal so that it reads whatever it mirrors, fine lines, on every part in another direction
        s=Mt("cut_"+name,col,rough,metal*.4,0); p=s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"]); t=s.x("MULTIPLY",s.n("ShaderNodeObjectInfo").outputs["Random"],pi); co,si=s.x("COSINE",t),s.x("SINE",t); al=s.x("ADD",s.x("MULTIPLY",p[0],co),s.x("MULTIPLY",p[2],si)); ac=s.x("SUBTRACT",s.x("MULTIPLY",p[2],co),s.x("MULTIPLY",p[0],si))
        q=s.n("ShaderNodeTexNoise",Scale=1.,Detail=3.); s.l(s.vec(s.x("MULTIPLY",al,60.),0.,s.x("MULTIPLY",ac,2200.)),q.inputs["Vector"]); s.rough(q.outputs[0],.3,.7,rough*.8,rough*1.3); s.mix(s.ramp(q.outputs[0],.3,.7,0.,1.),tuple(k*.86 for k in col),tuple(k*1.06 for k in col)); base=s.b.inputs["Base Color"].links[0].from_socket; rn=s.x("FRACT",s.x("MULTIPLY",s.n("ShaderNodeObjectInfo").outputs["Random"],7.31)); s.l(s.n("ShaderNodeHueSaturation").outputs[0],s.b.inputs["Base Color"]); h=[q for q in s.t.nodes if q.type=="HUE_SAT"][0]; s.l(base,h.inputs["Color"]); s.l(s.x("ADD",.62,s.x("MULTIPLY",rn,.50)),h.inputs["Value"]); return s
    al=sec("al",(.50,.505,.515),1.); alt=sec("al_plate",(.44,.425,.40),1.); st=sec("steel",(.30,.30,.30),1.); C={k:al for k in("al_milled","al_black","al_titan","al_bead")}; C.update({k:st for k in("steel","steel_ground","steel_black","spring_paint")}); C["al_titan"]=alt; C["foam"]=sec("foam",(.10,.10,.105),0.,.9); C["ti"]=sec("ti",(.33,.31,.285),1.); C["brass"]=sec("brass",(.52,.37,.15),1.); C["bronze"]=sec("bronze",(.40,.235,.115),1.); C["copper_wire"]=C["copper_bar"]=sec("copper",(.60,.27,.15),1.); C["magnet"]=sec("magnet",(.10,.10,.105),1.,.4); C["laminations"]=M["laminations"]; C["carbon"]=C["carbon_satin"]=M["carbon_edge"]
    C["plastic_black"]=C["nylon"]=C["heatshrink"]=sec("plastic",(.045,.045,.047),0.,.5); C["rubber"]=sec("rubber",(.028,.028,.029),0.,.6)
    return {k:v.m for k,v in M.items()},{k:(C[k].m if k in C else M[k].m) for k in M}
# ================================================================ solids
def mesh(name,V,F,Nn=None,mats=(),mi=None):
    me=bpy.data.meshes.new(name); F=np.asarray(F,"i4"); me.vertices.add(len(V)); me.vertices.foreach_set("co",np.asarray(V,"f4").ravel()); me.loops.add(F.size); me.loops.foreach_set("vertex_index",F.ravel()); me.polygons.add(len(F)); me.polygons.foreach_set("loop_start",np.arange(0,F.size,3,dtype="i4")); me.polygons.foreach_set("loop_total",np.full(len(F),3,"i4"))
    for m in mats: me.materials.append(m)
    if mi is not None: me.polygons.foreach_set("material_index",np.asarray(mi,"i4"))
    me.update(); me.polygons.foreach_set("use_smooth",np.full(len(F),Nn is not None,bool))
    return me
def put(me,mw,name=None): o=bpy.data.objects.new(name or me.name,me); o.matrix_world=mw; bpy.context.collection.objects.link(o); return o
def cap(S):                                                    # S: segments (k,2,2) of the outline in the cut plane, mm -> points, triangles
    q=np.round(S.reshape(-1,2)/2e-3).astype("i8"); u,i,inv=np.unique(q,axis=0,return_index=True,return_inverse=True); P=S.reshape(-1,2)[i]; E=inv.reshape(-1,2); E=E[E[:,0]!=E[:,1]]; E=np.unique(np.sort(E,1),axis=0)
    if len(E)<3: return None
    P0=P.mean(0); v,_,f,*_=delaunay_2d_cdt([Vector(p) for p in (P-P0).tolist()],E.tolist(),[],0,1e-6)
    f=np.array([t for t in f if len(t)==3],"i4"); v=np.array([tuple(p) for p in v])+P0
    if not len(f): return None
    c=v[f].mean(1); A,B=P[E[:,0]],P[E[:,1]]; k=np.zeros(len(c),bool)
    for j in range(0,len(c),2000):
        q=c[j:j+2000,None,:]; s=(A[None,:,1]>q[...,1])!=(B[None,:,1]>q[...,1]); d=B[:,1]-A[:,1]; d=np.where(d==0,1e-12,d); xi=A[:,0]+(q[...,1]-A[:,1])*(B[:,0]-A[:,0])/d; k[j:j+2000]=((s&(q[...,0]<xi)).sum(1)%2)==1
    return (v,f[k]) if k.any() else None
def clip(V,Nn,F):                                              # keep y>=0; world mm
    V=V.astype("f8"); d=V[:,1].copy(); d[np.abs(d)<1e-3]=1e-3; pos=d>0; c=pos[F].sum(1); keep=F[c==3]; vs=[V]; ns=[Nn]; fs=[keep]; src=[np.nonzero(c==3)[0]]; seg=[]; n0=len(V)
    for want in (1,2):
        f=F[c==want]; w_=np.nonzero(c==want)[0]
        if not len(f): continue
        p=pos[f]; lone=np.argmax(p if want==1 else ~p,1); r=np.arange(len(f)); a,b,e=f[r,lone],f[r,(lone+1)%3],f[r,(lone+2)%3]
        def cutp(i,j): t=(d[i]/(d[i]-d[j]))[:,None]; return V[i]+t*(V[j]-V[i]),Nn[i]+t*(Nn[j]-Nn[i])
        (p1,m1),(p2,m2)=cutp(a,b),cutp(a,e); i1=n0+np.arange(len(f)); i2=i1+len(f); n0+=2*len(f); vs+=[p1,p2]; ns+=[m1,m2]; seg.append(np.stack([p1[:,[0,2]],p2[:,[0,2]]],1))
        src+=[w_]*want; fs+=[np.stack([a,i1,i2],1)] if want==1 else [np.stack([i1,b,e],1),np.stack([i1,e,i2],1)]
    V,Nn,F=np.concatenate(vs),np.concatenate(ns),np.concatenate(fs); k0=len(vs[0])
    if len(V)>k0: _,ix,iv=np.unique(np.concatenate([np.round(V[k0:]*500),np.round(Nn[k0:]*12)],1),axis=0,return_index=True,return_inverse=True); iv=iv.ravel(); V=np.concatenate([V[:k0],V[k0:][ix]]); Nn=np.concatenate([Nn[:k0],Nn[k0:][ix]]); F=np.where(F>=k0,k0+iv[np.maximum(F-k0,0)],F)
    mi=np.zeros(len(F),"i4"); src=np.concatenate(src)
    if seg:
        k=cap(np.concatenate(seg))
        if k: v,f=k; src=np.concatenate([src,np.full(len(f),-1)]); F=np.concatenate([F,f+len(V)]); mi=np.concatenate([mi,np.ones(len(f),"i4")]); V=np.concatenate([V,np.stack([v[:,0],0*v[:,0],v[:,1]],1)]); Nn=np.concatenate([Nn,np.tile([0,-1.,0],(len(v),1))])
    return V,Nn,F,mi,src
# whole in the cutaway, as in a museum section: shafts, screws, balls, springs, cells
WHOLE=re.compile(r"(?<!ball_)(screw(?!_nut)|bolt|ball(?!_?(?:nut|liner|ring))|roller|needle|(^|_)pin(_|$|\d)|shaft|coil(?!_former)|(^|_)cell(_|$|\d)|dowel|rivet|locknut)",re.I)
def turned(V,F):                                               # is it a turned part, and about which line?
    n=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); A=np.linalg.norm(n,axis=1); c=V[F].mean(1); best=(0.,2,None)
    for k in (2,1,0):
        i,j=[q for q in range(3) if q!=k]; o=(V.min(0)+V.max(0))/2; x,y=c[:,i]-o[i],c[:,j]-o[j]; r=np.hypot(x,y)+1e-9; t=np.abs(n[:,i]*y-n[:,j]*x)/r/np.maximum(A,1e-12); w=np.hypot(n[:,i],n[:,j])/np.maximum(A,1e-12)>.2; sc=(A[(t<.12)|~w].sum()/max(A.sum(),1e-9)) if A[w].sum()>.15*A.sum() else 0.
        if sc>best[0]+.02: best=(sc,k,o)
    sc,k,o=best; return (1. if sc>.80 else 0.,[float(q==k) for q in range(3)],(o if o is not None else V.mean(0))*.001)
def weave(V,F,m):                                              # does this shell narrow upwards (1), downwards (-1) or stand upright (0), and how far is it from the leg's middle on average, m
    v=V@m[:,:3].T+m[:,3]+[11.,0,0]; n=np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]); A=np.linalg.norm(n,axis=1)+1e-12; c=v[F].mean(1); r=np.hypot(c[:,0],c[:,1])+1e-9; k=(n[:,2]*(n[:,0]*c[:,0]+n[:,1]*c[:,1])/r/A).sum()/A.sum(); return [1. if k>.12 else -1. if k<-.12 else 0.,float((r*A).sum()/A.sum()*.001),0.]
CLOTH={}
def lay(me,V,F,pid):                                           # where every corner lies on the part's own cloth (renders/layup.py), kept as a map in metres
    import layup
    if pid not in CLOTH: CLOTH[pid]=layup.kept(V,F,pid); print("cloth on %s: stretched %.2f to %.2f"%(pid,*CLOTH[pid]["stretch"]),flush=True)
    k=2. if re.search(r"cowl|knee_cap",pid) else 1.; q=me.uv_layers.new(name="cloth");      # the small, strongly bent parts are laid in a lighter cloth, tows 1.0 mm wide; the others 2.0
    q.data.foreach_set("uv",(layup.lie(CLOTH[pid],V,F)*k).astype("f4").ravel())
def tag(ob,t,m=None):
    d,o=np.array(t[1]),np.array(t[2])
    if m is not None: d=m[:3,:3]@d; o=m[:3,:3]@o+m[:3,3]*.001
    ob["trn"]=float(t[0]); ob["axd"]=[float(q) for q in d]; ob["axo"]=[float(q) for q in o]
def S4(T,off=(0,0,0)): m=np.array(T,"f8").reshape(3,4); m=np.vstack([m,[0,0,0,1]]); m[:3,3]+=off; return m
def EXPL(mod,pid,c):                                           # where each module hangs in the exploded picture, mm
    x,y,z=c
    if mod=="ankle" and re.match(r"disc_|spring_|stop_|quiet_",pid): t=(x-18.)*-.208+(z-93.6)*.978; return (225-.208*1.5*t,0,-150+.978*1.5*t)      # the helper spring stands beside the ankle, drawn out along its own axis
    if mod=="loom" and z>480: return (0,0,120)
    if mod=="loom": return (0,95,0) if y>0 else (0,-95,0)      # what is not a wire stays with the side it is screwed to
    if mod=="covers": return (-330,0,0) if x<-14 or re.search(r"guard|pane|cap_film|joint_cap",pid) else (430,0,0)
    if mod=="frame": return (0,95,0) if y>0 else (0,-95,0)
    return dict(socket=(0,0,250),knee=(0,0,120),kdrive=(-190,0,20),adrive=(-190,0,-55),spring=(-190,0,-125),ankle=(0,0,-75),foot=(0,0,-165),battery=(300,0,40),boards=(190,0,-20),loom=(105,0,0))[mod]
WEARER=None
def wearer(c):                                                 # the person of person/ in one instant of a step; gives back where the three parts of the limb are, and the drives between them
    global WEARER
    sys.path.insert(0,R+"/person"); import person
    if WEARER is None: WEARER=person.add()
    kept=os.path.join(os.environ.get("PERSON_OUT",""),str(c["walk"])+".json"); a=json.load(open(kept)) if os.path.isfile(kept) else c["walk"]                                                 # a dictionary of angles, a name in person.WALK, or "stride0.55": that moment of the computed stride, 0 = the machine's heel comes down
    if "film" in c:                                            # picture number c["at_"] of a movement whose cloth is solved (person/film.py); he stays near x=0 and the room goes past him by the distance walked
        import motion
        if wearer.film is None: w,fps,name=motion.named(WEARER,c["film"]); wearer.film=(w,WEARER.film(w,fps,name=name),fps)
        w,F_,fps=wearer.film; M=WEARER.at(F_,c["at_"]); c["slide"]=float(w[c["at_"]].get("travel",0.))-float(w[0].get("travel",0.))
    elif isinstance(a,str) and a.startswith("stride"):           # cloth already solved over two whole strides (PERSON_OUT/film/walk): the second one is used
        import motion; w=motion.walk(WEARER,strides=2.); M=WEARER.at(WEARER.film(w,name="walk"),int(round((1+float(a[6:]))/2*(len(w)-1))))
    else: M=WEARER.pose(person.WALK[a] if isinstance(a,str) else a); WEARER.drape()
    q=M["angles"]; kn,an=(q["knee_R"],q["ankle_R"]) if isinstance(q,dict) else q
    have=[k for k in("shorts","shirt","boot") if bpy.data.objects.get("person_"+k)]
    if len(have)<3: raise SystemExit(f"the person is not dressed yet (only {have}): no picture.")       # he is never shown without shirt, shorts and a boot on his own foot
    mm=lambda m:np.diag([1e3]*3+[1.])@np.array(m,"f8")@np.diag([1e-3]*3+[1.]); G={k:mm(M[k]) for k in("thigh","shank","foot")}; own=pose(kn,an,0.); G.update({k:G["shank"]@own[k] for k in("kbody","krod","abody","arod")})
    place.ang=(kn,an); miss=max(np.linalg.norm((G[k]-G["shank"]@own[k])[:3,3]) for k in("thigh","foot")); assert miss<.05,f"person and leg disagree by {miss:.2f} mm"; print(f"person: knee {kn:.1f} ankle {an:.1f} degrees; the person's joints and the leg's agree to {miss:.3f} mm",flush=True); return G
def shod(M):                                                   # his second boot, on the machine's foot: a trial. It goes in only without its soles, and the limb would have to be 23 mm shorter (analysis/leg2/foot.py --boot)
    import look; Z=np.load(R+"/person/src/boot.npz"); P=Z["V"].astype("f8")*[1,-1,1]+[-.084,0,0]; import person as pp; o=bpy.data.objects.new("shod",pp.mesh("shod",P,Z["F"][:,::-1],Z["T"][Z["F"][:,::-1]] if len(Z["T"])==len(P) else Z["T"],[look.leather()])); q=o.data.attributes.new("rest","FLOAT_VECTOR","POINT"); q.data.foreach_set("vector",P.astype("f4").ravel()); bpy.context.collection.objects.link(o); m=np.array(M,"f8").copy(); m[:3,3]*=.001; o.matrix_world=Matrix(m.tolist())
wearer.film=None
def cubic(k,y,t):                                              # smooth between the motion's own sixtieths
    i=int(np.clip(np.floor(t),0,len(y)-2)); u=min(max(t-i,0.),1.); p=y[max(i-1,0)],y[i],y[i+1],y[min(i+2,len(y)-1)]; return p[1]+.5*u*(p[2]-p[0]+u*(2*p[0]-5*p[1]+4*p[2]-p[3]+u*(3*(p[1]-p[2])+p[3]-p[0])))
def place(c):
    place.ang=None; return stands(c)
def stands(c):                                                 # groups of this shot: the pose, then where the person's leg stands (mm)
    if c.get("person"):                                        # the person of person/ or no picture; never another figure
        if "walk" not in c: raise SystemExit("this shot shows the person but names no moment of the step (walk=...): no picture")
        if not os.path.isfile(R+"/person/person.py"): raise SystemExit("the person is missing: there is no person/person.py beside v2/. No picture, and no other figure is drawn in its place")
        place.last=wearer(c); return place.last
    if c.get("leg"):                                           # a computed motion, the machine alone: the shin stands still, thigh and foot swing about it. slow: so many pictures for one of the motion's; L is the machine's side (walker/motion.mjs)
        a=json.load(open(c["film"]))["angles"]; t=c["at_"]/c.get("slow",1); q=[np.asarray(a[k],"f8") for k in("knee_L","ankle_L")]; k=np.arange(len(q[0])); f=lambda y,t:float(cubic(k,y,t)); place.at=lambda d:(f(q[0],t+d),f(q[1],t+d)); place.ang=place.at(0.); return pose(*place.ang,0.)
    if "pose" not in c or os.environ.get("POSE")=="0": return {}
    m=np.eye(4); m[:3,3]=c.get("stand",(0,0,0)); G={k:m@g for k,g in pose(*c["pose"]).items()}; place.ang=tuple(c["pose"][:2])
    if "lie" in c: q=resting(G,c["lie"]); G={k:q@g for k,g in G.items()}
    return G
def resting(G,turn):                                           # laid on its inner side on a flat top at z=0: it tips until its centre of mass can sink no further. Mass is taken as even over all solids (assumed)
    P=[];mv=np.zeros(4)
    for r in REC:
        if r["mod"]=="loom": continue
        for _,m in r["obs"]:
            q=G[r["group"]]@m if r["group"] in G else m; v=r["V"]@q[:3,:3].T+q[:3,3]; t=v[r["F"]]; w=np.einsum("ij,ij->i",t[:,0],np.cross(t[:,1],t[:,2]))/6; w=w*np.sign(w.sum()); mv+=[*(w@t.sum(1)/4),w.sum()]; P.append(v[::max(1,len(v)//400)] if len(v)<4000 else v[::5])
    P=np.concatenate(P); com=mv[:3]/mv[3]; P=P-com; rg=np.random.default_rng(3); D=rg.normal(size=(1500,3)); D/=np.linalg.norm(D,axis=1)[:,None]; D[:,1]=-abs(D[:,1]); P=P[np.unique([np.argmax(P@d) for d in D])]
    n=np.array((0.,-1.,0.)); h=(P@n).max(); st=.2
    while st>1e-5:
        T=n+rg.normal(size=(400,3))*st; T/=np.linalg.norm(T,axis=1)[:,None]; H=(P@T.T).max(0); i=H.argmin()
        if H[i]<h-1e-7: n,h=T[i],H[i]
        else: st*=.7
    up=-n; ax=np.array((0,0,1.)); ax=ax-up*(ax@up); ax/=np.linalg.norm(ax); B=np.stack([ax,np.cross(up,ax),up]); a=radians(turn); R3=np.array([[cos(a),-sin(a),0],[sin(a),cos(a),0],[0,0,1]])@B; low=sorted(-(P@n)+h)[:4]
    m=np.eye(4); m[:3,:3]=R3; m[:3,3]=np.array((0,0,h))-R3@com; print("lying: tipped %.1f degrees from flat on its side, lowest four hull points within %.2f mm"%(np.degrees(np.arccos(min(1,-n[1]))),low[3])); return m
REC=[]; OUTSIDE=("covers","socket","knee","ankle","foot")        # what dust and hands reach
sys.path.insert(0,R+"/renders"); import marks; MARKS=marks.table(JS)
def clear(V,F,N,turn=25.):                                      # normals reckoned anew from the shape. The packed solids keep them in steps of half a degree (v2/meshes.py), and lacquer shows every step as a stair in its reflections. Each corner takes the faces round its point that lean less than "turn" from its own (small ones, also from what is stored), so a real edge stays an edge; and a face that reaches far does not bend towards neighbours that turn on a much finer scale: else a rounding .5 wide is smeared over the long triangles beside it, and the edge looks melted (named by the judge of round 2). Gives back points, faces and normals: a point is doubled where its faces disagree
    un=lambda a:a/np.maximum(np.linalg.norm(a,axis=-1),1e-12)[...,None]
    k=np.unique(np.round(V*1000).astype("i8"),axis=0,return_inverse=True)[1].ravel(); P=V[F]; n=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]); l=np.linalg.norm(n,axis=1); u=un(n); N=un(N)
    pt=k[F].ravel(); fc=fc0=np.repeat(np.arange(len(F)),3); o=np.argsort(pt,kind="stable"); ps,g_=pt[o],o; a=np.searchsorted(ps,np.arange(k.max()+2)); num=np.diff(a); c=num[pt]; ids=np.repeat(np.arange(len(pt)),c); at=np.arange(c.sum())-np.repeat(np.cumsum(c)-c,c)+np.repeat(a[pt],c); g=g_[at]      # every corner against every corner at the same point
    A=(P[:,[1,2,0]]-P).reshape(-1,3); B=(P[:,[2,0,1]]-P).reshape(-1,3); f1,f2=fc[ids],fc[g]; U1,U2=u[f1],u[f2]; e=np.cross(U1,U2); sn=np.linalg.norm(e,axis=1); e=un(e); r=[]
    for q,U in((ids,U1),(g,U2)): d=np.cross(U,e); r.append(np.maximum(abs((A[q]*d).sum(1)),abs((B[q]*d).sum(1))))      # how far each of the two faces reaches in the direction in which the surface turns
    thin=2*l/np.maximum(np.linalg.norm(np.stack([A[0::3],A[1::3],A[2::3]]),axis=2).max(0),1e-12)<.03; W=N[F.ravel()].copy()      # a splinter thinner than .03 has no direction of its own: it takes that of the largest face it touches
    if thin.any(): q=thin[f1]&~thin[f2]; h=np.lexsort((-l[f2[q]],f1[q])); f_,at_=np.unique(f1[q][h],return_index=True); own=np.zeros((len(F),3)); own[f_]=u[f2[q][h][at_]]; t_=np.zeros(len(F),bool); t_[f_]=True; t_=t_[fc0]; W[t_]=own[fc0][t_]
    ct=cos(radians(turn)); keep=((U1*U2).sum(1)>ct)|((U2*W[ids]).sum(1)>ct)&(((U1*W[ids]).sum(1)>ct)&(np.maximum(r[0],r[1])<.6)|thin[f1]); keep=keep&~thin[f2]&(thin[f1]|~((sn>.035)&(r[1]<.4*r[0])&(r[0]>.6))); w=l[f2]*keep; Q=np.stack([np.bincount(ids,w*U2[:,j],len(pt)) for j in range(3)],1); m=np.linalg.norm(Q,axis=1); Q=np.where((m>1e-12)[:,None],un(Q),W)
    key=np.c_[F.ravel(),np.round(Q*3000).astype("i8")]; _,first,back=np.unique(key,axis=0,return_index=True,return_inverse=True); return V[F.ravel()[first]],back.reshape(-1,3).astype("i4"),Q[first]
SHINY=("carbon","paint_","plastic_","silicone","al_","pane_","rubber")
def load():                                                    # (panes marked glass are thin panes; the guard is painted laminate) read every module once; the shots then only move, hide or cut
    for mod in MODS+[q for q in os.environ.get("SKETCH","").split(",") if q]:      # SKETCH=folder/name,...: a drawing on trial, name.npz and name.json, not part of the leg
        fz,fj=(mod+".npz",mod+".json") if "/" in mod else (f"{OUT}/{mod}.npz",f"{JS}/{mod}.json"); mod=os.path.basename(mod)
        if not(os.path.exists(fz) and os.path.exists(fj)): 
            if os.environ.get("FARM"): sys.exit(f"FAILED: {mod} is missing, a picture without it is worth nothing")
            print("not here yet:",mod); continue
        try: Z=np.load(fz); J=json.load(open(fj)); have=set(Z.files)
        except Exception as e: print("cannot read",mod,e); continue
        n=0
        for p in J["parts"]:
            i=p["id"]
            if i+":v" not in have or not np.size(p.get("T",[])): print("no mesh:",mod,i); continue
            V,F=Z[i+":v"].astype("f8"),Z[i+":f"].astype("i4").reshape(-1,3); mt=[q if q in ML else print("unknown material",mod,q) or "plastic_black" for q in(p.get("mats") or [p["mat"]])]; mt=["pane_clear" if q=="glass" and "pane" in i else "paint_titan" if q=="al_titan" and i.startswith("guard_") else "webbing" if q=="fabric" and i=="lever_loop" else q for q in mt]; fm=Z[i+":m"].astype("i4").ravel() if i+":m" in have and len(mt)>1 else np.zeros(len(F),"i4"); Nn=Z[i+":n"].astype("f8"); ok=(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2]); F=F[ok]; fm=fm[ok].clip(0,len(mt)-1)
            if os.environ.get("BLIND") and (mod,i)==("kdrive","label_print"): k_=V[F][:,:,1].max(1)>-3.4; F=F[k_]; fm=fm[k_] if fm is not None else None; print("BLIND: the label's last line, DRAWN, NOT BUILT, is left out: for a blind judge only, never to be published",flush=True)
            if not len(F): continue
            V0,F0=V,F
            if len(V)>600 and any(q.startswith(SHINY) for q in mt): V,F,Nn=clear(V,F,Nn)
            me=mesh(i,V*.001,F,Nn,[ML[q] for q in mt],fm if len(mt)>1 else None); q=np.array(p["T"][0],"f8").reshape(3,4); "carbon" in mt and lay(me,V0@q[:,:3].T+q[:,3],F0,i); tr=turned(V,F); lo,hi=V.min(0),V.max(0); cn=np.array([[(lo,hi)[a>>k&1][k] for k in range(3)] for a in range(8)]); obs=[]; w=MARKS.get((mod,i)) or dict.fromkeys(marks.KEYS,0.); sz=hi-lo; j=int(np.argmin(sz)); j=tr[1].index(1.) if tr[0] and sz[tr[1].index(1.)]<1.2*max(sz) else j; mk=dict(mka=[w["turn"],w["mill"],w["grind"]],mkb=[w["roll"],w["blast"],w["mould"]],mkc=[w["oil"],w["dust"],w["peen"]],prn=[float(q==j) for q in range(3)],prt=[float(q)*.001 for q in (lo+hi)/2],wv=weave(V,F,np.array(p["T"][0],"f8").reshape(3,4)) if "carbon" in "".join(mt) else [0.,.06,0.])
            for T in np.array(p["T"],"f8").reshape(-1,12): m=S4(T); o=put(me,Matrix()); tag(o,tr); o["flat"]=1. if mod=="foot" else 0.; o["use"]=1. if mod in OUTSIDE else 0.; o["proud"]=float(np.abs((V@m[:3,:3].T+m[:3,3])[:,1]).max()*.001) if re.match(r"(knee|ankle)_guard_cap|guard_(left|right)$",i) else 0.; [o.__setitem__(q,w) for q,w in mk.items()]; obs.append((o,m)); n+=1
            REC.append(dict(roll={"kdrive":6.48,"adrive":4.96}.get(mod,0.),gap=float(np.median(np.linalg.norm(np.diff([m[:3,3] for _,m in obs],axis=0),axis=1))) if i=="ball" and len(obs)>2 else 1.,me=me,mod=mod,id=i,mat=mt[0],mats=mt,fm=fm,group=p.get("group","shank"),V=V,F=F,N=Nn,tr=tr,T0=np.array(p["T"][0],"f8").reshape(3,4),cn=cn,obs=obs))
        print(mod,len(J["parts"]),"parts",n,"pieces",flush=True)
    print("pieces in all:",sum(len(r["obs"]) for r in REC),flush=True)
def stepping(r,th):                                            # the balls in the nut roll along their groove and back through the return: all alike, so each one only goes part of the way to the next one's place
    C=np.array([m[:3,:3]@((r["V"].min(0)+r["V"].max(0))/2)+m[:3,3] for _,m in r["obs"]]); d=float(np.ptp(r["V"][:,0])); n=len(C); out=np.zeros((n,3)); br=[0]+[k for k in range(1,n) if np.linalg.norm(C[k]-C[k-1])>1.7*d]+[n]
    for a,b in zip(br,br[1:]):
        P=C[a:b]; k=b-a
        if k<4: continue
        shut=np.linalg.norm(P[0]-P[-1])<1.7*d; f=(.41*th*r["roll"]/r["gap"])%1.; q=lambda j:P[(np.arange(k)+j)%k] if shut else P[np.clip(np.arange(k)+j,0,k-1)]; p0,p1,p2,p3=q(-1),q(0),q(1),q(2); g=f*.5*(p2-p0+f*(2*p0-5*p1+4*p2-p3+f*(3*(p1-p2)+p3-p0)))
        if not shut: g[-1]=0.
        out[a:b]=g
    return out
CUT={}; KEPT={}                                              # KEPT: axles and cut pieces that stand in the scene already, while a film of the leg alone goes on
def axles(z,G,c):                                              # one axle for each drive and speed: what is hung on it turns, and blurs as a shutter open for half a picture would see it
    A={}
    for b,(th,o,u) in z.items():
        e=np.cross(u,[0,1.,0]); F=np.eye(4); F[:3,:3]=np.stack([e,np.cross(u,e),u],1); F[:3,3]=o; W_=G[b]@F; W_[:3,3]*=.001
        for f in sorted({f for _,f in SPIN[b]}):
            if ("axle",b,f) in KEPT:                           # the scene stands: only new angles
                h,base=KEPT["axle",b,f]; base.matrix_world=Matrix(W_.tolist())
                for q,d in zip(h.animation_data.action.fcurves[0].keyframe_points,(-1.,0.,1.)): q.co[1]=drives(*place.at(d))[b][0]*f
                h.animation_data.action.fcurves[0].update(); A[b,f]=(h,np.linalg.inv(F)); continue
            h=bpy.data.objects.new("axle",None); bpy.context.collection.objects.link(h); h.rotation_mode="XYZ"; base=bpy.data.objects.new("axle_seat",None); bpy.context.collection.objects.link(base); base.matrix_world=Matrix(W_.tolist()); h.parent=base; KEPT["axle",b,f]=(h,base)
            for k_,d in((0,-1.),(1,0.),(2,1.)): h.rotation_euler=(0,0,(drives(*place.at(d))[b][0] if hasattr(place,"at") and c.get("leg") else th)*f); h.keyframe_insert("rotation_euler",index=2,frame=k_)
            for cu in h.animation_data.action.fcurves: [setattr(q,"interpolation","LINEAR") for q in cu.keyframe_points]
            A[b,f]=(h,np.linalg.inv(F))
    return A
def stage(shot,lift):                                          # put every piece where this picture wants it; returns the box round everything
    like=S[shot].get("like",shot); PG=place(S[shot]); los,his=[],[]
    laid={}; z=drives(*place.ang) if PG and getattr(place,"ang",None) else {}; film=bool(S[shot].get("leg")); AX=axles(z,PG,S[shot]) if film else {}
    for r in REC:                                              # wires laid flat for an earlier picture go back into the leg
        if "was" in r: r["obs"][0][0].data,r["cn"]=r.pop("was")
    if like=="exploded" and not S[shot].get("tangle"):          # the loom lies flat beside the leg, every wire as long as in the leg
        import loomtree; LP={r["id"]:(r["V"],r["N"],[m for _,m in r["obs"]],r["mat"]) for r in REC if r["mod"]=="loom"}; wires,sit,_,far=loomtree.tree(LP); print("loom laid out: %d pieces, a wire's length is off by %.2f mm at most"%(len(wires),max(map(abs,far.values())))); e_=radians(S[shot]["az"]); acr=np.array([-sin(e_),cos(e_),0.]); lx,ly,lz=S[shot].get("loomat",(-330.,0.,560.)); B_=np.eye(4); B_[:3,:3]=np.stack([acr,np.cross([0,0,1.],acr),[0,0,1.]],1); B_[:3,3]=(lx,ly,lz)
        for r in REC:
            if r["mod"]!="loom": continue
            if r["id"] in wires: v,n=wires[r["id"]]; o=r["obs"][0][0]; r["was"]=(o.data,r["cn"]); me=o.data.copy(); me.vertices.foreach_set("co",(v*.001).astype("f4").ravel()); me.normals_split_custom_set_from_vertices(n.tolist()); me.update(); o.data=me; laid[r["id"]]=[B_]; r["cn"]=np.array([[(v.min(0),v.max(0))[a>>k&1][k] for k in range(3)] for a in range(8)])
            elif r["id"] in sit: laid[r["id"]]=[None if m is None else B_@m for m in sit[r["id"]]]
    for r in REC:
        hd=S[shot].get("hide",()); off_=r["mod"] in hd or f"{r['mod']}/{r['id']}" in hd or bool(S[shot].get("shod") and r["id"].startswith(("outsole","midsole"))); wh=WHOLE.search(r["id"]); G=PG.get(r["group"]); tf=turning(r["group"],r["id"]) if r["mod"] in("kdrive","adrive") and z else 0.; wh=wh or (film and tf); nutb=r["id"]=="ball" and r["mod"] in("kdrive","adrive") and z
        if tf: th,o_,u_=z[r["group"]]; SP=about(o_,u_,th*tf)
        if nutb: th=z[{"krod":"kbody","arod":"abody"}[r["group"]]][0]; step=stepping(r,th)
        for j_,(o,m) in enumerate(r["obs"]):
            o.hide_render=off_; o["use"]=S[shot].get("use",1. if like not in("cutaway","exploded") else .35)*(r["mod"] in OUTSIDE)
            if off_: continue
            on=r["mod"]=="loom" and r["id"] in laid and laid[r["id"]][j_] is not None
            if on: m=laid[r["id"]][j_]
            elif G is not None:
                m0_=m; m=m.copy()
                if tf: m=SP@m
                if nutb: m[:3,3]+=step[j_]
                m=G@m
            c=r["cn"]@m[:3,:3].T+m[:3,3]; a,b=c.min(0),c.max(0); mid=(a+b)/2
            y0,y1,ym=(-b[1],-a[1],-mid[1]) if S[shot].get("mir") else (a[1],b[1],mid[1])      # the half towards the lens goes
            if like=="cutaway" and y0<-.05 and not(wh and ym>-1.5):
                o.hide_render=True
                if y1<=.05: continue
                if film and (r["mod"],r["id"],j_) in CUT:      # cut once; the cut runs in the plane in which everything swings, so it stays true
                    c0,mi_,tg=CUT[r["mod"],r["id"],j_]
                    if c0:
                        w=m@mi_; w[:3,3]*=.001; w=Matrix(w.tolist()); k_=(r["mod"],r["id"],j_)
                        if k_ in KEPT: KEPT[k_].matrix_world=w
                        else: c_=KEPT[k_]=put(c0,w); [c_.__setitem__(q,v_) for q,v_ in tg]
                    los.append(a*[1,0,1]); his.append(b); continue
                v=r["V"]@m[:3,:3].T+m[:3,3]; n=r["N"]@m[:3,:3].T; f=r["F"][:,::-1] if np.linalg.det(m[:3,:3])<0 else r["F"]; mr=np.array((1.,-1. if S[shot].get("mir") else 1.,1.)); f=f[:,::-1] if mr[1]<0 else f; v,n,f,mi,src=clip(v*mr,n*mr,f); v,n=v*mr,n*mr; f=f[:,::-1] if mr[1]<0 else f; k=len(r["mats"]); mi=np.where(mi==1,k,np.where(src>=0,r["fm"][src],0))
                if len(f): c_=put(mesh(r["id"],v*.001,f,n,[ML[q] for q in r["mats"]]+[MC[r["mat"]]],mi),Matrix()); "carbon" in r["mats"] and lay(c_.data,(lambda w,t:w@t[:,:3].T+t[:,3])((v-m[:3,3])@np.linalg.inv(m[:3,:3]).T,r["T0"]),f,r["id"]); [c_.__setitem__(q,list(o[q])) for q in("mka","mkb","mkc","wv")]; c_["use"]=o["use"]; c_["prn"]=[float(q) for q in m[:3,:3]@np.array(list(o["prn"]))]; c_["prt"]=[float(q) for q in m[:3,:3]@np.array(list(o["prt"]))+m[:3,3]*.001]; c_["flat"]=o["flat"]; tag(c_,r["tr"],m); los.append(a*[1,0,1]); his.append(b)
                if film: CUT[r["mod"],r["id"],j_]=(c_.data,np.linalg.inv(m),[(q,list(c_[q]) if hasattr(c_[q],"__len__") else c_[q]) for q in c_.keys()]) if len(f) else (None,None,())
                if film and len(f): c_.data.use_fake_user=True; KEPT[r["mod"],r["id"],j_]=c_
                continue
            if like=="exploded" and not on: off=np.array(EXPL(r["mod"],r["id"],mid),"f8"); m=m.copy(); m[:3,3]+=off; a=a+off; b=b+off
            w=m.copy(); w[:3,3]*=.001; w[2,3]+=lift
            if film: o.parent=None
            if film and tf: h_,Fi=AX[r["group"],tf]; o.parent=h_; o.matrix_parent_inverse=Matrix(); q_=Fi@m0_; q_[:3,3]*=.001; o.matrix_basis=Matrix(q_.tolist())
            else: o.matrix_world=Matrix(w.tolist())
            los.append(a); his.append(b)
    return (np.min(los,0),np.max(his,0)) if los else None
# ================================================================ the room
def bx(x0,x1,y0,y1,z0,z1,m,mw=Matrix(),bev=0.):
    v=[(x,y,z) for x in(x0,x1) for y in(y0,y1) for z in(z0,z1)]; f=[(0,1,3),(0,3,2),(4,6,7),(4,7,5),(0,4,5),(0,5,1),(2,3,7),(2,7,6),(0,2,6),(0,6,4),(1,5,7),(1,7,3)]; o=put(mesh("set",v,f,None,(m,)),mw)
    if bev:
        q=o.modifiers.new("w","WELD"); q=o.modifiers.new("d","DECIMATE"); q.decimate_type="DISSOLVE"; q=o.modifiers.new("b","BEVEL"); q.width=bev; q.segments=4
    return o
# ================================================================ a quiet place to walk
def hall(yaw,z0=0.,gone=0.):                                                 # cast concrete wall and a ground floor, seen square on
    M=Matrix.Translation((-gone,0,z0))@Matrix.Rotation(yaw,4,"Z")
    def conc(n,a,b,lo,hi,h):
        s=Mt(n,a,.6,0.,0); big=s.noise(1.1,7.,.62); mid=s.noise(14.,8.,.7); s.mix(s.ramp(s.x("ADD",s.x("MULTIPLY",big,.65),s.x("MULTIPLY",mid,.35)),.36,.64,0.,1.),a,b); s.rough(big,.35,.65,lo,hi); s.bump(s.x("ADD",mid,s.x("MULTIPLY",s.noise(260.,3.),.25)),h,.6)
        fl_="floor" in n; x,mul,add,big_=s.x,(lambda a,b:s.x("MULTIPLY",a,b)),(lambda a,b:s.x("ADD",a,b)),(lambda a,b:s.x("MAXIMUM",a,b)); q=s.n("ShaderNodeMix",data_type="RGBA"); base=s.b.inputs["Base Color"].links[0].from_socket
        def cells(k,**w): v=s.n("ShaderNodeTexVoronoi",Scale=k,**w); s.l(s.co(),v.inputs["Vector"]); return v.outputs["Distance"],s.xyz(v.outputs["Color"])
        def warped(k,amp,det=3.): w=s.n("ShaderNodeTexNoise",Scale=k,Detail=det,Roughness=.5); s.l(s.co(),w.inputs["Vector"]); a=s.n("ShaderNodeVectorMath",operation="MULTIPLY_ADD"); s.l(w.outputs["Color"],a.inputs[0]); a.inputs[1].default_value=(amp,amp,0 if fl_ else amp); s.l(s.co(),a.inputs[2]); return a.outputs[0]
        where=s.ramp(s.noise(1.9,5.,.65),.44,.66,.0,1.); hole=0.                                       # air holes: from pin prick to pea, many here and none there
        for k,few,wide in((38.,.90,.33),(105.,.84,.36),(290.,.80,.38)):
            d,c=cells(k); size=mul(s.ramp(c[0],few,1.,0.,1.),add(.25,mul(c[1],.75))); hole=big_(hole,s.ramp(x("SUBTRACT",d,mul(mul(size,wide),where)),-.05,.02,1.,0.))
        m2=mul(hole,.62); lift=0.; soft=s.noise(3.3,7.,.68)
        if fl_:
            st=s.n("ShaderNodeTexNoise",Scale=1.,Detail=5.,Roughness=.65,Distortion=.4); s.l(s.co((1.6,26.,1.)),st.inputs["Vector"]); m2=big_(m2,mul(mul(s.ramp(st.outputs[0],.62,.76,0.,1.),s.ramp(s.noise(1.7,2.),.48,.66,0.,1.)),.30))      # rubber streaks, the way people walk
            for k,amp,few,rad,dark in((.95,.22,.45,.26,.34),(3.6,.07,.80,.24,.42)):                       # stains with a soft, frayed rim: a few large and pale, some small and darker
                v=s.n("ShaderNodeTexVoronoi",Scale=k); s.l(warped(7./k**.5,amp,6.),v.inputs["Vector"]); c=s.xyz(v.outputs["Color"]); on_=s.ramp(c[0],few,few+.12,0.,1.); rr=mul(rad,add(.4,mul(c[1],.6))); e=x("SUBTRACT",v.outputs["Distance"],rr); m2=add(m2,mul(mul(on_,add(mul(s.ramp(e,-.10,.05,1.,0.),.65),mul(s.ramp(x("ABSOLUTE",e,0.),0.,.035,1.,0.),.35))),mul(dark,s.ramp(soft,.3,.7,.35,1.))))
            v=s.n("ShaderNodeTexVoronoi",feature="DISTANCE_TO_EDGE",Scale=.62); s.l(warped(3.1,.20,4.),v.inputs["Vector"]); run=s.ramp(s.noise(1.3,2.),.52,.64,0.,1.); wd=mul(add(.00015,mul(s.ramp(s.noise(31.,4.,.7),.38,.72,0.,1.),.0011)),run); d=v.outputs["Distance"]; crack=mul(mul(s.ramp(x("SUBTRACT",d,wd),-.0002,.0003,1.,0.),run),s.ramp(s.noise(60.,3.),.40,.55,.15,1.)); m2=add(m2,add(mul(crack,.55),mul(mul(s.ramp(d,.0,.011,1.,0.),run),mul(s.ramp(soft,.35,.65,0.,1.),.12))))      # one crack that opens, closes and gathers dirt
            for sx,sy,o in((3.,520.,.0),(460.,4.,.3)): sn=s.n("ShaderNodeTexNoise",Scale=1.,Detail=1.,Distortion=.15); s.l(s.co((sx,sy,1.)),sn.inputs["Vector"]); lift=big_(lift,mul(mul(s.ramp(sn.outputs[0],.74,.80,0.,1.),s.ramp(s.noise(3.1+o,3.),.52,.64,0.,1.)),.18))      # thin pale scratches
            lift=add(lift,mul(mul(s.ramp(s.noise(1.15,6.,.7),.50,.72,0.,1.),s.ramp(s.noise(620.,3.,.7),.36,.66,.25,1.)),.42)); lift=add(lift,mul(x("SUBTRACT",s.noise(75.,5.,.75),.5),.42)); lift=add(lift,mul(x("SUBTRACT",s.noise(520.,5.,.85),.5),.75)); gv=s.n("ShaderNodeTexVoronoi",Scale=360.); s.l(s.co((1.,1.,1.)),gv.inputs["Vector"]); gc=s.xyz(gv.outputs["Color"]); m2=add(m2,mul(mul(s.ramp(gc[0],.72,.90,0.,1.),s.ramp(gv.outputs["Distance"],.10,.34,1.,0.)),.34)); lift=add(lift,mul(mul(s.ramp(gc[1],.80,.92,0.,1.),s.ramp(gv.outputs["Distance"],.08,.26,1.,0.)),.30))      # dust in drifts; sand and cement seen close; the floor is ground, so grains of stone 1 to 2 mm across lie bare in it, dark and pale
        else:
            st=s.n("ShaderNodeTexNoise",Scale=1.,Detail=6.,Roughness=.65); s.l(s.co((5.,1.,.55)),st.inputs["Vector"]); m2=big_(m2,mul(s.ramp(st.outputs[0],.52,.70,0.,1.),.24))      # water has run down here
            z=s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"])[2]; m2=add(m2,mul(s.ramp(add(z,mul(x("SUBTRACT",soft,.5),.45)),.02,.42,1.,0.),.30)); kick=s.n("ShaderNodeTexNoise",Scale=1.,Detail=4.,Distortion=.5); s.l(s.co((3.,1.,34.)),kick.inputs["Vector"]); m2=add(m2,mul(mul(s.ramp(kick.outputs[0],.62,.72,0.,1.),s.ramp(z,.10,.75,1.,0.)),.38))      # splashes and scuffs near the floor
            v=s.n("ShaderNodeTexVoronoi",Scale=.9); s.l(warped(6.,.10,5.),v.inputs["Vector"]); c=s.xyz(v.outputs["Color"]); lift=mul(mul(s.ramp(c[0],.62,.70,0.,1.),s.ramp(v.outputs["Distance"],.13,.20,1.,0.)),mul(s.ramp(soft,.3,.6,.4,1.),.34))      # filled places, paler
        s.bump(x("SUBTRACT",1.,hole),.0007,.7); q.clamp_factor=False; s.l(s.ramp(x("SUBTRACT",m2,lift),-.6,.9,-.6,.9),q.inputs["Factor"]); s.l(base,q.inputs[6]); q.inputs[7].default_value=(*(k*.30 for k in a),1); s.l(q.outputs[2],s.b.inputs["Base Color"]); return s.m
    fl=bx(-9,9,-6,3.2,-.05,0,conc("hall_floor",(.072,.068,.062),(.150,.142,.128),.34,.62,.0008),M); fl.name="floor"; w=conc("hall_wall",(.25,.247,.24),(.36,.355,.345),.75,.92,.0015)
    for i in range(-4,5):                                      # shuttering panels, 1.2 m wide, a thin shadow line between them
        for j in range(3): bx(i*1.2-.597,(i+1)*1.2-.603,3.2,3.4,j*1.25+.003,(j+1)*1.25-.003,w,M,.004)
    tie=Mt("tie",(.035,.034,.033),.9,0.,0).m; V=[];F=[]           # holes of the ties that held the shuttering, four in a panel
    for i in range(-4,5):
        for j in range(3):
            for fx,fz in((.3,.3),(.9,.3),(.3,.95),(.9,.95)): n=len(V); V+=[(i*1.2-.6+fx+.012*cos(k*pi/12),3.1985,j*1.25+fz+.012*sin(k*pi/12)) for k in range(24)]; F+=[(n,n+k+1,n+k) for k in range(1,23)]
    put(mesh("ties",V,F,None,(tie,)),M)
    for x in(-2.4,2.4): bx(x-.0015+.35,x+.0015+.35,-6,3.2,-.01,.0004,tie,M)      # sawn joints in the floor
    bx(-9,9,3.22,3.45,0,4,Mt("gap",(.04,.04,.04),.9,0.,0).m,M)
def shopwork(yaw,sg=1,z0=0.,top=None,gone=0.):                                             # the hall is his workshop: a bench, boards against the wall, sawdust. All of it stands 2 to 3 m behind him and stays calm
    M=Matrix.Translation((-gone,0,z0))@Matrix.Rotation(yaw,4,"Z")@Matrix.Diagonal((sg,1,1,1)); rg=np.random.default_rng(11)
    def wood(n,a,b,rough=.62,stain=.25,fine=1.):                                 # sawn softwood or beech: growth rings drawn out along the board (its own x), a different piece for every board
        s=Mt(n,a,rough,0.,0); q=s.n("ShaderNodeTexNoise",Scale=1.,Detail=5.,Roughness=.6,Distortion=.6); c=[s.x("MULTIPLY",q_,fine) for q_ in s.xyz(s.n("ShaderNodeTexCoord").outputs["Object"])]; rnd=s.n("ShaderNodeObjectInfo").outputs["Random"]; r=s.x("MULTIPLY",rnd,37.); s.l(s.vec(s.x("ADD",s.x("MULTIPLY",c[0],1.3),r),s.x("MULTIPLY",c[1],30.),s.x("MULTIPLY",c[2],30.)),q.inputs["Vector"]); f=s.x("POWER",s.x("FRACT",s.x("MULTIPLY",q.outputs[0],9.)),2.2); wide=s.n("ShaderNodeTexNoise",Scale=1.,Detail=2.); s.l(s.vec(s.x("ADD",s.x("MULTIPLY",c[0],.7),r),s.x("MULTIPLY",c[1],11.),r),wide.inputs["Vector"]); t=s.x("ADD",s.x("MULTIPLY",f,.55),s.x("ADD",s.x("MULTIPLY",s.x("FRACT",s.x("MULTIPLY",r,1.7)),.20),s.ramp(wide.outputs[0],.38,.62,0.,.40))); m=s.mix(t,a,tuple(k*.72 for k in b),None)
        kn=s.n("ShaderNodeTexVoronoi",Scale=1.,Randomness=1.); s.l(s.vec(s.x("ADD",s.x("MULTIPLY",c[0],2.6),r),s.x("ADD",s.x("MULTIPLY",c[1],8.),s.x("MULTIPLY",r,.37)),r),kn.inputs["Vector"]); kc=s.xyz(kn.outputs["Color"]); m=s.mix(s.x("MULTIPLY",s.ramp(s.x("ADD",s.x("ADD",kn.outputs["Distance"],s.x("MULTIPLY",f,.02)),s.x("SUBTRACT",s.x("MULTIPLY",s.x("SUBTRACT",1.,kc[0]),.075),s.x("MULTIPLY",s.x("SUBTRACT",s.noise(26.,3.),.5),.05))),.050,.125,1.,0.),s.x("ADD",.45,s.x("MULTIPLY",kc[1],.45))),m,(.085,.042,.020),None); age=s.x("POWER",s.x("FRACT",s.x("MULTIPLY",rnd,9.7)),1.6); old=s.mix(s.x("MULTIPLY",age,.75),m,(.155,.125,.095),None)      # old wood goes grey-brown, some boards more than others
        st=s.x("MULTIPLY",s.ramp(s.noise(5.,6.,.7),.54,.66,0.,1.),stain); s.mix(st,old,tuple(k*.28 for k in b)); s.bump(s.x("ADD",q.outputs[0],s.x("MULTIPLY",s.ramp(s.noise(38.,3.,.6),.60,.70,1.,0.),stain)),.0008,.6); return s.m
    pine=wood("pine",(.50,.345,.19),(.36,.215,.10)); beech=wood("beech",(.33,.215,.125),(.22,.135,.075),.55,.85); planed=wood("planed",(.36,.235,.135),(.27,.165,.09),.50,.12,1.5); ply=wood("ply",(.42,.30,.175),(.36,.245,.135)); iron=Mt("shop_iron",(.045,.055,.058),.5,.3,.0005).m; dark=Mt("shop_dark",(.03,.03,.032),.6,0.,.0005).m
    def board(l,w,t,pos,rot,m,bev=.0015): return bx(-l/2,l/2,-w/2,w/2,-t/2,t/2,m,M@Matrix.Translation(pos)@rot,bev)
    R_=lambda a,ax:Matrix.Rotation(radians(a),4,ax); up=R_(90,"Y")
    if top is not None:                                        # a second bench, under the leg: four thick boards, their joints open by a hair
        x,y,a=top; T=Matrix.Translation((x,y,-.0275))@R_(a,"Z")
        for i in range(5): bx(-.95,.95,(i-2.5)*.158+.0005,(i-1.5)*.158-.0005,-.0275,.0275,planed,T@Matrix.Translation((rg.uniform(-.01,.01),0,rg.uniform(-.0002,0))),.002)
    # bench, right: a thick top on two trestles of steel, a shelf with offcuts
    for i in range(4): board(1.9,.158,.055,(1.52,2.42+i*.16,.875),R_(rg.uniform(-.1,.1),"Z"),beech,.003)
    for x in(.72,2.3):
        for y in(2.40,2.90): bx(x-.025,x+.025,y-.025,y+.025,0,.845,iron,M,.003)
        bx(x-.022,x+.022,2.40,2.90,.20,.245,iron,M,.003); bx(x-.022,x+.022,2.40,2.90,.80,.845,iron,M,.003)
    board(1.7,.42,.018,(1.52,2.65,.255),R_(0,"Z"),ply)
    for i,(l,w,x) in enumerate(((.62,.095,1.0),(.55,.12,1.08),(.8,.07,1.75),(.42,.14,1.95))): board(l,w,.027,(x,2.55+.1*(i%3),.285+.028*(i%2)),R_(rg.uniform(-9,9),"Z"),pine)
    for i in range(5): board(1.15-.06*i,.12,.024,(1.25+.02*i,2.62+rg.uniform(-.012,.012),.916+.0255*i),R_(rg.uniform(-1.8,1.8),"Z"),pine)          # what he is working on
    bx(1.93,2.10,2.50,2.62,.903,1.02,iron,M,.006); bx(1.88,1.93,2.44,2.68,.93,1.03,iron,M,.004)                                                      # vice
    blade=Mt("shop_saw",(.20,.195,.185),.48,1.,.0004).m; red=Mt("shop_red",(.32,.035,.022),.42,0.,.0005).m; steel_=Mt("shop_steel",(.42,.42,.41),.32,1.,.0003).m; pvc=Mt("shop_pvc",(.50,.49,.46),.5,0.,.0008).m; lead=Mt("shop_pencil",(.05,.05,.05),.6,0.,0).m
    def clamp(x,y,z,l,rot):                                    # a screw clamp: flat bar, two arms, spindle with a wooden grip
        T=Matrix.Translation((x,y,z))@rot; b_=lambda q,m,v=.0015:bx(*q,m,M@T,v); b_((-.004,.004,-.012,.012,-l,.03),steel_); b_((-.007,.007,-.115,.014,.0,.026),red); b_((-.007,.007,-.115,.014,-l*.62,-l*.62+.026),red); b_((-.006,.006,-.108,-.096,-l*.62-.05,-.03),steel_); b_((-.015,.015,-.117,-.087,-l*.62-.15,-l*.62-.05),beech,.006); b_((-.014,.014,-.116,-.088,-.012,.0),steel_)
    clamp(1.02,2.44,.955,.36,R_(0,"Z")); clamp(1.62,2.44,.955,.42,R_(4,"Y"))                                       # two hold the boards down
    for i,(x,l) in enumerate(((.98,.55),(1.06,.62),(1.13,.5))): clamp(x,3.13,1.72,l,R_(rg.uniform(-2,2),"Y"))       # three hang on the wall
    bx(.90,1.24,3.10,3.20,1.755,1.785,beech,M,.002)
    # a hand saw left on the boards, a pencil line and its cut, offcuts, a stool
    T=M@Matrix.Translation((1.50,2.50,1.030))@R_(-14,"Z")@R_(86,"X"); V=[(0,-.055,0),(.46,-.018,0),(.46,.03,0),(0,.075,0),(0,-.055,.001),(.46,-.018,.001),(.46,.03,.001),(0,.075,.001)]; put(mesh("saw",V,[(0,2,1),(0,3,2),(4,5,6),(4,6,7)],None,(blade,)),T); bx(-.115,.012,-.05,.075,-.011,.012,beech,T,.008)
    bx(.985,.9865,2.555,2.69,1.0305,1.0309,lead,M@Matrix.Translation((.33,.0,0)))
    for i in range(7): l=rg.uniform(.06,.24); board(l,rg.uniform(.05,.12),.027,(rg.uniform(.85,2.2),rg.uniform(2.25,2.75),.0136),R_(rg.uniform(0,180),"Z"),pine)
    bx(.30,.62,2.62,2.94,.545,.585,beech,M@Matrix.Translation((-.12,0,0)),.012)
    for x in(.34,.58):
        for y in(2.66,2.90): bx(x-.016,x+.016,y-.016,y+.016,0,.545,beech,M@Matrix.Translation((-.12,0,0)),.004)
    bx(.34,.58,2.65,2.67,.2,.23,beech,M@Matrix.Translation((-.12,0,0)),.003); bx(.34,.58,2.89,2.91,.2,.23,beech,M@Matrix.Translation((-.12,0,0)),.003)
    # a cable duct on the wall with a double socket, and the cable of a tool
    bx(.40,.44,3.165,3.2,1.02,4.,pvc,M,.003); bx(.345,.495,3.150,3.2,.945,1.03,pvc,M,.005); [bx(x-.024,x+.024,3.147,3.1505,.963,1.011,dark,M,.004) for x in(.384,.456)]
    cu=bpy.data.curves.new("lead","CURVE"); cu.dimensions="3D"; cu.bevel_depth=.0038; sp=cu.splines.new("NURBS"); Q=[(.456,3.14,.985),(.456,3.08,.97),(.47,3.09,.70),(.60,3.05,.42),(.86,2.99,.62),(.98,2.97,.895),(1.05,2.93,.910),(1.15,2.90,.910)]; sp.points.add(len(Q)-1)
    for a,b_ in zip(sp.points,Q): a.co=(*b_,1)
    sp.use_endpoint_u=True; sp.order_u=4; cu.materials.append(dark); o=bpy.data.objects.new("lead",cu); o.matrix_world=M; bpy.context.collection.objects.link(o)
    # what gathers in a workshop: nothing lettered, all of it out of focus
    def turnd(P,m,at,tilt=None,k=40):                          # turned things: (radius, height) from below to above
        a=np.arange(k)*2*pi/k; V=np.concatenate([np.stack([r_*np.cos(a),r_*np.sin(a),np.full(k,h_)],1) for r_,h_ in P]); i=np.arange(k); j=(i+1)%k; F=np.concatenate([np.concatenate([np.stack([q*k+i,q*k+j,q*k+k+j],1),np.stack([q*k+i,q*k+k+j,q*k+k+i],1)]) for q in range(len(P)-1)]); o=put(mesh("turned",V,F,None,(m,)),M@Matrix.Translation(at)@(tilt or Matrix())); o.data.polygons.foreach_set("use_smooth",[True]*len(F)); q=o.modifiers.new("e","EDGE_SPLIT"); q.split_angle=radians(35); return o
    tin=Mt("shop_tin",(.38,.38,.37),.34,1.,.0004).m; blue=Mt("shop_blue",(.045,.085,.14),.45,0.,.0006).m; white=Mt("shop_white",(.55,.53,.48),.55,0.,.0006).m; card=Mt("shop_card",(.36,.245,.145),.85,0.,.0006); card.mix(card.ramp(card.noise(9.,6.,.7),.40,.70,0.,1.),(.38,.26,.155),(.25,.165,.095)); card=card.m; bris=wood("bristle",(.30,.20,.09),(.16,.10,.045),.9,.4,5.)
    pot=lambda r_,h_:[(.0,0),(r_,0),(r_,h_),(r_+.002,h_+.003),(r_-.004,h_+.003),(r_-.004,h_*.55),(0,h_*.55)]
    turnd(pot(.052,.115),tin,(.80,2.47,.9035)); turnd(pot(.043,.10),blue,(.90,2.56,.9035)); turnd([(0,0),(.034,0),(.034,.13),(.012,.165),(.012,.19),(.004,.215),(0,.215)],white,(.845,2.66,.9035)); turnd([(.027,0),(.052,0),(.052,.024),(.027,.024),(.027,0)],card,(.99,2.40,.9035))
    for a_,h_,m_ in((.3,.19,lead),(1.7,.17,beech),(3.4,.20,iron),(4.9,.18,red)): turnd([(0,0),(.0037,0),(.0037,h_),(0,h_+.012)],m_,(.80+.02*cos(a_),2.47+.02*sin(a_),.93),R_(9,"Y")@Matrix.Rotation(a_,4,"Z"),12)
    turnd(pot(.105,.24),tin,(.52,3.02,.0)); turnd(pot(.105,.24),blue,(.30,3.07,.0)); turnd([(.105,.243),(.108,.243),(.108,.249),(0,.249)],tin,(.30,3.07,.0))      # paint tins by the wall, one with its lid on
    for x0,y0,w_,d_,h_,a_ in((-.62,2.86,.42,.30,.27,6.),(-.58,2.88,.30,.24,.19,-9.)):      # two cardboard boxes, the upper one open
        T=M@Matrix.Translation((x0,y0,.0 if w_>.4 else .272))@R_(a_,"Z"); [bx(*q_,card,T,.0015) for q_ in((-w_/2,w_/2,-d_/2,-d_/2+.004,0,h_),(-w_/2,w_/2,d_/2-.004,d_/2,0,h_),(-w_/2,-w_/2+.004,-d_/2,d_/2,0,h_),(w_/2-.004,w_/2,-d_/2,d_/2,0,h_),(-w_/2,w_/2,-d_/2,d_/2,0 if w_<.4 else h_-.004,.004 if w_<.4 else h_))]
        if w_<.4: bx(-w_/2,w_/2,0,.004,0,.11,card,T@Matrix.Translation((0,-d_/2,h_))@R_(118,"X"),.0008); bx(-w_/2,w_/2,0,.004,0,.11,card,T@Matrix.Translation((0,d_/2,h_))@R_(-71,"X"),.0008)
    T=M@Matrix.Translation((.02,3.02,.0))@R_(-7.5,"X")@R_(3.5,"Y"); rb=lambda *q:[None for o in[bx(*q[:6],q[6],T,q[7])]]; rb(-.17,.17,-.022,.022,.075,.112,beech,.006); rb(-.165,.165,-.026,.026,.0,.078,bris,.004); rb(-.012,.012,-.012,.012,.11,1.38,beech,.011)      # a broom
    # sawdust lies in heaps under the bench
    dust=Mt("dust",(.50,.36,.21),.95,0.,0); dust.mix(dust.noise(900.,4.,.7),(.40,.27,.15),(.60,.45,.28)); dust.bump(dust.noise(700.,4.,.7),.002,1.)
    for cx,cy,r,h in((1.14,2.58,.13,.040),(1.36,2.66,.17,.028),(1.74,2.60,.10,.022),(2.02,2.70,.12,.018)):      # small, ragged, swept back under the shelf
        g=np.linspace(-1.5,1.5,70); A,B=np.meshgrid(g,g); q=np.hypot(A,B); w=sum(np.sin(A*f+rg.uniform(0,6))*np.sin(B*f*1.1+rg.uniform(0,6))/f for f in(2.,3.7,6.1,11.,19.)); zz=h*(np.exp(-(q*1.5)**1.2)*(1+.75*w)-.10-.13*np.abs(w))+rg.normal(0,.0007,q.shape); V=np.stack([cx+A*r,cy+B*r*.7,zz],-1).reshape(-1,3); I=np.arange(69); a=(I[:,None]*70+I).ravel(); F=np.concatenate([np.stack([a,a+1,a+71],1),np.stack([a,a+71,a+70],1)]); F=F[(V[F][:,:,2]>-.002).any(1)]; o=put(mesh("heap",V,F,None,(dust.m,)),M); o.data.polygons.foreach_set("use_smooth",[True]*len(F))
    # boards leaning on the wall, left, no two alike
    x=-1.62
    for l,w,t,m in((2.35,.145,.027,pine),(2.1,.12,.027,pine),(2.5,.195,.027,beech),(1.75,.095,.045,pine),(2.25,.145,.027,pine)): a=rg.uniform(7.,9.5); board(l,w,t,(x+w/2,3.16-(l/2)*sin(radians(a))-t,l/2*cos(radians(a))),R_(-a,"X")@R_(rg.uniform(-1.4,1.4),"Y")@up@R_(90,"X"),m); x+=w+rg.uniform(.006,.05)
    # sawdust and chips: thick under the bench, thin towards him; swept away where he walks
    V=[];F=[]; n=60000; X=np.where(rg.random(n)<.6,rg.normal(1.4,.75,n),rg.uniform(-2.6,2.8,n)); Y=3.1-np.abs(rg.normal(0,.75,n)); hp=rg.random(n)<.35; X[hp]=1.45+rg.normal(0,.36,hp.sum()); Y[hp]=2.62+rg.normal(0,.12,hp.sum()); far=rg.random(n)<.022; Y[far]=2.5-np.abs(rg.normal(0,1.5,far.sum()))
    hp|=(np.sin(X*5.1+1.)*np.sin(Y*6.3+2.)+.6*np.sin(X*11.7+Y*4.)*np.sin(Y*13.1)+rg.normal(0,.25,n))>.62; X,Y=X[hp],Y[hp]; n=len(X)      # it lies in drifts with bare floor between them, not evenly strewn
    L=rg.lognormal(np.log(.0012),.85,n).clip(.0004,.012); W_=L*rg.uniform(.25,.8,n); T=rg.uniform(0,2*pi,n); Z=rg.uniform(.0003,.0016,n); tl=rg.uniform(-.25,.25,(n,2)); c,s_=np.cos(T),np.sin(T); P=np.stack([np.stack([X+(u*L*c-v*W_*s_)/2,Y+(u*L*s_+v*W_*c)/2,Z+(u*L*tl[:,0]+v*W_*tl[:,1])/2+.0004],1) for u,v in((-1,-1),(1,-1),(1,1),(-1,1))],1); P[...,2]+=.00012-P[...,2].min(1)[:,None]                    # each one lies on its lowest corner
    CV=[];CF=[]
    for i in np.flatnonzero(L>.0052)[:1500]:                   # the longest are shavings: a strip that curls, lying on its belly
        a_=rg.uniform(1.,4.6); m_=9; r_=L[i]*1.6/a_; ph=np.linspace(-a_/2,a_/2,m_); w_=W_[i]*rg.uniform(.6,1.); hx=r_*np.sin(ph); hz=r_*(1-np.cos(ph))+.00015; q=len(CV)
        for a,b in zip(hx,hz):
            for sd in(-.5,.5): CV.append((X[i]+a*c[i]-sd*w_*s_[i],Y[i]+a*s_[i]+sd*w_*c[i],b))
        for j_ in range(m_-1): CF+=[(q+2*j_,q+2*j_+1,q+2*j_+3),(q+2*j_,q+2*j_+3,q+2*j_+2)]
    for i in range(95):                                        # plane shavings: long thin curls, most under the bench, a few blown out from it
        u_=rg.random(); X0=1.35+rg.normal(0,.42) if u_<.72 else rg.uniform(-1.3,1.2); Y0=2.42+rg.normal(0,.20) if u_<.72 else 2.55-abs(rg.normal(0,.45)); w_=rg.uniform(.006,.024); r_=rg.uniform(.005,.016); a_=rg.uniform(2.,15.); pitch=w_*rg.uniform(.25,.9); T0=rg.uniform(0,2*pi); c0,s0=cos(T0),sin(T0); m_=int(8+a_*4); q=len(CV)
        for ph_ in np.linspace(0,a_,m_):
            rr_=r_*(1+.05*ph_); b_=rr_*sin(ph_); z_=r_*(1+.05*a_)-rr_*cos(ph_)+.0002; ax=pitch*ph_/2/pi*2
            for sd in(-.5,.5): e_=ax+sd*w_; CV.append((X0+e_*c0-b_*s0,Y0+e_*s0+b_*c0,z_))
        for j_ in range(m_-1): CF+=[(q+2*j_,q+2*j_+1,q+2*j_+3),(q+2*j_,q+2*j_+3,q+2*j_+2)]
    if CV: put(mesh("shavings",np.array(CV),CF,None,(pine,)),M); kp=np.ones(n,bool); kp[np.flatnonzero(L>.0052)[:1500]]=False; P=P[kp]; n=len(P)
    k=np.arange(n)*4; put(mesh("chips",P.reshape(-1,3),np.concatenate([np.stack([k,k+1,k+2],1),np.stack([k,k+2,k+3],1)]),None,(pine,)),M)
def rod(a,b,r,m,ri=0.,n=64,bev=.0012):                          # a round bar or, with ri, a ring, from a to b, metres; ends broken
    a,b=np.array(a,"f8"),np.array(b,"f8"); w=b-a; L_=np.linalg.norm(w); w/=L_; e=np.cross(w,[0,0,1.] if abs(w[2])<.9 else [1.,0,0]); e/=np.linalg.norm(e); g=np.cross(w,e); P=[(max(ri,0),0),(r-bev,0),(r,bev),(r,L_-bev),(r-bev,L_),(max(ri,0),L_)]+([(ri,0)] if ri else []); V=[];F=[]; t=np.arange(n)*2*pi/n; ring=np.cos(t)[:,None]*e+np.sin(t)[:,None]*g
    for (r0,h0),(r1,h1) in zip(P,P[1:]):
        k=len(V); V+=list(a+w*h0+ring*r0)+list(a+w*h1+ring*r1); i=np.arange(n); j=(i+1)%n; F+=[*np.stack([k+i,k+j,k+n+j],1),*np.stack([k+i,k+n+j,k+n+i],1)]
    V=np.array(V); F=np.array(F); q=V[F]; F=F[np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)>1e-12]; o=put(mesh("rod",V,F,None,(m,)),Matrix()); o.data.polygons.foreach_set("use_smooth",[True]*len(F)); return o
def squeezed(on):                                              # the sleeve as it is worn: hems, and, with the holder, the jaws press it in (z 585 to 601) and it swells above and below them
    for r in REC:
        if r["id"]!="cuff": continue
        V=r["V"].astype("f8"); t=np.arctan2(V[:,1],V[:,0]); R_=np.hypot(V[:,0],V[:,1]); z=V[:,2]
        if on:
            w=((R_-28.)/5.).clip(0,1); g=lambda c,s:np.exp(-((z-c)/s)**2); wob=lambda k,o:1+.45*np.sin(k*t+o)+.25*np.sin((2*k+1)*t+2*o)
            d=1.7*g(606.,3.6)*wob(5,.4)+2.1*g(579.5,4.2)*wob(4,1.3)-.5*np.exp(-((z-593)/8.)**4)+.35*g(569.,6.)*np.sin(9*t); q=1+w*d/np.maximum(R_,1.); V[:,0]*=q; V[:,1]*=q
        out=(r["N"][:,0]*np.cos(t)+r["N"][:,1]*np.sin(t))>.35; e=np.minimum(z-r["V"][:,2].min(),r["V"][:,2].max()-z); pull=.16*np.sin(43*t+2.2*np.sin(3*t))+.10*np.sin(29*t+1.); h=.50*np.clip(6.4-e,0,1)*np.sqrt(np.clip(.25+e*.6,0,1))+pull*np.exp(-((e-6.2)/3.6)**2)      # both hems are turned over once and sewn, so they stand half a millimetre proud, and the seam puckers the knit beside it. In the picture only: the solid is a plain sleeve
        V[out]+=r["N"][out]*h[out][:,None]
        F=r["F"]; k=np.unique(np.round(r["V"]*200).astype("i8"),axis=0,return_inverse=True)[1].ravel(); n=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); A=np.zeros((k.max()+1,3)); [np.add.at(A,k[F[:,j]],n) for j in range(3)]; N=A[k]; N/=np.maximum(np.linalg.norm(N,axis=1),1e-12)[:,None]
        me=r["obs"][0][0].data; me.vertices.foreach_set("co",(V*.001).astype("f4").ravel()); me.normals_split_custom_set_from_vertices(N.tolist()); me.update(); me.materials[0]=ML["cuff_knit"]
def sewn(D):                                                   # the sleeve's two hems are sewn with a real thread that goes in and comes out, no stitch like the next; and short loose fibres stand off the knit. D: metres a pixel covers, thinner fibres would only flicker
    from mathutils.bvhtree import BVHTree
    for r in REC:
        if r["id"]!="cuff": continue
        ob=r["obs"][0][0]; me=ob.data; tree=BVHTree.FromPolygons([v.co[:] for v in me.vertices],[p.vertices[:] for p in me.polygons]); rg=np.random.default_rng(12)
        for o in [o for o in bpy.data.objects if o.name.startswith("sewn_")]: bpy.data.objects.remove(o)
        if ob.hide_render: continue
        def skin(t,z):                                         # from outside in, to the cloth
            d=Vector((-cos(t),-sin(t),0)); p,n,_,_=tree.ray_cast(Vector((cos(t)*.09,sin(t)*.09,z)),d)
            if p is None: return None
            return p,(n if n.dot(d)<0 else -n)
        def curves(name,L,rad,mat):
            c=bpy.data.curves.new(name,"CURVE"); c.dimensions="3D"; c.bevel_depth=rad; c.bevel_resolution=2; c.materials.append(ML[mat])
            for P in L:
                s=c.splines.new("NURBS"); s.points.add(len(P)-1); s.order_u=3; s.use_endpoint_u=True
                for q,(p,w) in zip(s.points,P): q.co=(*p,1); q.radius=w
            o=bpy.data.objects.new(name,c); bpy.context.collection.objects.link(o); o.matrix_world=ob.matrix_world
        S_=[]
        for z0 in(.5622,.6168):
            t=0.
            while t<2*pi-.06:
                a=skin(t,z0)
                if a is None: t+=.05; continue
                R_=np.hypot(a[0].x,a[0].y); l=rg.normal(.0023,.00022); gap=rg.normal(.00095,.00012); dz=[rg.normal(0,.00016) for _ in range(2)]; P=[]
                for k,(x,h) in enumerate(((0,-.0004),(.08,.00005),(.28,.00020),(.72,.00020),(.92,.00005),(1,-.0004))):
                    q=skin(t+x*l/R_,z0+dz[0]*(1-x)+dz[1]*x)
                    if q: P.append((q[0]+q[1]*h,1.))
                if len(P)==6: S_.append(P)
                t+=(l+gap)/R_
        curves("sewn_thread",S_,.00015,"thread"); H=[]
        few=min(1.,.000095/D)          # a fibre is never drawn thinner than a seventh of a pixel; in a small picture there are fewer instead, so that they cover no more of the knit than they do
        for _ in range(int(9000*few)):
            t,z=rg.uniform(0,2*pi),rg.uniform(.5572,.6218); a=skin(t,z)
            if a is None: continue
            p,n=a; l=rg.gamma(3.,.00022); w=Vector(rg.normal(size=3)); w=(w-n*w.dot(n)).normalized(); H.append([(p,1.),(p+n*l*.45+w*l*.35,.9),(p+n*l*rg.uniform(.3,.8)+w*l*rg.uniform(.6,1.2),.5)])
        curves("sewn_fuzz",H,max(.000009,.13*D),"stray"); H=[]     # and what a worn sleeve shows: long single fibres that have worked loose and curl, more of them where it is rubbed at the hems and on the front; little balls of felted ends; lint that is not its own
        for _ in range(int(1500*few)):
            z=rg.choice([rg.uniform(.5575,.6215),rg.normal(.6205,.0009),rg.normal(.5585,.0009)],p=[.62,.24,.14]); t=rg.uniform(0,2*pi) if rg.random()<.6 else rg.normal(0,.6); a=skin(t,float(np.clip(z,.5573,.6217)))
            if a is None: continue
            p,n=a; l=float(np.clip(rg.lognormal(np.log(.0024),.5),.0008,.0075)); w=Vector(rg.normal(size=3)); w=(w-n*w.dot(n)).normalized(); v=n.cross(w); c_=rg.normal(0,.75); up_=rg.uniform(.10,.55); b_=rg.uniform(.55,.95); P=[]
            for k in range(7): x=k/6; th_=c_*(x*1.5+.9*sin(x*b_*6.)); P.append((p+(w*cos(th_)+v*sin(th_))*l*x*.75+n*(l*up_*sin(pi*x*b_)-.00005*(k==0)),1.-.45*x))
            H.append(P)
        for _ in range(int(46*few)):
            a=skin(rg.uniform(0,2*pi),rg.uniform(.560,.619))
            if a is None: continue
            p,n=a; r0=rg.uniform(.00018,.00042); H+=[[(p+n*r0*.8+Vector(q)*r0,1.) for q in (lambda A:A/np.linalg.norm(A,axis=1)[:,None]*rg.uniform(.5,1.1,(6,1)))(np.cumsum(rg.normal(size=(6,3)),0))] for _ in range(9)]
        curves("sewn_stray",H,max(.0000095,.15*D),"stray")
def bootbend(G):                                               # the rubber boot follows the ankle: its lower lip goes with the foot, its top stays on the shin, the folds between share the bend
    if "shank" not in G or "foot" not in G: return
    Q=np.linalg.inv(G["shank"])@G["foot"]; w3=[]
    for r in REC:
        if not r["id"].startswith("boot_") or r["mod"]!="covers" or r["group"]!="shank": continue
        T=r["obs"][0][1]; V=r["V"].astype("f8")@T[:3,:3].T+T[:3,3]; w=((124.-V[:,2])/(124.-90.)).clip(0,1); w=w*w*(3-2*w); V=V+w[:,None]*(V@Q[:3,:3].T+Q[:3,3]-V); w3.append((r["id"],float(np.abs(V-(r["V"]@T[:3,:3].T+T[:3,3])).max()))); V=(V-T[:3,3])@np.linalg.inv(T[:3,:3]).T
        me=r["obs"][0][0].data; me.vertices.foreach_set("co",(V*.001).astype("f4").ravel()); N=r["N"]+w[:,None]*(r["N"]@(np.linalg.inv(T[:3,:3])@Q[:3,:3]@T[:3,:3]).T-r["N"]); N/=np.maximum(np.linalg.norm(N,axis=1),1e-9)[:,None]; me.normals_split_custom_set_from_vertices(N.tolist()); me.update()
    print("boot bends with the ankle:",", ".join("%s up to %.1f mm"%q for q in w3),flush=True)
def holder(G,H,r):                                             # nothing stands on one foot by itself: a post on a heavy plate holds it round the neck, in two padded jaws
    T=np.array(G["thigh"],"f8"); p=lambda z:(T@[0,0,z,1.])[:3]*.001; lo,c,hi=p(585.),p(593.),p(601.); H=np.array(H,"f8"); r=np.array(r,"f8"); Z=np.array([0,0,1.]); st=Mt("holder_paint",(.035,.040,.043),.42,0.,.0008); st.worn(.34,.55,40.); used(st,use=1.); zn=Mt("holder_steel",(.085,.085,.088),.40,1.,.0004); zn.worn(.36,.46,25.); used(zn,use=.7); pad=Mt("holder_pad",(.022,.022,.022),.8,0.,.0008); st,zn,pad=st.m,zn.m,pad.m
    rod(lo,hi,.0375,pad,.0290); rod(lo+(hi-lo)*.12,lo+(hi-lo)*.88,.0425,st,.0370); q=c+H*.285-r*.175; d=(q-c); d[2]=0; L_=np.linalg.norm(d); d/=L_; bpy.context.view_layer.update(); mine={r_["me"].name for r_ in REC}; low=[]
    for o in bpy.data.objects:                                 # the plate keeps clear of the foot
        if o.type=="MESH" and o.data.name in mine and not o.hide_render:
            v=np.empty(len(o.data.vertices)*3,"f4"); o.data.vertices.foreach_get("co",v); m=np.array(o.matrix_world); v=v.reshape(-1,3)@m[:3,:3].T+m[:3,3]; low.append(v[v[:,2]<.035][:,:2])
    low=np.concatenate(low); gap=lambda k:np.linalg.norm(low-(c+d*k)[:2],axis=1).min()-.12; g0=gap(L_)
    while gap(L_)<.012 and L_<.5: L_+=.004
    print("holder: plate to foot %.1f mm (was %.1f), post %.0f mm from the neck"%(gap(L_)*1e3,g0*1e3,L_*1e3)); assert gap(L_)>=.012; q=c+d*L_
    rod(c+d*.041,q+d*.034,.0065,zn); rod(c+d*.040,c+d*.056,.0125,st); s_=np.cross(d,Z); rod(q-d*.044,q-d*.018,.0115,st,bev=.0015); rod(q-d*.052,q-d*.0445,.0110,zn,n=6,bev=.0008); rod(q-d*.031-Z*.0085,q-d*.031+Z*.0165,.0036,zn); rod(q-d*.031+Z*.0110,q-d*.031+Z*.0170,.0062,zn,n=6,bev=.0006)      # the arm sits in a boss of the collar: lock nut and a set screw from above
   
    for k in(-1,1): rod(c+s_*k*.049-d*.012,c+s_*k*.049+d*.012,.0045,zn); rod(c+s_*k*.040-d*.0045-Z*.0,c+s_*k*.056-d*.0045,.0065,st); rod(c+s_*k*.040+d*.0045,c+s_*k*.056+d*.0045,.0065,st)      # ears and screws of the two jaws
    f=np.array([q[0],q[1],0.]); rod(f,f+Z*.012,.12,st,bev=.002); rod(f+Z*.012,f+Z*.030,.026,st); rod(f+Z*.012,f+Z*(q[2]+.075),.0125,zn); rod(q-Z*.022,q+Z*.022,.021,st); rod(q-s_*.021,q-s_*.044,.0035,zn); rod(q-s_*.044,q-s_*.058,.0135,pad)
def lamp(loc,to,size,pw,col,soft=.55,bars=None):
    l=bpy.data.lights.new("l","AREA"); l.shape="RECTANGLE"; l.size,l.size_y=size; l.energy=pw; l.color=col; o=bpy.data.objects.new("l",l); o.location=loc; o.rotation_euler=(Vector(to)-Vector(loc)).to_track_quat("-Z","Y").to_euler(); bpy.context.collection.objects.link(o)
    if soft:                                                   # a softbox is brightest in the middle and falls away to its cloth edge
        l.use_nodes=True; t=l.node_tree; e=[n for n in t.nodes if n.type=="EMISSION"][0]; g=t.nodes.new("ShaderNodeNewGeometry"); s=t.nodes.new("ShaderNodeSeparateXYZ"); t.links.new(g.outputs["Parametric"],s.inputs[0])
        def x(op,a,b):
            q=t.nodes.new("ShaderNodeMath"); q.operation=op
            for i,z in enumerate((a,b)):
                if isinstance(z,(int,float)): q.inputs[i].default_value=z
                else: t.links.new(z,q.inputs[i])
            return q.outputs[0]
        def hump(c): d=x("SUBTRACT",c,.5); return x("SUBTRACT",1.,x("MULTIPLY",x("MULTIPLY",d,d),4.*soft))
        out=x("MULTIPLY",x("MULTIPLY",hump(s.outputs[0]),hump(s.outputs[1])),1.5)
        for k,(n,w) in enumerate(bars or ()):                  # a window: n panes across, glazing bars of w (part of a pane) between them. What is glossy mirrors a window, not a white band
            f=x("FRACT",x("MULTIPLY",s.outputs[k],float(n)),0.); out=x("MULTIPLY",out,x("ADD",.04,x("MULTIPLY",x("MULTIPLY",x("GREATER_THAN",f,w/2),x("LESS_THAN",f,1-w/2)),1.06/(1-w))))
        t.links.new(out,e.inputs[1])
    return o
def flag(c,r,u,w,h):                                           # black card, seen only by reflections
    c,r,u=Vector(c),Vector(r)*w/2,Vector(u)*h/2; m=bpy.data.materials.get("flag") or Mt("flag",(.004,.004,.004),.95,0.,0).m; o=put(mesh("flag",[c-r-u,c+r-u,c+r+u,c-r+u],[(0,1,2),(0,2,3)],None,(m,)),Matrix()); o.visible_camera=False; o.visible_diffuse=False; o.visible_shadow=False; o.visible_transmission=False
# ================================================================ lens and lamps
def frame(box,az,el,lens,asp,margin,shift=(0,0)):              # stand back just far enough
    lo,hi=np.array(box[0])*.001,np.array(box[1])*.001; P=np.array([[(lo,hi)[a>>k&1][k] for k in range(3)] for a in range(8)]); fw=np.array([-cos(el)*cos(az),-cos(el)*sin(az),-sin(el)]); r=np.array([-sin(az),cos(az),0.]); r=np.cross(fw,[0,0,1.]); r/=np.linalg.norm(r); u=np.cross(r,fw); sx=36. if asp>=1 else 36.*asp; tx=sx/2/lens; ty=tx/asp; C=(lo+hi)/2; D=1.
    for _ in range(12):
        q=P-C; d=q@fw; a=q@r; b=q@u; D=max((np.abs(a)/(tx*margin)-d).max(),(np.abs(b)/(ty*margin)-d).max()); A=a/(D+d); B=b/(D+d); C=C+r*(A.max()+A.min())/2*D+u*(B.max()+B.min())/2*D
    C=C+r*shift[0]*D*tx+u*shift[1]*D*ty; return C,C-fw*D,D,fw,r,u
S=dict(  # wallat, wallto, wallcol, sky: a low window from one side, warm, the shade a little blue. hide: modules, or module/part. azimuth and height of the eye in degrees, lens mm, stop, width/height, what fills the frame, how much of it, lamp distance. at,dist: a fixed place instead
 hero=dict(mir=1,pose=(3,4),az=62,el=3.,lens=85,f=4.5,focus=(22,56,330),keyat=(-1.30,.40,.50,1.2),frontat=(.10,-1.9,.55),asp=.75,box=None,margin=.96,lk=1.2,key=1.8,rim=.9,rim2=1.6,fill=.12,front=1.8,wall=300,shop=1,holder=1,wallat=(-3.2,1.2,2.6),wallto=(-.6,3.2,.9),wallsize=(.7,1.1),wallcol=(1.,.86,.68),sky=(.80,.90,1.)),
 lying=dict(mir=1,panes=0,hide=("socket/liner_gel","socket/liner_textile","socket/liner_cap"),pose=(3,4),lie=0.,az=40,el=30.,lens=85,f=9.,keyat=(-1.30,.40,.50,1.2),frontat=(.10,-1.9,.55),asp=1.0,box=None,margin=.94,lk=1.2,key=1.15,rim=.9,rim2=1.6,fill=.12,front=.8,wall=300,shop=1,wallat=(-3.2,1.2,2.6),wallto=(-.6,3.2,.9),wallsize=(.7,1.1),wallcol=(1.,.86,.68),sky=(.80,.90,1.)),
 atknee=dict(mir=1,pose=(24,4),az=74,el=7.,lens=100,f=5.6,box=((-110,-75,330),(120,75,620)),focus=(0,60,480),keyat=(-1.30,.40,.50,1.2),frontat=(.10,-1.9,.55),asp=.75,margin=.96,lk=.8,key=1.8,rim=.9,rim2=1.6,fill=.12,front=1.6,wall=300,shop=1,wallat=(-3.2,1.2,2.6),wallto=(-.6,3.2,.9),wallsize=(.7,1.1),wallcol=(1.,.86,.68),sky=(.80,.90,1.)),
 # a film of the machine alone, cut open, in slow motion: rotors and screws turn, nuts and balls travel by the angles of MOTION=file; the shin stands still. What turns with a motor is left whole. The rubber boot is left out: it is not reckoned for a moving cut
 inside=dict(leg=1,like="cutaway",film="",slow=8,hide=("covers/boot_front","covers/boot_back","covers/boot_hoop_front","covers/boot_hoop_back"),mir=1,az=82,el=2,lens=85,f=11.,asp=.8,box=((-130,-60,-85),(215,60,590)),margin=1.,lk=1.2,key=.9,rim=.8,fill=.35,wall=210),
 cutaway=dict(mir=1,az=82,el=2,lens=85,f=8.,asp=.75,box=None,margin=.93,lk=1.2,key=.9,rim=.8,fill=.35,wall=210),
 exploded=dict(mir=1,front=.7,az=68,el=4,lens=85,f=9.,asp=.80,box=None,margin=.94,lk=1.5,key=1.1,rim=.9,fill=.3,wall=210),
 close_knee=dict(hide=('covers','socket','foot'),az=-52,el=4,lens=100,f=16.,asp=1.25,box=((-60,-50,430),(50,50,580)),at=(-4,0,502),dist=.47,lk=.6,key=1.3,rim=.9,fill=.4,wall=150),
 close_drive=dict(hide=('covers','socket','foot','frame'),az=-104,el=5,lens=100,f=16.,asp=1.25,box=((-72,-40,235),(44,20,420)),margin=1.0,lk=.6,key=1.6,rim=.9,fill=.5,wall=150),
 close_boards=dict(hide=('covers','socket','foot'),az=-30,el=14,lens=100,f=16.,asp=1.25,box=((0,-34,150),(38,34,290)),margin=1.0,lk=.6,key=2.6,rim=.9,fill=.7,wall=150),
 # the person: knee, ankle and shin angles and the place of the ankle come from person/ at the moment named by walk
 stride=dict(mir=1,person=1,shop=1,walk="stride0.0147",pose=(30,-10),az=62,el=2.5,lens=50,f=4.,focus=(0,60,470),asp=.88,box=None,grow=(400,0,0,90,150,20),margin=1.19,lk=1.6,key=1.25,rim=.9,rim2=.9,fill=.15,front=1.4,frontat=(.10,-1.9,.55),keyat=(-1.30,.40,.50,1.2),wall=330,wallat=(-3.2,1.2,2.6),wallto=(-.6,3.2,.9),wallsize=(.7,1.1),wallcol=(1.,.86,.68),sky=(.80,.90,1.)),
 # a film from the side, square on, so that the wall runs along his way: film=walk, stumble or a motion file of walker/motion.mjs whose cloth is solved
 walkfilm=dict(mir=1,person=1,shop=1,walk="film",film="walk",az=90,el=3.,lens=70,f=5.6,asp=16/9,box=((-620,-200,-23),(620,200,980)),focus=(0,60,480),margin=1.02,lk=1.6,key=1.25,rim=.9,rim2=.9,fill=.15,front=1.4,frontat=(.10,-1.9,.55),keyat=(-1.30,.40,.50,1.2),wall=330,wallat=(-3.2,1.2,2.6),wallto=(-.6,3.2,.9),wallsize=(.7,1.1),wallcol=(1.,.86,.68),sky=(.80,.90,1.)),
 fallfilm=dict(mir=1,person=1,shop=1,walk="film",film="walk",az=90,el=3.,lens=70,f=5.6,asp=16/9,box=((-1500,-200,-23),(900,200,1800)),focus=(0,60,480),margin=1.02,lk=1.6,key=1.25,rim=.9,rim2=.9,fill=.15,front=1.4,frontat=(.10,-1.9,.55),keyat=(-1.30,.40,.50,1.2),wall=330,wallat=(-3.2,1.2,2.6),wallto=(-.6,3.2,.9),wallsize=(.7,1.1),wallcol=(1.,.86,.68),sky=(.80,.90,1.)),
 strike=dict(person=1,shop=1,walk="heel_strike",pose=(4,0),az=-74,el=1.5,lens=70,f=2.8,asp=.8,box=None,grow=(330,0,20,60,300,130),margin=.97,lk=1.6,key=1.25,rim=.9,rim2=1.6,fill=.28,wall=210),
 worn=dict(person=1,shop=1,walk="mid_stance",pose=(14,7),stand=(104.4,-88,0),az=-66,el=4,lens=85,f=3.5,asp=.8,box=None,grow=(40,0,10,60,0,-130),margin=1.,lk=1.2,key=1.1,rim=.9,rim2=1.6,fill=.22,wall=210),
 swing=dict(person=1,shop=1,walk="swing",pose=(60,2),stand=(0,0,40),az=-78,el=2,lens=70,f=2.8,asp=.8,box=None,grow=(60,0,30,330,300,60),margin=.97,lk=1.6,key=1.25,rim=.9,rim2=1.6,fill=.28,wall=210),
 whole=dict(person=1,shop=1,walk="heel_strike",pose=(14,7),stand=(104.4,-88,0),az=-62,el=1,lens=60,f=3.2,asp=.7,box=None,grow=(260,0,10,60,300,1000),margin=.96,lk=2.2,key=1.2,rim=.9,rim2=1.6,fill=.3,wall=260),
 look_side=dict(key=1.1,rim=.9,fill=.25,wall=120,pose=(0,0),az=-72,el=3,lens=100,f=11.,asp=.8,box=((-85,-55,180),(60,55,520)),margin=1.,lk=.8),
 look_foot=dict(key=1.1,rim=.9,fill=.25,wall=120,pose=(0,0),az=-48,el=16,lens=100,f=11.,asp=1.25,box=((-75,-45,0),(190,45,150)),margin=.96,lk=.7),
 look_back=dict(key=1.1,rim=.9,fill=.25,wall=120,pose=(0,0),az=-140,el=4,lens=100,f=11.,asp=.8,box=((-85,-55,60),(60,55,560)),margin=1.,lk=.8),
 look_top=dict(key=1.1,rim=.9,fill=.25,wall=120,pose=(0,0),az=-52,el=6,lens=100,f=11.,asp=.8,box=((-95,-90,440),(95,90,850)),margin=1.,lk=.8),
 test=dict(az=-60,el=30,lens=100,f=16.,asp=1.4,box=((-85,-45,0),(75,45,40)),margin=.95,lk=.55))
[S.update({n:(lambda b:{**S[b],**v,"like":S[b].get("like",b)})(v.pop("base"))}) for n,v in json.loads(os.environ.get("TRY","{}")).items()]      # trials: TRY='{"a":{"base":"worn","key":2}}' ... -- a OUTDIR
for n in("walkfilm","fallfilm","inside"): S[n]["film"]=os.environ.get("MOTION") or S[n]["film"]      # MOTION=file: a computed motion (walker/motion); its cloth lies in $PERSON_OUT/film under the same name
def shoot(shot):
    sc=bpy.context.scene; c=S[shot]; like=c.get("like",shot); az,el=radians(c["az"]),radians(c["el"]); keep=set(o.name for r in REC for o,_ in r["obs"]); him=set(o.name for o in bpy.data.collections["PERSON"].all_objects) if "PERSON" in bpy.data.collections else set()
    if c.get("leg") and KEPT.get("shot")==shot:                 # the next picture of the same film of the leg alone: room, lamps and lens stand; only places and angles change, and Cycles keeps what it has
        stage(shot,0.); sc.render.filepath=f"{DEST}/{shot}_{c['at_']:04d}.png"; sc.frame_set(1); bpy.ops.render.render(write_still=True); print("DONE",shot,flush=True); return
    KEPT.clear(); mine_=keep|him; bpy.data.batch_remove([o for o in bpy.data.objects if o.name not in mine_])      # all at once: one by one takes 4 s, in every picture of a film
    for o in list(bpy.data.objects):
        if o.name in him:
            if "hid" not in o: o["hid"]=int(o.hide_render)                  # what the person's own code wanted hidden stays so
            o.hide_render=bool(o["hid"]) or not c.get("person")
    if shot=="test": pieces(ML); b=c["box"]
    else:
        q=stage(shot,0.)
        if q is None: print("nothing to show"); return
        if c.get("holder"):                                    # it stands on the lowest point it has; the drawing's floor says how low that should be
            low=float(q[0][2]); fz=layout().FLOOR_Z; c["stand"]=(0,0,-low); c["focus"]=np.array(c["focus"],"f8")+(0,0,-low); q=stage(shot,0.); print("floor: lowest point of the leg %.1f mm, layout's floor %.1f mm%s"%(low,fz,"" if abs(low-fz)<1.5 else "  <- the sole is not in these solids yet"))
        b=c["box"] or q
        if "grow" in c: g=np.array(c["grow"],"f8"); b=(q[0]-g[:3],q[1]+g[3:])          # round the leg where this pose puts it, and so much more, mm
        if like=="exploded": lift=max(0.,.05-q[0][2]*.001); stage(shot,lift); b=(q[0]+[0,0,lift*1e3],q[1]+[0,0,lift*1e3])
    for r in REC:                                              # finishes on trial: swap={"frame/frame_": {"al_black": "al_titan"}}
        for j,m in enumerate(r["mats"]): r["me"].materials[j]=ML[next((w[m] for k,w in c.get("swap",{}).items() if f"{r['mod']}/{r['id']}".startswith(k) and m in w),m)]
    C,E,D,fw,r,u=frame(b,az,el,c["lens"],c["asp"],c.get("margin",1.)); z0=layout().FLOOR_Z*.001 if c.get("person") else -.90 if "lie" in c else 0.; hall(az+pi/2,z0,c.get("slide",0.)-c.get("start",0.))      # the person stands in the leg's own coordinates
    sg=-1 if c.get("mir") else 1                               # mir: room, lamps and holder change sides together, for the leg seen from its left
    if c.get("shop"): shopwork(az+pi/2,sg,z0,((C[0]),(C[1]),c["lie"]) if "lie" in c else None,c.get("slide",0.)-c.get("start",0.))
    if like=="exploded" and not c.get("tangle"):                # a thin line from the loom to where its trunk lies in the leg: the inner face of the right frame
        lx,ly,lz=c.get("loomat",(-330.,0.,560.)); m=Mt("lead_line",(.10,.10,.10),.7,0.,0).m; Q=[(lx,ly,lz+112),(lx,-134.,605.),(-62.,-134.,605.),(-4.,-122.,425.)]; Q=[np.array(q)*.001+(0,0,lift) for q in Q]
        for a_,b_ in zip(Q,Q[1:]): rod(a_,b_,.0009,m,n=16,bev=.0001)
        w_=Q[-1]; rod(w_-np.array((0,.001,0)),w_+np.array((0,.003,0)),.0045,ML["paint_orange"],n=48,bev=.0005)
    squeezed(bool(c.get("holder"))); sewn(36e-3/(c["lens"]*1e-3)*D/W)
    if like not in("exploded","cutaway"): bootbend(place.last if c.get("person") else place(c))
    if c.get("holder"): holder(place(c),(fw[0]/np.hypot(*fw[:2]),fw[1]/np.hypot(*fw[:2]),0.),r*sg)
    if c.get("person") and os.path.isfile(str(c.get("film",""))):                  # the block he trips over, where the simulation has it: front edge on the scale of the distance walked, under the foot that meets it
        k_=json.load(open(c["film"])).get("block")
        if k_: x_=k_["front_m"]-c["slide"]; y_=0. if k_["foot"]=="left" else -.18; bx(x_,x_+k_["depth_m"],y_-.17,y_+.17,z0,z0+k_["height_m"],Mt("block",(.33,.215,.125),.55,0.,.0008).m,Matrix(),.002)
    if c.get("person") and WEARER is None: raise SystemExit("the person is missing from the scene: no picture")
    if WEARER is not None and hasattr(getattr(WEARER,"look",None),"sharp"): WEARER.look.sharp(36e-3/(c["lens"]*1e-3)*D/max(W if c["asp"]<1 else W*1.2,W/c["asp"]))      # threads finer than a pixel would turn to grain
    if c.get("shod") and WEARER is not None: shod(place.last["foot"])
    if "dist" in c: C=np.array(c["at"])*.001; D=c["dist"]; E=C-fw*D
    cam=bpy.data.cameras.new("c"); cam.lens=c["lens"]; cam.sensor_width=36; cam.sensor_fit="HORIZONTAL" if c["asp"]>=1 else "VERTICAL"
    if c["asp"]<1: cam.sensor_height=36; cam.sensor_fit="VERTICAL"
    co=bpy.data.objects.new("c",cam); co.location=E; co.rotation_euler=Vector(fw).to_track_quat("-Z","Y").to_euler(); bpy.context.collection.objects.link(co); sc.camera=co; cam.clip_start=.02
    front=min((np.array([(x,y,z) for x in(b[0][0],b[1][0]) for y in(b[0][1],b[1][1]) for z in(b[0][2],b[1][2])])*.001-E)@fw); cam.dof.use_dof=True; cam.dof.focus_distance=front+(D-front)*(.55 if like!="cutaway" else 1.); cam.dof.aperture_fstop=c["f"]; cam.dof.focus_distance=float((np.array(c["focus"],"f8")*.001-E)@fw) if "focus" in c else cam.dof.focus_distance; cam.dof.aperture_blades=9
    k=c["lk"]; H=np.array([fw[0],fw[1],0]); H/=np.linalg.norm(H); Z=np.array([0,0,1.]); at=lambda side,back,up:C+(r*side*sg+H*back+Z*up)*k      # lamps are placed as seen from the lens
    kl=c.get("keyat",(-1.38,.02,.50,1.2)); lamp(at(*kl[:3]),C,(kl[3]*k,1.8*k),62*k*k*c.get("key",1.),(1.,.965,.92),.97,((3,.09),(4,.06)) if c.get("shop") and c.get("panes",1) else None)                                  # the one big soft light, left
    rims=[lamp(at(.95,1.05,.25),C,((.42 if c.get("shop") else .16)*k,1.7*k),(19 if c.get("shop") else 30)*k*k*c.get("rim",1.),(.95,.975,1.),bars=((1,.0),(5,.08)) if c.get("shop") and c.get("panes",1) else None),lamp(at(-1.0,1.15,.35),C,(.14*k,1.6*k),9*k*k*c.get("rim2",1.),(1.,.98,.95))]      # two thin ones behind: the long highlight down each edge
    if c.get("shop"):                                          # they would show as two bright patches on the floor, with no window to explain them
        no=bpy.data.collections.get("norim") or bpy.data.collections.new("norim"); [no.objects.unlink(q) for q in list(no.objects)]; no.objects.link(bpy.data.objects["floor"]); no.collection_objects[0].light_linking.link_state="EXCLUDE"
        for q in rims: q.light_linking.receiver_collection=no
    lamp(at(.15,.25,1.5),C,(.9*k,.5*k),9*k*k,(1.,.985,.96))
    if like=="cutaway": lamp(Vector(C)+Vector((-.30,-1.75*sg,.25)),C,(1.5,1.5),7,(1.,.985,.96),.97)        # something for the lapped faces to mirror
    if c.get("front"): lamp(at(*c.get("frontat",(.60,-1.9,.40))),C,(.9*k,1.2*k),34*k*k*c["front"],(1.,.98,.95),.97,((2,.12),(3,.07)) if c.get("shop") and c.get("panes",1) else None)      # a big soft light to the right of the camera: it reaches in through the windows, and the pane, seen from behind, mirrors the other side
    flag(at(-.30,-1.6,.1),r,Z,.42*k,1.9*k); flag(at(.95,-.75,.1),r,Z,.30*k,1.9*k)
    wd=bpy.data.worlds.new("w"); sc.world=wd; wd.use_nodes=True; bg=wd.node_tree.nodes["Background"]; bg.inputs[0].default_value=(*c.get("sky",(.95,.97,1.)),1); bg.inputs[1].default_value=c.get("fill",.15)
    if c.get("wall"): MW=Matrix.Translation((C[0],C[1],0))@Matrix.Rotation(az+pi/2,4,"Z")@Matrix.Diagonal((sg,1,1,1)); lamp(MW@Vector(c.get("wallat",(-1.2,1.0,2.9))),MW@Vector(c.get("wallto",(.1,3.0,.9))),c.get("wallsize",(1.6,.5)),c["wall"],c.get("wallcol",(1.,.955,.89)),0)      # daylight falling on the wall behind
    rr=sc.render; rr.engine="CYCLES"; cy=sc.cycles; cy.device="CPU"; cy.samples=SPP; cy.use_adaptive_sampling=True; cy.adaptive_threshold=float(os.environ.get('NOISE','.05')); cy.adaptive_min_samples=5; cy.use_auto_tile=False; cy.time_limit=SEC; cy.use_denoising=True; cy.denoiser="OPENIMAGEDENOISE"; cy.denoising_prefilter="ACCURATE"; cy.max_bounces=int(os.environ.get('BOUNCES','4')); cy.diffuse_bounces=1; cy.glossy_bounces=3; cy.transmission_bounces=4; cy.transparent_max_bounces=8; cy.caustics_reflective=False; cy.caustics_refractive=False; cy.sample_clamp_indirect=5.; cy.blur_glossy=.4; rr.threads_mode="FIXED"; rr.threads=int(os.environ.get("THREADS","6"))
    if os.environ.get("FARM"):                                 # on the shared machine: a graphics card, no hurry, light followed further
        import farm_gpu; rr.threads_mode="AUTO"; farm_gpu.on(); cy.time_limit=0; cy.adaptive_threshold=float(os.environ.get("NOISE",".008")); cy.adaptive_min_samples=32; cy.max_bounces=int(os.environ.get("BOUNCES","10")); cy.diffuse_bounces=4; cy.glossy_bounces=6; cy.transmission_bounces=8; cy.transparent_max_bounces=16; cy.blur_glossy=.1; cy.sample_clamp_indirect=10.; rr.use_persistent_data=False
    rr.image_settings.color_depth="16"; sc.view_settings.view_transform="AgX"; sc.view_settings.look="AgX - "+c.get("look","Medium High Contrast"); sc.view_settings.exposure=float(os.environ.get("EXPO",c.get("expo",0))); rr.resolution_x=W if c["asp"]<1 else int(W*1.2); rr.resolution_y=int(rr.resolution_x/c["asp"]); rr.resolution_percentage=100; rr.image_settings.file_format="PNG"; rr.filepath=f"{DEST}/{shot}.png" if "film" not in c else f"{DEST}/{shot}_{c['at_']:04d}.png"; print("START",shot,flush=True)
    if os.environ.get("CROP"): rr.use_border=True; rr.use_crop_to_border=True; rr.border_min_x,rr.border_max_x,rr.border_min_y,rr.border_max_y=[float(x) for x in os.environ["CROP"].split(",")]
    if c.get("leg"): sc.frame_set(1); rr.use_motion_blur=True; rr.motion_blur_shutter=.5; rr.use_persistent_data=True; KEPT["shot"]=shot
    else: rr.use_motion_blur=False; rr.use_persistent_data="film" in c and os.environ.get("PERSIST")=="1"      # PERSIST=1, films with the person: meshes that did not change are kept from picture to picture. Tried on processors only, not on a graphics card
    bpy.ops.render.render(write_still=True); print("DONE",shot,flush=True)
def pieces(ML):                                                # small things of my own to try the materials on
    def prim(op,m,loc=(0,0,0),rot=(0,0,0),bev=0,sm=True,**k):
        getattr(bpy.ops.mesh,op)(location=loc,rotation=rot,**k); o=bpy.context.object; o.data.materials.append(ML[m])
        if bev: q=o.modifiers.new("b","BEVEL"); q.width=bev; q.segments=4; q.limit_method="ANGLE"
        if sm: o.data.polygons.foreach_set("use_smooth",[True]*len(o.data.polygons)); o.data.set_sharp_from_angle(angle=radians(35)) if not bev else None
        return o
    def diff(o,p): q=o.modifiers.new("x","BOOLEAN"); q.object=p; q.operation="DIFFERENCE"; p.hide_render=True; o.modifiers.move(len(o.modifiers)-1,0)
    for i,(m,x) in enumerate((("steel_black",-.062),("ti",-.048),("steel",-.034),("al_black",-.018),("brass",-.004))):       # socket screws standing on their threads
        h=prim("primitive_cylinder_add",m,(x,-.030,.016),bev=.0004,radius=.0044,depth=.005,vertices=96); diff(h,prim("primitive_cylinder_add",m,(x,-.030,.0185),radius=.0023,depth=.005,vertices=6)); prim("primitive_cylinder_add",m,(x,-.030,.007),radius=.0025,depth=.014,vertices=64); [prim("primitive_torus_add",m,(x,-.030,.0006+.0007*j),major_radius=.00245,minor_radius=.00026,major_segments=64,minor_segments=8) for j in range(18)]
    o=prim("primitive_cube_add","al_milled",(-.045,.018,.010),(0,0,.3),bev=.0012,size=1); o.scale=(.040,.030,.020); bpy.ops.object.transform_apply(location=False,rotation=False,scale=True); p=prim("primitive_cylinder_add","al_milled",(-.045,.018,.022),radius=.008,depth=.02,vertices=96); diff(o,p)
    o=prim("primitive_cube_add","al_black",(.002,.022,.009),(0,0,-.2),bev=.0012,size=1); o.scale=(.034,.026,.018); bpy.ops.object.transform_apply(location=False,rotation=False,scale=True); p=prim("primitive_cylinder_add","al_milled",(.002,.022,.020),radius=.007,depth=.02,vertices=96); diff(o,p)
    prim("primitive_cylinder_add","laminations",(.040,.024,.006),radius=.013,depth=.012,vertices=128)          # a wound stator
    for a in range(9):
        t=a*2*pi/9
        for j in range(9): bpy.ops.mesh.primitive_torus_add(major_radius=.0032,minor_radius=.00036,major_segments=40,minor_segments=8,location=(.040+(.0135+j*.00068)*cos(t),.024+(.0135+j*.00068)*sin(t),.006),rotation=(pi/2,0,t+pi/2)); o=bpy.context.object; o.scale=(.8,1.9,1); o.data.materials.append(ML["copper_wire"]); o.data.polygons.foreach_set("use_smooth",[True]*len(o.data.polygons))
    prim("primitive_cube_add","pcb",(.030,-.026,.0045),(0,0,.12),sm=False,size=1).scale=(.050,.028,.0016); B=Matrix.Translation((.030,-.026,.0053))@Matrix.Rotation(.12,4,"Z")
    def on(m,x,y,z,sx,sy,sz): o=prim("primitive_cube_add",m,B@Vector((x,y,z+sz/2)),(0,0,.12),bev=min(sx,sy,sz)*.12,size=1); o.scale=(sx,sy,sz); bpy.context.view_layer.objects.active=o; bpy.ops.object.transform_apply(location=False,rotation=False,scale=True)
    on("chip",-.006,0,0,.010,.010,.0010); [on("solder",-.006+s*.0056,(j-8)*.0005,0,.0010,.00025,.0004) for s in(-1,1) for j in range(17)]
    for i in range(16): x,y=.006+(i%4)*.0045,-.008+(i//4)*.0045; on("ceramic",x,y,.0,.0010,.0008,.0008); on("solder",x-.0007,y,0,.0005,.00085,.00085); on("solder",x+.0007,y,0,.0005,.00085,.00085)
    on("plastic_black",-.019,0,0,.006,.018,.0055); [on("pcb_gold",-.0145,(j-5)*.0013,0,.003,.0006,.0003) for j in range(11)]
    for m,y in(("braid_steel",.040),("braid_nylon",.034),("cable_red",.0295),("cable_black",.0265),("cable_orange",.0235)):    # cables
        cu=bpy.data.curves.new(m,"CURVE"); cu.dimensions="3D"; cu.bevel_depth=.0026 if "braid" in m else .0013; cu.bevel_resolution=8; s=cu.splines.new("NURBS"); P=[(.060,y-.005,cu.bevel_depth),(.066,y,cu.bevel_depth),(.075,y+.002,cu.bevel_depth),(.090,y-.004,cu.bevel_depth),(.11,y,cu.bevel_depth)]; s.points.add(len(P)-1)
        for a,b_ in zip(s.points,P): a.co=(*b_,1)
        s.use_endpoint_u=True; s.order_u=4; cu.materials.append(ML[m]); bpy.context.collection.objects.link(bpy.data.objects.new(m,cu))
    n=60; V=[];F=[]                                            # a carbon shell, clear coat, cut edge
    for off in(0,.003):
        for i in range(n+1):
            for j in(0,1): t=-.2+i/n*2.6; V.append((-.092+(.034-off)*cos(t),.046-.030+(.034-off)*sin(t)+0*j,j*.055))
    q=2*(n+1)
    for i in range(n): a=2*i; F+=[(a,a+2,a+3),(a,a+3,a+1),(q+a,q+a+3,q+a+2),(q+a,q+a+1,q+a+3)]
    Nn=[(cos(-.2+(i//2)/n*2.6)*s,sin(-.2+(i//2)/n*2.6)*s,0) for s in(1,-1) for i in range(q)]; put(mesh("shell",V,F,Nn,(ML["carbon"],)),Matrix()); E=[(2*i+1,2*i+3,q+2*i+3) for i in range(n)]+[(2*i+1,q+2*i+3,q+2*i+1) for i in range(n)]+[(2*n,2*n+1,q+2*n+1),(2*n,q+2*n+1,q+2*n),(0,q+1,1),(0,q,q+1)]; put(mesh("rim",V,E,None,(ML["carbon_edge"],)),Matrix())
os.makedirs(DEST,exist_ok=True)
bpy.ops.wm.read_factory_settings(use_empty=True); ML,MC=library()
if SHOTS!=["test"] and not os.environ.get("DRAPE"): load()
BAD=0
if os.environ.get("DRAPE"):                                    # only let the cloth of these poses fall; it is kept for the pictures
    for s_ in SHOTS:
        if "walk" in S[s_]: wearer(S[s_]); print("DRAPED",s_,flush=True)
    sys.exit()
def roll(shot):                                                # a film: FRAMES=from:to:step of the movement's pictures (to: not drawn any more), each one drawn like a still, the camera fixed beside him
    c=S[shot]; a,b,st=(int(q) for q in os.environ["FRAMES"].split(":")); kept=set(m.name for m in bpy.data.materials)
    import time; t0=time.time(); lim=float(os.environ.get("LIMIT",0)); todo=len(range(a,b,st))
    for n_,i in enumerate(range(a,b,st),1):
        c["at_"]=i; shoot(shot)
        if n_==1:                                              # an empty first picture, or a film that cannot be done in its time: end now, not after an hour
            q=bpy.data.images.load(bpy.context.scene.render.filepath); px=np.empty(len(q.pixels),"f4"); q.pixels.foreach_get(px); sd=float(px.reshape(-1,q.channels)[:,:3].std()); bpy.data.images.remove(q); t0=time.time(); print("first picture: spread %.3f"%sd,flush=True)
            if not sd>.02: sys.exit("FAILED: the first picture is empty")
        elif n_==4 or n_==20:
            per=(time.time()-t0)/(n_-1); print("%.1f s a picture, %d pictures: %.0f minutes on this card"%(per,todo,per*todo/60),flush=True)
            if lim and per*todo>1.1*lim: sys.exit("FAILED: this cannot be done in LIMIT=%d s; more cards, fewer pictures or a smaller size"%lim)
        [bpy.data.meshes.remove(m) for m in list(bpy.data.meshes) if m.users==0 and not any(m==r["me"] for r in REC)]; [bpy.data.materials.remove(m) for m in list(bpy.data.materials) if m.users==0 and m.name not in kept]; [bpy.data.lights.remove(l) for l in list(bpy.data.lights) if l.users==0]; [bpy.data.worlds.remove(l) for l in list(bpy.data.worlds) if l.users==0]
for s_ in SHOTS:
    try: (roll if "film" in S[s_] else shoot)(s_)
    except Exception: import traceback; traceback.print_exc(); print("FAILED",s_,flush=True); BAD=1; continue
    if os.environ.get("AFTER"): import subprocess; subprocess.run([os.environ["AFTER"],s_,f"{DEST}/{s_}.png"])
if BAD: sys.exit(1)
