"""python analysis/leg2/ribbon_way.py [knee ankle]     can a new ribbon be drawn in with the old one while the frame stands? about 15 minutes; writes ribbon_way.json
A stiff sleeve (8 long, 8.2 wide, 2.4 thick, the thickest that the service text allows: the ribbon's three lugs one behind the other) is set down at places along the way; at each place the best of several heights, tilts and side shifts counts. Straight ways for the
key to the screws and for the grease needle are tried too. Covers, battery and boards are off, the loom left out (its owner moves the ankle's wires). Both drives are built with their ribbon blocks in a copy, not in the folder.
Coarse: single places, not a sweep; places are not joined to one path. What is not drawn yet stands in as a box with its owner's numbers (NEW ...). At the knee the right side frame is left out: its new rim, a box, is given |y| 35.6 free by its owner."""
import sys,os,json,shutil,subprocess,tempfile,numpy as np,manifold3d as m3
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.dirname(os.path.dirname(H)); sys.path.insert(0,H); import swing as S
T=tempfile.mkdtemp(prefix="ribbon_way"); os.makedirs(T+"/m/v2/out"); os.makedirs(T+"/o")
for f in os.listdir(R):
    if f!="v2": os.symlink(R+"/"+f,T+"/m/"+f)
for f in os.listdir(R+"/v2"):
    if f.endswith((".py",".json")): shutil.copy(R+"/v2/"+f,T+"/m/v2/")
for f in os.listdir(R+"/v2/out"): shutil.copy(R+"/v2/out/"+f,T+"/m/v2/out/")
W=[subprocess.Popen([sys.executable,"v2/"+m+".py"],cwd=T+"/m",env=dict(os.environ,RIBBON="1",V2_OUT=T+"/o"),stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL) for m in("kdrive","adrive")]; [w.wait() for w in W]
P=[]
for m in("kdrive","adrive"):
    Z=np.load(f"{T}/o/{m}.npz"); N=json.load(open(f"{T}/m/v2/out/{m}.json"))["parts"]; assert any(p["id"]=="ribbon_block" for p in N),m+": not built with its block"
    for p in N:
        q=S.man(Z[p["id"]+":v"].astype(float),Z[p["id"]+":f"])
        if q is None: print("not read:",m,p["id"]); continue
        P+=[(m+"/"+p["id"],q.transform(np.array(t).reshape(3,4))) for t in p["T"]]
shutil.rmtree(T); S.load("spring frame ankle knee foot".split()); P+=[("/".join(k),S.man_of(k).transform(t)) for k,n,t,g in S.P if S.man_of(k) is not None]
BOX=dict(knee={"NEW rim":(-56,-43,283,328,35.6,40)},ankle={"NEW spring bar":(-5,10,170.5,179,-40,31),"NEW shoe":(-8,13,170,183.5,24.3,31),"NEW blade":(12,18,170,184,23.3,31),"NEW rim":(-46,-33,170,184,23.3,31),"NEW land":(-38,-32,195,200.5,16,31)})
def near(j,b0,b1):
    Q=[(n,m) for n,m in P if not(j=="knee" and n=="frame/frame_right")]
    for n,(x0,x1,z0,z1,w0,w1) in BOX[j].items(): Q.append((n,m3.Manifold.cube((x1-x0,w1-w0,z1-z0)).translate((x0,-w1,z0))))
    B=m3.Manifold.cube([b-a for a,b in zip(b0,b1)]).translate(b0); return [(n,q,q.bounding_box()) for n,m in Q for q in[m^B] if q.volume()>.01]
def bites(q,A):
    b=q.bounding_box(); h={}
    for n,m,e in A:
        if all(b[i]<e[i+3] and b[i+3]>e[i] for i in range(3)):
            v=(q^m).volume()
            if v>.005: h[n]=round(h.get(n,0)+v,2)
    return h
sleeve=lambda x,z,a,yc: m3.Manifold.cube((8,8.2,2.4),True).rotate((0,-a,0)).translate((float(x),-yc,float(z)))
def best(tag,L,A):
    o=[(sum((h:=bites(sleeve(*q),A)).values()),k,q,h) for k,q in enumerate(L)]; q=min(o,key=lambda q:q[:2]); r=dict(place=tag,free=sum(p[0]==0 for p in o),tried=len(o),best=[round(float(v),1) for v in q[2]],in_the_way=q[3]); print(tag,r["free"],"of",r["tried"],"free;",r["in_the_way"] or "FREE",r["best"]); return r
def rod(p,d,r=1.5,l=140.):
    d=np.array(d,float); d/=np.linalg.norm(d); u=np.cross(d,(0,1,0)); u/=np.linalg.norm(u); return m3.Manifold.cylinder(l,r,r,16).transform(np.c_[u,np.cross(d,u),d,np.array(p,float)+d*2.5])
out=dict(about=__doc__,sleeve_mm=[8,8.2,2.4]); rs=np.arange(15.5,19.6,.5)
if "knee" in sys.argv[1:] or len(sys.argv)<2:
    A=near("knee",(-62,-37,280),(-6,-23,328)); y=(31.35,31.2); o=[best(f"in x{x}",[(x,z,a,w) for w in y for a in(0,-8,8) for z in np.arange(284,298,.5)],A) for x in range(-60,-30,3)]
    o+=[best(f"ring {t%360} degrees",[(-30+r*np.cos(np.radians(t)),308+r*np.sin(np.radians(t)),t+90,w) for w in y for r in rs],A) for t in range(262,452,6)]; o+=[best(f"out x{x}",[(x,z,0,w) for w in y for z in np.arange(319,328,.5)],A) for x in range(-30,-60,-3)]
    A=near("knee",(-200,-40,255),(-30,40,420)); k={f"key |y| {w} z {z}":bites(rod((-39,-w,z),(-1,0,0)),A) for w,z in((29.4,279.2),(29.4,274.6),(29.4,269.),(33.8,284.6))}
    k["needle to the nut, neck's hole"]=bites(rod((-49,0,414.9),(-1,0,-.02)),A); k["needle to the bearings"]=bites(rod((-57.3,0,319),(-1,0,-.02)),A); out["knee"]=dict(way=o,straight=k); print(k)
if "ankle" in sys.argv[1:] or len(sys.argv)<2:
    A=near("ankle",(-66,-26,176),(34,-10,196)); o=[best(f"x{x}",[(x,z,a,w) for w in(20.3,19.3,18.3,17.3) for a in(0,-15,15) for z in np.arange(178,192,1.)],A) for x in range(30,-62,-4)]
    A=near("ankle",(-200,-60,120),(160,60,260)); k={f"key |y| 23.4 z {z}":bites(rod((12,-23.4,z),(1,0,0)),A) for z in(204.6,209.2,214.8,199.4)}
    dirn=lambda az:np.array([.971*np.sin(np.radians(az)),np.cos(np.radians(az)),-.238*np.sin(np.radians(az))]); at=lambda s:np.array([-20-.238*s,0,198-.971*s])
    for n,s,az,r in(("needle to the nut",24.5,228,14.),("needle to the bearings",-13.3,248,27.5)): k[n]=bites(rod(at(s)+dirn(az)*r,dirn(az),.8 if "nut" in n else 1.5),A)
    out["ankle"]=dict(way=o,straight=k); print(k)
json.dump(out,open(H+"/ribbon_way.json","w"),indent=1)
