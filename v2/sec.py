# exact section through the meshes, in drive coordinates (X left, Y front, Z=s). python sec.py out.png plane value umin umax vmin vmax mm_per_px modules...
import sys,json,os,numpy as np
from PIL import Image,ImageDraw
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); import layout as L
out,pl,val,u0,u1,v0,v1,px=sys.argv[1:9]; mods=sys.argv[9:]; val,u0,u1,v0,v1,px=map(float,(val,u0,u1,v0,v1,px))
d=np.array((L.A_DIR[0],0,L.A_DIR[1])); X=np.array((0,1.,0)); Y=np.cross(d,X); M=np.stack([X,Y,d]); O=np.array((L.A_TRUN[0],0,L.A_TRUN[1]))
k={'x':0,'y':1,'z':2}[pl]; a,b={'x':(1,2),'y':(0,2),'z':(0,1)}[pl]
W=int((u1-u0)/px); H=int((v1-v0)/px); cnt=np.zeros((H,W),int); img=np.full((H,W,3),245,np.uint8); who=np.full((H,W),-1); rng=np.random.default_rng(3); names=[]; pairs={}
base=dict(al_black=(70,72,78),steel_black=(110,105,115),al_milled=(200,206,214),ti=(185,178,160),steel_ground=(150,170,195),steel=(130,140,150),brass=(205,165,75),bronze=(185,125,65),copper_wire=(205,110,50),magnet=(120,150,120),laminations=(150,150,175),rubber=(40,40,40),plastic_black=(60,55,70),ptfe=(255,250,230),pcb=(40,130,80),chip=(30,30,30))
for m in mods:
    Z=np.load(os.path.join(os.path.expanduser(os.environ.get("V2_OUT") or "~/v2/out"),m+".npz"))
    for p in json.load(open(os.path.join(HERE,"out",m+".json")))["parts"]:
        V,F=Z[p["id"]+":v"].astype(float),Z[p["id"]+":f"]
        for t in p["T"]:
            t=np.array(t).reshape(3,4); P=((V@t[:,:3].T+t[:,3])-O)@M.T; h=P[:,k]-val-1e-5
            if h.min()>0 or h.max()<0: continue
            s=h[F]>0; f=F[(s.any(1))&(~s.all(1))]; segs=[]
            for i,j in((0,1),(1,2),(2,0)):
                A,B=f[:,i],f[:,j]; c=(h[A]>0)!=(h[B]>0); w=h[A]/np.where(c,h[A]-h[B],1); q=P[A]+(P[B]-P[A])*w[:,None]; q[~c]=np.nan; segs.append(q)
            S=np.stack(segs,1); ok=~np.isnan(S[:,:,0]); S=np.array([r[o] for r,o in zip(S,ok) if o.sum()==2])
            if not len(S): continue
            U=(S[:,:,a]-u0)/px; Vv=(S[:,:,b]-v0)/px; mask=np.zeros((H,W),bool)
            lo=np.maximum(np.ceil(Vv.min(1)-.5),0).astype(int); hi=np.minimum(np.floor(Vv.max(1)-.5),H-1).astype(int); X_={}
            for q in range(len(U)):
                for r in range(lo[q],hi[q]+1):
                    dv=Vv[q,1]-Vv[q,0]
                    if abs(dv)<1e-9: continue
                    X_.setdefault(r,[]).append(U[q,0]+(U[q,1]-U[q,0])*((r+.5)-Vv[q,0])/dv)
            for r,xs in X_.items():
                xs.sort()
                for i in range(0,len(xs)-1,2): mask[r,max(0,round(xs[i])):max(0,round(xs[i+1]))]=True
            n=len(names); names.append(p["id"]); o=mask&(who>=0)
            if o.sum()>5:
                for w,c in zip(*np.unique(who[o],return_counts=True)): pairs[(names[w],p["id"])]=pairs.get((names[w],p["id"]),0)+c*px*px
            col=np.array(base.get(p["mat"],(170,160,150)))+rng.integers(-14,14,3); img[mask]=np.clip(col,0,255); img[o]=(255,0,60); who[mask]=n
im=Image.fromarray(img)
if pl!='z': pass
im.save(out)
for (x,y),c in sorted(pairs.items(),key=lambda q:-q[1])[:40]: 
    if c>.15: print(f"{c:7.2f} mm2  {x} / {y}")
