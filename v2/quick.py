# python v2/quick.py out.png view cx,cy,cz,size no|y|x|y=5 modules...      quickest preview, no renderer (points; the knee builder wrote it). Views: side left front back quarter ql bq bql top under. PHI=60 bends the knee, HIDE=id,id, PX=700
import sys,json,os,numpy as np
from PIL import Image
out,view,c,cut,*mods=sys.argv[1:]; c=[float(v) for v in c.split(",")]; R=c[3]; c=np.array(c[:3]); PX=int(os.environ.get("PX",900)); HIDE=os.environ.get("HIDE","").split(","); PHI=float(os.environ.get("PHI",0))
d=np.array(dict(side=(0,-1,0),left=(0,1,0),front=(1,0,0),back=(-1,0,0),quarter=(.75,-1,.35),ql=(.75,1,.35),bq=(-.8,-1,.3),bql=(-.8,1,.3),top=(.001,0,1),under=(.4,-.4,-1),fu=(1,-.4,-.4),ff=(1,-.3,.5))[view],float); d/=np.linalg.norm(d)
rt=np.cross((0,0,1),d); rt/=np.linalg.norm(rt); up=np.cross(d,rt); H=os.path.join(os.path.dirname(os.path.abspath(__file__)),"out",""); O=os.path.join(os.path.expanduser(os.environ.get("V2_OUT") or "~/v2/out"),"")
COL=dict(al_black=(60,62,68),steel_black=(75,75,80),carbon=(50,50,55),brass=(200,160,70),bronze=(170,120,60),rubber=(35,35,40),pcb=(20,90,55),pcb_gold=(220,170,60),chip=(30,30,30),magnet=(130,130,140),ptfe=(235,235,235),plastic_white=(230,230,225),paint_orange=(240,110,20),ti=(170,165,160),al_milled=(205,208,212),steel_ground=(190,195,205),ceramic=(190,150,100))
import slot; _s=slot.slot("look"); _s.__enter__(); rng=np.random.default_rng(1); px=R/PX; zb=np.full(PX*PX,-1e9,"f4"); Nb=np.zeros((PX*PX,3),"f4"); Cb=np.zeros((PX*PX,3),"f4"); seen=np.zeros(PX*PX,bool)
for m in mods:
    if not os.path.exists(O+m+".npz"): print("not there yet:",m); continue
    Z=np.load(O+m+".npz")
    for p in json.load(open(H+m+".json"))["parts"]:
        i=p["id"]
        if i+":v" not in Z or i in HIDE: continue
        V,Nn,F=Z[i+":v"],Z[i+":n"],Z[i+":f"]; mid=(V.min(0)+V.max(0))/2; rad=np.linalg.norm(V-mid,axis=1).max(); near=[]
        for t in np.array(p["T"],"f4").reshape(-1,3,4):
            s=t[:,:3]@mid+t[:,3]-c
            if abs(s@rt)<R/2+rad+(400 if PHI else 0) and abs(s@up)<R/2+rad+(400 if PHI else 0): near.append(t)
        if not near: continue
        a,b,e=V[F[:,0]],V[F[:,1]],V[F[:,2]]; g=np.cross(b-a,e-a); ar=np.linalg.norm(g,axis=1)/2; n=np.ceil(ar/(px*px)*2.+.25).astype(int); I=np.repeat(np.arange(len(F)),n)
        for lo in range(0,len(I),400000):
            J=I[lo:lo+400000]; u=rng.random((len(J),2),"f4"); f=u.sum(1)>1; u[f]=1-u[f]; P=a[J]+(b-a)[J]*u[:,:1]+(e-a)[J]*u[:,1:]; M=Nn[F[J,0]]*(1-u.sum(1))[:,None]+Nn[F[J,1]]*u[:,:1]+Nn[F[J,2]]*u[:,1:]
            for t in near:
                X=P@t[:,:3].T+t[:,3]; Y=M@t[:,:3].T
                if PHI and p["group"]=="thigh":
                    w=np.radians(PHI); r=np.array([[np.cos(w),0,-np.sin(w)],[0,1,0],[np.sin(w),0,np.cos(w)]]); X=(X-(0,0,500))@r.T+(0,0,500); Y=Y@r.T
                if cut=="y": k=X[:,1]>0
                elif cut=="x": k=X[:,0]<0
                elif cut.startswith("y="): k=X[:,1]>float(cut[2:])
                else: k=np.ones(len(X),bool)
                s=(X-c); k&=(abs(s@rt)<R/2)&(abs(s@up)<R/2); s=s[k]
                if not len(s): continue
                z=s@d; id=(((.5-(s@up)/R)*PX).astype(int).clip(0,PX-1)*PX+((s@rt)/R*PX+.5*PX).astype(int).clip(0,PX-1)); o=np.argsort(z); w=np.full(PX*PX,-1,"i4"); w[id[o]]=o; q=np.nonzero(w>=0)[0]; h=w[q]; k2=z[h]>zb[q]; q=q[k2]; h=h[k2]; zb[q]=z[h]; Nb[q]=Y[k][h]; Cb[q]=COL.get(p["mat"],(160,160,165)); seen[q]=True
id=np.nonzero(seen)[0]; n=Nb[id]; n/=np.maximum(np.linalg.norm(n,axis=1),1e-9)[:,None]; f=n@d; l1=np.array((d+rt*-.6+up*1.)); l1/=np.linalg.norm(l1); l2=d+rt*1.2; l2/=np.linalg.norm(l2)
h=l1+d; h/=np.linalg.norm(h); sh=.28+.55*np.maximum(n@l1,0)+.25*np.maximum(n@l2,0)+.35*np.maximum(n@h,0)**30; col=Cb[id]*sh[:,None]
back=f<-.05
if cut!="no": col[back]=Cb[id][back]*.75+np.array((70,30,20))
im=np.full((PX*PX,3),(228,230,234),float); im[id]=col; zb=zb.reshape(PX,PX)
# dark line at depth steps
e=np.zeros((PX,PX)); 
for sx,sy in((1,0),(-1,0),(0,1),(0,-1),(2,0),(0,2),(-2,0),(0,-2)): e=np.maximum(e,np.clip((np.roll(zb,(sy,sx),(0,1))-zb-.6)/3,0,1))
im=im.reshape(PX,PX,3)*(1-.5*e[...,None]); Image.fromarray(im.clip(0,255).astype("u1")).save(out)
