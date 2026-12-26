"""python analysis/leg2/frame_box.py [NAME ...]     paper model of the shank as folded sheet: which closed section makes it stiff. No solids: the leg's outline as a middle surface of shell elements, zones with a thickness each, openings left out, cross members as bars.
It ranks shapes and proves nothing.
What it does not show: slip and give of screws and dowels (joints are rigid here), holes, pockets' edges and any local stress, a load that pushes beside the middle of a wall (the spring bridge's ledge), contact, buckling, a crack or a lost part.
How far off it is: for the open section with two loose side frames it gave 14.4 deg of twist at 50 Nm, the solid model 8.4, so 1.7 times too soft there; for the closed one it gave 1.2 to 1.4 and the first coarse solid model 1.35, which also has its screws glued. Never quote a figure from here as the leg's. Loads are those of frame.py. Misfit of a pair of bores: each bore's own tilt against the line that joins the two."""
import os,sys,subprocess; os.environ.setdefault("OMP_NUM_THREADS","2")
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); import frame as F, numpy as np
from math import *
sys.path.append(os.path.join(F.ROOT,"v2")); import flat as FT; L=F.L; W=os.path.join(F.W,"box"); os.makedirs(W,exist_ok=True)
DEEP=3.                                                   # the middle surface lies this far under the skin
N=160; ZS=np.linspace(92.,500.,103); TT=2*pi*np.arange(N)/N      # corner and middle nodes round the leg and up it
def surf(t,z):
    c,a,b=L.env(z); a-=DEEP; b-=DEEP; ct,st=cos(t),sin(t); return np.array([c+a*copysign(abs(ct)**(2/L.P),ct),b*copysign(abs(st)**(2/L.P),st),z])
# a zone rule gives (thickness mm, E MPa, density g/mm3) for a place, or None for an opening
AL=(71000.,2.8e-3); CF=(45000.,1.55e-3); AT=(114000.,4.43e-3); ST=(200000.,7.85e-3)
def frame_now(x,y,z,fr):                                    # today's side frames: 6.6 thick at the rims, pockets between them smeared to 4
    x0,x1=fr
    if not x0<=x<=x1: return None
    if z<115 or z>484: return (8.,*AL)
    return (6.6 if min(x-x0,x1-x)<9 else 4.,*AL)
def build(rule,bars):
    P=np.array([surf(t,z) for z in ZS for t in TT]); idx=lambda i,j:j*N+i%N; El=[]; Th=[]; ex=[tuple(FT.fx(float(np.clip(z,104,484)),s) for s in(-1,1)) for z in ZS]
    for j in range(0,len(ZS)-2,2):
        for i in range(0,N,2):
            x,y,z=P[idx(i+1,j+1)]; fr=ex[j+1]
            if z<112: fr=(max(fr[0],-19),min(fr[1],19))
            if z>484: fr=(max(fr[0],-24),min(fr[1],24))
            h=rule(x,abs(y),z,fr)
            if h: El.append([idx(i,j),idx(i+2,j),idx(i+2,j+2),idx(i,j+2),idx(i+1,j),idx(i+2,j+1),idx(i+1,j+2),idx(i,j+1)]); Th.append(h)
    El=np.array(El); B=[]; cor=np.unique(El[:,:4])
    for x,z,w,hh,E,rho in bars:                             # cross bars between mirrored nodes
        k=min((q for q in cor if P[q][1]>3),key=lambda q:hypot(P[q][0]-x,P[q][2]-z)); m=min((q for q in cor if P[q][1]<0),key=lambda q:np.linalg.norm(P[q]*[1,-1,1]-P[k])); B.append((k,m,w,hh,E,rho))
    return P,El,Th,B
def rig(P,K,u): X=P[K]; r=X-X.mean(0); A=np.zeros((3*len(K),6)); A[0::3,0]=A[1::3,1]=A[2::3,2]=1; A[0::3,4]=r[:,2]; A[0::3,5]=-r[:,1]; A[1::3,3]=-r[:,2]; A[1::3,5]=r[:,0]; A[2::3,3]=r[:,1]; A[2::3,4]=-r[:,0]; return np.linalg.lstsq(A,u[K].ravel(),rcond=None)[0]
def solve(name,rule,bars):
    P,El,Th,B=build(rule,bars); used=np.unique(El); g=0.; job=f"{W}/{name}"; C={k:v for k,v in F.cases().items() if "kneel" not in v}
    with open(job+".inp","w") as o:
        o.write("*NODE,NSET=ALL\n"); [o.write(f"{i+1},{P[i][0]:.5f},{P[i][1]:.5f},{P[i][2]:.5f}\n") for i in used]; [o.write("%d,%.5f,%.5f,%.5f\n"%(len(P)+1+a,*((P[b[0]]+P[b[1]])/2))) for a,b in enumerate(B)]; nx=len(P)+1; q=1; T={}
        for e,h in zip(El,Th): T.setdefault(h,[]).append(e); g+=np.linalg.norm(np.cross(P[e[2]]-P[e[0]],P[e[3]]-P[e[1]]))/2*h[0]*h[2]
        for a,(h,es) in enumerate(T.items()):
            o.write(f"*ELEMENT,TYPE=S8R,ELSET=S{a}\n")
            for e in es: o.write(f"{q},"+",".join(str(v+1) for v in e)+"\n"); q+=1
            o.write(f"*MATERIAL,NAME=S{a}\n*ELASTIC\n{h[1]},.32\n*SHELL SECTION,ELSET=S{a},MATERIAL=S{a}\n{h[0]}\n")
        for a,(k,m,w,hh,E,rho) in enumerate(B):
            o.write(f"*ELEMENT,TYPE=B32R,ELSET=B{a}\n{q},{k+1},{nx},{m+1}\n*MATERIAL,NAME=B{a}\n*ELASTIC\n{E},.32\n*BEAM SECTION,ELSET=B{a},MATERIAL=B{a},SECTION=RECT\n{w},{hh}\n1.,0.,0.\n"); q+=1; nx+=1; g+=np.linalg.norm(P[k]-P[m])*w*hh*rho      # w along x, hh along z
        near=lambda p:used[np.argmin(np.linalg.norm(P[used]-p,axis=1))]+1; a,b,c=near([-25,42,440]),near([-25,42,200]),near([-25,-42,440]); o.write(f"*BOUNDARY\n{a},1,3\n{b},1,2\n{c},1,1\n")
        for n,cs in C.items():
            Fo=np.zeros((len(P),3))
            for wh,f in F.wrench(cs):
                p=np.array(F.POINT(*wh),float); w,s=wh; r=dict(knee=17.,ankle=12.,ktrun=12.,atrun=10.).get(w,9.)
                K=np.array([u for u in used if (abs(P[u][2]-p[2])<7 and abs(P[u][0]-(p[0] if w=="bridge" else 21.))<9 if s==0 else P[u][1]*s>0 and hypot(P[u][0]-p[0],P[u][2]-p[2])<r)])      # a push on a bridge or arch is handed to both frames where it stands
                X=P[K]; ce=X.mean(0); R=X-ce; M=np.cross(p-ce,f); I=(R**2).sum()*np.eye(3)-R.T@R; Fo[K]+=f/len(K)+np.cross(np.linalg.solve(I,M),R)
            o.write("*STEP\n*STATIC\n*CLOAD,OP=NEW\n"); [o.write(f"{u+1},{d+1},{Fo[u][d]:.6g}\n") for u in np.nonzero(np.abs(Fo).sum(1))[0] for d in range(3)]; o.write("*NODE PRINT,NSET=ALL\nU\n*END STEP\n")
    r=subprocess.run(["ccx","-i",name],cwd=W,capture_output=True,text=True); assert "Job finished" in r.stdout,r.stdout[-900:]
    U=[]
    for l in open(job+".dat"):
        q=l.split()
        if l.lstrip().startswith("displacements"): U.append(np.zeros((nx+1,3)))
        elif len(q)==4 and int(q[0])<nx: U[-1][int(q[0])-1]=[float(v) for v in q[1:]]
    for e in("dat","frd","cvg","sta","12d"):
        if os.path.exists(f"{job}.{e}"): os.remove(f"{job}.{e}")
    out=dict(grams=round(g),cases={}); side=lambda f:[np.array([v for v in used if P[v][1]*s>0 and f(P[v])]) for s in(1,-1)]
    for n,u in zip(C,U):
        m={}
        for b,(cx,cz,r) in dict(knee=(0,492,17.),ktrun=(-30,308,12.),atrun=(-20,198,10.)).items():
            Kl,Kr=side(lambda p:hypot(p[0]-cx,p[2]-cz)<r); a,e=rig(P,Kl,u),rig(P,Kr,u); w=a-e; yy=P[Kl][:,1].mean()-P[Kr][:,1].mean(); m[b]=round(degrees(max(hypot(q[3]-w[2]/yy,q[5]+w[0]/yy) for q in(a,e))),2)
        lo=[u[k].mean(0) for k in side(lambda p:p[2]<104)]; hi=[u[k].mean(0) for k in side(lambda p:p[2]>484)]; m["turn"]=round(degrees((lo[1]-lo[0])[0]/50-(hi[1]-hi[0])[0]/84),2); out["cases"][n]=m
    return out
bar=lambda x,z,w,h,m=AL:(x,z,w,h,*m)
LOW=[bar(x,163,8.,13.,AT) for x in(-11,0,11)]; NOW=LOW+[bar(-40,150,5,15.),bar(-45,357,8,18.),bar(12,284,6,12.),bar(16,430,6,12.),bar(20,466,8,8.),bar(20,476,8,8.)]; ARCH=NOW[:-2]+[bar(x,z,8.,6.) for x in(12,20,28) for z in(466,472,478)]
def walls(front,rear,tf=2.,tr=2.,base=frame_now,mat=AL):
    """side frames plus a front wall and a rear wall where these say it stands"""
    def f(x,y,z,fr):
        h=base(x,y,z,fr)
        if h: return h
        if x>fr[1] and front(y,z): return (tf,*mat)
        if x<fr[0] and rear(y,z): return (tr,*mat)
    return f
no=lambda *a:False; REAR=lambda y,z:145<z<424; SHIN=lambda y,z:172<z<284
SHAPES={"now":(frame_now,NOW),"arch":(frame_now,ARCH),"rear":(walls(no,REAR),NOW),"shin":(walls(SHIN,no),NOW),"both":(walls(SHIN,REAR),NOW),"both+arch":(walls(SHIN,REAR),ARCH),"limit: battery bay shut too":(walls(lambda y,z:172<z<436,REAR),ARCH)}
VENT=lambda y,z:REAR(y,z) and not (16<y and (172<z<192 or 200<z<220 or 228<z<244)); PLATE=lambda y,z:172<z<272      # the warm air's six windows beside the frames; the front wall only as high as the boards' plate
def light(x,y,z,fr):
    h=frame_now(x,y,z,fr); return h and ((3.2 if h[0]==4. else h[0]),*h[1:])
def carbon(rule_front,rule_rear,tf,tr):
    f=walls(rule_front,no,tf=tf)
    def g(x,y,z,fr): h=f(x,y,z,fr); return h or ((tr,*CF) if x<fr[0] and rule_rear(y,z) else None)
    return g
SHAPES.update({"al vents":(walls(PLATE,VENT),ARCH),"carbon vents":(carbon(PLATE,VENT,2.,2.5),ARCH),"al vents light":(walls(PLATE,VENT,base=light),ARCH),"vents no front":(walls(no,VENT),ARCH)})
if __name__=="__main__":
    for n in sys.argv[1:] or SHAPES:
        q=solve("x"+str(os.getpid()),*SHAPES[n]); print(f"{n}: {q['grams']} g",flush=True); [print(f"    {k[:24]:24} knee {m['knee']:5} ktrun {m['ktrun']:5} atrun {m['atrun']:5} deg, turn {m['turn']}",flush=True) for k,m in q["cases"].items() if not k.startswith(("step","front stop","dead"))]
