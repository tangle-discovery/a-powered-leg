"""Side frames in 7075, thicker 7075, titanium, or titanium below z 300: how warm motors, plate, frame and guard get when the frame spreads heat badly.
python frame_metal.py            frame_metal.json, two minutes on 4 processes
python frame_metal.py --check    one case again
heat.py knows one frame temperature. Here each side frame is a sheet of its true thickness (read off the solid by columns along y, 2 mm grid), heat enters in a ring at each trunnion and leaves evenly over the sheet; that gives how much warmer the trunnion's place is than the frame's mean. An hour level, 1.25 m/s, 1.2 Nm/kg, room 30 C, trousers, middle case, fans at full, all air behind the guards; bright calf wall, titanium pins.
Assumed: conductivities 130 (7075) and 6.7 (Ti-6Al-4V), textbook, from memory; heat capacities likewise; grease 0.22 W/mK middle, 0.15 poor; the outer frame's loss even over the face. Left out: the narrower air way of thicker walls, heat along the crank's side. Computed, nothing built."""
import sys,json,functools,multiprocessing as mp
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
import leg,heat as H,carries as B,calf_cover as K
from leg import HERE
M=K.M; AL,TI=130.,6.7; D=.002
@functools.lru_cache(None)
def sheet():
    """thickness [m] of the left frame seen along y on a grid, and both trunnions' places in it"""
    T=leg.verts("frame","frame_left")[0][leg._mod("frame")[1]["frame_left:f"].astype(int)]
    lo=T.reshape(-1,3).min(0)-2; hi=T.reshape(-1,3).max(0)+2; d=D*1000; nx,nz=int((hi[0]-lo[0])/d),int((hi[2]-lo[2])/d); t=np.zeros((nx,nz)); a=T[:,:,[0,2]]; y=T[:,:,1]
    ar=(a[:,1,0]-a[:,0,0])*(a[:,2,1]-a[:,0,1])-(a[:,2,0]-a[:,0,0])*(a[:,1,1]-a[:,0,1]); off=.3137
    for p,q,s in zip(a[abs(ar)>1e-9],y[abs(ar)>1e-9],ar[abs(ar)>1e-9]):
        i0,i1=np.ceil((p[:,0].min()-lo[0])/d-off),np.floor((p[:,0].max()-lo[0])/d-off); k0,k1=np.ceil((p[:,1].min()-lo[2])/d-off),np.floor((p[:,1].max()-lo[2])/d-off)
        for i in range(int(i0),int(i1)+1):
            for k in range(int(k0),int(k1)+1):
                X,Z=lo[0]+(i+off)*d,lo[2]+(k+off)*d; u=((p[1,0]-X)*(p[2,1]-Z)-(p[2,0]-X)*(p[1,1]-Z))/s; v=((p[2,0]-X)*(p[0,1]-Z)-(p[0,0]-X)*(p[2,1]-Z))/s; w=1-u-v
                if u>=0 and v>=0 and w>=0: t[i,k]+=-np.sign(s)*(u*q[0]+v*q[1]+w*q[2])
    t=np.abs(t)/1000 if t.sum()<0 else np.clip(t,0,None)/1000; c={}
    for j,m in(("knee","kdrive"),("ankle","adrive")): W=leg.verts(m,"trunnion_washer")[0]; c[j]=(float(W[:,0].min()+W[:,0].max())/2,float(W[:,2].min()+W[:,2].max())/2)
    return t,lo,c
RING=dict(knee=(9.75,13.),ankle=(7.,11.))
def spread(kind,plus=0.):
    """K/W: trunnion rings and the frame round them over the sheet's mean, for one watt into one side's ring, [knee, ankle]"""
    t,lo,c=sheet(); on=t>.0008; t=np.where(on,t+plus,0); idx=-np.ones(t.shape,int); idx[on]=np.arange(on.sum()); n=on.sum(); d=D*1000; X=lo[0]+(np.arange(t.shape[0])+.3137)*d; Z=lo[2]+(np.arange(t.shape[1])+.3137)*d; k=np.full(t.shape,AL if kind=="al" else TI)
    if kind=="mixed": k[:,Z>=300]=AL
    I=[];J=[];G=[]; g=.30/n; dia=np.full(n,g); kt=k*t
    for a,b in((np.s_[:-1,:],np.s_[1:,:]),(np.s_[:,:-1],np.s_[:,1:])):
        m=on[a]&on[b]; w=2/(1/kt[a][m]+1/kt[b][m]); p,q=idx[a][m],idx[b][m]; I+=[p,q]; J+=[q,p]; G+=[-w,-w]; np.add.at(dia,p,w); np.add.at(dia,q,w)
    L=splu(coo_matrix((np.r_[np.concatenate(G),dia],(np.r_[np.concatenate(I),np.arange(n)],np.r_[np.concatenate(J),np.arange(n)])),shape=(n,n)).tocsc()); XX,ZZ=np.meshgrid(X,Z,indexing="ij"); r={j:np.hypot(XX-c[j][0],ZZ-c[j][1]) for j in RING}
    ring={j:on&(r[j]>=RING[j][0]-1)&(r[j]<=RING[j][1]+1) for j in RING}; near={j:on&(r[j]>RING[j][1])&(r[j]<=20) for j in RING}; S=np.zeros((2,2)); P=np.zeros((2,2))
    for b,j in enumerate(RING):
        q=np.zeros(n); e=idx[ring[j]]; q[e]=1/len(e); T=L.solve(q); T-=T.mean()
        for a,i in enumerate(RING): S[a,b]=T[idx[ring[i]]].mean(); P[a,b]=T[idx[near[i]]].mean()
    return (S+S.T)/2,P
def joint(j,kg,gap,rim):
    A=np.pi*(RING[j][1]**2-RING[j][0]**2)*1e-6; return 1/(gap/(kg*A)+3e-5/(1.*A)+dict(knee=2.2e-4,ankle=4.2e-4)[j]/(60*A))+rim[j]      # W/K a side: grease, epoxy 0.03 at 1 W/mK, bronze disc; beside it pin and ball ring
MID={j:joint(j,.22,1e-4,dict(knee=.27,ankle=.11)) for j in RING}; POOR={j:joint(j,.15,dict(knee=1.5e-4,ankle=1e-4)[j],dict(knee=0.,ankle=0.)) for j in RING}
OLD=None                                                                               # joints as in the weights quoted today: bushes and discs with a heat grease of 1 W/mK
ST=dict(on=False); base=H.ours
def ours(T,v=0.,trousers=None):
    G=base(T,v,trousers)
    if not ST["on"]: return G
    s=H.shape(); w=H.WHATIF; a=G["frame","room"]; A=H.FILMS["frame"]["area_cm2"]*1e-4; hf=a/A
    for _ in range(30): m=np.sqrt(2*hf/(H.K["al"]*.0065))*.226; hf=a/A*m/np.tanh(m)
    G["frame","room"]=A*hf; keep={}
    for j in RING:
        k=(j+"_housing","frame"); x=w.get(k,(1,0)); hard=1/s["R_trunnions_"+j]*x[0]+x[1]; keep[j]=(hard if ST["joint"] is None else 2*ST["joint"][j]); G[k]-=hard
    Y=np.linalg.inv(ST["S"]/2+np.diag([1/keep[j] for j in RING])); G["knee_housing","frame"]+=Y[0].sum(); G["ankle_housing","frame"]+=Y[1].sum(); G["knee_housing","ankle_housing"]=G.get(("knee_housing","ankle_housing"),0.)-Y[0,1]
    if ST["foil"]:
        for j in RING: G[j+"_housing","calf_shell"]+=ST["foil"]
    q=Y@np.array([T[1]-T[4],T[3]-T[4]]); ours.near=T[4]+ST["P"]/2@q; ours.q=q; ours.plate=float(T[6]); return G
H.ours=ours
def wall(kind,wk):
    """W/K frame's middle to the calf wall's mean, good contact, with the way through the frame to its rear edge"""
    K.KAL=160. if wk=="al" else TI; g=K.joint(3000.); K.KAL=160.; f=lambda k:2*k*.0065*.248/.017; e=f(AL) if kind=="al" else f(TI) if kind=="ti" else .55*f(TI)+.45*f(AL); return 1/(1/g+1/e)
CASE={"7075 as now":("al",0.,"al",0.),"7075, 36 cm3 more a side":("al",1.,"al",0.),"titanium all, rear wall too":("ti",0.,"ti",0.),"titanium below z 300, wall titanium":("mixed",0.,"ti",0.),"titanium below z 300, wall aluminium":("mixed",0.,"al",0.),"titanium, rear wall aluminium":("ti",0.,"al",0.),
 "titanium, wall aluminium, foil 1 W/K a drive to it":("ti",0.,"al",1.),"7075, foil 1 W/K a drive to the wall":("al",0.,"al",1.)}
JT={"new, middle":MID,"new, poor":POOR,"as in today's weights":OLD}
def plus():
    t,_,_=sheet(); return 36e-6/((t>.0008).sum()*D*D)
def put(n,jn):
    kind,p,wk,foil=CASE[n]; S_,P_=SP[kind,p]; ST.update(on=True,S=S_,P=P_,joint=JT[jn],foil=foil); K.put(dict(K.CASE["good joint, bright, washers, pins titanium"],g=wall(kind,wk))); C=H.shape()["C"]; C["frame"]=C0*(1. if kind=="al" else .87 if kind=="ti" else .93)+(194. if p else 0.)
def one(j):
    n,jn,p=j; put(n,jn); q=[]; o={}
    for m in(40,50,60,69,80,90,100):
        r,l=M.row(m,x=B.MID,push=p); l={a:b for a,b in l.items() if a!="shells"}; l["front shells"]=K.ours.shell8-H.MAY["covers"]; l["cover"]=K.ours.cover_C-60.; ra=(r["guard"]-30)/max(r["frame"]-30,1); hot=float(max(ours.near)); l["guard over the hot spot"]=30+ra*(hot-30)-60; q.append((m,l))
        if m in(69,80,100): o[m]=dict(Tw=TW[0],plate=round(ours.plate,1),frame_mean=r["frame"],frame_round_the_trunnions=[round(float(x),1) for x in ours.near],guard_mean=r["guard"],guard_over_the_hot_spot=round(30+ra*(hot-30),1),cover=round(K.ours.cover_C,1),W_into_the_frame=[round(float(x),1) for x in ours.q],broken={a:round(float(b),1) for a,b in l.items() if b>0})
    return j,dict(at=o,heaviest=B.heaviest(q))
TW=[None]; over_=B.over
def over(T,*a,**k): TW[0]=dict(knee_copper=round(float(T[0]),1),ankle_copper=round(float(T[2]),1)); return over_(T,*a,**k)
B.over=over; SP={}; C0=None
def ready():
    global C0
    H.shape(); H.disc_size("ankle"); H.disc_size("knee"); H.drawn_ways(); C0=H.shape()["C"]["frame"]; p=plus()
    for kind,x in(("al",0.),("al",1.),("ti",0.),("mixed",0.)): SP[kind,x]=spread(kind,x*p)
JOBS=[(n,"new, middle",p) for n in CASE for p in(1.2,1.51)]+[(n,"new, poor",1.2) for n in CASE]+[("7075 as now","as in today's weights",p) for p in(1.2,1.51)]
def main():
    ready(); t,_,c=sheet(); r={}
    with mp.get_context("fork").Pool(4) as P:
        for (n,j,p),x in P.imap(one,JOBS): r.setdefault(n,{})[f"trunnions {j}, {p} Nm/kg"]=x
    return dict(made_from=leg.fingerprint(),kind="computed",sheet=dict(cm2=round(float((t>.0008).sum())*D*D*1e4),cm3=round(float(t.sum())*D*D*1e6),mm_mean=round(float(t[t>.0008].mean())*1000,1),trunnions_x_z=c,plus_mm=round(plus()*1000,2)),spreading_K_per_W_a_side={f"{k}{' thicker' if x else ''}":np.round(v[0],2).tolist() for (k,x),v in SP.items()},joint_W_K_a_side=dict(middle=MID,poor=POOR,today_both_sides={j:1/H.shape()["R_trunnions_"+j]+H.discs(j,H.GREASE) for j in RING}),wall_W_K={n:round(wall(CASE[n][0],CASE[n][2]),2) for n in CASE},rows=r)
def check():
    F=json.load(open(HERE+"/frame_metal.json")); ready(); n="titanium all, rear wall too"; a=one((n,"new, middle",1.2))[1]["heaviest"]["kg"]; b=F["rows"][n]["trunnions new, middle, 1.2 Nm/kg"]["heaviest"]["kg"]; r=[(F["made_from"]==leg.fingerprint(),"frame_metal.json is from the solids as they are now"),(abs(a-b)<=1,f"titanium: {a} kg as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/frame_metal.json","w"),indent=1,default=float); [print(k,o[k]) for k in("sheet","spreading_K_per_W_a_side","joint_W_K_a_side","wall_W_K")]
    for n,x in o["rows"].items():
        print("\n"+n)
        for j,y in x.items():
            print("  ",j,y["heaviest"]); [print("     ",m,z) for m,z in y["at"].items()] if j!="trunnions new, middle, 1.51 Nm/kg" else None
