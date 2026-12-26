"""The leg as drawn in 6a0df59: the space behind the knee is open (38 cm2 against 3.8 at the inlet, the air's owner), so the fans draw room air there and next to none past the drive stages' plate. Heaviest wearer for an hour, and minutes until the first limit.
python open_back.py            open_back.json (FARM_CPUS sets the processes)
python open_back.py --check    one case again; the air's heat adds up
Taken: no air over the plate, the knee can or the frames' inner faces (0.05 W/K at the plate, as with a dead fan: assumed); the guards are swept by air as warm as at the inlet, 5 K over the room under trousers, assumed; the fans' flow from the same curve without the way in front of them. All else and its draws as in carries.py and minutes.py: fans at full, trousers, 30 C. Every other file here has that space closed by a soft gaiter, drawn since c4c4d9f, its leak not yet measured. Computed, nothing built."""
import sys,json,os
import multiprocessing as mp,numpy as np
import leg,motor as M,evening as V,drive as D,heat as H,onefan as N1,carries as B,minutes as Q
from leg import HERE
N=160; KG=(60,70,80,90,100)
def set_open(): N1.net=N1.net_open; B.ARR[B.BEST]=dict(B.ARR[B.BEST],shape=dict(B.ARR[B.BEST]["shape"],open_back=True))
def one(a):
    assert not any(H.EXTRA.values()) and B.ARR[B.BEST]["shape"].get("open_back"); kg,p,x=a
    if kg is None: r=B.one(("draw",(0,B.BEST,30,True,p),x))[2]; return dict(v=r["kg"],bites=r["bites"])
    r=Q.one((kg,30,True,p,x,False)); return dict(v=r["min"],bites=r["bites"])
def ways():
    a=B.ARR[B.BEST]; f={k:v for k,v in a["shape"].items() if k!="open_back"}; return dict(good=B.opt(dict(a,shape=f)),none=B.opt(dict(a,shape=dict(f,open_back=True))))
def start(kg,p,how,W):
    """lumps at the moment the air stops: an hour of standing without air (the leg as drawn), a leg that stood in good air, one that has walked an hour in good air; and what the boards read then"""
    with B.W.at(W["none" if how=="stood an hour without air" else "good"],30,True):
        T,_=H.stand(np.full(H.NL,30.),60); w=W["good"]; r={j:B.W.reads(w,j,D.stage()["P_idle"],T) for j in("knee","ankle")}
        if how==HOW[2]: T,r,*_=B.W.go(w,Q.case(p),kg,60,60,T,r,dt=20.)                 # with every limit cutting back, as the leg would
        return T,r
HOW=("stood an hour without air","stood an hour in good air","walked an hour in good air")
def from_where():
    """minutes of level walking without air until the first limit, middle case, by what went before"""
    W=ways(); o={}
    with B.moved(Q.MID):
        for how in HOW:
            for kg in(60,80,100):
                for p in D.PUSH:
                    T,_=start(kg,p,how,W)
                    with B.W.at(W["none"],30,True): m,w,_=Q.until(T,W["none"],Q.case(p),kg,60.)
                    o[f"{how}: {kg} kg, {p} Nm/kg"]=dict(min=round(m,1),first=w,plate_C_at_the_start=round(float(T[6])))
    return o
def stairs():
    """climbing without end, 60 % charge: share of the current the stride orders that each limit leaves, and the moments given. Middle case. ordered: H.stage_now"""
    W=ways(); o={}; up=V.CASES["stair_up"]
    with B.moved(Q.MID):
        for kg in(80,100):
            for how in HOW[1:]:
                T0,r0=start(kg,1.2,how,W)
                for air in("good","none"):
                    w=W[air]
                    with B.W.at(w,30,True):
                        r=dict(r0); I=H.stage_now(up,kg); Ip=M.motor(V.STAR)["Ipk"]; T,s=T0,0.; q={}
                        for t in(.25,1.,4.):
                            T,r,lim,z,f=B.W.go(w,up,kg,60,t-s,T,r,v=.5,dt=5.); s=t; q[f"{t:g} min"]={j:dict(share_board_leaves=round(min(1.,lim[j]["board"]*Ip/I[j][1]),2),share_copper_leaves=round(min(1.,lim[j]["copper"]*Ip/I[j][1]),2),share_warm_frame_or_guard_leaves=round(min(1.,lim[j]["touch"]*Ip/I[j][1]),2),board_reads_C=round(float(r[j])),winding_C=round(float(T[0 if j=="knee" else 2])),Nm=V.worst(z,j)["given_there_Nm"],asked=V.worst(z,j)["peak_asked_Nm"]) for j in r}
                    o[f"{kg} kg, {how}, then {'good air' if air=='good' else 'no air'}"]=dict(plate_C_at_the_start=round(float(T0[6])),**q)
    return o
def main():
    H.shape(); set_open(); g=np.random.default_rng(7); X=[dict(x,cap=float(c)) for x,c in zip(B.draws(N),Q.CAP[0]+(Q.CAP[1]-Q.CAP[0])*(g.permutation(N)+g.random(N))/N)]; K=[(k,p) for k in(None,*KG) for p in D.PUSH]; J=[(*k,x) for k in K for x in [Q.MID,*X]]
    o=dict(made_from=leg.fingerprint(),kind="computed",what="as drawn: back of the knee open, no air over the stages' plate, guards swept by room air",draws=N,air_l_s=dict(middle=round(N1.net(.837,2.,1.095),2)),rows={})
    o["by_what_went_before"]=from_where(); o["stairs_without_end"]=stairs()
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",3))) as P: R=P.map(one,J,chunksize=2)
    for i,(kg,p) in enumerate(K):
        r=R[i*(N+1):(i+1)*(N+1)]; v=np.array([q["v"] for q in r[1:]],float); b=[q["bites"] for q in r[1:]]; o["rows"]["heaviest for an hour, "+f"{p} Nm/kg" if kg is None else f"minutes, {kg} kg, {p} Nm/kg"]=dict(middle=round(float(r[0]["v"]),1),ended_by=r[0]["bites"],of_95_in_100=round(float(np.percentile(v,5)),1),sure_between=B.sure(v),first={str(n):b.count(n) for n in sorted(set(b),key=str)})
    return o
def check():
    F=json.load(open(HERE+"/open_back.json")); H.shape(); set_open(); bad=[]; a=one((80,1.2,Q.MID))["v"]
    with B.W.at(B.opt(B.ARR[B.BEST]),30,True): H.FLOW.update(top_cm2=1e-6,cap_cm2=0.); q1,q,inn,_,To,b=H.blown(60.,50.,1.5,lambda x:1e-9,(70.,70.)); got=b["C"]*(To-H.ROOM-H.warm_in())-b["W"]; gave=q+sum(inn)
    for ok,x in((F["made_from"]==leg.fingerprint(),"open_back.json is from the solids as they are now"),(abs(a-F["rows"]["minutes, 80 kg, 1.2 Nm/kg"]["middle"])<=1,f"80 kg: {a:.1f} min as stored"),(abs(got-gave)<.05*gave,f"nothing lost outside: the air behind the guards takes {got:.2f} W, frame and ankle can give {gave:.2f}")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/open_back.json","w"),indent=1,default=float); print(o["air_l_s"]); [print(k,v) for w in("rows","by_what_went_before","stairs_without_end") for k,v in o[w].items()]
