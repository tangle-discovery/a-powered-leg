"""python analysis/leg2/stairs_left.py      climbing straight after an hour's walk: how long the ankle's and the knee's push last, in the sums' own full model (open_back.py, minutes.py)
A minute or two; writes stairs_left.json. Middle case, 30 C, trousers, fans at full, good air, 60 % charge. Computed, nothing built.
ASSUMED: 40 steps are two floors; the published gait takes 1.19 s for two steps, 24 s for 40, a slow climber twice that; the hour's walk at 1.2 Nm/kg."""
import sys,json,os
H_=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H_)
import leg,motor as M,evening as V,heat as H,minutes as Q,open_back as O,carries as B
def climb(kg,how,W,end=300.,dt=5.,rest=0):
    up=V.CASES["stair_up"]; w=W["good"]; T,r=O.start(kg,1.2,how,W); rows=[]
    if rest:
        with B.W.at(w,30,True): T,_=H.stand(T,rest); r={j:B.W.reads(w,j,O.D.stage()["P_idle"],T) for j in r}
    with B.W.at(w,30,True):
        I=H.stage_now(up,kg); Ip=M.motor(V.STAR)["Ipk"]; s=0.
        while s<end:
            T,r,lim,z,f=B.W.go(w,up,kg,60,dt/60,T,r,v=.5,dt=dt); s+=dt; q=dict(s=s)
            for j in r: v=V.worst(z,j); q[j]=dict(Nm=v["given_there_Nm"],asked=v["peak_asked_Nm"],left_by={k:round(min(1.,lim[j][k]*Ip/I[j][1]),2) for k in("board","copper","touch")})
            rows.append(q)
    return rows
def main():
    H.shape(); O.set_open(); W=O.ways(); o=dict(about=__doc__.split("\n")[0],made_from=leg.fingerprint(),rows={})
    with B.moved(Q.MID):
        for how in O.HOW[1:]:
            for kg in(60,70,80,90,100):
                R=climb(kg,how,W,1500. if kg<80 else 300.); d={}
                for j in("ankle","knee"):
                    a=R[0][j]["asked"]; first=next((q["s"] for q in R if min(q[j]["left_by"].values())<1),None); less=next((q["s"] for q in R if q[j]["Nm"]<.95*a),None); low=min(q[j]["Nm"] for q in R); gone=next((q["s"] for q in R if q[j]["Nm"]<=low+.02*a),None) if low<.95*a else None
                    d[j]=dict(asked_Nm=a,limit_first_bites_s=first,moment_under_95pct_s=less,lowest_Nm=low,lowest_from_s=gone,Nm_at={f"{t} s":next(q[j]["Nm"] for q in R if q["s"]==t) for t in(15,30,45,60,90,120,180,240,300)},what=min(R[-1][j]["left_by"],key=R[-1][j]["left_by"].get))
                o["rows"][f"{kg} kg, {how}"]=d; print(kg,how,{j:[d[j][k] for k in('limit_first_bites_s','moment_under_95pct_s','lowest_Nm','lowest_from_s')] for j in d},flush=True)
        o['after_a_rest']={}
        for kg in(80,90,100):
            for rest in(5,10,20):
                R=climb(kg,O.HOW[2],W,rest=rest); o['after_a_rest'][f'{kg} kg, an hour walked, then {rest} min standing']={j:dict(asked_Nm=R[0][j]['asked'],moment_under_95pct_s=next((q['s'] for q in R if q[j]['Nm']<.95*R[0][j]['asked']),None),Nm_at_45_s=R[8][j]['Nm']) for j in('ankle','knee')}; print(kg,rest,o['after_a_rest'][f'{kg} kg, an hour walked, then {rest} min standing'],flush=True)
    return o
if __name__=="__main__": o=main(); json.dump(o,open(H_+"/stairs_left.json","w"),indent=1,default=float)
