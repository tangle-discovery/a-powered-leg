"""Where kilograms can still be won, one change at a time: at 1.51 Nm/kg the ankle motor's heat, at 1.2 the air for the guards and the boards' margin.
python gains.py            gains.json, about three minutes on 4 processes
python gains.py --check    one case again
Base: spot.py's shut case with the corrected ankle can, 7075 frame, ordinary grease, brake 3.8 W, boards 3.6 W, right side, an hour level, room 30 C, trousers, every assumed number at its middle; kilograms are for comparing, not to quote. Mean of the knee can cooled as in the old sum and not cooled at all. Also whether the push is met at 10 % charge, 80 kg. Which changes their owners allow is said in ALLOWED, not here in the sum. Computed, nothing built."""
import sys,json,contextlib,multiprocessing as mp
import numpy as np
import leg,heat as H,drive as D,evening as V,spot as S
from leg import HERE
F=S.F; B=S.B; par_=D.params; STG=1.45
ALLOWED={"ankle spring: same discs, 2 degrees earlier":"ankle's owner: possible, not drawn; 0 g; sleeve and seat +0.6 mm; life 3.2 to 6.6 years, 1.2 for the busiest user; toe tip 6 mm lower or the motor holds in swing","ankle spring: 15 % stronger":"ankle's owner: possible, not drawn; discs 2.1 mm thick, a special size; +11 g, stack +1.9 mm; life 4.7 to 9.5 years, 1.7 busiest; more heat on stairs","ankle spring: 12 Nm + 7 Nm a degree from -4":"ankle's owner: ruled out, no disc tried lasts; shown for scale","ankle winding: 10 % less resistance":"drives' owner: no such winding known; for scale","ankle: thrust disc out to 13 mm":"drives' owner yes, frame's owner possible, strength open, about 0.7 g a side; gains nothing","both drives: casting resin 2 W/mK":"drives' owner: a wish, no sheet known","lead 3 or 3.6 mm, crank 48 or 50 mm":"not counted: lead 3 ruled out, no 3.6 known, crank not drawn (drives' owner)"}   # what the owners answered, 24 Dec
KG={1.2:(72,76,79,81,83,85,87,89,92,96),1.51:(56,60,63,65,67,69,71,73,76,80,85)}
CH={"base":{},
"ankle spring: same discs, 2 degrees earlier":dict(spring=2.),"ankle spring: 15 % stronger":dict(springx=1.15),"ankle spring: 12 Nm + 7 Nm a degree from -4":dict(curve=(-4.,12.,7.)),
"ankle winding: 10 % less resistance":dict(R=.9),"push a tenth smaller (wearer's setting)":dict(push=.9),
"ankle: thrust disc out to 13 mm":dict(disc=13.),"both drives: heat grease 1 W/mK":dict(grease="heat grease"),"both drives: casting resin 2 W/mK":dict(resin=2.),
"ankle can: 30 % more from the air":dict(G=1.3),"ankle and knee: speed drag at 0.6 of what we count":dict(ce=.6),
"guards: 20 % of the air led past the plate":dict(past=.2),"inlet 3 K over the room, not 5":dict(x=dict(inlet_x=.6)),"fans: 20 % more air":dict(flow=1.2),"frame bright outside (0.2)":dict(bright=.2),
"boards: 20 % less loss than counted":dict(x=dict(stage_losses=.8)),"boards: maker's published fit":dict(x=dict(stage_losses=1/STG)),"boards: 25 % better way to the plate":dict(x=dict(board_K_W=.75)),"boards: margin 4 K, not 7":dict(margin=4.),
"20 % air past the plate + 25 % better way":dict(past=.2,x=dict(board_K_W=.75)),
"brakes: 1 W less":dict(brake=1.),
"spring 2 degrees earlier + 20 % more air":dict(spring=2.,flow=1.2),"spring 2 degrees earlier + inlet 3 K + maker's fit":dict(spring=2.,x=dict(inlet_x=.6,stage_losses=1/STG)),"frame bright outside + maker's fit":dict(bright=.2,x=dict(stage_losses=1/STG)),"spring 2 degrees earlier + frame bright outside + maker's fit":dict(spring=2.,bright=.2,x=dict(stage_losses=1/STG)),"spring 15 % stronger + inlet 3 K + maker's fit":dict(springx=1.15,x=dict(inlet_x=.6,stage_losses=1/STG))}
@contextlib.contextmanager
def change(c):
    b0=dict(D.BASE["ankle"]); ce=D.A["c_e"]; m0=H.BOARD["margin_K"]; r0=dict(S.AIR["shut, corrected"]); ring=dict(F.RING); jt=dict(F.JT); sp=F.SP["al",0.]; fo=H.FLOW["frame_out"]
    lv=V.CASES["level_1.25"]; br=S.BRAKE[0]
    def par(j,m,Tw,st=None,g=None,free_torque=False):
        a=par_(j,m,Tw,st,g,free_torque)
        if j=="ankle": a[4]*=c.get("R",1.)
        return a
    try:
        V.CASES["level_1.25"]=dict(lv,mankle=np.asarray(lv["mankle"])*c.get("push",1.)); S.BRAKE[0]=br-c.get("brake",0.); D.params=par; b=D.BASE["ankle"]
        if "spring" in c: x,y=b["parallel_curve"]; b["parallel_curve"]=[[v-c["spring"] for v in x],list(y)]
        if "springx" in c: x,y=b["parallel_curve"]; b["parallel_curve"]=[list(x),[v*c["springx"] for v in y]]
        if "curve" in c: a0,p0,k0=c["curve"]; x=[a0+i for i in range(25)]; b["parallel_curve"]=[x,[p0+k0*(v-a0) for v in x]]
        D.A["c_e"]=ce*c.get("ce",1.); H.BOARD["margin_K"]=c.get("margin",m0); A=S.AIR["shut, corrected"]; A["G"]=r0["G"]*c.get("G",1.); A["total"]=r0["total"]*c.get("flow",1.); A["past_plate"]=c.get("past",0.); H.FLOW["frame_out"]=c.get("bright",fo); S.XTRA.update(c.get("x",{})); S.GREASE[0]=c.get("grease","ordinary")
        if "disc" in c: F.RING["ankle"]=(7.,c["disc"]); F.JT["ordinary"]=dict(F.JT["ordinary"],ankle=F.joint("ankle",.15,1e-4,dict(knee=.27,ankle=.11))); F.SP["al",0.]=F.spread("al",0.)
        if "resin" in c: s=H.shape(); S.WAY.update({(j+"_winding",j+"_housing"):(1,1/H.potted(c["resin"])[j]-1/s["R_winding_"+j]) for j in("knee","ankle")})
        H._Q.clear(); yield
    finally:
        V.CASES["level_1.25"]=lv; S.BRAKE[0]=br; D.params=par_; D.BASE["ankle"].clear(); D.BASE["ankle"].update(b0); D.A["c_e"]=ce; H.BOARD["margin_K"]=m0; S.AIR["shut, corrected"].clear(); S.AIR["shut, corrected"].update(r0); H.FLOW["frame_out"]=fo; S.XTRA.clear(); S.WAY.clear(); S.GREASE[0]="ordinary"; H._Q.clear(); F.RING.clear(); F.RING.update(ring); F.JT.clear(); F.JT.update(jt); F.SP["al",0.]=sp
def cross(q,a=None):
    y=[max(l.values()) if a is None else l[a] for _,l in q]; k=next((k for k in range(len(y)) if y[k]>=0),None); return float(q[-1][0]) if k is None else float(q[0][0]) if k==0 else round(q[k-1][0]-(q[k][0]-q[k-1][0])*y[k-1]/(y[k]-y[k-1]),1)
def one(j):
    n,p,knee=j; c=CH[n]; q=[]
    with change(c):
        for m in KG[p]:
            L=S.loads((m,knee,p,.42,"7075 as now","shut, corrected")); s=S.solve(L,dict(e_all=c["bright"]) if "bright" in c else {}); q.append((m,{**L["limits"],"guard":max(s["knee"]["face"],s["ankle"]["face"],s["elsewhere"])-60}))
    return j,dict(kg=cross(q),each={a:cross(q,a) for a in q[0][1]},range_tried=[KG[p][0],KG[p][-1]])
def power(n):
    """80 kg: ankle copper at a 100 C winding, battery watts, stairs too, and the worst shortfall of the push at 10 % charge"""
    with change(CH[n]):
        o={}
        for p in(1.2,1.51,"stairs"):
            c=D.cases()["stair_up"] if p=="stairs" else V.CASES["level_1.25"]; c=c if p=="stairs" else dict(c,mankle=np.asarray(c["mankle"])*p/D.PUSH[0]); z=D.run(c,80,60.,90.,100.,V.STAR); g=D.gap(D.run(c,80,10.,90.,100.,V.STAR),"ankle"); o[str(p)]=dict(ankle_copper_W=round(D.mean(z["ankle"]["Pcu"]),1),battery_W=round(D.mean(z["knee"]["Pe"])+D.mean(z["ankle"]["Pe"]),1),at_10_pct_short_Nm=round(float(g["short_Nm"]),1),short_ms=round(g["short_ms"]))
    return n,o
def main():
    F.ready(); r={n:{} for n in CH}
    with mp.get_context("fork").Pool(4) as P:
        for (n,p,k),x in P.imap(one,[(n,p,k) for n in CH for p in(1.2,1.51) for k in(1.,0.)],1): r[n].setdefault(str(p),{})["knee can as today" if k else "knee can without air"]=x
        for n,x in P.imap(power,list(CH),1): r[n]["power_80_kg"]=x
    b=r["base"]
    for n in r:
        for p in("1.2","1.51"): r[n][p]["gain_kg"]=round(sum(r[n][p][k]["kg"]-b[p][k]["kg"] for k in("knee can as today","knee can without air"))/2,1)
    return dict(made_from=leg.fingerprint(),kind="computed",owners_say=ALLOWED,rows=r)
def check():
    X=json.load(open(HERE+"/gains.json")); F.ready(); n="ankle spring: 15 % stronger"; a=one((n,1.51,1.))[1]["kg"]; b=X["rows"][n]["1.51"]["knee can as today"]["kg"]; r=[(X["made_from"]==leg.fingerprint(),"gains.json is from the solids as they are now"),(abs(a-b)<.5,f"{n}: {a} kg as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/gains.json","w"),indent=1,default=float)
    for n,x in o["rows"].items():
        e=lambda p:" ".join(f"{k[:7]}:{v}" for k,v in x[p]["knee can without air"]["each"].items() if k in("winding","board","pack","guard","cover")); w=x["power_80_kg"]; print(f"{n:52s} {x['1.2']['gain_kg']:+} {x['1.51']['gain_kg']:+} | {x['1.2']['knee can as today']['kg']}/{x['1.2']['knee can without air']['kg']} {x['1.51']['knee can as today']['kg']}/{x['1.51']['knee can without air']['kg']} | {e('1.2')} | {e('1.51')} | "+" ; ".join(f"{p} {list(v.values())}" for p,v in w.items()))
