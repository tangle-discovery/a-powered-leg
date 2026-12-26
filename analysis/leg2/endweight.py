"""Weight hung on the end of the leg: a thicker sole, a boot over the foot, the spare pack in a pocket. What it does to the swinging leg, to the heaviest wearer and to the battery. Last, what the rubbing lips on the push tubes cost, reckoned the same way.
python endweight.py            endweight.json, some two minutes
python endweight.py --check    the bare leg again
The walk of 29 able-bodied people (analysis/gait/model.py) with the leg's own masses in place of their shank and foot: mass.json, foot group and all that swings with the shin, the knee drive hung on it counted at the shin. Added weight sits at the foot. The moments at knee and ankle are summed anew, then the heat as in margins.py, middle case, trousers, 30 C, fans at full, 80 kg for the battery. Same motion with more weight: assumed. Computed, nothing built.
Grams from the foot's owner: own thick sole 310 (rubber 87, foam 177 at an assumed 0.40 g/cm3, plate, bar and screws 45); safety shoe 700 to 850 by makers' sheets seen in a search and not opened, wedge insole 75. In each the sole of 9 mm comes off. Floor 23 mm lower, same stride and same ground force: assumed."""
import sys,json,os
import numpy as np
import leg,drive as D,evening as V,heat as H,carries as B,margins as M,minutes as Q
from leg import HERE,ROOT
sys.path.insert(0,ROOT+"/analysis/gait"); import model
OLD=("foot/outsole_heel","foot/midsole_heel","foot/outsole_front","foot/midsole_front")                    # the sole of 9 mm as in 6a0df59: comes off in every other case
SOLES={"own thick sole, 32 mm":(310.,55.,-8.),"low safety shoe with wedge insole":(840.,50.,0.),"the same, shoe at its lightest":(775.,50.,0.),"the same, shoe at its heaviest":(925.,50.,0.)}          # grams, x and z of the centre: the foot's owner, nothing weighed
BASE=dict(V.CASES["level_1.25"])
def segments():
    m=json.load(open(HERE+"/mass.json")); f=m["groups"]["foot"]["g"]/1000; b=m["swinging_below_knee"]; I=b["about_knee_axis_kgm2"]; k=b["g"]/1000-f; foot_=json.load(open(ROOT+"/analysis/gait/gait.json"))["prosthesis_assumed"]; return dict(foot_,m_foot=f,m_shank=k),I
def case(add,kg=80.):
    """the level stride with our masses and `add` grams at the foot, moments per kg of wearer"""
    s,_=segments(); r=model.gait(kg,1.25,"level",prosthesis=dict(s,m_foot=s["m_foot"]+add/1000)); q=lambda k:np.asarray(r[k],float); K=[k for k in r if "knee" in k and "Nm" in k][0]; A=[k for k in r if "ankle" in k and "Nm" in k][0]; HI=[k for k in r if "hip" in k and "Nm" in k][0]; n=1. if "per_kg" in K else kg; return dict(BASE,mknee=q(K)/n,mankle=q(A)/n),q(HI)/n
def one(add):
    c,hip=case(add); s=slice(62,101); o=dict(added_g=round(add),knee_in_swing_Nm_at_80_kg=round(80*float(np.abs(c["mknee"][s]).max()),1),hip_in_swing_Nm_at_80_kg=round(80*float(np.abs(hip[s]).max()),1)); keep=V.CASES["level_1.25"]; V.CASES["level_1.25"]=c; H._Q.clear(); H._S.clear()
    try:
        o["heaviest_kg"]={str(p):M.kg(x=B.MID,push=p)["kg"] for p in(1.2,1.51)}
        with B.moved(B.MID): o["battery_min_80_kg"]={str(p):round(Q.battery(Q.case(p),80,.9)["min"]) for p in(1.2,1.51)}
    finally: V.CASES["level_1.25"]=keep; H._Q.clear(); H._S.clear()
    return o
def lips():
    """the lips on the push tubes, seals.py: newtons along each tube turned into torque at the motor, 4 mm of lead, added to the still drag. Middle: root of low times high"""
    q=json.load(open(HERE+"/seals.json")); o={}; A=D.A; lead=.004/2/np.pi
    lo,hi=(float(np.mean([q[j+"_along_tube_N"][i] for j in("knee","ankle")])) for i in(0,1))
    for n,N in(("no lips",0.),("greased",lo),("middle",(lo*hi)**.5),("dry",hi)):
        x=dict(B.MID,drag_still=1+N*lead/(A["T_pre"]+A["T_h"])); H._Q.clear()
        with B.moved(x): b={str(p):round(Q.battery(Q.case(p),80,.9)["min"]) for p in(1.2,1.51)}
        o[n]=dict(N_along_each_tube=round(N,1),still_drag_times=round(x["drag_still"],2),heaviest_kg={str(p):M.kg(x=x,push=p)["kg"] for p in(1.2,1.51)},battery_min_80_kg=b)
    return o
def main():
    H.shape(); s,I=segments(); o=dict(made_from=leg.fingerprint(),kind="computed",masses_kg={k:round(float(v),3) for k,v in s.items()},below_knee_about_knee_axis_kgm2=I,rows={})
    K=json.load(open(HERE+"/mass.json"))["kinds"]; have=[k for k in OLD if k in K]; assert len(have)==4,"the sole of 9 mm is no longer in the solids: count anew"; off=sum(K[k]["g"] for k in have); o["old_sole_g"]=round(off); o["rows"]["as drawn, sole 9 mm"]=dict(one(0.),about_knee_axis_more_pct=0)
    for k,(g,x,z) in SOLES.items(): o["rows"][k]=dict(one(g-off),about_knee_axis_more_pct=round(100*(g*(x*x+(500-z)**2)-off*(55**2+490**2))/1e9/I))
    P=json.load(open(HERE+"/mass.json"))["modules"]["battery"]["g"]; o["lips_on_the_push_tubes"]=lips(); o["spare_pack"]=dict(g=round(P),note="carried in a bag or pocket, not on the leg: it adds to the wearer's load like any 0.6 kg, not to the swing"); return o
def check():
    F=json.load(open(HERE+"/endweight.json")); H.shape(); a=one(0.); s=F["rows"]["as drawn, sole 9 mm"]; r=[(F["made_from"]==leg.fingerprint(),"endweight.json is from the solids as they are now"),(abs(a["heaviest_kg"]["1.2"]-s["heaviest_kg"]["1.2"])<=1,f"bare leg: {a['heaviest_kg']} as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/endweight.json","w"),indent=1,default=float); print({k:v for k,v in o.items() if k!="rows"}); [print(k,v) for k,v in o["rows"].items()]
