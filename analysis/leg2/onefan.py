"""One of the two fans dead: how much air still comes in, and what a flap behind each fan is worth.
python onefan.py            onefan.json, a minute
python onefan.py --check    the loop's pressures close, the stored file
Both fans breathe from the common upper hollow; each blows behind its own guard; both guards end in the lower hollow. So the live fan's air can run back up the dead side's guard and through the dead fan.
Resistances: boards' owner's hand sum, onelayout.json, each carried to other flows by the power its own table shows. Dead fan: an open hole of 4 cm2 (40 mm frame less hub and blades: assumed), 2.5 velocity heads; with a light flap: 0.2 cm2 of leak (assumed). Live fan at full speed, quoted curve and x 0.7. What the leg then carries: margins.row, all the net air behind one guard, the other taken as still. Computed, nothing built."""
import sys,json
import numpy as np
import leg
from leg import HERE
T={float(k.split()[0]):v for k,v in json.load(open(HERE+"/onelayout.json")).items() if isinstance(v,dict) and "Pa" in v and "fan_full_speed_Pa" in v}; Q_=sorted(T); RHO=1.13
UP=("filter_assumed","inlet_4cm2","ribs","under_the_pack_4cm2","past_the_cans"); SIDE=tuple(n for n in("collars","inside_frame_to_rim","guard_duct","way_back_in") if n in T[Q_[0]]["Pa"])
assert set(T[Q_[0]]["Pa"])<=set(UP)|set(SIDE)|{"exits"},"the air layout has a part this file does not count"
def law(names):
    """Pa = a Q^n through the summed table, by least squares on logs; Q in all"""
    y=[sum(T[q]["Pa"][n] for n in names) for q in Q_]; n,a=np.polyfit(np.log(Q_),np.log(y),1); return lambda q:float(np.exp(a)*max(q,0.)**n)
up,exit_,side2=law(UP),law(("exits",)),law(SIDE); side=lambda q:side2(2*q)          # the table has half the air on each side
def curve(i):
    """one fan at full speed: the table is for two side by side"""
    y=[next(v for k,v in T[q]["fan_full_speed_Pa"].items() if k.startswith("15 deep"))[i] for q in Q_]; b,a=np.polyfit(np.array(Q_)/2,y,1); return lambda q:a+b*q
hole=lambda q,cm2:2.5*.5*RHO*(q*1e-3/(cm2*1e-4))**2
def zero(f,a,b):
    for _ in range(60): m=(a+b)/2; a,b=(m,b) if f(m)>0 else (a,m)
    return (a+b)/2
def loop(fan,cm2):
    """live fan's flow, what runs back, what comes in from outside [l/s]"""
    back=lambda net:zero(lambda q:up(net)+exit_(net)-side(q)-hole(q,cm2),0.,3.)
    net=zero(lambda n:fan(n+back(n))-side(n+back(n))-up(n)-exit_(n),0.,3.); q=back(net); return dict(live_fan_l_s=net+q,back_l_s=q,net_l_s=net,left_over_Pa=fan(net+q)-side(net+q)-up(net)-exit_(net))
def both(fan): return zero(lambda n:fan(n/2)-side(n/2)-up(n)-exit_(n),0.,4.)
REAR=1.59                                                                               # cm2 a side round the frame's rear edge, as onelayout.json counts it
def net(fan_x,filter_x,duct_x,rear=1.6):
    """both fans at full speed: l/s, and the watts the air itself takes. fan_x times the quoted curve, filter_x times a clean filter, duct_x times all the rest of the way; rear: cm2 a side round the frame's rear edge, measured 1.5 to 1.6"""
    f=curve(0); cl=law(("filter_assumed",)); rest=law(UP[1:]); sd=law(tuple(n for n in SIDE if n!="inside_frame_to_rim")); rm=law(("inside_frame_to_rim",)); k=(REAR/rear)**2; q=zero(lambda n:fan_x*f(n/2)-duct_x*(sd(n)+k*rm(n)+rest(n)+exit_(n))-filter_x*cl(n),0.,4.); return q
def net_open(fan_x,filter_x,duct_x,rear=1.6):
    """the same with the back of the knee open, as in 6a0df59: the fans no longer draw through inlet, filter, plate and pack, only blow down the guards and out"""
    f=curve(0); sd=law(tuple(n for n in SIDE if n!="inside_frame_to_rim")); rm=law(("inside_frame_to_rim",)); k=(REAR/rear)**2; return zero(lambda n:fan_x*f(n/2)-duct_x*(sd(n)+k*rm(n)+exit_(n)),0.,6.)
def main():
    import margins as M
    M.H.shape(); o=dict(made_from=leg.fingerprint(),kind="computed",ways={})
    for f,i in(("quoted fan",0),("fan x 0.7",1)):
        fan=curve(i); o["ways"][f+", both run"]=dict(net_l_s=round(both(fan),2))
        for h,a in(("dead fan an open hole",4.),("light flap",.2)):
            r=loop(fan,a); s=dict(plate=True,one_side=True); q=r["net_l_s"]; o["ways"][f"{f}, {h}"]=dict({k:round(v,3) for k,v in r.items()},heaviest_kg={n:[M.kg(q=q,x=x,push=p,shape=s)["kg"] for p in M.D.PUSH] for n,x in(("middle",None),("unlucky films",M.FILMS))})
    return o
def check():
    F=json.load(open(HERE+"/onefan.json")); bad=[]
    for ok,x in((F["made_from"]==leg.fingerprint(),"onefan.json is from the solids as they are now"),(all(abs(loop(curve(i),a)["left_over_Pa"])<.5 for i in(0,1) for a in(4.,.2)),"pressures close round the loop"),(abs(loop(curve(1),4.)["net_l_s"]-F["ways"]["fan x 0.7, dead fan an open hole"]["net_l_s"])<.01,"net flow as stored")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    print("Pa at 1.0 l/s: up",round(up(1.),1),"a side",round(side(.5),1),"exit",round(exit_(1.),1)); o=main(); json.dump(o,open(HERE+"/onefan.json","w"),indent=1,default=float); [print(k,v) for k,v in o["ways"].items()]
