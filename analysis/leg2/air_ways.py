"""Three ways of blowing the leg, pressure added up along the way.   python analysis/leg2/air_ways.py [quick] -> air_ways.json
(a) one 50 x 50 x 20 for everything, ribs behind the field, stages on the same back; (b1) two, each with its own way; (b2) two pulling from one room through flaps; (c) stages in the stream on a finned plate of their own, no ribs on the skin.
Hand formulas: laminar flow in straight ribs with entry length, no solved flow. Blower: straight line between free flow and closed pressure as sellers quote them, x 0.8 as the unlucky side. Filter, inlet, duct and turns assumed. by_pitch: [l/s, W/K as quoted, l/s, W/K x 0.8]. The boards are reckoned with pitch 4 (gaps of 3 mm, dust) and the unlucky blower. Nothing drawn."""
import json,math,sys
from pathlib import Path
from blower import way,flat,GUARD,RHO,MU,CP
import shin_field as S
K,PR=.027,.71; LINE=(5.8*4.719e-4,.636*249.1)
def ribs(Q,w,l,H,p,t=1.):
    """W/K of ribs H deep, t thick, pitch p (mm), over w x l (m), all of Q between them; and their Pa"""
    H,p,t=H/1e3,p/1e3,t/1e3; n=w/p; s=p-t; A=n*s*H; v=Q/A; D=2*s*H/(s+H); Re=RHO*v*D/MU; a=min(s,H)/max(s,H); f=96*(1-1.355*a+1.947*a*a-1.701*a**3+.956*a**4-.254*a**5)/Re if Re<2300 else .316*Re**-.25
    x=l/D/(Re*PR); Nu=((7.541*(1-2.61*a+4.97*a*a-5.119*a**3+2.702*a**4-.548*a**5))**3+(1.615*x**(-1/3))**3)**(1/3); h=Nu*K/D
    m=math.sqrt(2*h/(150*t)); eta=math.tanh(m*H)/(m*H); return h*n*l*(s+2*H*eta),(f*l/D+1.5)*.5*RHO*v*v
def take(Q,ua): c=Q*RHO*CP; return c*(1-math.exp(-ua/c))         # counted from the air that comes in
def base(Q): return 25*Q/.003+1.5*.5*RHO*(Q/6e-4)**2              # clean filter, slot of 6 cm2
def duct(Q): return flat(Q,.010,.040,.10)[0]+3*.5*RHO*(Q/4e-4)**2  # field to calf, 10 x 40, two turns and an end
def solve(pa,k=1.,n=1):
    a,b=0.,n*LINE[0]*math.sqrt(k)
    for _ in range(60): m=(a+b)/2; a,b=(m,b) if LINE[1]*k*(1-m/(n*LINE[0]*math.sqrt(k)))>pa(m) else (a,m)
    return a
WAY=dict(a=dict(w=.019,l=.125,H=6,both=2),c=dict(w=.060,l=.125,H=9,both=1))   # a: only the strips beside the 46 wide stages are free; c: whole back, stages on the other face
def one(way,p,k,guards,n=1):
    g=WAY[way]; r=lambda Q:ribs(Q/g["both"],g["w"],g["l"],g["H"],p)
    half=lambda Q:GUARD(Q/2) if guards else 0.                      # half behind the guards, the motor cans' half taken as equal in pressure
    pa=lambda Q:base(Q)+r(Q)[1]+duct(Q)+half(Q); Q=solve(pa,k,n); return dict(pitch=p,l_s=round(Q*1e3,2),Pa=dict(filter_inlet=round(base(Q)),ribs=round(r(Q)[1]),duct=round(duct(Q)),guards=round(half(Q)),all=round(pa(Q))),W_K=round(take(Q,g["both"]*r(Q)[0]),2))
def main():
    o=dict(line_free_l_s=round(LINE[0]*1e3,2),line_closed_Pa=round(LINE[1]))
    P=(2.,2.5,3.,4.,5.,6.); best=lambda *q,**k:max((one(q[0],p,*q[1:],**k) for p in P),key=lambda r:r["W_K"])
    for nm,q,kw in(("a one blower, ribs beside the stages",("a",),dict(guards=True)),("a+c one blower, stages in the stream",("c",),dict(guards=True)),("b1+c stage blower alone",("c",),dict(guards=False)),("b2+c two through flaps",("c",),dict(guards=True,n=2)),("b1 with a: stage blower alone",("a",),dict(guards=False))):
        o[nm]={}
        for lab,k in(("as quoted",1.),("x 0.8",.8)): o[nm][lab]=best(*q,k,**kw)
        p=o[nm]["as quoted"]["pitch"]; o[nm]["by_pitch"]={str(x):[one(*q,x,k,**kw)[z] for k in(1.,.8) for z in("l_s","W_K")] for x in P}; o[nm]["pitch 4"]=one(*q,4.,.8,**kw); print(nm,json.dumps(o[nm]),flush=True)
    guard=lambda Q:base(Q)+GUARD(Q/2); o["guards' own blower l/s"]=round(solve(guard)*1e3,2); print(o["guards' own blower l/s"])
    if "quick" not in sys.argv:
        L=S.loads(80); o["boards"]={}
        for nm,ua in((k,v["pitch 4"]["W_K"]) for k,v in list(o.items()) if isinstance(v,dict) and "pitch 4" in v):
            r=S.run(L,82,.006,30,True,fan=max(0.,ua-.054)); o["boards"][nm]={k:r[k] for k in("W_K_level","level","floors_3","floors_10")}; print(nm,o["boards"][nm],flush=True)
        one_left=one("c",4.,.8,True)["W_K"]
        for nm,ua,keep in(("b1: stage blower dies",o["b1+c stage blower alone"]["pitch 4"]["W_K"],0.),("b2: one of two dies",o["b2+c two through flaps"]["pitch 4"]["W_K"],one_left)):
            for cn in("level_1.25","stair_up"): r=S.run(L,82,.006,30,True,fan=ua-.054,keep=max(0.,keep-.054),fail=(cn,False)); o["boards"][nm+", "+cn]=r; print(nm,cn,r,flush=True)
        L["still"]=dict(L["stair_up"])
        for nm,q in(("as counted",None),("ankle drive without supply",dict(ankle=0.)),("ankle drive without supply, leg cools",dict(ankle=0.,tau=40.)),("both as counted, leg cools",dict(tau=40.))): r=S.run(L,82,.006,30,True,fan=.4,fail=("level_1.25",True),passive=q); o["boards"]["passive: "+nm]=r; print("passive",nm,r,flush=True)
    Path(__file__).with_name("air_ways.json").write_text(json.dumps(o,indent=1,default=float))
if __name__=="__main__": main()
