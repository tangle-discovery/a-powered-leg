"""python analysis/leg2/drag.py     what rubs on the shaft of each drive, by the maker's own friction model, against the drag drive.py assumes. A second. Writes drag.json.
Model opened: SKF, 'The SKF model for calculating the frictional moment', https://www.skf.com/go/17000-B5 . It holds after hours of steady running, 20 C or more, grease with mineral oil. Our small bearings lie at the lower edge of it, and a leg never runs steadily: guide values.
Bearings as drawn: angular contact 22 x 10 x 6 (constants of 'all other single row'), thrust needles 26 x 12 (constants of cylindrical roller thrust bearings: needles slide more, so this is a lower bound), deep groove 16 x 8 x 5 (628 series), shields without contact.
ASSUMED: grease with a base oil of 100 mm2/s at 40 to 50 C (20 to 100 shown), needle set 30 N of spring or play load when idle."""
import json,os; from math import *
H=os.path.dirname(os.path.abspath(__file__))
def brg(kind,Fa,n,nu,Fr=0.):
    """frictional moment, Nmm"""
    d,D,Kz=dict(angular=(10,22,4.4),needle=(12,26,4.4),deep=(8,16,3.1))[kind]; dm=(d+D)/2; n=max(n,1.); ish=1/(1+1.84e-9*(n*dm)**1.28*nu**.64); rs=1/exp(6e-8*nu*n*(d+D)*sqrt(Kz/(2*(D-d)))); f=1/exp(2.6e-8*(n*nu)**1.4*dm); ehl=.02 if kind=="needle" else .05; mu=f*.12+(1-f)*ehl
    if kind=="angular": Fg=1.9e-12*dm**4*n*n; Gr=5.03e-7*dm**1.97*(Fr+Fg+1.97*Fa)**.54; Gs=1.3e-2*dm**.26*((Fr+Fg)**(4/3)+.68*Fa**(4/3))
    elif kind=="needle": Gr=2.25e-6*dm**2.38*Fa**.31; Gs=.154*dm**.62*Fa
    else: Gr=4.7e-7*dm**1.96*max(Fr,1.)**.54; Gs=6.5e-3*dm**-.26*max(Fr,1.)**(5/3)
    return ish*rs*Gr*(nu*n)**.6,Gs*mu
def shaft(push,pull,n,nu): 
    """push: the way that loads the needles (knee: folding pushed back; ankle: push-off)"""
    r=dict(needles=brg("needle",max(push,30.),n,nu),angular=brg("angular",max(pull,30.),n,nu),rear=brg("deep",0,n,nu,5.)); return {k:round(sum(v)/1e3,4) for k,v in r.items()}
def assumed(F,n): return .0295+.5*.002*.010*F+5.1e-5*n*pi/30          # drive.py: T_pre + T_h, thrust, growing with speed
if __name__=="__main__":
    o=dict(source="https://www.skf.com/go/17000-B5",rows=[])
    for w,push,pull in(("idle",0,0),("needles 500 N",500,0),("needles 2000 N",2000,0),("needles 3900 N",3900,0),("ball bearing 500 N",0,500),("ball bearing 1300 N",0,1300)):
        for n in(300,2000,6000):
            for nu in(20,100): r=shaft(push,pull,n,nu); o["rows"].append(dict(load=w,rpm=n,oil_mm2_s=nu,**r,bearings_Nm=round(sum(r.values()),4),drive_py_Nm=round(assumed(max(push,pull),n),4),screw_torque_Nm=round(max(push,pull)*4/2000/pi,3)))
    for r in o["rows"]: print(r)
    o["not_in_it"]="ball nut (in its efficiency), nut wipers, rod wiper and seal on the push tube (they slide, not turn), fresh grease (rolling part 2 to 4 times), cogging and iron loss of the motor (field.json)"
    json.dump(o,open(H+"/drag.json","w"),indent=1)
