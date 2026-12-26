"""python analysis/leg2/brakespring.py     does the current at which the brake's plate jumps tell a missing spring from a whole set at 0 and at 60 C, on a full and on an empty pack? Writes brakespring.json. Computed for air and solid iron as in braketest.py; nothing measured."""
import json,os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import brakeparts as P; from brakeparts import MU0,A1,A2,kA; from math import pi; n=P.TURNS; rate=P.RATE
R=lambda T: P.OHM*(1+.0039*(T-20))                                                                  # coil, copper
Ge=lambda T: .03/(8*pi*1.3e-7*(1+.005*(T-20)))                                                      # solid iron as one turn; steel's resistance grows by .5 % per K: textbook, not opened
spring=lambda T: 1-.00027*(T-20)                                                                    # shear stiffness of spring steel, -.027 % per K: textbook, not opened
gap=lambda T,worn=0.: P.AIR+worn-2*2.5*30e-6*(T-20)                                                   # two linings of 2.5 mm, 30e-6 per K: assumed; warm linings close the gap
def jump(T,V,left=1.,worn=0.,ramp=None):
    """A in the coil when the magnet first beats the springs. ramp: A per s, held by the switch; None: the pack's voltage put straight on the coil"""
    g=gap(T,worn); F0=(P.SHUT-worn*rate)*spring(T)*left; rel=g*1e-3*kA/MU0; phi=0.; t=0.; dt=1e-6 if ramp is None else 2e-5
    while t<2:
        if ramp is None: I=(phi*rel+Ge(T)*V/n)/(n+Ge(T)*R(T)/n)
        else: I=min(ramp*t,V/R(T))
        phi+=(n*I-phi*rel)/Ge(T)*dt; t+=dt
        if phi**2/2/MU0*kA>F0: return round(I,2)
LEFT={"all":1.,"one inner spring gone":1-P.IN["share"]/P.N,"one outer spring gone":1-P.OUT["share"]/P.N,"a pair gone":1-1/P.N,"two pairs gone":1-2/P.N}
CASES=[(T,V) for T in(0,20,60) for V in(30,42)]; out=dict(about=__doc__.split("     ")[1])
for nm,r in(("ramp of 20 A per s, 0.4 s to 8 A",20.),("ramp of 80 A per s, 0.1 s to 8 A",80.),("pack put straight on the coil",None)):
    a={k:[jump(T,V,f,ramp=r) for T,V in CASES] for k,f in LEFT.items()}; out[nm]=dict(cases=[f"{T} C, {V} V" for T,V in CASES],**a,room_between_bands_A={k:round(min(a["all"])-max(a[k]),2) for k in a if k!="all"})
out["wear_that_hides_a_missing_pair_mm"]=next(w/1000 for w in range(200) if jump(20,42,LEFT["a pair gone"],worn=w/1000,ramp=20.)>=jump(20,42,ramp=20.))
out["gap_set_0.02_wide_or_narrow_A"]=[jump(20,42,worn=w,ramp=20.) for w in(-.02,.02)]
json.dump(out,open(H+"/brakespring.json","w"),indent=1); print(json.dumps(out,indent=1))
