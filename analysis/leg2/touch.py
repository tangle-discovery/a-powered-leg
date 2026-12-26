"""How hot may a face be that a hand meets? The published limits name bare metal and plastic only; this asks what they mean for carbon over a metal sheet and for rubber on a warm frame.
python touch.py            touch.json and the headline (seconds)
python touch.py --check    our skin model against NASA's published rule for four materials, and the stored file
Skin: a slab at 33 C outside and 37 C inside, no blood flow, perfect contact: errs to the hot side. Judged 0.08 mm deep. A layer is "as safe as" metal at 51 C for a minute when the skin gets no hotter than it does there."""
import sys,json,os
import numpy as np
from scipy.linalg import solve_banded
HERE=os.path.dirname(os.path.abspath(__file__))
ISO=dict(metal_no_coating_C={"1 min or longer":44,"4 s to under 1 min":51,"1 to 4 s":58,"under 1 s":64},plastics_general_C={"1 min or longer":44,"4 s to under 1 min":60,"1 to 4 s":76,"under 1 s":85},kind="published, second hand",
 source="US Consumer Product Safety Commission, notice on ATVs, 2023, table quoting ISO 13732-1: https://www.cpsc.gov/s3fs-public/Federal-Register-Notice-Amendment-to-Standard-for-All-Terrain-Vehicles-Notice-of-Proposed-Rulemaking.pdf",
 rubber_and_carbon="not named in this table: only 'metal, no coatings' and 'plastics, general'")
IEC=dict(moulded_material_plastic_or_rubber_C={"under 1 min":60,"1 to under 10 min":48,"10 min or longer":43},kind="published, second hand",source="IEC 60601-1 as quoted in https://pmc.ncbi.nlm.nih.gov/articles/PMC9677811/",carbon="not named")
NASA=dict(what="hottest face [C] that keeps skin at 49 C: a X + b, X = 1/sqrt(k rho c)",a_b={1:(23600,68.2),10:(24400,54.3),30:(24400,51.9),60:(24400,51.0)},X=dict(aluminium=5.24e-5,steel_316=1.42e-4,glass=6.61e-4,teflon=1.43e-3),kind="published",source="NASA OCHMO-TB-009, tables 9.3-7 and inverse thermal inertia")
M=dict(aluminium=(160.,2.4e6),al1050=(229.,2.4e6),carbon=(.7,1.55e6),rubber=(.2,2.2e6),plastic=(.2,1.8e6),skin=(.37,3.7e6))      # k W/mK, rho c J/m3K: textbook values from memory, assumed; carbon through its thickness
def skin(Th,lay,ts,held=True,dx=4e-5,dt=.05):
    """skin 0.08 mm deep after ts seconds; lay: [(k, rho c, mm)] from the back to the hand. held: the back stays at Th (a heavy frame), else it is only as warm as what it holds"""
    k=[];c=[]
    for a,b,L in lay: n=max(1,round(L/1000/dx)); k+=[a]*n; c+=[b]*n
    s=len(k); n=round(.012/dx); k=np.array(k+[M["skin"][0]]*n); c=np.array(c+[M["skin"][1]]*n); N=len(k); T=np.r_[np.full(s,float(Th)),np.linspace(33,37,n)]; g=2/(1/k[1:]+1/k[:-1])/dx; m=c*dx/dt; gl=2*k[0]/dx if held else 0.; gr=2*k[-1]/dx; d=m.copy(); d[1:]+=g; d[:-1]+=g; d[0]+=gl; d[-1]+=gr
    A=np.zeros((3,N)); A[0,1:]=-g; A[1]=d; A[2,:-1]=-g; o=[]; q=0
    for i in range(1,round(max(ts)/dt)+1):
        b=m*T; b[0]+=gl*Th; b[-1]+=gr*37; T=solve_banded((1,1),A,b,check_finite=False)
        if q<len(ts) and i==round(ts[q]/dt): o.append(float((T[s+1]+T[s+2])/2)); q+=1
    return o
def allowed(lay,t,aim,held=True):
    """face temperature that brings the skin to `aim` after t seconds: the model is linear in it"""
    a,b=(skin(x,lay,[t],held)[0] for x in(45.,65.)); return 45+(aim-a)/(b-a)*20
def nasa():
    """published rule against this model, a thick block of each"""
    o={}
    for n,X in NASA["X"].items():
        k={"aluminium":160.,"steel_316":15.,"glass":1.,"teflon":.25}[n]; L=12. if k<2 else 40.
        for t in(10,60): a,b=NASA["a_b"][t]; p=a*X+b; q=allowed([(k,1/(X*X*k),L)],t,49.,False); o[f"{n}, {t} s"]=dict(published_C=round(p,1),ours_C=round(q,1),miss_K=round(q-p,1))
    return o
def main():
    al=lambda x:(*M["aluminium"],x); c=(*M["carbon"],1.2); o=dict(iso=ISO,iec=IEC,nasa=NASA,against_nasa=nasa(),materials=dict(M,kind="assumed")); minute=skin(51,[al(.1)],[60])[0]; o["skin_on_metal_at_51_after_60_s_C"]=round(minute,1); L={}
    for n,l,h in(("1 mm rubber on the frame",[(*M["rubber"],1.)],True),("2 mm rubber on the frame",[(*M["rubber"],2.)],True),("carbon 1.2 mm, warm sheet that stays warm behind",[c],True),("carbon 1.2 mm on aluminium 0.8 mm, only the heat they hold",[(*M["al1050"],.8),c],False),("thick plastic",[(*M["plastic"],12.)],False)):
        L[n]={f"as_safe_as_metal_at_51_for_{t}_s_C":round(allowed(l,t,skin(51,[al(.1)],[t])[0],h),1) for t in(10,60)}; L[n]["skin_after_10_min_if_60_C"]=round(skin(60,l,[600],h,dt=.5)[0],1)
    o["layers"]=L; return o
def check():
    F=json.load(open(HERE+"/touch.json")); n=nasa(); w=min(n.items(),key=lambda x:x[1]["miss_K"]); h=max(n.items(),key=lambda x:x[1]["miss_K"]); bad=[]
    for ok,x in((h[1]["miss_K"]<=1.,f"ours never allows more than 1 K above NASA's rule (highest {h[1]['miss_K']:+} K, {h[0]}; lowest {w[1]['miss_K']:+} K, {w[0]})"),(abs(skin(51,[(160.,2.4e6,.1)],[60])[0]-F["skin_on_metal_at_51_after_60_s_C"])<.1,"stored skin temperature")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/touch.json","w"),indent=1); print("against NASA:",{k:(v["published_C"],v["ours_C"],v["miss_K"]) for k,v in o["against_nasa"].items()}); [print(f"  {k}: {v}") for k,v in o["layers"].items()]
