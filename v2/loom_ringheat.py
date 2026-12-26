"""python v2/loom_ringheat.py     how warm the flat motor ribbons get, with everything that narrows the copper: the notches for the clamp screws and the thin tails between clamp and lug. Writes v2/loom_ringheat.json.
One phase is a row of short pieces, each with its own copper area; three phases share the skin of the stack. Steady state: as if the load never ended, which is worse than any walk. A torn layer is torn over the whole ring, the others carry its share.
Assumed: air 60 C, the terminals at both ends 90 C, 12 W/m2K to still air, nothing given to the clamps' metal. Currents: analysis/leg2/drive.json, a walker of 110 kg. Computed, not measured; nothing is built."""
import json,os
from loom_ends import *
H=os.path.dirname(os.path.abspath(__file__)); J=json.load(open(H+"/../analysis/leg2/drive.json")); KEY=[k for k in J if k.startswith("strides_")][0]; D=J[KEY]; STAR=3**-.5 if "delta" in KEY else 1.
AIR,END,h=60.,90.,12.; T0,WC=.018,6.6                       # a layer's copper: thick, wide
def areas(j,k,torn=0,narrow=True,dx=.1):
    """copper of one phase in mm2, every tenth of a millimetre from terminal to terminal, and which part it is"""
    P=way(j); L_=np.linalg.norm(np.diff(P,axis=0),axis=1).sum(); A=[]
    for e in(j+"_drive",j+"_frame"):
        x0,x1=weld(e,k); a,b,s=strip(ENDS[e],k); w=abs(b-a)
        c=([(6*T0*(w-.4),"tail")]*round(x0/dx) if x0>1 and narrow else [])+[(6*T0*(w-.4)+LUG*w,"lug")]*max(1,round((x1-x0)/dx)); A.append(c)
    m=[((6-torn)*T0*WC,"ribbon")]*round(L_/dx)
    if narrow:
        for at in(-ENDS[j+"_drive"]["notch"][0],L_+ENDS[j+"_frame"]["notch"][0]):
            for i in range(round((at-1.2)/dx),round((at+1.2)/dx)): m[i]=((6-torn)*T0*(3.8+1.5-1.),"notch")          # layer 5.3 wide there, copper .5 from the film's edges
    q=A[0][::-1]+m+A[1]; return np.array([v[0] for v in q]),[v[1] for v in q],dx
def warm(I,A,dx):
    n=len(A)+1; a=A*1e-6; d=dx*1e-3; skin=2*(WIDE+N*PITCH)*1e-3/3; g=390*a/d; r=1.72e-8*d/a; M=np.zeros((n,n)); b=np.zeros(n)
    for i in range(1,n-1): q=.5*(r[i-1]+r[i])*I*I; M[i,i-1]=-g[i-1]; M[i,i+1]=-g[i]; M[i,i]=g[i-1]+g[i]+h*skin*d-q*.0039; b[i]=q*(1-.0039*20)+h*skin*d*AIR
    M[0,0]=M[-1,-1]=1; b[0]=b[-1]=END; return np.linalg.solve(M,b) if np.linalg.eigvalsh(M[1:-1,1:-1])[0]>0 else np.full(n,np.inf)      # no positive definite balance: it would run away
if __name__=="__main__":
    A,_,dx=areas("knee",0,0,False); u=warm(1e-6,np.full(200,.7),.1); assert abs(u[100]-(AIR+(END-AIR)/cosh(.01*sqrt(h*2*(WIDE+N*PITCH)*1e-3/3/(390*.7e-6)))))<.01      # without current: the known curve of a bar warm at both ends
    out=[]
    for j,cs in(("knee",("stair_up","ramp_down_15","level_1.25")),("ankle",("stair_up","ramp_up_15","level_1.25"))):
        for c in cs:
            I=D[c]["110"][j]["lead_rms_A"]*STAR; o=dict(drive=j,case=c,lead_A=round(I,1))
            for t in(0,1,2):
                m=max((float(T.max()),k,part[min(int(T.argmax()),len(part)-1)]) for k in range(3) for A,part,dx in[areas(j,k,t)] for T in[warm(I,A,dx)]); o[f"layers_torn_{t}"]=dict(hottest_C=round(m[0]) if m[0]<1e3 else "runs away",phase=m[1]+1,where=m[2])
            A,_,dx=areas(j,0,0,False); o["without_notches_and_tails_C"]=round(float(warm(I,A,dx).max())); A,_,dx=areas(j,0); o["terminal_to_terminal_mohm_20C"]=round(float((1.72e-8*dx*1e-3/(A*1e-6)).sum()*1e3),2); o["densest_A_per_mm2"]=round(I/A.min()); out.append(o); print(o)
    json.dump(dict(built=False,assumed=dict(air_C=AIR,terminals_C=END,W_per_m2K=h),walker_kg=110,steady=True,cases=out),open(H+"/loom_ringheat.json","w"),indent=1)
