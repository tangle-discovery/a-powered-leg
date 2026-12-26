"""python analysis/leg2/shorted.py     do the knee motor's magnets stand its windings joined by the hand lever? and what the brake's magnet and release need. Writes shorted.json.
Magnets: the flat slice of field.py, magnets at 100 C (1.18 T). In a short the current turns against the magnets as the speed rises, so it is laid fully against them here: the worst direction. Asked: the lowest field along
each magnet. Limit: grade 42SH assumed as in field.py; coercivity 1592 kA/m at 20 C, -.55 % per K, bend of the curve at .9 of it: textbook figures, no maker's sheet opened."""
import os,sys,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import numpy as np, field as F
from math import pi
ang=json.load(open(H+"/field.json"))["angle"]; out=dict(about=__doc__.split("Writes")[0].strip())
def low(m,I,turn,step=0):
    th=step*2*F.PI/F.ND*10-ang-turn; q=m.at(step,[-I*np.sin(th-2*F.PI/3*k) for k in range(3)]); X,Fc,g,k=q["X"],q["F"],q["g"],q["k"]; P=X[Fc]; b=np.stack([P[:,1,1]-P[:,2,1],P[:,2,1]-P[:,0,1],P[:,0,1]-P[:,1,1]],1); c=np.stack([P[:,2,0]-P[:,1,0],P[:,0,0]-P[:,2,0],P[:,1,0]-P[:,0,0]],1); D=b[:,0]*c[:,1]-b[:,1]*c[:,0]; A=q["A"][Fc]; Bx=(A*c).sum(1)/D; By=-(A*b).sum(1)/D
    w=g==3; a=k[w]*2*F.PI/F.NP+step*2*F.PI/F.ND; s=1-2*(k[w]%2); B=s*(Bx[w]*np.cos(a)+By[w]*np.sin(a)); ar=q["ar"][w]; o=np.argsort(B); cum=np.cumsum(ar[o])/ar.sum(); return round(float(q["T"]),2),round(float(B[o][np.searchsorted(cum,.01)]),3),B,ar
T=100; Br=1.18; Hc=1592e3*(1-.0055*(T-20)); knee=Br-1.05*F.MU0*.9*Hc; m=F.Motor(.3,br=Br); rows=[]
for name,I,turn in(("no current",0.,0.),("42 A pushing",42.,0.),("73 A pushing",73.,0.),("56 A, one way along the magnets",56.,F.PI/2),("56 A, the other way",56.,-F.PI/2),("73 A, one way",73.,F.PI/2),("73 A, the other way",73.,-F.PI/2)):
    r=[low(m,I,turn,s) for s in(0,30)]; bend=max(float(x[3][x[2]<knee].sum()/x[3].sum()) for x in r); rows.append(dict(case=name,torque_Nm=r[0][0],lowest_field_T=min(x[1] for x in r),share_of_magnet_past_the_bend_pct=round(100*bend,2))); print(rows[-1])
out["magnets"]=dict(at_C=T,remanence_T=Br,bend_at_T=round(knee,3),rows=rows,note="lowest: 1 % of the magnets lies below it"); print("bend at",round(knee,3),"T")
# heat of the short in the copper, all of it staying there
R=.193*1.5*1.31; W=R/2*56**2*1.0; Cth=33.; out["copper"]=dict(W_at_56A=round(W),K_per_s=round(W/Cth,1),note="phase resistance half of the sheet's .193 ohm, copper at 100 C; three phases; heat capacity 33 J/K as in electric.py"); 
W=1.5*56**2*.193/2*1.31; out["copper"].update(W_at_56A=round(W),K_per_s=round(W/Cth,1)); print(out["copper"])
# brake magnet: coil 80 turns; poles as drawn
import brakeparts as BP; A1,n,k,springs,Rc=BP.A1,BP.TURNS,BP.kA,BP.SHUT,BP.OHM
def force(I,g): phi=F.MU0*n*I/(g*1e-3*k); phi=min(phi,BP.FULL); return phi**2/2/F.MU0*k
def amps(N,g): phi=(2*F.MU0*N/k)**.5; return phi*g*1e-3*k/F.MU0/n
g_=[]
for g in(.05,.1,.15,.3): g_.append(dict(gap_mm=g,A_to_balance_330_N=round(amps(springs,g),2),A_with_margin_1_5=round(amps(springs*1.5,g),2),W_with_margin=round(Rc*amps(springs*1.5,g)**2,1),N_at_0_7_A=round(force(.7,g)),N_at_2_1_A=round(force(2.1,g)))); print(g_[-1])
out["brake_magnet"]=dict(turns=n,springs_N=springs,rows=g_,note="air only; iron and leakage left out, so real currents are higher")
json.dump(out,open(H+"/shorted.json","w"),indent=1)
