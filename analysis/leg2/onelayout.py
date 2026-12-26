"""The one layout: ribs before both stages, over the wall, two fans beside the knee drive, down behind the guards. Pressure along the way, what the fans give, boards.
python analysis/leg2/onelayout.py -> onelayout.json      Hand formulas; the ribs follow the shell of layout.env, 4 mm further forward. Areas from the frame owner's map or assumed, as marked. Fan curves: quoted closed pressure and free flow, straight line, x 0.7 as the unlucky side."""
import sys,json,math,numpy as np
from pathlib import Path
R=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(R/"v2")); import layout as L
RHO,MU,K,PR,CP=1.13,1.9e-5,.027,.71,1007.
def fair(q,b,z0=160.,z1=305.): return b*math.sin(math.pi*(q-z0)/(z1-z0))**.5 if z0<q<z1 else 0.
def shell(y,q,b): c,a,w=L.env(q); a-=2.4; w-=2.4; u=abs(y)/w; return c+a*(1-u**L.P)**(1/L.P)+fair(q,b) if u<1 else -99.   # inner face: 1.8 of shell, 0.6 of gap
def slots(b,p,z0,z1,w=24.,cap=12.):
    n=int(2*w/p); ys=(np.arange(n)-(n-1)/2)*p; return np.array([[np.clip(min(shell(y-p/2,z,b),shell(y+p/2,z,b))-(22.2 if z<221 else 26.4),0,cap) for z in np.arange(z0,z1,3.)] for y in ys])
def ribs(Q,b=4.,p=4.,z0=175,z1=275,t=1.):
    D=slots(b,p,z0,z1); D=D[D.min(1)>=2.]/1e3; s=(p-t)/1e3; dz=.003; r=np.minimum(s,D)/np.maximum(s,D); A=s*D; Dh=2*A/(s+D); F=96*(1-1.355*r+1.947*r**2-1.701*r**3+.956*r**4-.254*r**5)
    drop=lambda m:(F*MU/Dh**2*.5*dz*m[:,None]/A).sum(1)+1.5*.5*RHO*(m/A.min(1))**2
    def one(P):
        lo,hi=np.zeros(len(D)),np.full(len(D),5e-4)
        for _ in range(40): m=(lo+hi)/2; g=drop(m)<P; lo,hi=np.where(g,m,lo),np.where(g,hi,m)
        return lo
    a,c=.5,3000.
    for _ in range(40): m=math.sqrt(a*c); a,c=(m,c) if one(m).sum()<Q else (a,m)
    q=one(a)[:,None]; Re=RHO*(q/A)*Dh/MU; x=(np.arange(D.shape[1])+.5)*dz/Dh/(Re*PR); Nu=((7.541*(1-2.61*r+4.97*r**2-5.119*r**3+2.702*r**4-.548*r**5))**3+(1.077*x**(-1/3))**3)**(1/3); h=Nu*K/Dh; mm=np.sqrt(2*h/(150*t/1e3)); ua=(h*dz*(s+2*D*np.tanh(mm*D)/(mm*D))).sum(1); c=q[:,0]*RHO*CP
    return dict(W_K=float((c*(1-np.exp(-ua/c))).sum()),Pa=a,slots=len(D),grams=float((D*t/1e3*dz).sum()*2700e3),narrow_cm2=float(A.sum(0).min()*1e4))
def head(Q,cm2,k): return k*.5*RHO*(Q/(cm2*1e-4))**2
def duct(Q,b,w,l): Dh=2*b*w/(b+w); v=Q/(b*w); Re=RHO*v*Dh/MU; f=96/Re if Re<2300 else .316*Re**-.25; return f*l/Dh*.5*RHO*v*v
def way(Q,**k):
    r=ribs(Q,**k); q=Q/2; return dict(filter_assumed=25*Q/.003,inlet_4cm2=head(Q,3.8,1.5),ribs=r["Pa"],under_the_pack_4cm2=head(Q,4.,1.5),past_the_cans=head(Q,11.,2.),collars=1.5*.5*RHO*(1.8*Q/1.3e-3)**2,inside_frame_to_rim=head(q,1.59,3.),guard_duct=duct(q,.004,.060,.45),way_back_in=head(q,2.2,1.5),exits=head(q,3.4,1.5)),r
FAN={"15 deep, 9GA0412P7G001":(192.,6.),"20 deep, 9GA0412P6G001, does not fit":(318.,7.)}
def dead(p0,q0,k,s,K=None,**kw):
    """one fan stands: air through the boards [m3/s]; the standing fan's own duct draws outside air backwards through its rotor (K heads in 8 cm2, assumed); K None: a flap shuts it"""
    R_=way(1e-3,**kw)[0]; own=lambda q:sum(R_[n] for n in("collars","inside_frame_to_rim","guard_duct","way_back_in","exits"))*(q/.5e-3)**1.75; up=lambda Q:sum(v for n,v in R_.items() if n in("filter_assumed","inlet_4cm2","ribs","under_the_pack_4cm2","past_the_cans"))*(Q/1e-3)**1.6
    def back(p):
        if K is None: return 0.
        a,b=0.,5e-3
        for _ in range(50): m=(a+b)/2; a,b=(m,b) if own(m)+K*.5*RHO*(m/8e-4)**2<p else (a,m)
        return a
    a,b=0.,q0*s
    for _ in range(50): m=(a+b)/2; p=up(m); Q=m+back(p); a,b=(m,b) if Q<q0*s and k*s*s*p0*(1-Q/(q0*s))>p+own(Q) else (a,m)
    return a
def reach(dirt=1.,k=.7):
    """what two fans at full speed really give [m3/s], on the unlucky line k, the filter's share times dirt"""
    a,b=0.,4e-3
    for _ in range(50):
        m=(a+b)/2; w=way(m)[0]; P=sum(w.values())+(dirt-1)*w["filter_assumed"]; a,b=(m,b) if k*192.*(1-m/2/6e-3)>P else (a,m)
    return a
def main():
    import shin_field as S
    LL=S.loads(80); o={}
    for Q in(.8,1.,1.15,1.3):
        w,r=way(Q/1e3); P=sum(w.values()); e=o[f"{Q} l/s"]=dict(Pa={k:round(v) for k,v in w.items()},all=round(P),with_30_pct=round(1.3*P),ribs={k:round(v,2) for k,v in r.items()},fan_full_speed_Pa={n:[round(p*(1-Q/2/q)),round(.7*p*(1-Q/2/q))] for n,(p,q) in FAN.items()})
        s=S.run(LL,82,.006,35,True,fan=r["W_K"]-.054); e["boards_35_C"]={k:s[k] for k in("level","floors_3","floors_10")}; print(Q,json.dumps(e),flush=True)
    for b in(0.,2.,6.): w,r=way(1e-3,b=b); o[f"shell {b:g} forward, 1.0 l/s"]=dict(all=round(sum(w.values())),W_K=round(r["W_K"],2)); print(b,o[f"shell {b:g} forward, 1.0 l/s"])
    p0,q0=192.,6e-3; w,_=way(1e-3); P=sum(w.values()); a,b=.2,1.
    for _ in range(40): m=(a+b)/2; a,b=(m,b) if .7*m*m*p0*(1-.5e-3/(q0*m))<P else (a,m)
    o["speed for 1.0 l/s"]=dict(part=round(b,2),rpm=round(13100*b,-2),W_two=round(4.08*b**3,1),dBA_two=round(42+50*math.log10(b)+3)); print(o["speed for 1.0 l/s"])
    s=S.run(LL,82,.006,35,True,fan=.6-.054); o["floors to 68 C at 80 kg, 35 C, 1.0 l/s"]=s["floors_to_68"]; print("floors",s["floors_to_68"])
    for lab,K in(("flap",None),("no flap, rotor 5 heads",5.),("no flap, rotor 20 heads",20.)):
        for sp in(b,1.):
            Q=dead(p0,q0,.7,sp,K); r=ribs(Q)["W_K"]; s=S.run(LL,82,.006,35,True,fan=r-.054); e=o[f"one dead, {lab}, speed {sp:.2f}"]=dict(l_s=round(Q*1e3,2),W_K=round(r,2),level=s["level"],floors_3=s["floors_3"],floors_to_68=s["floors_to_68"]); print(lab,round(sp,2),e)
    for d in(1.,2.,4.,8.): o[f"most air, filter {d:g} times its clean loss"]={n:round(reach(d,k)*1e3,2) for n,k in(("unlucky fans",.7),("as printed",1.))}; print(d,o[f"most air, filter {d:g} times its clean loss"])
    o["areas"]="rear edge of the frame 1.59 cm2 a side, measured on the solid 24 Dec 14:06; guard duct 4 x 60 mm, way back in 2.2 cm2 a side, inlet 3.8 cm2: from the drawing only"
    Path(__file__).with_name("onelayout.json").write_text(json.dumps(o,indent=1))
if __name__=="__main__": main()
