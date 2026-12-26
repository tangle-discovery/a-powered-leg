"""python analysis/leg2/contact.py     balls against their tracks in both screws under the stumble: how the load shares out among the balls, and the pressure of the worst one. A few seconds. Writes contact.json.
Pressure: Hertz's ellipse solved exactly (elliptic integrals), with the track's own radius across and the screw's or nut's roundness along. Sharing: every ball a spring Q = K d^1.5 at its place, screw core and nut stretch between them,
each ball or its spot of the track off size by a random amount. Limit: 4200 MPa, where a ball leaves a dent of a ten thousandth of its diameter (the static rating's usual definition; the standard itself was not opened)."""
import json,os; import numpy as np; from scipy.special import ellipk,ellipe; from scipy.optimize import brentq
H=os.path.dirname(os.path.abspath(__file__)); E=206000.; EP=E/(1-.3**2)/2*1.; S=np.sin(np.pi/4)              # EP: effective modulus of steel on steel, 1/EP = 2(1-nu^2)/E
def hertz(Q,Rb,rg,Rw):
    """Q N on a ball of radius Rb in a groove of radius rg; Rw: radius of the track along the thread, + for the screw (round towards the ball), - for the nut. -> pressure MPa, half axes mm, approach mm"""
    A,B=sorted((1/Rb-1/rg,1/Rb+1/Rw)); r=B/A; f=lambda k:((ellipe(1-1/k**2)*k**2-ellipk(1-1/k**2))/(ellipk(1-1/k**2)-ellipe(1-1/k**2)))-r; k=brentq(f,1.0001,200); m=1-1/k**2; K_,E_=ellipk(m),ellipe(m); s=A+B
    a=(3*k*k*E_*Q/(np.pi*EP*s))**(1/3); b=a/k; return 1.5*Q/(np.pi*a*b),a,b,1.5*Q*K_/(np.pi*EP*a)
def screw(n,z,db,f,r0,core,od,F,err,N=400,seed=1,same=True):
    """same: screw and nut are pulled at the same end (the push tube's shoulder), else at opposite ends"""
    Rb=db/2; rg=f*db; c=Rb*S; one=lambda Q:(hertz(Q,Rb,rg,(r0-c)/S),hertz(Q,Rb,rg,-(r0+c)/S)); d1=sum(x[3] for x in one(100.)); K=100./d1**1.5; z=np.asarray(z,float); L=np.r_[np.diff(z)]; ks,kn=E*np.pi/4*core**2,E*np.pi/4*(od**2-(2*(r0+c))**2); rng=np.random.default_rng(seed); W=[]
    def solve(e):
        """axial balance: u screw, v nut at each ball"""
        q=np.full(n,F/n)
        lo,hi=0.,.2
        for _ in range(200):
            up=np.cumsum(q[::-1])[::-1]; s=np.r_[0,np.cumsum(up[1:]*L/ks)]; t=np.r_[0,np.cumsum((up[1:] if same else -(F-up[1:]))*L/kn)]; g=-(s+t) if same else -(s+t)
            def tot(d): x=np.maximum((d+g)*S-e,0); return (K*x**1.5*S)
            d=brentq(lambda d:tot(d).sum()-F,-.2,1.); p=tot(d); 
            if abs(p-q).max()<1e-4*F/n: break
            q=.5*q+.5*p
        return q/S
    ideal=solve(np.zeros(n)); W=[solve(rng.normal(0,err,n)-0.).max() for _ in range(N)]; p=lambda Q:one(Q)[0][0]
    return dict(balls_loaded=n,equal_share_N=round(F/n/S,1),equal_MPa=round(p(F/n/S)),nut_side_MPa=round(one(F/n/S)[1][0]),stretch_only_worst_N=round(float(ideal.max()),1),stretch_only_MPa=round(p(ideal.max())),with_size_errors_worst_N=round(float(np.quantile(W,.95)),1),with_size_errors_MPa=round(p(np.quantile(W,.95))),half_axes_mm=[round(x,3) for x in one(ideal.max())[0][1:3]]),p
def rating(F,share,p): return F*(4200/p)**3
NA=30                                                                   # balls under load of the ankle's three rows: printed by v2/adrive.py, the share of 290 of 360 degrees
def rows3(n): k=[n//3+(i<n%3) for i in range(3)]; return np.sort(np.concatenate([q+np.linspace(0,290/90.,m) for q,m in zip((19.,26.5,34.),k)]))
if __name__=="__main__":
    o={}; J=json.load(open(H+"/drivejoints.json"))
    for nm,n,z,db,f,r0,core,od,F,err in(
        ("knee as drawn, 18 balls d 3.175",18,np.linspace(110,116,18),3.175,1.69/3.175,6.48,9.6,22.8,4252.,.001),
        ("knee before, 25 balls d 2.38",25,np.linspace(110,116,25),2.38,1.27/2.38,6.48,10.5,22.8,4252.,.001),
        ("ankle as drawn, d 2.381, three rows",NA,rows3(NA),2.381,1.26/2.381,4.96,7.4,21.,3900.,.001),
        ("ankle before, 41 balls d 2",41,rows3(41),2.,.53,5.3,7.4,21.,3900.,.001)):
        a,p=screw(n,z,db,f,r0,core,od,F,err); b,_=screw(n,z,db,f,r0,core,od,F,.003,seed=2); a["errors_3_um"]=dict(worst_N=b["with_size_errors_worst_N"],MPa=b["with_size_errors_MPa"]); a["load_N"]=F; a["load_that_dents_N"]=dict(shared_equally=round(F*(4200/a["equal_MPa"])**3),stretch=round(F*(4200/a["stretch_only_MPa"])**3),stretch_and_errors_of_1_um=round(F*(4200/a["with_size_errors_MPa"])**3),errors_of_3_um=round(F*(4200/b["with_size_errors_MPa"])**3)); o[nm]=a
        print(nm,json.dumps(a))
    o["maker"]=dict(ankle_C0_N=5500,ball_d="2.381 assumed by the parent leg",source="SKF SD 10x4, the parent leg's list of screws, in the history of this repository: read by the parent leg, not opened again by us"); json.dump(o,open(H+"/contact.json","w"),indent=1)
