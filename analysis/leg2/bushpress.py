"""python analysis/leg2/bushpress.py     pressure of the trunnions on their bushes as it really lies, solved on a grid, and the choice of the bush. Two minutes; writes bushpress.json
Sleeve or pin ground to a barrel, .05 of play, tilted by the frame. Half space of steel on bronze; the bush's thin wall and the soft aluminium behind it are left out: they spread the load, so this is on the high side.
Loads: drivejoints.py, 100 kg, half to each side; tilt: the frame's first coarse solve; the dead motor's push is not solved, taken as that of a step. Limits are the maker's, force over bore times width (SRC); the sheet does not say whether the strip in touch or the peak on the grid may be held against them; both are written down.
Life: SKF's rule for the same sliding pair, steel on PTFE in sintered bronze, taken over from its ball rings (SRC2, page 54). Nothing was built or measured."""
SRC="https://cdn.skfmediahub.skf.com/api/public/0901d19680090e01/pdf_preview_medium/0901d19680090e01_pdf_preview_medium.pdf"; SRC2="https://cdn.skfmediahub.skf.com/api/public/0901d19680154a05/pdf_preview_medium/0901d19680154a05_pdf_preview_medium.pdf"
CHOICE=[dict(bush="solid bronze, greased",moving=25,at_rest=45,tilt="good",heat="best",verdict="ankle 22.5 at each step, 38 in the stumble: too near"),dict(bush="wrapped bronze, greased",moving=40,at_rest=120,tilt="suitable",heat="good",verdict="enough by area, not by the length that touches; needs grease"),
 dict(bush="PTFE in porous bronze on steel, dry (PCM, PCMF)",moving=80,at_rest=250,tilt="not suitable",heat="good, a thin layer",verdict="falls: the maker calls it not suitable for misalignment, and only this sum of ours speaks against him"),dict(bush="wound fibre with PTFE, dry (PWM)",moving=140,at_rest=200,tilt="good",heat=".4 W/mK, and it insulates",verdict="strongest, but SKF calls it not suitable for small play and stocks none under a bore of 20: falls"),dict(bush="ball ring, PTFE on sintered bronze (GE .. C)",moving=100,at_rest=250,tilt="10 to 15 degrees by the maker's table",heat="ring poor, greased disc beside it stays",verdict="CHOSEN: analysis/leg2/trunnions.py")]
import numpy as np, json, os
from math import *
H=os.path.dirname(os.path.abspath(__file__)); 
def solve(F,r,play,L,Rb,tilt,E2=110000.,liner=None,n=(45,31)):
    """largest pressure MPa. L: length that carries; Rb: barrel radius (0: cylinder); tilt degrees; liner: (modulus MPa, thickness mm) pressed as a spring bed, then metal behind it counts as stiff"""
    w=1.35*r; nx,ny=n; x=np.linspace(-w,w,nx); y=np.linspace(-L/2,L/2,ny); dx,dy=x[1]-x[0],y[1]-y[0]; X,Y=np.meshgrid(x,y,indexing="ij"); th=X/r; c=play/2; g=c*(1-np.cos(th))+(Y*Y/2/Rb if Rb else 0)+radians(tilt)*Y; g-=g.min(); N=nx*ny; co=np.cos(th)
    if liner: K=None; k=liner[0]/liner[1]
    else:
        Es=1/(.91/206000+.89/E2); a,b=dx/2,dy/2; f=lambda u,v: u*np.log(v+np.hypot(u,v)+1e-30)+v*np.log(u+np.hypot(u,v)+1e-30); U=(np.arange(nx)*dx)[:,None]; V=(np.arange(ny)*dy)[None]; T=(f(U+a,V+b)-f(U-a,V+b)-f(U+a,V-b)+f(U-a,V-b))/(pi*Es); i=np.arange(nx)[:,None].repeat(ny,1).ravel(); j=np.arange(ny)[None].repeat(nx,0).ravel(); K=T[abs(i[:,None]-i),abs(j[:,None]-j)]
    def at(d):
        t=(d*co-g).ravel()
        if liner: return np.maximum(t,0)*k
        A=t>0
        for _ in range(80):
            p=np.zeros(N); I=np.where(A)[0]
            if not len(I): return p
            p[I]=np.linalg.solve(K[np.ix_(I,I)],t[I]); B=A&(p>0)
            if (B==A).all():
                q=~A&((K@p)<t-1e-9)
                if not q.any(): return p
                A=A|q
            else: A=B
        return np.maximum(p,0)
    lo,hi=0.,.4
    for _ in range(13):
        m=(lo+hi)/2; p=at(m); lo,hi=(m,hi) if (p*co.ravel()).sum()*dx*dy<F else (lo,m)
    p=at(hi).reshape(nx,ny); on=p>0
    return round(float(p.max())),round(degrees(2*x[on.any(1)].max()/r)),round(float(on.any(0).sum()*dy),1)
J=dict(knee=dict(r=7.,D=14.,L=10.75,cases=(("each step",1126,.21),("stumble",2126,.25),("dead motor",1126,.54))),ankle=dict(r=5.,D=10.,L=5.1,cases=(("each step",1150,.05),("stumble",1950,.05),("dead motor",1150,.18))))     # the dead motor's push is not solved: taken as that of a step
if __name__=="__main__":
    out={}
    for j,q in J.items():
        R={}
        for nm,play,Rb in (("plain cylinder",.05,0),("barrel 400",.05,400),("barrel 500",.05,500),("barrel 640",.05,640)):
            R[nm]={}
            for a,F,t in q["cases"]: pk,arc,l=solve(F,q["r"],play,q["L"],Rb,t); R[nm][a]=dict(peak_MPa=pk,arc_deg=arc,length_mm=l,force_over_D_times_length_in_touch=round(F/q["D"]/l,1),force_over_whole_area=round(F/q["D"]/q["L"],1))
            print(j,nm,json.dumps(R[nm]).replace('"',''),flush=True)
        out[j]=R
    life={}
    for j,sw in (("knee",3.05),("ankle",1.9)):
        b="barrel 500"; c=out[j][b]; p=c["each step"]["force_over_D_times_length_in_touch"]; v=5.82e-7*J[j]["D"]*sw*50
        life[j]=dict(barrel=b,MPa_each_step=p,factor_on_80=round(80/p,1),MPa_stumble=c["stumble"]["force_over_D_times_length_in_touch"],factor_on_250=round(250/c["stumble"]["force_over_D_times_length_in_touch"],1),million_swings=round(.2*1400/(p**1.3*v)*3000/1e6,1)); print(j,life[j])
    json.dump(dict(about=__doc__,sources=[SRC,SRC2],choice=CHOICE,ptfe_bush_figures_for_comparison_only=life,cases=out),open(H+"/bushpress.json","w"),indent=1)
