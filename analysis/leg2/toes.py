"""Climbing stairs: does the front of this foot clear the steps' edges if the ankle lifts the toes less in swing, and how much more knee bend makes up for it?
python toes.py            toes.json and the headline (seconds)
python toes.py --check    the chain against its own stance, and the stored file
Angles: mean of 14 people on 17.8 cm steps (analysis/gait/gait.json, Molinaro 2024, https://zenodo.org/records/10849318, able-bodied, with a powered hip exoskeleton). The hip is carried by whichever foot stands: the standing foot is held still on its tread, the other
leg is the same leg half a stride later. Run 0.28 m, pelvis 10 degrees, thigh and shank of a 1.80 m person: assumed. Foot of this leg from v2/layout.py: toe 185 mm ahead of the ankle, heel 68 behind, sole 92 below; no shoe. How far the ankle lands behind the edge is not in the data: tried from 40 to 95 mm."""
import sys,json
import numpy as np
import leg
from leg import HERE,ROOT,L
RISE,RUN,TILT,H=.178,.28,10.,1.80; TOE,HEEL,SOLE=L.FOOT["toe_x"]/1000,L.FOOT["heel_x"]/1000,-.092; OFF=62; Q=np.linspace(0,1,401); DEPTH=(.040,.055,.070,.085,.095); KNEE_ROOM=115.
def path(cap=None,more=0.,early=0.):
    """ankle and foot pitch (toes up) through the stride, landing at q=1 on tread 0. cap: most the ankle lifts the toes in swing; more: degrees of knee bend added at the top of a bell over swing"""
    c=json.load(open(ROOT+"/analysis/gait/gait.json"))["cases"]["stair_up"]; g=lambda k:np.interp(Q*100,c["pct"] if "pct" in c else np.arange(101),c[k]); kn,an,hi=g("knee_deg"),g("ankle_deg"),g("hip_deg"); s=np.clip((Q*100-OFF)/(100-OFF),0,1)
    c0=kn.copy(); lean0=kn-(hi-TILT); kn=kn+more*np.sin(np.pi*s)**2; an=np.where(Q*100>OFF,np.minimum(an,cap),an) if cap is not None else an; th=np.radians(kn-(hi-TILT)); k=np.radians(kn); ls,lt=.246*H,.245*H
    k0,t0=np.radians(c0),np.radians(lean0); down=lambda th,k:(-lt*np.sin(th-k)-ls*np.sin(th),-lt*np.cos(th-k)-ls*np.cos(th)); u,v=down(t0,k0); n=len(Q)//2      # ankle seen from the hip, as measured
    hx,hz=-u[:n+1],-v[:n+1]; gap=(hx[n]-hx[0]-RUN,hz[n]-hz[0]-RISE); r=np.linspace(0,1,n+1); hx=hx-gap[0]*r; hz=hz-gap[1]*r                    # over this foot, standing at 0; the misfit of one step is spread evenly
    X=np.r_[hx[:-1],hx+RUN]; Z=np.r_[hz[:-1],hz+RISE]; a,b=down(th,k); x,z=X+a,Z+b; path.gap=gap; return x-2*RUN,z-2*RISE,an-np.degrees(th),kn
def clear(p,depth,x0,z0):
    """least distance [m] of the sole to the two edges it passes; negative: it hits. The last edge counts until the toe is 20 mm past it"""
    x,z,pt,_=p; a=np.radians(pt); u=np.linspace(HEEL,TOE,40)[:,None]; X=x+u*np.cos(a)-SOLE*np.sin(a); Z=z+u*np.sin(a)+SOLE*np.cos(a); w=Q*100>OFF+3; o=[]
    for n in(-1,0):
        dx,dz=(n*RUN-depth)-X,Z-(n*RISE+SOLE+z0); d=np.where((dx>0)&(dz>0),np.hypot(dx,dz),np.maximum(dx,dz)); use=w&((X[-1]<-depth+.020) if n==0 else True); q=np.where(use,d.min(0),9.); o.append((float(q.min()),float(Q[int(q.argmin())]*100)))
    return min(o)
def tip(p):
    x,z,pt,_=p; a=np.radians(pt); return x+TOE*np.cos(a)-SOLE*np.sin(a),z+TOE*np.sin(a)+SOLE*np.cos(a)
def lower(p,b,depth):
    """how much lower [m] the toe passes the last edge than in the measured stride: the worst while it is from 40 mm before to 30 mm past the edge in the measured one"""
    X,Z=tip(b); x,z=tip(p); w=(X>-depth-.040)&(X<-depth+.030)&(Q>.7); return float((Z-z)[w].max())
def main():
    b=path(); st=(Q>.10)&(Q<.45); miss=(b[0][-1],b[1][-1]); o=dict(kind="computed from published mean angles",toe_ahead_mm=TOE*1000,step_mm=[RISE*1000,RUN*1000],chain_error_mm=dict(one_step_of_the_chain_against_the_real_step=[round(float(x)*1000) for x in path.gap],kind="our chain against the measured staircase: run (assumed 280), rise (published 178)"),pitch_when_standing_deg=round(float(np.median(b[2][(Q>.3)&(Q<.5)])),1),cases={})
    for n,cap in(("as measured, 19.6 deg",None),("15.8 deg, as far as people on powered legs went",15.8),("12 deg",12.),("6 deg",6.),("0 deg",0.)):
        r={}
        for d in DEPTH:
            q=clear(path(cap),d,0,0); m=next((x for x in np.arange(0,60.1,.5) if lower(path(cap,x),b,d)<=.0005),None); r[f"ankle {d*1000:.0f} mm behind the edge"]=dict(clearance_mm=round(q[0]*1000),at_pct=round(q[1]),toe_passes_lower_by_mm=round(lower(path(cap),b,d)*1000),more_knee_deg_to_win_it_back=m,knee_peak_deg=None if m is None else round(float(path(cap,m)[3].max())),fits_the_knee=m is not None and bool(path(cap,m)[3].max()<=KNEE_ROOM))
        o["cases"][n]=dict(pitch_at_landing_deg=round(float(path(cap)[2][-1]),1),by_depth=r)
    o["verdict"]="The chain misses the height of one real step by more than the clearance itself, so it cannot say whether the toe clears. What it can say is how much lower the toe passes, and the knee bend that would win it back"; return o
def check():
    bad=[]
    def t(ok,x): print("ok  " if ok else "FAIL",x); bad.append(x) if not ok else None
    F=json.load(open(HERE+"/toes.json")); n=json.loads(json.dumps(main())); F.pop("solids_of_commit",None); t(n==F,"toes.json as stored"); m=F["chain_error_mm"]["one_step_of_the_chain_against_the_real_step"]; t(max(map(abs,m))<45,f"one step of the chain misses the real step by {m} mm: too much to judge the clearance itself, see verdict"); t(abs(F["pitch_when_standing_deg"])<4,f"standing foot is flat within {F['pitch_when_standing_deg']} deg"); return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/toes.json","w"),indent=1); print("chain error",o["chain_error_mm"],"standing pitch",o["pitch_when_standing_deg"])
    for n,c in o["cases"].items(): print(f"{n}: foot at landing {c['pitch_at_landing_deg']} deg; "+"; ".join(f"{k[6:11]}: clear {v['clearance_mm']} mm at {v['at_pct']} %, toe lower by {v['toe_passes_lower_by_mm']}, knee +{v['more_knee_deg_to_win_it_back']} (peak {v['knee_peak_deg']})" for k,v in c["by_depth"].items()))
