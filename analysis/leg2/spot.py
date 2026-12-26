"""The guard right over a trunnion, solved: frame sheet, air streaming down the gap, guard with its own spreading, outside film; then a hand on it. And what each cheap remedy there gives.
python spot.py            spot.json, about two minutes on 4 processes
python spot.py --check    one case again
Three layers on the frame's own outline, 2 mm grid. Frame: true thickness, heat of each drive in a ring at its trunnion, its mean held at the lump sum's. Air: enters above at z 450 and runs down to z 170, each strip by itself; elsewhere it stands. Guard: 2.0 mm carbon, over the KNEE's trunnion the clear pane, 2.2 mm (read off the solids: gaps 3.9 and 4.1 mm; the round caps stand over the joints, z 500 and 98, not here). Loads: forecast.py's last step (knee top shut, ordinary grease, brake and boards), right side with 0.42 of the guards' air. An hour level, room 30 C, trousers.
Assumed: carbon 4 W/mK along the sheet (2 and 8 tried), pane 0.2, foam 0.035, aluminium 160, graphite 1000 along; films by the textbook rule of heat.py. A remedy's patch reaches 25 mm from the trunnion's middle, a spreading sheet 40. Its effect on the frame's mean is left out. The guard outside the frame's outline is left out: high side. Computed, nothing built."""
import sys,json,multiprocessing as mp
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
import leg,heat as H,frame_metal as F,top_open as T,forecast as P,sit as I,touch as U
from leg import HERE
B=F.B; D=F.D; KG=(50,60,69,75,80,85,90,100); BASE=dict(gap=4.,e_frame=None,foam=False,sheet=0.,cap=0.,kg=4.,out=0.,film=1.)
REM={"as drawn":{},"gap 6 mm there":dict(gap=6.),"gap 8 mm there":dict(gap=8.),"bright face behind, aged 0.2":dict(e_frame=.2),"foam pad 4 mm in the gap":dict(foam=True),"aluminium 0.3 mm inside the guard":dict(sheet=160*.3e-3),"aluminium 0.8 mm inside the guard":dict(sheet=160*.8e-3),"graphite 0.1 mm inside the guard":dict(sheet=1000*.1e-3),"own cap outside, 1 mm on 2 mm of air":dict(cap=1.),"4 mm soft foam outside":dict(out=.004/.05),
 "bright face + aluminium 0.3 mm":dict(e_frame=.2,sheet=160*.3e-3),"bright face + own cap outside":dict(e_frame=.2,cap=1.),"carbon spreads 2 W/mK":dict(kg=2.),"carbon spreads 8 W/mK":dict(kg=8.)}
def solve(L,rem,hand=False):
    """L: dict(Tf mean, q per side [knee, ankle], Tin, Q l/s this side); temperatures over both trunnions"""
    w=dict(BASE,**rem); t,lo,c=F.sheet(); d=D*1000; X=lo[0]+(np.arange(t.shape[0])+.3137)*d; Z=lo[2]+(np.arange(t.shape[1])+.3137)*d; XX,ZZ=np.meshgrid(X,Z,indexing="ij"); r={j:np.hypot(XX-c[j][0],ZZ-c[j][1]) for j in F.RING}; rr=np.minimum(r["knee"],r["ankle"])
    hole=(r["knee"]<F.RING["knee"][0])|(r["ankle"]<F.RING["ankle"][0]); t=np.where(hole,np.maximum(t,.002),t); on=t>.0008; n=on.sum(); ix=-np.ones(t.shape,int); ix[on]=np.arange(n); pane=(XX>-34.5)&(XX<10.5)&(ZZ>240.5)&(ZZ<427.5); patch=rr<=25; wide=rr<=40; sw=(ZZ<450)&(ZZ>170)
    kt={"al":130.,"ti":F.TI,"mixed":np.where(ZZ>=300,130.,F.TI)}[L.get("metal","al")]*t; gt=np.where(pane,.2*.0022,w["kg"]*.002)+np.where(wide,w["sheet"],0); gap=np.where(patch,w["gap"],4.)/1000; width=.055; V=L["Q"]/1000/width/gap; de=2*gap; h=w["film"]*np.vectorize(lambda v,q:H._tube(v*q/1.65e-5,q,.235,4.86)*.0265/q)(V,de); C=1.14*1007*L["Q"]/1000/(width/D)       # W/K of one strip 2 mm wide
    ray=lambda e:4*5.67e-8*(273+L["Tf"]-5)**3/(1/e+1/.9-1); hr=np.where(patch&(w["e_frame"] is not None),ray(w["e_frame"] or .85),ray(.85)); foam=patch&w["foam"]; A=D*D
    hr=np.where(on,ray(w["e_all"]),hr) if w.get("e_all") else hr; direct=np.where(foam,.035/.004,np.where(sw,hr,hr+.027/gap)); film=np.where(foam|~sw,0.,h); ho0=L["ho"]; add=np.where(patch,(1/(.027/.002+6.) if w["cap"] else 0.)+w["out"],0.); To=np.full(t.shape,H.ROOM); hos=1/(1/ho0+add)
    if hand: hd=rr<=30; hos=np.where(hd,1/(.012/.37+add),hos); To=np.where(hd,37.,To)
    M_=[];rhs=np.zeros((3*n,2)); a=lambda i,j,v:M_.append((i,j,v)); f=np.arange(n); g=f+n; s=f+2*n; v=lambda q:np.broadcast_to(q,t.shape)[on]*A
    for K_,o in((kt,0),(gt,n)):
        for p_,q_ in((np.s_[:-1,:],np.s_[1:,:]),(np.s_[:,:-1],np.s_[:,1:])):
            m=on[p_]&on[q_]; G=2/(1/K_[p_][m]+1/K_[q_][m]); x,y=ix[p_][m]+o,ix[q_][m]+o; a(x,x,G);a(y,y,G);a(x,y,-G);a(y,x,-G)
    e=v(direct); a(f,f,e);a(g,g,e);a(f,g,-e);a(g,f,-e); e=v(film)
    for x in(f,g): a(x,x,e);a(x,s,-e)
    e2=v(hos); a(g,g,e2); rhs[g,0]+=e2*To[on]
    up=np.full(t.shape,-1); up[:,:-1]=ix[:,1:]; up=np.where(sw,up,-1)[on]; top=(up<0)|~sw[on]|np.r_[False][0]; fresh=np.where(on&sw&~np.roll(on&sw,-1,axis=1),True,False)[on]; a(s,s,2*e+C); a(s,f,-e); a(s,g,-e); ok=~fresh&(up>=0); a(s[ok],up[ok]+2*n,np.full(ok.sum(),-C)); rhs[s[~ok],0]+=C*L["Tin"]
    for b,j in enumerate(F.RING): m=on&(r[j]>=F.RING[j][0]-1)&(r[j]<=F.RING[j][1]+1); rhs[ix[m],0]+=L["q"][b]/m.sum()
    rhs[f,1]=1./n; I_=np.concatenate([np.ravel(x) for x,_,_ in M_]); J_=np.concatenate([np.ravel(x) for _,x,_ in M_]); V_=np.concatenate([np.ravel(np.broadcast_to(x,np.shape(i))) for i,_,x in M_]); S=splu(coo_matrix((V_,(I_,J_)),shape=(3*n,3*n)).tocsc()); a0,a1=S.solve(rhs[:,0]),S.solve(rhs[:,1])
    if hand: x=a0+a1*L["sink"]
    else: L["sink"]=(L["Tf"]-a0[:n].mean())/a1[:n].mean(); x=a0+a1*L["sink"]
    Tf,Tg,Ta=x[:n],x[n:2*n],x[2*n:]; face=To[on]+(Tg-To[on])*hos[on]/np.where((rr<=30)[on]&hand,1/(.012/.37),ho0); o={}
    for j in F.RING:
        m=(r[j]<=20)[on]; k=np.argmax(np.where(m,face,-9)); q=film[on][k]+direct[on][k]; o[j]=dict(face=float(face[k]),guard=float(Tg[k]),frame=float(Tf[(r[j]<=20)[on]].max()),air=float(Ta[k]),h=float(q),behind=float((film[on][k]*Ta[k]+direct[on][k]*Tf[k])/q),wide_over_minus_2K_cm2=float((m&(face>face[k]-2)).sum()*A*1e4))
    away=((rr>45)&sw)[on]; o["elsewhere"]=float(face[away].max()); o["sensor"]=float(Tf[np.argmin(((XX-LUG[0])**2+(ZZ-LUG[1])**2)[on])]); o["to_air_W"]=float(((film[on]*A)*((Tf-Ta)+(Tg-Ta))).sum()); return o
def loads(j):
    """lump sum's state for one weight, from the forecast's last step"""
    kg,knee,p,share=j[:4]; case=j[4] if len(j)>4 else "7075 as now"; air=j[5] if len(j)>5 else "shut"; R_=AIR[air]; P.NOWJ[0]=GREASE[0]; H.BRAKE["W"]=BRAKE[0]; H.D.A["P_board"]=3.6; T.NOW.clear(); T.NOW.update(R_,knee=knee) if R_ else None; F.put(case,"x"); r,l=F.M.row(kg,x=dict(B.MID,**({"inlet_x":j[6]} if len(j)>6 else {}),**XTRA),push=p,way={**({("ankle_housing","inside_air"):(0.,0.)} if R_ else {}),**WAY}); l={a:b for a,b in l.items() if a not in("shells","guard")}; l["front shells"]=F.K.ours.shell8-H.MAY["covers"]; l["cover"]=F.K.ours.cover_C-60.
    TW=F.TW[0]; near=[float(x) for x in F.ours.near]; Tm=STATE["Tf"]; mean=STATE["guard"]; return dict(kg=kg,metal=F.CASE[case][0],guard_mean=mean,Tf=Tm,q=[float(x)/2 for x in F.ours.q],Tin=STATE["into"],Q=(R_["total"]*R_["share"] if R_ else STATE["Q"])*share,ho=STATE["ho"],scaled=30+(mean-30)/max(Tm-30,1)*(max(near)-30),limits={a:float(b) for a,b in l.items()},**TW)
AIR={"shut":dict(T.RUN["shut"]),"open, corrected":dict(T.RUN["open"],G=.10,s=.3),"shut, corrected":dict(T.RUN["shut"],s=.6),"all air behind the guards, old sum":None}
BRAKE=[3.8]; GREASE=["ordinary"]; LUG=tuple(float(leg.verts("boards","heat_lug")[0][:,k].mean()) for k in(0,2)); XTRA={}; WAY={}; STATE={}; over_=B.over
def over(Tn,*a,**k):
    x=over_(Tn,*a,**k); b=H.ours.blown; STATE.update(Q=float(b["C"])/1.148,Tf=float(Tn[4]),guard=float(H.ours.guard_C),into=float(b["into_the_guards_C"]),ho=float(H.ours_out(55.))); return x
B.over=over; F.B.over=over
def job(j):
    knee,p,share=j; Ls=[loads((k,knee,p,share)) for k in KG]; o={}
    for n,rem in REM.items():
        q=[];at={}
        for L in Ls:
            s=solve(L,rem); hot={i:s[i]["face"] for i in F.RING}; q.append((L["kg"],{**L["limits"],"knee spot":hot["knee"]-60,"ankle spot":hot["ankle"]-60,"rest of the guard":s["elsewhere"]-60}))
            if L["kg"] in(69,80):
                y=solve(L,rem,True); a={"scaled as before":round(L["scaled"],1),"frame mean":round(L["Tf"],1),"elsewhere on the guard":round(s["elsewhere"],1)}
                for i in F.RING:
                    z=s[i]; extra=(0 if not REM[n].get("cap") else 1/(.027/.002+6.))+REM[n].get("out",0.); t=I.skin_on([(z["face"],1/(1/z["h"]+extra),z["behind"],0)]*60,0,0,10); a[i]=dict(face_in_air=round(z["face"],1),guard_beneath=round(z["guard"],1),frame=round(z["frame"],1),air=round(z["air"],1),face_under_a_hand_settled=round(y[i]["face"],1),skin_1_s=round(t[0],1),skin_60_s=round(t[59],1),skin_10_min=round(t[599],1),within_2_K_cm2=round(z["wide_over_minus_2K_cm2"],1))
                at[L["kg"]]=a
        v=[max(l.values()) for _,l in q]; i=next((k for k in range(len(v)) if v[k]>=0),None); o[n]=dict(kg=round(q[i-1][0]-(q[i][0]-q[i-1][0])*v[i-1]/(v[i]-v[i-1]),1) if i else (0 if i==0 else 100),bites=max(q[i][1],key=q[i][1].get) if i is not None else None,at=at)
    return j,o
METAL=("7075 as now","7075, 36 cm3 more a side","titanium all, rear wall too","titanium below z 300, wall titanium","titanium, wall aluminium, foil 1 W/K a drive to it")
def metal(j):
    """the frame's metals again, with the spot solved instead of scaled; knee can as today, right side"""
    n,p=j; q=[]; at={}
    for m in KG:
        L=loads((m,1.,p,.42,n)); s=solve(L,{}); q.append((m,{**L["limits"],"knee spot":s["knee"]["face"]-60,"ankle spot":s["ankle"]["face"]-60,"rest of the guard":s["elsewhere"]-60}))
        if m in(69,80): at[m]=dict(knee_copper=L["knee_copper"],ankle_copper=L["ankle_copper"],knee_spot=round(s["knee"]["face"],1),ankle_spot=round(s["ankle"]["face"],1),scaled=round(L["scaled"],1),frame_hottest=round(max(s[i]["frame"] for i in F.RING),1))
    v=[max(l.values()) for _,l in q]; i=next((k for k in range(len(v)) if v[k]>=0),None); return j,dict(kg=round(q[i-1][0]-(q[i][0]-q[i-1][0])*v[i-1]/(v[i]-v[i-1]),1) if i else 0,bites=max(q[i or 0][1],key=q[i or 0][1].get),at=at)
def top(j):
    """knee top open or shut again, with the spot solved and the air helper's corrected ankle can; right side"""
    air,knee,p,inlet=j; q=[]; at={}
    for m in KG:
        L=loads((m,knee,p,.42,"7075 as now",air,inlet)); s=solve(L,{}); q.append((m,{**L["limits"],"knee spot":s["knee"]["face"]-60,"ankle spot":s["ankle"]["face"]-60,"rest of the guard":s["elsewhere"]-60}))
        if m in(69,80): at[m]=dict(knee_copper=L["knee_copper"],ankle_copper=L["ankle_copper"],knee_spot=round(s["knee"]["face"],1),ankle_spot=round(s["ankle"]["face"],1),elsewhere=round(s["elsewhere"],1))
    v=[max(l.values()) for _,l in q]; i=next((k for k in range(len(v)) if v[k]>=0),None); return j,dict(kg=round(q[i-1][0]-(q[i][0]-q[i-1][0])*v[i-1]/(v[i]-v[i-1]),1) if i else 0,bites=max(q[i or 0][1],key=q[i or 0][1].get),at=at)
TOP=[(a,k,p,1.) for a,k in(("all air behind the guards, old sum",1.),("open, corrected",1.),("open, corrected",0.),("shut, corrected",1.),("shut, corrected",0.)) for p in(1.2,1.51)]+[("open, corrected",0.,p,2.) for p in(1.2,1.51)]
def doubt():
    """the spot at 80 kg, knee can without air, right side, with other films, air and grids of trust"""
    L=loads((80,0.,1.2,.42)); o={}
    for n,x in(("films as they are",1.),("films x 0.7",.7),("films x 1.4",1.4)): s=solve(L,dict(film=x)); o[n]={i:round(s[i]["face"],1) for i in F.RING}|{"elsewhere":round(s["elsewhere"],1)}
    s=solve(dict(L,Tin=L["Tin"]+5),{}); o["air 5 K warmer, frame's mean the same"]={i:round(s[i]["face"],1) for i in F.RING}; o["lump sum's guard"]=round(L["guard_mean"],1); return o
nm=lambda k,p,s:f"knee can {'as today' if k else 'without air'}, {p} Nm/kg, {'right' if s<.5 else 'left'} side"
def main():
    F.ready()
    with mp.get_context("fork").Pool(4) as Po: r={nm(*j):x for j,x in Po.imap(job,[(k,p,s) for k in(1.,0.) for p in(1.2,1.51) for s in(.42,.58)],1)}; m={f"{n}, {p} Nm/kg":x for (n,p),x in Po.imap(metal,[(n,p) for n in METAL for p in(1.2,1.51)],1)}; tp={f"{a}, knee can {'as today' if k else 'without air'}{', inlet 10 K over the room' if i>1 else ''}, {p} Nm/kg":x for (a,k,p,i),x in Po.imap(top,TOP,1)}
    return dict(made_from=leg.fingerprint(),kind="computed",rows=r,metals=m,top=tp,doubt=doubt())
def check():
    X=json.load(open(HERE+"/spot.json")); F.ready(); L=loads((80,1.,1.2,.42)); a=solve(L,{})["ankle"]["face"]; b=X["rows"][nm(1.,1.2,.42)]["as drawn"]["at"]["80"]["ankle"]["face_in_air"]; r=[(X["made_from"]==leg.fingerprint(),"spot.json is from the solids as they are now"),(abs(a-b)<.3,f"over the ankle's trunnion {a:.1f} C as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/spot.json","w"),indent=1,default=float)
    print(o["doubt"]); [print(k,v) for q in("metals","top") for k,v in o[q].items()]
    for n,x in o["rows"].items():
        print("\n"+n)
        for k,y in x.items(): z=y["at"][80]; print(f"  {k:38s} {y['kg']} {y['bites']} | 80 kg knee {z['knee']['face_in_air']} ankle {z['ankle']['face_in_air']} rest {z['elsewhere on the guard']} scaled {z['scaled as before']}")
