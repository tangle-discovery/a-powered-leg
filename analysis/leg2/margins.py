"""How much room the chosen air way has: unlucky films, a weaker block, less air, warmer air, no strap, a dead blower, and which assumption costs most.
python margins.py            margins.json, a few minutes
python margins.py --check    the stored file, first row
One line for all the air (lead, 24 December): in at the front, under trousers 5 K warmer than the room; stages' ribbed block; knee can and frames' inner faces; half behind each guard from z 460 to 155, a little further down round the ankle ear; ankle can; out at the heel. 8 mm of still gap round the knee disc. 1.0 l/s. Case: 80 kg, 1.2 Nm/kg, long trousers, room 30 C, unbroken hour at 1.25 m/s, stage losses x 1.45. No copper strap. Computed, nothing built."""
import sys,json
import numpy as np
import leg,drive as D,heat as H,evening as V,winback as W,carries as B
from leg import HERE
BL=dict(W._S); KGS=(50,60,70,80,90,100,110,120)
FILMS=dict(film_x=.7,field_x=.7,inner_h=.5,inner_air=.7,film=.75,cloth=1.6,emissivity=.85,inlet_x=2.,foil_x=1.5); ALL=dict(FILMS,flow_x=.7,board_K_W=1.4,drag_still=1.25,drag_speed=3.,needle=2.,screw_mu=1.6,winding_to_can=1.5,can_to_frame=1.4,brake_W=2.25)
def row(kg=80,q=1.0,x=None,shape=None,way=None,push=1.2,room=30,cloth=True):
    c=V.CASES["level_1.25"]; c=D.soft(c) if push==1.2 else c; o=B.opt(dict(foil=True,blow=q,shape={**BL,**(shape or {})}),x)
    with B.moved(x):
        with W.at(o,room,cloth):
            H.WHATIF.update(way or {}); T=H.walk(c,kg,60,dt=30.)[0]; l,face=B.over(T,o,c,kg,1.25); r=H.ours.blown
            return dict(winding=round(float(max(T[0],T[2]))),frame=round(float(T[4])),guard=round(float(face)),field=round(float(T[6])),shells=round(float(max(T[8],T[9]))),board_room_K=round(-float(l["board"])),air_out_C=round(float(r["out_C"]),1) if r else None,**({k:(round(float(r[k]),1) if r[k] is not None else None) for k in("into_the_guards_C","guard_swept_C","guard_unswept_C","guard_low_C","field_W","frame_W","cans_W","inner_face_W","Pa")} if r else {}),holds=bool(max(l.values())<=0),worst=max(l,key=l.get),over_K=round(float(max(l.values())),1)),l
def kg(**k): return B.heaviest([(m,row(m,**k)[1]) for m in KGS])
def one_at_a_time():
    """each assumed number alone at either end of its bounds (carries.SPREAD): heaviest kg at 1.2 Nm/kg, largest loss first"""
    o={}
    for n,(a,b) in B.SPREAD.items(): o[n]={str(round(v,2)):kg(x={n:v})["kg"] for v in(a,b)}
    m=kg()["kg"]; return dict(middle_kg=m,**dict(sorted(o.items(),key=lambda t:min(t[1].values()))))
def lining():
    """calf shell at 80 kg with unlucky films: what reaches it, and what a foil or a lining behind it wins. Foil: dusty, emissivity 0.1 assumed; foam 2 mm of 0.035 W/m K, 100 kg/m3, assumed"""
    A=H.shape()["A_calf"]; e=H.EPS[H.FACE["covers"]]; pr=lambda x:1/(1/.85+1/x-1); rad=pr(.1)/pr(e); R={}
    def go(way):
        o=B.opt(dict(foil=True,blow=1.0,shape=BL),FILMS); c=D.soft(V.CASES["level_1.25"])
        with B.moved(FILMS):
            with W.at(o,30,True):
                H.WHATIF.update(way); T=H.walk(c,80,60,dt=30.)[0]; G=H.ours(T,1.25); i=H.IX; f=lambda a:round(float(G.get((a,"calf_shell"),G.get(("calf_shell",a),0.))*(T[i[a]]-T[i["calf_shell"]])),2)
                return dict(calf_shell=round(float(T[9]),1),front_shells=round(float(T[8]),1),ankle_winding=round(float(T[2]),1),inside_air=round(float(T[7]),1),guard=round(float(H.ours.guard_C),1),W_into_the_calf_shell={a:f(a) for a in("ankle_housing","knee_housing","inside_air")}),G[("calf_shell","inside_air")]
    R["as it is"],g=go({}); foil={(j+"_housing","calf_shell"):(rad,0) for j in("ankle","knee")}; foam={("calf_shell","inside_air"):(1/(1+g/(A*.035/.002)),0)}
    R["bright foil inside"]=go(foil)[0]; R["2 mm foam inside"]=go({**foam})[0]; R["foil on 2 mm foam"]=go({**foil,**foam})[0]; R["grams"]=dict(foil_0_05_mm=round(A*.05e-3*2.7e6,1),foam_2_mm=round(A*.002*1e5,1)); return R
def still_top():
    """hottest place of a guard no air sweeps, C, beside a frame as warm as it gets with the line swept only from z 400 to 155, 80 kg; wider gap, a second thin skin 3 mm further out, a bright inner face. Closed gaps; the frame's warmth held"""
    r=row(shape=dict(high=.245,zones=False))[0]; Tf=float(r["frame"]); f={}
    with W.at(B.opt(dict(foil=True,blow=1.0,shape=BL)),30,True):
        out=lambda x:H.ours_out(x)
        for g in(.004,.005,.006,.008): f[f"gap {g*1000:.0f} mm"]=H.guard(Tf,out,g,True)[0]
        H.FLOW["still_in"]=.25; f["gap 4 mm, bright inside, no pane there"]=H.guard(Tf,out,.004,True)[0]; H.FLOW["still_in"]=.9
        lo,hi=30.,Tf                                                                       # the inner skin's warmth: what reaches it leaves over the second gap and the outer skin
        for _ in range(30):
            T1=(lo+hi)/2; k=H.gap_film(.004,Tf,T1,True); a=(4*5.67e-8*((Tf+T1)/2+273)**3*H._rays()+k[1])*(Tf-T1); T2,b=H.guard(T1,out,.003,True); lo,hi=(T1,hi) if a>b else (lo,T1)
        f["second skin 3 mm outside a 4 mm gap"]=T2
    return dict(frame_C=Tf,**{k:round(float(v),1) for k,v in f.items()})
def as_far_off(watts):
    """fans at full speed: the loss our sum misses on a published knee, put into ours as heat, watts at 72.5 kg and growing with the wearer: heaviest kg at 1.51 and 1.2"""
    o={}
    for w in("winding","stage"):
        for n,x in(("middle",B.MID),("unlucky films",dict(FILMS,**B.MID))):
            r=[]
            for p in D.PUSH:
                q=[]
                for m in KGS:
                    H.EXTRA[w]=watts*m/72.5; H._Q.clear(); q.append((m,row(m,push=p,x=x)[1]))
                r.append(B.heaviest(q))
            o[f"into the knee's {'motor' if w=='winding' else 'drive board'}, {n}"]=r; H.EXTRA[w]=0.; H._Q.clear()
    return dict(watts_at_72_kg=watts,heaviest_kg=o)
def flow_for(**k):
    """l/s at which the row holds"""
    f=lambda q:max(row(q=q,**k)[1].values()); 
    if f(8.)>0: return None
    a,b=.3,8.
    for _ in range(9): m=(a+b)/2; a,b=(a,m) if f(m)<=0 else (m,b)
    return round(b,1)
def dead(kg=80,push=1.2,case="level_1.25",help=1.):
    """minutes from the stop of both fans, which ran at full speed, until the first board reads 68 and 75; help: share of the ankle motor's peak current left from the moment it stops"""
    c=V.CASES[case]; l=V.CASES["level_1.25"]; c,l=(D.soft(c),D.soft(l)) if push==1.2 else (c,l); o=B.opt(dict(foil=True,blow=1.0,shape=BL))
    with B.moved(B.MID),W.at(o,30,True): T=H.walk(l,kg,60,dt=30.)[0]; z=D.run(l,kg,60,90.,90.,V.STAR); r={j:W.reads(o,j,D.mean(z[j]["Pst"]),T) for j in("knee","ankle")}
    o=B.opt(dict(foil=True,blow=0,shape={})); out=dict(at_the_stop_C=round(float(max(r.values()))),nearest_cell_at_the_stop_C=round(H.near_cell(T),1)); P=dict(knee=1.,ankle=help); z=D.run(c,kg,60,90.,90.,V.STAR,peak=P); C=np.array([H.shape()["C"][n] for n in H.NODE]); dt=5.
    with W.at(o,30,True):
        for k in range(1,1441):
            if k%6==1: A,b=H.matrix(H.ours(T,.5 if case=="stair_up" else 1.25)); S=np.linalg.inv(np.diag(C/dt)+A); q=H.watts(c,kg,T,V.STAR,60,peak=P)[0]
            T=S@(C/dt*T+b+q); r={j:r[j]+(1-np.exp(-dt/V.TAU))*(W.reads(o,j,D.mean(z[j]["Pst"]),T)-r[j]) for j in r}
            for x in(68,75):
                if max(r.values())>=x: out.setdefault(f"min_to_{x}",round(k*dt/60,1))
            if H.near_cell(T)>=H.PACK_MAY: out.setdefault("min_to_60_at_the_nearest_cell",round(k*dt/60,1))
            if "min_to_75" in out and ("min_to_60_at_the_nearest_cell" in out or k*dt/60>max(10,3*out["min_to_75"])): out.setdefault("nearest_cell_C_then",round(H.near_cell(T),1)); break
    return out
def endless(kg=80):
    """what can go on without end with the fan dead: share of the ankle motor's peak current that keeps every limit at each speed, helper spring always there; the hottest things then"""
    o=B.opt(dict(foil=True,blow=0,shape={})); out={}
    for cn,v in(("level_1.25",1.25),("level_0.8",.8)):
        c=D.soft(V.CASES[cn])
        def f(s):
            with W.at(o,30,True):
                T=H.walk(c,kg,240,v=v,dt=60.,peak=dict(knee=1.,ankle=max(s,.02)))[0]; z=D.run(c,kg,60,90.,90.,V.STAR,peak=dict(knee=1.,ankle=max(s,.02))); H.ours(T,v); return dict(board=max(W.reads(o,j,D.mean(z[j]["Pst"]),T) for j in("knee","ankle"))-68,winding=max(T[0],T[2])-H.LIM,guard=H.ours.guard_C-60,shells=max(T[8],T[9])-53),V.worst(z,"ankle")
        def best(keys):
            g=lambda s:max(f(s)[0][k] for k in keys)
            if g(0.)>0: return dict(share=None,over_K_with_motor_off=round(float(g(0.)),1),first=max(keys,key=lambda k:f(0.)[0][k]))
            a,b=0.,1.
            for _ in range(7): m=(a+b)/2; a,b=(m,b) if g(m)<=0 else (a,m)
            return dict(share=round(a,2),ankle_gives_Nm=f(a)[1]["given_there_Nm"],ankle_asked_Nm=f(a)[1]["peak_asked_Nm"])
        out[cn]=dict(boards_and_windings=best(("board","winding")),every_limit=best(("board","winding","guard","shells")))
    c=D.soft(V.CASES["level_1.25"]); C=np.array([H.shape()["C"][n] for n in H.NODE])
    def over(f):
        """boards while walking, after hours of walking the share f of the time and standing the rest"""
        with W.at(o,30,True):
            T=np.full(H.NL,50.); z=D.run(c,kg,60,90.,90.,V.STAR); idle=np.zeros(H.NL); idle[7]=D.A["P_board"]+H.BRAKE["W"]*0; idle[6]=2*D.stage()["P_idle"]*1.45
            for _ in range(40): Am,b=H.matrix(H.ours(T,1.25*f)); T=.5*T+.5*np.linalg.solve(Am,b+f*H.watts(c,kg,T,V.STAR,60)[0]+(1-f)*idle)
            return max(W.reads(o,j,D.mean(z[j]["Pst"]),T) for j in("knee","ankle"))-68
    a,b=0.,1.
    for _ in range(7): m=(a+b)/2; a,b=(m,b) if over(m)<=0 else (a,m)
    out["share_of_the_time_walking_at_1.25_with_full_help"]=round(a,2); return out
def main():
    H.shape(); o=dict(made_from=leg.fingerprint(),kind="computed",case="80 kg, 1.2 Nm/kg, trousers, 30 C, an hour, 1.0 l/s",bounds=ALL); R=lambda **k:row(**k)[0]
    o["as_chosen"]=dict(R(),heaviest_kg=kg(),heaviest_kg_at_1_51=kg(push=1.51)); print("chosen",o["as_chosen"],flush=True)
    LUCK=dict(lucky=dict(film_x=1.4,field_x=1.4,inner_h=1.7,inner_air=1.4,film=1.4,cloth=.6,emissivity=1.1,inlet_x=.6,foil_x=.5),middle={},unlucky_films=FILMS); o["block"]={}
    for g in(.5,.75,1.):
        for n,x in LUCK.items():
            y=dict(x,field_x=x.get("field_x",1.)*g); o["block"][f"stages' block at {g} of its solved W/K, {n}"]=dict(row(x=y)[0],heaviest_kg=[kg(x=y,push=p) for p in D.PUSH]); print(g,n,o["block"][f"stages' block at {g} of its solved W/K, {n}"],flush=True)
    o["unlucky_films_together"]=dict({f"{q} l/s":R(q=q,x=FILMS) for q in(1.0,1.3,2,3)},holds_from_l_s=flow_for(x=FILMS),heaviest_kg_at_1_0={str(p):kg(x=FILMS,push=p) for p in D.PUSH}); o["everything_unlucky"]=dict({f"{q} l/s":R(q=q,x=ALL) for q in(1.0,1.3,3)},heaviest_kg_at_1_0=kg(x=ALL)); print("unlucky",o["unlucky_films_together"],"\\n",o["everything_unlucky"],flush=True)
    o["with_the_strap_0.2_W_K"]=R(way={("ankle_housing","calf_shell"):(1,.2)}); print("strap",o["with_the_strap_0.2_W_K"],flush=True)
    o["flow"]={str(q):dict(R(q=q),heaviest_kg=[kg(q=q,push=p) for p in D.PUSH]) for q in(.6,.8,1.,1.3,1.6,2.)}; print("flow",o["flow"],flush=True)      # a filter half clogged is a smaller flow; which, the fan's curve says
    o["inlet"]={}
    for t in(30,35,40,45): r=R(shape=dict(inlet_K=t-30.,inlet_cloth_K=0.)); o["inlet"][str(t)]=dict(r,share_drawn_in_again=round((t-30)/max(r["air_out_C"]-30,.1),2))
    a,b=0.,30.
    for _ in range(8): m=(a+b)/2; a,b=(m,b) if row(shape=dict(inlet_K=m,inlet_cloth_K=0.))[0]["holds"] else (a,m)
    r=R(shape=dict(inlet_K=a,inlet_cloth_K=0.)); o["inlet"]["most"]=dict(r,inlet_C=round(30+a,1),share_drawn_in_again=round(a/(r["air_out_C"]-30),2)); print("inlet",o["inlet"],flush=True)
    o["one_at_a_time"]=one_at_a_time(); print("one",o["one_at_a_time"],flush=True); o["calf_shell"]=lining(); print("lining",o["calf_shell"],flush=True)
    t=V.CASES["stair_up"]["T"]; o["flight_of_ten_steps_min"]=dict(stride_s=round(float(t),2),step_over_step=round(5*t/60,2),one_foot_always_first=round(10*t/60,2),note="stride of able people on the stair, from the case; the second assumes the same stride for every step"); print(o["flight_of_ten_steps_min"],flush=True)
    o["still_top"]=still_top(); print("still",o["still_top"],flush=True)
    z=W.swing_check(); w=max(v["missing_W"] for k,v in z.items() if k.startswith("1.2") and "their" in k); o["missing_as_in_a_published_knee"]=dict(as_far_off(w),check=z); print("missing",o["missing_as_in_a_published_knee"],flush=True)
    o["fan_dead"]=dict(level=dead(),stairs=dead(case="stair_up"),level_100=dead(100),level_half_help=dead(help=.5),stairs_half_help=dead(case="stair_up",help=.5),level_ankle_off=dead(help=.02),stairs_ankle_off=dead(case="stair_up",help=.02),without_end=endless()); print("dead",o["fan_dead"],flush=True); return o
def check():
    F=json.load(open(HERE+"/margins.json")); a=row()[0]; r=[(F["made_from"]==leg.fingerprint(),"margins.json is from the solids as they are now"),(abs(a["frame"]-F["as_chosen"]["frame"])<=1,f"chosen way: frame {a['frame']} C as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/margins.json","w"),indent=1,default=float)
