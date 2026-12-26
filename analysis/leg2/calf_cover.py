"""The calf as decided on 24 December: a 2 mm aluminium wall screwed to the frames' rear edges, an air gap, a carbon cover of 1 mm that carries nothing. How warm is the cover, what does the wall still take off the motors, and do the boards' plate's metal feet on the frame hurt?
python calf_cover.py            calf_cover.json, about two minutes on 4 processes
python calf_cover.py --check    one case again
Joint as its owner wrote it, a draft: flange 10 wide on a ledge, z 162 to 410, left open from 264 to 304, metal on metal. Contact of dry screwed aluminium 500 to 3000 W/m2K: assumed. Then through the flange's half width and into the wall as a fin. Gap: still air and rays; or, between z 165 and 262, the ankle guard's air blown through: either the 0.16 l/s of the older low stream or the whole stream, how much is not known.
Leg otherwise as in the last full run (solids 6a0df59, middle case, fans at full, room 30 C). The outer area is the present calf shell's for wall and cover alike. The air's lost warmth further on is not followed. Computed, nothing built."""
import sys,json,multiprocessing as mp
import numpy as np
import leg,drive as D,evening as V,heat as H,winback as W,carries as B,margins as M,touch as U,sit as I
from leg import HERE
KAL=160.; Z=.248; GAP=.003
def joint(hc):
    """W/K from both frames to the wall's mean"""
    s=0
    for L in(Z,Z-.040): s+=1/(1/(hc*L*.010)+.005/(KAL*.002*L)+.050/3/(KAL*.002*L))       # contact, half the flange, half the wall's width as a fin: a third of the way
    return s
def foot(h,k=6.7,n=6,A=96e-6): return n*A*h+6*k*np.pi/4*.003**2/.001+6/(.0015/(45*2.07e-6)+.001/(.3*8.8e-6))      # six feet 12 x 8, six pins d 3 with 1 mm free, six M2 screws with a washer under the head. Conductivities textbook, from memory
W_=lambda h:1/(1/h+.001/.3)
FEET=dict(metal=(foot(500.),foot(3000.)),**{f"glass_fibre_1_mm_pins_{n}":(foot(W_(500.),k),foot(W_(3000.),k)) for n,k in(("titanium",6.7),("stainless",16.),("hardened_steel",45.))})
SET=dict(on=False); base=H.ours
def ours(T,v=0.,trousers=None):
    G=base(T,v,trousers); now=H.ours        # heat.py writes its records on whatever H.ours is just then
    if not SET["on"]: return G
    cl=H.ENV["cloth"] if trousers is None else trousers; Tw=float(T[9]); A=H.shape()["A_calf"]; R=H.ROOM; e=1/(1/SET["wall_e"]+1/.85-1)
    def out(x):
        hc,hr=H.M.film(.3,abs(x-R),x,"plate",.85,R); hc=max(hc,H.wind(v,H.SKIN["calf_shell"])) if v and not cl else hc; q=hc+hr; return 1/(1/q+H.CLOTH) if cl else q
    def still(Tw):
        Tc=(Tw+R)/2
        for _ in range(12): u=.027/GAP+4*5.67e-8*((Tw+Tc)/2+273)**3*e; o=out(Tc); Tc=(u*Tw+o*R)/(u+o)
        return Tc,u*(Tw-Tc)
    Tc,q=still(Tw); top=Tc; lost=q*A; b=now.blown
    if SET["air"] and b:
        Ta=b["out_C"]-(b["cans_W"]-b["knee_can_W"])/b["C"]; C=min(1.14*1007*SET["air"]*1e-3,b["C"]); C=b["C"] if SET["air"]>=9 else C; part=.097/Z; n=10; a=A*part/n; d=2*GAP; V_=C/1140/(A/Z*GAP); h=H._tube(V_*d/1.7e-5,d,.097,7.54)*.0275/d; lost*=1-part; ours.air_in=Ta; t=Tc
        for _ in range(n):
            for _ in range(8): u=4*5.67e-8*((Tw+t)/2+273)**3*e; o=out(t); t=(u*Tw+h*Ta+o*R)/(u+h+o)
            lost+=a*(h*(Tw-Ta)+u*(Tw-t)); top=max(top,t); Ta+=a*h*(Tw-Ta+t-Ta)/C
    ours.cover_C=float(top); ours.shell8=float(T[8]); ours.wall_C=Tw; G["frame","calf_shell"]=G.get(("frame","calf_shell"),0.)+SET["g"]; G["stage","frame"]+=SET["feet"]
    now.src=dict(now.src or {}); dT=Tw-R
    if lost>0 and dT>.5: G["calf_shell","room"]=lost/dT
    else: G["calf_shell","room"]=0.; now.src["calf_shell"]=-lost
    return G
H.ours=ours
def rest(face,wall,n=(1,10,60,600,1800)):
    """bare skin 0.08 mm deep, C, resting on the cover for n seconds with the wall staying as warm as it is: sit.py's slab, no blood flow"""
    t=I.skin_on([(face,.027/GAP+6.,wall,0)]*99,0,0,max(n)/60); return {f"{x} s":round(t[x-1],1) for x in n}
def put(c): SET.update(c,on=c["g"]>0 or c["feet"]>0)
C0=dict(g=0.,wall_e=.85,air=0.,feet=0.); lo,hi=joint(500.),joint(3000.)
CASE={"shell as drawn today":C0,"wall and cover, poor joint":dict(C0,g=lo),"wall and cover, good joint":dict(C0,g=hi),"good joint, wall bright outside (0.2)":dict(C0,g=hi,wall_e=.2),"good joint, gap blown with 0.16 l/s":dict(C0,g=hi,air=.16),"good joint, gap blown with the whole stream":dict(C0,g=hi,air=9.),
 "good joint, wall tarnished (0.4)":dict(C0,g=hi,wall_e=.4),"good joint, bright, plate on bare metal feet":dict(C0,g=hi,wall_e=.2,feet=FEET["metal"][1]),**{f"good joint, bright, washers, pins {n}":dict(C0,g=hi,wall_e=.2,feet=FEET["glass_fibre_1_mm_pins_"+n][1]) for n in("titanium","stainless","hardened_steel")}}
def temps(j):
    n,cl=j; put(CASE[n]); SET["on"]=True if n!="shell as drawn today" else False; o=B.opt(B.ARR[B.BEST]); c=D.soft(V.CASES["level_1.25"])
    f=lambda T,v:(H.ours(T,v),dict(cover=round(ours.cover_C if SET["on"] else float(T[9]),1),wall=round(float(T[9]),1),frame=round(float(T[4]),1),guard=round(float(H.ours.guard_C),1),knee_copper=round(float(T[0]),1),ankle_copper=round(float(T[2]),1),plate=round(float(T[6]),1)))[1]
    with B.moved(B.MID):
        with W.at(o,30,cl): T=H.walk(c,80,60,dt=30.)[0]; r=dict(after_an_hour=f(T,1.25))
        with W.at(B.opt(dict(blow=0,shape={},foil=True)),30,cl):
            X=H.walk(c,80,4,T0=T.copy(),dt=30.)[0]; r["fans_fail_then_4_minutes_on"]=f(X,1.25); p=[]
            for S0 in(T,X):
                Y=S0.copy(); m=[]
                for _ in range(40): Y=H.stand(Y,1)[0]; m.append(f(Y,0.))
                p.append(max(m,key=lambda a:a["cover"]))
            r["sits_down_fans_off_warmest_cover"]=p[0]; r["fails_4_minutes_on_then_sits_warmest_cover"]=p[1]
    return n,cl,r
def kg(j):
    n,p,k=j; put(CASE[n]); SET["on"]=n!="shell as drawn today"; q=[]
    for m in(40,50,60,70,80,90,100):
        l=M.row(m,x=B.MID,push=p)[1]
        if SET["on"]: l={a:b for a,b in l.items() if a!="shells"}; l["front shells"]=ours.shell8-H.MAY["covers"]; l.update({"cover":ours.cover_C-k} if k else {})
        q.append((m,l))
    return n,p,k,B.heaviest(q)
def main():
    H.shape(); H.disc_size("ankle"); H.disc_size("knee"); H.drawn_ways(); r={n:{} for n in CASE}
    with mp.get_context("fork").Pool(4) as P:
        a=P.map_async(temps,[(n,c) for n in CASE for c in(True,False)],1); b=P.map_async(kg,[(n,p,k) for n in CASE for p in(1.2,1.51) for k in((0,60.) if n!="shell as drawn today" else(0,))],1)
        for n,c,x in a.get(): r[n]["trousers" if c else "shorts"]=x
        for n,p,k,x in b.get(): r[n][f"heaviest_kg_{p}"+("_cover_kept_under_60" if k else "")]=x
    return dict(made_from=leg.fingerprint(),kind="computed",joint_W_K=dict(poor=lo,good=hi),feet_W_K=FEET,cover_limit_C=dict(plastic_under_a_minute_as_quoted=60,a_minute_or_longer_as_quoted=44,carbon="not named in either standard"),skin_C_on_the_cover_80_kg_trousers=rest(*[r["wall and cover, good joint"]["trousers"]["after_an_hour"][k] for k in("cover","wall")]),rows=r)
def check():
    F=json.load(open(HERE+"/calf_cover.json")); H.shape(); n="wall and cover, good joint"; a=temps((n,True))[2]["after_an_hour"]["cover"]; b=F["rows"][n]["trousers"]["after_an_hour"]["cover"]; r=[(F["made_from"]==leg.fingerprint(),"calf_cover.json is from the solids as they are now"),(abs(a-b)<.5,f"cover under trousers {a} C as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/calf_cover.json","w"),indent=1,default=float); print(o["joint_W_K"],o["feet_W_K"],o["skin_C_on_the_cover_80_kg_trousers"])
    for n,x in o["rows"].items(): print("\n"+n); [print("  ",k,v) for k,v in x.items()]
