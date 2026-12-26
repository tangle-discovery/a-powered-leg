"""Which motor stage stays under its own published limit: level walking, then 3 and 10 floors, 80 kg, both motors in star, toes up 15.8 degrees at most.   python analysis/leg2/stage_choice.py -> stage_choice.json, a minute
n1 on our comb: the maker's network (electric.py) with losses x 1.45, so that they meet his older measured table. Whole boards (n1, x1, ODrive S1 and Pro): that table itself, loss = k0+k1 I+k2 I^2 and one resistance and one heat capacity per way of cooling,
docs/mpat.html of github.com/mjbots/moteus at 5d9c669; the ODrive rows there were measured by the maker of the moteus, not by ODrive. Nothing here is measured by us."""
import json,math,sys; sys.dont_write_bytecode=True
import numpy as np
import electric as E,drive as D
from leg import HERE
from stage_ways import toes,back,N1,FLOOR
CAP=15.8; LOSS=1.45
# 36 V; k at the board's usual switching rate; R K/W, C J/K by cooling; limits: current whole below cut, nothing at stop. size mm, g
BOARDS=dict(n1=dict(k=(1.550,.088,.016),cut=68,stop=75,size="46x46x8",g=14.6,cool=dict(bare=(11.7,10.3),his_spreader=(9.8,12.2),fan_5v=(4.1,10.3),strong_fan=(3.0,10.3))),
    x1=dict(k=(1.266,.105,.010),cut=90,stop=105,size="56x56x10",g=23.8,cool=dict(bare=(8.1,14.8),his_spreader=(8.6,14.8),fan_5v=(2.8,14.8))),
    odrive_s1=dict(k=(1.213,.153,.008),cut=95,stop=None,size="66x50",g=35,cool=dict(bare=(6.6,35.8),his_spreader=(4.7,85.8),fan_5v=(1.2,85.8))),
    odrive_pro=dict(k=(2.362,.145,.010),cut=95,stop=None,size="51x64",g=34,cool=dict(bare=(6.7,30.4),his_spreader=(5.4,71.7),fan_5v=(1.5,71.7))))
def loads(m,wiring="star-parallel"):
    c=dict(D.cases()); c["stair_up"]=toes(c["stair_up"],CAP); o={}
    for cn in("level_1.25","level_1.6","stair_up"):
        z=D.run(c[cn],m,60,90.,90.,wiring); o[cn]=dict(T=z["T"],V=float(np.mean(z["V"])),**{j:np.abs(np.asarray(z[j]["I"],float))[:-1] for j in("knee","ankle")})
    return o
def table_W(b,I): k=b["k"]; return float(np.mean(k[0]+k[1]*I+k[2]*I*I))
def whole(b,cool,L,j,air):
    R,C=b["cool"][cool]; w=table_W(b,L["level_1.25"][j]); s=table_W(b,L["stair_up"][j]); T0=air+R*w; f=lambda n:air+R*s+(T0-air-R*s)*math.exp(-n*FLOOR["strides"]*L["stair_up"]["T"]/R/C)
    return dict(level_W=round(w,1),stairs_W=round(s,1),level=round(T0),fast_level=round(air+R*table_W(b,L["level_1.6"][j])),floors_3=round(f(3)),floors_10=round(f(10)),endless=round(air+R*s))
def comb(L,j,base,air,g_top,g_back=(0.,0.),cap=0.,out=None,x=LOSS):
    """n1 on its comb. base: what the comb's feet stand on; fixed temperature, or a plate of heat capacity cap [J/K] that gives off out [W/K] to the air. Returns the board's own thermistor"""
    G,_,ga=E.network(0.); R1=E.comb(j)[1]; gt=np.full(6,g_top); gb=np.array([g_back[0],g_back[1]]*3); C=np.array([E.P["cp"]]*6+[E.P["ct"],E.P["cb"]]+[max(cap,1.)]); n=9; A=np.zeros((9,9)); A[:8,:8]=G-np.diag(G.sum(1)+ga); S=gt.sum()+1/R1
    for a in range(6):                                                                             # the comb itself is weightless: solved away
        A[a,a]-=gt[a]+gb[a]; A[a,:6]+=gt[a]*gt/S; A[a,8]+=gt[a]/R1/S+gb[a]; A[8,a]+=gt[a]/R1/S+gb[a]
    A[8,8]-=A[8,:6].sum()+(out or 0.); src=np.r_[ga*air,(out or 0.)*air]
    def P(cn,T):
        l=L[cn]; I=l[j]; W=np.mean([E.loss(i,l["V"],T[:6]+10.) for i in I[::4]],axis=0); return W*x
    fixed=out is None
    def steady(cn):
        T=np.full(9,float(base if fixed else air+10))
        for _ in range(25):
            w=np.r_[P(cn,T),0,0,0]
            if fixed: T[:8]=np.linalg.solve(A[:8,:8],-(w+src)[:8]-A[:8,8]*base)
            else: T=np.linalg.solve(A,-(w+src))
        return T,float(P(cn,T).sum())
    T,w=steady("level_1.25"); r=dict(level_W=round(w,1),level=round(T[6]),fast_level=round(steady("level_1.6")[0][6])); dt=.02; T=T.copy(); t=0.; tf=FLOOR["strides"]*L["stair_up"]["T"]; W=P("stair_up",T); r["stairs_W"]=round(float(W.sum()),1); left=None; k=0
    while t<10*tf:
        if k%50==0: W=P("stair_up",T)
        q=(A@T+src+np.r_[W,0,0,0])/C
        if fixed: q[8]=0.
        T+=dt*q; t+=dt; k+=1
        if left is None and T[6]>=68: left=round(t/tf,1)
        if abs(t-3*tf)<dt/2: r["floors_3"]=round(T[6])
    e=steady("stair_up")[0]; r.update(floors_10=round(T[6]),endless=round(e[6]),plate_after_10=round(T[8]),floors_to_68=left); return r
def main():
    o=dict(source=E.SRC,cap_deg=CAP,losses_x=LOSS,wiring="star-parallel",kg=80,floor=FLOOR,rows={}); L=loads(80); L6=loads(100); top=E.comb("knee")[0]; bk=back(); full=L["level_1.25"],L["stair_up"]
    o["temperatures_as_asked_80kg"]={x:{j:comb(L,j,60.,60.,top,x=x) for j in("ankle","knee")} for x in(1.,LOSS)}; o["temperatures_as_asked_100kg"]={x:{j:comb(L6,j,60.,60.,top,x=x) for j in("ankle","knee")} for x in(1.,LOSS)}
    # (a) how cool must the plate be, and how large: 15 W/m2K, the value of the cover's outer face while walking (0.43 W/K on 278 cm2); 1.5 mm aluminium
    for nm,g,b in(("a comb on its own plate",top,(0.,0.)),("c both faces, own plate",top,bk)):
        for j in("ankle","knee"):
            z=comb(L,j,60.,60.,g,b); y=lambda q:comb(L,j,q,q,g,b); lo,hi=-20.,68.; r={}
            for key in("level","floors_10"):
                a,c=lo,hi
                for _ in range(12):
                    m=(a+c)/2; a,c=(m,c) if y(m)[key]<68 else (a,m)
                r[key]=round(a)
            area={}
            for air in(30,40):
                a,c=1.,3000.
                for _ in range(13):
                    m=(a+c)/2; v=comb(L,j,None,air,g,b,cap=m*1e-4*.0015*2700*900,out=m*1e-4*15); a,c=(m,c) if max(v["level"],v["floors_10"])>=68 else (a,m)
                v=comb(L,j,None,air,g,b,cap=c*1e-4*.0015*2700*900,out=c*1e-4*15); area[f"air {air} C"]=dict(cm2=None if c>2900 else round(c),g=None if c>2900 else round(c*.405),**v)
            o["rows"][f"{nm}, {j}"]=dict(on_60C=z,plate_at_most=r,area=area)
    for b in BOARDS:
        for cool in BOARDS[b]["cool"]:
            for air in(30,60): o["rows"][f"{b}, {cool}, air {air}"]={j:whole(BOARDS[b],cool,L,j,air) for j in("ankle","knee")}
    json.dump(o,open(HERE+"/stage_choice.json","w"),indent=1)
    for k in("temperatures_as_asked_80kg","temperatures_as_asked_100kg"): print(k,*[f"{x} {j} {v}" for x,q in o[k].items() for j,v in q.items()],sep="\n  ")
    for k,v in o["rows"].items(): print(k,json.dumps(v))
if __name__=="__main__": main()
