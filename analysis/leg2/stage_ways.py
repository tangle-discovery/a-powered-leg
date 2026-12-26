"""Stairs overheat the ankle's motor drive. Which ways out are there, and how many kilograms and floors does each allow?   python analysis/leg2/stage_ways.py -> stage_ways.json, about two minutes
Model: the maker's (electric.py). moteus x1: same source, family 3. Nothing here is measured by us. Frame and air at 60 C; the climb starts from 20 minutes of level walking at 1.25 m/s."""
import json,math,sys; sys.dont_write_bytecode=True
import numpy as np; from numba import njit
import electric as E,drive as D
from leg import HERE
N1=dict(E.P,hf=0.)
X1=dict(rds=.00106,tc=.0064,qsw=6e-8,rjp=[4.284,3.956,4.117,3.472,4.15,4.098],tau=[.1286,.1188,.1236,.1043,.1246,.1231],gt=[45,9e-6,.03655,.006089,.001248,.005491],ga=[.001791,.02806,.01595,.006952,.01484,.01827],cp=.646,ct=.2996,cb=.7029,gtb=.1705,g0=9.651e-5,
    scale=.4194,rx=.000605,eV=4.51e-7,eVA=1.63e-8,eA2=1.834e-8,dt=7e-7,pair=[(0,1,.08442),(1,3,.04818),(2,3,.06422),(2,4,.1397),(4,5,.1203)],shunt=.0005,f=20e3,hs=(.30,.20),ls=(.85,1.20),hf=4e-6)
FLOOR=dict(steps=17,strides=8.5)                                                                  # one floor: 17 steps, this leg takes every second one: assumed
# the maker's own measured fits, docs/mpat.html of the same commit: loss = k0+k1 I+k2 I^2 at 36 V and 20 kHz; board's rise per watt
TABLE=dict(k=(1.550,.088,.016),R=dict(none=11.7,heatspreader=9.8,sink=7.2,fan_5v=4.1,best=3.0),limit_C=60.,uncooled_A=9.,cooled_A=26.)
@njit(cache=True)
def step(I,dt,sub,V,T,dj,G,Gs,ga,C,k1,rj,g1,R1,g2,Tf,Ta,n,c,lim):
    """g1: copper to the cooler on top (R1 on to the frame); g2: copper straight to the frame. Returns hottest junction of the last round, mean watts, time to lim"""
    h=dt/sub; W=np.zeros(6); m=-99.; tl=-1.; t=0.; Ws=0.
    for r in range(n):
        m=-99.; Ws=0.
        for i in I:
            i=abs(i); a=i/math.pi; q=i*i/4
            for _ in range(sub):
                for k in range(6):
                    lo=k%2; W[k]=q*(c[0]*(1+c[1]*(min(T[k]+dj[k],250.)-25))+c[2]+lo*c[3])+c[8]*(c[4]*V*a+c[5]*q)+V*a*c[8]*c[9+lo]+2*c[7]*c[8]*a+.5*c[8]*c[6]*V
                Tc=((g1*T[:6]).sum()+Tf/R1)/(g1.sum()+1/R1); q8=G@T-Gs*T+ga*(Ta-T); q8[:6]+=W+g1*(Tc-T[:6])+g2*(Tf-T[:6]); T+=h*q8/C; dj+=k1*(W*rj-dj); Ws+=W.sum(); t+=h
                x=(T[:6]+dj).max(); m=max(m,x)
                if tl<0 and x>lim: tl=t
    return m,Ws/len(I)/sub,tl
def climb(p,I,dt,V,joint,top,back=(0.,0.),n=1,T=None,dj=None,Tf=60.,Ta=60.,lim=E.LIMIT,R1=None):
    q=dict(p); G,_,ga=E.network(0.,q); C=np.array([q["cp"]]*6+[q["ct"],q["cb"]]); stiff=float((G.sum(1)/C).max()); sub=max(1,int(dt/min(.02,.5/stiff))); T=np.full(8,Ta) if T is None else T; dj=np.zeros(6) if dj is None else dj; hf=1+q["hf"]*q["f"]; g=lambda a:q["qsw"]*q["scale"]*.5*(1/a[0]+1/a[1])*hf
    c=np.array([q["rds"],q["tc"],q["rx"],q["shunt"],q["eVA"]*hf,q["eA2"]*hf,q["eV"],q["dt"],q["f"],g(q["hs"]),g(q["ls"])])
    o=step(np.asarray(I,float),dt,sub,V,T,dj,G,G.sum(1),ga,C,1-np.exp(-dt/sub/np.array(q["tau"])),np.array(q["rjp"]),np.full(6,float(top)),R1 or E.comb(joint)[1],np.array([back[0],back[1]]*3),Tf,Ta,n,c,lim); return o+(T,dj)
def back():
    """W/K from a transistor's copper through the board, the 1206 capacitors that cover its back, a 0.5 pad to a plate that is taken to be as cool as the frame. High sides sit on 16 to 18 holes, low sides on none (hw/n1/moteus_n1.brd)"""
    hole=.0015/(390*math.pi*.0003*25e-6)/17; caps=.0016/(4*17e-6); pad=.0005/(3*17e-6); return 1/(hole+caps+pad),1/(.0015/(.35*35e-6)+caps+pad)      # plating 25 um, capacitors 1.6 high at 4 W/mK, half of their 34 mm2 useful: assumed
def check():
    """does the model give the maker's published numbers? bare board, 25 C"""
    o={}; k=TABLE["k"]
    for i in(9.,26.,40.):
        m=float(E.loss(i,36.,[80.]*6).sum()); f=k[0]+k[1]*i+k[2]*i*i; o[f"loss_W_{i:g}A"]=dict(model=round(m,2),his_table=round(f,2),miss_pct=round(100*(m/f-1)))
    r=climb(N1,[9.],1.,36.,"knee",0.,n=4000,Ta=25.,Tf=25.); W=r[1]; T=r[3]; his=k[0]+k[1]*9+k[2]*81
    o["bare_9A_25C"]=dict(his_board_C=round(25+his*11.7,1),his_limit_C=60.,model_thermistor_C=round(float(T[6]),1),model_copper_C=[round(float(x),1) for x in T[:6]],his_K_W=11.7,model_K_W=round(float(T[6]-25)/W,1),model_junction_C=round(r[0],1))
    h26=k[0]+k[1]*26+k[2]*676; o["best_cooled_26A_25C"]=dict(his_board_C=round(25+3.*h26,1))
    o["what_his_heat_sink_says"]=dict(sink_and_joint_K_W=round(1/(1/7.2-1/11.7),1),ours_top_to_frame_K_W={j:round(1/6/E.comb(j)[0]+E.comb(j)[1],1) for j in("ankle","knee")},note="his number holds a still-air sink 40x40x30 as well, so his joint alone is better than that; it does not contradict ours")
    return o
def toes(c,cap):
    """stairs with the toes lifted no further than cap [deg] in the air; from landing to 20 % of the stride the ankle bends on to the measured curve under the wearer's weight"""
    if cap is None: return c
    a=np.asarray(c["ankle"],float); up=1. if np.corrcoef(a,D.demand(c,"ankle",1.)["deg"])[0,1]>0 else -1.; b=a*up; t=np.arange(101); k=np.where(t>=62,1.,np.clip(1-t/20.,0,1)); return dict(c,ankle=list(up*(b-k*np.maximum(0,b-cap))))
def share(m=80,wiring="star-parallel"):
    """how much of the ankle's ampere-squared is spent with the foot in the air, against its own helper spring"""
    I=np.asarray(D.run(D.cases()["stair_up"],m,60,90.,90.,wiring)["ankle"]["I"]); return float((I[62:]**2).sum()/(I**2).sum())
def sweep(p,wiring,top,bk=(0.,0.),ankle=1.,masses=range(60,121,10),ch=60,R1=None,cap=None):
    out={}; c=dict(D.cases()); c["stair_up"]=toes(c["stair_up"],cap)                        # a copy: cases() hands out the same dict every time
    for m in masses:
        z=D.run(c["stair_up"],m,ch,90.,90.,wiring); w=D.run(c["level_1.25"],m,ch,90.,90.,wiring); r={}
        for j in("knee","ankle"):
            t=top if np.isscalar(top) else top[j]; s=ankle if j=="ankle" else 1.
            a=climb(p,w[j]["I"],w["T"]/101,float(np.mean(w["V"])),j,t,bk,n=int(1200/w["T"]),R1=R1); b=climb(p,np.asarray(z[j]["I"])*s,z["T"]/101,float(np.mean(z["V"])),j,t,bk,n=int(1200/z["T"]),T=a[3].copy(),dj=a[4].copy(),R1=R1); g=D.gap(z,j); gl=D.gap(D.run(c["level_1.6"],m,ch,90.,90.,wiring),j)
            r[j]=dict(level_C=round(a[0]),climb_forever_C=round(b[0]),W=round(b[1],1),floors_to_140C=None if b[2]<0 else round(b[2]/z["T"]/FLOOR["strides"],1),short_Nm=round(g["short_Nm"]+(1-s)*g["peak_ask_Nm"],1),of_Nm=round(g["peak_ask_Nm"],1),fast_walk_short_Nm=round(gl["short_Nm"],1))
        out[m]=r
    return out
def head(S):
    ok=lambda v,n:all(x["floors_to_140C"] is None or x["floors_to_140C"]>=n for x in v.values()); f=lambda n:max([m for m in S if all(ok(S[k],n) for k in S if k<=m)],default=None); return dict(kg_without_end=f(1e9),kg_10_floors=f(10),kg_3_floors=f(3))
def firmware(p,wiring,m,joint="ankle",cn="stair_up",cap=None,worse=1.):
    """what the drive itself believes: its thermistor (as our comb leaves it) plus the rise of junction over thermistor in its two fixed networks, bare and with his heat spreader. It knows nothing of our comb. worse: real losses over believed ones"""
    c=dict(D.cases()); c["stair_up"]=toes(c["stair_up"],cap); z=D.run(c[cn],m,60,90.,90.,wiring); I,dt,V,n=z[joint]["I"],z["T"]/101,float(np.mean(z["V"])),int(1200/z["T"]); real=dict(p,**{k:p[k]*worse for k in("rds","rx","shunt","scale","eV","eVA","eA2","dt")})
    a=climb(real,I,dt,V,joint,E.comb(joint)[0],n=n); bare=climb(p,I,dt,V,joint,0.,n=n); sp=climb(p,I,dt,V,joint,.1,n=n,R1=5.); T6=float(a[3][6]); return dict(real_junction_C=round(a[0]),thermistor_C=round(T6),drive_believes_C=round(max(T6+x[0]-float(x[3][6]) for x in(bare,sp))),W=round(a[1],1))
def main():
    top={j:E.comb(j)[0] for j in("knee","ankle")}; d,s="delta-parallel","star-parallel"; b=back(); f15=lambda p:dict(p,f=15e3); worse=lambda p:dict(p,**{k:p[k]*1.45 for k in("rds","rx","shunt","scale","eV","eVA","eA2","dt")}); quick=dict(N1,hs=(.30,.40),ls=(.30,.20))
    ways={"as drawn: n1, delta, comb on top":(N1,d,top),"1 plate on the board's back as well":(N1,d,top,b),"3 x1, delta, comb on top":(X1,d,.10),"4a n1, 15 kHz":(f15(N1),d,top),"4b n1, gates twice as strong":(quick,d,top),"4c n1, star":(N1,s,top),"4d n1, star, 15 kHz":(f15(N1),s,top),"4c with losses x 1.45, the maker's older table":(worse(N1),s,top),"4d with losses x 1.45":(worse(f15(N1)),s,top),**{f"6 n1, {n}, toes up {q} deg at most":(N1,w,top,(0.,0.),1.,range(60,121,10),60,None,float(q)) for n,w in(("delta",d),("star",s)) for q in(12,6)},"6 star, 6 deg, losses x 1.45":(worse(N1),s,top,(0.,0.),1.,range(60,121,10),60,None,6.),"3+4 x1, star":(X1,s,.10),"5 n1, delta, ankle 75 %":(N1,d,top,(0.,0.),.75),"5 n1, delta, ankle 50 %":(N1,d,top,(0.,0.),.5)}
    o=dict(source=E.SRC,floor=FLOOR,frame_and_air_C=60,limit_C=E.LIMIT,wired_in_the_solids=D.wired(),top_W_K=top,back_W_K_high_low=b,x1_top_W_K=.10,check=check(),ankle_heat_share_in_swing=round(share(),2),ways={})
    for k,a in ways.items(): S=sweep(*a); o["ways"][k]=dict(head(S),by_kg=S); v=S[80]; print(f"{k:38s}",head(S),{j:(x["climb_forever_C"],x["floors_to_140C"],x["W"],x["short_Nm"]) for j,x in v.items()},flush=True)
    o["drive_believes"]={f"{n}, {m} kg, {j}, losses x {x}":firmware(N1,w,m,j,cap=cp,worse=x) for n,w,cp in(("delta",d,None),("star",s,None),("star, toes 6 deg",s,6.)) for m in(80,100) for j in("ankle","knee") for x in(1.,1.45)}
    o["star_losses_W"]={cn:{m:{j:firmware(N1,s,m,j,cn)["W"] for j in("ankle","knee")} for m in(60,80,100)} for cn in("level_1.25","level_1.6","stair_up")}
    json.dump(o,open(HERE+"/stage_ways.json","w"),indent=1); print(json.dumps(o["check"])); print(b,top,o["wired_in_the_solids"])
if __name__=="__main__": main()
