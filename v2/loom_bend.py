"""python v2/loom_bend.py [cable ...]     bends the knee 0 to 120 degrees and turns the ankle 20 down to 20 up, and follows every cable whose ends move apart.
Each cable keeps its drawn length (v2/loom_ways.json, written by loom.py). In small turns its ends go where the thigh, the drives or the load cell take them; the cable settles by its own stiffness, clear of all solids in that pose.
It passes when, in every pose: the length is kept within 0.5 %, or 0.3 mm for short ones; the bundle bends no tighter than 3 times its thickness; near a plug no tighter than 3 times one wire; it keeps out of every solid, and out of every other cable as drawn at rest (cables that swing with the same drive are not compared with each other).
Spare: drawn length less the straight line between its ends in the worst pose. Not judged: weight, inertia, friction, wear and the number of bends a wire lasts. How far a loop stands out behind is printed.
Nothing here has been built. About a minute. Writes v2/loom_bend.json; exit code 0 only if all pass."""
import sys,os,json,time
_h=os.path.dirname(os.path.abspath(__file__)); sys.path.append(_h); import loom_route as W, numpy as np
t0=time.time(); C=json.load(open(_h+"/loom_ways.json"))["cables"]; F=W.Field(skip=("loom",)); out=[]; bad=0
KN=dict(knee=[(k,0.) for k in range(0,121,8)],ankle_down=[(0.,-a) for a in range(0,21,4)],ankle_up=[(0.,a) for a in range(0,21,4)])
for c in C:
    if len(sys.argv)>1 and c["id"] not in sys.argv[1:]: continue
    ga,gb=c["moves"]
    if ga==gb: continue
    P=np.array(c["path"]); L0=W.length(P); od,d=c["thick"],c["wire"]; one=c["n"]==1; R=3.2*od if not one else 3.3*d; Rb=3.3*d+(not one)*od*.3; brk=c["loose"]; u=lambda v:v/np.linalg.norm(v); dA,dB=u(P[1]-P[0]),u(P[-2]-P[-1]); g={ga,gb}
    hold=[int(np.linalg.norm(P-np.array(q),axis=1).argmin()) for q in c.get("held",[])]; hold=[i+j for i in hold for j in(-1,0,1)]
    for nm,poses in KN.items():
        if ("knee" in nm)!=bool(g&{"thigh","kbody","krod"}): continue
        Q=P; w=dict(cable=c["id"],move=nm,length=round(L0,1),bundle_min=9e9,ends_min=9e9,gap=9e9,stretch=0.,spare=9e9,back=0.,at={})
        still=[(np.array(o["path"]),(o["thick"]+od)/2,o["id"]) for o in C if o["id"]!=c["id"] and not (set(o["moves"])&g)-{"shank"}]; w["cable_gap"]=9e9
        for p in poses:
            a,b=W.moved(ga,p,P[0]),W.moved(gb,p,P[-1])
            if p!=poses[0]: Q=W.settle(F,Q,a,W.turned_dir(ga,p,dA),b,W.turned_dir(gb,p,dB),od/2,R,p,L0,hold=hold,Rb=Rb,brk=brk)
            r,gp,at,who=W.report(F,Q,od/2,p); v=dict(bundle_min=W.radius(Q,skip=brk),ends_min=W.radius(Q),gap=gp,spare=L0-float(np.linalg.norm(a-b)))
            for k,x in v.items():
                if x<w[k]: w[k]=round(float(x),2); w["at"][k]=[p[0] or p[1],*(at if k=="gap" else [])]
            q=W.resample(Q,int(L0))[12:-12]
            for o,ro,oi in still:
                m=np.linalg.norm(q[:,None]-W.resample(o,int(W.length(o)))[None],axis=2); x=float(m.min())-ro
                if x<w["cable_gap"]: w["cable_gap"]=round(x,2); w["at"]["cable_gap"]=[p[0] or p[1],oi,*q[m.min(1).argmin()].round(0).tolist()]
            w["stretch"]=max(w["stretch"],round(abs(W.length(Q)/L0-1)*100,2)); w["back"]=round(min(w["back"],float(Q[:,0].min())),1)
        need=3*od if not one else 3*d; w["bundle_needs"],w["ends_need"]=round(need,1),round(3*d,1); w["ok"]=bool(w["bundle_min"]>=need and w["ends_min"]>=3*d and w["gap"]>-.1 and w["cable_gap"]>-.1 and w["stretch"]*L0/100<max(.3,.005*L0) and w["spare"]>0); bad+=not w["ok"]; out.append(w)
        print("ok  " if w["ok"] else "FAIL",f'{w["cable"]:15s}{nm:11s} {w["length"]:.0f} mm long, spare {w["spare"]:.0f}; tightest bundle {w["bundle_min"]:.1f} (needs {w["bundle_needs"]}), at a plug {w["ends_min"]:.1f} (needs {w["ends_need"]}); least gap {w["gap"]:.2f}, to a cable {w["cable_gap"]:.2f}; stretch {w["stretch"]} %; furthest back x {w["back"]:.0f}; worst at {w["at"]}',flush=True)
if len(sys.argv)<2: json.dump(out,open(_h+"/loom_bend.json","w"),indent=1)
print(f"{len(out)} moves of {len({w['cable'] for w in out})} cables, {bad} fail, {time.time()-t0:.0f} s"); sys.exit(bad>0 or not out)
