"""python analysis/leg2/after_walk.py     which warmth of the side frame's bead tells that the guard is cool enough to rest on, and what the fans' run after a walk costs. Writes after_walk.json, three minutes; states.py reads it. The sums are those of sit.py; computed, nothing built."""
import json,os; H=os.path.dirname(os.path.abspath(__file__))
if __name__=="__main__":
    import sit; sit.H.shape(); R={}
    for kg,c in((80,True),(69,True),(80,False),(69,False)):
        for f in(True,False):
            w,r=sit.cool(kg,c,f,75); at=lambda x: next(((round(q[3],1),i*sit.STEP/60) for i,q in enumerate(r) if q[0]<=x and all(p[0]<=x for p in r[i:])),(None,None)); R[sit.nm(kg,c,f)]={str(x):dict(frame_C=at(x)[0],minutes=at(x)[1]) for x in(48,43)}; print(sit.nm(kg,c,f),R[sit.nm(kg,c,f)],flush=True)
    low={x:min(v[x]["frame_C"] for v in R.values() if v[x]["frame_C"]) for x in("48","43")}; m=max(v["43"]["minutes"] for k,v in R.items() if "at full" in k); W=4.08; day=json.load(open(H+"/standby.json"))["day"]["P26A (drawn)"]; use=day["usable_Wh"]; walk=sum(day["walking_2h_Wh"])/4
    o=dict(about=__doc__.split("     ")[1],rows=R,frame_bead_C_when_the_guard_is_surely_under=low,longest_with_fans_full_min=m,fans_full_W=W,energy_Wh=round(W*m/60,1),percent_of_a_pack=round(100*W*m/60/use,1),minutes_of_walking_it_costs=round(W*m/walk,1),walking_W=walk,half_speed=dict(W=round(W/8,2),dB_less=15,why="laws of similar fans, fans.py: watts with the cube, noise 50 log of the speed"))
    json.dump(o,open(H+"/after_walk.json","w"),indent=1); print({k:v for k,v in o.items() if k!="rows"})
