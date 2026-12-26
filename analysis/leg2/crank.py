"""python analysis/leg2/crank.py     knee crank 54, 58, 62 mm with screw leads 4, 4.4, 5: strides, screw force, stroke, swing of the drive, motor speed. Same direction of the crank, same trunnion. Star motors, windings 90 C, no current against the magnets. Half a minute. Writes crank.json."""
import sys,os,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import numpy as np, drive as D
import drivejoints as J
D.A["weaken"]=0.; C=D.cases(); G=D.geometry()["knee"]; o=dict(note=__doc__,rows=[])
def way(c):
    a=np.radians(G["crank_dir_deg"]+D.np.arange(0,121.)); s=1 if abs(D.reach("knee",60.,dict(crank_mm=G["crank_mm"]))*1000-D.arm("knee",60.)[1])<.1 else -1; a=np.radians(G["crank_dir_deg"]+s*np.arange(0,121.)); x=G["axis"][0]+c*np.cos(a)-G["trunnion"][0]; z=G["axis"][1]+c*np.sin(a)-G["trunnion"][1]; l=np.hypot(x,z); t=np.degrees(np.unwrap(np.arctan2(x,z))); return l,t-t[0]
W=J.loads(); base=D.reach("knee",32.,dict(crank_mm=G["crank_mm"]))
for c in(G["crank_mm"],58.,62.):
    l,t=way(c); k=base/D.reach("knee",32.,dict(crank_mm=c))
    for lead in(4.,4.4,5.):
        r=dict(crank_mm=round(c,1),lead_mm=lead,eye_circle_adds_mm=round(c-G["crank_mm"],1),stroke_mm=round(float(l.max()-l.min()),1),longest_mm=round(float(l.max()),1),shortest_mm=round(float(l.min()),1),swing_deg=[round(float(t.min()),1),round(float(t.max()),1)],arm_at_0_32_60_90_120=[round(1000*float(D.reach("knee",q,dict(crank_mm=c))),1) for q in(0.,32.,60.,90.,120.)],stumble_push_N=round(W["push_stumble"]*k),still_60_Nm=round(float(D.still("knee",60.,wiring="star-parallel",g=dict(lead_mm=lead,crank_mm=c))[0]),1))
        for n in("level_1.25","level_1.6","stair_up"):
            for ch in(60,10):
                z=D.run(C[n],100,ch,90.,90.,"star-parallel",gk=dict(lead_mm=lead,crank_mm=c)); q=D.gap(z,"knee"); r[f"{n} 100 kg {ch} %"]=dict(gives=round(abs(q["gives_Nm"]),1),asks=round(abs(q["asks_Nm"]),1),why=q["why"],short_ms=round(q["short_ms"]),copper_W=round(D.mean(z["knee"]["Pcu"]),1),rpm=round(float(np.abs(z["knee"]["wm"]).max()*30/np.pi)))
        o["rows"].append(r)
json.dump(o,open(H+"/crank.json","w"),indent=1)
for r in o["rows"]: print({k:v for k,v in r.items() if not isinstance(v,dict)}); [print("     ",k,v) for k,v in r.items() if isinstance(v,dict)]
