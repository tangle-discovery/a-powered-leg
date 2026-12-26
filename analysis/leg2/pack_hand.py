"""Rehearsal: the wearer changes the pack, sitting, with one hand.   python analysis/leg2/pack_hand.py -> pack_hand.json   (a minute; needs the meshes in V2_OUT or ~/v2/out)
Two fingertips are balls of 15 mm on fingers that come from the front; every solid that bites them is listed in mm3. What is measured: room and ways. What is a guess: every second. No hand has tried it."""
import sys,os,json; from pathlib import Path
R=Path(__file__).resolve().parents[2]; sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=str(R/"v2")]
import numpy as np, manifold3d as m3
O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); A=[]
def man(V,F):
    for d in(4,3,2):
        U,i=np.unique(np.round(V,d),axis=0,return_inverse=True); f=i.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; q=m3.Mesh(U.astype("f4"),f.astype("u4")); q.merge(); m=m3.Manifold(q)
        if m.status()==m3.Error.NoError and m.volume()>0: return m
for M in("frame","covers","boards","loom","kdrive","knee","battery"):
    Z=np.load(f"{O}/{M}.npz")
    for p in json.load(open(R/f"v2/out/{M}.json"))["parts"]:
        V,F=Z[p["id"]+":v"].astype(float),Z[p["id"]+":f"]
        for t in np.array(p["T"],float).reshape(-1,3,4):
            v=V@t[:,:3].T+t[:,3]; lo,hi=v.min(0),v.max(0)
            if hi[2]>395 and lo[2]<475 and hi[0]>15: A.append((f"{M}/{p['id']}",lo,hi,v,F))
S={}
def bites(q,without=()):
    b=q.bounding_box(); r={}
    for k,a in enumerate(A):
        if any(a[0].startswith(w) for w in without) or not all(a[1][i]<b[3+i] and a[2][i]>b[i] for i in range(3)): continue
        if k not in S: S[k]=man(a[3],a[4])
        if S[k] is None: continue
        v=(q^S[k]).volume()
        if v>.5: r[a[0]]=round(r.get(a[0],0)+v,1)
    return r
def finger(a,d,r=7.5): s=m3.Manifold.sphere(r,32); return m3.Manifold.hull(s.translate(a)+s.translate(np.add(a,d).tolist()))
OFF=("covers/shell_fu","covers/keeper","covers/cover_magnet","covers/cord_fu")
def latch(side,dg):
    """the lever turned dg degrees inwards about its pin"""
    a=[q for q in A if q[0]=="battery/latch_"+("left" if side>0 else "right")][0]; r=np.radians(-dg*side); c,s=np.cos(r),np.sin(r); y=23.2*side
    return man(a[3],a[4]).transform(np.array([[c,-s,0,9.5-9.5*c+y*s],[s,c,0,y-9.5*s-y*c],[0,0,1,0]]))
def reach():
    """how deep must the flesh of a 15 mm fingertip give way so that it still pushes the arm: at rest, and pressed far enough (6 degrees) that the tooth is free"""
    box=m3.Manifold.cube([40,60,30]).translate([30,0,415]); hard=m3.Manifold.batch_boolean([man(q[3],q[4])^box for q in A if q[0] in("battery/case_front","frame/shelf_top","covers/shell_br","covers/cover_screw","frame/frame_left")],m3.OpType.Add); o={}
    for nm,dg in(("arm at rest",0),("tooth free, arm pressed 2.9 mm",6)):
        L=latch(1,dg)^box; best=(9,None)
        for x in np.arange(40,46.1,.5):
            for y in np.arange(22,33.1,1.):
                for z in np.arange(425,435.1,1.):
                    far=L.min_gap(m3.Manifold.sphere(.05,8).translate([x,y,z]),12.)
                    if far>7.4: continue
                    near=hard.min_gap(m3.Manifold.sphere(.05,8).translate([x,y,z]),12.); d=7.5-near
                    if d<best[0]: best=(d,[float(x),float(y),float(z)])
        o[nm]=dict(flesh_gives_mm=round(max(0,float(best[0])),1),fingertip_centre=best[1])
    return o
def main():
    o=dict(posture="sitting, foot on the floor, knee bent; the trouser leg must be rolled up above the knee, because the cover's hook lies just under it. A narrow trouser leg may not go that far: then the trousers come down",hand="one hand, thumb and forefinger 15 mm thick (assumed)")
    o["latch"]=dict(reach=reach(),tooth_behind_keeper_mm=1.1,arm_travel_to_free_mm=2.9,free_at_degrees=6,note="turned and drawn out on the solids: held at rest after 0.3 to 0.6 mm of play, free from 6 degrees on")
    o["thumb_on_release"]=bites(finger([52.5,0,444.],[60,0,20]))
    o["steps"]=[dict(does=a,seconds=b,room=c) for a,b,c in(
     ("sit, roll the trouser leg up above the knee",15,"cloth, not drawn"),
     ("thumb on the release button, forefinger in the hollow at the cover's foot side; the cover comes off, onto the lap",6,"see thumb_on_release"),
     ("thumb and forefinger pinch the two latch arms at the pack's front corners and pull; the supply goes, the brake closes by its springs: sitting, nothing moves",5,"see latch"),
     ("the pack slides forward 60 mm out of its rails; the hand takes it whole, 0.62 kg",3,"way proven in order/battery.json, last step"),
     ("old pack into the bag, new pack out, its contact cap off",10,"one hand, on the lap"),
     ("pack set on its rails and pushed until both latches click; the leg's side fills in 0.3 s, then it starts",6,"battery.json, last step; states.json, precharge"),
     ("cover: upper edge up behind the brow, then its foot swings shut on its magnets",5,"covers' owner, step 340"),
     ("trouser leg down, one press on the check button before standing: lights and one buzz",8,""))]
    t=sum(q["seconds"] for q in o["steps"]); o["seconds"]=dict(sum=t,say="40 to 60 s, a guess: no hand has done it"); print(json.dumps({k:o[k] for k in("latch","thumb_on_release","seconds")},indent=0)); (R/"analysis/leg2/pack_hand.json").write_text(json.dumps(o,indent=1,ensure_ascii=False))
if __name__=="__main__": main()
