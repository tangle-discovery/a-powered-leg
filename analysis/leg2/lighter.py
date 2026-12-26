"""Where the leg's weight sits and what could come off without losing safety, minutes or touch temperature: the heaviest kinds outside the socket, what each bears or conducts, and a goal in grams.
python lighter.py            lighter.json and the table
python lighter.py --check    every row's grams against mass.json, the removed grams against the solids' own size
Grams from mass.json, sizes from the solids, loads from drivejoints.json and frame.py. The sums here are hand sums (beam and tube formulas), marked so; the frames, the knee head and the ankle block have no solved strength for this shape yet, so only HALF of what their hand sums allow goes into the goal. Nothing is redrawn, nothing built."""
import sys,json
import numpy as np
import leg,heat as H
from leg import HERE
RHO=dict(steel=7.85,ti=4.43,al=2.81,carbon=1.55)
def sec(m,i,zs,ax=2):
    """cross sections of a solid square to axis ax: at, area, centre, second moments about it, extent; mm"""
    v=leg.verts(m,i)[0]; _,Z,_=leg._mod(m); o=[k for k in(0,1,2) if k!=ax]; v=v[:,o+[ax]]*([1,1,1] if ax!=1 else [1,-1,1]); T=v[Z[i+":f"].astype(int)]; r=[]
    for z in zs:
        t=T[(T[:,:,2].min(1)<z)&(T[:,:,2].max(1)>z)]; a=t; b=np.roll(t,-1,1); k=(a[:,:,2]-z)*(b[:,:,2]-z)<0; keep=k.sum(1)==2; a,b,k,t=a[keep],b[keep],k[keep],t[keep]; P=a+(b-a)*((z-a[:,:,2])/np.where(b[:,:,2]==a[:,:,2],1,b[:,:,2]-a[:,:,2]))[:,:,None]; i_=np.array([np.nonzero(q)[0] for q in k]); n=np.arange(len(k)); p,q=P[n,i_[:,0],:2],P[n,i_[:,1],:2]; N=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]); d=q-p; f=(-N[:,1]*d[:,0]+N[:,0]*d[:,1])<0; p[f],q[f]=q[f].copy(),p[f].copy(); c=p[:,0]*q[:,1]-q[:,0]*p[:,1]; A=c.sum()/2; X=((p[:,0]+q[:,0])*c).sum()/6/A; Y=((p[:,1]+q[:,1])*c).sum()/6/A; I=lambda j,C:abs(((p[:,j]**2+p[:,j]*q[:,j]+q[:,j]**2)*c).sum()/12-A*C*C); u=np.vstack([p,q]); r.append(dict(at=z,A=abs(A),x=X,y=Y,Ixx=I(0,X),Iyy=I(1,Y),lo=u.min(0),hi=u.max(0)))
    return r
def frames():
    """both frames together bent fore and aft by one force on a line; sideways each frame bends between the cross members, 374 N shared, 75 mm to the nearest one: hand sum, no holes' peaks"""
    zs=[130,150,200,230,250,280,340,400,440,460]; a,b=(sec("frame",i,zs) for i in("frame_left","frame_right")); w=dict(stumble=0.,ultimate=0.,sideways=0.)
    for p,q in zip(a,b):
        A=p["A"]+q["A"]; cx=(p["A"]*p["x"]+q["A"]*q["x"])/A; I=sum(r["Ixx"]+r["A"]*(r["x"]-cx)**2 for r in(p,q)); e=max(abs(min(p["lo"][0],q["lo"][0])-cx),abs(max(p["hi"][0],q["hi"][0])-cx))
        for n,(f,x0,z0) in dict(stumble=((-295.,-1960.),-107.,500.),ultimate=((449.,-4000.),129.,0.)).items(): x=x0+(p["at"]-z0)*f[0]/f[1]; w[n]=max(w[n],-f[1]*abs(x-cx)*e/I-f[1]/A)
        w["sideways"]=max(w["sideways"],max(187.*75*max(r["hi"][1]-r["y"],r["y"]-r["lo"][1])/r["Iyy"] for r in(p,q)))
    return {k:round(float(v)) for k,v in w.items()}
def main():
    M=json.load(open(HERE+"/mass.json")); K=M["kinds"]; J=json.load(open(HERE+"/drivejoints.json")); F=J["loads"]; g=lambda *n:sum(K[k]["g"] for k in n); push=F["push_stumble"]; fr=frames(); rows=[]
    def row(name,kinds,off,why,cost,solved=True): rows.append(dict(kind=name,kinds=list(kinds),g=round(g(*kinds)),could_be_g=round(g(*kinds)-off),off_g=round(off),why=why,costs=cost,counted_in_the_goal_g=round(off if solved else off/2)))
    tube=lambda d0,d1,l,m:np.pi/4*(d1**2-d0**2)*l*RHO[m]/1000
    sh=2*(push+1960)/2/2*(39.5-33); Z=lambda D,d:np.pi/32*(D**4-d**4)/D; cells=[k for k in K if k.startswith("battery/cell_")]
    row("side frames, two",("frame/frame_left","frame/frame_right"),.15*g("frame/frame_left","frame/frame_right"),f"carry the wearer from knee to ankle and are the leg's radiator. Hand sum: {fr['stumble']} MPa in a stumble, {fr['ultimate']} at the 4,000 N toe load once, {fr['sideways']} sideways, against 435 the plate yields at; holes and screws not in it. A sixth of the inner ribs and webs, the cooled outer face untouched","the solve in frame.py first: it has not run on this shape. Thinner webs lead heat a little worse",False)
    row("battery cells, ten",cells,0,"every gram walks: about "+f"{g(*cells)/72:.1f} g for each minute at 80 kg","nothing off without minutes")
    row("knee head",("knee/head",),50,"carries thigh, shaft and crank pin; walls about 6 mm already. Deeper pockets beside the crank pin","no strength shown for it at all; solve first",False)
    row("disc springs, twenty",("ankle/disc_up","ankle/disc_down"),0,"carry most of the standing moment; without them the ankle motor overheats in minutes","nothing off")
    row("foot blades, carbon",("foot/foot_ply_long","foot/foot_ply_cross","foot/top_ply_long","foot/top_ply_cross"),0,"bend at each step; 2.6 in hand against fatigue on the top blade, 3.7 at the heel (foot.json)","nothing off: a blade that tires throws the wearer")
    row("ankle block",("ankle/block",),30,"joins foot, shaft, drive and spring","solve not done on this shape",False)
    row("knee shaft",("knee/shaft",),tube(11,14,60,"steel"),f"bends little: head and bearing stand 6.5 mm apart. {sh/2/Z(20,11):.0f} MPa at the seats in a stumble with the bore of 11; the middle, 22 thick, bored 14, stays under that","only between the seats; the keyway must end short of it; helps the thigh cable")
    row("shells: calf and two at the shin",("covers/shell_ca","covers/shell_fu","covers/shell_fl"),.21*g("covers/shell_ca","covers/shell_fu","covers/shell_fl"),"carry nothing but knocks and keep the air on its way. Three plies, 1.1, for four, 1.4","dents and rattles sooner; the way the screws hold needs a local fourth ply")
    row("guards over the frames, two",("covers/guard_left","covers/guard_right"),(1-1.2/1.85)*g("covers/guard_left","covers/guard_right"),"keep the hand off 77 C and make the duct. At 1.2 for 1.85 a push of 100 N in the middle of a plate 90 wide sinks 1.0 of the 4 mm gap (flat plate, hand sum, 60 GPa assumed)","softer to the grip; colder nowhere: the guard's warmth is set by air and rays, not by its thickness")
    row("push tube, knee",("kdrive/push_tube",),tube(13.5,16,70,"steel"),f"carries {push:.0f} N: {push/(np.pi/4*(20**2-13.5**2)):.0f} MPa now, {push/(np.pi/4*(20**2-16**2)):.0f} with 2 mm of wall beyond the nut","deeper boring; room for the screw's tail stays")
    row("brake: body, plate, armature",("kdrive/brake_body","kdrive/brake_plate","kdrive/armature"),0,f"iron path and friction; holds {J['knee_capacity']['brake_knee_Nm']:.0f} Nm at the knee where a stumble asks 210","nothing off: this is what holds a falling wearer with a dead battery")
    row("upper housing, knee drive",("kdrive/upper",),20,f"lip takes the whole push; the neck sees {J['neck']['bending_MPa_no_ribs']:.0f} of {J['neck']['takes_MPa']:.0f} MPa. Off the neck only","bearing seat must stay round")
    row("push tube, ankle",("spring/push_tube",),(1-RHO["ti"]/RHO["steel"])*g("spring/push_tube")*.8,"titanium for steel: thread has 33 in hand, the rear shoulder of 1.8 has 2.96 in steel and 2.8 in Ti-6Al-4V","titanium galls: coated threads; dearer")
    row("clamp plate under the blade",("foot/clamp_plate",),17,"carries the threads; between the screws 3 mm are enough even with one screw loose (foot.json), pockets to 5","one more milling")
    row("knee arch with the stops",("knee/stop_arch",),0,"ends the knee's travel with up to 7.7 kN; titanium already","nothing off before it is solved")
    row("ball screw, knee",("kdrive/screw",),tube(0,5,108,"steel"),"buckles only at 25 times its load; a bore of 5 leaves 2.8 mm under the balls","long drilling before hardening, more scrap; the balls' own safety (1.67, 1.1 with a poor track) must not change")
    row("motor iron, both",("kdrive/lamination","adrive/lamination","kdrive/back_iron","adrive/back_iron"),0,"makes the torque","nothing off")
    row("motor housing, ankle",("adrive/housing",),0,"holds the stator round and gives its heat to the air","nothing off without weight carried")
    row("pyramid",("knee/pyramid",),0,"the standard coupling, titanium already","nothing off")
    row("ankle shaft",("ankle/shaft",),0,"344 MPa at the 4,000 N toe load, needles run on it","nothing off")
    row("panes: two in the guards, two in the frames' windows",("covers/guard_pane_left","covers/guard_pane_right","covers/window_pane_left","covers/window_pane_right"),(1/3)*g("covers/window_pane_left","covers/window_pane_right"),"the outer ones stop a knee or a bench edge (pane.json); the inner ones only close the duct: 1.0 for 1.5","nothing seen; all four in black laminate would win about 10 g more and lose the view")
    row("stages' ribbed plate",("boards/plate",),0,"without it the boards end the walk in minutes (open_back.json)","nothing off")
    rows.sort(key=lambda r:-r["g"]); W=M["leg_without_socket"]["g"]; off=sum(r["counted_in_the_goal_g"] for r in rows); al=sum(r["off_g"] for r in rows)
    mod=M["modules"]; bare=W-mod["battery"]["g"]-mod["covers"]["g"]-mod["boards"]["g"]
    return dict(made_from=leg.fingerprint(),kind="computed",now_g=round(W),rows=rows,these_rows_g=sum(r["g"] for r in rows),off_if_all_solves_agree_g=al,goal_g=round((W-off)/50)*50,least_g=round((W-al)/50)*50,frame_MPa=fr,ours_without_pack_boards_and_covers_g=round(bare),published=[dict(name=p["name"],g=p["g"],includes=p["includes"],source=p["source"]) for p in M["published_legs"] if p["what"]=="leg"])
def check():
    F=json.load(open(HERE+"/lighter.json")); K=json.load(open(HERE+"/mass.json"))["kinds"]; bad=[]; fr=leg.verts("frame","frame_left")[0]; a=np.arange(fr[:,2].min()+1,fr[:,2].max(),4.); v=sum(r["A"] for r in sec("frame","frame_left",a+.013))*4; w=[p["vol"] for p in leg.parts() if p["module"]=="frame" and p["id"]=="frame_left"][0]
    for ok,x in((F["made_from"]==leg.fingerprint(),"lighter.json is from the solids as they are now"),(all(abs(sum(K[k]["g"] for k in r["kinds"])-r["g"])<1 for r in F["rows"]),"grams as in mass.json"),(abs(v/w-1)<.03,f"cross sections add up to the frame's volume: {v/1000:.1f} of {w/1000:.1f} cm3")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/lighter.json","w"),indent=1,default=float); [print(f"{r['kind']:48s} {r['g']:4d} -> {r['could_be_g']:4d} | {r['why']} | {r['costs']}") for r in o["rows"]]; print({k:v for k,v in o.items() if k!="rows"})
