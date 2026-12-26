"""Weight, centre and inertia of every kind and of every moving group of the leg in v2.
python mass.py            mass.json and the headline (about 5 seconds)
python mass.py --check    the stored file against the solids as they are now, and hand sums
Weight = volume in v2/out/*.json x density in densities.json. Where a maker prints the weight of a bought thing, the print wins: PRINTED below, then "mass_g" in order/<module>.json.
Axes: x forward, y left, z up, knee straight, foot flat. Inertia about the group's own centre, kg m2."""
import sys,json
import numpy as np
from leg import *
D={k:v for k,v in json.load(open(HERE+"/densities.json")).items() if k!="about" and k[0]!="_"}
TQ="https://www.tq-group.com/filedownloads/files/products/robodrive/extended_data-sheets/DRVA_DB-ILM-Kits_ILM50x14_Rev201.pdf"; MOLI=json.load(open(ROOT+"/analysis/leg2/cell_p26a.json"))
MOT=("lamination","coil","slot_liner","slot_wedge","magnet","back_iron","magnet_band")
PRINTED=[dict(name="knee motor, stator and rotor",module="kdrive",ids=MOT,g=135.,source=TQ),dict(name="ankle motor, stator and rotor",module="adrive",ids=MOT,g=135.,source=TQ),
         dict(name="ten battery cells",module="battery",prefix="cell_",g=10.*MOLI["weight_max_g"],source=MOLI["source"].split("version 1.4, ")[1].split(" ;")[0]+" (the most a cell may weigh)")]
OSL="https://pmc.ncbi.nlm.nih.gov/articles/PMC7581510/"; UTK="https://pmc.ncbi.nlm.nih.gov/articles/PMC13015942/"
# published legs. what: which of our sums is the like of it
PUB=[dict(name="Open Source Leg, knee and ankle",g=[2160+1740,2330+1740],what="leg",source=OSL+" table 1",includes="motors, boards; batteries on board"),
     dict(name="MIT powered knee and ankle",g=[4700,4700],what="leg",source=OSL+" table 1",includes="as listed there"),
     dict(name="Vanderbilt powered knee and ankle",g=[5000,5000],what="leg",source=OSL+" table 1",includes="knee is an estimate by its authors"),
     dict(name="Utah powered knee and ankle",g=[2725,2725],what="leg",source=OSL+" table 1",includes="ankle without battery or electronics"),
     dict(name="UT Dallas powered knee and ankle",g=[6090,6090],what="leg",source="https://pmc.ncbi.nlm.nih.gov/articles/PMC7720653/",includes="batteries; read by the parent, research/benchmarks"),
     dict(name="Ossur Power Knee",g=[2650,2700],what="knee_unit",source="https://pmc.ncbi.nlm.nih.gov/articles/PMC12481835/",includes="knee only, with battery; read by the parent, research/benchmarks"),
     dict(name="Direct ball screw knee, Utah: same motor as ours",g=[1900,1900],what="knee_unit",source=UTK+" table 1",includes="knee only, with an 8-cell battery and covers"),
     dict(name="Ottobock Genium X3, no motor",g=[1710,1710],what="knee_unit",source="https://www.ottobock.com/en-us/product/3B5-3-61070",includes="knee only, no tube; read by the parent, research/benchmarks")]
def weigh():
    """list of kinds with grams each; sets the printed weights last"""
    K=[]
    for p in parts():
        g=p["vol"]*D[p["mat"]][0]/1000; q=dict(p,g=g,g_drawn=g,by="volume x density"); 
        if p["printed"] is not None: q.update(g=float(p["printed"]),by="printed weight, order/"+p["module"]+".json")
        K.append(q)
    for r in PRINTED:
        S=[q for q in K if q["module"]==r["module"] and (q["id"] in r.get("ids",()) or ("prefix" in r and q["id"].startswith(r["prefix"])))]; t=sum(q["g_drawn"]*q["n"] for q in S); r["drawn_g"]=t
        for q in S: q.update(g=q["g_drawn"]*r["g"]/t,by="printed weight of the whole: "+r["name"])
    return K
def lump(S):
    """grams, centre [mm], inertia about it [kg m2] of a list of kinds"""
    m=0.; c=np.zeros(3); I2=np.zeros((3,3))
    for q in S:
        for T in q["T"]:
            R=T[:,:3]; x=R@q["c"]+T[:,3]; S2=R@(q["S"]/q["vol"])@R.T if q["vol"]>0 else 0; m+=q["g"]; c+=q["g"]*x; I2+=q["g"]*(S2+np.outer(x,x))
    c/=m; C=I2/m-np.outer(c,c); J=m*(np.trace(C)*np.eye(3)-C)*1e-9; return dict(g=float(m),pieces=sum(q["n"] for q in S),centre_mm=[round(float(v),2) for v in c],inertia_kgm2=dict(xx=J[0,0],yy=J[1,1],zz=J[2,2],xy=J[0,1],xz=J[0,2],yz=J[1,2]))
def main():
    K=weigh(); by=lambda f:lump([q for q in K if f(q)]); G={g:by(lambda q:q["group"]==g) for g in L.GROUPS}; M={m:by(lambda q:q["module"]==m) for m in MODULES}
    g=geometry(); ax={"knee":g["knee"]["axis"],"ankle":g["ankle"]["axis"]}
    below=[q for q in K if q["group"]!="thigh"]; kn=lump([q for q in below]); foot=G["foot"]
    about=lambda q,a:q["inertia_kgm2"]["yy"]+q["g"]*1e-3*((q["centre_mm"][0]-a[0])**2+(q["centre_mm"][2]-a[1])**2)*1e-6
    leg=by(lambda q:q["module"]!="socket")
    ank=lambda q:q["module"] in("adrive","spring","ankle","foot"); knee=by(lambda q:q["module"]!="socket" and not ank(q))
    prods=[]
    for p in PUB:
        ours=(leg if p["what"]=="leg" else knee)["g"]; lo,hi=p["g"]; miss=0. if lo<=ours<=hi else ours-(hi if ours>hi else lo); prods.append(dict(p,ours_g=round(ours),miss_g=round(miss),miss_pct=round(100*miss/((lo+hi)/2),1)))
    prods.sort(key=lambda q:-abs(q["miss_pct"]))
    own=[dict(name=r["name"],printed_g=r["g"],drawn_g=round(r["drawn_g"],1),miss_pct=round(100*(r["drawn_g"]/r["g"]-1),1),source=r["source"]) for r in PRINTED]; own.sort(key=lambda q:-abs(q["miss_pct"]))
    ass=sum(q["g"]*q["n"] for q in K if q["by"]=="volume x density" and D[q["mat"]][1]=="assumed")
    o=dict(made_from=fingerprint(),total_g=by(lambda q:True)["g"],pieces=sum(q["n"] for q in K),leg_without_socket=leg,knee_unit=dict(knee,is_="everything between the pyramid and the ankle but the ankle drive, its spring, the ankle and the foot"),ankle_unit=by(ank),
        groups=G,modules=M,swinging_below_knee=dict(kn,about_knee_axis_kgm2=about(kn,ax["knee"])),foot_about_ankle_axis_kgm2=about(foot,ax["ankle"]),
        published_legs=prods,printed_against_drawn=own,grams_on_assumed_densities=ass,
        not_measured=[f"{q['module']}/{q['id']}" for q in K if q["note"]!="mesh"],
        kinds={f"{q['module']}/{q['id']}":dict(g_each=round(q["g"],4),n=q["n"],g=round(q["g"]*q["n"],3),mat=q["mat"],group=q["group"],centre_mm=[round(float(v),2) for v in np.mean([centre(q,i) for i in range(q["n"])],0)],by=q["by"]) for q in K})
    return o
def say(o):
    print(f"leg without socket {o['leg_without_socket']['g']/1000:.2f} kg, with socket {o['total_g']/1000:.2f} kg, {o['pieces']} pieces; {o['grams_on_assumed_densities']/o['total_g']*100:.0f} % of the weight stands on an assumed density")
    print("against published legs, worst miss first:"); [print(f"  {p['miss_pct']:+6.1f} %  {p['name']}: {p['g'][0]}{'' if p['g'][0]==p['g'][1] else ' to '+str(p['g'][1])} g, ours {p['ours_g']} g ({'whole leg' if p['what']=='leg' else 'knee part'})") for p in o["published_legs"]]
    print("our way of weighing, on things with a printed weight:"); [print(f"  {p['miss_pct']:+6.1f} %  {p['name']}: printed {p['printed_g']:.0f} g, drawn solids {p['drawn_g']:.0f} g") for p in o["printed_against_drawn"]]
    for g,q in o["groups"].items(): print(f"  {g:6s} {q['g']:7.0f} g  centre {q['centre_mm']}  Iyy {q['inertia_kgm2']['yy']:.5f} kg m2")
    print(f"below the knee: {o['swinging_below_knee']['g']/1000:.2f} kg, {o['swinging_below_knee']['about_knee_axis_kgm2']:.3f} kg m2 about the knee; {len(o['not_measured'])} kinds had no clean mesh")
def check(o):
    bad=[]; F=json.load(open(HERE+"/mass.json"))
    def t(ok,s): print("ok  " if ok else "FAIL",s); bad.append(s) if not ok else None
    V=np.array([[0,0,0],[2,0,0],[0,3,0],[0,0,4.]])+7; v,c,S=solid(V,np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])); t(abs(v-4)<1e-9 and np.allclose(c-7,[.5,.75,1]) and abs(S[0,0]-4*4*3/80)<1e-9,"a tetrahedron by hand: volume 4, centre at a quarter, second moment 3/80 of volume x edge squared")
    P=parts(); a=sum(p["vol"]*p["n"] for p in P); b=sum(p["vol_mesh"]*p["n"] for p in P if p["vol_mesh"]); t(abs(b/a-1)<.02,f"volume of the meshes against the lists: {100*(b/a-1):+.2f} %")
    t(all(q["n"]==len(q["T"]) for q in P) and abs(sum(q["g"] for q in o["groups"].values())-o["total_g"])<1e-6*o["total_g"],"the seven groups add up to the leg")
    t(F["made_from"]==o["made_from"],"mass.json is from the solids as they are now"); t(abs(F["total_g"]/o["total_g"]-1)<1e-6,f"total {o['total_g']:.1f} g, stored {F['total_g']:.1f} g"); return bad
if __name__=="__main__":
    o=main()
    if "--check" in sys.argv: sys.exit(bool(check(o)))
    json.dump(o,open(HERE+"/mass.json","w"),indent=1,default=float); say(o)
