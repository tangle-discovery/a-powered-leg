"""Reads finished runs, writes check.json (the two published experiments) and result.json (the leg).   python result.py [work folder]
Form of result.json: analysis/leg2/HEAT-HOOK.md. Heat into air: time mean over the last part of the run, straight from the solver's wall flux. Heat by rays: rays.py."""
import sys,os,json,glob; from math import *; import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); W=sys.argv[1] if len(sys.argv)>1 and __name__=="__main__" else os.path.expanduser("~/v2/air")
def flux(d,frm):
    """{wall: (mean W, wobble W)} after the share frm of the run"""
    X={}
    for f in sorted(glob.glob(d+"/postProcessing/heat/*/wallHeatFlux.dat"),key=lambda f:float(f.split("/")[-2])):
        t0=float(f.split("/")[-2])
        for l in open(f):
            if l[0]=="#": continue
            q=l.split(); X.setdefault(q[1],{})[float(q[0])]=float(q[-1])
    o={}
    for k,v in X.items(): t=np.array(sorted(v)); y=np.array([v[a] for a in t]); m=t>=frm*t[-1]; o[k]=(float(np.trapezoid(y[m],t[m])/(t[m][-1]-t[m][0])) if m.sum()>1 else float(y[-1]),float(y[m].std()),float(t[-1]))
    return o
def converge(h,y):
    """last three of a mesh family (cells h, coarse to fine): order, value for cells of no size, Celik's grid convergence index of the finest, %"""
    h=np.array(h[-3:],float); f3,f2,f1=y[-3:]; r21,r32=h[1]/h[2],h[0]/h[1]; e21,e32=f2-f1,f3-f2
    if e21==0 or e32/e21<=0: return dict(order=None,limit=None,gci_pct=round(100*1.25*max(abs(e21),abs(e32))/abs(f1),2),note="does not settle one way: band = 1.25 x the largest step")
    p=1.
    for _ in range(100): p=abs(log(abs(e32/e21))+log((r21**p-1)/(r32**p-1)))/log(r21)
    q=min(max(p,1.),2.); return dict(order=round(p,2),limit=round(f1-e21/(r21**q-1),4),gci_pct=round(100*1.25*abs(e21/f1)/(r21**q-1),2))
DV={1e4:2.243,1e5:4.519}      # square box, de Vahl Davis 1983, as quoted in Table 1 of https://arxiv.org/pdf/physics/0305049
def boxnu(d):
    c=json.load(open(d+"/case.json")); q=flux(d,.9); return c,(q["warm"][0]-q["cool"][0])/2/c["Q_conduction_W"]
KG={1e4:(2.010,2.005,1.978),5e4:(3.024,2.973,2.957)}      # equivalent conductivity, Kuehn and Goldstein inner, outer; Yuan's: Table 3 of Yuan, Tavakkoli, Vafai 2015, which quotes them
SW={"100":(15550,76.),"50":(8290,51.4)}                     # Reynolds and mean Nusselt number, Schmidt and Wenner, Table IV
def kg78(Ra,ratio=2.6):
    Di=2/(ratio-1);Do=ratio*Di;p=.5
    for _ in range(100): a,b=Ra*Di**3*(1-p),Ra*Do**3*p; ni=2/log(1+2/((.5*a**.25)**15+(.12*a**(1/3))**15)**(1/15)); no=-2/log(1-2/((b**.25)**15+(.12*b**(1/3))**15)**(1/15)); p=ni/(ni+no)
    k=2/log(ratio); return ((1/(1/ni+1/no))**15+k**15)**(1/15)/k
def check():
    A={};B={};C={};U=[]
    for d in glob.glob(W+"/val/*"):
        if not os.path.exists(d+"/done"): continue
        c=json.load(open(d+"/case.json"))
        if "box" in c: B.setdefault(c["RaL"],[]).append(dict(cells=c["N"],cell_mm=round(c["L"]*1e3/c["N"],3),Nu=round(boxnu(d)[1],4),miss_pct=round(100*(boxnu(d)[1]/DV[c["RaL"]]-1),2))); continue
        if "q" in c: import nu; U.append(dict(nu.read(d))); continue
        if "Ra" in c: q=flux(d,.75); A.setdefault(c["Ra"],[]).append(dict(cells_across=c["cells_across"],cell_mm=round(c["cell_mm"],3),keq=round((q["inner"][0]-q["outer"][0])/2/c["Q_conduction_W"],4)))
        else: q=flux(d,.5)["cylinder"]; k=c["D"]/c["k_paper"]/(pi*c["D"]*c["thick"]*(c["Tw"]-c["Ta"])); C.setdefault(str(round(c["D"]*1000)),[]).append(dict(cell_mm=c["cell_mm"],Nu=round(q[0]*k,2),wobble=round(q[1]*k,2)))
    o=dict(still=dict(experiment="Kuehn and Goldstein 1976: air between two level cylinders, diameters 1 to 2.6. Measure: heat moved over heat that would only be conducted",link="https://intra.engr.ucr.edu/~vafai/Publications/2015a/Yuan.pdf (Table 3 quotes the 1976 figures; the paper itself is behind a host this box cannot reach)",correlation_link="https://www.osti.gov/servlets/purl/805831 (equations 14 to 22, the authors' 1978 fit to their measurements)",cases=[]),
        wind=dict(experiment="Schmidt and Wenner 1941: air across one heated cylinder, NACA TM 1050, Table IV",link="https://ntrs.nasa.gov/citations/20000043165",cases=[]))
    for Ra,v in sorted(A.items()):
        v.sort(key=lambda x:-x["cell_mm"]); e=dict(Ra=Ra,meshes=v,theirs_inner=KG[Ra][0],theirs_outer=KG[Ra][1],their_1978_fit=round(kg78(Ra),3),another_solver=KG[Ra][2])
        for x in v: x["miss_pct"]=round(100*(x["keq"]/((KG[Ra][0]+KG[Ra][1])/2)-1),1); x["miss_to_fit_pct"]=round(100*(x["keq"]/e["their_1978_fit"]-1),1)
        if len(v)>2: e["grid"]=converge([x["cell_mm"] for x in v],[x["keq"] for x in v])
        o["still"]["cases"].append(e)
    for D,v in C.items():
        v.sort(key=lambda x:-x["cell_mm"]); e=dict(cylinder_mm=int(D),Re=SW[D][0],Nu_measured=SW[D][1],meshes=v)
        for x in v: x["miss_pct"]=round(100*(x["Nu"]/SW[D][1]-1),1)
        if len(v)>2: e["grid"]=converge([x["cell_mm"] for x in v],[x["Nu"] for x in v])
        o["wind"]["cases"].append(e)
    o["box"]=dict(experiment="number test: square box, warm and cold side, de Vahl Davis 1983",link="https://arxiv.org/pdf/physics/0305049 (Table 1 quotes it)",cases=[])
    for Ra,v in sorted(B.items()):
        v.sort(key=lambda x:x["cells"]); e=dict(Ra=Ra,theirs=DV[Ra],meshes=v)
        if len(v)>2: e["grid"]=converge([x["cell_mm"] for x in v],[x["Nu"] for x in v])
        o["box"]["cases"].append(e)
    U.sort(key=lambda x:-x["cell_mm"]); o["warm_tube"]=dict(experiment="Hallman 1961: water pushed up a warm vertical tube, NASA TN D-1104, Fig. 9, points read by eye; solved here with air at the same Rayleigh number",link="https://ntrs.nasa.gov/citations/19980235517",meshes=U)
    if len(U)>2: o["warm_tube"]["grid_at_last_place"]=converge([x["cell_mm"] for x in U],[x["along"][-1]["Nu"] for x in U])
    json.dump(o,open(H+"/check.json","w"),indent=1); return o
OUTSIDE={"frame","shin_lower","shin_upper","brow","calf_lower","calf_upper","ankle_gaiter","knee_cap","foot","socket","floor","knee_head","ankle_block"}
def one(d):
    import rays; c=json.load(open(d+"/case.json")); geo=os.path.join(W,c["geometry"]); g=json.load(open(geo+"/geom.json")); T=c["surface_C"]; q=flux(d,.6 if c["V"]==0 else .5); q.pop("floor",None); r=rays.watts(geo,T,c["Ta_C"]); lo=rays.watts(geo,T,c["Ta_C"],dict(default=.7))
    w={k:dict(area_cm2=g["surfaces"][k]["skin_in_air_cm2"],T_C=round(T[k],1),W_air=round(q[k][0],3),wobble_W=round(q[k][1],3),W_ray=round(r[k],3),W_ray_if_07=round(lo[k],3)) for k in q}
    n=[l for l in open(d+"/log.check") if l.strip().startswith("cells:")] if os.path.exists(d+"/log.check") else []
    o=dict(room_C=c["Ta_C"],wind_m_s=c["V"],still=c["V"]==0,trousers=False,cell_mm=c["cell_mm"],cells=int(n[0].split()[1]) if n else None,W_total=round(sum(x["W_air"] for x in w.values()),2),vent_W=round(sum(x["W_air"] for k,x in w.items() if k not in OUTSIDE),2),walls=w,geometry=g["variant"],commit=g["commit"],made_from=g["made_from"])
    if os.path.exists(d+"/air.json"): o.update(json.load(open(d+"/air.json")))
    return o
SHELLS=("shin_lower","shin_upper","brow","calf_lower","calf_upper")
def leg(cases):
    """cases: {name: [case folders, coarse to fine]}, inside-only cases. Faces inside: solved. Outer faces of frame and shells: film_outside.json (its middle), never the solver. Writes result.json"""
    import rays; F=json.load(open(H+"/film_outside.json")); ck=json.load(open(H+"/check.json")); out={}; made=set()
    for name,ds in cases.items():
        ms=[]
        for d in ds:
            c=json.load(open(d+"/case.json")); geo=os.path.join(os.path.dirname(os.path.abspath(d)),c["geometry"]); g=json.load(open(geo+"/geom.json")); made.add(g["made_from"]); q=flux(d,.6); n=[l for l in open(d+"/log.check") if l.strip().startswith("cells:")]; a=json.load(open(d+"/air.json")); hot=sum(v[0] for k,v in q.items() if v[0]>0); net=sum(v[0] for v in q.values()); ms.append(dict(cell_mm=c["cell_mm"],cells=int(n[0].split()[1]),W_total=round(hot,2),W_net=round(net,2),vent_W=a["vent_W"],left_over_W=round(net-a["vent_W"],2),inside_air_C=a["inside_air_C"]))
        T=c["surface_C"]; Ta=c["Ta_C"]; r=rays.watts(geo,T,Ta); S=g["surfaces"]; W={}
        for k,v in q.items(): W[k]=dict(area_cm2=S[k]["skin_in_air_cm2"],T_C=round(T[k],1),W_air=round(v[0],3),wobble_W=round(v[1],3),W_ray=round(r[k],3),from_="solved")
        for k in ("frame",)+SHELLS:
            if k not in S: continue
            if c["Vp"] or "walk" in name: h=F["walking"]["1.25"]["by_surface"][k]["film"]
            else:
                P=F["standing_still"]["by_wall_temperature"]; t=np.array(sorted(int(x.split()[0]) for x in P)); y=[P[f"{x} C"]["frame_0p40_m_high" if k=="frame" else "shell_0p18_m_high"]["film"] for x in t]; h=float(np.interp(T[k],t,y))
            A=S[k]["skin_in_air_cm2"]; W[k]=dict(area_cm2=A,T_C=round(T[k],1),W_air=round(h*A*1e-4*(T[k]-Ta),3),W_ray=round(r[k],3),from_="film_outside.json, not solved")
        g_=converge([m["cell_mm"] for m in ms],[m["W_total"] for m in ms]) if len(ms)>2 else dict(step_pct=round(100*(ms[-1]["W_total"]/ms[0]["W_total"]-1),1)) if len(ms)>1 else "one mesh only: no figure for the mesh error"
        out[name]=dict(room_C=Ta,wind_m_s=0. if name.startswith("still") else 1.25,wind_pressure_Pa=c.get("wind_pressure_Pa",0.),still=name.startswith("still"),trousers=False,meshes=ms,grid=g_,inside_air_C=ms[-1]["inside_air_C"],vent_W=ms[-1]["vent_W"],openings=a["vents"],places=a["places"],walls=W)
    assert len(made)==1,"cases of different shapes"; json.dump(dict(made_from=made.pop(),note="computed; nothing here has been built",check=ck,cases=out),open(H+"/result.json","w"),indent=1); return out
if __name__=="__main__":
    if sys.argv[1:2]==["gate"]: x=boxnu(sys.argv[2])[1]; ok=0<x/2.243-1<.04; print("flow check, box at Ra 1e4 on 20 cells:",round(x,3),"must be 0 to 4 % above 2.243:","good" if ok else "WRONG FLOW, see fix/build.sh"); sys.exit(0 if ok else 1)
    if sys.argv[1:2]==["leg"]: o=leg({k:v.split(",") for k,v in (a.split("=",1) for a in sys.argv[2:])}); [print(k,v["meshes"],v["grid"]) for k,v in o.items()]; sys.exit()
    o=check()
    for e in o["still"]["cases"]: print("still air, Ra",e["Ra"],[(x["cell_mm"],x["keq"],x["miss_pct"],x["miss_to_fit_pct"]) for x in e["meshes"]],e.get("grid"))
    for e in o["wind"]["cases"]: print("wind, Re",e["Re"],[(x["cell_mm"],x["Nu"],x["miss_pct"]) for x in e["meshes"]],e.get("grid"))
    for e in o["box"]["cases"]: print("box, Ra",e["Ra"],[(x["cells"],x["Nu"],x["miss_pct"]) for x in e["meshes"]],e.get("grid"))
