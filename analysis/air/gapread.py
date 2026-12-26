"""python gapread.py <case> ...   the slot: heat, pressure and, for the flat case, Nu along the warm wall against the known solution"""
import sys,os,json,glob; import numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.dont_write_bytecode=True; import gap,air
from result import flux
def series(d,n):
    X=[]
    for f in sorted(glob.glob(f"{d}/postProcessing/{n}/*/surfaceFieldValue.dat"),key=lambda f:float(f.split("/")[-2])): hd=[l for l in open(f) if l[0]=="#"][-1].split()[1:]; X+= [[float(v) for v in l.replace("(","").replace(")","").split()] for l in open(f) if l[0]!="#"]
    return hd,np.array(X)
def flat(d,c):
    import pyvista as pv; open(d+"/c.foam","w").close(); r=pv.OpenFOAMReader(d+"/c.foam"); r.cell_to_point_creation=False; r.set_active_time_value(r.time_values[-1]); m=r.read(); b=m["boundary"]["warm"]; g=m["internalMesh"]; z=b.cell_centers().points[:,2]; q=np.abs(np.asarray(b.cell_data["wallHeatFlux"])); Ta,Tw=c["Ta"],c["Ta"]+c["dT"]; o=np.argsort(z); z,q=z[o],q[o]; md=float(air.rho(Ta))*c["um"]*gap.G; Tb=Ta+np.cumsum(q*np.gradient(z))/md/1007; Nu=q*2*gap.G/c["k"]/(Tw-Tb); at=np.array([.02,.05,.1,.15]); ref=gap.flatref(at,c["Re"],c["Pr"]); got=np.interp(at,z,Nu)
    X=g.cell_centers().points; p=np.asarray(g.cell_data["p_rgh"],float); h1,x1=series(d,"pin"); mid=c["L"]; i=h1.index("areaAverage(p_rgh)"); dp=x1[-1][i]-1e5; mu=float(air.mu(Ta)); known=12*mu*c["um"]*c["L"]/gap.G**2; return dict(cells=c["cells"],Nu=got.round(3).tolist(),known=ref.round(3).tolist(),miss_pct=(100*(got/ref-1)).round(2).tolist(),dp_Pa=round(dp,4),dp_known=round(known,4),dp_miss_pct=round(100*(dp/known-1),2),balance_pct=round(100*(flux(d,.9)["warm"][0]/(md*1007*1e-3*(Tb[-1]-Ta))-1),2))
def duct(d,c):
    q=flux(d,.5); rho=float(air.rho(c["Ta_C"]+273.15)); m=rho*c["lps_both"]/2e3; hot={k:v[0] for k,v in q.items() if k in("frame","window","post")}; W=sum(hot.values()); h1,x1=series(d,"pin"); s=x1[:,0]>.5*x1[-1,0]; pi=x1[s][:,h1.index("areaAverage(p_rgh)")]-1e5; h2,x2=series(d,"out"); To=np.trapezoid(x2[s2:=x2[:,0]>.5*x2[-1,0]][:,h2.index("weightedAverage(T)")],x2[s2][:,0])/(x2[s2][-1,0]-x2[s2][0,0])-273.15; dT=c["Tw_C"]-c["Ta_C"]
    n=[l for l in open(d+"/constant/polyMesh/boundary")]; return dict(cells_deep=c["cells"],cells=c["cells_total"],lps_both=c["lps_both"],entry=c["entry"],Re=round(c["Re"]),W={k:round(v,3) for k,v in hot.items()},wobble_pct=round(100*q["frame"][1]/q["frame"][0],1),W_per_K_side=round(W/dT,4),W_per_K_both=round(2*W/dT,3),dp_Pa=round(float(pi.mean()),2),T_out_C=round(float(To),2),heat_in_air_W=round(m*1007*(To-c["Ta_C"]),3),time=x1[-1,0])
def fins(d,c):
    q=flux(d,.5); W=(q["base"][0]+q["fin"][0])*c["halves"]; h1,x=series(d,"pin"); return dict({k:c[k] for k in("cells","cells_total","pitch","thick","rib","lps","both")},Re=round(c["Re"]),m_s=round(c["U"],2),W_per_K=round(W/(c["Tw_C"]-c["Ta_C"]),4),dp_Pa=round(float(x[x[:,0]>.5*x[-1,0]][:,h1.index("areaAverage(p_rgh)")].mean()-1e5),2),wobble_pct=round(100*q["fin"][1]/q["fin"][0],2))
def cloth(d,c):
    h,x=series(d,"draw"); hb,xb=series(d,"blow"); _,pr=series2(d); s=x[:,0]>.7*x[-1,0]; m=lambda n:x[s][:,h.index(f"weightedAverage({n})")]; T=m("T")-273.15; u=m("used"); half=len(T)//2
    return dict({k:c[k] for k in("cells","gap","lps","mm_s","zin","zout","hem","dT","skin","front","down","lip") if k in c},T_drawn_C=round(T.mean(),2),drift_K=round(T[half:].mean()-T[:half].mean(),2),used_again=round(u.mean(),3),out_C=round(float(xb[xb[:,0]>.7*xb[-1,0]][:,hb.index("areaAverage(T)")].mean()-273.15),1),under_cloth_Pa=(pr[pr[:,0]>.7*pr[-1,0]][:,1:].mean(0)-1e5).round(2).tolist(),time=float(x[-1,0]))
def jet(d,c):
    """hottest and fastest air 50, 100, 200 and 300 mm behind the heel, last state, all heights and sides"""
    import pyvista as pv; open(d+"/c.foam","w").close(); r=pv.OpenFOAMReader(d+"/c.foam"); r.cell_to_point_creation=False; r.set_active_time_value(r.time_values[-1]); g=r.read()["internalMesh"]; X=g.cell_centers().points*1e3; T=np.asarray(g.cell_data["TMean"] if "TMean" in g.cell_data else g.cell_data["T"])-273.15; U=np.linalg.norm(np.asarray(g.cell_data["U"]),axis=1); R=np.hypot(X[:,0],X[:,1]); o={}
    for b in(50,100,200,300): k=(np.abs((-X[:,0]-59 if c.get("mouth") else R-44)-b)<np.maximum(6,.08*b))&(X[:,0]<0)&(np.abs(X[:,1])<100)&(X[:,2]<600); m=np.argmax(T[k]); o[str(b)]=dict(T_C=round(float(T[k][m]),1),at_z=round(float(X[k][m,2])),fastest_m_s=round(float(U[k].max()),2),floor_m_s=round(float(U[k&(X[:,2]<8)].max()),2))
    return o
def touch(d):
    """air touching the parts at the heel, mean and hottest over each part's faces, last state (walls take no heat: the hottest they can get)"""
    import pyvista as pv; r=pv.OpenFOAMReader(d+"/c.foam"); r.cell_to_point_creation=False; r.set_active_time_value(r.time_values[-1]); b=r.read()["boundary"]; o={}
    for k in("skirt","spring","blade","foot"): m=b[k].compute_cell_sizes(); T=np.asarray(m.cell_data["T"])-273.15; A=m.cell_data["Area"]; o[k]=[round(float((T*A).sum()/A.sum()),1),round(float(T.max()),1)]
    return o
def frames(d):
    """the kept pictures, small: T in 1/100 K over 0 C, share used in 1/10000, speed in mm/s"""
    import pyvista as pv; F=sorted(glob.glob(d+"/postProcessing/pic/*/*.vtk")+glob.glob(d+"/postProcessing/pic/*/*.vtp"),key=lambda f:float(f.split("/")[-2])); D={}
    for f in F: m=pv.read(f); a=m.cell_data if "T" in m.cell_data else m.point_data; D.setdefault("t",[]).append(float(f.split("/")[-2])); D.setdefault("T",[]).append(np.round((np.asarray(a["T"])-273.15)*100).astype("i2")); D.setdefault("used",[]).append(np.round(np.asarray(a["used"])*1e4).astype("i2")); D.setdefault("U",[]).append(np.round(np.asarray(a["U"])*1e3).astype("i2"))
    if F: np.savez_compressed(d+"/frames.npz",points=m.points.astype("f4"),faces=m.regular_faces.astype("i4"),**{k:np.array(v) for k,v in D.items()})
def series2(d):
    f=sorted(glob.glob(d+"/postProcessing/under/*/p_rgh"))[-1]; return 0,np.array([[float(v) for v in l.split()] for l in open(f) if l[0]!="#"])
if __name__=="__main__":
    for d in sys.argv[1:]:
        c=json.load(open(d+"/case.json")); o=(flat if c.get("flat") else fins if c.get("fins") else cloth if c.get("cloth") else duct)(d,c)
        if c.get("half") and glob.glob(d+"/[1-9]*"): o["behind_heel_mm"]=jet(d,c)
        if c.get("mouth") and glob.glob(d+"/[1-9]*"): o["air_at"]=touch(d)
        if c.get("frames"): frames(d)
        print(d,json.dumps(o,default=float))
