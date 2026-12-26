"""From a finished leg case: what the air behind the covers is like, where it goes in and out, and the lines it follows.
   python post.py <case> [<case> ...]                 writes <case>/air.json, <case>/lines.npz, <case>/cut.png
   python post.py pack still=<case> walking=<case>    writes field.bin + field.json for the page (form described in field.json itself)"""
import sys,os,json,glob; from math import *; import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
H=os.path.dirname(os.path.abspath(__file__)); WORK=os.path.expanduser("~/v2/air")
def outline(geo):
    sys.path.insert(0,geo+"/tree/v2"); sys.dont_write_bytecode=True; import layout as L; T=np.array([L.env(z) for z in range(701)])
    def deep(X):
        """mm inside the outline"""
        c,a,b=T[np.clip(np.round(X[:,2]).astype(int),0,700)].T; x,y=X[:,0]-c,X[:,1]; f=(np.abs(x)/a)**L.P+(np.abs(y)/b)**L.P; r=np.hypot(x,y); return np.where(f>1e-9,r*(np.maximum(f,1e-9)**(-1/L.P)-1),np.minimum(a,b))
    return deep,T,L
def load(d):
    import pyvista as pv; open(d+"/case.foam","w").close(); r=pv.OpenFOAMReader(d+"/case.foam"); r.cell_to_point_creation=False; r.set_active_time_value(r.time_values[-1]); m=r.read(); g=m["internalMesh"]; t=r.time_values[-1]
    u="UMean" if "UMean" in g.cell_data else "U"; T="TMean" if "TMean" in g.cell_data else "T"; return g,m["boundary"],u,T,t
def vents(g,un,tn,deep,Ta,geo):
    """air that crosses the skin of the leg (a surface 1 mm inside the outline), by opening: cm3/s in, cm3/s out, W carried out. Openings: v2/vents.json; the rest is gaps, the open ankle and the open knee"""
    f=geo+"/tree/v2/vents.json"; Vn=json.load(open(f))["vents"] if os.path.exists(f) else []; p=g.cell_data_to_point_data(); p.point_data["dp"]=deep(np.asarray(p.points)*1000); s=p.clip_box((-.12,.1,-.08,.08,.1,.5),invert=False).contour([1.],scalars="dp"); s=s.compute_cell_sizes(length=False,volume=False); s=s.cell_data_to_point_data().point_data_to_cell_data() if False else s; q=s.point_data_to_cell_data(); X=q.cell_centers().points*1000; A=np.array(s.cell_data["Area"]); F=np.asarray(s.faces).reshape(-1,4)[:,1:]; P=np.asarray(s.points)*1000; n=np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]); n/=np.maximum(np.linalg.norm(n,axis=1),1e-12)[:,None]; e=deep(X+n*.5)-deep(X-n*.5); n*=-np.sign(e)[:,None]
    u=(np.asarray(q.cell_data[un])*n).sum(1); T=np.asarray(q.cell_data[tn])-(273.15 if np.asarray(q.cell_data[tn]).mean()>200 else 0); Q=u*A*1e6; W=1.10*1007*u*A*(T-Ta); who=np.full(len(X),"gaps, ankle and knee ends",dtype=object)
    for v in Vn:
        r=np.linalg.norm(X-np.array(v["at"]),axis=1); k=r<max(v["length"],v["width"])/2+3; g_=v["id"].rsplit("_",1)[0]; who[k]="calf slots, low" if g_.startswith("calf_low") else "calf slots, high" if g_.startswith("calf_high") else g_
    o={}
    for k in sorted(set(who)): j=who==k; o[k]=dict(in_cm3_s=round(float(-Q[j&(Q<0)].sum()),1),out_cm3_s=round(float(Q[j&(Q>0)].sum()),1),W_out=round(float(W[j].sum()),2),open_cm2=round(float(A[j].sum()*1e4),1))
    return o
def openings(b,un,tn,Ta,geo):
    """the same from the opening faces of an inside-only case (skin.py)"""
    import skin; f=geo+"/tree/v2/vents.json"; Vn=json.load(open(f))["vents"] if os.path.exists(f) else []; m=b["opening"].compute_cell_sizes(length=False,volume=False); m=m if hasattr(m,"compute_normals") else m.extract_surface(); m=m.compute_normals(cell_normals=True,point_normals=False,consistent_normals=False,auto_orient_normals=False)
    X=np.asarray(m.cell_centers().points)*1000; A=np.asarray(m.cell_data["Area"]); n=np.asarray(m.cell_data["Normals"]); u=(np.asarray(m.cell_data[un])*n).sum(1); T=np.asarray(m.cell_data[tn]); Q=u*A*1e6; W=1e5/287.1/T*1007*u*A*(T-Ta-273.15); who=np.full(len(X),"gaps between shells and frame",dtype=object); who[X[:,2]<skin.Z0+1.2]="ankle end"; who[X[:,2]>skin.Z1-1.2]="knee end"
    for v in Vn: r=np.linalg.norm(X-np.array(v["at"]),axis=1); k=(np.abs(X[:,2]-v["at"][2])<v["width"]/2+1.5)&(r<max(v["length"],v["width"])/2+3); i=v["id"].rsplit("_",1)[0]; who[k]="calf slots, low" if i.startswith("calf_low") else "calf slots, high" if i.startswith("calf_high") else i
    o={}
    for k in sorted(set(who)): j=who==k; o[k]=dict(in_cm3_s=round(float(-Q[j&(Q<0)].sum()),1),out_cm3_s=round(float(Q[j&(Q>0)].sum()),1),W_out=round(float(W[j].sum()),2),open_cm2=round(float(A[j].sum()*1e4),1))
    return o
def one(d):
    import pyvista as pv; c=json.load(open(d+"/case.json")); geo=os.path.join(WORK,c["geometry"]); deep,TAB,L=outline(geo); g,b,un,tn,t=load(d); print(d,"time",t,"cells",g.n_cells,un,tn,flush=True)
    g=g.compute_cell_sizes(length=False,area=False,volume=True); V=np.abs(g.cell_data["Volume"]); X=g.cell_centers().points*1000; U=np.array(g.cell_data[un]); T=np.array(g.cell_data[tn])-273.15; dp=deep(X); z=X[:,2]; ins=(dp>2.5)&(z>150)&(z<484); sp=np.linalg.norm(U,axis=1); Ta=c["Ta_C"]
    m=lambda k:float((T[k]*V[k]).sum()/V[k].sum()); o=dict(inside_air_C=round(m(ins),2),inside_air_cm3=round(float(V[ins].sum()*1e6),1),inside_speed_mean_m_s=round(float((sp[ins]*V[ins]).sum()/V[ins].sum()),4),inside_speed_top_m_s=round(float(np.percentile(sp[ins],99.5)),3)); P={}
    for n,k in dict(ankle_motor_bay=(z>150)&(z<252)&(X[:,0]<8),drive_boards_bay=(z>160)&(z<284)&(X[:,0]>8),knee_motor_bay=(z>252)&(z<330)&(X[:,0]<8),above_knee_motor=(z>=330)&(z<436)&(X[:,0]<0),knee=(z>=436)).items():
        k=k&ins; P[n]=dict(air_C=round(m(k),1),speed_m_s=round(float((sp[k]*V[k]).sum()/V[k].sum()),4)) if k.any() else None
    o["places"]=P
    # air that rises through level cuts inside the outline, cm3/s: total up, total down
    lev={}
    for q in (160,185,210,240,265,281,300,340,380,420,450,480):
        s=g.slice(normal="z",origin=(0,0,q/1000)); s=s.compute_cell_sizes(length=False,volume=False); Y=s.cell_centers().points*1000; k=deep(Y)>2; w=np.array(s.cell_data[un])[:,2]*s.cell_data["Area"]*1e6; f=Y[:,0]>5; a=s.cell_data["Area"]*1e4
        lev[q]=dict(up=round(float(w[k&(w>0)].sum()),1),down=round(float(w[k&(w<0)].sum()),1),open_cm2=round(float(a[k].sum()),1),front_channel_cm2=round(float(a[k&f].sum()),2),front_channel_net=round(float(w[k&f].sum()),1))
    o["levels_cm3_s"]=lev; o["vents"]=openings(b,un,tn,Ta,geo) if c.get("kind")=="inside" else vents(g,un,tn,deep,Ta,geo); o["vent_W"]=round(sum(v["W_out"] for v in o["vents"].values()),2); json.dump(o,open(d+"/air.json","w"),indent=1); print(json.dumps(o),flush=True)
    # lines: start points in the air round the hot things, followed both ways
    rng=np.random.default_rng(3); box=g.clip_box((-.3,.2,-.2,.2,.0,.95),invert=False); box=box.cell_data_to_point_data(); hot=ins&(z<440); w=V*hot*(1+8*((T-Ta)/max(1.,(T[hot]-Ta).max()))); s=X[rng.choice(len(X),260,p=w/w.sum())]/1000; near=(~ins)&(dp>-14)&(z>90)&(z<560); s=np.r_[s,X[rng.choice(np.nonzero(near)[0],110)]/1000]
    q=box.streamlines_from_source(pv.PolyData(s),vectors=un,integration_direction="both",max_length=.6 if c["V"] else .5,initial_step_length=.4,max_step_length=.8,terminal_speed=1e-3); A=[]; P_=q.points*1000; S=np.linalg.norm(q.point_data[un],axis=1); Q=q.point_data[tn]-273.15; i=0; C=q.lines
    while i<len(C):
        n=C[i]; j=C[i+1:i+1+n]; i+=n+1
        if n<8: continue
        l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P_[j],axis=0),axis=1))]
        if l[-1]<15: continue
        e=np.linspace(0,l[-1],min(110,max(8,int(l[-1]/3)))); A.append(np.stack([np.interp(e,l,y) for y in(*P_[j].T,S[j],Q[j])],1))
    # skin: temperature of the wall, watts per m2 into the air
    K=[];names=[]
    for n in b.keys():
        if n not in c["surface_C"]: continue
        f=b[n]; hf=[k for k in f.cell_data if "wallHeatFlux" in k]; hf=[k for k in hf if k.endswith("Mean")] or hf; f=f.compute_cell_sizes(length=False,volume=False); a=f.cell_data["Area"]; N=int(min(1600,max(60,a.sum()*1e4*9))); j=rng.choice(f.n_cells,min(N,f.n_cells),replace=False,p=a/a.sum()); names.append(n); K.append(np.c_[f.cell_centers().points[j]*1000,np.full(len(j),c["surface_C"][n]),f.cell_data[hf[0]][j],np.full(len(j),len(names)-1)])
    np.savez(d+"/lines.npz",lines=np.concatenate(A),count=[len(a) for a in A],skin=np.concatenate(K),names=names)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,4,figsize=(15,11))
    for i,(nm,y) in enumerate((("speed, m/s, cut y=0",0.),("air C, cut y=0",0.),("speed, cut y=24",.024),("air C, cut y=24",.024))):
        G=pv.ImageData(dimensions=(261,1,631),spacing=(.001,1,.001),origin=(-.13,y+1e-5,0.)); r=G.sample(g); v=(np.linalg.norm(r.point_data[un],axis=1) if "speed" in nm else r.point_data[tn]-273.15).astype(float); v[r.point_data["vtkValidPointMask"]==0]=np.nan; v=v.reshape(631,261); h=ax[i].imshow(v,origin="lower",extent=(-130,130,0,630),cmap="viridis" if "speed" in nm else "inferno",vmin=0 if "speed" in nm else Ta,vmax=np.nanpercentile(v,99.5)); ax[i].set_title(nm); ax[i].set_facecolor("0.6"); fig.colorbar(h,ax=ax[i],shrink=.5)
    fig.tight_layout(); fig.savefig(d+"/cut.png",dpi=70); print("lines",len(A),"skin points",sum(map(len,K)))
def pack(kw):
    B=b"";J=dict(what="Air round the motors of the leg, solved with OpenFOAM; made by analysis/air/post.py pack. Nothing here was measured on a real leg.",binary="field.bin, little endian",units=dict(place="mm in leg coordinates (x forward, y left, z up)",speed="m/s",temperature="C",flux="W/m2 into the air"),
        lines="count: points in each line (uint16). xyz: int16 / 40. speed: uint8 * speed_step. temp: temp0 + uint8 * temp_step. The points of a line run the way the air goes, 3 mm or more apart",skin="xyz: int16 / 40. surface: uint8, index into names. flux: int16 / 4. temperature of a surface: surface_C (one value each; the solver held it)",cases={})
    def put(a):
        nonlocal B; B+=b"\0"*(-len(B)%4); o=len(B); B+=a.tobytes(); return dict(at=o,n=int(a.size),type=str(a.dtype))
    for n,d in kw.items():
        Z=np.load(d+"/lines.npz"); c=json.load(open(d+"/case.json")); L=Z["lines"]; S=Z["skin"]; ss=max(1e-4,float(np.percentile(L[:,3],99.7))/255); t0=float(L[:,4].min()); ts=max(1e-3,(float(L[:,4].max())-t0)/255); u8=lambda x:np.clip(np.round(x),0,255).astype("<u1"); i16=lambda x:np.clip(np.round(x),-32767,32767).astype("<i2")
        J["cases"][n]=dict(room_C=c["Ta_C"],wind_m_s=c["V"],cell_mm=c["cell_mm"],air=json.load(open(d+"/air.json"))["places"],surface_C=c["surface_C"],speed_step=ss,temp0=t0,temp_step=ts,line_count=put(Z["count"].astype("<u2")),line_xyz=put(i16(L[:,:3]*40)),line_speed=put(u8(L[:,3]/ss)),line_temp=put(u8((L[:,4]-t0)/ts)),names=[str(x) for x in Z["names"]],skin_xyz=put(i16(S[:,:3]*40)),skin_flux=put(i16(S[:,4]*4)),skin_surface=put(S[:,5].astype("<u1")))
    open(H+"/field.bin","wb").write(B); json.dump(J,open(H+"/field.json","w"),indent=1); print("field.bin",len(B),"bytes")
if __name__=="__main__":
    if sys.argv[1]=="pack": pack(dict(a.split("=",1) for a in sys.argv[2:]))
    else: [one(os.path.abspath(d)) for d in sys.argv[1:]]
