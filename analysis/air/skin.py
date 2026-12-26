"""The leg's outline as a thin sheet for the model of the inside only, and what a wind does to it.
   sheet(folder)        writes <folder>/skin.obj: the outline 1 mm inside the covers' outer face, z 100 to 500 mm, with a floor and a roof. Where it meets no solid it is an opening
   CP, NU               pressure and heat transfer round a cylinder, read off Schmidt and Wenner's figures (NACA TM 1050, https://ntrs.nasa.gov/citations/20000043165)
   film(V)              W/m2K at angle a from the front, from their curve at Re 8290, carried to our speed with the power between their two lowest runs
   swing()              the wind the middle of the shin feels through a stride, from the walking data of analysis/gait"""
import sys,os,json; from math import *; import numpy as np
HERE=H=os.path.dirname(os.path.abspath(__file__))
ANG=np.array([0,10,20,30,40,50,60,70,75,80,90,100,110,120,140,160,180.])
CP=np.array([1.,.95,.74,.42,.04,-.38,-.74,-.98,-1.02,-1.0,-.95,-.88,-.80,-.74,-.72,-.70,-.68])      # Fig. 8, Re 39,800, their lowest with pressures; read off by eye, +-0.05
NU=np.array([92,91.5,90,88,85,79,71,56,46,37,20,22.5,26,29.5,31.5,40,46.])                       # Fig. 4, Re 8290; by eye, +-1.5. Its mean round the ring must come to 51.4 (Table IV)
EVEN=51.4/float(np.trapezoid(NU,ANG)/180)                      # my reading of the curve has a mean of 52.5; brought to their table
Z0,Z1,IN=100.,500.,1.
def film(a_deg,V,D=.1):
    Re=V*D/1.94e-5; m=log(76/51.4)/log(15550/8290); return np.interp(np.abs(a_deg),ANG,NU)*EVEN*(Re/8290)**m*.02803/D
def cp(a_deg): return np.interp(np.abs(a_deg),ANG,CP)
def angle(X,L):
    c=np.interp(X[:,2],range(701),[L.env(z)[0] for z in range(701)]); return np.degrees(np.arctan2(np.abs(X[:,1]),X[:,0]-c))
def sheet(folder,n=240,dz=2.):
    sys.path.insert(0,folder+"/tree/v2"); sys.dont_write_bytecode=True; import layout as L
    zs=np.arange(Z0,Z1+.1,dz); t=np.linspace(0,2*pi,n,endpoint=False); f=2/L.P; V=[]
    for z in zs: c,a,b=L.env(z); V.append(np.c_[c+(a-IN)*np.sign(np.cos(t))*np.abs(np.cos(t))**f,(b-IN)*np.sign(np.sin(t))*np.abs(np.sin(t))**f,np.full(n,z)])
    V=np.concatenate(V); m=len(zs); F=[]
    for i in range(m-1):
        for j in range(n): a,b=i*n+j,i*n+(j+1)%n; F+=[(a,b,b+n),(a,b+n,a+n)]
    lo,hi=len(V),len(V)+1; V=np.r_[V,[[L.env(Z0)[0],0,Z0],[L.env(Z1)[0],0,Z1]]]; F+=[(lo,(j+1)%n,j) for j in range(n)]; F+=[(hi,(m-1)*n+j,(m-1)*n+(j+1)%n) for j in range(n)]
    with open(folder+"/skin.obj","w") as g: g.write("".join(f"v {x:.6f} {y:.6f} {z:.6f}\n" for x,y,z in V/1000)+"g opening\n"+"".join(f"f {a+1} {b+1} {c+1}\n" for a,b,c in F))
    # a point surely in the air inside: the one farthest from any solid
    from scipy import ndimage as nd; Z=np.load(folder+"/labels.npz"); S=Z["solid"][:,:,150:480]; D=nd.distance_transform_edt(~S).astype("f4"); I=np.indices(S.shape).reshape(3,-1).T+.5+Z["lo"]+(0,0,150); E=np.array([L.env(z) for z in range(701)])[I[:,2].astype(int)]; k=((np.abs(I[:,0]-E[:,0])/(E[:,1]-6))**L.P+(np.abs(I[:,1])/(E[:,2]-6))**L.P)<1; d=D.ravel()*k; p=I[d.argmax()]; json.dump(dict(point_mm=p.tolist(),clear_mm=float(d.max())),open(folder+"/point.json","w")); print("inside point",p,"clear",d.max())
def outside(folder,V):
    """measured film, mean over each outer surface of the leg by the angle of every small face, W/m2K: {surface: (as walked, 20 % less, 20 % more, share of area ahead of 80 degrees)}. Smooth round cylinder, wind square to it, no edges, no free ends"""
    sys.path.insert(0,folder+"/tree/v2"); sys.dont_write_bytecode=True; import layout as L; v=[];F={};g=None
    for l in open(folder+"/leg.obj"):
        q=l.split()
        if q[0]=="v": v.append(q[1:4])
        elif q[0]=="g": g=q[1]
        elif q[0]=="f": F.setdefault(g,[]).append(q[1:4])
    v=np.array(v,float)*1000; o={}
    for k in("frame","shin_lower","shin_upper","brow","calf_lower","calf_upper"):
        if k not in F: continue
        t=v[np.array(F[k],int)-1]; A=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2; X=t.mean(1); a=angle(X,L); z=X[:,2]; D=np.array([L.env(q)[2]*2 for q in range(701)])[np.clip(z.astype(int),0,700)]/1000; h=film(a,V,D); m=(h*A).sum()/A.sum(); o[k]=dict(film=round(float(m),1),less=round(float(.8*m),1),more=round(float(1.2*m),1),front_share=round(float(A[a<80].sum()/A.sum()),2),area_cm2=round(float(A.sum()/100),0))
    return o
def still(T,room,Hi):
    """upright wall Hi m high in still air, mean W/m2K without rays: Ostrach's laminar layer, local Nu = 0.5058 (Gr/4)^0.25 at Pr 0.72 (63.6 at Gr 1e9), mean 4/3 of the local at the top"""
    import air; t=(T+room)/2+273.15; nu=float(air.mu(t)/air.rho(t)); Gr=9.81/(room+273.15)*(T-room)*Hi**3/nu**2; return 4/3*.5058*(Gr/4)**.25*float(air.k(t))/Hi
def write(folder):
    sys.path.insert(0,folder+"/tree/v2"); sys.path.insert(0,H); sys.dont_write_bytecode=True; import layout as L; g=json.load(open(folder+"/geom.json")); D=float(np.mean([L.env(z)[2]*2 for z in range(100,501)]))/1000; s=swing(); r=s["steady_wind_of_same_film"]/s["speed"] if "speed" in s else s["steady_wind_of_same_film"]/1.25; b=lambda x:dict(film=round(x,1),low=round(.8*x,1),high=round(1.2*x,1)); W={}
    for v in(1.,1.25,1.5):
        u=r*v; Re=u*D/1.94e-5; m=float(np.trapezoid(film(ANG,u,D),ANG)/180); a=np.arange(0,181,10); plate=.664*sqrt(Re)*.71**(1/3)*.02803/D
        W[f"{v:.2f}"]=dict(walking_m_s=v,wind_used_m_s=round(u,3),Re=round(Re),label="measured by Schmidt and Wenner, carried down from Re 8,290 to ours by their slope (assumed)",mean_round_the_ring=b(m),angle_deg=a.tolist(),film_at_angle=[round(float(x),1) for x in film(a,u,D)],by_surface=outside(folder,u),flat_side_if_flow_stays_on_it=dict(film=round(plate,1),label="theory (laminar layer on a sharp-edged plate as long as the shin is wide), not measured, no source opened"))
    S={f"{T} C":dict(frame_0p40_m_high=b(still(T,30.,.4)),shell_0p18_m_high=b(still(T,30.,.18))) for T in(40,50,60,70)}
    o=dict(what="Heat given to the room's air by the OUTER faces, W/m2K, convection only: add rays yourself. To be used with wall minus room temperature. Nothing here has been built or measured on this leg",
      made_from=g["made_from"],commit=g["commit"],script="python analysis/air/skin.py film <geometry folder>",width_across_the_wind_m=round(D,4),air="film temperature 50 C: 0.02803 W/mK, 1.94e-5 m2/s",
      source=dict(link="https://ntrs.nasa.gov/citations/20000043165",what="NACA TM 1050: mean Nu 51.4 at Re 8,290 and 76 at Re 15,550 (Table IV, read as numbers); curve round the angle read off Fig. 4 by eye, +-1.5 in Nu, then brought to the table's mean"),
      assumed=["Re below their lowest run: their slope between the two lowest runs carried on (exponent %.3f)"%(log(76/51.4)/log(15550/8290)),"wind = %.3f x walking speed: the steady wind with the same mean film as the middle of the shin swinging, from our gait data at 1.25 m/s, the same ratio at the other speeds; room without wind"%r,"wind from the front, square to the shin; no trousers"],
      band="20 % either way, chosen, not measured",
      shape="They measured a smooth round cylinder. The leg is a bundle: covers in front, flat frame faces with edges at the sides, seams. No source opened for this shape. The frame's faces lie mostly at the side and behind, where a round cylinder has its poorest film; if the flow stays on them as on a plate the film is flat_side_if_flow_stays_on_it. Expect the frame between the two, and trust its film less than the 20 % band",
      walking=W,standing_still=dict(label="theory, NOT Schmidt and Wenner: laminar layer on an upright plate, Ostrach, NACA Report 1111; its author finds it in very good agreement with measurements in air",link="https://ntrs.nasa.gov/citations/19930092147",assumed="undisturbed room air of 30 C at the foot of each face; faces upright and flat",by_wall_temperature=S))
    json.dump(o,open(H+"/film_outside.json","w"),indent=1); return o
def swing(case="level_1.25"):
    """the hip runs on at the walking speed; thigh and shank turn as measured (hip and knee angles, thigh 0.42 m, shin's middle 0.22 m below the knee: assumed). Rise and fall of the hip left out"""
    g=json.load(open(H+"/../gait/gait.json"))["cases"][case]; T=g["stride_s"]; h,k=(np.unwrap(np.radians(np.array(g[q],float)[:100])) for q in("hip_deg","knee_deg")); s=h-k; dt=T/100; d=lambda y:(np.roll(y,-1)-np.roll(y,1))/2/dt; x=.42*np.sin(h)+.22*np.sin(s); z=-.42*np.cos(h)-.22*np.cos(s); u=g["speed_mps"]+d(x); v=np.hypot(u,d(z)); m=log(76/51.4)/log(15550/8290)
    return dict(case=case,mean_m_s=float(v.mean()),least=float(v.min()),most=float(v.max()),mean_forward=float(u.mean()),steady_wind_of_same_film=float((v**m).mean()**(1/m)),steady_wind_of_same_pressure=float(sqrt((u*np.abs(u)).mean())) if (u*np.abs(u)).mean()>0 else 0.,backwards_share=float((u<0).mean()))
if __name__=="__main__":
    if sys.argv[1:2]==["film"]:
        o=write(os.path.abspath(sys.argv[2])); print("width",o["width_across_the_wind_m"]); [print(k,w["wind_used_m_s"],w["Re"],w["mean_round_the_ring"],{a:b["film"] for a,b in w["by_surface"].items()},"plate",w["flat_side_if_flow_stays_on_it"]["film"]) for k,w in o["walking"].items()]; print(json.dumps(o["standing_still"]["by_wall_temperature"])); print(o["assumed"][1][:60]); sys.exit()
    print("mean Nu round the ring, read by eye:",round(float(np.trapezoid(NU,ANG)/180),1),"their table 51.4"); [print(swing(c)) for c in("level_0.8","level_1.25","stair_up")]
    if len(sys.argv)>1: sheet(os.path.abspath(sys.argv[1]))
