"""Shared by the recount, numbers 4 to 7: what walking and stairs ask of the two motors, as copper heat and current from the battery.
Moments and angles: measured strides of able people, moments as their authors publish them, never our model of them: Lencioni and others 2019 (level) https://doi.org/10.1038/s41597-019-0323-z ; Molinaro and others 2024 (stairs) https://zenodo.org/records/10849318
Assumed: the leg gives the whole measured moment; walkers of 1.1 to 1.4 m/s; helper spring by the closed formula of Almen and Laszlo from the drawn discs."""
import runpy
from solids import *
M2=runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)),"2.py")); TQ=M2["TQ"]; J=M2["joints"](); lever=M2["lever"]
def disc_force(s,De=34.,Di=16.3,t=2.,h=.85,E=206e3,nu=.3):
    """N one disc spring pushes at deflection s mm (Almen and Laszlo 1936)"""
    d=De/Di; K=1/np.pi*((d-1)/d)**2/((d+1)/(d-1)-2/np.log(d)); return 4*E/(1-nu**2)*t**4/(K*De**2)*s/t*((h/t-s/t)*(h/t-s/(2*t))+1)
def spring_moment(up):
    """Nm, toes pushed down, at UP degrees toes up. Pin 18.2 mm from the ankle's axis (drawn); 20 discs in a row, squeezed to 2.722 mm height when drawn, 2.85 free"""
    c=M2["mid"]("ankle","spring_pin")-J["ankle"]["axis"]; r=np.hypot(*c); a=np.radians(np.clip(up,0,None)); n=len(part("ankle","disc_up")["T"])+len(part("ankle","disc_down")["T"])
    free,drawn=2.85,float(np.ptp(mesh("ankle","disc_up")[0][:,2])); x=r*np.sin(a); s=free-drawn+x/n; return np.where(np.asarray(up)>0,disc_force(s)*r*np.cos(a)/1000,0.)
def inertia(m,ids):
    """kg m2 about the screw's axis, from the drawn solids: thin shells of the mesh summed by the divergence theorem"""
    rho=dict(steel=7820,steel_ground=7820,steel_black=7820,al_milled=2810,magnet=7500,plastic_black=2000,bronze=8800); I=0
    for q in out(m)["parts"]:
        if q["id"] not in ids: continue
        v,f=mesh(m,q["id"]); loc=place(v,q["T"][0]); 
        for T in q["T"]:
            w=place(v,T); 
            if m=="kdrive": o=J["knee"]
            else: o=J["ankle"]
            p=np.array([o["trun"][0],0,o["trun"][1]]); e=np.array([o["eye"][0],0,o["eye"][1]]); u=(e-p)/np.linalg.norm(e-p); w=w-p; k=w@u; a=w-k[:,None]*u; e1=np.array([0,1.,0]); e2=np.cross(u,e1); X=a@e1; Y=a@e2
            P=np.stack([X,Y,k],1); A,B,C=P[f[:,0]],P[f[:,1]],P[f[:,2]]; det=np.einsum('ij,ij->i',A,np.cross(B,C)); S=0
            for ax in(0,1): x,y,z=A[:,ax],B[:,ax],C[:,ax]; S+=(det*(x*x+y*y+z*z+x*y+y*z+z*x)/60).sum()
            I+=S*1e-15*rho.get(q["mat"],7820)
    return I
SPIN=dict(knee=inertia("kdrive",{"screw","hub","taper_sleeve","lock_nut","friction_disc","washer_shaft","bearing_sleeve"}),ankle=inertia("adrive",{"screw","hub","taper_sleeve","lock_nut","washer_shaft","bearing_sleeve"}))
ROTOR=.09e-4                                       # kg m2, maker's sheet: magnets and back iron
PAR=dict(eta=.90,drag=.02,fe=8.,shunt=.0045,sw=.06,idle=.8,electronics=3.,fans=4.1,brake=2.5,Tw=100.,Tm=80.)   # efficiency; Nm drag of seals and bearing at the motor; W iron loss at 405 rad/s (the sheet's best efficiency of 87 % would allow 15, a table for such sheet steel says 4); ohm a phase and W per A for the drive board; W at rest, each
def amps(T,Tm):
    """amplitude of the phase current for a motor torque, from the maker's curve: straight at .052 Nm/A, 20 % under it at 42.4 A; magnets weaken .11 % a degree"""
    T=np.abs(T)/(1-.0011*(Tm-22)); I=T/TQ["kT"]
    for _ in range(40): I=T/(TQ["kT"]*(1-.2*np.clip(I/TQ["I_peak"],0,1.6)**1.6))
    return I
def arm(j,deg):
    "lever in mm at many angles at once"
    a=np.radians(deg); e=j["eye"]-j["axis"]; x=np.cos(a)*e[0]-np.sin(a)*e[1]; z=np.sin(a)*e[0]+np.cos(a)*e[1]; dx=j["trun"][0]-j["axis"][0]-x; dz=j["trun"][1]-j["axis"][1]-z; return np.abs(x*dz-z*dx)/np.hypot(dx,dz)
def joint(n,deg,mom,T,p=PAR):
    """one stride of one joint: angle in degrees (bend, or toes up), moment in Nm that the drive must give (stretching the knee, pushing the toes down), time T s. Returns heat and power of its motor"""
    j=J[n]; N=len(deg); dt=T/(N-1); w=np.gradient(np.radians(deg),dt); r=arm(j,deg)/1000   # +turn is bend at the knee, toes up at the ankle
    lead=j["lead"]/1000; ratio=2*np.pi*r/lead; wm=w*ratio; am=np.gradient(wm,dt); F=mom/r                                  # the push that stretches makes the drive longer: moment and bend work against each other
    P=-F*r*w                                                                                                          # W the joint gives
    e=np.where(P>=0,1/p["eta"],p["eta"]); I0=SPIN[n]+ROTOR; Tm=F*lead/(2*np.pi)*e-np.sign(wm)*p["drag"]-I0*am            # motor torque that stretches; the motor turns by -wm
    I=amps(Tm,p["Tm"]); Rph=TQ["R_tt"]/2*(1+.00393*(p["Tw"]-20)); cu=1.5*I**2*Rph; fe=p["fe"]*np.clip(np.abs(wm)/405,0,None)**1.5; inv=1.5*I**2*p["shunt"]+p["sw"]*I+p["idle"]; el=Tm*(-wm)+cu+fe+inv
    m=lambda x:float(np.trapezoid(x,dx=dt)/T); fr=np.abs(F*lead/(2*np.pi)*wm)*np.abs(e-1)+np.abs(wm)*p["drag"]
    return dict(cu=m(cu),fe=m(fe),inv=m(inv),el=m(el),mech=m(P),friction=m(fr),mech_plus=m(np.clip(P,0,None)),I_rms=float(np.sqrt(m(I**2))),T_rms=float(np.sqrt(m(Tm**2))),I_max=float(I.max()),T_max=float(np.abs(Tm).max()),rpm=float(np.abs(wm).max()*9.549),F_max=float(np.abs(F).max()),mom_max=float(np.abs(mom).max()))
def strides(kind):
    """list of (person, bend, moment that stretches the knee, toes up, moment that pushes the toes down, time) per kg"""
    if kind=="level":
        Z=np.load(REPO+"/analysis/gait/data/lencioni_strides.npz"); s=(Z["task"]==0)&(Z["v"]>1.1)&(Z["v"]<1.4)
        return [(int(Z["sub"][i]),Z["knee"][i].astype(float),Z["mknee"][i].astype(float),Z["ank"][i].astype(float),Z["mank"][i].astype(float),float(Z["T"][i]),float(Z["v"][i])) for i in np.where(s)[0] if np.isfinite(Z["mknee"][i]).all() and np.isfinite(Z["knee"][i]).all() and np.isfinite(Z["mank"][i]).all() and np.isfinite(Z["ank"][i]).all() and Z["T"][i]>0]
    Z=np.load(REPO+"/analysis/gait/data/molinaro_stairs.npz"); s=[i for i,t in enumerate(Z["task"]) if kind in str(t)]
    return [(str(Z["sub"][i]),Z["knee"][i].astype(float),Z["mknee"][i].astype(float),Z["ankle"][i].astype(float),Z["mankle"][i].astype(float),float(Z["T"][i]),0.) for i in s]
def smooth(a,k=5): b=np.concatenate([a[-k-1:-1],a,a[1:k+1]]); w=np.hanning(k+2)[1:-1]; return np.convolve(b,w/w.sum(),"same")[k:-k]
def need(kind,kg,p=PAR,gain=1.,spring=True):
    """mean over people (each counted once) of what a walker of KG asks; joules a stride and W"""
    R={}; 
    for s,k,mk,a,ma,T,v in strides(kind):
        K=joint("knee",smooth(k),gain*smooth(mk)*kg,T,p); sp=spring_moment(smooth(a)) if spring else 0; A=joint("ankle",smooth(a),smooth(ma)*kg-sp,T,p)
        base=p["electronics"]+p["fans"]+p["brake"]; tot=K["el"]+A["el"]+base; R.setdefault(s,[]).append(dict(T=T,v=v,base=base,W=tot,J=tot*T,**{"k_"+x:y for x,y in K.items()},**{"a_"+x:y for x,y in A.items()}))
    P=[{x:float(np.mean([q[x] for q in L])) for x in L[0]} for L in R.values()]; return {x:float(np.mean([q[x] for q in P])) for x in P[0]},P
if __name__=="__main__":
    print("inertia of screw, hub and so on, kg m2",SPIN); print("spring Nm at 0+,5,10,15,20 up",spring_moment(np.array([.01,5,10,15,20])).round(1))
    for kind in("level","up","down"):
        try: L=strides(kind)
        except Exception as e: print(kind,e); continue
        print(kind,len(L),"strides; mean T",np.mean([x[5] for x in L]).round(2))
        for kg in(80,100): m,_=need(kind,kg); print(kg,{k:round(v,2) for k,v in m.items()})
