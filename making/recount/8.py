"""python making/recount/8.py [FOLDER]     air past the drives' cooling plate and how warm the plate gets, recounted
Route: by hand from a handbook. Openings and ribs measured on the solids, pressure losses of each narrow place added up (sudden change, bend, laminar slot), set against the fan's catalogue end points. The plate as a ribbed slab with a laminar film."""
import sys; from walk import *
RHO,MU,CP,KAIR=1.146,1.90e-5,1007.,.0268      # air at 35 C
FAN=dict(P0=192.,Q0=6.0,W=2.04,n=2,what="40 x 40 x 15 at full 12 V: 192 Pa with no flow, 6.0 l/s with no resistance",source="search extract of the maker's table for 9GA0412P7G001; neither the sheet nor its curve could be opened")
def fan(q): x=q/FAN["Q0"]; return FAN["P0"]*(1-.75*x-.25*x**2) if x<1 else 0.     # Pa at q l/s per fan; shape between the ends assumed, real ones dip
def channels():
    """gap, depth, length (mm) and number of the slots between the ribs, by laying lines across the plate"""
    v,f=world("boards","plate"); A,B,C=v[f[:,0]],v[f[:,1]],v[f[:,2]]; d=(B[:,0]-A[:,0])*(C[:,2]-A[:,2])-(C[:,0]-A[:,0])*(B[:,2]-A[:,2]); ok=abs(d)>1e-9; d=np.where(ok,d,1)
    zs=np.arange(v[:,2].min()+2.013,v[:,2].max()-1,6.); xs=np.arange(v[:,0].min()+.13,v[:,0].max(),.5); air=[]; wet=[]
    for z in zs:
        a=p=0.
        for x in xs:
            u=((x-A[:,0])*(C[:,2]-A[:,2])-(C[:,0]-A[:,0])*(z-A[:,2]))/d; w=((B[:,0]-A[:,0])*(z-A[:,2])-(x-A[:,0])*(B[:,2]-A[:,2]))/d; s=ok&(u>=0)&(w>=0)&(u+w<=1)
            y=np.unique((A[s,1]+u[s]*(B[s,1]-A[s,1])+w[s]*(C[s,1]-A[s,1])).round(2))
            if len(y)>=8: g=y[2:-1:2]-y[1:-2:2]; g=g[(g>1)&(g<5)]; a+=g.sum()*.5; p+=2*len(g)*.5
        air.append(a); wet.append(p)
    air,wet=np.array(air),np.array(wet); n=10; L=float(np.ptp(v[:,2])); return dict(area=float(np.median(air)),wet=float(np.median(wet))+n*3.,wet_all=float(wet.mean()+30)*L/100,L=L)     # mm2, mm, cm2, mm
def slot(q,area,Dh,L,K=1.5):
    """Pa for q l/s through a narrow slot: laminar with rounding of fRe=85, plus K for going in and out"""
    v=q/1000/(area*1e-6); Re=RHO*v*Dh/1000/MU; fr=max(85/Re,.316/Re**.25 if Re>2500 else 0); return .5*RHO*v*v*(K+fr*L/Dh),v,Re
VENT={v["id"]:v["area_mm2"] for v in json.load(open(ROOT+"/v2/vents.json"))["vents"]} if os.path.exists(ROOT+"/v2/vents.json") else {}
IN=VENT.get("shin_inlet",379.); COL=VENT.get("fan_out_left",110.); DUCT=VENT.get("guard_duct_left",240.); BACK=VENT.get("duct_out_left",224.)
CH=channels(); Dh=4*CH["area"]/CH["wet"]
def loss(q,foam=1.,k=1.):
    v=lambda a:q/1000/(a*1e-6); h=lambda a,K:K*.5*RHO*v(a)**2; vf=q/1000/(IN*1e-6*1.3)
    parts={"way in, under the shin's edge":h(IN,1.7),"filter foam, 7 mm":foam*(MU/3e-8*vf+RHO*.1/3e-8**.5*vf**2)*.007,"ribs of the plate":slot(q,CH["area"]*1.15,Dh,CH["L"])[0],"over the wall and up past the knee's motor":h(320.,2.5),
     "collar behind the fans, two sides":h(2*COL,2.0),"gap between frame and guard, two sides":slot(q/2,DUCT,7.5,240.,2.0)[0],"back in to the ankle's motor":h(2*BACK,2.),"round the motor and out at the heel":h(500.,2.5)}
    return {a:b*k for a,b in parts.items()}
def flow(foam=1.,k=1.,speed=1.,leak=0.):
    lo,hi=0.,2*FAN["Q0"]
    for _ in range(50):
        q=(lo+hi)/2; p=speed**2*fan(q/2/speed); lo,hi=(q,hi) if p>sum(loss(q,foam,k).values()) else (lo,q)
    return q*(1-leak)
def plate(q,Nu=5.5,eff=.93):
    """W/K from plate to air counted from the air that comes in"""
    A=CH["wet_all"]*1e-4; c=RHO*CP*q/1000; UA=Nu*KAIR/(Dh/1000)*A*eff; return c*(1-np.exp(-UA/c)),UA,c
if __name__=="__main__":
    q=flow(); R=np.random.default_rng(1); S=[]; 
    for _ in range(400): S.append(flow(R.uniform(.4,2.5),R.uniform(.7,1.6),R.uniform(.85,1.),R.uniform(0,.2)))
    a,q,b=np.quantile(S,(.1,.5,.9)); g=plate(q); o={}
    for kind,kg in(("level",80),("level",100),("up",80),("up",100)):
        m,_=need(kind,kg); W=m["k_inv"]+m["a_inv"]; ga,gb=plate(a,4.5)[0],plate(b,7.)[0]; o[f"{dict(level='walking',up='stairs')[kind]}, {kg} kg"]=dict(boards_W=round(W,1),plate_over_the_air_coming_in=dict(theirs=round(W/g[0],1),low=round(.7*W/gb,1),high=round(1.6*W/ga,1)))
    save(8,dict(name="Air past the drive boards' cooling plate, and how warm the plate gets",unit="litres a second; degrees",litres_per_s=dict(theirs=round(q,2),low=round(float(a),2),high=round(float(b),2)),fans_push_Pa=round(fan(q/2)),where_the_push_goes_Pa={k:round(x) for k,x in loss(q).items()},
      ribs={k:round(x,1) for k,x in CH.items()},W_per_degree=round(g[0],2),W_per_degree_if_air_stayed_cool=round(g[1],2),plate=o,fan=FAN,would_worry_me_percent=35,note="over the air that comes in, not over the room: under a trouser leg that air is itself warmer than the room"))
