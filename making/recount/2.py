"""python making/recount/2.py [FOLDER]     the most the knee's motor and the ankle's motor give and hold, recounted (numbers 2 and 3)
Route: the place of every pin and the lead of both screws are measured on the drawn solids (the lead by laying a spiral through the groove's points); the motor's peak torque is read off the maker's sheet for torque over current.
Give = the motor pushes the load, friction eats some of it. Hold = the load pushes back, friction helps. Friction of a ball screw from handbooks: 90 % forward (85 to 95 with bearing and seals)."""
from solids import *
TQ=dict(T_peak=1.75,I_peak=42.4,T_rated=.54,I_rated=10.6,kT=.052,R_tt=.193,m_g=135,sheet="https://www.tq-group.com/filedownloads/files/products/robodrive/extended_data-sheets/DRVA_DB-ILM-Kits_ILM50x14_Rev201.pdf")
ETA=(.85,.90,.94)
def mid(m,i,n=None):
    q=part(m,i); P=np.concatenate([world(m,i,k)[0] for k in range(len(q["T"]))]); c=(P.min(0)+P.max(0))/2; return np.array([c[0],c[2]])
def lead(m,i="screw"):
    """mm a turn: which spiral do the groove's points lie on"""
    v,_=mesh(m,i); r=np.hypot(v[:,0],v[:,1]); th=np.arctan2(v[:,1],v[:,0]); best=(0,0)
    top=np.quantile(r,.98)
    for a in np.arange(3.4,top,.3):
        s=(r>a)&(r<a+.6)
        if s.sum()<800: continue
        for L in np.arange(1.,12.,.0025):
            q=abs(np.exp(1j*(2*np.pi*v[s,2]/L-th[s])).mean()); best=max(best,(q,L))
    return round(float(best[1]),2),round(float(best[0]),2)
def lever(axis,eye0,trun,turn):
    """distance (mm) from the joint's axis to the drive's line when the part with the eye has turned by TURN degrees, seen from the left; and the drive's length"""
    a=np.radians(turn); c,s=np.cos(a),np.sin(a); e=axis+np.array([[c,-s],[s,c]])@(eye0-axis); d=trun-e; L=np.hypot(*d); d=d/L; r=e-axis; return abs(r[0]*d[1]-r[1]*d[0]),L
def joints():
    return dict(knee=dict(axis=mid("knee","shaft"),eye=mid("knee","crank_pin"),trun=mid("kdrive","trunnion_sleeve"),lead=lead("kdrive")[0],sign=+1,span=(0,120),drive="kdrive"),
     ankle=dict(axis=mid("ankle","shaft"),eye=mid("ankle","fork_pin"),trun=mid("adrive","trunnion_pin"),lead=lead("adrive")[0],sign=-1,span=(-20,20),drive="adrive"))
def torque_per_Nm(j,ang,eta): r,_=lever(j["axis"],j["eye"],j["trun"],j["sign"]*ang); return 2*np.pi/(j["lead"]/1000)*eta*r/1000
if __name__=="__main__":
    J=joints(); out={}
    for n,(num,j) in zip(("knee","ankle"),((2,J["knee"]),(3,J["ankle"]))):
        A=np.arange(j["span"][0],j["span"][1]+.1,1.); R=np.array([lever(j["axis"],j["eye"],j["trun"],j["sign"]*a)[0] for a in A]); k=int(R.argmax()); flat=A[R>.99*R.max()]
        give=[TQ["T_peak"]*torque_per_Nm(j,A[k],e) for e in ETA]; hold=[TQ["T_peak"]*2*np.pi/(j["lead"]/1000)/e*R[k]/1000 for e in ETA[::-1]]
        where=dict(knee="degrees of bend",ankle="degrees, toes down positive")[n]
        out[n]=dict(name=f"The most the {n}'s motor can give and hold",unit="Nm",give=dict(theirs=round(give[1]),low=round(give[0]*.95),high=round(give[2]*1.02)),hold=dict(theirs=round(hold[1]),low=round(hold[0]*.95),high=round(hold[2]*1.02)),
          at=dict(theirs=float(A[k]),unit=where,within_1_percent=[float(flat[0]),float(flat[-1])]),lever_mm=round(float(R[k]),1),lever_at={f"{a:g}":round(float(r),1) for a,r in zip(A,R) if a%(20 if n=="knee" else 10)==0},lead_mm=j["lead"],push_give_N=round(give[1]/R[k]*1000),push_hold_N=round(hold[1]/R[k]*1000),frictionless=round(TQ["T_peak"]*2*np.pi/(j["lead"]/1000)*R[k]/1000,1),
          travel_mm=round(float(np.ptp([lever(j["axis"],j["eye"],j["trun"],j["sign"]*a)[1] for a in A])),1),copper_heat_at_peak_W=round(1.5*TQ["I_peak"]**2*TQ["R_tt"]/2),would_worry_me_percent=8,source=TQ["sheet"])
        save(num,out[n])
