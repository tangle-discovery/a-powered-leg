"""python making/recount/9.py [FOLDER]     the smallest strength safety on the leg, recounted
Route: closed formulas at the places where I expected it worst, on cuts through the drawn solids. No finite elements, and ours not opened.
Load: the test of ISO 10328 for a wearer of 100 kg as open papers restate it (research/loads/loads.md, our record's inputs): a push of 4480 N (heel) or 4025 N (toe) along a slanted line, once, that must not break anything. Safety = what the place can bear, divided by that push.
How a leg is let down by a weak place is a matter of kind: 'gives way' = metal yields right through or fibre breaks; 'dents' = the maker's static rating, passed long before anything breaks."""
from solids import *
UP=dict(I=dict(F=4480.,top=(82.,-79.),bot=(-48.,45.),v=.964),II=dict(F=4025.,top=(55.,-40.),bot=(129.,-19.),v=.993))
KNEE=float(np.mean(world("knee","shaft")[0][:,2])); FLOOR=-23.
def load(c,z):
    """moment Nm (forward-back, sideways) and push N at height z of the drawing. The knee's axis stands at 500 of the standard's 650; above it we count up from there, below it down to the ankle at 80"""
    A=float(np.mean(world("ankle","shaft")[0][:,2])); u=500+(z-KNEE) if z>=KNEE else 80+(z-A)*(420/(KNEE-A)); q=UP[c]; t=u/650; f=q["bot"][0]+t*(q["top"][0]-q["bot"][0]); o=q["bot"][1]+t*(q["top"][1]-q["bot"][1]); N=q["F"]*q["v"]; return N*f/1000,N*o/1000,N
R=[]
def row(place,kind,S,lo,hi,how): R.append(dict(place=place,kind=kind,theirs=round(S,2),low=round(lo,2),high=round(hi,2),how=how))
# 1 load cell: four beams between hub and ring
v,_=world("socket","load_cell"); zc=595.; P=section([("socket","load_cell",0)],zc+.013)[6]; s=(np.abs(P[:,1])<7)&(P[:,0]>10)&(P[:,0]<24)
q=P[s]; q=q[q[:,0]<20.5]; w=q[np.isclose(np.abs(q[:,1]),np.min(np.abs(q[:,1])),atol=.02)]; b=2*float(np.min(np.abs(q[:,1]))); r0=float(np.hypot(w[:,0].min(),b/2)); r1=float(np.hypot(w[:,0].max(),b/2)); L=r1-r0
def column(v,f,x,y):
    """heights at which the upright line through (x,y) meets the skin"""
    A,B,C=v[f[:,0]],v[f[:,1]],v[f[:,2]]; d=(B[:,0]-A[:,0])*(C[:,1]-A[:,1])-(C[:,0]-A[:,0])*(B[:,1]-A[:,1]); ok=np.abs(d)>1e-9; d=np.where(ok,d,1); u=((x-A[:,0])*(C[:,1]-A[:,1])-(C[:,0]-A[:,0])*(y-A[:,1]))/d; w=((B[:,0]-A[:,0])*(y-A[:,1])-(x-A[:,0])*(B[:,1]-A[:,1]))/d; k=ok&(u>=0)&(w>=0)&(u+w<=1); return np.unique((A[k,2]+u[k]*(B[k,2]-A[k,2])+w[k]*(C[k,2]-A[k,2])).round(2))
hz=column(*world("socket","load_cell"),(r0+r1)/2+.013,.37); h=float(hz[-1]-hz[-2])
def cell(sy,h=h):
    Mp=b*h*h/4*sy/1000; Tp=.577*sy*h*h*(3*b-h)/6/1000; return 2*Mp*(1+2*r0/L)+2*Tp          # Nm about one pair of beams: two hinges in each beam of the pair, the other pair twists. The largest it can be (upper bound of plastic theory)
m1,m2,N=load("I",zc); each=max(abs(m1),abs(m2)); el=each*1000*(6*r0/L**2+4/L)/(2*(12*r0*r0/L**3+12*r0/L**2+4/L))/(b*h*h/6)
row("the four thin beams of the load cell between socket and knee","gives way",cell(503)/each,cell(435)*.85/each,cell(1170)/each,f"beams {b:.1f} wide, {h:.1f} high, {L:.1f} long; {each:.0f} Nm on each pair; the straight sum gives {el:.0f} MPa where 7075-T6 aluminium bears 503; high = hardened stainless steel, which the record names since 25 December, when the beams were made 12 wide. Then the ring tips 2.5 degrees and lands on the collar")
Ncell=dict(beam_b=b,beam_h=h,beam_L=L,hub_r=r0,moment_Nm=[round(m1),round(m2)],elastic_MPa=round(el),holds_Nm_per_pair=round(cell(503)),walks_test_1380N_Nm=round(each*1380/4480),yields_from_Nm=round(503*b*h*h/6*(2*(12*r0*r0/L**3+12*r0/L**2+4/L))/(6*r0/L**2+4/L)/1000))
# 2 top blade at the edge of its clamp
edge=float(world("foot","clamp_plate")[0][:,0].max()); a=section([("foot","top_ply_long",0)],edge+.013,axis=0); c=section([("foot","top_ply_cross",0)],edge+.013,axis=0); t=float(np.ptp(a[6][:,0])); M=UP["II"]["F"]*UP["II"]["v"]*(129-edge)/1000
def blade(E0,X,E45=17e3): return X/(M*1000*t/2*E0/(abs(a[4])*E0+abs(c[4])*E45))
row("the foot's upper blade where it leaves its clamp","gives way",blade(62e3,700),blade(62e3,500),blade(125e3,1200),f"{t:.1f} thick, {np.ptp(a[6][:,1]):.0f} wide, {M:.0f} Nm; woven cloth with fibres along and across, 500 to 800 MPa; high = all fibres along. A sharp edge makes it worse")
# 3 pyramid's neck
Z=[(section([("knee","pyramid",0)],z+.013),z) for z in np.arange(555,572,1.)]; (g,zp)=min(Z,key=lambda t:t[0][3]/np.hypot(t[0][6][:,0],t[0][6][:,1]).max()); m1,m2,N=load("I",zp); Mr=np.hypot(m1,m2); rc=float(np.hypot(g[6][:,0],g[6][:,1]).max()); sg=Mr*1000*rc/g[3]+N/g[0]; Zp=1.45
row("the neck of the titanium pyramid under the socket's clamp","gives way",880*Zp/sg,830/sg,880*Zp/sg*1.6,f"at height {zp:.0f}: {g[0]:.0f} mm2, {sg:.0f} MPa by the straight sum if the neck takes the whole {Mr:.0f} Nm; low = first yield, middle = right through, high = a third of it goes over the dome")
# 4 screws between load cell and adapter, 5 pyramid screws, 6 anchor screws
def bolts(m,i,zj,edge,As,Rm):
    c=np.array([np.array(T).reshape(3,4)[:2,3] for T in part(m,i)["T"]]); m1,m2,N=load("I",zj); M=np.hypot(m1,m2)*1000; u=np.array([abs(m1),abs(m2)])/np.hypot(m1,m2); best=[]
    for s1 in(1,-1):
        d=c@(u*np.array([1,s1])); mid_=M*d.max()/(d**2).sum()-N/len(d); e=d+edge; tip=(M-N*edge)*e.max()/(e**2).sum(); best.append((max(mid_,1.),max(tip,1.)))
    f1=max(x[0] for x in best); f2=max(x[1] for x in best); f=(f1+f2)/2; return As*Rm/f,As*Rm*.8/f1,As*Rm*1.1/f2,f1,f2
for m,i,zj,e,As,nm in(("socket","cell_screw",598.,27.,5.03,"the eight M3 screws of the load cell"),("knee","pyramid_screw",546.,21.5,14.2,"the four M5 screws under the pyramid"),("socket","anchor_screw",604.,27.,20.1,"the four M6 screws into the socket's anchor")):
    S,lo,hi,f1,f2=bolts(m,i,zj,e,As,1220.); row(nm,"gives way",S,lo,hi,f"steel 12.9 (assumed); pull {f2:.0f} to {f1:.0f} N on the worst one")
# 7 ankle: stop, bearings; 8 knee's ball bearings; 9 frame
m1,m2,N=load("II",float(np.mean(world("ankle","shaft")[0][:,2]))); arm=18.07; F=m1/arm*1000; y=np.mean([abs(world("ankle","needle_cup",k)[0][:,1].mean()) for k in(0,1)]); W=(F-N)/2+abs(m2)*1000/(2*y); row("the ankle's needle bearings","dents",21/W*1000,18/W*1000,28/W*1000,f"{W/1000:.1f} kN on one side against a static rating of 28 kN with all needles, about 21 with those drawn; dead ankle motor, the front stop takes {F/1000:.1f} kN")
xs=float(world("knee","stop_button")[0][:,0].mean()); out_=[]
for c in("I","II"): m1,m2,N=load(c,KNEE); Fs=abs(m1)*1000/xs; out_.append((abs(Fs-N)/2+abs(m2)*1000/79.,Fs))
W=max(o[0] for o in out_); row("the knee's two ball bearings","dents",3650/W,3650/W*.85,3650/W*1.3,f"{W/1000:.1f} kN on one side against a static rating of 3.65 kN (20 x 37 x 9, SKF 61904, shops' listings); the front stop takes {max(o[1] for o in out_)/1000:.1f} kN")
worst=9e9
for z in np.arange(178,470,6.):
    for c in("I","II"):
        m1,m2,N=load(c,z); g=section([("frame","frame_left",0)],z+.0071); k=section([("frame","frame_right",0)],z+.0071); Pp=g[6]; Iy=g[4]+k[4]; cx=(g[0]*g[1]+k[0]*k[1])/(g[0]+k[0]); Ix=2*g[3]*.5+g[0]*g[2]**2+k[0]*k[2]**2
        sg=abs(m1-N*cx/1000)*1000*np.abs(Pp[:,0]-cx).max()/Iy+abs(m2)*1000*np.abs(Pp[:,1]).max()/Ix+N/(g[0]+k[0]); 
        if 435/sg<worst: worst=435/sg; at=(z,c,sg)
row("the two side frames between ankle and knee, taken as one beam","gives way",worst,worst/2.5,worst,f"{at[2]:.0f} MPa at height {at[0]:.0f}, load {at[1]}; low = 2.5 times the stress at a hole's edge")
if __name__=="__main__":
    R.sort(key=lambda r:r["theirs"]); save(9,dict(name="The smallest strength safety on the leg",unit="times the test's highest load",load="ISO 10328 as restated, wearer to 100 kg, once 4480 N heel or 4025 N toe",theirs=R[0]["theirs"],low=R[0]["low"],high=R[0]["high"],where=R[0]["place"],without_the_socket=next(r for r in R if "load cell" not in r["place"] and "socket's" not in r["place"] or "blade" in r["place"]),all=R,load_cell=Ncell,would_worry_me_percent=30))
