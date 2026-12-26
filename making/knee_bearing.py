"""Load on each of the knee's two ball bearings against the rating of a bearing of that size. Computed; nothing built or measured.
python making/knee_bearing.py
Bearing 20 x 37 x 9, SKF 61904: C 6.37 kN, C0 3.65 kN (SKF, Rolling bearings, catalogue 17000 EN, table 1.1, page opened). The catalogue names no ball count.
What s0 = C0/P0 should be, same catalogue, table 7, ball bearings, seldom moved, permanent dents accepted: 0.4 with a load well known, 1 or more with peaks."""
import os,sys,numpy as np
from math import radians,cos,sin
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","v2")); import layout as L
C,C0,B=6370.,3650.,39.5; K=np.array([0,0,500.]); V=lambda *q:np.array(q,float)
def iso(F,top,bot): p,q=V(*top,650),V(*bot,0); u=(q-p)/np.linalg.norm(q-p); return F*u,p
def drive(phi): a=radians(130+phi); t=V(54*cos(a),0,500+54*sin(a)); u=t-V(L.K_TRUN[0],0,L.K_TRUN[1]); return t,u/np.linalg.norm(u)
def stop(): a=radians(330); return K+37.5*V(cos(a),0,sin(a)),V(cos(radians(60)),0,sin(radians(60)))          # the hard stop, 37.5 from the axis; the rubber beside it is squeezed by then and is not counted
def bearings(f,p,by):
    """f at p from the body above. The drive or the stop holds the bend, the two bearings the rest"""
    t,u=by; M=np.cross(p-K,f); q=-M[1]/np.cross(t-K,u)[1]; R=-(f+q*u); dz,dx=-M[0]/2/B,M[2]/2/B
    s=[np.hypot(R[0]/2+k*dx,R[2]/2+k*dz) for k in(1,-1)]; return q,max(s),min(s),abs(f[1])
def level(kg,Nm,phi,g=1.1):
    """a step: knee moment Nm that bends the knee, body weight times g straight down, 0.05 of it sideways 25 outside the middle (assumed)"""
    W=9.81*kg*g; return bearings(V(0,-.05*W,-W),V(-1000*Nm/W,25,500),drive(phi))
I,II=((82,79),(-48,-45)),((55,40),(129,19))
CASES={"level walking 1.25 m/s, 100 kg: 56 Nm at 20 deg":level(100,55.7,20),"stairs up, 100 kg: 122 Nm at 60 deg":level(100,121.6,60),"stumble: 210 Nm at 32 deg":bearings(V(-295,-374,-1960),V(-210000/1960,25,500),drive(32)),
 "ISO 10328 line I, each step, 1380 N, knee on its stop":bearings(*iso(1380,*I),stop()),"ISO 10328 line I, proof, 2240 N, on its stop":bearings(*iso(2240,*I),stop()),"ISO 10328 line II, proof, 2013 N, on its stop":bearings(*iso(2013,*II),stop()),
 "ISO 10328 line I, once, 4480 N, on its stop":bearings(*iso(4480,*I),stop()),"ISO 10328 line II, once, 4025 N, on its stop":bearings(*iso(4025,*II),stop())}
END=112.; _a=radians(176.2+END); _b=radians(END); WEDGE=(K+27.15*V(cos(_a),0,sin(_a)),V(sin(_a),0,-cos(_a)))          # bent to the steel wedges: shin flat on the floor, the whole weight at the hip, 420 along the thigh; the fall is three times that (assumed)
for _n,_k in(("kneeling back on this knee alone, 100 kg, on the steel wedges",1.),("fall onto the bent knee, three times that (assumed, may be exceeded in a fall from standing)",3.)): CASES[_n]=bearings(V(981.*_k,0,0),K+V(-420*sin(_b),25,420*cos(_b)),WEDGE)
for _n,_f in(("average",5932.),("highest",11600.)): CASES[f"hard kneel straight down on the bent knee, {_n} of 64 drops of donors' knees, 75 kg from only 10 to 40 mm (PMC6637232, page opened); a fall from standing may be harder"]=(0.,_f/2*(1+25/B),_f/2*(1-25/B),0.)          # through the axis, no moment on the stop, 25 mm outside the middle (assumed); there the kneecap hit, here the frames
def balls(d=4.762,m=14.25,lo=12.75,li=15.68,f0=15.):
    """how many balls: from the rating, and from what can be filled when the inner ring is pushed over until its shoulder touches. lo, li: radii of the two shoulders (lo: the maker's d1/2; li: by the same share of the ball as lo); m: radius of the balls' circle; d: the inch size, 3/16, that lo points to (assumed)"""
    e=li-lo; gi=m-.524*d; r=d/2; a=np.arange(0,180.,.1); free=np.hypot(m+e*np.cos(np.radians(a)),e*np.sin(np.radians(a)))-r-gi      # room between a ball in the outer groove and the floor of the inner groove
    half=a[free>0].max(); pitch=2*np.degrees(np.arcsin(r/m)); return C0/f0/d**2,int(2*half/pitch)+1,int(360/pitch),half
if __name__=="__main__":
    print(__doc__.split('\n')[0])
    for n,(q,a,b,y) in CASES.items(): P0=max(a,.6*a+.5*y); print(f"{n}: drive or stop {abs(q):.0f} N; bearings {a:.0f} and {b:.0f} N, sideways {y:.0f} N; static safety C0/P0 {C0/P0:.2f}")
    n,fill,full,half=balls(); print(f"balls of 4.762 mm: C0/(f0 d2) gives {n:.1f}, 11 balls give {15*11*4.762**2/1000:.2f} kN; {fill} at most go in past a pushed-over ring (over {2*half:.0f} degrees), {full} would fill the circle")
    P_=CASES["stairs up, 100 kg: 122 Nm at 60 deg"][1]; print(f"wear: (C/P)^3 = {(C/P_)**3:.0f} million turns at the stairs load all the time; one step is less than half a turn")
