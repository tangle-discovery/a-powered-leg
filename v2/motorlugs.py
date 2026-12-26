"""Where the loom's flat ribbon meets the three leads of each motor: a block of glass filled PEEK on the drive's right side, three brass terminals in it (M2 in front, a solder cup behind).
The ribbon comes along z, is clamped, then bends round the block's own nose into its ring about the trunnion; block and nose stand still against each other. Leg coordinates; w = |y|, right side.
Loom's owner draws ribbon, clamp bar, cover and screws. Drawn, not built. Sizes assumed."""
from drivekit import *
SIDEVIEW=Location(Plane(origin=(0,0,0),x_dir=(1,0,0),z_dir=(0,-1,0)))                         # drawing plane x,z; thickness runs outwards along w
def slab(pts,w0,w1): return SIDEVIEW*poly(pts,w1-w0,w0)
def bar(x0,x1,z0,z1,w0,w1): return slab([(x0,z0),(x1,z0),(x1,z1),(x0,z1)],w0,w1)
def arc(cx,cz,r,a,b,n=14): return [(cx+r*cos(radians(t)),cz+r*sin(radians(t))) for t in np.linspace(a,b,n)]
def facing(s,x,w,z): return Location(Plane(origin=(x,-w,z),x_dir=(0,0,1),z_dir=(s,0,0)))       # a place on the face, +Z out of it
def hookroom(j):
    """groove at the block's lower (knee) or upper (ankle) end for the hook of the loom's cover: v2/loom_ends.py HOOK, with .15 to each side"""
    if j=="knee": f=KNEE["face"]; return [bar(f+.7,f+1.5,265.5,267.45,31.35,33.95)]
    f=ANKLE["face"]; return [bar(f-1.5,f-.7,216.35,218,17.85,20.85),bar(f-1.5,f+1,216.83,218,17.85,20.85)]
def outw(x,w,z): return Location(Plane(origin=(x,-w,z),x_dir=(1,0,0),z_dir=(0,-1,0)))
HALF=.88                                                                 # half of the ribbon's 1.76
KNEE=dict(s=-1,face=-36.92,at=((29.4,279.2),(29.4,274.6),(29.4,269.0)),bar=(33.8,284.6))      # face, terminals (w,z), clamp screw (w,z)
ANKLE=dict(s=1,face=10.02,at=((23.4,204.6),(23.4,209.2),(23.4,214.8)),bar=(23.4,199.4))       # both clamp screws look the way the terminals look: a key reaches them with the frame standing
def terminal(): return box(3.7,3.3,.5,.4,at=(0,0,-.5)).fuse(cyl(1.7,4.6,-5)).cut(cyl(.8,3.7,-3.6),cyl(1.01,1.3,-5.1),turned([(0,-.2),(.8,-.2),(1.05,.01),(0,.01)]))
def sideways(q): return box(3.7,3.3,.5,.4,at=(0,0,-.5)).fuse(cyl(1.7,5.6,-6.)).cut(cyl(.8,3.7,-3.6),q)      # the lead comes in from the side, through a slanted hole q
def seats(D): return [facing(D["s"],D["face"],w,z) for w,z in D["at"]]
def pocket(): return box(3.74,3.34,.6,.4,at=(0,0,-.5)).fuse(cyl(1.72,9,-8.5))
def small(): return tube(1.25,.62,3.4,-3.4)                                # M1.6 brass insert of the clamp screw
def knee(can_r=27.03,A0=None):
    f=KNEE["face"]; p=[(f,267.),(f,287.)]+arc(-32.9,287.,4.02,180,82)+arc(-32.48,289.99,1.,82,0,8)+[(-31.48,267.)]
    b=slab(p,20,35.2)+bar(-31.6,-25.25,267.,289.,20,28.3)
    b=b-SIDEVIEW*G(m3.Manifold.hull_points([(x,z,w) for x in(-60,-20) for z,w in((278,35.),(266,32.8),(260,31.7),(260,60),(278,60))]))
    b=b-bar(-60,-33.4,281.4,300,0,27.3)-bar(-34.7,-33.4,281.4,300,0,28.2)          # room for the bar's inner leg, and the groove its toe hooks into
    b=b.cut(*[q*pocket() for q in seats(KNEE)],facing(-1,f,*KNEE["bar"])*cyl(1.27,3.5,-3.45))
    b=b.cut(*[q*(cyl(1.05,9,-6)+turned([(0,-1.05),(1.22,-1.05),(2.22,0.03),(2.22,3),(0,3)])) for q in foot()])
    return b.cut(A0*cyl(can_r,60,-60),A0*cyl(27.03,12,-3.4)).fuse(*posts("knee")).cut(*hookroom("knee"))
def foot(): return [outw(-27.4,28.3,z) for z in(271.8,284.6)]
def ankle(env,plate,q):
    f=ANKLE["face"]; nose=arc(6.4,195.8,3.62,0,-90)+[(-4,192.18)]+[(-4+r*cos(radians(t)),186.8+r*sin(radians(t))) for t,r in zip(np.linspace(90,145,14),5.38+.08*np.linspace(0,1,14)**2)]
    e=nose[-1]; n=(cos(radians(145)),sin(radians(145))); c=(e[0]+n[0],e[1]+n[1]); edge=arc(c[0],c[1],1.,325,215,8)
    p=[(f,201.6),(f,195.8)]+nose[1:]+edge+[(-8.6,201.6)]
    b=slab(p,16.4,24.4)+bar(5.02,f,201.5,217.2,17.6,25.7)+bar(-8.6,f,199.,202.5,17.6,25.7)+bar(-11.5,-2,200.,203.6,20,27.1)+plate
    b=b-bar(-20,9,196,201.7,0,16.4)-bar(6.0,7.3,196,201.7,0,17.2)
    b=b.cut(*[q*pocket() for q in seats(ANKLE)],facing(1,f,*ANKLE["bar"])*cyl(1.27,3.5,-3.45),*q,*env,outw(-20,27.,198)*cyl(13.2,6))      # last cut: room for the side frame's boss round the pivot (11.0 to 12.7 across its half, from w 27.4 outwards): .4 along the pivot, .5 round it
    return b.fuse(*posts("ankle")).cut(*hookroom("ankle"))
POSTS=dict(knee=(31.10,31.70,((280.20,281.28),(276.05,277.30),(270.90,273.15),(267.40,268.00))),ankle=(21.05,21.65,((202.50,203.60),(206.50,207.75),(210.65,212.90),(215.80,216.40))))      # from the loom's owner: small walls between the lugs, so that no lug goes on a wrong terminal (v2/loom_wrong.py). Their place may be .05 off, no more
def posts(j):
    f=(KNEE if j=="knee" else ANKLE)["face"]; w0,w1,Z=POSTS[j]; return [bar(f-3.05,f+.6,a,b,w0,w1) if j=="knee" else bar(f-.6,f+3.05,a,b,w0,w1) for a,b in Z]
def tightest(P):
    """smallest bend radius of a wire's middle line"""
    P=np.array(P,float); a,b,c=P[:-2],P[1:-1],P[2:]; q=np.linalg.norm(np.cross(b-a,c-a),axis=1); return float((np.linalg.norm(b-a,axis=1)*np.linalg.norm(c-b,axis=1)*np.linalg.norm(c-a,axis=1)/np.maximum(2*q,1e-9)).min())
def smooth(E,d,T,e,a,b,n=40):
    """a wire's middle line from E, leaving along d, to T, arriving along e"""
    t=np.linspace(0,1,n)[:,None]; E,T=np.array(E,float),np.array(T,float); u=lambda q:np.array(q,float)/np.linalg.norm(q); d,e=u(d),u(e)
    return (1-t)**3*E+3*(1-t)**2*t*(E+d*a)+3*(1-t)*t*t*(T-e*b)+t**3*T
