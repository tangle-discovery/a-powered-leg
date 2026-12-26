"""How the balls of the drives' closed bearing get in, tested on the drawn solids (knee drive, rear bearing). About 5 s.
1 the inner ring, pushed aside until the shoulders touch, overlaps nothing. 2 each ball drops along the axis through the crescent, all of them side by side. 3 the ring goes back to the middle once the balls are rolled apart (not a stiff pose: only its end is tested, by order/prove.py).
Way of filling: textbook (deep groove bearings without a filling slot); no maker's page could be opened, so it stands as 'a workshop could'."""
import os,sys,json,numpy as np,manifold3d as m3
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); M="kdrive"; N="rear_"
P={p["id"]:p for p in json.load(open(f"{R}/v2/out/{M}.json"))["parts"]}; f=f"{O}/{M}.npz"; Z=np.load(f if os.path.exists(f) else f"{R}/v2/mesh/{M}.npz")
T=lambda i:np.array(P[N+i]["T"]).reshape(-1,3,4); A=T("outer ring")[0]
def solid(i):
    V=Z[N+i+":v"]@T(i)[0][:,:3].T+T(i)[0][:,3]; V=(V-A[:,3])@A[:,:3]; U,k=np.unique(V.round(4),axis=0,return_inverse=True); q=m3.Manifold(m3.Mesh(U.astype("f4"),k.reshape(-1)[Z[N+i+":f"]].astype("u4"))); assert q.status()==m3.Error.NoError; return q
o,i=solid("outer ring"),solid("inner ring"); B=(T("ball")[:,:,3]-A[:,3])@A[:,:3]; rm=np.hypot(B[:,0],B[:,1]).mean(); V=(Z[N+"ball:v"]); d=float(np.ptp(V[:,2])); n=len(B); bad=[]
e=0.
while (o^i.translate((-(e+.01),0,0))).volume()<.002: e+=.01
I=i.translate((-e,0,0)); print(f"{n} balls d {d:.2f} on r {rm:.2f}; the inner ring goes {e:.2f} mm aside, bite left {(o^I).volume():.4f} mm3")
S=lambda c,g=0.:m3.Manifold.sphere(d/2-.004+g,64).translate(tuple(map(float,c)))
def place(a):
    "radius at which a ball at angle a stands in both tracks of the crescent, or None"
    for r in np.arange(rm-.05,rm+.45,.01):
        s=S((r*np.cos(a),r*np.sin(a),0))
        if (s^o).volume()<1e-3 and (s^I).volume()<1e-3: return r
    return None
a=np.arange(0,np.pi,np.radians(.5)); ok=[place(x) is not None for x in a]; lim=a[ok.index(False)-1] if False in ok else np.pi
need=[2*np.arcsin(d/2/(rm+.02))*(k-(n-1)/2) for k in range(n)]; print(f"a ball has room up to {np.degrees(lim):.0f} degrees each side of the wide place; {n} balls side by side need {np.degrees(max(need)):.0f}")
if max(need)>lim: bad.append("the balls do not fit in the crescent")
C=[S((place(abs(x)) *np.cos(x),place(abs(x))*np.sin(x),0)) for x in need if place(abs(x)) is not None]; w=max([(p^q).volume() for k,p in enumerate(C) for q in C[:k]] or [0]); print(f"largest bite between two balls {w:.4f} mm3")
if len(C)<n or w>.01: bad.append("balls strike each other")
r=place(0) or rm; rod=m3.Manifold.cylinder(20,d/2-.004,-1,64).translate((float(r),0,0)); g=[(rod^q).volume() for q in(o,I)]; c=[x for x in np.arange(rm-1,rm+1,.02) if all((m3.Manifold.cylinder(20,d/2-.004,-1,64).translate((float(x),0,0))^q).volume()<1e-3 for q in(o,I))]; print("a ball drops in along the axis at the wide place:",f"free from r {c[0]:.2f} to {c[-1]:.2f}" if c else f"NO, bites {g}")
if not c: bad.append("a ball does not pass the shoulders")
print("REFUSED: "+"; ".join(bad) if bad else "the stiff poses are free"); sys.exit(bool(bad))
