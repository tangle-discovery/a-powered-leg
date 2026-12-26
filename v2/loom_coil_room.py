"""python v2/loom_coil_room.py     the solved coil against everything drawn round it, solid against solid: at each knee angle the overlap and the least room between the band (0.8 thick, 3.35 wide) and each part near it.
The band's outer 4.5 mm sit in the round cap's pinch and are left out. What turns with the thigh is turned with it. Nothing here has been built."""
import os,sys,json,numpy as np, manifold3d as m3
_h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,_h); O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); C=json.load(open(_h+"/loom_coil.json"))[0]["paths"]
def solid(V,F):
    u,k=np.unique((V*2e3).round().astype("i8"),axis=0,return_inverse=True); f=k.ravel()[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; return m3.Manifold(m3.Mesh64(u/2e3,f.astype("u8")))
def band(P,w=.8,h=3.35):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross((0,1.,0),T); n=len(P); V=np.concatenate([P+N*a*w/2+np.array([0,b*h/2,0]) for a,b in((-1,-1),(1,-1),(1,1),(-1,1))]); F=[]
    for q in range(4):
        r=(q+1)%4; i=np.arange(n-1); a,b=q*n+i,r*n+i; F+=[np.stack([a,b,b+1],1),np.stack([a,b+1,a+1],1)]
    F+=[np.array([[0,2*n,n],[0,3*n,2*n],[n-1,2*n-1,3*n-1],[n-1,3*n-1,4*n-1]])]; F=np.concatenate(F); M=solid(V,F); return M if M.volume()>0 else solid(V,F[:,::-1])
Q=[]
for m in("knee","frame","covers"):
    Z=np.load(os.path.join(O,m+".npz"))
    for p in json.load(open(f"{_h}/out/{m}.json"))["parts"]:
        if p["id"]+":v" not in Z: continue
        for t in np.array(p["T"],float).reshape(-1,3,4):
            V=Z[p["id"]+":v"]@t[:,:3].T+t[:,3]; r=np.hypot(V[:,0],V[:,2]-500)
            if V[:,1].max()<46.8 or V[:,1].min()>52.4 or r.min()>24 or p["group"] not in("shank","thigh"): continue
            M=solid(V,Z[p["id"]+":f"]); 
            if M.is_empty(): print("not closed, not judged:",m,p["id"]); continue
            Q.append((f"{m}/{p['id']}",p["group"],M^m3.Manifold.cylinder(6.4,25,25,96).rotate([-90,0,0]).translate([0,46.4,500])))
if __name__=="__main__":
    bad=0
    for k in sorted(C,key=int):
        if int(k)%12 and int(k) not in(56,112): continue
        P=np.array(C[k]); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; B=band(P[s<s[-1]-4.5]); r={}
        for n,g,M in Q:
            if g=="thigh": a=-np.radians(float(k)); R=np.array([[np.cos(a),0,-np.sin(a),500*np.sin(a)],[0,1,0,0],[np.sin(a),0,np.cos(a),500-500*np.cos(a)]]); M=M.transform(R)
            v=(B^M).volume(); d=B.min_gap(M,1.5) if v<1e-4 else 0.
            if d<1.5: r[n]=f"overlap {v:.2f} mm3" if v>=1e-4 else f"room {d:.2f}"
            bad+=v>.5
        print("knee",k,"band",round(B.volume(),1),r,flush=True)
    print("clear" if not bad else f"{bad} times more than 0.5 mm3 in a solid"); sys.exit(bool(bad))
