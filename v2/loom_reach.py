"""python -I v2/loom_reach.py     is there room to pull each loom plug out of its socket (straight, 2 to 6 and 2 to 12 mm) and to put a 3.5 x 60 mm key on each ring terminal, with every other piece present?
The split of the plugs in order/loom.json rests on this. It does not test a hand, nor how a cable is laid. The loom itself is left out. Numbers: mm3 met, over 1; -1: open mesh."""
import sys,os,json
R=os.path.dirname(os.path.abspath(__file__)); sys.argv=["x"]
import numpy as np, manifold3d as m3, importlib.util
s=importlib.util.spec_from_file_location("pairs",R+"/pairs.py"); pr=importlib.util.module_from_spec(s); s.loader.exec_module(pr)
P,G=pr.load(); C={}
def sol(i):
    k=P[i][0]
    if k not in C: C[k]=pr.man(*G[k])
    return None if C[k] is None else C[k].transform(P[i][2])
lo=np.array([p[3] for p in P]); hi=np.array([p[4] for p in P])
def hit(b,skip):
    B=b.bounding_box(); a=np.array(B); r={}
    for i in np.where(((lo<=a[3:])&(hi>=a[:3])).all(1))[0]:
        if P[i][0][0] in skip: continue
        q=sol(i)
        if q is None: r["/".join(P[i][0])+" (open mesh)"]=-1; continue
        v=(b^q).volume()
        if v>1: k="/".join(P[i][0]); r[k]=round(r.get(k,0)+v)
    return dict(sorted(r.items(),key=lambda x:-x[1])[:7])
print("PLUG: withdrawn d mm along its way out, what is met (loom left out)")
for i,(k,n,t,l,h) in enumerate(P):
    if k[0]=="loom" and (k[1].endswith("_plug") or k[1]=="hood3"):
        q=sol(i); o=t[:,2]; print(k[1],n,np.round(t[:,3],1))
        for d in(6,12): print("   ",d,hit(m3.Manifold.batch_hull([q.translate((o*2).tolist()),q.translate((o*d).tolist())]),("loom",)))
    if k==("loom","ring_term"):
        o=t[:,2]; p=t[:,3]; rot=np.c_[t[:,:3],p+o*2.5]; c=m3.Manifold.cylinder(60,1.75,1.75,16).transform(rot); print("ring_term key d3.5 x 60",n,np.round(p,1),hit(c,("loom",)))
