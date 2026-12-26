"""python analysis/leg2/gaiter.py     the knitted sleeve behind the knee: does it meet crank, rod or thigh while the knee bends 0 to 112 degrees? About a minute; writes gaiter.json and gaiter_shapes.npz
Not solved, only laid: every column of the cloth keeps its length between the bead, which rides on the drive's neck, and the hem, which stands still in the slot. What is slack stands up or hangs down as a bow, and both are tried against every drawn solid near it; where it is short the knit is drawn out.
ASSUMED: the knit gives half its length without effort. It is no seal: the air has its own duct. It may leak, wrinkle and tear; the leg walks on. Real wrinkles lie otherwise than this bow.
(An earlier moulded silicone wall was to seal. In the solver of analysis/leg2/boot.py it broke off between 23 and 45 degrees.)"""
import sys,os,json,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import swing as S,manifold3d as m3; sys.path.insert(0,os.path.dirname(os.path.dirname(H))+"/v2"); import gaiter_shape as GS
if __name__=="__main__":
    S.load("frame knee kdrive battery boards loom covers".split()); rows=[]; Z={}
    for d in(0,15,30,45,60,75,90,100,112):
        M,a,l=S.pose("knee",d); near=[]
        for k,n,t,g in S.P:
            if k[1] in("gaiter","gaiter_hoop"): continue
            A=S.screwed(M,k,S.mul(M[g],t) if g in M else t); V=S.G[k][0]; lo,hi=V.min(0),V.max(0); c=np.array([[x,y,z] for x in(lo[0],hi[0]) for y in(lo[1],hi[1]) for z in(lo[2],hi[2])])@A[:,:3].T+A[:,3]
            if c[:,2].max()<405 or c[:,2].min()>445 or c[:,0].max()<-75 or c[:,0].min()>5: continue
            m=S.man_of(k)
            if m is not None: near.append((k,m.transform(A)))
        for up in(1,-1):
            X,i=GS.wall(1.,d,up); v,f=GS.skin(X); w=m3.Manifold(m3.Mesh(v,f)); ok=w.status()==m3.Error.NoError; hit={}
            if ok:
                for k,m in near:
                    q=(w^m).volume()
                    if q>.05: hit["/".join(k)]=round(hit.get("/".join(k),0)+q,1)
            rows.append(dict(knee_deg=d,drive_deg=round(a,1),slack="up" if up>0 else "down",closed_mesh=ok,z=[round(float(v[:,2].min()),1),round(float(v[:,2].max()),1)],**i,meets_mm3=hit)); print(rows[-1],flush=True)
            if up>0 and d in(0,30,60,90,112): Z[f"g{d}:v"]=v[None]; Z[f"g{d}:f"]=f
    json.dump(dict(made_by="analysis/leg2/gaiter.py",about=__doc__,rows=rows),open(H+"/gaiter.json","w"),indent=1); np.savez_compressed(H+"/gaiter_shapes.npz",**Z)
