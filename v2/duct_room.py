"""python v2/duct_room.py : how far out to the side (|y|, mm) the knee drive reaches at each place (x, z) over the whole bend, 0 to 113 degrees in steps of 1, each side for itself.
Read from the drive's own solids (v2/mesh/kdrive.npz; the knitted sleeve and what stands still are left out), written to v2/duct_room.json on a grid of 1 mm. covers.py lays the air ducts round it and reads only that table, so that the covers need not wait for the drive. Run it again when the drive's outline changes."""
import os,sys,json,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import layout as L; from numba import njit
@njit(cache=False)
def ras(P,u0,v0,ppm,Z):
    h,w=Z.shape
    for f in range(P.shape[0]):
        a,b,c=P[f,0],P[f,1],P[f,2]; d=(b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])
        if d==0: continue
        i0=max(0,int((min(a[0],b[0],c[0])-u0)*ppm)); i1=min(w-1,int((max(a[0],b[0],c[0])-u0)*ppm)+1); j0=max(0,int((min(a[1],b[1],c[1])-v0)*ppm)); j1=min(h-1,int((max(a[1],b[1],c[1])-v0)*ppm)+1)
        for j in range(j0,j1+1):
            y=v0+(j+.5)/ppm
            for i in range(i0,i1+1):
                x=u0+(i+.5)/ppm; s=((b[0]-x)*(c[1]-y)-(c[0]-x)*(b[1]-y))/d; t=((c[0]-x)*(a[1]-y)-(a[0]-x)*(c[1]-y))/d; r=1-s-t
                if s<0 or t<0 or r<0: continue
                Z[j,i]=max(Z[j,i],s*a[2]+t*b[2]+r*c[2])
PP=4.; U0,U1,V0,V1=-75.,50.,200.,560.; gx=np.arange(-63.75,8.,.5); gz=np.arange(260.25,426.,.5); XX,ZZ=np.meshgrid(gx,gz,indexing="ij"); OUT={1:np.full(XX.shape,-1.),-1:np.full(XX.shape,-1.)}
Z=np.load(H+"/mesh/kdrive.npz"); D={}
for p in json.load(open(H+"/out/kdrive.json"))["parts"]:
    if p["group"] not in("kbody","krod") or p["id"]+":v" not in Z: continue
    V=Z[p["id"]+":v"]/1000.; F=Z[p["id"]+":f"].astype(int); d=[D.setdefault((p["group"],s),np.full((int((V1-V0)*PP),int((U1-U0)*PP)),-1e9)) for s in(1,-1)]
    for t in np.array(p["T"],float).reshape(-1,3,4):
        T=(V@t[:,:3].T+t[:,3])[F][:,:,[0,2,1]]
        for s,e in((1,d[0]),(-1,d[1])): q=T.copy(); q[:,:,2]*=s; ras(q,U0,V0,PP,e)
def turn(p,a): c,s=np.cos(np.radians(a)),np.sin(np.radians(a)); R=np.array([[c,-s],[s,c]]); return R,np.array(p)-R@np.array(p)
tr,eye=np.array(L.K_TRUN),np.array(L.K_EYE); v0=eye-tr
for k in np.arange(0,113.1,1.):
    Rk,tk=turn((0.,500.),k); v=Rk@eye+tk-tr; b=np.degrees(np.arctan2(v[1],v[0])-np.arctan2(v0[1],v0[0])); b=(b+180)%360-180; Rb,tb=turn(tr,b); go=dict(kbody=tb,krod=tb+(np.linalg.norm(v)-np.linalg.norm(v0))*v/np.linalg.norm(v))
    for (g,s),d in D.items():
        q=Rb.T@(np.stack([XX.ravel(),ZZ.ravel()])-go[g][:,None]); i=((q[0]-U0)*PP).astype(int); j=((q[1]-V0)*PP).astype(int); ok=(i>=0)&(i<d.shape[1])&(j>=0)&(j<d.shape[0]); h=np.full(len(i),-1.); h[ok]=d[j[ok],i[ok]]; OUT[s]=np.maximum(OUT[s],h.reshape(XX.shape))
def coarse(M): n,m=M.shape; M=M[:n//2*2,:m//2*2].reshape(n//2,2,m//2,2).max((1,3)); return [[round(float(v),1) for v in r] for r in np.where(M<0,-1,np.ceil(M*10)/10)]
json.dump(dict(note=__doc__.split("\n")[0].split(" : ")[1]+". Written by v2/duct_room.py; -1: the drive never comes there. left[i][j] and right[i][j] are the place x = x0+i, z = z0+j, the middle of a cell of 1 mm.",x0=-63.5,z0=260.5,left=coarse(OUT[1]),right=coarse(OUT[-1])),open(H+"/duct_room.json","w"),separators=(",",":")); print("duct_room.json written; farthest left",OUT[1].max().round(1),"right",OUT[-1].max().round(1))
