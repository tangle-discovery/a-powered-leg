"""Flat patterns bent onto the leg's outline: (x, z, depth) with depth 0 = the outline, positive inwards, negative outwards. The same way of drawing as in frame.py, for the parts that lie on or in the frames: guards, fan collars, the wall between the drives. Owner: frame and covers."""
import numpy as np, manifold3d as m3, shapely.geometry as sg, shapely.affinity as sa, layout as L
from math import *
from shapely.ops import unary_union as uni
_Z=np.arange(50,600,.25); _E=np.array([L.env(z) for z in _Z])
def Wv(x,z,d=0.):
    c,a,b=[np.interp(z,_Z,_E[:,i]) for i in range(3)]; a=a-d; b=b-d; u=np.clip(np.abs(x-c)/a,0,.9999); return b*(1-u**L.P)**(1/L.P)
def fx(z,s): c,a,b=L.env(z); return c+s*L.FR*a
def polys(p): return [q for q in getattr(p,"geoms",[p]) if q.geom_type=="Polygon" and q.area>.02]
def rnd(p,r,rc=None): rc=r if rc is None else rc; q=p.buffer(-r,24).buffer(r,24) if r else p; return q.buffer(rc,24).buffer(-rc,24) if rc else q
def rect(x,z,a,b,r=0): q=sg.box(-a/2,-b/2,a/2,b/2); q=q.buffer(-r).buffer(r,24) if r else q; return sa.translate(q,x,z)
def add(q): return m3.Manifold.batch_boolean(list(q),m3.OpType.Add)
def prism(poly,lv,step=2.5):
    """a flat shape between levels, lv = [(depth, how far the edge stands IN), ...]"""
    out=[]
    for p in polys(poly):
        p=sg.polygon.orient(p.simplify(.01),1.).segmentize(step); R=[np.array(r.coords)[:-1] for r in [p.exterior,*p.interiors]]; M=[]
        for r in R: t=np.roll(r,-1,0)-r; t/=np.linalg.norm(t,axis=1)[:,None]; n=np.c_[t[:,1],-t[:,0]]; m=n+np.roll(n,1,0); M.append(m/np.maximum(np.einsum("ij,ij->i",m,m)/2,.35)[:,None])
        n=sum(map(len,R)); V=[np.c_[r-i*m,np.full(len(r),d)] for d,i in lv for r,m in zip(R,M)]; F=[]
        for k,s in((0,-1),(len(lv)-1,1)): t=np.array(m3.triangulate([r-lv[k][1]*m for r,m in zip(R,M)],1e-4))+k*n; F.append(t[:,::-1] if s<0 else t)
        o=0
        for r in R:
            i=np.arange(len(r)); j=(i+1)%len(r)
            for k in range(len(lv)-1): A,C=o+k*n,o+(k+1)*n; F+=[np.c_[A+i,A+j,C+j],np.c_[A+i,C+j,C+i]]
            o+=len(r)
        q=m3.Manifold(m3.Mesh(np.concatenate(V).astype("f4"),np.concatenate(F).astype("u4"))); assert q.status()==m3.Error.NoError,q.status(); out.append(q)
    return add(out)
def bend(m,depth=lambda x,z,d:d,fine=2.6):
    """bend onto the left side; depth() may turn the flat third coordinate into a depth that changes from place to place"""
    return m.refine_to_length(fine).warp_batch(lambda q:np.c_[q[:,0],Wv(q[:,0],q[:,1],depth(q[:,0],q[:,1],q[:,2])),q[:,1]])
def flip(m): return m.mirror((0,1,0))
def profile():
    """the side frame's outline (x, z) as frame.py draws it"""
    from build123d import Spline
    p=[(fx(z,1),z) for z in (104,130,160,190,220,250,280,310,340,370,400,430,460,484)]+[(26.2,500),(22.5,513),(13,522.6),(0,526),(-13,523.6),(-24.5,516),(-32.2,503)]
    p+=[(fx(z,-1),z) for z in (484,460,430,400,370,340,310,280,250,220,190,160,135)]+[(-37.6,117),(-34,102.5),(-27,90),(-18,80.6),(-9,75.6),(0,74),(8.6,76.6),(14.6,82.6),(17,91.5)]
    e=Spline(*p,periodic=True); return sg.Polygon([((e@(i/900)).X,(e@(i/900)).Y) for i in range(900)])
