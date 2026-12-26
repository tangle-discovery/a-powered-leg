"""python analysis/leg2/drivenotch.py     where the drives' own parts bend or change size: stress at the stumble and for five million steps on stairs. About a minute; writes drivenotch.json
Round parts are cut lengthwise and solved with six-node triangles in finite rings; a load to one side goes round as a cosine. Three meshes each, the finest named; the root's true fillet is in the outline.
Loads: knee push 4252 N at the 100 kg stumble, 2252 N on every stair step; pull 1703 and 1151. Ankle pull 3900 N in a hard trip, 2300 N on every step.
ASSUMED: fatigue amplitude for 5 million steps 130 MPa for 7075-T6 and 450 for hardened ground steel (unnotched, no sheet opened), tearing strength 540 and 1500, yield 480 and 1200. Step loads go from nought to full, so half is amplitude and half is middle: amplitude/limit + middle/tearing strength. Hand sums use notch factor 2.5 where nothing was solved.
Not in it: hard anodising lowers the fatigue strength of aluminium, by how much was not looked up. Nothing was built or tested."""
import json,os,sys,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
from math import *
H=os.path.dirname(os.path.abspath(__file__)); AL=dict(E=71000.,nu=.33,f=130.,u=540.,y=480.); ST=dict(E=206000.,nu=.3,f=450.,u=1500.,y=1200.)
def life(top,m): a=top/2; return 1/(a/m["f"]+a/m["u"])
def tri(pts,h,spots):
    """outline [(r,z) or ('arc',centre,end)], size h; spots: [(r,z,size)] finer places"""
    import gmsh; gmsh.initialize(); gmsh.option.setNumber("General.Terminal",0); g=gmsh.model.occ; P=[]; L=[]; first=g.addPoint(*pts[0],0); last=first; cur=pts[0]
    for q in pts[1:]:
        if q[0]=="arc": c=g.addPoint(*q[1],0); n=g.addPoint(*q[2],0); L.append(g.addCircleArc(last,c,n)); last=n
        else: n=g.addPoint(*q,0); L.append(g.addLine(last,n)); last=n
    L.append(g.addLine(last,first)); g.addPlaneSurface([g.addCurveLoop(L)]); g.synchronize(); F=[]
    for i,(r,z,s) in enumerate(spots):
        f=gmsh.model.mesh.field; b=f.add("Ball"); f.setNumber(b,"Radius",.9); f.setNumber(b,"XCenter",r); f.setNumber(b,"YCenter",z); f.setNumber(b,"VIn",s); f.setNumber(b,"VOut",h); f.setNumber(b,"Thickness",3.); F.append(b)
    if F: m=gmsh.model.mesh.field.add("Min"); gmsh.model.mesh.field.setNumbers(m,"FieldsList",F); gmsh.model.mesh.field.setAsBackgroundMesh(m)
    o=gmsh.option.setNumber; o("Mesh.MeshSizeMax",h); o("Mesh.MeshSizeExtendFromBoundary",0); o("Mesh.MeshSizeFromPoints",0); o("Mesh.ElementOrder",2); gmsh.model.mesh.generate(2); t,x,_=gmsh.model.mesh.getNodes(); k=np.zeros(int(t.max())+1,int); k[t.astype(int)]=np.arange(len(t)); X=x.reshape(-1,3)[:,:2]; T=k[gmsh.model.mesh.getElementsByType(9)[1].astype(int)].reshape(-1,6); B=k[gmsh.model.mesh.getElementsByType(8)[1].astype(int)].reshape(-1,3); u=np.unique(T); m=np.full(len(X),-1); m[u]=np.arange(len(u)); gmsh.finalize(); return X[u],m[T],m[B]
def ring_fe(X,T,n,mat,fix,loads):
    """displacements ur cos, ut sin, uz cos (n waves round). fix: [(nodes,direction)]. loads: [(edges,(tr,tt,tz) as function of r,z)] in MPa. Gives stresses at the nodes: rr tt zz rz (cos), rt zt (sin)"""
    E,v=mat["E"],mat["nu"]; c=E/(1+v)/(1-2*v); D=np.zeros((6,6)); D[:3,:3]=c*v; D[range(3),range(3)]=c*(1-v); D[range(3,6),range(3,6)]=E/2/(1+v)
    a,b,w=(.445948490915965,.091576213509771,None); G=[(a,a,.111690794839005),(1-2*a,a,.111690794839005),(a,1-2*a,.111690794839005),(b,b,.054975871827661),(1-2*b,b,.054975871827661),(b,1-2*b,.054975871827661)]; ne=len(T); K=np.zeros((ne,18,18))
    def Bm(s,t):
        l=1-s-t; N=np.array([l*(2*l-1),s*(2*s-1),t*(2*t-1),4*l*s,4*s*t,4*t*l]); dN=np.array([[1-4*l,4*s-1,0,4*(l-s),4*t,-4*t],[1-4*l,0,4*t-1,-4*s,4*s,4*(l-t)]]); J=np.einsum("ak,ekj->eaj",dN,X[T]); d=np.abs(np.linalg.det(J)); g=np.einsum("eab,bk->eak",np.linalg.inv(J),dN); r=np.maximum(1e-6,X[T][:,:,0]@N); B=np.zeros((ne,6,18)); R=N[None]/r[:,None]
        B[:,0,0::3]=g[:,0]; B[:,1,0::3]=R; B[:,1,1::3]=n*R; B[:,2,2::3]=g[:,1]; B[:,3,0::3]=g[:,1]; B[:,3,2::3]=g[:,0]; B[:,4,0::3]=-n*R; B[:,4,1::3]=g[:,0]-R; B[:,5,1::3]=g[:,1]; B[:,5,2::3]=-n*R; return B,d,r
    for s,t,wt in G: B,d,r=Bm(s,t); K+=np.einsum("eki,kl,elj,e->eij",B,D,B,wt*d*r)
    dof=(T[:,:,None]*3+np.arange(3)).reshape(ne,18); A=sp.csr_matrix((K.ravel(),(np.repeat(dof,18,1).ravel(),np.tile(dof,(1,18)).ravel())),shape=(3*len(X),)*2); f=np.zeros(3*len(X))
    for ed,tr in loads:
        for q,wq in((-sqrt(.6),5/9),(0,8/9),(sqrt(.6),5/9)):
            N=np.array([q*(q-1)/2,q*(q+1)/2,1-q*q]); dN=np.array([q-.5,q+.5,-2*q]); P=X[ed]; x=np.einsum("k,ekj->ej",N,P); j=np.linalg.norm(np.einsum("k,ekj->ej",dN,P),axis=1); t=np.array(tr(x[:,0],x[:,1])).reshape(3,-1)
            for k in range(3):
                for m in range(3): np.add.at(f,3*ed[:,k]+m,N[k]*wq*j*x[:,0]*t[m])
    held=np.zeros(3*len(X),bool); [held.__setitem__(3*np.asarray(nn)+dd,True) for nn,dd in fix]
    if n==0: held[1::3]=True
    free=~held; u=np.zeros(3*len(X)); u[free]=sl.spsolve(A[free][:,free].tocsc(),f[free]); S=np.zeros((len(X),6)); cnt=np.zeros(len(X))
    for k,(s,t) in enumerate(((0,0),(1,0),(0,1),(.5,0),(.5,.5),(0,.5))): B,_,_=Bm(s,t); z=np.einsum("kl,elj,ej->ek",D,B,u[dof]); np.add.at(S,T[:,k],z); np.add.at(cnt,T[:,k],1)
    return u.reshape(-1,3),S/cnt[:,None]
def peak(X,S,where):
    m=np.sqrt(.5*((S[:,0]-S[:,1])**2+(S[:,1]-S[:,2])**2+(S[:,2]-S[:,0])**2)+3*S[:,3]**2); k=np.where(where(X[:,0],X[:,1]))[0]; i=k[np.argmax(m[k])]; return float(m[i]),[round(float(q),2) for q in X[i]]
edges=lambda X,B,f:B[f(X[B][:,2,0],X[B][:,2,1])]
def fillet(a,c,b,r):
    """corner c between a and b, square to the axes, rounded with radius r"""
    a,c,b=map(np.array,(a,c,b)); u=(a-c)/np.linalg.norm(a-c); v=(b-c)/np.linalg.norm(b-c); return [tuple(c+r*u),("arc",tuple(c+r*(u+v)),tuple(c+r*v))]
def three(name,pts,spots,n,mat,fix,load,where,hs=(.6,.4,.27),fine=(.12,.07,.04)):
    o=[]
    for h,s in zip(hs,fine): X,T,B=tri(pts,h,[(r,z,s) for r,z in spots]); u,S=ring_fe(X,T,n,mat,fix(X),load(X,B)); m,at=peak(X,S,where); o.append(m)
    return dict(place=name,peaks_per_N=[round(v,5) for v in o],settles_pct=round(100*(o[-1]/o[-2]-1),1),at_r_z=at),o[-1]
def judge(d,unit,stumble,step,mat): d.update(stumble_MPa=round(unit*stumble),stumble_safety=round(mat["y"]/(unit*stumble),2),step_MPa=round(unit*step),five_million_steps_safety=round(life(unit*step,mat),2)); return d
def stub(name,r,bore,root,boss,arm0,arm1,rf,mat,W,hole_from,boss_t=5.,feet=None,**kw):
    """a pin of radius r standing on a boss, loaded over arm0..arm1 above it; bored from hole_from up"""
    top=arm1+.3; p=[(0,-boss_t),(boss,-boss_t),(boss,0)]+fillet((boss,0),(r,0),(r,top),rf)+[(r,top)]+([(bore,top),(bore,hole_from),(0,hole_from)] if bore else [(0,top)]); Lw=arm1-arm0
    return three(name,p,[(r,rf),(bore,hole_from)] if bore else [(r,rf)],1,mat,lambda X:[(np.where(X[:,1]<-boss_t+1e-6)[0],k) for k in range(3)]+[(np.where(X[:,0]<1e-9)[0],k) for k in(2,)],lambda X,B:[(edges(X,B,lambda R,z:(abs(R-r)<1e-6)&(z>arm0)&(z<arm1)),lambda R,z:(np.full(len(R),1/(pi*r*Lw)),0*R,0*R))],lambda R,z:(z<arm0+.0)&(z>-.8),**kw)
def test():
    """thick tube under inner pressure (Lame), and a round bar bent by a side load"""
    p=[(5,0),(10,0),(10,4),(5,4)]; X,T,B=tri(p,.4,[]); u,S=ring_fe(X,T,0,ST,[(np.where((X[:,1]<1e-9)|(X[:,1]>4-1e-9))[0],2)],[(edges(X,B,lambda r,z:abs(r-5)<1e-6),lambda r,z:(0*r+1,0*r,0*r))]); i=np.argmin(X[:,0]+abs(X[:,1]-2)); a=S[i,1]
    p=[(0,0),(4,0),(4,40),(0,40)]; X,T,B=tri(p,.7,[]); u,S=ring_fe(X,T,1,ST,[(np.where(X[:,1]<1e-9)[0],k) for k in range(3)]+[(np.where(X[:,0]<1e-9)[0],2)],[(edges(X,B,lambda r,z:(abs(r-4)<1e-6)&(z>38)),lambda r,z:(0*r+1/(pi*4*2),0*r,0*r))]); i=np.argmin(abs(X[:,0]-4)+abs(X[:,1]-20)); return dict(tube_hoop=[round(float(a),4),round((100+25)/(100-25),4)],bar_bending=[round(abs(float(S[i,2])),4),round(19*4/(pi/4*256),4)])
KN=dict(stumble=2126,step=1126)
def ring(name,p,spots,mat,hold,face,ri,ro,stumble,step,where,s=-1.):
    """a round part pressed along its axis on a ring face between ri and ro"""
    d,u=three(name,p,spots,0,mat,lambda X:[(np.where(hold(X[:,0],X[:,1]))[0],2)],lambda X,B:[(edges(X,B,lambda r,z:(abs(z-face)<1e-6)&(r>ri)&(r<ro)),lambda r,z:(0*r,0*r,0*r+s/(pi*(ro*ro-ri*ri))))],where,hs=(.5,.35,.25)); return judge(d,u,stumble,step,mat)
def klip(name,z0,f,cut=0.):
    c=fillet((13.02,13.2),(13.02,3.2),(7,3.2),f) if not cut else [(13.02,5.1),(12.85+cut,4.5),(12.85+cut,3.2+cut),("arc",(12.85,3.2+cut),(12.85,3.2))]
    p=([(7,1.),(8.9,1.),(8.9,0),(14.2,0),(15,.4),(17.3,.4),(17.7,.8),(17.7,3.4)] if z0<1 else [(7,z0),(15,z0),(15,3.6)])+[(18.3,3.6),(18.9,4.2),(18.9,9),(26.5,9),(26.5,13),(20,13),(18.9,19.5),(13.6,19.5),(13.5,13.45),(13.02,13.2)]+c+[(7,3.2)]; q=13.02+(cut if cut else 0)
    return ring(name,p,[(13.02,3.3)]+([(q,3.2+cut)] if cut else []),AL,lambda r,z:(abs(z-9)<1e-6)&(r>19.6),3.2,7.2,12.2,4252,2252,lambda r,z:(r>11.5)&(r<14.5)&(z<6))
def alip(name,f,cut=0.):
    c=fillet((13.02,-18.4),(13.02,-8.3),(7,-8.3),f) if not cut else [(13.02,-8.3-2*cut),("arc",(13.02,-8.3-cut),(13.02+cut,-8.3-cut)),("arc",(13.02,-8.3-cut),(13.02,-8.3))]
    p=[(7,-5.3),(12.9,-5.3),(12.9,-3.3),(15.6,-3.6),(15.6,-7),(24.4,-7),(24.4,-2),(27.2,-2),(27.5,-2.3),(27.5,-22),(25.03,-22),(25.03,-15),(16.6,-15),(15.6,-16),(15.6,-20),(13.45,-20),(13.45,-18.6),(13.02,-18.4)]+c+[(7,-8.3)]
    return ring(name,p,[(13.02,-8.4)]+([(13.02+cut,-8.3-cut)] if cut else []),AL,lambda r,z:abs(r-27.5)<1e-6,-8.3,7.2,12.2,3900,2300,lambda r,z:(r>11.5)&(r<14.5)&(z<-6)&(z>-12),1.)
def shoulder(name,f,t=1.8,cut=0.):
    c=fillet((10.53,42),(10.53,15),(7,15),f) if not cut else [(10.53,15+2*cut),("arc",(10.53,15+cut),(10.53+cut,15+cut)),("arc",(10.53,15+cut),(10.53,15))]
    return ring(name,[(7,15-t),(13.9,15-t),(13.9,60),(11.62,60),(11.62,42.),(10.53,42.)]+c+[(7,15)],[(10.53,15.1)]+([(10.53+cut,15+cut)] if cut else []),ST,lambda r,z:abs(z-60)<1e-6,15.,7.4,10.3,3900,2300,lambda r,z:(r>9.8)&(r<13.95)&(z<17.5)&(z>15-t+.3))
def by_hand():
    """nominal stress times 2.5 at the notch; whatever comes under 3 is solved above"""
    o=[]; A=lambda D,d=0: pi/4*(D*D-d*d); Z=lambda D,d=0: pi/32*(D**4-d**4)/D
    def add(p,why,stumble,step,m): o.append(dict(place=p,sum=why,stumble_MPa=round(stumble),step_MPa=round(step),stumble_safety=round(m["y"]/(2.5*stumble),1),five_million_steps_safety=round(life(2.5*step,m),1)))
    TI=dict(f=350.,u=900.,y=830.); K=lambda F,l,d: 16*F*l/2000/pi*1000/(pi*d**3)
    add("knee screw, journal d 10 beside its collar","push goes through the collar's face; twist only",sqrt(3)*K(4252,4,10),sqrt(3)*K(2252,4,10),ST); add("knee screw, key slot at the brake, d 9","twist in what the slot leaves",sqrt(3)*K(4252,4,8),sqrt(3)*K(2252,4,8),ST)
    add("knee screw, thread M10 x .75 under the lock nut","4000 N of tightening stay; the pull adds a third of itself",1703/3/A(9.1),1151/3/A(9.1),ST); add("knee push tube at its cross pin, 20 / 16 with a hole d 3","pull",1703/(A(20,16)-2*3*2),1151/(A(20,16)-12),ST); add("knee push tube, wall of 2","push",4252/A(20,16),2252/A(20,16),ST); add("knee rod eye, shank d 15.9 with the hole d 3","push goes over its shoulder, pull through the pin",1703/(A(15.9)-3*15.9),1151/(A(15.9)-3*15.9),TI); add("knee neck, d 30.4 outside, 27.2 inside, windows and ribs left out","push",4252/A(30.4,27.2),2252/A(30.4,27.2),AL)
    add("knee rod eye, ring 3.55 thick, 18 wide, split","half the pull bends the open side as if the two M2 screws were not there",1703/2*4*6/(18*3.55**2),1151/2*4*6/(18*3.55**2),TI); pb=lambda F:F/2*(F/2/3/400/2+F/2/3/500/2+.4)/Z(3); add("knee eye pin d 3","pull bends it over .4 of play and half the lengths on which it bears at 400 MPa in the tube and 500 in the eye; a plain pin has no notch, so no notch factor",pb(1703)/2.5,pb(1151)/2.5,ST); o[-1].update(stumble_MPa=round(pb(1703)),step_MPa=round(pb(1151)))
    add("ankle screw, step from journal d 10 to its collar","pull and twist",hypot(3900/A(10),sqrt(3)*K(3900,4,10)),hypot(2300/A(10),sqrt(3)*K(2300,4,10)),ST); add("ankle screw, thread root d 7.4","pull and twist",hypot(3900/A(7.4),sqrt(3)*K(3900,4,7.4)),hypot(2300/A(7.4),sqrt(3)*K(2300,4,7.4)),ST); add("ankle screw, groove d 8.4 of the split keeper","carries only the push of a landing heel",1260/A(8.4),600/A(8.4),ST)
    add("ankle trunnion pin d 8, smooth, bored 3.2","half the pull, 4.2 beside the ear; no notch, the factor 2.5 is on the safe side",1950*4.2/Z(8,3.2),1150*4.2/Z(8,3.2),ST); add("ankle push tube, thread M23.5 x .75 in a wall of 2.3","pull",3900/A(27.8,23.5),2300/A(27.8,23.5),ST); add("ankle rod end, thread end d 6.8 of M8 x .75","pull; the ball joint bends nothing into it",3900/A(6.8),2300/A(6.8),ST); add("ankle load cell, four posts of 11.2 mm2","pull; windows with round corners 1.2",3900/44.8,2300/44.8,ST); return o
def boss(name,p,spots,R,z0,z1,F,step,rb,rin,near,squeeze,mat=AL):
    """the wall round a pressed ball ring in the side frame, a round piece of the frame held at its rim. F, step: force across the bore, spread as a half cosine over the ring's width, plus the ring's own friction when it tilts under that force (.25, its maker's highest, on radius rb), whichever way is worse.
    squeeze: largest oversize of the ring in its bore, on the diameter (a fit we choose, not on a drawing). The ring is a steel tube rin to R. The push is on and off each step, the press fit stays"""
    w=z1-z0; zm=(z0+z1)/2; f0=2/(pi*R*w); fm=6*.25*rb/(pi*R*w*w); H=[(0,1/pi),(1,.5),(2,2/3/pi),(4,-2/15/pi),(6,2/35/pi)]; o=[]; ks=(((R*R+rin*rin)/(R*R-rin*rin))-ST["nu"])*R/ST["E"]
    def vm(S): return np.sqrt(.5*((S[:,0]-S[:,1])**2+(S[:,1]-S[:,2])**2+(S[:,2]-S[:,0])**2)+3*(S[:,3]**2+S[:,4]**2+S[:,5]**2))
    for h,fine in((.6,.12),(.4,.07),(.27,.04)):
        X,T,B=tri(p,h,[(r,z,fine) for r,z in spots]); rim=X[:,0].max(); fix=[(np.where(X[:,0]>rim-1e-6)[0],k) for k in range(3)]; E=edges(X,B,lambda r,z:(abs(r-R)<1e-6)&(z>z0-1e-6)&(z<z1+1e-6)); on=np.unique(E)
        run=lambda n,fn:ring_fe(X,T,n,mat,fix,[(E,lambda r,z:(fn(z),0*r,0*r))]); u,P=run(0,lambda z:0*z+1); pr=squeeze/2/(float(u[on,0].mean())+ks); P=P*pr
        L=[(n,run(n,lambda z:0*z+a*f0)[1]) for n,a in H]; M=run(1,lambda z:fm*(z-zm)/(w/2))[1]; k=np.where(near(X[:,0],X[:,1]))[0]; best={}
        for sg in(1,-1):
            for t in np.radians(np.arange(0,181,15)):
                c=lambda n:np.array([cos(n*t)]*4+[sin(n*t)]*2); Q=sum(S*c(n) for n,S in L)+sg*M*c(1); 
                for nm,G in(("stumble",P+F*Q),("load alone, each step",step*Q),("press fit alone",P)):
                    v=vm(G)[k]; i=int(np.argmax(v)); q=(float(v[i]),[round(float(x),2) for x in X[k[i]]],int(round(degrees(t))))
                    if q[0]>best.get(nm,(0,))[0]: best[nm]=q
                v=(vm(step*Q)/2/mat["f"]+(vm(P)+vm(step*Q)/2)/mat["u"])[k]; best["use"]=max(best.get("use",0),float(v.max()))
        o.append(best)
    b=o[-1]; return dict(place=name,wall_mm=round(near.wall,2),stumble_MPa_three_meshes=[round(q["stumble"][0],1) for q in o],settles_pct=round(100*(o[-1]["stumble"][0]/o[-2]["stumble"][0]-1),1),at_r_z=b["stumble"][1],degrees_from_the_push=b["stumble"][2],press_fit_mm=squeeze,press_fit_MPa=round(b["press fit alone"][0]),load_alone_each_step_MPa=round(b["load alone, each step"][0]),stumble_MPa=round(b["stumble"][0]),stumble_safety=round(mat["y"]/b["stumble"][0],2),five_million_steps_safety=round(1/b["use"],2),
        ring_loose_when_warm_mm=round(2*R*11.5e-6*50-.0,3))
def bosses():
    """the frame's walls round both rings, sizes read in v2/frame.py and v2/sideframe.py (seats at y 30.1 to 37.1 and 28.2 to 33.2, bosses d 28 and 22, corner of a ball cutter of radius 2); z is |y|. ASSUMED: shoulder's corner .2; only this round piece, the plate held at 40 mm: what the plate itself carries there comes on top and is the frame owner's"""
    q=lambda f,wall:(setattr(f,"wall",wall),f)[1]; corner=lambda R,y:[(R,y+.2),("arc",(R-.2,y+.2),(R-.2,y))]
    a=[(9.75,28.45),(13.6,28.45),(14,28.85),(14,33.8),("arc",(16,33.8),(16,35.8)),(21.9,35.8),(21.9,37.1),(25.7,41.3),(40,41.3),(40,47.8),(11.1,47.8),(11.1,37.3),(11,37.1),(11,36.8),(11,30.4)]+corner(11,30.1)+[(9.75,30.1)]
    b=[(9.75,28.45),(14,28.45),(25.7,41.3),(40,41.3),(40,47.8),(11.1,47.8),(11.1,37.3),(11,37.1),(11,36.8),(11,30.4)]+corner(11,30.1)+[(9.75,30.1)]
    c=[(7,27.5),(11,27.5),(12.8,29.5),(40,29.5),(40,36),(8.1,36),(8.1,33.4),(8,33.2),(8,32.9),(8,28.5)]+corner(8,28.2)+[(7,28.2)]
    return [boss("knee, right frame: the ribbon's room leaves a ring 3 thick, free over 7 mm",a,[(11,30.2),(14.5,35.2),(11,33.6)],11,30.4,36.8,KN["stumble"],KN["step"],9.,9.,q(lambda r,z:r<20,3.),.028),boss("knee, left frame: the wall grows outwards",b,[(11,30.2),(11,33.6)],11,30.4,36.8,KN["stumble"],KN["step"],9.,9.,q(lambda r,z:r<20,3.),.028),boss("ankle, both frames",c,[(8,28.3),(8,30.7)],8,28.5,32.9,1950,1150,6.5,6.5,q(lambda r,z:r<17,3.),.023)]
def nut(name,t,once,step,r0=9.75,r1=13.47,a=9.95,b=10.8):
    """a bearing nut: the ring round the balls presses on its inner edge, its short thread holds the outer one. Taken as free to tip in that thread (the worst; held square it carries less than a fifth of this). Steel bar, not hardened: yield 700, tearing 900, fatigue 300 MPa assumed. Slots for the tool left out"""
    m=dict(ST,y=700.,u=900.,f=300.); d,u=three(name,[(r0,0),(a,0),(b,0),(r1,0),(r1,t),(r0,t)],[],0,m,lambda X:[(np.where(abs(X[:,0]-r1)<1e-6)[0],2)],lambda X,B:[(edges(X,B,lambda r,z:(abs(z)<1e-6)&(r>a-1e-6)&(r<b+1e-6)),lambda r,z:(0*r,0*r,0*r+1/(pi*(b*b-a*a))))],lambda r,z:r<r1-.4,hs=(.2,.13,.09)); return judge(d,u,once,step,m)
def nuts():
    """once: the most the knee's motor can pull, 1.75 Nm held back by the screw's friction; steps: stairs. Ankle: heel landing after a stumble; no steps counted"""
    return [nut("knee bearing nut 1.5 thick: as it was until 24 December, night",1.5,3204,1151),nut("knee bearing nut 3 thick: as drawn now",3.,3204,1151),{k:v for k,v in nut("ankle bearing nut 1.65 thick: as drawn now",1.65,1260,1260).items() if "step" not in k}]
if __name__=="__main__":
    if "nuts" in sys.argv: o=json.load(open(H+"/drivenotch.json")); N=nuts(); [print(d) for d in N]; o["solved"]=[d for d in o["solved"] if "bearing nut" not in d["place"]]+N; json.dump(o,open(H+"/drivenotch.json","w"),indent=1); sys.exit()
    o=dict(about=__doc__,test=test(),by_hand=by_hand(),solved=[]); [print(h) for h in o["by_hand"]]
    def go(d): o["solved"].append(d); print(d,flush=True)
    for nm,r,b,f in(("knee trunnion stub d 8, corner .1: as it was",4,1.25,.1),("knee trunnion stub d 11.2, corner .6: until 24 December, evening",5.6,1.25,.6)): d,u=stub(nm,r,b,0,12.3,.45,11.6,f,AL,1,4.1); go(judge(d,u,KN["stumble"],KN["step"],AL))
    d,u=stub("knee trunnion stub d 12 in a ball ring, corner .56: as drawn now",6.,1.25,0,12.3,.6,10.4,.56,AL,1,4.1,hs=(.4,.27,.18),fine=(.07,.04,.025)); go(judge(d,u,KN["stumble"],KN["step"],AL))
    for d in bosses()+nuts(): go(d)
    go(klip("knee bearing lip 2.2 thick, corner .15: as it was",1.,.15)); go(klip("knee bearing lip 3.2 thick from r 8.9 out, wall outside r 17.7, corner .7 undercut into the wall: as drawn now",0.,0,.7)); go(alip("ankle bearing lip 3 thick, corner .15: as it was",.15)); go(alip("ankle bearing lip 3 thick, relief .4: as drawn now",0,.4)); go(shoulder("ankle push tube, shoulder 1.8 thick, corner .15: as drawn",.15))
    json.dump(o,open(H+"/drivenotch.json","w"),indent=1)
