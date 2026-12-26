"""the shape of the knitted sleeve behind the knee, for the drawing (v2/kdrive.py) and for its check in motion (analysis/leg2/gaiter.py)"""
import sys,os,numpy as np
from math import *
import importlib.util; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sp=importlib.util.spec_from_file_location("leglayout",R+"/v2/layout.py"); L=importlib.util.module_from_spec(sp); sp.loader.exec_module(L)
opt=lambda k,d:type(d)(sys.argv[sys.argv.index(k)+1]) if k in sys.argv else d
LINE=[(-4.5,0),(-4.5,8.1),(-12.9,16.5),(-15.5,32.5),(-28,31.3),(-37.5,28),(-44.5,23.5),(-48.5,21.5),(-58,21.5),(-62.5,18),(-65.3,10),(-66,0)]      # inner edge of the slot's lips, x | y; mirrored
ZS=424.; SB=116.5; RB=19.5; FLAT=17.2; IN_=.75; T_=opt("--t",.6)                  # middle of the slot; where the bead sits on the neck; middle of the wall where it leaves the bead, and over the neck's flat front; how far inside the lips the wall rises
U0=np.subtract(L.K_EYE,L.K_TRUN); A0=degrees(atan2(U0[0],U0[1]))
def turn(deg,c): a=radians(deg); q=np.array([[cos(a),0,sin(a)],[0,1,0],[-sin(a),0,cos(a)]]); o=np.array([c[0],0,c[1]]); return np.c_[q,o-q@o]
def pose(g,d):
    J=turn(-d,L.KNEE["axis"])
    if g=="thigh": return J
    e=J[:,:3]@np.array([L.K_EYE[0],0,L.K_EYE[1]])+J[:,3]; u=np.array([e[0]-L.K_TRUN[0],e[2]-L.K_TRUN[1]]); return turn(degrees(atan2(u[0],u[1]))-A0,L.K_TRUN)
def neck(th):
    """points of the bead's outer edge in the drawn pose; th from the front, about the drive's axis"""
    c=np.cos(th); r=np.where(c>0,np.minimum(RB,FLAT/np.maximum(1e-9,c)),RB); a=radians(A0); X=r*c; Y=r*np.sin(th); return np.stack([L.K_TRUN[0]+SB*sin(a)+X*cos(a),Y,L.K_TRUN[1]+SB*cos(a)-X*sin(a)],-1)
def rimline(n):
    P=np.array(LINE,float)
    for _ in range(3):                                                      # corners rounded, ends kept
        Q=[P[0]]
        for a,b in zip(P[:-1],P[1:]): Q+=[.75*a+.25*b,.25*a+.75*b]
        P=np.array(Q+[P[-1]])
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; q=np.linspace(0,s[-1],n); return np.stack([np.interp(q,s,P[:,0]),np.interp(q,s,P[:,1])],-1)
ANG=(0,15,30,45,60,75,90,100,112); STRETCH=1.5                               # the knit is taken half as long again without effort: ASSUMED, no sheet opened
def lines(h):
    """bead and rim points of the columns, front middle to rear middle, drawn pose"""
    rl=rimline(400); g=np.gradient(rl,axis=0); g/=np.linalg.norm(g,axis=1)[:,None]; m=np.stack([-g[:,1],g[:,0]],-1); m*=np.sign((m[200]*(np.array([-34.,0])-rl[200])).sum()); rl=rl+IN_*m; rl[[0,-1],1]=0; I4=np.arange(400); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(rl,axis=0),axis=1))]; c=neck(np.array([0.,pi]))[:,0].mean()+.8; t_=np.arctan2(rl[:,1],rl[:,0]-c); t_[0]=0; t_[-1]=pi; t_=np.maximum.accumulate(t_)
    nc=round(s[-1]*.8/h); q=np.linspace(0,1,nc+1); mix=np.interp(q,.5*(s/s[-1]+t_/pi),I4); th=np.interp(mix,I4,t_); rim=np.stack([np.interp(mix,I4,rl[:,k]) for k in(0,1)],-1); return neck(th),np.c_[rim,np.full(nc+1,ZS)]
def wall(h,deg=0.,up=1.,nr=16):
    """the knitted wall between bead and rim at a knee angle: nodes [column, row from neck to rim, above | below]. Each column of cloth keeps its length: slack stands up (up=1) or hangs down (-1) as a bow, or the knit is drawn out straight"""
    A0_,B=lines(h); far=np.zeros(len(B)); near=np.full(len(B),1e9)
    for d in ANG: M=pose("kbody",d); w=np.linalg.norm(A0_@M[:,:3].T+M[:,3]-B,axis=1); far=np.maximum(far,w); near=np.minimum(near,w)
    want=np.maximum(far/STRETCH,np.linalg.norm(A0_-B,axis=1)*1.03); M=pose("kbody",deg); A=A0_@M[:,:3].T+M[:,3]; t=np.linspace(0,pi,201); X=np.zeros((len(B),nr+1,2,3)); bow=[]; pull=[]
    for i in range(len(B)):
        w=B[i]-A[i]; lo,hi=0.,40.; curve=lambda k: A[i]+np.outer((1-np.cos(t))/2,w)+np.outer(np.sin(t)*k*up,[0,0,1.])
        for _ in range(40): m=(lo+hi)/2; l=np.linalg.norm(np.diff(curve(m),axis=0),axis=1).sum(); lo,hi=(m,hi) if l<want[i] else (lo,m)
        P=curve(lo); bow.append(lo); pull.append(np.linalg.norm(w)/want[i]); l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; q=np.linspace(0,l[-1],nr+1); Q=np.stack([np.interp(q,l,P[:,k]) for k in range(3)],-1); g=np.gradient(Q,axis=0); g/=np.linalg.norm(g,axis=1)[:,None]
        e=w*[1,1,0]; e/=np.linalg.norm(e); n=np.cross(g,np.cross(e,[0,0,1.])); n*=np.sign((n@[0,0,1.]).sum()); n/=np.linalg.norm(n,axis=1)[:,None]
        for k in(0,1): X[i,:,k]=Q+n*T_*(.5-k)
    X[0,:,:,1]=0; X[-1,:,:,1]=0; return X,dict(cloth_mm=[round(float(want.min()),1),round(float(want.max()),1)],bow_mm=round(max(bow),1),drawn_out=round(float(max(pull)),2),distance_mm=[round(float(near.min()),1),round(float(far.max()),1)])
def skin(X):
    """closed triangles of the whole ring from the half given by wall()"""
    X=np.concatenate([X,(X*[1,-1,1])[-2:0:-1]]); a,b=X.shape[:2]; I=np.arange(a*b*2).reshape(a,b,2); F=[]
    for i in range(a):
        j=(i+1)%a
        for k in range(b-1): F+=[(I[i,k,0],I[i,k+1,0],I[j,k,0]),(I[j,k,0],I[i,k+1,0],I[j,k+1,0]),(I[i,k,1],I[j,k,1],I[i,k+1,1]),(I[j,k,1],I[j,k+1,1],I[i,k+1,1])]
        for k,q in((0,0),(b-1,1)): t=[(I[i,k,0],I[j,k,0],I[i,k,1]),(I[j,k,0],I[j,k,1],I[i,k,1])]; F+=t if q==0 else [f[::-1] for f in t]
    V=X.reshape(-1,3); F=np.array(F); v=np.einsum("ij,ij->i",V[F[:,0]],np.cross(V[F[:,1]],V[F[:,2]])).sum(); return V.astype("f4"),(F if v>0 else F[:,::-1]).astype("u4")
