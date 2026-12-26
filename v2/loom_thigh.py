"""The thigh cable's fixed ways, as lines: from the coil through the end cap, the shaft and the pyramid (top), and from the coil through the round cap's channel into the left frame (out).
python v2/loom_thigh.py     prints the tightest bend and the room round each line, measured on the solids. The coil between them is solved in v2/loom_coil.py. Nothing here has been built."""
import os,json,numpy as np
from scipy.ndimage import gaussian_filter1d
_h=os.path.dirname(os.path.abspath(__file__)); A3=lambda *a:np.array(a,float); U=lambda v:v/np.linalg.norm(v)
COIL=np.array(json.load(open(_h+"/loom_coil.json"))[0]["paths"]["0"]); RI=np.hypot(COIL[0,0],COIL[0,2]-500); PHI=np.arctan2(COIL[0,2]-500,COIL[0,0]); YF=49.8; ZP=574.      # height of the bundle's middle over the end cap; lower end of the plug's lower half
RV=6.; RHO=(RI**2-RV**2)/2/RI; SW=np.arctan2(RHO,RV); SLOT=PHI+SW          # the bend out of the cap, the bend on the cap that meets the coil without a kink, and where the cap's slot must point: the coil runs outwards with falling angle
def even(P,h=.25,s=0.):
    P=np.asarray(P,float); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; k=np.r_[True,np.diff(L)>1e-9]; t=np.linspace(0,L[-1],int(L[-1]/h)+1); Q=np.stack([np.interp(t,L[k],P[k,i]) for i in range(3)],1)
    if s: n=int(5*s/h); q=np.r_[2*Q[0]-Q[n:0:-1],Q,2*Q[-1]-Q[-2:-n-2:-1]]; Q=gaussian_filter1d(q,s/h,axis=0)[n:-n]
    return Q
def bend(P):
    d=np.diff(P,axis=0); l=np.linalg.norm(d,axis=1); t=d/l[:,None]; k=np.linalg.norm(np.diff(t,axis=0),axis=1)/(l[1:]+l[:-1])*2; i=k[2:-2].argmax()+2; return 1/k[i],P[i+1]
def top(turns=1.25,rh=5.,z0=533.,z1=562.,s=2.2,a0=.75,f=.6):
    e=A3(np.cos(SLOT),0,np.sin(SLOT)); f_=A3(np.sin(SLOT),0,-np.cos(SLOT)); O=A3(0,0,500); a=np.linspace(0,1,60)      # e out along the slot, f to falling angles
    c=O+RV*e+RHO*f_; g=a*(np.pi/2+np.arcsin(RV/np.hypot(RV,RHO))); flat=c-RHO*np.cos(g)[:,None]*f_+RHO*np.sin(g)[:,None]*e; flat[:,1]=YF+(COIL[0,1]-YF)*a*a*(3-2*a)
    w=a*np.pi/2; rise=O+A3(0,YF-RV,0)+RV*((1-np.cos(w))[:,None]*e+np.sin(w)[:,None]*A3(0,1,0))
    a_,b_=A3(0,6.5,527.5),A3(0,23,505); v=U(a_-b_); K=b_-v*5/v[2]; G=np.arccos(v[1]*-1.); T=RV*np.tan(G/2); M=K+A3(0,T,RV); t=np.linspace(0,1,40)[:,None]; q0=A3(0,0,-1); q1=U(K+v*T-M); G=np.arccos(q0@q1); arc=M+RV*(np.sin((1-t)*G)*q0+np.sin(t*G)*q1)/np.sin(G)      # from the bore into the oblique hole
    h=np.linspace(0,1,120); th=np.pi*a0+2*np.pi*turns*h; r=rh*np.where(h>1-f,np.cos((np.clip(h,1-f,1)-1+f)/f*np.pi/2),1.); hx=np.c_[r*np.cos(th),r*np.sin(th),z0+(z1-z0)*h]
    return dict(flat=flat,line=even(np.r_[flat[::-1],rise[::-1],arc,[a_],hx,[[0,0,z1+5]],[[0,0,ZP]]],.2,s))
def out():
    D_=A3(-31,0,487)-A3(COIL[-1,0],0,COIL[-1,2]); D=np.linalg.norm(D_); u=D_/D; R=6.; e=D-R; co=lambda q,a,b,ya,yb:ya+(yb-ya)*(1-np.cos(np.pi*np.clip((q-a)/(b-a),0,1)))/2
    q=np.arange(0,e,.1); y=np.where(q<9.5,co(q,0,9.5,COIL[-1,1],50.25),co(q,10.5,e,50.25,49.4)); w=np.linspace(0,np.pi/2,95); S=np.r_[q,e+R*np.sin(w),[D]*66]; Y=np.r_[y,49.4-R+R*np.cos(w),np.linspace(43.3,35.5,66)]; return even(A3(COIL[-1,0],0,COIL[-1,2])+u*S[:,None]+A3(0,1,0)*Y[:,None],.2)
if __name__=="__main__":
    F=top(); print("the cap's slot must point at",round(np.degrees(SLOT)%360,1),"degrees from +x towards +z, knee 0; bend on the cap",round(RHO,2),"| flat arc starts",F["flat"][0].round(2),"ends",F["flat"][-1].round(2),"coil starts",COIL[0].round(2))
    import sys; sys.path.insert(0,_h); import loom_route as W; f=W.Field(skip=("loom",))
    for n,P in(("top",F["line"]),("out",out())):
        d=f.dist(P,(0.,0.))[0]; b,p=bend(P); print(n,"length",round(np.linalg.norm(np.diff(P,axis=0),axis=1).sum(),1),"tightest bend",round(b,2),"at",p.round(1)); print("  room round the middle line, where under 1.5:",[(p.round(0).astype(int).tolist(),round(float(v),1)) for p,v in zip(P[::10],d[::10]) if v<1.5])
