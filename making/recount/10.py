"""python making/recount/10.py FILMS.json     do body, ground force and energy of a recorded trip add up?  (number 10, second part)
Takes what 10.mjs wrote for every millisecond: where the twelve parts of the body are and how fast they turn, the forces of floor and block, the moments of muscles and motors. With the masses alone, and no line of the engine, it works out:
 1. the whole body's middle, carried forward by floor, block and weight alone (my own integration), against where the parts say it is;
 2. the whole body's spin about its middle, the same way;
 3. energy: height, speed and spin now, less at the start, against the work of muscles, motors, floor and block."""
import json,sys; import numpy as np
G=9.81
def body(m,q,v):
    """places and speeds of the middles of the parts. Angles are absolute, leaning forward positive; every part hangs from its parent at a distance along the parent, middles lie a down and b ahead"""
    n=len(m["m"]); th,w=q[:,2:2+n],v[:,2:2+n]; O=np.zeros((len(q),n,2)); V=np.zeros_like(O); C=np.zeros_like(O); U=np.zeros_like(O)
    s,c=np.sin(th),np.cos(th); down=np.stack([s,-c],2); ahead=np.stack([c,s],2)         # d(down)/dt = w*ahead ; d(ahead)/dt = -w*down
    for i in range(n):
        p=m["par"][i]
        if p<0: O[:,i]=q[:,:2]; V[:,i]=v[:,:2]
        else: O[:,i]=O[:,p]+m["att"][i]*down[:,p]; V[:,i]=V[:,p]+m["att"][i]*w[:,p,None]*ahead[:,p]
        a,b=m["ca"][i],m["cb"][i]; C[:,i]=O[:,i]+a*down[:,i]+b*ahead[:,i]; U[:,i]=V[:,i]+w[:,i,None]*(a*ahead[:,i]-b*down[:,i])
    return C,U,w,O
def check(m,secs=3.):
    dt=.001; h=m["hit"]; a,b=max(0,h-500),min(len(m["q"])-1,h+int(secs*1000)); s=slice(a,b); q=np.array(m["q"])[a:b+1]; v=np.array(m["v"])[a:b+1]; M=np.array(m["m"]); I=np.array(m["I"]); C,U,w,O=body(m,q,v); tot=M.sum()
    com=np.einsum('i,tij->tj',M,C)/tot; vc=np.einsum('i,tij->tj',M,U)/tot; fx,fz,px,pz=(np.array(m[k])[s] for k in("fx","fz","px","pz")); F=np.stack([fx.sum(1),fz.sum(1)],1)
    # block: its push is part of the points' forces if the engine keeps it there; what is missing shows as a residual
    pc=com[0].copy(); pv=vc[0].copy(); path=[pc.copy()]
    for f in F: pv=pv+dt*(f/tot-np.array([0,G])); pc=pc+dt*pv; path.append(pc.copy())
    path=np.array(path); miss=np.linalg.norm(path-com,axis=1); dv=np.linalg.norm(vc[0]+np.cumsum(F/tot-np.array([0,G]),0)*dt-vc[1:],axis=1)
    rel=C-com[:,None]; ur=U-vc[:,None]; spin=(I*w).sum(1)+np.einsum('i,ti->t',M,rel[:,:,0]*ur[:,:,1]-rel[:,:,1]*ur[:,:,0]); c0=com[:-1]; T=((px-c0[:,:1])*fz-(pz-c0[:,1:])*fx).sum(1); s_=spin[0]+np.cumsum(T)*dt
    E=.5*(M*(U**2).sum(2)).sum(1)+.5*(I*w**2).sum(1)+G*(M*C[:,:,1]).sum(1)
    tau=np.array(m["tau"])[s]; jp,jc=m["jp"],m["jc"]; mid=(w[1:]+w[:-1])/2; Pj=sum(tau[:,k]*(mid[:,jc[k]]-mid[:,jp[k]]) for k in range(len(jp)))
    # speed of the points that touch: rigid with the foot or limb they sit on; found from the recorded places
    vx=np.diff(px,axis=0,append=px[-1:])/dt; vz=np.diff(pz,axis=0,append=pz[-1:])/dt; Pf=(fx*vx+fz*vz).sum(1); W=np.cumsum(Pj+Pf)*dt; gap=(E[1:]-E[0])-W
    g=float(np.abs(np.diff(E)).sum())
    return dict(trip=m["trip"],seconds=round((b-a)/1000,2),kg=round(float(tot),1),middle_off_by_mm=round(1000*float(miss[-1]),2),middle_moved_m=round(float(np.linalg.norm(com[-1]-com[0])),2),speed_off_by_mm_s=round(1000*float(dv.max()),2),spin_off_by=round(float(np.abs(s_-spin[1:]).max()),3),spin_swing=round(float(np.ptp(spin)),2),energy_off_J=round(float(np.abs(gap).max()),2),energy_turned_over_J=round(g,1),mean_floor_force_in_weights=round(float(F[:,1].mean()/tot/G),3),highest_floor_force_in_weights=round(float(F[:,1].max()/tot/G),2))
if __name__=="__main__":
    d=json.load(open(sys.argv[1])); R=[check(m) for m in d["films"]]; [print(json.dumps(r)) for r in R]
