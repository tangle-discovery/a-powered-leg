"""The small file from which a visitor watches the air move: field.bin with field.json beside it, from one solved field of duct.py or foamleg.py.
   python lines.py write <field.npz> [out folder] [ankle_C knee_C plate_C room_C]      python lines.py check [folder]
   python lines.py warm <full.json> [folder]      lays the temperatures of the heat sums (written weight, after the hour, middle case) and both commits into field.json
Lines start in the discs of both fans, spread evenly over their flow, and are followed both ways: back to where the air came in, on to where it leaves. Further lines start in the hollow round the ankle motor and behind the guards.
field.bin, little endian, one line after the other; for every point 12 bytes: x,y,z int16 in 0.02 mm (the leg's own frame, as the parts), speed uint16 in mm/s, then three bytes: share of the plate's, the ankle motor's, the knee motor's heat in this air, 0 to 255 for 0 to 1, and one byte 0.
field.json: "lines" [[first point, points, fan 0 left 1 right 2 neither], ...]; "step_mm" between points. A grain moves along a line at the speed written there: time from point to point = step / speed.
Temperature of the air at a point = room + sum(share x (surface - room)); "surfaces_C" gives the three surfaces for the case shown. Shares hold for any temperatures, because the fans, not warm air, drive this flow."""
import sys,os,json,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); STEP=2.5; UN=.02          # mm between points, the finest tried
def load(p):
    o=np.load(p); sh=tuple(int(v) for v in o["shape"]); g=np.zeros((*sh,7),np.float32); f=g.reshape(-1,7); i=o["idx"]; f[i,0]=1; f[i,1:4]=o["u"][:,:3]; T=o["T"][:3]; t=T.sum(0); bad=float(((t>1.03)|(T.min(0)<-.03)).mean()); print("cells hotter than every surface or colder than the room: %.2f %%"%(100*bad))
    if bad>.005: sys.exit("REFUSED: this field's heat leaves the possible range (the card's does on coarse cells: fast air, little conduction). Take the field of foamleg.py")
    f[i,4:4+len(T)]=(np.clip(T,0,1)/np.maximum(np.clip(T,0,1).sum(0),1)).T; z=np.zeros(int(np.prod(sh)),np.uint8); z[i]=o["zone"]; return g,z.reshape(sh),o["lo"].astype(float),float(o["h"])
def tracer():
    from numba import njit
    @njit
    def at(g,x,o):      # mean of the eight cells round x, only air counted; false in a wall
        for a in range(3):
            if not 1<=x[a]<g.shape[a]-2: return False
        c=np.floor(x+.5).astype(np.int64)
        if g[c[0],c[1],c[2],0]==0: return False
        i=np.floor(x).astype(np.int64); w=0.; o[:]=0
        for p in range(2):
            for q in range(2):
                for r in range(2):
                    e=g[i[0]+p,i[1]+q,i[2]+r]
                    if e[0]==0: continue
                    k=abs(1-p-(x[0]-i[0]))*abs(1-q-(x[1]-i[1]))*abs(1-r-(x[2]-i[2])); w+=k
                    for n in range(6): o[n]+=k*e[n+1]
        o/=max(w,1e-9); return w>1e-6
    @njit
    def go(g,x0,sg,h,step,nmax):
        P=np.zeros((nmax,7)); x=x0.copy(); a=np.zeros(6); b=np.zeros(6); n=0; since=0.; ds=.25; still=0.
        while n<nmax:
            if not at(g,x,a): break
            v=np.sqrt(a[0]**2+a[1]**2+a[2]**2)
            if n==0 or since>=step-1e-9: P[n,:3]=x; P[n,3]=v; P[n,4:]=a[3:]; n+=1; since=0.
            if v<.01: break
            y=x+sg*.5*ds*a[:3]/v
            if not at(g,y,b): break
            w=np.sqrt(b[0]**2+b[1]**2+b[2]**2)
            if w<.005: break
            x=x+sg*ds*b[:3]/w; since+=ds*h; still+=ds*h/w
            if still>8000.: break      # eight seconds: caught in an eddy
        return P[:n]
    return go
def write(p,out=H,ankle=90.,knee=90.,plate=70.,room=30.,made=None):
    size=0
    for step in STEP*1.2**np.arange(8):          # a coarser step rather than a file over the page's 1 MB
        size=lay(p,out,ankle,knee,plate,room,made,round(float(step),2))
        if size<.97: return check(out)
    sys.exit(f"field.bin stays at {size:.2f} MB")
def lay(p,out,ankle,knee,plate,room,made,step):
    g,z,lo,h=load(p); go=tracer(); R=np.random.default_rng(7); S=[]
    for i,n in((1,130),(2,130)):
        c=np.argwhere(z==i); c=c[c[:,1]==int(np.median(c[:,1]))]; q=np.abs(g[tuple(c.T)][:,2]); k=np.searchsorted(np.cumsum(q)/q.sum(),(np.arange(n)+R.random(n))/n); S+=[(i-1,c[min(t,len(c)-1)]+np.r_[R.random()-.5,0,R.random()-.5]) for t in k]
    X=np.argwhere(g[...,0]>0); m=X*h+lo+.5*h; v=np.linalg.norm(g[tuple(X.T)][:,1:4],axis=1); hol=(m[:,2]>150)&(m[:,2]<245)&(m[:,0]>-60)&(m[:,0]<15)&(v>.05); beh=(m[:,2]>334)&(m[:,2]<425)&(np.abs(m[:,1])>45)&(v>.05)
    for b,n in((hol,60),(beh,30)):
        if b.any(): S+=[(2,X[t].astype(float)) for t in R.choice(np.flatnonzero(b),min(n,int(b.sum())),replace=False)]
    B,L,at=[],[],0
    for f,x in S:
        a=go(g,np.asarray(x,float),-1.,h,step,700); b=go(g,np.asarray(x,float),1.,h,step,700); q=np.r_[a[::-1],b[1:]]
        if len(q)<12: continue
        r=np.zeros(len(q),np.dtype([("p","<i2",3),("v","<u2"),("s","u1",3),("o","u1")])); r["p"]=np.round((q[:,:3]*h+lo+.5*h)/UN); r["v"]=np.clip(q[:,3]*1000,0,65535); r["s"]=np.round(np.clip(q[:,4:7],0,1)*255); B.append(r); L.append([at,len(q),int(f)]); at+=len(q)
    B=np.concatenate(B); B.tofile(out+"/field.bin")
    json.dump(dict(what="Cooling air of the leg, solved, not measured. Nothing here has been built",format=__doc__.split("field.bin, ")[1].strip(),points=at,step_mm=step,unit_mm=UN,room_C=room,surfaces_C=dict(plate=plate,ankle_motor=ankle,knee_motor=knee),mesh_mm=h,made_from=made,lines=L),open(out+"/field.json","w"),separators=(",",":")); return (os.path.getsize(out+"/field.bin")+os.path.getsize(out+"/field.json"))/1e6
def check(d=H):
    J=json.load(open(d+"/field.json")); B=np.fromfile(d+"/field.bin",np.dtype([("p","<i2",3),("v","<u2"),("s","u1",3),("o","u1")])); assert len(B)==J["points"]==sum(l[1] for l in J["lines"]); size=(os.path.getsize(d+"/field.bin")+os.path.getsize(d+"/field.json"))/1e6; e=np.concatenate([np.linalg.norm(np.diff(B["p"][a:a+n]*UN,axis=0),axis=1) for a,n,_ in J["lines"]]); D=[J["surfaces_C"][k]-J["room_C"] for k in("plate","ankle_motor","knee_motor")]; T=J["room_C"]+B["s"]/255@np.array(D); t=[float((J["step_mm"]/np.maximum(B["v"][a:a+n],10)).sum()) for a,n,_ in J["lines"]]
    print(f"{len(J['lines'])} lines, {len(B)} points, {size:.2f} MB; step {e.min():.2f} to {e.max():.2f} mm; speed to {B['v'].max()/1000:.1f} m/s; air {T.min():.0f} to {T.max():.0f} C; time along a line {np.median(t):.2f} s in the middle, {max(t):.1f} at most; x {B['p'][:,0].min()*UN:.0f} to {B['p'][:,0].max()*UN:.0f}, z {B['p'][:,2].min()*UN:.0f} to {B['p'][:,2].max()*UN:.0f}"); assert size<1 and e.max()<=J["step_mm"]*1.05+.06
def warm(full,d=H):
    """the temperatures shown on the solids come from the full run and from nowhere else"""
    F=json.load(open(full)); J=json.load(open(d+"/field.json")); w=F["warmth_after_the_hour"]; k=next(q for q in w if q.endswith(", 1.2")); t=w[k]["after_the_hour_C"]
    J.update(room_C=w[k]["air_in_C"],surfaces_C=dict(plate=t["stage"],ankle_motor=t["ankle_housing"],knee_motor=t["knee_housing"]),parts_C=t,case=dict(wearer_kg=w[k]["kg"],push_Nm_per_kg=1.2,what="after an hour on the level, room 30 C, long trousers, fans at full, middle case; room_C here is the air at the inlet, warmed by the leg under the trousers (assumed)",guard_warmest_C=w[k]["guard_warmest_C"],air_out_C=w[k]["air_out_C"]),solids_of_commit=F.get("solids_of_commit"),air_of_commit=F["air"].get("commit"),air_case=F["air"].get("case"),provisional=F["provisional"]); json.dump(J,open(d+"/field.json","w"),separators=(",",":")); check(d)
if __name__=="__main__":
    a=sys.argv
    if a[1]=="write": write(a[2],*(a[3:4] or [H]),*map(float,a[4:]))
    elif a[1]=="warm": warm(*a[2:])
    else: check(*a[2:])
