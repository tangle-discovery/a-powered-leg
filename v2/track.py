"""Lays copper tracks on our own boards: python v2/track.py main|node|power|pack all rip TRIES MINUTES   -> v2/circuits/track_<board>.json   (without "rip": the older way, each net once, no track taken up again)
Reads the netlist and place_<board>.json. Six layers of copper, the main board eight: parts and tracks on both outer faces, two (main four) layers of tracks inside, and two layers of sheets. One sheet is ground. The other is cut into islands
for the supplies (SHEETS; the main board's battery voltage among them); a pin of these nets goes to its sheet by a plated hole beside its pad. finish() cuts the islands and follows each one: a hole that does not reach its net's copper is named in sheet_cut_off and counts as a pin without a way.
Heavy currents first and wide (WIDE), the pack's main current in whole areas (POUR). A leg of a wide net that only feels or steers gets a thin track of its own (THIN). "rip": a net that finds no way crosses others at a price, and those it crosses are laid anew; TRIES run side by side, the best counts. MUST: nets without which the leg does not work.
A net without a way is named in no_way, not hidden. Grid 0.1 mm, search for the cheapest way (Dijkstra). The result hangs on the clock and on chance, so it is kept in the repository and drawn from there; nobody lays it anew by building the solids.
Air between copper: 0.3 to nets above 30 V where the pads leave it, else 0.13 under varnish (IPC-2221, from memory); tracks and gaps of 0.10 only where a leg finds no other way out, and never for nets above 30 V. Nothing here is checked by the program of a board maker."""
import json,sys,os,math,heapq; import numpy as np; from scipy import ndimage as nd; import numba as nb
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import place as PL
g=.1
PAD=dict(qfn48=(.8,.28),qfn32=(.8,.28),so8=(.6,1.5),wson8=(.4,.8),ts8=(.4,1.3),ddf8=(.38,.8),sot5=(.6,1.),sot3=(.8,.9),fet=(.8,1.2),son33=(.4,.8),smb=(1.6,2.4),smbf=(1.6,2.4),sma=(1.6,1.8),sod=(.6,.7),r0402=(.55,.6),c0402=(.55,.6),c0603=(.8,.9),r0805=(.9,1.35),c0805=(.9,1.35),c1206=(1.1,1.7),r1206=(1.1,1.7),c1210=(1.1,2.5),ind4=(1.3,3.6),xtal=(1.2,1.),lga14=(.45,.28),lga10=(.3,.3),radio=(.5,.5),beep=(1.1,1.3),tp5=(1.2,1.2),tp2=(1.2,1.2),ff4=(.5,.8),v2=(1.2,1.),v3=(1.2,1.),v4=(.6,1.),v5=(.6,1.),v6=(.6,1.),vp2=(1.4,1.1),ts30=(.3,1.4),shunt=(1.3,3.3),dome=(4.2,4.2),pad1=(1.8,1.8),ptc=(1.4,3.6),jst10=(.55,1.8),ntc=(.55,1.5),flx=(.5,.9),charge=(1.8,1.8),fuse=(4.8,1.4),link=(1.,1.))
BIG={("fet","5"):(4.6,2.6),("son33","5"):(2.4,2.2),("so8","EP"):(2.4,2.6),("qfn48","EP"):(5.4,5.4),("qfn32","EP"):(3.4,3.4),("sot3","D"):(.8,.9)}
def pads(name):
    N=json.load(open(f"{H}/circuits/{PL.B[name].get('net',name)}.json")); Q=json.load(open(f"{H}/circuits/place_{name}.json"))["parts"]; o=[]
    for p in N["parts"]:
        if p["ref"] not in Q: continue
        k,y,z,t,s=Q[p["ref"]]; pins=PL.PK[k][3]
        for a,f,n in p["pins"]:
            if a not in pins:
                if k not in("charge","radio"): print("  leg without a place:",name,p["ref"],a)
                continue
            u,v=pins[a]; w,h=BIG.get((k,a),PAD[k])
            if k.startswith("qfn") and a!="EP" and abs(v)>abs(u): w,h=h,w
            if k=="lga14" and int(a) in(5,6,7,12,13,14): w,h=h,w
            c,d=((1,0),(0,1),(-1,0),(0,-1))[t//90%4]; U,V=u*c-v*d,u*d+v*c
            if t%180: w,h=h,w
            o.append((p["ref"],a,n or f"free:{p['ref']}.{a}",y+(U if s=="f" else -U),z+V,w,h,0 if s=="f" else 1))
    return N,o
@nb.njit(cache=True)
def way(free,cost,viaok,src,dst,vc):
    L,X,Y=free.shape; D=np.full((L,X,Y),1e9,np.float64); F=np.full((L,X,Y),-1,np.int32); h=[(0.,0)]; h.pop()
    for l in range(L):
        for x in range(X):
            for y in range(Y):
                if src[l,x,y]: D[l,x,y]=0; heapq.heappush(h,(0.,(l*X+x)*Y+y))
    while h:
        d,k=heapq.heappop(h); y=k%Y; q=k//Y; x=q%X; l=q//X
        if d>D[l,x,y]+1e-6: continue
        if dst[l,x,y]: return k,F
        for dx in(-1,0,1):
            for dy in(-1,0,1):
                if dx==0 and dy==0: continue
                a=x+dx; b=y+dy
                if a<0 or b<0 or a>=X or b>=Y or not free[l,a,b]: continue
                e=d+(1.4142 if dx and dy else 1.)*cost[l,a,b]
                if e<D[l,a,b]-1e-6: D[l,a,b]=e; F[l,a,b]=k; heapq.heappush(h,(e,(l*X+a)*Y+b))
        if viaok[x,y]:
            for m in range(L):
                if m!=l and free[m,x,y]:
                    e=d+vc
                    if e<D[m,x,y]-1e-6: D[m,x,y]=e; F[m,x,y]=k; heapq.heappush(h,(e,(m*X+x)*Y+y))
    return -1,F
WIDE={"main":{"VBAT":(1.6,.3),"COIL_A":(1.6,.3),"COIL_P":(1.6,.3),"COIL_B":(1.6,.3),"X12_SW":(.8,.3),"X5_SW":(.8,.3),"GATE_A":(.25,.3),"GATE_B":(.4,.15),"GATE_F":(.4,.3),"U23_LO":(.4,.15),"U23_HO":(.4,.3),"BOOT_B":(.3,.3),"PULL_A":(.2,.3)},"power":{q:(1.6,.3) for q in("CHARGE_IN","CHARGE_F","CHARGE_S","VBAT","CHARGE_M")},"pack":{"FET_IN":(1.,.2),"PACK-":(1.,.2),"BAR":(1.6,.2),"FILL_A":(1.,.3),"FILL_B":(1.,.3),"GATE_OUT":(.5,.2),"GATE_IN":(.5,.2)},"node":{"VBAT":(1.6,.3),"CHARGE_M":(.2,.3)}}
SHEET={"GND","+3V3","+5V","+12V","CELLS-"}|({"VBAT"} if "main" in sys.argv else set())      # the main board's battery voltage has a sheet of its own as well
THIN={"ts8","wson8","r0402","c0402","sod","qfn48","qfn32","ddf8","sot5","sot3"}      # legs of a wide net that only feel or steer: a thin track of their own goes from the wide copper to them
SHEETS={"main":(("GND",),("+3V3","VBAT","+5V","+12V")),"node":(("GND",),("+3V3","+5V")),"power":(("GND",),()),"pack":(("GND",),("CELLS-","+3V3"))}      # the two layers of sheets: the second is cut into islands, the first named takes what the others leave
POUR={"pack":[("CELLS-",(1,),16.95,22.4,-20.,35.6),("PACK-",(1,),22.8,28.8,-10.6,35.6),("FET_IN",(2,),16.95,22.4,-20.,14.),("PACK-",(2,),22.8,28.8,-10.6,35.6),("CELLS-",(2,),16.95,22.4,14.5,35.6)]+[("BAR",(0,),17.3,28.5,16.8-7.2*i-1.3,16.8-7.2*i+1.3) for i in range(4)]}      # whole areas of copper for the main current: net, layers, u0, u1, v0, v1
FREE={"pack":[(28.1,13.1-7.2*i) for i in range(4)]}      # spots under the four input transistors kept clear of those areas, .8 wide: there the thin lead to each gate goes down
RV={"main":.2}.get(sys.argv[1] if len(sys.argv)>1 else "",.25)      # radius of a plated hole with its ring; the main board, fullest of the four, needs the smaller one (0.2 drilled)
NL=int(os.environ.get('LAYERS') or {'main':6}.get(sys.argv[1] if len(sys.argv)>1 else '',4))      # track layers: 0 front, 1 rear, the rest inside; two more hold the sheets
def main(name,every=False,verbose=True,first=(),seed=0,ground=False):
    N,P=pads(name); z0,z1=PL.B[name]["z"]; hw=min(PL.B[name]["half"]); X,Y=int(2*hw/g)+1,int((z1-z0)/g)+1; nets=sorted({p[2] for p in P}); I={n:i+1 for i,n in enumerate(nets)}; O=np.zeros((NL,X,Y),np.int16)
    ij=lambda y,z:(int(round((y+hw)/g)),int(round((z-z0)/g)))
    def box(O,y,z,w,h,l,v):
        a,b=ij(y-w/2,z-h/2); c,d=ij(y+w/2,z+h/2); O[l,max(a,0):c+1,max(b,0):d+1]=v
    for r,a,n,y,z,w,h,l in P: box(O,y,z,w,h,l,I[n])
    edge=np.ones((X,Y),bool); e=int(.4/g); edge[e:-e,e:-e]=False
    for y,z in HOLES[name]:
        a,b=ij(y,z); xx,yy=np.ogrid[:X,:Y]; edge|=(xx-a)**2+(yy-b)**2<(2.6/g)**2
    slot=np.zeros((X,Y),bool)
    yy,zz=np.meshgrid(np.abs(np.arange(X)*g-hw),np.arange(Y)*g+z0,indexing="ij")
    if name=="main": edge|=(yy>26.3+(zz-251.6)*1.2/20.9-.35)|((yy>24.9-.35)&(zz>257.2-.35)&(zz<261.+.35))      # as v2/boards.py cuts the board: narrower at the foot, notches for the tray's arms
    if name=="node": edge|=(yy>25.7-.35)&(zz>462.2-.35)      # upper corners cut off
    if name=="pack": a,b=ij(-16.6,-30.7); c,d=ij(16.6,99.); slot[a:c+1,b:]=True; edge|=nd.binary_dilation(slot,iterations=4)
    hv={n for n in nets if (N["nets"].get(n) or {}).get("V",[0,0])[1]>30}; T=[]; VI=[]; miss=[]; done=0
    def dist(mask): return nd.distance_transform_edt(~mask)*g
    def viamask(i,c,rv=.25):
        o=np.zeros((X,Y),bool)
        for l in range(NL): o|=dist((O[l]!=0)&(O[l]!=i)&(O[l]!=-1))<rv+c
        return ~(o|edge)
    def disk(l,x,y,r,v):
        k=int(math.ceil(r/g)); a0,a1,b0,b1=max(x-k,0),min(x+k+1,X),max(y-k,0),min(y+k+1,Y); xx,yy=np.ogrid[a0:a1,b0:b1]; m=((xx-x)**2+(yy-y)**2)*g*g<=r*r+1e-9; s=O[l,a0:a1,b0:b1]; s[m&(s<=0)]=v
    for n,ls,y0,y1,v0,v1 in POUR.get(name,[]):      # first the plated holes that join a big pad with its areas inside
        for p in P:
            if p[2]!=n or p[5]*p[6]<.9 or not(y0-1<p[3]<y1+1 and v0-1<p[4]<v1+1): continue
            for yy in np.arange(p[3]-p[5]/2+.35,p[3]+p[5]/2-.3,.8):
                for zz in np.arange(p[4]-p[6]/2+.35,p[4]+p[6]/2-.2,.55):
                    x,y=ij(yy,zz)
                    if (n,x,y) not in VI and not edge[x,y]: VI.append((n,x,y)); [disk(l,x,y,.25,I[n]) for l in range(NL)]
    AR=[]
    for n,ls,y0,y1,v0,v1 in POUR.get(name,[]):
        a,b=ij(y0,v0); c,d=ij(y1,v1); m=np.zeros((X,Y),bool); m[a:c+1,b:d+1]=True
        for y_,z_ in FREE.get(name,[]): xx,yy=np.ogrid[:X,:Y]; x_,k_=ij(y_,z_); m&=(xx-x_)**2+(yy-k_)**2>(.8/g)**2
        for l in ls: q=m&~edge&(dist((O[l]!=0)&(O[l]!=I[n]))>=.3); O[l][q&(O[l]==0)]=I[n]; AR.append((n,l,q))
    jobs=[]
    for n in nets:
        q=[p for p in P if p[2]==n]
        if n.startswith("free:") or len(q)<1: continue
        if n in SHEET: jobs.append((0 if n!="GND" else 1,n,q)); continue
        if len(q)<2: continue
        big=n in WIDE[name]
        if big or every: jobs.append((0-WIDE[name][n][0] if big else 2+max(p[3] for p in q)-min(p[3] for p in q)+max(p[4] for p in q)-min(p[4] for p in q),n,q))
    if not every:
        keep={n for _,n,q in jobs if n in WIDE[name]}; refs={p[0] for p in P if p[2] in keep}; jobs=[(a,n,[p for p in q if p[0] in refs] if n in SHEET else q) for a,n,q in jobs]
    if ground: return dict(N=N,Q=json.load(open(f"{H}/circuits/place_{name}.json"))["parts"],O=O,VI=VI,AR=AR,P=P,nets=nets,I=I,edge=edge,hv=hv,ij=ij,box=box,jobs=jobs,X=X,Y=Y,hw=hw,z0=z0)
    rnd=np.random.default_rng(seed); jit={n:rnd.uniform(.7,1.3) if seed else 1. for n in nets}; up={n:i for i,n in enumerate(first)}
    jobs.sort(key=lambda j:(0,-len(first)+up[j[1]]) if j[1] in up and j[1] not in SHEET else (1,j[0]) if j[1] in WIDE[name] else (2,0) if j[1] in SHEET else (3,j[0]*jit[j[1]]))
    again=[]
    def lay(n,q,w,c):
        """joins all pads of a net; returns how many stay alone"""
        i=I[n]; tree=np.zeros((NL,X,Y),bool); p=q[0]; box(tree,p[3],p[4],max(p[5]-.1,.1),max(p[6]-.1,.1),p[7],True); rest=list(q[1:]); alone=[]
        while rest:
            tgt=np.zeros((NL,X,Y),bool)
            for p in rest: box(tgt,p[3],p[4],max(p[5]-.1,.1),max(p[6]-.1,.1),p[7],True)
            got=False
            for wv,cv in((w,c),(w*.6,c),(w*.6,.13),(max(w*.3,.15),.13)):
                if wv<.12: continue
                fr=np.stack([~((dist((O[l]!=0)&(O[l]!=i))<wv/2+cv)|(dist(edge)<wv/2)) for l in range(NL)]); fr|=(tree|tgt)
                k,F=way(fr,np.ones((NL,X,Y)),viamask(i,cv),tree,tgt,12.)
                if k>=0: got=True; break
            if not got: alone+=rest; break
            path=[]
            while k>=0: y=k%Y; v=k//Y; path.append((v//X,v%X,y)); k=F[v//X,v%X,y]
            for a,b in zip(path,path[1:]):
                if a[0]!=b[0]:
                    VI.append((n,a[1],a[2]))
                    for l in range(NL): disk(l,a[1],a[2],.25,i); tree[l,a[1],a[2]]=True
                    if w>1:
                        pass
            pts=[path[0]]
            for a,b,d in zip(path,path[1:],path[2:]):
                if (b[0]-a[0],b[1]-a[1],b[2]-a[2])!=(d[0]-b[0],d[1]-b[1],d[2]-b[2]): pts.append(b)
            pts.append(path[-1])
            for a,b in zip(pts,pts[1:]):
                if a[0]==b[0]: T.append((n,a[0],a[1],a[2],b[1],b[2],wv))
            for l,x,y in path: disk(l,x,y,wv/2,i); tree[l,x,y]=True
            l,x,y=path[0]; hit=[p for p in rest if p[7]==l and abs((x*g-hw)-p[3])<=p[5]/2+.06 and abs((y*g+z0)-p[4])<=p[6]/2+.06] or [min(rest,key=lambda p:abs((x*g-hw)-p[3])+abs((y*g+z0)-p[4])+9*(p[7]!=l))]
            for p in hit: rest.remove(p); box(tree,p[3],p[4],max(p[5]-.1,.1),max(p[6]-.1,.1),p[7],True)
        return alone
    def sheet(n,q):
        """each pad to the sheet inside: a via close by"""
        i=I[n]; bad=[]
        for p in q:
            a,b=ij(p[3],p[4]); k0=int((max(p[5],p[6])/2+4)/g); x0,x1,y0,y1=max(a-k0,0),min(a+k0,X),max(b-k0,0),min(b+k0,Y); W=(slice(x0,x1),slice(y0,y1)); ed=edge[W]; C=O[(slice(None),)+W]; wh=(x1-x0,y1-y0)
            far=lambda m: nd.distance_transform_edt(~m)*g if m.any() else np.full(wh,99.)
            other=[far((C[l]!=0)&(C[l]!=i)) for l in range(NL)]; vm=(np.min(other,axis=0)>=.38)&(far(ed)>=.25)
            full=np.zeros((NL,X,Y),bool); box(full,p[3],p[4],max(p[5]-.1,.1),max(p[6]-.1,.1),p[7],True); tree=full[(slice(None),)+W].copy(); tg=np.zeros((NL,)+wh,bool); tg[p[7]]=vm
            if p[5]*p[6]>4:   # vias in the belly pad
                n0=len(VI)
                for u in(-1,1):
                    for v in(-1,1):
                        x,y=a+int(u*p[5]/4/g),b+int(v*p[6]/4/g)
                        if vm[x-x0,y-y0]: VI.append((n,x,y)); [disk(l,x,y,.25,i) for l in range(NL)]
                if len(VI)>n0: continue
            fr=np.stack([(other[l]>=.23)&(far(ed)>=.1) for l in range(NL)]); fr[[l for l in range(NL) if l!=p[7]]]=False; fr|=tree
            k,F=way(fr,np.ones((NL,)+wh),np.zeros(wh,bool),tree,tg,9.)
            if k<0: bad.append(p); continue
            path=[]
            while k>=0: y=k%wh[1]; v=k//wh[1]; path.append((v//wh[0],v%wh[0]+x0,y+y0)); k=F[v//wh[0],v%wh[0],y]
            VI.append((n,path[0][1],path[0][2])); [disk(l,path[0][1],path[0][2],.25,i) for l in range(NL)]
            for l,x,y in path: disk(l,x,y,.1,i)
            pts=[path[0]]+[b for a,b,d in zip(path,path[1:],path[2:]) if (b[1]-a[1],b[2]-a[2])!=(d[1]-b[1],d[2]-b[2])]+[path[-1]]
            for a_,b_ in zip(pts,pts[1:]):
                if a_!=b_: T.append((n,p[7],a_[1],a_[2],b_[1],b_[2],.2))
        return bad
    for _,n,q in jobs:
        if n in SHEET: a=sheet(n,q)
        else: w,c=WIDE[name].get(n,(.15,.3 if n in hv else .13)); a=lay(n,q,w,c)
        done+=len(q)-len(a); miss+=[(n,p[0],p[1]) for p in a]
    m=lambda x,y:(round(float(x*g-hw),2),round(float(y*g+z0),2)); L={}
    for n,l,a,b,c,d,w in T: L.setdefault(n,[]).append((math.hypot(c-a,d-b)*g,w))
    out=dict(about="made by v2/track.py; y, z in the leg, mm; layer 0 front, 1 rear, 2 and more inside",board=name,all_nets=every,areas=[[n,l,round(float(q.sum())*g*g,1)] for n,l,q in AR],tracks=[[n,l,*m(a,b),*m(c,d),round(w,2)] for n,l,a,b,c,d,w in T],vias=[[n,*m(x,y)] for n,x,y in VI],no_way=miss)
    if verbose: print(name,"pads joined",done,"without a way",len(miss),miss[:20]); print({n:(round(sum(q[0] for q in v),1),"mm, narrowest",round(min(q[1] for q in v),2)) for n,v in L.items() if n in WIDE[name]})
    return out
@nb.njit(cache=True)
def walled(free,viaok,a,b,most):
    """True if everything that can be reached from a ends before it meets b, after no more than `most` points: an end shut in by its neighbours. Spares the long search that could only fail"""
    L,X,Y=free.shape; seen=np.zeros((L,X,Y),np.bool_); st=[(0,0,0)]; st.pop()
    for l in range(L):
        for x in range(X):
            for y in range(Y):
                if a[l,x,y]: seen[l,x,y]=True; st.append((l,x,y))
    n=0
    while st:
        l,x,y=st.pop(); n+=1
        if b[l,x,y] or n>most: return False
        for dx in(-1,0,1):
            for dy in(-1,0,1):
                u=x+dx; v=y+dy
                if u<0 or v<0 or u>=X or v>=Y or seen[l,u,v] or not free[l,u,v]: continue
                seen[l,u,v]=True; st.append((l,u,v))
        if viaok[x,y]:
            for m in range(L):
                if m!=l and free[m,x,y] and not seen[m,x,y]: seen[m,x,y]=True; st.append((m,x,y))
    return True
@nb.njit(cache=True)
def way2(free,cost,viaok,vp,src,dst,vc,aim):
    """as way(), but a plated hole costs more where it stands on somebody's track; aim: straight distance to the nearest target, so that the search goes there first (the way found stays the cheapest)"""
    L,X,Y=free.shape; D=np.full((L,X,Y),1e9,np.float64); F=np.full((L,X,Y),-1,np.int32); h=[(0.,0)]; h.pop()
    for l in range(L):
        for x in range(X):
            for y in range(Y):
                if src[l,x,y]: D[l,x,y]=0; heapq.heappush(h,(aim[x,y],(l*X+x)*Y+y))
    while h:
        d,k=heapq.heappop(h); y=k%Y; q=k//Y; x=q%X; l=q//X
        if d>D[l,x,y]+aim[x,y]+1e-6: continue
        d=D[l,x,y]
        if dst[l,x,y]: return k,F
        for dx in(-1,0,1):
            for dy in(-1,0,1):
                if dx==0 and dy==0: continue
                a=x+dx; b=y+dy
                if a<0 or b<0 or a>=X or b>=Y or not free[l,a,b]: continue
                e=d+(1.4142 if dx and dy else 1.)*cost[l,a,b]
                if e<D[l,a,b]-1e-6: D[l,a,b]=e; F[l,a,b]=k; heapq.heappush(h,(e+aim[a,b],(l*X+a)*Y+b))
        if viaok[x,y]:
            for m in range(L):
                if m!=l and free[m,x,y]:
                    e=d+vc+vp[x,y]
                    if e<D[m,x,y]-1e-6: D[m,x,y]=e; F[m,x,y]=k; heapq.heappush(h,(e+aim[x,y],(m*X+x)*Y+y))
    return -1,F
@nb.njit(cache=True)
def stamp(D,Q,cl,cx,cy,cr,cn,own,hv,pen,R):
    """D: how far each point of the grid is from the EDGE of the nearest foreign track or hole, true to its width; Q: what crossing that one costs. A cell with layer -1 is a hole, it stands in all layers. Nets above 30 V count 0.03 wider"""
    L,X,Y=D.shape
    for k in range(len(cl)):
        n=cn[k]
        if n==own: continue
        e=cr[k]+(.03 if hv[n] else 0.); q=int((R+e)/.1)+1; l0,l1=(0,L) if cl[k]<0 else (cl[k],cl[k]+1); P=pen[n]
        for a in range(max(cx[k]-q,0),min(cx[k]+q+1,X)):
            for b in range(max(cy[k]-q,0),min(cy[k]+q+1,Y)):
                d=.1*math.sqrt((a-cx[k])**2+(b-cy[k])**2)-e
                for l in range(l0,l1):
                    if d<D[l,a,b]: D[l,a,b]=d; Q[l,a,b]=P
@nb.njit(cache=True)
def stamp_pads(D,B_,R):
    """the same for pads: exact rectangles (layer, x, y, half width, half height in cells, further air)"""
    L,X,Y=D.shape
    for k in range(len(B_)):
        l=int(B_[k,0]); x,y,w,h,e=B_[k,1:]
        for a in range(max(int(x-w-R/.1)-1,0),min(int(x+w+R/.1)+2,X)):
            for b in range(max(int(y-h-R/.1)-1,0),min(int(y+h+R/.1)+2,Y)):
                u=max(abs(a-x)-w,0.); v=max(abs(b-y)-h,0.); d=.1*math.sqrt(u*u+v*v)-e
                if d<D[l,a,b]: D[l,a,b]=d
@nb.njit(cache=True)
def clash(D,cl,cx,cy,cr,cn,ci,own,hv,m):
    """which of m laid ways stand nearer than 0.1 to the new one (0.13 where one of the two is above 30 V), edge to edge"""
    o=np.zeros(m,np.bool_)
    for k in range(len(cl)):
        n=cn[k]
        if n==own or o[ci[k]]: continue
        d=D[cl[k],cx[k],cy[k]] if cl[k]>=0 else D[:,cx[k],cy[k]].min()
        if d-cr[k]<(.13 if hv[n] or hv[own] else .1)-.001: o[ci[k]]=True
    return o
def padlist(P,ij_,I,hv,own):
    return np.array([(q[7],*ij_(q[3],q[4]),q[5]/2/g,q[6]/2/g,.03 if q[2] in hv else 0.) for q in P if I[q[2]]!=own],float).reshape(-1,6)
MUST={"main":"VBAT LINE LINE_TX LINE_UP LINE_OUT LINE_IN LINE_RX X12_RT X12_FB X12_BOOT X12_SW X5_RT X5_FB X5_BOOT X5_SW GATE_A COIL_A BRAKE_OK PULL_A GATE_B COIL_B GATE_F Q3_ON Q2_ON U23_LO U23_HO BOOT_B COIL_P COIL_I_RAW COIL_I SEE_A SEE_B CLOSE WD_PULSE BRAKE_B RESET SWCLK SWDIO +12V +5V +3V3 GND +3V3_KNEE +3V3_ANKLE +3V3_LOAD".split(),
 "node":"VBAT +5V +3V3 GND LINE CHARGE_M MINUS_G MINUS_ON CHARGE_ON SEE_IN PUSH PUSH_D".split(),"pack":"FET_IN BAR PACK- CELLS- GATE_OUT GATE_IN ORDER_OUT ORDER_IN FILL_A FILL_B FILL LINE +3V3 GND".split(),"power":[]}
def rip(name,seed=0,seconds=600.,warm=False):
    """every track may be taken up again: a net that finds no way crosses others at a price, those it crosses are laid anew. Nets of MUST count twenty times"""
    import time; end=time.time()+seconds; B=main(name,True,False,(),0,True); O,VI0,P,I,edge,hv,ij,box,X,Y=[B[k] for k in("O","VI","P","I","edge","hv","ij","box","X","Y")]; rnd=np.random.default_rng(seed); must=set(MUST[name]); sq=[(x,y) for x in range(-20,21) for y in range(-20,21)]
    dist=lambda m: nd.distance_transform_edt(~m)*g if m.any() else np.full(m.shape,99.); ED=dist(edge)
    DK={}
    def disk(l,x,y,rr):
        k=round(rr/g,2)
        if k not in DK: DK[k]=np.array([q for q in sq if q[0]**2+q[1]**2<=k*k+1e-9])
        q=DK[k]+(x,y); q=q[(q[:,0]>=0)&(q[:,0]<X)&(q[:,1]>=0)&(q[:,1]<Y)]; return (l*X+q[:,0])*Y+q[:,1]
    for n,x,y in VI0:
        for l in range(NL): O.flat[disk(l,x,y,.25)]=I[n]
    q=[]
    for _,n,ps in B["jobs"]:
        if n in SHEET:
            for a,p in enumerate(ps):
                if p[5]*p[6]>4:
                    oth=np.min([dist((O[l]!=0)&(O[l]!=I[n])) for l in range(NL)],axis=0); a0,b0=ij(p[3],p[4]); c=0
                    for u in(-1,1):
                        for v in(-1,1):
                            x,y=a0+int(u*p[5]/4/g),b0+int(v*p[6]/4/g)
                            if oth[x,y]>=.38 and ED[x,y]>=.25: VI0.append((n,x,y)); c+=1; [O.flat.__setitem__(disk(l,x,y,.25),I[n]) for l in range(NL)]
                    if c: continue
                q.append((n,a))
        else: q.append((n,-1))
    J={n:ps for _,n,ps in B["jobs"]}; KI={p["ref"]:None for p in B["N"]["parts"]}; KI.update({r:v[0] for r,v in B["Q"].items()}); JB={}
    for n in list(J):
        if n in SHEET or WIDE[name].get(n,(0,))[0]<.8: continue
        t=[p for p in J[n] if KI[p[0]] in THIN]; b=[p for p in J[n] if KI[p[0]] not in THIN]
        if t and b:
            JB[n]=(b,t); q.append((n,-2))
            if len(b)<2: q.remove((n,-1))
    def ends(it): n,a=it; return J[n][a:a+1] if a>=0 else JB[n][1] if a==-2 else JB[n][0][1:] if n in JB else J[n][1:]      # the pads that stay alone when this one finds no way
    wt=lambda it:(20 if it[0] in must else 1)*len(ends(it))
    size=lambda n:max(p[3] for p in J[n])-min(p[3] for p in J[n])+max(p[4] for p in J[n])-min(p[4] for p in J[n])
    q.sort(key=lambda it:(.5,0) if it[1]==-2 else (0,-WIDE[name][it[0]][0]) if it[0] in WIDE[name] else (1,0) if it[1]>=0 else (2,size(it[0])*rnd.uniform(.7,1.3))); IT={}; HI=np.zeros((NL,X,Y)); PEN=np.array([0.]+[12. if n in WIDE[name] else 6. if n in must else 4. for n in B["nets"]]); best=None; n_=0; DB={}
    HVN=np.zeros(len(B["nets"])+1,bool); HVN[[I[n] for n in hv]]=True; fl=lambda y,z:((y+B["hw"])/g,(z-B["z0"])/g); ON=np.zeros_like(O)
    def hard(i):
        if i not in DB:      # areas from the grid (a cell of copper reaches .05 past its middle), pads and the holes laid at the start from their exact shapes
            if not DB:
                ON[:]=0
                for n,l,q in B["AR"]: ON[l][q]=I[n]
            DB[i]=np.stack([dist((ON[l]!=0)&(ON[l]!=i))-.05 for l in range(NL)]); stamp_pads(DB[i],padlist(P,fl,I,hv,i),1.3)
            if VI0: k_=len(VI0); stamp(DB[i],np.zeros((NL,X,Y)),np.full(k_,-1,np.int64),np.array([v[1] for v in VI0],np.int64),np.array([v[2] for v in VI0],np.int64),np.full(k_,RV),np.array([I[v[0]] for v in VI0],np.int64),i,HVN,np.zeros(len(HVN)),1.3)
        return DB[i]
    def cells():
        """all laid ways as cells of their middle line, with half width and net"""
        K=list(IT); A=np.concatenate([IT[k]["A"] for k in K]) if K else np.zeros((0,3),np.int64); rr=np.concatenate([IT[k]["r"] for k in K]) if K else np.zeros(0); le=[len(IT[k]["r"]) for k in K]; return K,A[:,0].copy(),A[:,1].copy(),A[:,2].copy(),rr,np.repeat(np.array([I[k[0]] for k in K],np.int64),le),np.repeat(np.arange(len(K)),le)
    def near(i,R):
        D=np.full((NL,X,Y),9.); Q=np.zeros((NL,X,Y)); _,cl,cx,cy,cr,cn,ci=cells(); stamp(D,Q,cl,cx,cy,cr,cn,i,HVN,PEN,R); return D,Q
    def clashes(o,i):
        """the laid ways that the new one touches or comes too near to"""
        K,cl,cx,cy,cr,cn,ci=cells(); D=np.full((NL,X,Y),9.); no=np.zeros(len(HVN),bool); stamp(D,np.zeros((NL,X,Y)),o["A"][:,0].copy(),o["A"][:,1].copy(),o["A"][:,2].copy(),o["r"],np.full(len(o["r"]),i,np.int64),0,no,PEN,1.2); return [K[k] for k in np.nonzero(clash(D,cl,cx,cy,cr,cn,ci,i,HVN,len(K)))[0]],D
    def lay(it,soft):
        n,a=it; i=I[n]; H=hard(i); wide=n in WIDE[name]; w,c=(.2,.13) if a==-2 else (WIDE[name].get(n,(.2,.13)) if n in WIDE[name] and min(J[n][a][5:7])>.7 else (.2,.13)) if a>=0 else WIDE[name].get(n,(.15,.3 if n in hv else .13)); wide=wide and w>.25
        if a>=0: rest=[J[n][a]]; src=rest[0]
        elif a==-2: rest=list(JB[n][1]); src=JB[n][0][0]
        elif n in JB: rest=list(JB[n][0][1:]); src=JB[n][0][0]
        else: rest=list(J[n][1:]); src=J[n][0]
        tree=np.zeros((NL,X,Y),bool); box(tree,src[3],src[4],max(src[5]-.1,.1),max(src[6]-.1,.1),src[7],True); C=[]; V=[]; S=[]
        if a==-2: [box(tree,p[3],p[4],max(p[5]-.1,.1),max(p[6]-.1,.1),p[7],True) for p in JB[n][0]]
        DT,PP=near(i,max(w/2+c,RV+c)+.1); hm=H.min(0); dm=DT.min(0)
        while rest:
            got=False
            for wv,cv in(((w,c),(w*.6,c),(w*.6,.13),(max(w*.3,.15),.13))+(((.1,.1),) if w<.8 and n not in hv else ()) if wide else ((w,c),(w,.13),(.1,.1))[:2 if n in hv else 3]):
                if wv<.1: continue
                tgt=np.zeros((NL,X,Y),bool); vo=(hm>=RV+cv)&(ED>=.25); vb=dm<RV+cv
                if a>=0: tgt[[l for l in range(NL) if l!=src[7]]]=vo
                else:
                    for p in rest: box(tgt,p[3],p[4],max(p[5]-.1,.1),max(p[6]-.1,.1),p[7],True)
                fr=(H>=wv/2+cv)&(ED>=wv/2); bad=DT<wv/2+cv
                if a>=0: fr[[l for l in range(NL) if l!=src[7]]]=False; fr|=tgt
                if not soft: fr&=~bad; vo=vo&~vb
                fr|=tree|(tgt if a<0 else False)
                if walled(fr,vo,tgt,tree,4000) or walled(fr,vo,tree,tgt,4000): continue
                k,F=way2(fr,1+bad*(PP+HI),vo,vb*(12.+3*PP.max(0)+HI.max(0)),tree,tgt,12. if a<0 else 1.,nd.distance_transform_edt(~tgt.any(0))*.9999)
                if k>=0: got=True; break
            if not got: return None
            path=[]
            while k>=0: y=k%Y; v=k//Y; path.append((v//X,v%X,y)); k=F[v//X,v%X,y]
            for e,b in zip(path,path[1:]):
                if e[0]!=b[0]: V.append(e[1:]); tree[:,e[1],e[2]]=True
            for l,x,y in path: C.append((l,x,y,wv)); tree[l,x,y]=True
            pts=[path[0]]+[b for e,b,d in zip(path,path[1:],path[2:]) if (b[0]-e[0],b[1]-e[1],b[2]-e[2])!=(d[0]-b[0],d[1]-b[1],d[2]-b[2])]+[path[-1]]
            S+=[(n,e[0],e[1],e[2],b[1],b[2],wv) for e,b in zip(pts,pts[1:]) if e[0]==b[0] and e!=b]
            if a>=0: break
            l,x,y=path[0]; hit=[p for p in rest if p[7]==l and abs((x*g-B["hw"])-p[3])<=p[5]/2+.06 and abs((y*g+B["z0"])-p[4])<=p[6]/2+.06] or [min(rest,key=lambda p:abs((x*g-B["hw"])-p[3])+abs((y*g+B["z0"])-p[4])+9*(p[7]!=l))]
            for p in hit: rest.remove(p); box(tree,p[3],p[4],max(p[5]-.1,.1),max(p[6]-.1,.1),p[7],True)
        A=np.array(sorted({(l,x,y,round(ww/2,3)) for l,x,y,ww in C}|{(-1,x,y,RV) for x,y in V}),float); return dict(A=A[:,:3].astype(np.int64),r=A[:,3].copy(),S=S,V=V,c=c)
    at_=0; P0=PEN.copy()
    if warm:      # begins from the finished tracks of an earlier run: each way is given back to the pins it joins, and only what is open is searched
        old=json.load(open(f"{H}/circuits/track_{name}.json")); tr=[[t[0],int(t[1]),*ij(t[2],t[3]),*ij(t[4],t[5]),t[6]] for t in old["tracks"]]; have=set(VI0); vi=[v for v in ((n,*ij(y,z)) for n,y,z in old["vias"]) if v not in have]; cut_={tuple(k) for k in old.get("sheet_cut_off",[])}; miss={tuple(k) for k in old["no_way"]}-cut_
        while tr and old.get("sheets") and tr[-1][0] in SHEET: tr.pop()      # the last ones join holes to their sheet: laid anew by finish()
        def item(n,S,V):
            C=[(l,int(round(a+(c-a)*t/k)),int(round(b+(d-b)*t/k)),w) for _,l,a,b,c,d,w in S for k in [max(abs(c-a),abs(d-b),1)] for t in range(k+1)]
            A=np.array(sorted({(l,x,y,round(w/2,3)) for l,x,y,w in C}|{(-1,x,y,RV) for x,y in V}),float); return dict(A=A[:,:3].astype(np.int64),r=A[:,3].copy(),S=[tuple(t) for t in S],V=list(V),c=.1)
        inpad=lambda x,y,p,o=.08:abs(x*g-B["hw"]-p[3])<=p[5]/2+o and abs(y*g+B["z0"]-p[4])<=p[6]/2+o
        for it in list(q):
            n,a=it; S=[t for t in tr if t[0]==n]; V=[v[1:] for v in vi if v[0]==n]
            if any((n,k[0],k[1]) in miss for k in ends(it)) and a!=-1: continue
            if a==-1 and any((n,k[0],k[1]) in miss for k in ends(it)): continue
            if n in JB: z={(t[2+u],t[3+u]) for t in S for u in(0,2)}; S=[t for t in S if (t[6]<=.2)==(a==-2)]; e={(t[2+u],t[3+u]) for t in S for u in(0,2)}; V=[v for v in V if v in e or v not in z]
            elif a>=0:
                p=J[n][a]; use=[]; pts={v for v in V if inpad(*v,p)}; grow=True
                while grow:
                    grow=False
                    for t in S:
                        if t in use or t[1]!=p[7]: continue
                        k=max(abs(t[4]-t[2]),abs(t[5]-t[3]),1); c={(int(round(t[2]+(t[4]-t[2])*u/k)),int(round(t[3]+(t[5]-t[3])*u/k))) for u in range(k+1)}
                        if c&pts or any(inpad(*z,p,0.) for z in c): use.append(t); pts|=c; grow=True
                S=use; V=[v for v in V if v in pts]
                if not V: continue
            if not S and not V: continue
            o=item(n,S,V); l,x,y=o["A"].T; D=hard(I[n])
            if (np.where(l>=0,D[l,x,y],D[:,x,y].min(0))-o["r"]<.09).any(): print(name,seed,"too near to a pad or an area, laid anew:",it); continue
            IT[it]=o
        q=[k for k in q if k not in IT]; bad_={k for it in list(IT) for k in clashes(IT[it],I[it[0]])[0]}; print(name,seed,"taken over",len(IT),"to be laid",q[:20],"too near to each other",sorted(bad_)[:6],flush=True)
        PEN[:]=P0*rnd.uniform(.7,1.6,len(P0)); rnd.shuffle(q); q=[(str(n),int(a)) for n,a in q]; best=(sum(wt(k) for k in q),dict(IT),set(q))
    while q and time.time()<end:
        if n_-at_>max(150,3*len(IT)//2) and best:      # stuck: back to the best state so far, prices nearly as at the start, its open nets in another order
            IT.clear(); IT.update(best[1]); q=[k for k in best[2] if k not in NOWAY.get(name,())]; rnd.shuffle(q); PEN[:]=P0*rnd.uniform(.7,1.6,len(P0)); HI*=.3; at_=n_
        n_+=1; it=q.pop(0); o=lay(it,True)
        if o is None: NOWAY.setdefault(name,set()).add(it); continue
        hit,d=clashes(o,I[it[0]])
        for k in hit: PEN[I[k[0]]]+=0 if k[1]>=0 else 3.
        for k in hit:
            v=IT.pop(k); l,x,y=v["A"].T; e=np.where(l>=0,d[l,x,y],d[:,x,y].min(0))-v["r"]<.13
            for a_,b_,c_ in v["A"][e]: HI[(slice(None) if a_<0 else a_),max(b_-1,0):b_+2,max(c_-1,0):c_+2]+=1.5
        IT[it]=o; q+=hit; lost=set(q)|NOWAY.get(name,set()); sc=sum(wt(k) for k in lost)
        if best is None or sc<best[0]: best=(sc,dict(IT),set(lost)); at_=n_
        if n_%50==0: print(name,seed,"laid",n_,"open now",len(q),"weight",sc,"best",best[0],"never a way:",sorted(NOWAY.get(name,())),flush=True)
    IT.clear(); IT.update(best[1]); lost=[]
    for it in sorted(best[2],key=lambda k:-wt(k)):
        o=lay(it,False)
        if o is None or clashes(o,I[it[0]])[0]: lost.append(it)
        else: IT[it]=o
    m=lambda x,y:(round(float(x*g-B["hw"]),2),round(float(y*g+B["z0"]),2))
    return dict(about="made by v2/track.py; y, z in the leg, mm; layer 0 front, 1 rear, 2 and more inside",board=name,all_nets=True,areas=[[n,l,round(float(k.sum())*g*g,1)] for n,l,k in B["AR"]],tracks=[list(t) for t in dict.fromkeys((n,int(l),*m(a,b),*m(c,d),round(w,2)) for o in IT.values() for n,l,a,b,c,d,w in o["S"])],vias=[list(v) for v in dict.fromkeys([(n,*m(x,y)) for n,x,y in VI0]+[(it[0],*m(x,y)) for it,o in IT.items() for x,y in o["V"]])],
        no_way=[(k[0],p[0],p[1]) for k in lost for p in ends(k)],open_nets=[[n,"must" if n in must else ""] for n,a in lost])
def finish(name,o):
    """more plated holes where a wide pad goes down to its sheet, then the two layers of sheets: cuts the second into islands and tells which plated hole does not reach its net's copper there"""
    B=main(name,True,False,(),0,True); X,Y,edge,ij,I=[B[k] for k in("X","Y","edge","ij","I")]; xx,yy=np.ogrid[:X,:Y]
    def disk(M,x,y,r): M[(xx-x)**2+(yy-y)**2<=(r/g)**2+1e-9]=True
    def far(M): return nd.distance_transform_edt(~M)*g if M.any() else np.full((X,Y),99.)
    cop=np.zeros((NL,X,Y),np.int16); cop[:]=B["O"]
    for q in o["tracks"]: q[1]=int(q[1])
    for n,l,a,b,c,d,w in o["tracks"]:
        (x0,y0),(x1,y1)=ij(a,b),ij(c,d); k=max(abs(x1-x0),abs(y1-y0),1)
        for t in range(k+1): m=(xx-(x0+(x1-x0)*t/k))**2+(yy-(y0+(y1-y0)*t/k))**2<=(w/2/g)**2+1e-9; cop[l][m]=I[n]
    V=[(n,*ij(y,z)) for n,y,z in o["vias"]]
    for n,x,y in V:
        m=(xx-x)**2+(yy-y)**2<=(RV/g)**2+1e-9; cop[:,m]=I[n]
    more=0; EDG=far(edge); hv=B["hv"]; HVN=np.zeros(len(B["nets"])+1,bool); HVN[[I[n] for n in hv]]=True; fl=lambda y,z:((y+B["hw"])/g,(z-B["z0"])/g); LC=[]
    for n,l,a,b,c,d,w in o["tracks"]:
        (x0,y0),(x1,y1)=ij(a,b),ij(c,d); k=max(abs(x1-x0),abs(y1-y0),1); LC+=[(l,round(x0+(x1-x0)*t/k),round(y0+(y1-y0)*t/k),w/2,I[n]) for t in range(k+1)]
    def air(n):
        """how far each point stands from the edge of the nearest foreign copper, layer by layer"""
        A=np.array(LC+[(-1,x,y,RV,I[m]) for m,x,y in V],float); D=np.stack([far(np.any([q for m,k,q in B["AR"] if k==l and m!=n] or [np.zeros((X,Y),bool)],axis=0))-.05 for l in range(NL)]); stamp_pads(D,padlist(B["P"],fl,I,hv,I[n]),1.3); stamp(D,np.zeros((NL,X,Y)),*[A[:,k].astype(np.int64) for k in(0,1,2)],A[:,3].copy(),A[:,4].astype(np.int64),I[n],HVN,np.zeros(len(HVN)),1.); return D
    for n in WIDE[name]:
        if n not in SHEET: continue
        foreign=air(n).min(0)
        for p in [q for q in B["P"] if q[2]==n and min(q[5:7])>.7]:
            a,b=ij(p[3],p[4]); own=[v for v in V if v[0]==n and math.hypot(v[1]-a,v[2]-b)*g<max(p[5:7])/2+1.2]; c=[]
            lab,_=nd.label(cop[p[7]]==I[n]); L0=lab[a,b]
            for x,y in zip(*np.nonzero((lab==L0)&(foreign>=RV+.13)&(EDG>=.25)&(((xx-a)**2+(yy-b)**2)*g*g<(max(p[5:7])/2+1.2)**2))): c.append(((x-a)**2+(y-b)**2,x,y))
            for _,x,y in sorted(c):
                if len(own)>=4: break
                if all(math.hypot(x-v[1],y-v[2])*g>=.6 for v in V): v=(n,int(x),int(y)); V.append(v); own.append(v); more+=1; m=(xx-x)**2+(yy-y)**2<=(RV/g)**2+1e-9; cop[:,m]=I[n]
    joined=[]; m_=lambda x,y:(round(float(x*g-B["hw"]),2),round(float(y*g+B["z0"]),2)); out=[]; bad=[]; pin=lambda n,x,y:min((q for q in B["P"] if q[2]==n),key=lambda q:math.hypot(ij(q[3],q[4])[0]-x,ij(q[3],q[4])[1]-y))[:2]
    allv={}
    for n,x,y in V: allv.setdefault(n,[]).append((x,y))
    def holes(skip):
        M=np.zeros((X,Y),bool)
        for n,l in allv.items():
            if n!=skip:
                for x,y in l: M[x,y]=True
        return far(M)-RV      # from the rim of the nearest foreign hole
    def cut(li,nets,turn):
        """one way to cut a layer of sheets: islands grown from another first hole and with another order each turn"""
        rn=np.random.default_rng(turn); bad=[]; out=[]
        TREE={}
        for n in (list(nets[1:]) if not turn else [str(q) for q in rn.permutation(nets[1:])]):
            pts=sorted(set(allv.get(n,[])))
            if not pts: continue
            if turn: pts=[pts[k] for k in rn.permutation(len(pts))]
            D=holes(n)
            for t in TREE.values(): D=np.minimum(D,far(t))
            T_=np.zeros((X,Y),bool); core=np.zeros((1,X,Y),bool); core[0][pts[0]]=True; disk(T_,*pts[0],.3); rest=pts[1:]
            while rest:
                got=False; tg=np.zeros((1,X,Y),bool)
                for q in rest: tg[0][q]=True
                for w in((1.6,1.,.6,.3) if turn%3==0 or n in WIDE[name] else (.8,.4,.3) if turn%3==1 else (.3,)):      # a heavy supply keeps its width; what that cuts off gets a track below
                    fr=((D>=w/2+.2)&(EDG>=w/2))[None]|core|tg; k,F=way(fr,np.ones((1,X,Y)),np.zeros((X,Y),bool),core,tg,9.)
                    if k>=0: got=True; break
                if not got: bad+=[(n,*q) for q in rest]; break
                e=(k//Y,k%Y)
                while k>=0: x,y=k//Y,k%Y; core[0][x,y]=True; disk(T_,x,y,w/2); k=F[0,x,y]
                rest.remove((int(e[0]),int(e[1])))
            TREE[n]=T_
        n=nets[0]; tk=holes(n)
        for t in TREE.values(): tk=np.minimum(tk,far(t))
        fr=nd.binary_opening((tk>=.2)&~edge,iterations=1)
        for x,y in allv.get(n,[]): disk(fr,x,y,RV)
        lab,_=nd.label(fr); c={}
        for x,y in allv.get(n,[]): c.setdefault(lab[x,y],[]).append((x,y))
        if c:
            b=max(c,key=lambda k:len(c[k])); bad+=[(n,*q) for k,l in c.items() if k!=b for q in l]; out.append([li,n,round(float((lab==b).sum())*g*g,1),len(allv[n])])
        for q,t in TREE.items(): out.append([li,q,round(float(t.sum())*g*g,1),len(allv[q])])
        return bad,out
    for li,nets in enumerate(SHEETS[name]):
        if not nets: continue
        L=[]
        for t in range(24 if len(nets)>1 else 1):
            L.append(cut(li,nets,t))
            if not L[-1][0]: break
        b_,o_=min(L,key=lambda q:len(q[0])); out+=o_; left=[tuple(map(int,q[1:]))+(q[0],) for q in b_]; again=True
        while again and left:      # a hole cut off from its island gets a track of its own to one that is not
            again=False
            for x,y,n in list(left):
                good=[q for q in allv[n] if (*q,n) not in left]; dst=np.zeros((NL,X,Y),bool); src=np.zeros((NL,X,Y),bool); src[:,x,y]=True
                for q in good: dst[:,q[0],q[1]]=True
                D=air(n)
                for w in(.4,.3,.2,.15):
                    fr=((D>=w/2+.13)|(cop==I[n])&(D>=w/2+.1))&(EDG>=w/2)[None]; k,F=way(fr,np.ones((NL,X,Y)),np.zeros((X,Y),bool),src,dst,9.)
                    if k>=0: break
                if k<0: continue
                path=[]
                while k>=0: b=k%Y; v=k//Y; path.append((v//X,v%X,b)); k=F[v//X,v%X,b]
                pts=[path[0]]+[b for a,b,d in zip(path,path[1:],path[2:]) if (b[1]-a[1],b[2]-a[2])!=(d[1]-b[1],d[2]-b[2])]+[path[-1]]
                for a,b in zip(pts,pts[1:]): o["tracks"].append([n,int(a[0]),*m_(a[1],a[2]),*m_(b[1],b[2]),w])
                for l,a,b in path: cop[l][(xx-a)**2+(yy-b)**2<=(w/2/g)**2+1e-9]=I[n]; LC.append((l,a,b,w/2,I[n]))
                left.remove((x,y,n)); again=True; joined.append(n)
        bad+=[(n,*pin(n,x,y)) for x,y,n in left]
    m=lambda x,y:(round(float(x*g-B["hw"]),2),round(float(y*g+B["z0"]),2)); bad=sorted(set(bad)); o["vias"]=[[n,*m(x,y)] for n,x,y in V]; o["sheets"]=out; o["sheet_cut_off"]=[list(q) for q in bad]; have=[list(q) for q in o["no_way"]]; o["no_way"]=have+[list(q) for q in bad if list(q) not in have]
    o["via_mm"]=2*RV; print(name,"more plated holes",more,"holes joined to their island by a track",len(joined),"sheets (layer, net, mm2, holes)",out,"cut off there",o["sheet_cut_off"]); return o
def copper(name,o=None,least=.085):
    """looks at finished tracks afresh, on their exact shapes and without the search's grid: (what stands nearer than `least` to copper of another net, pins that hang on no copper of their net though nobody says so, the smallest gap)"""
    from shapely.geometry import LineString,Point,box as rect; from shapely.ops import unary_union; from shapely.strtree import STRtree; global NL
    NL={"main":6}.get(name,4); o=o or json.load(open(f"{H}/circuits/track_{name}.json")); N,P=pads(name); rv=o.get("via_mm",.5)/2; G=[]; own_sheet={n for q in SHEETS[name] for n in q}      # by the board looked at, not by the one named in the call
    for n,l,a,b,c,d,w in o["tracks"]: G.append((n,int(l),LineString([(a,b),(c,d)]).buffer(w/2),f"track at {a}, {b}",None))
    for k,(n,y,z) in enumerate(o["vias"]): G+=[(n,l,Point(y,z).buffer(rv),f"hole at {y}, {z}",("v",k)) for l in range(NL)]
    for q in P: G.append((q[2],q[7],rect(q[3]-q[5]/2,q[4]-q[6]/2,q[3]+q[5]/2,q[4]+q[6]/2),f"{q[0]} pin {q[1]}",("p",q[0],q[1])))
    if name in POUR:
        B=main(name,True,False,(),0,True); hw,z0=B["hw"],B["z0"]
        for n,l,q in B["AR"]:
            R=[]
            for x in range(q.shape[0]):
                e=np.flatnonzero(np.diff(np.r_[0,q[x].astype(np.int8),0])); R+=[rect((x-.5)*g-hw,(u-.5)*g+z0,(x+.5)*g-hw,(v-.5)*g+z0) for u,v in zip(e[::2],e[1::2])]
            G.append((n,l,unary_union(R),"area",None))
    T=STRtree([q[2] for q in G]); up=list(range(len(G))); bad=[]; low=9.
    def root(k):
        while up[k]!=k: up[k]=up[up[k]]; k=up[k]
        return k
    first={}
    for i,q in enumerate(G):
        if q[4] and q[4][0]=="v":
            k=("sheet",q[0]) if q[0] in own_sheet else q[4]; up[root(i)]=root(first.setdefault(k,i))
        for j in T.query(q[2].buffer(.14)):
            r=G[j]
            if j<=i or r[1]!=q[1]: continue
            if r[0]==q[0]:
                if q[2].distance(r[2])<1e-6: up[root(i)]=root(j)
            else:
                d=q[2].distance(r[2]); low=min(low,d)
                if d<least: bad.append((round(d,3),q[0],q[3],r[0],r[3],q[1]))
    say={tuple(q) for q in o["no_way"]}; J={}; loose=[]
    for i,q in enumerate(G):
        if q[4] and q[4][0]=="p" and not q[0].startswith("free:"): J.setdefault(q[0],[]).append((root(i),q[4][1:]))
    for n,l in J.items():
        c=[k for k,_ in l]; b=max(set(c),key=c.count); loose+=[(n,*w) for k,w in l if k!=b and (n,*w) not in say and not any(q[0]==n for q in say)]
    return sorted(bad),loose,round(low,3)
NOWAY={}
HOLES={"pack":[(-26.6,-35.9),(26.6,-35.9),(-26.8,22.6),(26.9,-15.)],"main":[(-23.7,263.4),(23.7,263.4),(-23.6,254.6),(23.6,254.6)],"power":[(-15.2,441.6),(26.2,441.8),(-18.9,461.3),(19.4,461.3),(-23,454),(23,454)],"node":[(-15.2,441.6),(26.2,441.8),(-18.9,461.3),(19.4,461.3)]}
def one(a):
    """lays all tracks again and again: nets that found no way come first the next time"""
    name,every,seed,turns=a; best=None; first=[]
    for t in range(turns):
        o=main(name,every,False,first,seed); k=len(o["no_way"])
        if best is None or k<len(best["no_way"]): best=o
        if not k: break
        first=list(dict.fromkeys([q[0] for q in o["no_way"] if q[0] not in SHEET]+first))[:25]
    return best
if __name__=="__main__" and "check" in sys.argv:
    for b in sys.argv[2:] if sys.argv[1]=="check" else [sys.argv[1]]:
        if os.path.exists(f"{H}/circuits/track_{b}.json"): bad,loose,low=copper(b); print(b,"copper of two nets nearer than 0.085:",len(bad),"touching:",sum(q[0]<=0 for q in bad),"pins on no copper of their net, unsaid:",len(loose),loose[:9],"smallest gap",low); [print("  ",*q) for q in bad[:20]]
elif __name__=="__main__":
    name=sys.argv[1]; every="all" in sys.argv; n=[int(q) for q in sys.argv[2:] if q.isdigit()]+[1,1]; k,turns=n[0],n[1] if len(n)>3 else 1
    if "rip" in sys.argv:
        from multiprocessing import Pool
        with Pool(k) as q: L=q.starmap(rip,[(name,i,60.*turns,"warm" in sys.argv) for i in range(k)])
    elif k==1: L=[one((name,every,0,turns))]
    else:
        from multiprocessing import Pool
        with Pool(k) as q: L=q.map(one,[(name,every,i,turns) for i in range(k)])
    o=min(L,key=lambda o:(sum(q[1]=="must" for q in o.get("open_nets",[])),len(o["no_way"]))); print(name,"pieces",len(o["tracks"]),"plated holes",len(o["vias"]),"without a way",len(o["no_way"]),o["no_way"][:30],"of",sorted(len(q["no_way"]) for q in L)); W={}
    for n_,l,a,b,c,d,w in o["tracks"]:
        if n_ in WIDE[name]: q=W.setdefault(n_,[0,9.]); q[0]=round(q[0]+math.hypot(c-a,d-b),1); q[1]=min(q[1],w)
    o=finish(name,o); print(name,"without a way in all",len(o["no_way"])); o["wide"]={n_:dict(mm=q[0],narrowest=q[1]) for n_,q in W.items()}; print(o["wide"]); json.dump(o,open(f"{H}/circuits/track_{name}.json","w"),default=float)
