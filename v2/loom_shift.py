"""python v2/loom_shift.py [ROUNDS]     after the frame, the boards or the covers were drawn anew: the round cables are moved aside where they stand in something solid. Nothing is routed anew.
The committed loom is what v2/loom.py drew on 24 Dec (3740dbd), moved by this script with 600 rounds on 25 Dec; v2/loom.py by itself, run today, searches other ways.
Reads the drawn loom (V2_OUT/loom.npz, v2/out/loom.json), takes each wire's centre line back out of its skin, sets the plugs that sit on the main board to the sockets' places of today (v2/ports-boards.json against v2/loom_ports.json, where they stood when the loom was drawn),
pushes every wire out of the solids and off the other wires, and draws it again with loom.py's own tube. A wire may come out longer or shorter: what changed most is printed. The battery's two leads get a new way (START), one tie sits 4 mm higher on its hose. No piece is added or taken away.
Writes both files back, and v2/loom_ports.json. Then: python v2/meshes.py pack loom, python v2/loom_record.py.
It guides by a grid (LOOM_H mm); what counts is v2/loom_lines.py on the solids afterwards. At rest only: the travel of knee and ankle is not looked at here."""
import sys,os,json,re,ast; _h=os.path.dirname(os.path.abspath(__file__)); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=_h]; sys.path.append(_h); os.environ.setdefault("LOOM_H",".5")
import numpy as np, loom_route as W; from scipy.spatial import cKDTree as KD; from math import pi
ROUNDS=int(sys.argv[1]) if len(sys.argv)>1 else 500; OUT=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); GAP=.2; A3=lambda *p:np.array(p,float); U=lambda v:np.asarray(v,float)/np.linalg.norm(v)
_t=ast.parse(open(_h+"/loom.py").read()); exec(compile(ast.Module([b for b in _t.body if getattr(b,"name","") in("Path","tubemesh")],[]),"loom.py","exec"))
J=json.load(open(_h+"/out/loom.json")); Z=dict(np.load(OUT+"/loom.npz")); PART={p["id"]:p for p in J["parts"]}
def line(V):
    """centre line and thickness of a drawn round wire, or None"""
    for n in(9,12,16,28):
        m,rest=divmod(len(V)-2*(n+1),n)
        if rest==0 and m>1:
            c=V[:m*n].reshape(m,n,3).mean(1); r=np.linalg.norm(V[:m*n].reshape(m,n,3)-c[:,None],axis=2)
            if np.ptp(r)<.02 and np.linalg.norm(c[0]-V[m*n+n])<.02: return c,2*float(r.mean())
SEG={i:l for i,p in PART.items() if p["mat"].startswith("cable") and len(p["T"])==1 for l in[line(Z[i+":v"].astype(float))] if l}
none=[i for i,p in PART.items() if p["mat"].startswith("cable") and i not in SEG and not re.search("_(plug|sock)$",i)]; print(len(SEG),"wires read;",len(none),"not round, left as they are:",none)
# pieces of one wire end to end: joined where their ends meet
C=[[(i,1)] for i in SEG]; tip=lambda s,e:SEG[s[e][0]][0][0 if (s[e][1]>0)!=(e==-1) else -1]
def join():
    for a in range(len(C)):
        for b in range(len(C)):
            if a!=b and abs(SEG[C[a][0][0]][1]-SEG[C[b][0][0]][1])<.02:
                for f in(0,1):
                    q=C[b] if not f else [(i,-s) for i,s in C[b][::-1]]
                    if np.linalg.norm(tip(C[a],-1)-tip(q,0))<.06: C[a]=C[a]+q; del C[b]; return True
while join(): pass
X=[];off=[0];cut=[];rad=[]
for c in C:
    q=[];k=[0]
    for i,s in c: l=SEG[i][0][::s]; q.append(l if not q else l[1:]); k.append(k[-1]+len(l)-1)
    X.append(np.concatenate(q)); off.append(off[-1]+len(X[-1])); cut.append(k); rad.append(SEG[c[0][0]][1]/2)
X=np.concatenate(X); off=np.array(off); nw=len(C); w=np.repeat(np.arange(nw),np.diff(off)); r=np.array(rad)[w]; first=off[:-1]; last=off[1:]-1; seg=np.linalg.norm(np.diff(X,axis=0),axis=1); same=w[1:]==w[:-1]
s_=np.zeros(len(X)); s_[1:]=np.cumsum(np.where(same,seg,0)); from_a=s_-s_[first][w]; from_b=s_[last][w]-s_; tipd=np.minimum(from_a,from_b); X0=X.copy(); print(nw,"wires end to end,",len(X),"points")
# plugs on boards: they go where their sockets went, with their contacts and the ends of their wires
P=lambda f:{p["name"]:np.array(p["at"],float) for p in json.load(open(f))["ports"]}; new=P(_h+"/ports-boards.json"); old=P(_h+"/loom_ports.json"); moved=[]
for n in old:
    if n not in new or not n.startswith(("main_","node_")): continue
    v=new[n]-old[n]
    if np.linalg.norm(v)<.02: continue
    for i in("v6a_plug","v6_plug","v4a_plug","v4_plug","v2a_plug","v2_plug","vp2a_plug"):
        for k,T in enumerate(PART.get(i,dict(T=[]))["T"]):
            t=np.array(T).reshape(3,4); d=t[:,3]-old[n]
            if np.linalg.norm(d)<4.5:
                pin=i[:-5]+"_pin"; hits=0; tips=np.array([[q[3],q[7],q[11]] for q in PART[pin]["T"] if (np.abs((np.array([q[3],q[7],q[11]])-t[:,3])@t[:,:3])<(6.,2.,8.)).all()])
                for q in PART[pin]["T"]:
                    a=np.array(q).reshape(3,4)
                    if (np.abs((a[:,3]-t[:,3])@t[:,:3])<(6.,2.,8.)).all(): q[3]+=v[0]; q[7]+=v[1]; q[11]+=v[2]; hits+=1
                T[3]+=v[0]; T[7]+=v[1]; T[11]+=v[2]; e=0
                for a in np.r_[first,last]:
                    if tips.size and r[a]<.75 and np.linalg.norm(tips-X0[a],axis=1).min()<6. and (np.abs((X0[a]-t[:,3])@t[:,:3])<(6.,3.,8.)).all() and np.linalg.norm((tips-X0[a])@t[:,:2],axis=1).min()<1.1: e+=1; assert e<9; f=from_a if a in first else from_b; m=w==w[a]; X[m]+=v*np.clip(1-(f[m]-5)/30,0,1)[:,None]
                moved.append(n); print("plug",n,i,k,v.round(2).tolist(),hits,"contacts",e,"wire ends")
# two wires whose old way is closed now by the frame and the covers' duct: a new way, every 5 mm a point, searched on 25 Dec with the same field
START={"pack_plus":[[2.0,22.0,283.2],[0.8,21.7,278.3],[-0.7,22.6,273.6],[-1.3,24.7,269.1],[-0.5,27.6,265.0],[2.7,30.0,262.0],[7.1,30.6,259.5],[10.8,28.4,256.9],[13.4,24.4,255.1],[13.6,20.9,251.6],[11.4,19.3,247.5],[7.4,18.8,244.4],[3.1,16.3,243.8],[0.5,12.0,244.2],[0.5,6.9,244.2]],"pack_minus":[[2.0,14.0,283.2],[1.5,14.5,278.2],[1.9,16.3,273.5],[0.4,19.6,269.9],[0.6,23.8,267.2],[3.0,27.6,265.0],[7.4,29.4,263.4],[11.5,29.1,260.5],[14.4,27.7,256.6],[15.0,24.9,252.5],[12.4,22.4,249.1],[8.0,20.6,247.3],[5.1,16.7,246.2],[4.8,12.0,244.4],[4.7,6.9,244.2]]}
for k,c in enumerate(C):
    if c[0][0] in START:
        m=w==k; q=Path(START[c[0][0]]).Q; q=q if np.linalg.norm(q[0]-X[m][0])<np.linalg.norm(q[-1]-X[m][0]) else q[::-1]; assert max(np.linalg.norm(q[0]-X[m][0]),np.linalg.norm(q[-1]-X[m][-1]))<.6,c; l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]; a_=s_[m]-s_[m][0]; t=a_/a_[-1]*l[-1]
        n=np.array([np.interp(t,l,q[:,i]) for i in range(3)]).T; e=X[m]; b=np.clip((np.minimum(a_,a_[-1]-a_)-3)/4,0,1)[:,None]; X[m]=e*(1-b)+n*b; seg=np.linalg.norm(np.diff(X,axis=0),axis=1); s_=np.zeros(len(X)); s_[1:]=np.cumsum(np.where(same,seg,0)); from_a=s_-s_[first][w]; from_b=s_[last][w]-s_; tipd=np.minimum(from_a,from_b)
seg0=np.where(same,seg,0.)
for T in PART["tie_350"]["T"]:      # the tie at z 306 cut the new frame: 4 mm further up along the hose there is room
    if abs(T[11]-305.9)<.3: V=Z["trunk_right:v"].astype(float); m=(len(V)-4*28)//56; c=V[:m*28].reshape(m,28,3).mean(1); k=np.argmin(abs(c[:,2]-310)); t=U(c[k+1]-c[k-1]); t=t*np.sign(t[2]*T[10]); x=A3(T[0],T[4],T[8]); x=U(x-t*(x@t)); T[:]=[round(float(q),6) for q in np.c_[x,np.cross(t,x),t,c[k]].ravel()]
soft=lambda i:PART[i]["mat"].startswith("cable") and not re.search("_(plug|sock)$",i)
own=[]
for i,p in PART.items():
    if soft(i) or re.match("tie_|trunk_|lining_|room_foam|thigh_|release_|.*sleeve|pclip_|.*_pin$|.*_con$",i): continue
    V=Z[i+":v"].astype(float); F=Z[i+":f"]; own+=[("shank",(V@t[:,:3].T+t[:,3])[F]) for t in np.array(p["T"]).reshape(-1,3,4)]
# foam is slit and closes round a wire: it is no obstacle
nei=W.Field(skip=("loom",),drop=lambda m,i:m=="covers" and ("foam" in i or "tape" in i)); mine=W.Field(skip=tuple(f[:-5] for f in os.listdir(_h+"/out")),extra=own)
V=Z["trunk_right:v"].astype(float); m=(len(V)-4*28)//56; assert m*56+112==len(V); HOSE=V[:m*28].reshape(m,28,3).mean(1); HR=np.linalg.norm(V[m*28]-HOSE[0]); HT=KD(HOSE); trunk=np.array([C[k][0][0].startswith(("spine","knee_angle","node_supply")) for k in w])&(X0[:,2]>HOSE[:,2].min())&(X0[:,2]<HOSE[:,2].max())
given=np.array([bool(re.match("thigh_|cell_lead|release_",C[k][0][0])) for k in w]); hold=given|(tipd<np.where(r>.8,3.,2.2)); free=~hold; near=(tipd<np.where(r>.8,5.,4.))|trunk; plugs=tipd<np.where(r>.8,11.,4.3)
i_=np.where(same&~(hold[1:]&hold[:-1]))[0]; mid=np.where(same[1:]&same[:-1]&free[1:-1])[0]+1
ARC=[]; seg00=seg0.copy(); LEN=np.add.reduceat(np.r_[seg0,0],first)
for k in(2,3,5):
    a=np.arange(len(X)-2*k); a=a[w[a]==w[a+2*k]]; m=a+k; b=m+k; h=np.minimum(s_[m]-s_[a],s_[b]-s_[m]); ARC.append((a,m,b,h*h/(2*3.2*2*r[m])))
for t in range(ROUNDS):
    if t==int(ROUNDS*.7): GAP=.08
    D=np.zeros_like(X); d,g,_=nei.dist(X); m=free&~near&(d<r+GAP); D[m]+=(g[m]/np.maximum(np.linalg.norm(g[m],axis=1),.2)[:,None])*np.minimum(r+GAP-d,.6)[m][:,None]
    d2,g,_=mine.dist(X); m2=free&~plugs&(d2<r+.1); D[m2]+=(g[m2]/np.maximum(np.linalg.norm(g[m2],axis=1),.2)[:,None])*np.minimum(r+.1-d2,.5)[m2][:,None]; X+=D*.7
    if t%2==0 or t>=ROUNDS-80: pr=KD(X).query_pairs(2.8,output_type="ndarray"); pr=pr[w[pr[:,0]]!=w[pr[:,1]]]; pr=pr[free[pr].any(1)]
    a,b=pr.T; v=X[a]-X[b]; l=np.linalg.norm(v,axis=1); deep=r[a]+r[b]+(.04 if t<ROUNDS-80 else .09)-l; k=deep>0; a,b,v,l,deep=a[k],b[k],v[k],l[k],deep[k]; v=v/np.maximum(l,.05)[:,None]*np.minimum(deep,.4)[:,None]; E=np.zeros_like(X); c=np.zeros(len(X)); np.add.at(E,a,v*np.where(free[b],.5,1.)[:,None]); np.add.at(E,b,-v*np.where(free[a],.5,1.)[:,None]); np.add.at(c,a,1); np.add.at(c,b,1); X+=(E/np.maximum(c,1)[:,None])*free[:,None]
    q=(X[mid-1]+X[mid+1])/2-X[mid]; X[mid]+=q*(.06 if t<ROUNDS-80 else .3)      # at the end the small zigzags out
    c=HOSE[HT.query(X[trunk])[1]]; v=X[trunk]-c; v[:,2]=0; l=np.linalg.norm(v,axis=1); X[trunk]-=v*(np.maximum(l-(HR-.05-r[trunk]),0)/np.maximum(l,.01))[:,None]      # what runs in the hose stays in it
    for a,m,b,most in ARC:      # no wire tighter than 3.2 times its thickness: what stands out of the allowed arc goes back into it
        q=(X[a]+X[b])/2-X[m]; l=np.linalg.norm(q,axis=1); k=l>most; q=q[k]*((l[k]-most[k])/l[k])[:,None]; E=np.zeros_like(X); c=np.zeros(len(X)); np.add.at(E,m[k],q*.5); np.add.at(E,a[k],-q*.5); np.add.at(E,b[k],-q*.5); np.add.at(c,np.r_[m[k],a[k],b[k]],1); X+=(E/np.maximum(c*(.8 if t<ROUNDS*.7 else .6),1)[:,None])*free[:,None]
    v=np.r_[np.linalg.norm(np.diff(X,axis=0),axis=1)*same,0]; l=np.add.reduceat(v,first); seg0=seg00*np.clip(l/LEN,.98,1.04)[w[:-1]]      # a wire may come out up to 2 in 100 shorter or 4 longer; more slack than the way needs would fold up in a narrow place
    for z in range(6):
        for odd in(0,1):
            e=i_[i_%2==odd]; v=X[e+1]-X[e]; l=np.maximum(np.linalg.norm(v,axis=1),1e-6); fa,fb=free[e],free[e+1]; q=(v*((l-seg0[e])/l)[:,None]); X[e]+=q*np.where(fb,.5,1.)[:,None]*fa[:,None]*.9; X[e+1]-=q*np.where(fa,.5,1.)[:,None]*fb[:,None]*.9
    if t%100==0 or t==ROUNDS-1: print(t,"points in solids",int(m.sum()),"in own plugs",int(m2.sum()),"wire pairs",int(k.sum()),"deepest",round(float((r+0-d)[free&~near].max()),2),"longest move",round(float(np.linalg.norm(X-X0,axis=1).max()),1),flush=True)
for t in range(2):
    q=(X[mid-1]+X[mid+1])/2-X[mid]; X[mid]+=q*.5
L0=np.add.reduceat(np.where(np.r_[same,False],np.r_[seg,0],0),first); L1=np.add.reduceat(np.where(np.r_[same,False],np.r_[np.linalg.norm(np.diff(X,axis=0),axis=1),0],0),first); worst=np.argsort(-abs(L1-L0))[:4]; print("length changed most:",[(C[k][0][0],round(float(L1[k]-L0[k]),1),"of",round(float(L0[k]))) for k in worst])
def tight(Q,d):
    p=Path.__new__(Path).set(Q); return p.rmin()/d
n=0; rows=[]
for k,c in enumerate(C):
    q=X[off[k]:off[k+1]]; q0=X0[off[k]:off[k+1]]; d=2*rad[k]
    if np.linalg.norm(q-q0,axis=1).max()<.02: continue
    rows.append((round(float(tight(q,d)),1),round(float(tight(q0,d)),1),c[0][0]))
    for (i,s),a,b in zip(c,cut[k][:-1],cut[k][1:]):
        p=Path.__new__(Path).set(q[a:b+1][::s]); V,N_,F,vol=tubemesh(p,SEG[i][1]); o=Z[i+":v"].dtype; col=[z for z in Z if z.startswith(i+":")]; assert len(col)==3,col; Z[i+":v"]=V.astype(o); Z[i+":n"]=N_.astype(Z[i+":n"].dtype); Z[i+":f"]=F.astype(Z[i+":f"].dtype); PART[i]["vol_mm3"]=round(float(vol),2); n+=1
print(n,"pieces drawn again; tightest bends now, before (in wire thicknesses):",sorted(rows)[:14])
np.savez(OUT+"/loom.npz.new.npz",**Z); os.replace(OUT+"/loom.npz.new.npz",OUT+"/loom.npz"); json.dump(J,open(_h+"/out/loom.json","w"),ensure_ascii=False,separators=(",",":")); json.dump(json.load(open(_h+"/ports-boards.json")),open(_h+"/loom_ports.json","w")) if "--keep-ports" not in sys.argv else None
