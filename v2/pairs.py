"""python v2/pairs.py [-j 6] [-s 50] [module ...]     every pair of pieces in the whole leg whose boxes meet, within a module as well as between modules.
The pairs are dealt out to independent processes in blocks that share pieces. Writes ~/v2/log/pairs.json, or pairs-<module>....json when modules are named, so nobody overwrites another's list. Nothing is excused here: fits, threads and welds are listed like any other overlap.
Verdicts are kept in ~/v2/log/pairs.cache under a hash of both shapes and both places: a second run carries on where the first stopped, and a redrawn piece is tested again by itself.
A pair that was not reached before the clock (-s seconds) is counted and reported, never passed over. Same threshold for everyone: MIN mm3."""
import sys,os,json,time,argparse,hashlib,pickle,collections,fcntl
_h=os.path.dirname(os.path.abspath(__file__)); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=_h]      # v2/socket.py must not stand in for Python's own
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ[k]="1"
import numpy as np, multiprocessing as mp, manifold3d as m3
O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); MIN=.5
def man(V,F):
    for d in(4,3,2):
        U,inv=np.unique(np.round(V,d),axis=0,return_inverse=True); f=inv.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
        try: m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m)
        except Exception: continue
        if q.status()==m3.Error.NoError and q.volume()>0: return q
    return None
def load():
    P=[]; G={}
    for M in sorted("socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()):      # the twelve sections, never whatever else lies in out/
        Z=np.load(f"{O}/{M}.npz")
        for p in json.load(open(f"{_h}/out/{M}.json"))["parts"]:
            k=(M,p["id"])
            if p["id"]+":v" not in Z: print("NO MESH",k); continue
            G[k]=(Z[p["id"]+":v"],Z[p["id"]+":f"])
            for n,t in enumerate(np.array(p["T"]).reshape(-1,3,4)): W=G[k][0]@t[:,:3].T+t[:,3]; P.append((k,n,t,W.min(0),W.max(0)))
    return P,G
C=collections.OrderedDict()      # each process keeps the solids it used last
def work(block):
    if time.time()>END: return len(block),[],[]
    bad=set(); miss=0; done=[]
    def s(i):
        k=P[i][0]
        if k not in C:
            while len(C)>250: C.popitem(last=False)
            C[k]=man(*G[k])
        C.move_to_end(k)
        if C[k] is None: bad.add("/".join(k)); return None
        return C[k].transform(P[i][2])
    for i,j in block:
        if time.time()>END: miss+=1; continue
        a,b=s(i),s(j)
        if a is None or b is None: continue
        v=(a^b).volume()
        done.append((i,j,(round(v,2),round(v/min(a.volume(),b.volume()),4)) if v>MIN else int(v>0 or a.min_gap(b,.3)<.25)))
    return miss,sorted(bad),done
if __name__=="__main__":
    A=argparse.ArgumentParser(); A.add_argument("-j",type=int,default=6); A.add_argument("-s",type=float,default=50); A.add_argument("mod",nargs="*"); a=A.parse_args(); t=time.time(); END=t+a.s
    P,G=load(); lo=np.array([p[3] for p in P]); hi=np.array([p[4] for p in P]); M=[p[0][0] for p in P]; Q=[]
    for i in range(len(P)):
        for j in np.where(((lo[i+1:]-.25<=hi[i])&(hi[i+1:]+.25>=lo[i])).all(1))[0]+i+1:
            if not a.mod or M[i] in a.mod or M[j] in a.mod: Q.append((i,int(j)))
    Q.sort(key=lambda q:(M[q[0]]!=M[q[1]],P[q[0]][0],P[q[1]][0])); Q.sort(key=lambda q:M[q[0]]==M[q[1]])      # between modules first
    h={k:hashlib.md5(v.tobytes()+f.tobytes()).digest() for k,(v,f) in G.items()}; sig=[hashlib.md5(h[p[0]]+np.round(p[2],4).tobytes()).digest() for p in P]; CF=os.path.expanduser("~/v2/log/pairs.cache"); os.makedirs(os.path.dirname(CF),exist_ok=True)
    old=pickle.load(open(CF,"rb")) if os.path.exists(CF) else {}; ALL=Q; Q=[q for q in ALL if sig[q[0]]+sig[q[1]] not in old]
    B=[Q[i:i+40] for i in range(0,len(Q),40)]; print(len(P),"pieces,",len(ALL),"pairs whose boxes meet,",sum(M[i]!=M[j] for i,j in ALL),"between modules;",len(ALL)-len(Q),"verdicts known",flush=True)
    with mp.get_context("fork").Pool(a.j) as pool: R=list(pool.imap_unordered(work,B))
    miss=sum(r[0] for r in R); bad=sorted({b for r in R for b in r[1]})
    for r in R: old.update((sig[i]+sig[j],v) for i,j,v in r[2])
    
    with open(CF+".lock","w") as lk:      # several owners share this file: take in what others found meanwhile, then write
        fcntl.flock(lk,fcntl.LOCK_EX); old={**(pickle.load(open(CF,"rb")) if os.path.exists(CF) else {}),**old}; t_=f"{CF}.{os.getpid()}"
        with open(t_,"wb") as f: pickle.dump(old,f)
        os.replace(t_,CF)
    V=[(i,j,old.get(sig[i]+sig[j])) for i,j in ALL]; H=[(i,j,*v) for i,j,v in V if isinstance(v,tuple)]; near=[(i,j) for i,j,v in V if v==1]; nm=lambda i:"/".join(P[i][0]); K={}
    touch={x for h in H for x in h[:2]}|{x for n in near for x in n}
    for i,j,v,f in H: k=K.setdefault((nm(i),nm(j)),[0,0,0]); k[0]+=1; k[1]=max(k[1],v); k[2]=max(k[2],f)
    L=sorted(([*k,*v] for k,v in K.items()),key=lambda r:-r[3]); loose=[] if a.mod or miss else sorted({nm(i) for i in range(len(P)) if i not in touch})
    json.dump(dict(pieces=len(P),pairs=len(ALL),not_reached=miss,open_meshes=bad,overlaps=L,touch_nothing=loose),open(os.path.expanduser("~/v2/log/pairs"+"".join("-"+m for m in sorted(a.mod))+".json"),"w"),indent=0)
    X=[r for r in L if r[0].split("/")[0]!=r[1].split("/")[0]]; print(f"{time.time()-t:.0f} s; NOT REACHED {miss} pairs; overlapping kinds: {len(X)} between modules, {len(L)-len(X)} within; open meshes {len(bad)}; touch nothing {len(loose)} kinds"); print("NOT JUDGED, mesh not closed:",", ".join(bad) or "none"); [print(f"{r[3]:9.1f} mm3 {r[4]*100:5.1f}% x{r[2]:<4d}{r[0]}  |  {r[1]}") for r in X[:60]]
