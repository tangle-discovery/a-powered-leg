"""python train/teach.py runs/X.pol runs/lessons.bin N seed [lo hi] : lessons for the walker from trips it loses. Practice people and trips only (the trainer's own random numbers).
Search (CMA) for a correction that saves the trip, then for the smallest one that still does. Written down is only what the person's delayed senses heard and what was done. A trip whose nearest neighbours by those senses did the opposite gets their answer if that saves it too; if not it is left out and counted: nobody could have known in time."""
import sys,os; sys.path.insert(0,'farm/pylib')
import ctypes,numpy as np,cma,time,subprocess,json,threading
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.get("FARM") or subprocess.run("g++ -std=c++20 -O3 -march=native -ffp-contract=off -fno-math-errno -w -shared -fPIC train/search.cpp -o build/teach.so -pthread",shell=True,check=True)
L=ctypes.CDLL(os.path.abspath('farm/teach.so' if os.environ.get('FARM') else 'build/teach.so')); P=lambda a,t:a.ctypes.data_as(ctypes.POINTER(t)); d=ctypes.c_double; f=ctypes.c_float; L.replay.restype=d
pol,out,n,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); lo,hi=(float(sys.argv[5]),float(sys.argv[6])) if len(sys.argv)>6 else (.33,.67); N=56; T=int(os.environ.get('THREADS',5)); NOB,NA,MOST=92,12,125
info=np.zeros((n,4)); t0=time.time(); k=L.prepareMany(pol.encode(),n,d(lo),d(hi),seed,P(info,d),T); print(f'{k} trips ready, {int(info[:k,3].sum())} he saves himself, {time.time()-t0:.0f} s',flush=True)
def tries(i,X,secs=10): X=np.ascontiguousarray(X,dtype=float); y=np.zeros(len(X)); L.some(i,len(X),P(X,d),P(y,d),d(secs)); return y
def trace(i,x):
    o=np.zeros((MOST,NOB),'f4'); a=np.zeros((MOST,NA),'f4'); h=ctypes.c_int(); m=L.trace(i,P(x,d),MOST,P(o,f),P(a,f),ctypes.byref(h)); return o[:m],a[:m],h.value
sol={}; lost=0; seen=0; lock=threading.Lock()
def solve(i):
    global lost,seen
    best=None; bc=1e9
    for run in range(3):
        es=cma.CMAEvolutionStrategy(np.zeros(N),.6,dict(popsize=20,verbose=-9,seed=i*10+run+1,CMA_diagonal=60)); since=0
        for g in range(160):
            X=np.array(es.ask()); y=tries(i,X,4); c=np.where(y<.25,.01*(X**2).sum(1),y+10+.0005*(X**2).sum(1)); es.tell(list(X),list(c)); j=c.argmin()
            if y[j]<.25 and c[j]<bc and tries(i,X[j][None])[0]<.25: bc=c[j]; best=X[j].copy()
            if best is not None: since+=1
            if since>25: break
        if best is not None: break
    with lock:
        seen+=1
        if best is None: lost+=1
        else: sol[i]=best
        if seen%50==0: print(f"{seen} lost trips searched, {lost} not solved, mean size {np.mean([np.abs(x).mean() for x in list(sol.values())]):.2f}, {time.time()-t0:.0f} s",flush=True)
with ThreadPoolExecutor(T) as ex: list(ex.map(solve,[i for i in range(k) if not info[i,3]]))
for i in range(k):
    if info[i,3]: sol[i]=np.zeros(N)
sol=dict(sorted(sol.items())); np.savez_compressed(out+'.npz',info=info[:k],ids=np.array(list(sol)),x=np.array(list(sol.values())))
tr={i:trace(i,x) for i,x in sol.items()}; ids=list(tr); KEY=10      # what was heard 200 ms after the hit: by then he has felt it and must choose
F=np.array([np.r_[tr[i][0][KEY],tr[i][0][KEY-3]] if len(tr[i][0])>KEY else np.zeros(2*NOB) for i in ids]); F=(F-F.mean(0))/(F.std(0)+.1); how=np.array([tr[i][2] for i in ids]); D=((F[:,None]-F[None])**2).sum(2); np.fill_diagonal(D,1e9)
swapped=dropped=0; keep=[]
def check(a):
    i=ids[a]; nb=np.argsort(D[a])[:7]
    if (how[nb]==how[a]).sum()>=3: return i,'as it is',None
    for b in nb:
        if how[b]!=how[a] and tries(i,sol[ids[b]][None])[0]<.25:
            t=trace(i,sol[ids[b]])
            if t[2]!=how[a]: return i,'swapped',t
    return i,'dropped',None
with ThreadPoolExecutor(T) as ex:
    for i,w,t in ex.map(check,range(len(ids))):
        if w=='swapped': tr[i]=t; swapped+=1
        if w=='dropped': dropped+=1
        else: keep.append(i)
O=np.concatenate([tr[i][0] for i in keep]); A=np.concatenate([tr[i][1] for i in keep]); W=np.concatenate([np.full(len(tr[i][0]),1. if sol[i].any() else .5,'f4') for i in keep])
with open(out,'wb') as g: g.write(np.array([len(O),NOB,NA],'i4').tobytes()); g.write(O.astype('f4').tobytes()); g.write(A.astype('f4').tobytes()); g.write(W.tobytes())
r=dict(trips=int(k),by_himself=int(info[:k,3].sum()),solved_by_search=len(sol)-int(info[:k,3].sum()),not_solved=lost,neighbours_answer_taken=swapped,left_out_cannot_be_told_apart=dropped,kept=len(keep),lifted_over=int((how==0).sum()),steps=len(O)); json.dump(r,open(out+'.json','w')); print(r)
