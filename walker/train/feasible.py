"""python train/feasible.py runs/X.pol [n] [lo] [hi] : can mid-swing trips be survived at all in this engine? CMA over open-loop joint targets for 1.3 s, starting one reflex delay after contact. Own seeds, not the held-out trips.
The search knows the whole future; what it finds is possible, what it does not find proves nothing."""
import sys,ctypes,numpy as np,cma,json,time,os,subprocess
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
subprocess.run("g++ -std=c++20 -O3 -march=native -ffp-contract=off -fno-math-errno -w -shared -fPIC train/search.cpp -o build/search.so -pthread",shell=True,check=True)
L=ctypes.CDLL(os.path.abspath("build/search.so")); D=ctypes.POINTER(ctypes.c_double); ptr=lambda a:a.ctypes.data_as(D); L.replay.restype=ctypes.c_double
pol=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 10; lo=float(sys.argv[3]) if len(sys.argv)>3 else .36; hi=float(sys.argv[4]) if len(sys.argv)>4 else .54
info=np.zeros((n,4)); k=L.prepare(pol.encode(),n,ctypes.c_double(lo),ctypes.c_double(hi),4242,ptr(info)); out=[]; N=56
for i in range(k):
    at,mass,st,ok=info[i]; t0=time.time()
    if ok: print(f"{i} at {at:.2f} {mass:.0f} kg: survived without help",flush=True); out.append(dict(i=i,at=at,own=True,saved=True)); continue
    best=99;ev=0
    for run in range(3):
        es=cma.CMAEvolutionStrategy(np.zeros(N),.8,dict(popsize=30,verbose=-9,seed=run+1,CMA_diagonal=40))
        for g in range(110):
            X=np.ascontiguousarray(es.ask()); y=np.zeros(len(X)); L.batch(i,len(X),ptr(X),ptr(y),3); ev+=len(X); c=y+.0005*(X**2).sum(1); es.tell(list(X),list(c)); j=y.argmin()
            if y[j]<best: best=y[j]; bx=X[j].copy()
            if best<.25: break
        if best<.25: break
    out.append(dict(i=i,at=at,own=False,saved=bool(best<.25),x=bx.tolist(),evals=ev)); print(f"{i} at {at:.2f} {mass:.0f} kg strength {st:.2f}: {'SAVED' if best<.25 else f'not found, best stood {20-best:.2f} s'} after {ev} tries, {time.time()-t0:.0f} s",flush=True)
json.dump(out,open("build/feasible.json","w")); print(f"saved {sum(o['saved'] for o in out)} of {len(out)}, {sum(o['own'] for o in out)} without help")
