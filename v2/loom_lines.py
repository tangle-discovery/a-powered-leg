"""python v2/loom_lines.py     does a cable touch something? Every drawn wire of the loom against every other piece of the leg, solids cut with each other, at rest. Prints "loom/x touches y" for each overlap of more than 0.5 mm3 that no fit in order/*.json allows, and ends with 1.
--all: the loom's plugs, contacts, clips and ties too, not only its wires. It only looks."""
import sys,os,json,glob; _h=os.path.dirname(os.path.abspath(__file__)); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=_h]
import importlib.util,numpy as np
s_=importlib.util.spec_from_file_location("pairs",_h+"/pairs.py"); W=importlib.util.module_from_spec(s_); s_.loader.exec_module(W); P,G=W.load()
MAT={(f[:-5],p["id"]):p["mat"] for f in os.listdir(_h+"/out") if f.endswith(".json") for p in json.load(open(f"{_h}/out/{f}"))["parts"]}
OK={frozenset((q["a"],q["b"])):q.get("max_mm3",0) for f in glob.glob(_h+"/../order/*.json") for d in[json.load(open(f))] if isinstance(d,dict) for q in d.get("fits",[]) if "a" in q and "b" in q}
wire=lambda k:k[0]=="loom" and ("--all" in sys.argv or MAT[k].startswith("cable")); lo=np.array([p[3] for p in P]); hi=np.array([p[4] for p in P]); C={}; bad=[]; n=0
def solid(i):
    k=P[i][0]
    if k not in C: C[k]=W.man(*G[k])
    return C[k] and C[k].transform(P[i][2])
for i in[i for i,p in enumerate(P) if wire(p[0])]:
    for j in np.where(((lo<=hi[i])&(hi>=lo[i])).all(1))[0]:
        if j==i or (wire(P[j][0]) and j<i): continue
        a,b=solid(i),solid(j); x,y=("/".join(P[q][0]) for q in(i,j)); n+=1
        if a is None or b is None: bad.append(f"{x} against {y}: a solid is not closed, not tested"); continue
        v=(a^b).volume(); t=OK.get(frozenset((x,y)),0)
        if v>max(.5,t): bad.append(f"{x} touches {y}: {v:.2f} mm3"+(f", allowed {t}" if t else ""))
print(n,"pairs tested,",len(bad),"touch"); [print(" ",q) for q in sorted(bad)]; sys.exit(bool(bad))
