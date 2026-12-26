"""python order/changed.py OLD NEW NAME: what is different between two frozen folders of order/farm.sh (order/, v2/out/, mesh/): kinds by shape, place, number or material, and steps by their record. Says it, judges nothing."""
import sys,json,glob,os,hashlib,collections,io,zipfile
import numpy as np
def read(d):
    K={}; S={}; O={}
    for f in glob.glob(d+"/v2/out/*.json"):
        M=os.path.basename(f)[:-5]; J=json.load(open(f))
        if not isinstance(J,dict) or not isinstance(J.get("parts"),list) or not os.path.exists(f"{d}/mesh/{M}.npz"): continue
        Z=np.load(f"{d}/mesh/{M}.npz")
        for p in J["parts"]:
            i=p["id"]; V=Z[f"{i}:v"] if f"{i}:v" in Z else np.zeros((0,3)); V=np.round(V/1000. if V.dtype.kind=="i" else V.astype(float),3)+0.; h=hashlib.md5(V.tobytes()+(Z[f"{i}:f"].astype(np.int32).tobytes() if len(V) else b"")).hexdigest(); K[f"{M}/{i}"]=dict(shape=h,place=np.round(np.array(p["T"],float),4).tolist(),material=p.get("mat"),group=p.get("group"))
    for f in glob.glob(d+"/order/*.json"):
        M=os.path.basename(f)[:-5]; J=json.load(open(f))
        if not isinstance(J,dict): continue
        for n,t in enumerate(J.get("steps") or []): S[f"{M}: {t.get('id') or t.get('do') or n}"]=t
        for k,v in J.items():
            if k not in("steps","kinds"): O[f"{M}: {k}"]=v
        for k,v in (J.get("kinds") or {}).items() if isinstance(J.get("kinds"),dict) else (): O[f"{M}: row of {k}"]=v
    G={"v2/layout.py":open(d+"/v2/layout.py").read() if os.path.exists(d+"/v2/layout.py") else ""}
    return K,S,O,G
def main(a,b,name):
    A,B=read(a),read(b); print(f"WHAT CHANGED since {name}")
    for t,x,y in zip(("kinds","steps","other lines of the records","layout"),A,B):
        new,gone,other=sorted(set(y)-set(x)),sorted(set(x)-set(y)),collections.defaultdict(list)
        for k in sorted(set(x)&set(y)):
            if x[k]!=y[k]: other[" and ".join(q for q in x[k] if x[k][q]!=y[k].get(q)) if t=="kinds" else "changed"].append(k)
        said=[f"  {w} ({len(v)}): {', '.join(v)}" for w,v in (("new",new),("gone",gone),*other.items()) if v]; print(f"{t}: "+("the same" if not said else "")); said and print("\n".join(said))
if __name__=="__main__": main(*sys.argv[1:4])
