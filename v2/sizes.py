"""python v2/sizes.py [module ...]     does each solid have the size its name says? Stops with an error if not.
Reads the names in v2/out/<module>.json and the meshes of the last build ($V2_OUT, else ~/v2/out). Looks at names with numbers such as "34 x 16.3 x 2", "15 x 61", "M6 x 25".
Plain numbers: the outer ones (largest, and the last one where three are given) must be found among the solid's three outside measures, within 0.3 mm or 2 %; a disc spring's height counts its cone. Screws: the longest measure is the length, plus at most a head of 1.1 diameters.
Not looked at: names with a colon (pieces of a bought bearing or package), O-rings, circlips, chips, resistors, thread pitches. It cannot find a missing hole or a wrong inner form.
In a build script, after the last line that writes the parts:   import sizes; sizes.check("ankle")
A shape kept on disk under a name that did not change with its numbers is what this finds; the cure is to make the numbers part of the name it is kept under (see deps() in v2/ankle.py)."""
import sys,os,re,json,numpy as np
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); N=r"\d+(?:\.\d+)?"
def judge(name,d):
    """d: the three outside measures, any order -> what is wrong, or None if right, or '' if the name gives no size"""
    if re.search(r":|O-ring|[Cc]irclip|[Rr]esistor|[Cc]apacitor|[Cc]hip|lip seal",name): return ""      # the numbers belong to a whole bearing or package, or to an inner diameter
    d=sorted(d); near=lambda v,t=0.: any(abs(q-v)<=max(.3,.02*v)+t for q in d)
    m=re.search(rf"\bM({N}) x ({N})\b",name)
    if m and float(m[2])<3: return ""                                       # a thread's pitch, not a length
    if m: D,l=float(m[1]),float(m[2]); return None if l-.3<=d[2]<=l+1.1*D+.5 or near(l) else f"M{m[1]} x {m[2]}: longest measure is {d[2]:.2f}"
    m=re.search(rf"(?<![M\d.])\b({N}) x ({N})(?: x ({N}))?\b",name)
    if not m: return ""
    v=[float(q) for q in m.groups() if q]; want=[max(v)] if len(v)==3 and v[1]<v[0] and v[2]<v[1] else [max(v),v[-1]] if len(v)==3 else v; bad=[q for q in want if not near(q)]
    return f"{m[0]}: {bad} not among {[round(float(q),2) for q in d]}" if bad else None
def check(module,stop=True):
    P=json.load(open(f"{R}/v2/out/{module}.json"))["parts"]; Z=np.load(os.path.join(os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")),module+".npz")); bad=[]; n=0
    for p in P:
        v=judge(p["name"],np.ptp(Z[p["id"]+":v"].astype(float),axis=0))
        if v!="": n+=1
        if v: bad.append(f"{module}/{p['id']}: {p['name']!r} -> {v}")
    print(f"sizes {module}: {n} names with numbers, {len(bad)} do not fit their solid"); [print("  "+b) for b in bad]
    if bad and stop: raise SystemExit(1)
    return bad
if __name__=="__main__":
    M=sys.argv[1:] or [f[:-5] for f in sorted(os.listdir(R+"/v2/out")) if f.endswith(".json")]; k=0
    for m in M:
        try: k+=len(check(m,False))
        except (KeyError,FileNotFoundError) as e: print(f"sizes {m}: not looked at, {type(e).__name__} {e}")
    raise SystemExit(k>0)
