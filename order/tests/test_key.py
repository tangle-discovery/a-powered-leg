"""v2/keep.py: does the key change with everything a shape is made from, and with nothing else?   python order/tests/test_key.py     (seconds; draws nothing)"""
import os,sys,shutil,subprocess,tempfile
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); T=tempfile.mkdtemp()
F={"kit.py":"def cyl(r): return r\n","layout.py":"H=5\n","side.py":"def lip(a): return a+1\n","sec.py":"""import sys; sys.path[:0]=[sys.argv[1],sys.argv[1]+"/v2"]
import numpy as np, kit, layout as L, side, keep
W=3.; TAB=[(1,2),(3,4)]; ARR=np.arange(4.); Q=9
def deepest(a): return a*W
def helper(a,k=lambda v:v+1): return deepest(k(a))
class Box: pass
OBJ=Box()
def shape(r,n=2):
    # a remark
    f=lambda q:helper(q)+TAB[0][1]+ARR[1]
    return f(kit.cyl(r))+side.lip(n)+L.H+(0 if OBJ else 1)
def other(): return Q
print(keep.key(shape,float(sys.argv[2]),files=[sys.argv[1]+"/mesh"]))
"""}
def key(arg="1",seed="0",away=False,**ch):
    d=tempfile.mkdtemp(dir=T); os.makedirs(d+"/v2"); shutil.copy(R+"/v2/keep.py",d+"/v2" if away else d); open(d+"/mesh","w").write(ch.pop("mesh","m"))
    for f,s in F.items():
        for a,b in ch.get(f[:-3],[]): assert s.count(a)==1,(f,a); s=s.replace(a,b)
        open(f"{d}/v2/{f}" if away and f in("kit.py","layout.py") else f"{d}/{f}","w").write(s)
    r=subprocess.run([sys.executable,"-B",d+"/sec.py",d,arg],capture_output=True,text=True,env=dict(os.environ,PYTHONHASHSEED=seed)); assert r.returncode==0,r.stderr; return r.stdout.strip()
k=key(); bad=n=0
def t(same,what,**ch):
    global bad,n; n+=1; ok=(key(**ch)==k)==same; bad+=not ok; print("ok  " if ok else "WRONG",("same key: " if same else "new key:  ")+what)
t(True,"nothing changed, another run, another folder",seed="7")
t(True,"a function the shape does not reach",sec=[("return Q","return Q+1")]); t(True,"a remark in the script",sec=[("# a remark","# another")])
t(False,"kit.py",kit=[("return r","return r+.02")]); t(False,"layout.py",layout=[("H=5","H=6")]); t(False,"another file of v2 in use",side=[("a+1","a+2")]); t(False,"the function itself",sec=[("L.H+","L.H-")])
t(False,"a function it calls",sec=[("deepest(k(a))","deepest(k(a))*2")]); t(False,"a function two calls down",sec=[("return a*W","return a/W")]); t(False,"a number two calls down",sec=[("W=3.","W=3.1")]); t(False,"a table",sec=[("(3,4)","(3,5)")]); t(False,"an array",sec=[("arange(4.)","arange(4.)*2")])
t(False,"the default of an argument",sec=[("n=2","n=3")]); t(False,"a small function given as a default",sec=[("v+1","v+2")]); t(False,"the argument",arg="2"); t(False,"a file it reads",mesh="n")
k=key(away=True)      # a draft of the script, with a helper beside it, in another folder than kit.py and keep.py
t(True,"a draft elsewhere, nothing changed",away=True); t(False,"a draft elsewhere, a function two calls down",away=True,sec=[("return a*W","return a/W")]); t(False,"a draft elsewhere, the function itself",away=True,sec=[("L.H+","L.H-")]); t(False,"a draft elsewhere, the helper beside it",away=True,side=[("a+1","a+2")]); t(False,"a draft elsewhere, kit.py",away=True,kit=[("return r","return r+.02")])
shutil.rmtree(T); print(f"{n} cases, {bad} wrong"); sys.exit(bad>0)
