"""Which leg does a picture show? Nobody types it: it is read off the solids that are drawn.
  python renders/stamp.py see  MESHES LISTS RUN [PERSON]   before drawing: holds MESHES/*.npz, LISTS/*.json, layout.py and materials.json against the last commit -> RUN/source.json
  python renders/stamp.py drawn RUN SHOT.jpg ...            after drawing: adds each picture's checksum, and the person if the log says he was in it
  python renders/stamp.py keep  RUN/SHOT.jpg NAME.jpg [WIDTH]   puts it into renders/full/ as drawn and into renders/ 1600 wide, writes the commit into both files as a JPEG comment and its row into renders/pictures.json; refuses a picture the run did not draw
Solids that differ from the commit by one point give "uncommitted", and making/one_commit.py refuses that. PERSON: the commit person/ was taken from; without it person/ as it lies here."""
import sys,os,io,re,json,subprocess,hashlib,shutil,glob
import numpy as np
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); MODS="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()
def git(*a): r=subprocess.run(["git","-C",R,*a],capture_output=True); return r.stdout if r.returncode==0 else None
def same(file,blob):
    """the same solids: every point within a thousandth of a millimetre, every direction within a step of the pack, the same faces"""
    if blob is None or not os.path.exists(file): return False
    A,B=np.load(io.BytesIO(blob)),np.load(file)
    if set(A.files)!=set(B.files): return False
    for k in A.files:
        a=A[k].astype("f8"); b=B[k].astype("f8")
        if a.shape!=b.shape: return False
        if A[k].dtype.kind=="i" and k.endswith(":v"): a=a/1000
        if A[k].dtype==np.int8 and k.endswith(":n"): a=a/127
        if np.abs(a-b).max(initial=0)>(.0011 if k.endswith(":v") else .009 if k.endswith(":n") else 0): return False
    return True
def see(mesh,lists,run,person=None):
    other=[m for m in MODS if not same(f"{mesh}/{m}.npz",git("show",f"HEAD:v2/mesh/{m}.npz"))]
    for f,q in [(f"{lists}/{m}.json",f"v2/out/{m}.json") for m in MODS]+[(R+"/v2/layout.py","v2/layout.py"),(R+"/renders/materials.json","renders/materials.json")]:
        if not os.path.exists(f) or open(f,"rb").read()!=git("show","HEAD:"+q): other.append(q)
    head=git("rev-parse","--short","HEAD").decode().strip()
    if person: who=git("rev-parse","--short",person+"^{commit}").decode().strip()
    else: who="uncommitted" if git("status","--porcelain","--","person") else git("log","-1","--format=%h","--","person").decode().strip()
    s=dict(commit="uncommitted" if other else head,person=who,pictures={})
    if other: s["other"]=other
    json.dump(s,open(run+"/source.json","w"),indent=1); print("solids:",s["commit"],("not as in "+head+": "+", ".join(other)) if other else "")
sha=lambda f:hashlib.sha256(open(f,"rb").read()).hexdigest()
def drawn(run,*pics):
    s=json.load(open(run+"/source.json")); log="\n".join(open(f,errors="replace").read() for f in glob.glob(run+"/log*.txt"))
    if "BLIND: " in log: s["blind"]=True
    for p in pics:
        n=os.path.basename(p)[:-4]; end=re.search(rf"^DONE {re.escape(n)}\s*$",log,re.M); his=end and "person: knee" in re.split(r"^DONE .*$",log[:end.start()],flags=re.M)[-1]      # what the log says since the picture before
        if p.endswith(".mp4"): his="person: knee" in log
        s["pictures"][os.path.basename(p)]=dict(sha256=sha(p),**({"person":s["person"]} if his else {}))
    json.dump(s,open(run+"/source.json","w"),indent=1)
def keep(pic,name,width=None):
    run=os.path.dirname(os.path.abspath(pic)); s=json.load(open(run+"/source.json")); q_=s["pictures"].get(os.path.basename(pic))
    if not q_ or q_["sha256"]!=sha(pic): sys.exit(f"{pic}: this is not the picture that run drew; not kept")
    if s.get("blind"): sys.exit(f"{pic}: drawn for a blind judge, without the line DRAWN, NOT BUILT; not kept")
    from PIL import Image
    os.makedirs(R+"/renders/full",exist_ok=True); full=R+"/renders/full/"+name; out=R+"/renders/"+name; i=Image.open(pic); size=i.size; shutil.copyfile(pic,full); w=min(int(width or 1600),i.width); q=90
    while True:                                                # the small one is for the page: under 400 kB
        i.resize((w,round(w*i.height/i.width)),3).save(out,quality=q,optimize=True)
        if os.path.getsize(out)<4e5 or q<70: break
        q-=3
    t=f"Drawn, not built. Solids of commit {s['commit']}"+(f", person of commit {q_['person']}" if "person" in q_ else "")+f". Made by renders/make.sh from v2/shoot.py; {name}"; t=t.encode()
    for o in(full,out):                                        # the file itself says which leg it shows: a JPEG comment, after the JFIF head
        b=open(o,"rb").read(); assert b[:2]==b"\xff\xd8"; k=2
        while b[k:k+2]==b"\xff\xe0": k+=2+int.from_bytes(b[k+2:k+4],"big")
        open(o,"wb").write(b[:k]+b"\xff\xfe"+(len(t)+2).to_bytes(2,"big")+t+b[k:])
    f=R+"/renders/pictures.json"; d=json.load(open(f)) if os.path.exists(f) else {}; d[name]=dict(commit=s["commit"],full="full/"+name,size=list(size),**({"person":q_["person"]} if "person" in q_ else {})); json.dump(d,open(f,"w"),indent=1,sort_keys=True); open(f,"a").write("\n"); print(name,d[name])
if __name__=="__main__":
    if len(sys.argv)<3 or sys.argv[1] not in("see","drawn","keep"): sys.exit(__doc__)
    dict(see=see,drawn=drawn,keep=keep)[sys.argv[1]](*sys.argv[2:])
