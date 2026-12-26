"""Places the parts of our own boards from their netlists: python v2/place.py main|node|power [seconds] [tries side by side]   -> v2/circuits/place_<board>.json
Courtyards (body, legs, pads, 0.1 of air) may not touch, so that two parts' copper stands 0.2 apart, heights stay under the free height at each spot, wires short; the paths that carry current or switch count more. By trial (simulated annealing), seed fixed. It lays no track: v2/track.py.
y, z in mm on the board as in the leg; turn in degrees seen from the side the part stands on; side f (front) or r (rear)."""
import json,sys,os,math,random,re; H=os.path.dirname(os.path.abspath(__file__))
def row(n,p,y,x0=None,rev=False): return [((i-(n-1)/2)*p*(-1 if rev else 1),y) for i in range(n)]
def dual(n,p,y): return {str(i+1):q for i,q in enumerate(row(n,p,-y)+row(n,p,y,rev=True))}
def quad(n,p,e):
    a=[(i-(n-1)/2)*p for i in range(n)]; o=[(-e,-q) for q in a]+[(q,-e) for q in a]+[(e,q) for q in a]+[(-q,e) for q in a]; return {**{str(i+1):q for i,q in enumerate(o)},"EP":(0,0)}
two=lambda x:{"1":(-x,0),"2":(x,0),"K":(-x,0),"A":(x,0)}
PK=dict(  # name: (width, height, tall, pins)
 qfn48=(8.,8.,.6,quad(12,.5,3.4)),qfn32=(6.,6.,.6,quad(8,.5,2.4)),so8=(5.3,6.7,1.7,{**dual(4,1.27,2.7),"EP":(0,0)}),wson8=(4.4,4.8,.8,dual(4,.8,1.9)),ts8=(3.4,7.2,1.15,dual(4,.65,2.85)),ddf8=(3.2,3.6,1.1,dual(4,.65,1.3)),
 sot5=(3.2,3.8,1.1,{"1":(-.95,-1.3),"2":(0,-1.3),"3":(.95,-1.3),"4":(.95,1.3),"5":(-.95,1.3)}),sot3=(3.2,3.3,1.1,{"B":(-.95,-1.1),"E":(.95,-1.1),"C":(0,1.1),"G":(-.95,-1.1),"S":(.95,-1.1),"D":(0,1.1),"1":(-.95,-1.1),"2":(.95,-1.1),"3":(0,1.1)}),
 fet=(5.4,7.3,1.1,{"1":(-1.9,-2.9),"2":(-.63,-2.9),"3":(.63,-2.9),"4":(1.9,-2.9),"5":(0,2.2)}),son33=(3.7,4.4,1.,{"1":(-.98,-1.6),"2":(-.33,-1.6),"3":(.33,-1.6),"4":(.98,-1.6),"5":(0,1.)}),
 smb=(6.4,3.9,2.4,two(2.3)),smbf=(6.4,3.9,1.1,two(2.3)),sma=(6.2,2.9,2.3,two(2.2)),sod=(2.3,1.1,.8,two(.75)),r0402=(1.8,.76,.5,two(.5)),c0402=(1.8,.76,.6,two(.5)),c0603=(2.6,1.1,.9,two(.8)),r0805=(3.1,1.6,.7,two(1.)),c0805=(3.1,1.6,1.35,two(1.)),c1206=(4.3,1.95,1.7,two(1.5)),r1206=(4.3,1.95,.8,two(1.5)),c1210=(4.3,2.85,2.,two(1.5)),
 ind4=(4.9,4.4,1.9,two(1.6)),xtal=(3.8,3.1,.9,{"1":(-1.1,-.85),"2":(1.1,-.85),"3":(1.1,.85),"4":(-1.1,.85)}),lga14=(2.9,3.4,.9,{**{str(i+1):(-1.2,.75-.5*i) for i in range(4)},**{str(i+5):(-.5+.5*i,-1.4) for i in range(3)},**{str(i+8):(1.2,-.75+.5*i) for i in range(4)},**{str(i+12):(.5-.5*i,1.4) for i in range(3)}}),lga10=(2.4,2.4,.85,{str(i+1):(q,w) for i,(q,w) in enumerate([(-.25,.8),(.25,.8),(.8,.5),(.8,0),(.8,-.5),(.25,-.8),(-.25,-.8),(-.8,-.5),(-.8,0),(-.8,.5)])}),
 radio=(8.7,11.4,1.5,{"v":(-2,-5),"g":(0,-5),"s1":(2,-5),"s2":(3,-5)}),beep=(5.6,5.4,2.4,{"1":(-2.2,1.7),"2":(2.2,-1.7)}),tp5=(1.6,8.,.1,{str(i+1):(0,3.2-1.6*i) for i in range(5)}),tp2=(3.2,1.4,.1,{"1":(-.9,0),"2":(.9,0)}),
 ts30=(8.2,7.4,1.2,{**{str(i+1):(-3.5+.5*i,-2.9) for i in range(15)},**{str(i+16):(3.5-.5*i,2.9) for i in range(15)}}),shunt=(7.2,3.7,.9,two(2.75)),dome=(4.4,4.4,2.,{"1":(0,0)}),pad1=(2.,2.,1.,{"1":(0,0)}),ptc=(5.,5.,2.4,two(1.5)),jst10=(12.6,9.,4.,{str(i+1):(i-4.5,-3.6) for i in range(10)}),ntc=(4.8,6.8,2.9,{"1":(.7,-2.65),"2":(-.7,-2.65)}),flx=(5.8,3.8,1.6,{str(i+1):(i-1.5,-1.3) for i in range(4)}),
 ff4=(6.8,5.4,1.7,{str(i+1):(i-1.5,-2.2) for i in range(4)}),charge=(0,0,0,{"1":(2.4,2.4),"3":(2.4,-2.4),"2":(-2.4,-2.4),"4":(-2.4,2.4)}),fuse=(5.2,9.9,6.,{"1":(0,-4),"2":(0,4)}),link=(0,0,0,{str(i+1):((6.5 if i<6 else -6.5)+2*(i%3)-2,2*(i%6//3)-1) for i in range(12)}))
for n,p in((3,2.5),(4,1.25),(5,1.25),(6,1.25),(2,2.5)): PK[{(3,2.5):"v3",(2,2.5):"v2"}.get((n,p),f"v{n}")]=(n*p+3.2,6.,4.4,{str(i+1):((i-(n-1)/2)*p,-2.4) for i in range(n)})
PK["vp2"]=(11.,6.,4.4,{"1":(-1.95,-2.4),"2":(1.95,-2.4)})
def pkg(p):
    n=str(p.get("number") or ""); v=str(p.get("value") or ""); r=p["ref"]
    for a,b in(("BQ769","ts30"),("STM32G4","qfn48"),("STM32C0","qfn32"),("LMR38","so8"),("LM5109","wson8"),("INA240","ts8"),("TPS3436","ddf8"),("TCAN","ddf8"),("TLV755","sot5"),("LVC1G","sot5"),("SI7489","fet"),("CSD19533","fet"),("CSD19537","son33"),("SMBJ","smb"),("SMAJ","sma"),("STPS3H","smbf"),("BAT41","sod"),("LSM6","lga14"),("LPS22","lga10"),("STM32WB","radio")):
        if a in n: return b
    if r[:2]=="TP": return "tp5"
    if r[0]=="Q": return "sot3"
    if r[0]=="D": return "sod"
    if r[0]=="L": return "ind4"
    if r[0]=="Y": return "xtal"
    if "mohm" in v: return "r1206"
    if r[0]=="R": return "r0805" if "0805" in v else "r0402"
    if r[0]=="C":
        if "100V" in v: return "c1210" if v.startswith("4.7") else "c0603"
        if v=="10uF 50V": return "c1206"
        return "c1206" if v.startswith("22uF") else "c0603" if v[0] in "14" and "uF" in v and not v.startswith("0") else "c0402"
def rects(b):
    """what is taken before any part: (side, y0, y1, z0, z1)"""
    return b["taken"]
W1=270.; W2=263.4
B={"main":dict(z=(251.6,272.5),half=(27.5,27.5),fix={"J1":("v5",-22.2,W1,0,"f"),"J2":("v4",-13.0,W1,0,"f"),"J3":("v4",-4.6,W1,0,"f"),"J5":("v2",3.8,W1,0,"f"),"J10":("v3",13.4,W1,0,"f"),"J4":("v4",22.9,W1,0,"f"),"J6":("v6",-15.8,W2,0,"f"),"J7":("v4",-6.1,W2,0,"f"),"J8":("v6",3.6,W2,0,"f"),"J9":("v6",15.0,W2,0,"f"),"BZ1":("beep",16.7,255.2,0,"f"),"M1":("tp2",-9.9,271.,0,"r"),"U3":("radio",8.,266.4,0,"r")},slide={"U3":(-3.5,0.,4.,8.,12.,15.5)},
  taken=[("f",-28,28,258.6,273),("f",-27.5,-20.9,251,258),("f",20.9,27.5,251,258),("r",-28,-20.4,250,276),("r",20.4,28,250,276)],
  low=[("f",-28,28,250,258.7,1.2),("r",-28,28,269.9,273,2.0),("r",-23.6,-14.4,263.5,273,2.0),("r",-28,28,250,273,2.9)],
  near={"C53":"Q1","C54":"Q3","C89":"U3","C41":"U10","C40":"U10","C80":"U1","C81":"U1","C82":"U1","C84":"U1","C85":"U1","C88":"U1","C86":"Y1","C87":"Y1","R92":"U1","D1":"J10"},heavy={"VBAT":.5,"COIL_A":5,"COIL_P":5,"COIL_B":5,"X12_SW":5,"X5_SW":5,"+12V":.3,"+5V":.3}),
 "pack":dict(z=(-38.4,36.8),half=(29.2,29.2),fix={**{f"Q{i+1}":("fet",19.6,14.6-7.2*i,0,"f") for i in range(4)},**{f"Q{i+5}":("fet",26.2,14.6-7.2*i,0,"f") for i in range(4)},"R1":("shunt",20.2,-13.2,0,"f"),"R2":("shunt",20.2,-17.2,0,"f"),"R3":("r1206",13.,-34.6,0,"f"),"RT1":("ptc",26.2,-23.9,0,"f"),"Q9":("sot3",26.2,-19.55,0,"f"),"J1":("dome",19.,33.4,0,"f"),"J2":("dome",27.,33.4,0,"f"),"J7":("pad1",23.,35.2,0,"f"),"J3":("jst10",-22.9,28.6,0,"f"),"J4":("ntc",20.1,22.9,0,"f"),"J5":("ntc",25.9,22.9,0,"f"),"J6":("flx",-19.6,20.6,0,"f"),"W1":("charge",22.9,3.8,0,"f")},
  taken=[("r",-99,99,-99,99),("f",-17.1,17.1,-31.2,99),("f",16.6,29.2,-11.2,37.),("f",-29.2,-16.6,24.,37.),("f",-29.2,-16.6,18.8,24.)]+[("f",u-3.,u+3.,v-3.,v+3.) for u,v in((-26.6,-35.9),(26.6,-35.9),(-26.8,22.6),(26.9,-15.))],low=[],near={"C25":"U1","R21":"C21","R22":"C22","C21":"U1","C22":"U1","C23":"U1","C24":"U1","C26":"U1","C27":"U1","R23":"R1","R24":"R1","D1":"R1","Q11":"R1","C28":"U4","C30":"U4"},heavy={"CELLS-":0,"FET_IN":.3,"PACK-":0,"BAR":0}),
 "power":dict(net="node",z=(440.2,462.2),half=(28.2,28.2),fix={"P1":("charge",0,455.,0,"f"),"F1":("fuse",-14.4,455.3,0,"f"),"J5":("link",0,443.,0,"f")},taken=[("r",-99,99,0,999),("f",-10.4,-2.6,440.,445.5),("f",2.6,10.4,440.,445.5),("f",-8.8,8.8,446.2,464)]+[("f",u-3.4,u+3.4,v-3.4,v+3.4) for u,v in((-15.2,441.6),(26.2,441.8),(-18.9,461.3),(19.4,461.3))]+[("f",u-2.6,u+2.6,451.4,456.6) for u in(-23,23)],low=[],near={"D1":"P1","C8":"P1"},heavy={"VBAT":3,"CHARGE_S":5,"CHARGE_F":5,"CHARGE_IN":4,"CHARGE_M":4,"GND":0}),
 "node":dict(z=(438.6,464.),half=(29.4,29.4),fix={"J1":("v5",-24.6,456.4,90,"f"),"J3":("vp2",-24.6,445.7,90,"f"),"J2":("v4",24.6,455.,90,"f"),"J4":("ff4",13.6,460.3,0,"f"),"J5":("link",0,443.,0,"f")},
  taken=[("r",-99,99,0,999),("f",-10.4,-2.6,440.,445.5),("f",2.6,10.4,440.,445.5),("f",-10.3,10.3,444.8,465.2)]+[("f",u-2.6,u+2.6,v-2.6,v+2.6) for u,v in((-15.2,441.6),(26.2,441.8),(-18.9,461.3),(19.4,461.3))],low=[],near={"C9":"Y1","C10":"Y1","C6":"U4","C7":"U4"},heavy={"VBAT":3,"CHARGE_S":5,"CHARGE_F":5,"CHARGE_IN":5,"CHARGE_M":5})}
def main(name,secs=60,seed=5):
    b=B[name]; N=json.load(open(f"{H}/circuits/{b.get('net',name)}.json")); z0,z1=b["z"]; hw=min(b["half"]); R=random.Random(seed)
    parts=[p for p in N["parts"] if (p["fitted"] or p["ref"] in b["fix"]) and p.get("on",b.get("net",name)) in(name,"both")]; ref=[p["ref"] for p in parts]; ix={r:i for i,r in enumerate(ref)}
    P=[]; quiet={"CELLS-","GND","+3V3","+5V","+12V","VBAT"}
    for p in parts:
        f=b["fix"].get(p["ref"]); k=f[0] if f else pkg(p); assert k,p["ref"]; P.append(dict(ref=p["ref"],k=k,f=f,pins=[(q[0],q[2]) for q in p["pins"] if q[2]]))
    # a part held at an edge (the radio's aerial wants the upper one) tries another place along it with every seed
    for p in P:
        if p["ref"] in b.get("slide",{}): l=b["slide"][p["ref"]]; p["f"]=(p["f"][0],l[seed%len(l)],*p["f"][2:])
    n=len(P); ix={p["ref"]:i for i,p in enumerate(P)}
    # nets
    net={}
    for i,p in enumerate(P):
        for a,q in p["pins"]:
            if a in PK[p["k"]][3]: net.setdefault(q,[]).append((i,PK[p["k"]][3][a]))
    E=[]  # (weight, [(i, offset)])
    for q,l in net.items():
        w=b["heavy"].get(q,0 if q in quiet else 1.)
        if w and len({i for i,_ in l})>1: E.append((w,l))
    chip={}
    for p in N["parts"]:
        m=re.search(r"beside (?:the )?(U\d+|Y\d+)",p["does"]); o=b["near"].get(p["ref"]) or (m and m[1])
        if not o and p["ref"][0]=="C" and p["block"] in("12 V","5 V","3.3 V"): o=next((q["ref"] for q in N["parts"] if q["block"]==p["block"] and q["ref"][0]=="U"),None)
        if not o and p["block"]=="sensors" and p["ref"][0]=="C": 
            c=[q["ref"] for q in N["parts"] if q["ref"][0]=="U" and any(x[2]==y[2] and x[2] not in quiet for x in q["pins"] for y in p["pins"])]; o=c[0] if c else None
            if not o: o={"C42":"U12","C44":"U13","C46":"U14"}.get(p["ref"])
        if o and o in ix and p["ref"] in ix: E.append((2.5,[(ix[p["ref"]],(0,0)),(ix[o],(0,0))]))
    Ei=[[] for _ in P]
    for e,(w,l) in enumerate(E):
        for i in {i for i,_ in l}: Ei[i].append(e)
    S=[None]*n
    def size(i,t): w,h,_,_=PK[P[i]["k"]]; return (h/2,w/2) if t%180 else (w/2,h/2)
    def at(i,o):
        y,z,t,s=S[i]; c,d=((1,0),(0,1),(-1,0),(0,-1))[t//90%4]; u,v=o[0]*c-o[1]*d,o[0]*d+o[1]*c; return y+(u if s=="f" else -u),z+v
    def ok(i,q,skip=()):
        y,z,t,s=q; a,c=size(i,t)
        if abs(y)+a>hw-.5 or z-c<z0+.5 or z+c>z1-.4: return False
        for s2,y0,y1,q0,q1 in b["taken"]:
            if s2==s and y-a<y1 and y+a>y0 and z-c<q1 and z+c>q0: return False
        ht=PK[P[i]["k"]][2]
        for s2,y0,y1,q0,q1,h in b["low"]:
            if s2==s and ht>h and y-a<y1 and y+a>y0 and z-c<q1 and z+c>q0: return False
        return True
    def hit(i,q):
        y,z,t,s=q; a,c=size(i,t); o=[]
        for j in range(n):
            if j!=i and S[j] and S[j][3]==s:
                a2,c2=size(j,S[j][2])
                if abs(y-S[j][0])<a+a2-1e-6 and abs(z-S[j][1])<c+c2-1e-6: o.append(j)
        return o
    def cost(e):
        w,l=E[e]; ys=[];zs=[];sd=set()
        for i,o in l:
            if S[i] is None: continue
            y,z=at(i,o); ys.append(y); zs.append(z); sd.add(S[i][3])
        return w*(max(ys)-min(ys)+max(zs)-min(zs)+(1.5 if len(sd)>1 else 0)) if len(ys)>1 else 0.
    for i,p in enumerate(P):
        if p["f"]: S[i]=(p["f"][1],p["f"][2],p["f"][3],p["f"][4])
    order=sorted([i for i in range(n) if not P[i]["f"]],key=lambda i:-PK[P[i]["k"]][0]*PK[P[i]["k"]][1]); bad=[]
    g=.25
    def spots(i):
        o=[]
        for s in "rf":
            y=-hw
            while y<hw:
                z=z0
                while z<z1:
                    for t in(0,90):
                        if ok(i,(y,z,t,s)): o.append((round(y,2),round(z,2),t,s))
                    z+=g
                y+=g
        return o
    SP={}
    for i in order:
        k=P[i]["k"]
        if k not in SP: SP[k]=spots(i)
    import itertools
    def best(i,tries):
        l=SP[P[i]["k"]]; o=None
        for q in (R.sample(l,min(tries,len(l)))):
            t=(q[2]+180*R.randrange(2))%360; q=(q[0],q[1],t,q[3])
            if hit(i,q): continue
            S[i]=q; c=sum(cost(e) for e in Ei[i])
            if o is None or c<o[0]: o=(c,q)
        S[i]=o[1] if o else None; return o
    left=[]
    for i in order:
        # greedy packing for the big ones: near walls or others
        if best(i,1500) is None and best(i,10**6) is None: left.append(i)
    print(name,n,"parts; did not find a place at first:",[P[i]["ref"] for i in left])
    import time; T0=time.time(); tot=sum(cost(e) for e in range(len(E))); T=30.; mv=0
    free=[i for i in order]
    while time.time()-T0<secs:
        fr=(time.time()-T0)/secs; T=8*(.01)**fr; reach=20*(1-fr)**1.5+.6
        for _ in range(400):
            mv+=1; i=R.choice(left) if left and R.random()<.3 else R.choice(free); old=S[i]; l=SP[P[i]["k"]]
            if not l: continue
            if old and R.random()<.8:
                q=(round((old[0]+R.uniform(-reach,reach))*4)/4,round((old[1]+R.uniform(-reach,reach))*4)/4,(old[2]+R.choice((0,0,90,180,270)))%360,old[3])
                q=(q[0]+0.,q[1]+.0,q[2],q[3])
                if not ok(i,q): continue
            else: q=R.choice(l); q=(q[0],q[1],(q[2]+180*R.randrange(2))%360,q[3])
            h=hit(i,q)
            if len(h)>4 or any(P[j]["f"] for j in h): continue
            es=set(Ei[i]); 
            for j in h: es|=set(Ei[j])
            c0=sum(cost(e) for e in es)+(60 if old is None else 0); keep=[(j,S[j]) for j in h]; S[i]=q; good=True
            for j in h: S[j]=None
            for j in h:   # the ones pushed away look for a new home: first the place just left
                f=None
                for u in range(12):
                    if u<4 and old: c=(old[0]+R.uniform(-1.5,1.5),old[1]+R.uniform(-1.5,1.5),R.choice((0,90,180,270)),old[3]); c=(round(c[0]*4)/4,round(c[1]*4)/4,c[2],c[3])
                    else: c=R.choice(SP[P[j]["k"]]); c=(c[0],c[1],(c[2]+180*R.randrange(2))%360,c[3])
                    if ok(j,c) and not hit(j,c): f=c; break
                if f is None: good=False; break
                S[j]=f
            c1=sum(cost(e) for e in es) if good else 1e9
            if c1<=c0 or R.random()<math.exp(-(c1-c0)/T):
                if old is None and i in left: left.remove(i)
            else:
                S[i]=old
                for j,q in keep: S[j]=q
    fin=sum(cost(e) for e in range(len(E))); A={"f":0,"r":0}
    for i in range(n):
        if S[i]: w,h,_,_=PK[P[i]["k"]]; A[S[i][3]]+=w*h
    print("moves",mv,"wire sum",round(tot),"->",round(fin),"without a place:",[P[i]["ref"] for i in left],"mm2 used",{k:round(v) for k,v in A.items()})
    chk=[(P[i]["ref"],P[j]["ref"]) for i in range(n) if S[i] and not P[i]["f"] for j in hit(i,S[i])]; print("overlaps",chk[:6])
    out=dict(about="made by v2/place.py from the netlist; y, z in the leg, mm",board=name,wire=round(fin,1),parts={P[i]["ref"]:[P[i]["k"],*S[i]] for i in range(n) if S[i]},without_place=[P[i]["ref"] for i in left]); return out
if __name__=="__main__":
    name=sys.argv[1]; secs=float(sys.argv[2]) if len(sys.argv)>2 else 60; k=int(sys.argv[3]) if len(sys.argv)>3 else 1
    if k==1: L=[main(name,secs)]
    else:
        from multiprocessing import Pool
        with Pool(k) as q: L=q.starmap(main,[(name,secs,5+i) for i in range(k)])
    o=min(L,key=lambda o:(len(o["without_place"]),o["wire"])); print("best",o["wire"],"of",sorted(q["wire"] for q in L)); open(f"{H}/circuits/place_{name}.json","w").write(json.dumps(o,indent=0))
