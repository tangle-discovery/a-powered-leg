"""python analysis/leg2/ball_fe.py     ALONG THE FLOOR:  (129 ahead of the ankle) and under the toe tip (174 ahead): both carbon blades from their drawn sections, plies smeared, bolted at the ball, clamp rigid, heel spool as a spring; large bending, CalculiX.
Element C3D20 with all its points (the older run in foot.py used the reduced one). Mesh lines lie on the clamp's edge, on the bolted patch (102.5 to 123.5, full width, surfaces tied) and on the loaded strip. The split of the toes is left out: one toe alone on a stone gives more. Meshes from the environment: MESH=hx,nt,ny. Writes ball_<mesh>.json. Nothing built."""
import sys,os,json,re
H=os.path.dirname(os.path.abspath(__file__))+"/"; hx,nt,ny=[float(q) for q in os.environ.get("MESH","6,2,6").split(",")]; nt,ny=int(nt),int(ny); sys.argv=[H+"foot.py"]; EL_=os.environ.get("ELT","C3D20")
s=open(H+"foot.py").read(); s=s[:s.index("# ---------------------------------------------------------------- thick sole")]
def r(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
r("TYPE=C3D20R","TYPE="+EL_); r("ks=200./len(pad)","ks=265./len(pad)"); r("abs(x-129)<=9","abs(x-XT)<=WT"); r("blade(FT,-66.,170.,","blade(FT,-66.,180.,"); r('fxn,fzn=L_["toe_ultimate"][0]/len(toe),L_["toe_ultimate"][1]/len(toe)','fxn,fzn=0.,FZ/len(toe)')
r("        for n in toe: w(f\"{n},1,{fxn:.5f}\\n{n},3,{fzn:.5f}\")","        dx={n:P[n-1][0]-np.mean([P[k-1][0] for k in toe]) for n in toe}; q2=sum(v*v for v in dx.values())\n        for n in toe: w(f\"{n},1,{FX/len(toe):.6f}\\n{n},3,{HB*FX*dx[n]/q2:.6f}\")")
r('w("*STEP\\n*STATIC\\n*CLOAD")','w("*STEP,NLGEOM,INC=60\\n*STATIC\\n.1,1.,1e-3,.1\\n*CLOAD")'); r("NODE PRINT,NSET=TOE\\nU\\n*EL PRINT,ELSET=ALL,GLOBAL=NO\\nS\\n","NODE PRINT,NSET=TOE\\nU\\n")
i=s.index("    U,S,mode=[],[],0"); s=s[:i]+'''    C=[];t=0
    for l in open(f+".dat"):
        if "displacements" in l: t=float(l.split()[-1]); C.append([t,[]])
        elif C and len(l.split())==4: C[-1][1].append((float(l.split()[1])/len(toe)+HB*(P[int(l.split()[0])-1][0]-np.mean([P[k-1][0] for k in toe]))*float(l.split()[3])/q2))
    return [[round(abs(FX)*t),round(abs(float(np.sum(u))),3)] for t,u in C],len(N)
'''
# mesh lines lie exactly on the clamp's edge, on both edges of the bolted patch and of the loaded strip: otherwise each mesh has another free length
r("X=np.linspace(x0,x1,max(2,round((x1-x0)/hx))*2+1)","br=[x0]+sorted(q for q in((root,102.5,123.5) if name=='T' else (-41.,-15.,102.5,123.5,XT-WT,XT+WT)) if x0<q<x1)+[x1]; X=np.r_[tuple(np.linspace(a,b,max(1,int(np.ceil((b-a)/hx-1e-6)))*2+1)[:-1] for a,b in zip(br,br[1:]) if b-a>1e-6)+(br[-1],)]")
r("for a,b in((lo,\"LO\"),(hi,\"HI\")): w(","for a,b in(): w(")
r("        for n in lo:\n            q=min(hi,key=lambda v:(P[v-1][0]-P[n-1][0])**2+(P[v-1][1]-P[n-1][1])**2)\n            for d in(1,2,3): w(f\"*EQUATION\\n2\\n{n},{d},1.,{q},{d},-1.\")","""        for nm_,f_ in(('T',1),('F',2)):
            w(f'*SURFACE,NAME=J{nm_},TYPE=ELEMENT'); xs=[(q[0],q[3]) for q in strips]
            for e,q in enumerate(E):
                c=np.mean([P[v-1] for v in q[:8]],0); zz=[P[v-1][2] for v in q[:8]]; own=q[0] in (top if nm_=='T' else foot)
                k=(e_ny:=e)%nt
                if own and 102.5<c[0]<123.5 and k==(0 if nm_=='T' else nt-1): w(f'{e+1},S{f_}')
        w('*TIE,NAME=J,POSITION TOLERANCE=1.5,ADJUST=NO\\nJT,JF')""")
r("if x<=root for","if x<=root+1e-6 for"); r("abs(x-XT)<=WT","abs(x-XT)<=WT+1e-6"); r("abs(x+28)<=13","abs(x+28)<=13+1e-6")
exec(compile(s.replace("__file__",repr(H+"foot.py")),"foot.py","exec"))
W_=os.path.abspath(os.environ.get("FE_WORK",os.path.expanduser("~/v2/foot/fe"))); os.makedirs(W_,exist_ok=True); out=dict(mesh=[hx,nt,ny],element=EL_)
for nm,XT,WT,FX,HB in(("ball pushed back, floor",129.,9.,-1000.,32.),("ball pushed forward, floor",129.,9.,1000.,32.),("toe hit level with blade",174.,5.,-1000.,0.),("toe hit 20 below",174.,5.,-1000.,20.)):
    FZ=0.; c,n=fe(hx,nt,ny,"s"); print(nm,n,"nodes",c[::3]+[c[-1]],"N/mm",round(c[2][0]/c[2][1]),round(c[-1][0]/c[-1][1]),flush=True)
