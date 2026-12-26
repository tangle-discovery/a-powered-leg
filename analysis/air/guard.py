"""Is the flow right on this computer? A box with a sliding lid, Re 100, 20 cells, lying in the x-y, the x-z and the y-z plane. Run before every flow run, beside the gas check (air.py).
   python guard.py <work folder> [full]      pisoFoam the way foam.sh starts it, against icoFoam. full: also pisoFoam as the package ships it
Stops (exit 1) if a plane is more than 1.5 % from icoFoam or the planes differ by more than 0.2 %. Why: fix/REPORT.txt. A check in the x-y plane alone passes with the fault inside.
Published, 129 cells: strongest back flow -0.2109 (Ghia, Ghia and Shin 1982, from memory, no source opened); 20 cells give about -0.20"""
import sys,os,re,subprocess,shutil; from concurrent.futures import ThreadPoolExecutor
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.dont_write_bytecode=True; import case
N=20;L=.02;NU=1.87e-5;V=100*NU/L; PL=dict(xy=(0,1,2),xz=(0,2,1),yz=(1,2,0))      # along the lid, up, thin
def write(d,pl,app):
    shutil.rmtree(d,ignore_errors=True); a,u,t=PL[pl]; T=L/N; v=[]
    for k in(0,1):
        for i,j in((0,0),(1,0),(1,1),(0,1)): q=[0,0,0]; q[a]=i*L;q[u]=j*L;q[t]=k*T; v.append("(%g %g %g)"%tuple(q))
    flip=pl=="xz"      # keep the block right-handed
    o=(4,5,6,7,0,1,2,3) if flip else range(8); case.w(d,"system/blockMeshDict","dictionary",f"scale 1; vertices ({' '.join(v[i] for i in o)}); blocks (hex (0 1 2 3 4 5 6 7) ({N} {N} 1) simpleGrading (1 1 1)); edges (); boundary ( lid {{ type wall; faces ((3 7 6 2)); }} still {{ type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4)); }} thin {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }} );\n")
    l=[0,0,0]; l[a]=V; case.field(d,"U",case.DU,"(0 0 0)",{"thin":"type empty;","still":"type noSlip;","lid":"type fixedValue; value uniform (%g %g %g);"%tuple(l)}); case.field(d,"p","[0 2 -2 0 0 0 0]",0,{"thin":"type empty;","~(lid|still)":"type zeroGradient;"})
    case.w(d,"constant/transportProperties","dictionary",f"transportModel Newtonian; nu {NU};\n"); case.w(d,"constant/turbulenceProperties","dictionary","simulationType laminar;\n")
    case.w(d,"system/fvSchemes","dictionary",case.SCHEMES.replace("div(phi,U) Gauss linearUpwindV grad(U);","div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear;"))
    case.w(d,"system/fvSolution","dictionary","solvers { p { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0.01; } pFinal { $p; relTol 0; } \"(U|UFinal)\" { solver PBiCGStab; preconditioner DILU; tolerance 1e-9; relTol 0; } }\nPISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }\n")
    case.w(d,"system/controlDict","dictionary",f"application {app}; startFrom startTime; startTime 0; stopAt endTime; endTime 9.6; deltaT 0.008; writeControl timeStep; writeInterval 1200; writeFormat ascii; writePrecision 8;\n")
def one(a):
    base,pl,how=a; d=f"{base}/{pl}_{how}"; app="icoFoam" if how=="icoFoam" else "pisoFoam"; write(d,pl,app); env=dict(os.environ,**({"AIR_NOFIX":"1"} if how=="shipped" else {}))
    for c in("blockMesh",app):
        r=subprocess.run([H+"/foam.sh",d,c],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=env)
        if r.returncode: sys.exit(f"{d}: {c} failed\n"+r.stdout[-800:])
    s=open(d+"/9.6/U").read(); b=s[s.index("internalField"):]; b=b[b.index("(")+1:]; q=[[float(x) for x in m.split()] for m in re.findall(r"\(([^()]*)\)",b)[:N*N]]; k=PL[pl][0]; return pl,how,min((q[j*N+N//2-1][k]+q[j*N+N//2][k])/2 for j in range(N))/V
def main(base,full):
    hows=["as we run it","icoFoam"]+(["shipped"] if full else []); os.makedirs(base,exist_ok=True)
    with ThreadPoolExecutor(int(os.environ.get("FARM_CPUS",3))) as ex: R={(p,h):x for p,h,x in ex.map(one,[(base,p,h.replace(" ","_")) for p in PL for h in hows])}
    ok=True
    for h in hows:
        h=h.replace(" ","_"); print(f"lid box, {h.replace('_',' '):13}",*[f"{p} {R[p,h]:.4f}" for p in PL])
    A=[R[p,"as_we_run_it"] for p in PL]; ok=max(A)-min(A)<.002*abs(A[0]) and all(abs(R[p,"as_we_run_it"]/R[p,"icoFoam"]-1)<.015 for p in PL)
    print("flow check:","good" if ok else "WRONG FLOW. Is fix/transpose.so loaded? See fix/REPORT.txt"); return ok
if __name__=="__main__": sys.exit(0 if main(os.path.abspath(sys.argv[1]),"full" in sys.argv) else 1)
