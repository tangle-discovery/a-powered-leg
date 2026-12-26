"""python analysis/leg2/pane.py     the guard's long clear pane, 45 x 187, pressed by a bench edge or a knee: 200 N on a patch 30 x 30 in the middle, edges bonded all round.
CalculiX, 20-node bricks, large deflections; flat (the real one is slightly curved, which makes it stiffer). Polycarbonate, assumed: 2300 MPa at room temperature, 1900 at 70 C, yield about 60 and 45. Edge taken as fully clamped, and as only held against sinking (the truth of an elastic bond lies between). Writes pane.json"""
import numpy as np, subprocess, os, json, tempfile, shutil
A,B,P,F=45.,187.,30.,200.
def run(t,E,edge,nx,ny,nz):
    d=tempfile.mkdtemp(dir=os.path.expanduser(os.environ.get("PANE_DIR","~/v2/frame"))); X=np.linspace(0,A,2*nx+1); Y=np.linspace(0,B,2*ny+1); Z=np.linspace(0,t,2*nz+1); I={}; nd=[]
    for k in range(2*nz+1):
        for j in range(2*ny+1):
            for i in range(2*nx+1):
                if (i%2)+(j%2)+(k%2)<=1: I[i,j,k]=len(nd)+1; nd.append((X[i],Y[j],Z[k]))
    nd=np.array(nd); el=[]
    for k in range(0,2*nz,2):
        for j in range(0,2*ny,2):
            for i in range(0,2*nx,2):
                c=lambda a,b,e:I[i+a,j+b,k+e]
                el.append([c(0,0,0),c(2,0,0),c(2,2,0),c(0,2,0),c(0,0,2),c(2,0,2),c(2,2,2),c(0,2,2),c(1,0,0),c(2,1,0),c(1,2,0),c(0,1,0),c(1,0,2),c(2,1,2),c(1,2,2),c(0,1,2),c(0,0,1),c(2,0,1),c(2,2,1),c(0,2,1)])
    q=lambda e:nd[np.array(e)-1]; top=[n for n,e in enumerate(el) if abs(q(e)[:,2].max()-t)<1e-9 and abs(q(e)[:8,0].mean()-A/2)<P/2 and abs(q(e)[:8,1].mean()-B/2)<P/2]
    ar=sum(np.ptp(q(el[n])[:,0])*np.ptp(q(el[n])[:,1]) for n in top); rim=(nd[:,0]<1e-9)|(nd[:,0]>A-1e-9)|(nd[:,1]<1e-9)|(nd[:,1]>B-1e-9); fix=np.nonzero(rim if edge=="clamped" else rim&(np.abs(nd[:,2])<1e-9))[0]+1
    with open(d+"/p.inp","w") as o:
        o.write("*NODE,NSET=ALL\n"); [o.write(f"{n+1},{x:.6f},{y:.6f},{z:.6f}\n") for n,(x,y,z) in enumerate(nd)]; o.write("*ELEMENT,TYPE=C3D20R,ELSET=E\n"); [o.write(f"{n+1},"+",".join(map(str,e[:15]))+",\n"+",".join(map(str,e[15:]))+"\n") for n,e in enumerate(el)]
        o.write(f"*MATERIAL,NAME=PC\n*ELASTIC\n{E},.38\n*SOLID SECTION,ELSET=E,MATERIAL=PC\n*BOUNDARY\n"); [o.write(f"{n},{'1,3' if edge=='clamped' else '3,3'}\n") for n in fix]
        if edge!="clamped": o.write(f"{I[0,0,0]},1,2\n{I[2*nx,0,0]},2,2\n")
        o.write("*STEP,NLGEOM,INC=60\n*STATIC\n.2,1.\n*DLOAD\n"); [o.write(f"{n+1},P2,{F/ar:.6f}\n") for n in top]; o.write("*NODE PRINT,NSET=ALL,FREQUENCY=99\nU\n*EL PRINT,ELSET=E,FREQUENCY=99\nS\n*END STEP\n")
    r=subprocess.run(["ccx","-i","p"],cwd=d,capture_output=True,text=True); assert "Job finished" in r.stdout,r.stdout[-600:]
    w=0; s_=0; m=None
    for l in open(d+"/p.dat"):
        s=l.split()
        if l.lstrip().startswith("displacements"): m="u"; w=0
        elif l.lstrip().startswith("stresses"): m="s"; s_=0
        elif m=="u" and len(s)==4: w=min(w,float(s[3]))
        elif m=="s" and len(s)==8: a=[float(v) for v in s[2:]]; s_=max(s_,(.5*((a[0]-a[1])**2+(a[1]-a[2])**2+(a[2]-a[0])**2)+3*(a[3]**2+a[4]**2+a[5]**2))**.5)
    shutil.rmtree(d); return dict(thick=t,E=E,edge=edge,elements=len(el),pressed_mm2=round(float(ar)),sinks_mm=round(-w,2),stress_MPa=round(s_,1))
if __name__=="__main__":
    R=[]
    for t in(1.2,1.5,2.0):
        for E in(2300.,1900.):
            for e in("clamped","held up only"): R.append(run(t,E,e,15,24,2)); print(R[-1],flush=True)
    for n in((9,16,1),(21,40,3)): R.append(run(2.,2300.,"clamped",*n)); print("mesh",R[-1],flush=True)
    json.dump(dict(what=__doc__,rows=R),open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"pane.json"),"w"),indent=1)
