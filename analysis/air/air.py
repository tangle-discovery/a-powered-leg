"""The air every case uses, and the check that the solver really uses it.
   python air.py <case folder>      builds two cells, 20 and 80 C, with that case's own gas file, runs the case's own solver for one step, reads back Cp, Cv, mu, k, Pr. Stops (exit 1) if k, mu or Pr is more than 2 % off the table
Table: Kadoya, Matsunaga, Nagashima 1985, Tables 6 and 12, row 0.1 MPa, https://srd.nist.gov/JPCRD/jpcrd283.pdf. Cp 1007 J/kgK: handbook, constant (it moves 0.3 % between 20 and 100 C).
Why this check exists: a first gas law (sutherland with incompressiblePerfectGas) made the air conduct 26 % too well, and the still-air experiment, solved with another law, could not see it. The warm tube did."""
import sys,os,re,json,shutil,subprocess; import numpy as np
T=np.array([250.,300,350,400,450,500]); MU=np.array([16.06,18.57,20.90,23.10,25.17,27.13])*1e-6; K=np.array([22.41,26.23,29.84,33.28,36.56,39.71])*1e-3; CP=1007.; RG=8314.46/28.96
_t=np.linspace(280,400,61); PR=np.polyfit(_t,1e5/RG/_t,4)[::-1]      # density at 1 bar, 280 to 400 K
PM,PK=(np.polyfit(T,y,3)[::-1] for y in(MU,K))
mu=lambda t:np.polyval(PM[::-1],t); k=lambda t:np.polyval(PK[::-1],t); rho=lambda t,p=1e5:p/RG/t
def gas(still=False):
    """still: density follows the temperature alone, at 1 bar (for settled states of slow air, where the ideal gas tears the first steps apart)"""
    c=lambda p:"( "+" ".join(f"{x:.9e}" for x in list(p)+[0.]*(8-len(p)))+" )"
    return f"thermoType {{ type heRhoThermo; mixture pureMixture; transport polynomial; thermo hPolynomial; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }}\nmixture {{ specie {{ molWeight 28.96; }} thermodynamics {{ Hf 0; Sf 0; CpCoeffs<8> {c([CP])}; }} transport {{ muCoeffs<8> {c(PM)}; kappaCoeffs<8> {c(PK)}; }} }}\ndpdt no;\n".replace(*(("equationOfState perfectGas","equationOfState icoPolynomial") if still else ("",""))).replace(*(("thermodynamics {",f"equationOfState {{ rhoCoeffs<8> {c(PR)}; }} thermodynamics {{") if still else ("","")))
def check(d):
    import case; H=os.path.dirname(os.path.abspath(__file__)); t=os.path.join(os.path.abspath(d),"gascheck"); shutil.rmtree(t,ignore_errors=True); case.common(t,"laminar",end=1e-6,dt=1e-6,maxdt=1e-6,extra=" props { type writeObjects; libs (utilityFunctionObjects); objects (thermo:mu thermo:alpha thermo:psi h); writeOption anyWrite; writeControl writeTime; }")
    shutil.copy(d+"/constant/thermophysicalProperties",t+"/constant/"); p=t+"/system/controlDict"; s=open(p).read().replace("writeFormat binary","writeFormat ascii").replace("writePrecision 8","writePrecision 12"); s=re.sub(r"heat \{.*?\}","",s,flags=re.S); open(p,"w").write(s)
    case.w(t,"system/blockMeshDict","dictionary","scale .01;\nvertices ((0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 1) (2 0 1) (2 1 1) (0 1 1)); blocks (hex (0 1 2 3 4 5 6 7) (2 1 1) simpleGrading (1 1 1)); edges (); boundary ( all { type wall; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); } );\n")
    case.field(t,"U",case.DU,"(0 0 0)",{"all":"type noSlip;"}); case.field(t,"T",case.DT,300,{"all":"type zeroGradient;"}); case.field(t,"p_rgh",case.DP,1e5,{"all":"type fixedFluxPressure; value uniform 1e5;"}); case.field(t,"p",case.DP,1e5,{"all":"type calculated; value uniform 1e5;"})
    f=t+"/0/T"; s=open(f).read().replace("internalField uniform 300;","internalField nonuniform List<scalar> 2(293.15 353.15);"); open(f,"w").write(s)
    for c in("blockMesh","buoyantPimpleFoam"):
        r=subprocess.run([H+"/foam.sh",t,c],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if r.returncode: print(r.stdout[-1500:]); sys.exit("gas check: "+c+" failed")
    n=[x for x in os.listdir(t) if re.match(r"^[0-9]",x) and float(x)>0][0]
    def F(q):
        x=open(f"{t}/{n}/{q}").read(); m=re.search(r"internalField\s+nonuniform List<scalar>\s*2\s*\(([^)]*)\)",x); return np.array(m.group(1).split(),float) if m else np.full(2,float(re.search(r"internalField\s+uniform\s+([^;\s]+)",x).group(1)))
    te,m,a,psi,h=F("T"),F("thermo:mu"),F("thermo:alpha"),F("thermo:psi"),F("h"); cp=(h[1]-h[0])/(te[1]-te[0]); kk=a*cp; R=np.where(psi>0,1/np.maximum(psi*te,1e-30),0.); bad=False; o=[]
    for i in(0,1):
        q=te[i]; ref=(float(np.interp(q,T,MU)),float(np.interp(q,T,K))); pr=m[i]*cp/kk[i]; prr=ref[0]*CP/ref[1]; e=[100*(x/y-1) for x,y in((m[i],ref[0]),(kk[i],ref[1]),(pr,prr))]; bad|=max(map(abs,e))>2; o.append(dict(T_C=round(q-273.15,1),Cp=round(cp,1),Cv=round(cp-R[i],1),mu=float(f"{m[i]:.4g}"),k=round(float(kk[i]),5),Pr=round(float(pr),4),off_pct=dict(mu=round(e[0],2),k=round(e[1],2),Pr=round(e[2],2))))
        print("gas",json.dumps(o[-1]))
    json.dump(o,open(d+"/gas.json","w")); shutil.rmtree(t)
    if bad: sys.exit("gas check: the solver's air is more than 2 % off the table; not run")
if __name__=="__main__": sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode=True; check(os.path.abspath(sys.argv[1]))
