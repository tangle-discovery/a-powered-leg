"""Writes OpenFOAM v2412 case folders. One solver (buoyantPimpleFoam), one set of schemes and one set of solver settings for the two published experiments and for the leg.
   python case.py annulus|cylinder|leg <folder> key=value ...        the keys are the arguments of the three functions below"""
import sys,os,json; from math import *
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import air
H=os.path.dirname(os.path.abspath(__file__))
HEAD="FoamFile {{ version 2.0; format ascii; class {c}; object {o}; }}\n"
def w(d,p,c,t):
    q=os.path.join(d,p); os.makedirs(os.path.dirname(q),exist_ok=True); open(q,"w").write(HEAD.format(c=c,o=os.path.basename(p))+t)
SCHEMES="""ddtSchemes { default Euler; }
gradSchemes { default cellLimited Gauss linear 1; }
divSchemes { default none; div(phi,U) Gauss linearUpwindV grad(U); div(phi,h) Gauss linearUpwind grad(h); div(phi,K) Gauss linear; div(phi,k) Gauss limitedLinear 1; div(phi,omega) Gauss limitedLinear 1; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist { method meshWave; }
"""
SOLVE="""solvers {{
 "rho.*" {{ solver diagonal; }}
 p_rgh {{ solver PCG; preconditioner DIC; tolerance 1e-7; relTol 0.02; }}
 p_rghFinal {{ $p_rgh; relTol 0.005; }}
 "(U|h|k|omega)" {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0.05; }}
 "(U|h|k|omega)Final" {{ $U; relTol 0.01; }}
}}
PIMPLE {{ momentumPredictor yes; nOuterCorrectors {outer}; nCorrectors 2; nNonOrthogonalCorrectors {nno}; pRefCell 0; pRefValue 1e5; }}
relaxationFactors {{ equations {{ ".*" 1; }} }}
"""
def common(d,turb,g=9.81,end=10.,dt=1e-3,co=2.,write=None,outer=1,nno=1,avg=None,maxdt=.02,extra=""):
    w(d,"system/fvSchemes","dictionary",SCHEMES); w(d,"system/fvSolution","dictionary",SOLVE.format(outer=outer,nno=nno).replace("solver PCG; preconditioner DIC;","solver GAMG; smoother DICGaussSeidel; nCellsInCoarsestLevel 200;" if os.environ.get("AIR_GAMG") else "solver PCG; preconditioner DIC;",1))
    w(d,"constant/g","uniformDimensionedVectorField",f"dimensions [0 1 -2 0 0 0 0]; value (0 0 {-g});\n")
    w(d,"constant/turbulenceProperties","dictionary","simulationType laminar;\n" if turb=="laminar" else "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n")
    w(d,"constant/thermophysicalProperties","dictionary",air.gas())
    av=f" mean {{ type fieldAverage; libs (fieldFunctionObjects); timeStart {avg}; writeControl writeTime; fields ( U {{ mean on; prime2Mean off; base time; }} T {{ mean on; prime2Mean off; base time; }} wallHeatFlux {{ mean on; prime2Mean off; base time; }} ); }}" if avg is not None else ""
    w(d,"system/controlDict","dictionary",f"application buoyantPimpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {end}; deltaT {dt}; writeControl adjustableRunTime; writeInterval {write or end}; purgeWrite 2; writeFormat binary; writePrecision 8; timeFormat general; runTimeModifiable yes; adjustTimeStep yes; maxCo {co}; maxDeltaT {maxdt};\nfunctions {{ heat {{ type wallHeatFlux; libs (fieldFunctionObjects); writeControl writeTime; executeControl timeStep; executeInterval 5; log no; }}{av}{extra} }}\n")
def dec(d,n): w(d,"system/decomposeParDict","dictionary",f"numberOfSubdomains {n}; method scotch;\n")
def field(d,n,dim,val,b): w(d,"0/"+n,"volVectorField" if n=="U" else "volScalarField",f"dimensions {dim}; internalField uniform {val};\nboundaryField {{\n"+"".join(f' {k if k[0]!="~" else chr(34)+k[1:]+chr(34)} {{ {v} }}\n' for k,v in b.items())+"}\n")
DP,DU,DT="[1 -1 -2 0 0 0 0]","[0 1 -1 0 0 0 0]","[0 0 0 1 0 0 0]"; DK,DO,DN,DA="[0 2 -2 0 0 0 0]","[0 0 -1 0 0 0 0]","[0 2 -1 0 0 0 0]","[1 -1 -1 0 0 0 0]"
def turbf(d,walls,opens,k,om):
    """opens: {patch: text for fixed or inletOutlet}, VAL stands for the value"""
    E=lambda v:{p:t.replace("VAL",str(v)) for p,t in opens.items()}
    field(d,"k",DK,k,{**E(k),**{p:"type fixedValue; value uniform 1e-9;" for p in walls}}); field(d,"omega",DO,om,{**E(om),**{p:f"type omegaWallFunction; value uniform {om};" for p in walls}})
    c={p:t if "empty" in t or "cyclic" in t else "type calculated; value uniform 0;" for p,t in opens.items()}
    for n,q in(("nut",DN),("alphat",DA)): field(d,n,q,0,{**c,**{p:"type fixedValue; value uniform 0;" for p in walls}})
# ---------------------------------------------------------------- experiment 0: the square box, one side warm, the other cool (the standard number test)
def box(d,Ra=1e5,N=40,dT=8.,L=.02,Tm=328.15,end=14.,co=2.,outer=1):
    """gravity is set to give Ra, so the box stays small and the difference a few K"""
    rho,k=float(air.rho(Tm)),float(air.k(Tm)); nu=float(air.mu(Tm))/rho; al=k/rho/1007; g=Ra*nu*al*Tm/dT/L**3; t=L/20; N=int(N)
    w(d,"system/blockMeshDict","dictionary",f"scale 1;\nvertices ((0 0 0) ({L} 0 0) ({L} {t} 0) (0 {t} 0) (0 0 {L}) ({L} 0 {L}) ({L} {t} {L}) (0 {t} {L}));\nblocks (hex (0 1 2 3 4 5 6 7) ({N} 1 {N}) simpleGrading (1 1 1));\nedges ();\nboundary ( warm {{ type wall; faces ((0 4 7 3)); }} cool {{ type wall; faces ((1 2 6 5)); }} level {{ type wall; faces ((0 3 2 1) (4 5 6 7)); }} thin {{ type empty; faces ((0 1 5 4) (3 7 6 2)); }} );\n")
    common(d,"laminar",g=g,end=end,dt=1e-3,co=co,outer=int(outer)); S={"thin":"type empty;"}; W="~(warm|cool|level)"
    field(d,"U",DU,"(0 0 0)",{**S,W:"type noSlip;"}); field(d,"T",DT,Tm,{**S,"warm":f"type fixedValue; value uniform {Tm+dT/2};","cool":f"type fixedValue; value uniform {Tm-dT/2};","level":"type zeroGradient;"}); field(d,"p_rgh",DP,1e5,{**S,W:"type fixedFluxPressure; value uniform 1e5;"}); field(d,"p",DP,1e5,{**S,W:"type calculated; value uniform 1e5;"})
    json.dump(dict(box=1,RaL=Ra,N=N,dT=dT,L=L,g=g,Q_conduction_W=k*dT*t),open(d+"/case.json","w"))
# ---------------------------------------------------------------- experiment 1: air between two level cylinders (Kuehn and Goldstein), half of it
def annulus(d,Ra=4.7e4,cell=1.77,ratio=2.6,dT=40.,Tm=328.15,end=20.,co=1.):
    rho,k=float(air.rho(Tm)),float(air.k(Tm)); nu=float(air.mu(Tm))/rho; al=k/rho/1007
    L=(Ra*nu*al*Tm/9.81/dT)**(1/3); ri=L/(ratio-1); ro=ratio*ri; n=max(4,round(L*1000/cell)); m=round(pi/2*(ri+ro)/2*1000/cell); t=.001
    p=lambda r,a,y:f"({r*cos(a):.8f} {y} {r*sin(a):.8f})"; v=[]; A=(-pi/2,0,pi/2)
    for y in(t,0): v+=[p(r,a,y) for a in A for r in(ri,ro)]
    b=lambda i:f"hex ({2*i} {2*i+1} {2*i+3} {2*i+2} {2*i+6} {2*i+7} {2*i+9} {2*i+8}) ({n} {m} 1) simpleGrading (1 1 1)"
    e="".join(f"arc {2*i+q+6*s} {2*i+2+q+6*s} {p((ri,ro)[q],-pi/4+i*pi/2,(t,0)[s])}\n" for i in(0,1) for q in(0,1) for s in(0,1))
    # y is the thin direction; x to the right of the symmetry plane, z up
    w(d,"system/blockMeshDict","dictionary",f"scale 1;\nvertices ( {' '.join(v)} );\nblocks ( {b(0)} {b(1)} );\nedges ( {e} );\nboundary ( inner {{ type wall; faces ((0 2 8 6) (2 4 10 8)); }} outer {{ type wall; faces ((1 3 9 7) (3 5 11 9)); }} mid {{ type symmetryPlane; faces ((0 1 7 6) (4 5 11 10)); }} thin {{ type empty; faces ((0 1 3 2) (2 3 5 4) (6 7 9 8) (8 9 11 10)); }} );\n")
    common(d,"laminar",end=end,dt=2e-3,co=co,avg=end*.75); S={"mid":"type symmetryPlane;","thin":"type empty;"}
    field(d,"U",DU,"(0 0 0)",{**S,"~(inner|outer)":"type noSlip;"}); field(d,"T",DT,Tm,{**S,"inner":f"type fixedValue; value uniform {Tm+dT/2};","outer":f"type fixedValue; value uniform {Tm-dT/2};"})
    field(d,"p_rgh",DP,1e5,{**S,"~(inner|outer)":"type fixedFluxPressure; value uniform 1e5;"}); field(d,"p",DP,1e5,{**S,"~(inner|outer)":"type calculated; value uniform 1e5;"})
    json.dump(dict(Ra=Ra,L_mm=L*1e3,cells_across=n,cell_mm=L*1e3/n,k_mean=k,dT=dT,ratio=ratio,Q_conduction_W=k*dT*pi/log(ratio)*t),open(d+"/case.json","w"))
# ---------------------------------------------------------------- experiment 2: air across one cylinder (Schmidt and Wenner), one sheet of cells, whole circle
def cylinder(d,D=.1,V=3.02,n=3,cell=1.77,Tw=373.,Ta=293.75,end=None,co=2.,I=.01,far=8.,turb="laminar",span=0.,first=0.):
    """span: 0 for one sheet of cells, else the length of cylinder in diameters, ends joined to each other. first: height of the cell on the wall, mm (0: as the others); from there cells grow by a quarter each"""
    r=D/2; R=far*D; n1=round(2*pi*r*1000/cell/4); h=cell/1000; ny=max(1,round(span*D/h)); t=span*D if span else .002; near=.5*D; nr=round(near/h); G1="1"
    if first: a=first/1000; m=max(2,round(log(h/a)/log(1.25))+1); g=(h/a)**(1/(m-1)); la=a*(g**m-1)/(g-1); m2=round((near-la)/h); nr=m+m2; G1=f"(({la/near:.5f} {m/nr:.5f} {h/a:.4f}) ({1-la/near:.5f} {m2/nr:.5f} 1))"
    n2=round(log(1+(R-r-near)*.08/h)/log(1.08)); gr=1.08**n2; v=[]; e=""
    rs=(r,r+near,R); A=[pi/4+i*pi/2 for i in range(4)]; p=lambda q,a,y:f"({q*cos(a):.8f} {y} {q*sin(a):.8f})"
    for y in(t,0): v+=[p(q,a,y) for a in A for q in rs]
    ix=lambda i,q,s:(i%4)*3+q+12*s; bl="";inn=[];thin=([],[]);far_=[]
    for i in range(4):
        for q in(0,1):
            bl+=f"hex ({ix(i,q,0)} {ix(i,q+1,0)} {ix(i+1,q+1,0)} {ix(i+1,q,0)} {ix(i,q,1)} {ix(i,q+1,1)} {ix(i+1,q+1,1)} {ix(i+1,q,1)}) ({(nr,n2)[q]} {n1} {ny}) simpleGrading ({(G1,gr)[q]} 1 1)\n"
            [thin[s].append(f"({ix(i,q,s)} {ix(i,q+1,s)} {ix(i+1,q+1,s)} {ix(i+1,q,s)})") for s in(0,1)]
        for q in range(3):
            for s in(0,1): e+=f"arc {ix(i,q,s)} {ix(i+1,q,s)} {p(rs[q],A[i]+pi/4,(t,0)[s])}\n"
        inn.append(f"({ix(i,0,0)} {ix(i+1,0,0)} {ix(i+1,0,1)} {ix(i,0,1)})"); far_.append(f"({ix(i,2,0)} {ix(i+1,2,0)} {ix(i+1,2,1)} {ix(i,2,1)})")
    J=" ".join; ends=f"thin0 {{ type cyclic; neighbourPatch thin1; faces ({J(thin[0])}); }} thin1 {{ type cyclic; neighbourPatch thin0; faces ({J(thin[1])}); }}" if span else f"thin {{ type empty; faces ({J(thin[0]+thin[1])}); }}"
    TH={"~thin.*":"type cyclic;"} if span else {"thin":"type empty;"}; w(d,"system/blockMeshDict","dictionary",f"scale 1;\nvertices ( {J(v)} );\nblocks ( {bl} );\nedges ( {e} );\nboundary ( cylinder {{ type wall; faces ({J(inn)}); }} far {{ type patch; faces ({J(far_)}); }} {ends} );\n")
    end=end or (40 if span else 60)*D/V; dec(d,n); common(d,turb,end=end,dt=h/V/4,co=co,avg=end*.5); k=1.5*(I*V)**2; om=k/(5*1.6e-5)      # wind along -x, as on the leg
    field(d,"U",DU,f"({-V} 0 {.02*V})",{**TH,"cylinder":"type noSlip;","far":f"type freestreamVelocity; freestreamValue uniform ({-V} 0 0);"})
    field(d,"p_rgh",DP,1e5,{**TH,"cylinder":"type fixedFluxPressure; value uniform 1e5;","far":"type freestreamPressure; freestreamValue uniform 1e5;"}); field(d,"p",DP,1e5,{**TH,"~(cylinder|far)":"type calculated; value uniform 1e5;"})
    field(d,"T",DT,Ta,{**TH,"cylinder":f"type fixedValue; value uniform {Tw};","far":f"type inletOutlet; inletValue uniform {Ta}; value uniform {Ta};"})
    if turb!="laminar": turbf(d,["cylinder"],{**TH,"far":"type inletOutlet; inletValue uniform VAL; value uniform VAL;"},k,om)
    json.dump(dict(D=D,V=V,cell_mm=cell,first_mm=first or cell,span=span,Tw=Tw,Ta=Ta,thick=t,end=end,turb=turb,Re=V*D/1.94e-5,k_paper=.0241*4186.8/3600),open(d+"/case.json","w"))
# ---------------------------------------------------------------- experiment 3: air pushed and drawn up a warm narrow passage at once (Hallman, vertical tube, even wall heat)
def tube(d,Ra=400.,Re=300.,D=.03,cell=1.77,LD=16.,Tm=328.15,end=None):
    """Ra and Re at the temperature Tm of the inlet; further up the air is warmer, so the reader works them out again on the spot"""
    rho,k=float(air.rho(Tm)),float(air.k(Tm)); nu=float(air.mu(Tm))/rho; al=k/rho/1007; u=Re*nu/D; A=Ra*16*nu*al/(9.81/Tm*D**4); q=A*rho*1007*u*D/4; L=LD*D; n=max(3,round(D/2*1000/cell)); m=round(L*1000/cell/2); a=radians(2.5); r=D/2; c,s=r*cos(a),r*sin(a)
    w(d,"system/blockMeshDict","dictionary",f"scale 1;\nvertices ( (0 0 0) ({c} {-s} 0) ({c} {s} 0) (0 0 {L}) ({c} {-s} {L}) ({c} {s} {L}) );\nblocks ( hex (0 1 2 0 3 4 5 3) ({n} 1 {m}) simpleGrading (1 1 1) );\nedges ();\ndefaultPatch {{ name axis; type empty; }}\nboundary ( tube {{ type wall; faces ((1 2 5 4)); }} in {{ type patch; faces ((0 2 1 0)); }} out {{ type patch; faces ((3 4 5 3)); }} w1 {{ type wedge; faces ((0 1 4 3)); }} w2 {{ type wedge; faces ((0 3 5 2)); }} );\n")
    end=end or 4*L/u; common(d,"laminar",end=end,dt=1e-3,co=2.,maxdt=.05); S={"~w.":"type wedge;","axis":"type empty;"}
    field(d,"U",DU,f"(0 0 {u})",{**S,"tube":"type noSlip;","in":f"type fixedValue; value uniform (0 0 {u});","out":"type pressureInletOutletVelocity; value uniform (0 0 0);"}); field(d,"T",DT,Tm,{**S,"tube":f"type externalWallHeatFluxTemperature; mode flux; q uniform {q}; kappaMethod fluidThermo; value uniform {Tm};","in":f"type fixedValue; value uniform {Tm};","out":f"type inletOutlet; inletValue uniform {Tm}; value uniform {Tm};"})
    field(d,"p_rgh",DP,1e5,{**S,"~(tube|in)":"type fixedFluxPressure; value uniform 1e5;","out":"type fixedValue; value uniform 1e5;"}); field(d,"p",DP,1e5,{**S,"~(tube|in|out)":"type calculated; value uniform 1e5;"})
    json.dump(dict(Ra=Ra,Re=Re,D=D,L=L,cell_mm=r/n*1000,cells_across=2*n,u=u,q=q,k=k,A=A,Tin=Tm),open(d+"/case.json","w"))
# ---------------------------------------------------------------- the leg
def wall_C(f,case):
    """wall temperatures, C: a flat {surface_C} file, or analysis/leg2/heat_walls.json. What the heat sum does not name gets a value from its neighbours, listed here"""
    d=json.load(open(f))
    if "cases" not in d: return d.get("surface_C",d)
    c=d["cases"][case]; T={k:v["T_C"] for k,v in c["walls"].items()}; r=c["room_C"]; fr=T["frame"]; ai=c["expected_inside_air_C"]; co=T["shin_lower"]
    T.update(knee_head=(fr+r)/2,ankle_block=(fr+r)/2,knee_rod=(T["knee_motor"]+ai)/2,ankle_rod=(T["ankle_motor"]+ai)/2,main_board=T["battery"],knee_board=T["battery"],loom=ai,foot=r,socket=r,knee_cap=co,knee_cap_inside=co,ankle_gaiter=co,ankle_gaiter_inside=co); return T
def leg(d,geo="",cell=1.77,V=0.,temps="",end=None,n=3,co=5.,Ta=303.15,I=.01):
    """V: wind from the front, m/s (0: still air, laminar). temps: json with surface_C, one temperature a surface"""
    G=json.load(open(geo+"/geom.json")); S=[k for k,v in G["surfaces"].items() if v["skin_in_air_cm2"]>0]; T=wall_C(temps,"still" if V==0 else "walking"); h=cell/1000; B=16*h
    nx,ny,nz=(round(q/B) for q in(1.05,.8,1.35)); x1=.42; x0=x1-nx*B; y1=ny*B/2; z0=-.002; z1=z0+nz*B
    f=["(0 3 2 1)","(4 5 6 7)","(0 4 7 3)","(1 2 6 5)","(0 1 5 4)","(3 7 6 2)"]
    w(d,"system/blockMeshDict","dictionary",f"scale 1;\nvertices ( ({x0} {-y1} {z0}) ({x1} {-y1} {z0}) ({x1} {y1} {z0}) ({x0} {y1} {z0}) ({x0} {-y1} {z1}) ({x1} {-y1} {z1}) ({x1} {y1} {z1}) ({x0} {y1} {z1}) );\nblocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );\nedges ();\nboundary ( floor {{ type {'wall' if V==0 else 'patch'}; faces ({f[0]}); }} top {{ type patch; faces ({f[1]}); }} back {{ type patch; faces ({f[2]}); }} front {{ type patch; faces ({f[3]}); }} sides {{ type patch; faces ({f[4]} {f[5]}); }} );\n")
    dec(d,n); lv={k:4 for k in S}; lv.update(foot=2,socket=2)
    reg=" ".join(f"{k} {{ level ({lv[k]} {lv[k]}); patchInfo {{ type wall; }} }}" for k in S); names=" ".join(f"{k} {{ name {k}; }}" for k in S)
    w(d,"system/snappyHexMeshDict","dictionary",f"""castellatedMesh true; snap true; addLayers false;
geometry {{ leg.obj {{ type triSurfaceMesh; name leg; regions {{ {names} }} }} shank {{ type searchableBox; min (-0.085 -0.06 0.08); max (0.065 0.06 0.56); }} around {{ type searchableBox; min (-0.16 -0.12 0.0); max (0.13 0.12 0.75); }} }}
castellatedMeshControls {{ maxLocalCells 4000000; maxGlobalCells 6000000; minRefinementCells 10; maxLoadUnbalance 0.2; nCellsBetweenLevels 2; features (); refinementSurfaces {{ leg {{ level (2 4); regions {{ {reg} }} }} }} resolveFeatureAngle 180; refinementRegions {{ shank {{ mode inside; levels ((1 3)); }} around {{ mode inside; levels ((1 1)); }} }} locationInMesh (0.3111 0.2513 1.0117); allowFreeStandingZoneFaces false; }}
snapControls {{ nSmoothPatch 3; tolerance 2.0; nSolveIter 40; nRelaxIter 5; }}
addLayersControls {{ relativeSizes true; layers {{ }} expansionRatio 1; finalLayerThickness 0.3; minThickness 0.1; nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 10; }}
meshQualityControls {{ maxNonOrtho 65; maxBoundarySkewness 10; maxInternalSkewness 4; maxConcave 80; minVol 1e-16; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }}
mergeTolerance 1e-6;
""")
    end=end or (9. if V==0 else max(3.,1.5/V)); common(d,"laminar" if V==0 else "kOmegaSST",end=end,dt=5e-4,co=co,avg=end*(.6 if V==0 else .5),maxdt=.03,write=end/4,nno=1)
    walls=S+(["floor"] if V==0 else []); wl="~("+"|".join(walls)+")"; Tb={k:f"type fixedValue; value uniform {T.get(k,Ta-273.15)+273.15};" for k in S}
    io=lambda v:f"type inletOutlet; inletValue uniform {v}; value uniform {v};"
    if V==0:
        op="~(top|back|front|sides)"; field(d,"U",DU,"(0 0 0)",{wl:"type noSlip;",op:"type pressureInletOutletVelocity; value uniform (0 0 0);"}); field(d,"p_rgh",DP,1e5,{wl:"type fixedFluxPressure; value uniform 1e5;",op:"type totalPressure; p0 uniform 1e5; rho rho; psi none; gamma 1; value uniform 1e5;"})
        field(d,"T",DT,Ta,{**Tb,"floor":f"type fixedValue; value uniform {Ta};",op:io(Ta)}); field(d,"p",DP,1e5,{"~.*":"type calculated; value uniform 1e5;"})
    else:
        sl="~(top|sides|floor)"; u=f"({-V} 0 0)"; field(d,"U",DU,u,{wl:"type noSlip;","front":f"type fixedValue; value uniform {u};","back":"type pressureInletOutletVelocity; value uniform (0 0 0);",sl:"type slip;"}); field(d,"p_rgh",DP,1e5,{wl:"type fixedFluxPressure; value uniform 1e5;","front":"type fixedFluxPressure; value uniform 1e5;","back":"type fixedValue; value uniform 1e5;",sl:"type fixedFluxPressure; value uniform 1e5;"})
        field(d,"T",DT,Ta,{**Tb,"front":f"type fixedValue; value uniform {Ta};","back":io(Ta),sl:"type zeroGradient;"}); field(d,"p",DP,1e5,{"~.*":"type calculated; value uniform 1e5;"}); k=1.5*(I*V)**2; turbf(d,[wl],{"front":"type fixedValue; value uniform VAL;","back":"type inletOutlet; inletValue uniform VAL; value uniform VAL;",sl:"type zeroGradient;"},k,k/(5*1.6e-5))
    os.makedirs(d+"/constant/triSurface",exist_ok=True); q=d+"/constant/triSurface/leg.obj"; os.path.lexists(q) and os.remove(q); os.symlink(os.path.abspath(geo)+"/leg.obj",q)
    json.dump(dict(cell_mm=cell,V=V,Ta_C=Ta-273.15,surface_C={k:T.get(k,Ta-273.15) for k in S},geometry=os.path.basename(geo.rstrip("/")),end=end),open(d+"/case.json","w"),indent=1)
# ---------------------------------------------------------------- the leg, only the air inside its cover
def inside(d,geo="",cell=1.77,Vp=0.,temps="",state="",end=None,n=3,co=5.,Ta=303.15):
    """The air between the outline (skin.py) and the parts. Where the outline meets no solid it is an opening: outside pressure plus what a wind of Vp m/s makes there, by the measured curve round a cylinder.
    Vp 0: only warm air rising drives it. state: still or walking, picks the wall temperatures. The outside of the shells is not solved here; its film is measured (skin.film)"""
    G=json.load(open(geo+"/geom.json")); S=[k for k,v in G["surfaces"].items() if v["skin_in_air_cm2"]>0]; T=wall_C(temps,state or ("walking" if Vp else "still")); h=cell/1000; P=json.load(open(geo+"/point.json"))["point_mm"]
    lo=(-.1,-.075,.0953); N=[ceil(q/h) for q in(.18,.15,.41)]; hi=[a+m*h for a,m in zip(lo,N)]; v=" ".join(f"({x} {y} {z})" for z in(lo[2],hi[2]) for x,y in((lo[0],lo[1]),(hi[0],lo[1]),(hi[0],hi[1]),(lo[0],hi[1])))
    w(d,"system/blockMeshDict","dictionary",f"scale 1;\nvertices ( {v} );\nblocks ( hex (0 1 2 3 4 5 6 7) ({N[0]} {N[1]} {N[2]}) simpleGrading (1 1 1) );\nedges ();\nboundary ( box {{ type patch; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }} );\n")
    dec(d,n); leg(d+"/tmp",geo=geo,cell=cell,temps=temps,n=n); s=open(d+"/tmp/system/snappyHexMeshDict").read(); import re,shutil; shutil.rmtree(d+"/tmp")
    s=s.replace("geometry { leg.obj","geometry { skin.obj { type triSurfaceMesh; name skin; regions { opening { name opening; } } } leg.obj"); s=re.sub(r"shank \{ type.*?\} around \{ type.*?\}","",s); s=re.sub(r"refinementRegions \{.*?\} \}","refinementRegions { }",s); s=re.sub(r"level \(\d \d\)","level (0 0)",s); s=s.replace("refinementSurfaces { leg","refinementSurfaces { skin { level (0 0); patchInfo { type patch; } } leg"); s=re.sub(r"locationInMesh \([^)]*\)",f"locationInMesh ({P[0]/1000+1.1e-5} {P[1]/1000+1.3e-5} {P[2]/1000+1.7e-5})",s); f=geo+"/tree/v2/vents.json"; V=[q for q in json.load(open(f))["vents"] if min(q["width"],q["length"])<8] if os.path.exists(f) else []      # narrow slots: four cells or more across
    bx=" ".join(f"slot{i} {{ type searchableBox; min ({(q['at'][0]-5)/1000} {(q['at'][1]-q['length']/2-2)/1000} {(q['at'][2]-q['width']/2-1.5)/1000}); max ({(q['at'][0]+5)/1000} {(q['at'][1]+q['length']/2+2)/1000} {(q['at'][2]+q['width']/2+1.5)/1000}); }}" for i,q in enumerate(V)); s=s.replace("geometry { skin.obj","geometry { "+bx+" skin.obj").replace("refinementRegions { }","refinementRegions { "+" ".join(f"slot{i} {{ mode inside; levels ((1 2)); }}" for i in range(len(V)))+" }")
    open(d+"/system/snappyHexMeshDict","w").write(s)
    end=end or 9.; common(d,"laminar",end=end,dt=5e-4,co=co,avg=end*.6,maxdt=.03,write=end/4)
    os.makedirs(d+"/constant/triSurface",exist_ok=True)
    for f in("leg.obj","skin.obj"):
        q=d+"/constant/triSurface/"+f; os.path.lexists(q) and os.remove(q); os.symlink(os.path.abspath(geo)+"/"+f,q)
    json.dump(dict(kind="inside",cell_mm=cell,V=Vp,Vp=Vp,Ta_C=Ta-273.15,surface_C={k:T.get(k,Ta-273.15) for k in S},geometry=os.path.basename(geo.rstrip("/")),end=end),open(d+"/case.json","w"),indent=1)
def openings(d):
    """after the mesh: starting fields, with the outside pressure face by face"""
    import pyvista as pv,numpy as np,skin; c=json.load(open(d+"/case.json")); Ta=c["Ta_C"]+273.15; b=open(d+"/constant/polyMesh/boundary","rb").read().decode("latin1"); import re; P=[p for p,n in re.findall(r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);",b) if int(n)>0]; W=[p for p in P if p not in("opening","box")]
    geo=os.path.join(os.path.dirname(os.path.abspath(d)),c["geometry"]); sys.path.insert(0,geo+"/tree/v2"); sys.dont_write_bytecode=True; import layout as L
    I="(0 0 0)"; op="opening"; wl="~("+"|".join(W)+")"
    def put(p0): 
        field(d,"U",DU,I,{wl:"type noSlip;",op:"type pressureInletOutletVelocity; value uniform (0 0 0);"}); field(d,"p_rgh",DP,1e5,{wl:"type fixedFluxPressure; value uniform 1e5;",op:f"type prghTotalPressure; p0 {p0}; rho rho; value uniform 1e5;"}); field(d,"p",DP,1e5,{"~.*":"type calculated; value uniform 1e5;"})
        field(d,"T",DT,Ta+10,{**{k:f"type fixedValue; value uniform {c['surface_C'][k]+273.15};" for k in W},op:f"type inletOutlet; inletValue uniform {Ta}; value uniform {Ta};"})
    put("uniform 1e5"); open(d+"/c.foam","w").close(); r=pv.OpenFOAMReader(d+"/c.foam"); r.cell_to_point_creation=False; m=r.read()["boundary"]["opening"]; X=np.asarray(m.cell_centers().points); A=np.asarray(m.compute_cell_sizes().cell_data["Area"]); z=X[:,2]; end=(z<skin.Z0/1000+.0012)|(z>skin.Z1/1000-.0012)
    cp=skin.cp(skin.angle(X*1000,L)); a=np.linspace(0,180,361); cp=np.where(end,np.trapezoid(skin.cp(a),a)/180,cp); q=.5*float(air.rho(Ta))*c["Vp"]**2; p0=1e5-float(air.rho(Ta))*9.81*z+cp*q; put(f"nonuniform List<scalar> {len(p0)}("+" ".join(f"{x:.6f}" for x in p0)+")")
    c.update(patches_in_mesh=P,opening_cm2=round(float(A[~end].sum()*1e4),1),ends_cm2=round(float(A[end].sum()*1e4),1),wind_pressure_Pa=q,cp_at_ends=float(np.trapezoid(skin.cp(a),a)/180)); json.dump(c,open(d+"/case.json","w"),indent=1); print("openings",len(p0),c["opening_cm2"],"cm2; ends",c["ends_cm2"],"cm2; walls",len(W),"box faces left" if "box" in P else "")
def num(v):
    try: return float(v)
    except ValueError: return v
if __name__=="__main__":
    kw={k:num(v) for k,v in(a.split("=",1) for a in sys.argv[3:])}
    if "n" in kw: kw["n"]=int(kw["n"])
    dict(box=box,annulus=annulus,cylinder=cylinder,tube=tube,leg=leg,inside=inside,openings=openings)[sys.argv[1]](sys.argv[2],**kw)
