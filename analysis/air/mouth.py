"""The hot air's way out at the heel, on the true shapes of the foot, under a trouser leg.   python mouth.py <folder> key=value ...
Taken from the drawing: every part of v2 foot (skirt, cowl, clamp plate, heel spring, blade, soles). Above z 92 the leg is its closed outline, up to the hip the outline of z 500 goes on straight.
The air comes down inside the cowl behind the clamp plate (a lid at z 70 blows it, x behind -43) and goes in by one mouth in front, z 160 to 168, 52 wide (4.2 cm2). lip: height the skirt's lower edge would be brought down to all round, mm (0: as drawn, 42).
The cloth: a layer that resists as mm_s says (mm/s at 100 Pa, assumed), gap mm off the outline, from the hem to z 900, shut at the top, drawn two cells thick. No walking, no wind. Room Ta, air leaves dT warmer than drawn in"""
import sys,os,json; from math import *; import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.dont_write_bytecode=True; import case,air; w=case.w
EDGE=42.      # the skirt's lower edge as drawn since 29e93d3, level all round
def parts(geo,lip):
    J=json.load(open(geo+"/v2/out/foot.json")); Z=np.load(geo+"/v2/mesh/foot.npz"); o={}
    for p in J["parts"]:
        i=p["id"]
        if i+":v" not in Z.files or i=="label": continue
        for t in np.array(p["T"],float).reshape(-1,3,4):
            v=Z[i+":v"].astype(float)/1000@t[:,:3].T+t[:,3]; f=Z[i+":f"].astype(int)
            if i=="heel_skirt" and lip: top=59.6; v[:,2]=top-(top-v[:,2])*(top-lip)/(top-EDGE)
            o.setdefault("skirt" if i=="heel_skirt" else "spring" if i.startswith("heel_s") else "blade" if "ply" in i else "foot",[]).append(v[f])
    return {k:np.concatenate(a) for k,a in o.items()}
def loft(L,zs,n=180,grow=0.):
    t=np.linspace(0,2*pi,n,endpoint=False); q=2/L.P; R=[]
    for z in zs: c,a,b=L.env(min(z,500.)); R.append(np.c_[c+(a+grow)*np.sign(np.cos(t))*np.abs(np.cos(t))**q,(b+grow)*np.sign(np.sin(t))*np.abs(np.sin(t))**q,np.full(n,z)])
    R=np.array(R); T=[]
    for i in range(len(zs)-1):
        a,b=R[i],R[i+1]; a1,b1=np.roll(a,-1,0),np.roll(b,-1,0); T+=[np.stack([a,a1,b1],1),np.stack([a,b1,b],1)]
    for r,s in((R[0],-1),(R[-1],1)): c=np.broadcast_to(r.mean(0),r.shape); T.append(np.stack([c,r,np.roll(r,-1,0)][::1 if s>0 else -1],1))
    return np.concatenate(T)
def make(d,geo="",base=24.,hem=50.,gap=15.,mm_s=100.,lps=1.,dT=25.,Ta=30.,skin=0,lip=0.,n=8,end=12.,co=6.,frames=0.,room=1.6,steady=0):
    geo=geo or H+"/../.."; sys.path.insert(0,geo+"/v2"); import layout as L; Ta+=273.15; os.makedirs(d+"/constant/triSurface",exist_ok=True); S=parts(geo,lip)
    body=loft(L,np.r_[92.,np.arange(96,159,3.),160.,164.,168.,np.arange(172,500,8.),500.,900.]); m=body.mean(1); k=(m[:,2]>160)&(m[:,2]<168)&(m[:,0]>0)&(np.abs(m[:,1])<26); S["draw"]=body[k]; S["leg"]=body[~k]
    J=np.load(geo+"/v2/mesh/foot.npz"); cw=np.r_[J["cowl:v"],J["cowl_front:v"]].astype(float)/1000; cw=cw[np.abs(cw[:,2]-72)<16]; from scipy.spatial import ConvexHull; from matplotlib.path import Path; hl=cw[ConvexHull(cw[:,:2]).vertices,:2]; c=hl.mean(0); hl=c+(hl-c)*(1-.8/np.linalg.norm(hl-c,axis=1))[:,None]      # lid inside the cowl, its edge in the middle of the wall
    X=np.linspace(hl[:,0].min(),hl[:,0].max(),61); X=np.sort(np.r_[X[np.abs(X+43)>.6],-43.]); P=Path(np.r_[hl,hl[:1]]); ys=np.arange(0,45,.05); Y=np.array([max([0.]+list(ys[P.contains_points(np.c_[np.full(len(ys),x),ys])])) for x in np.clip(X,X[0]+.02,X[-1]-.02)]); a,b=X[:-1],X[1:]; ya,yb=Y[:-1],Y[1:]; t=lambda x,y,z:np.c_[x,y,0*x+z]
    F=lambda z:np.concatenate([np.stack([t(a,-ya,z),t(a,ya,z),t(b,yb,z)],1),np.stack([t(a,-ya,z),t(b,yb,z),t(b,-yb,z)],1)]); r=np.concatenate([np.stack(q,1) for g in(-1,1) for q in((t(a,g*ya,70),t(b,g*yb,70),t(b,g*yb,93.)),(t(a,g*ya,70),t(b,g*yb,93.),t(a,g*ya,93.)))]+[np.stack(q,1) for x,y in((X[:1],Y[:1]),(X[-1:],Y[-1:])) for q in((t(x,-y,70),t(x,y,70),t(x,y,93.)),(t(x,-y,70),t(x,y,93.),t(x,-y,93.)))])
    bot=F(70.); k=bot.mean(1)[:,0]<-43; S["blow"]=bot[k]; S["leg"]=np.concatenate([S["leg"],bot[~k],F(93.),r])
    with open(d+"/constant/triSurface/mouth.obj","w") as f:
        at=0
        for g,q in S.items(): q=q.reshape(-1,3)/1000; f.write(f"g {g}\n"+"".join("v %.6f %.6f %.6f\n"%tuple(p) for p in q)+"".join(f"f {at+3*i+1} {at+3*i+2} {at+3*i+3}\n" for i in range(len(q)//3))); at+=len(q)
    h=base/1000; N=[ceil(room/h),ceil(room/h),ceil(max(room,1.15)/h)]; x0,y0=-.55*room,-N[1]*h/2; x1,y1,z1=x0+N[0]*h,-y0,N[2]*h
    w(d,"system/blockMeshDict","dictionary",f"scale 1; vertices (({x0} {y0} 0) ({x1} {y0} 0) ({x1} {y1} 0) ({x0} {y1} 0) ({x0} {y0} {z1}) ({x1} {y0} {z1}) ({x1} {y1} {z1}) ({x0} {y1} {z1})); blocks (hex (0 1 2 3 4 5 6 7) ({N[0]} {N[1]} {N[2]}) simpleGrading (1 1 1)); edges (); boundary ( ground {{ type wall; faces ((0 3 2 1)); }} room {{ type patch; faces ((4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }} );\n")
    W=[g for g in S if g not in("draw","blow")]; lv=dict(skirt=5,spring=4,foot=4,blade=4,leg=3,draw=4,blow=5); reg=" ".join(f"{g} {{ level ({lv[g]} {lv[g]}); patchInfo {{ type {'wall' if g in W else 'patch'}; }} }}" for g in S); bx=lambda a,b:f"type searchableBox; min ({' '.join(str(v/1e3) for v in a)}); max ({' '.join(str(v/1e3) for v in b)});"
    w(d,"system/snappyHexMeshDict","dictionary",f"""castellatedMesh true; snap true; addLayers false;
geometry {{ mouth.obj {{ type triSurfaceMesh; name mouth; regions {{ {' '.join(f'{g} {{ name {g}; }}' for g in S)} }} }} under {{ {bx((-105,-80,25),(75,80,560))} }} heel {{ {bx((-100,-50,18),(-5,50,75))} }} jet {{ {bx((-300,-90,0),(-60,90,130))} }} side {{ {bx((-120,-110,0),(80,110,70))} }} thigh {{ {bx((-110,-90,560),(80,90,920))} }} }}
castellatedMeshControls {{ maxLocalCells 4000000; maxGlobalCells 9000000; minRefinementCells 5; maxLoadUnbalance 0.2; nCellsBetweenLevels 2; features (); refinementSurfaces {{ mouth {{ level (3 4); regions {{ {reg} }} }} }} resolveFeatureAngle 180; refinementRegions {{ under {{ mode inside; levels ((1 3)); }} heel {{ mode inside; levels ((1 4)); }} jet {{ mode inside; levels ((1 3)); }} side {{ mode inside; levels ((1 3)); }} thigh {{ mode inside; levels ((1 2)); }} }} locationInMesh (0.3111 0.2513 0.8117); allowFreeStandingZoneFaces false; }}
snapControls {{ nSmoothPatch 3; tolerance 2.0; nSolveIter 40; nRelaxIter 5; }}
addLayersControls {{ relativeSizes true; layers {{ }} expansionRatio 1; finalLayerThickness 0.3; minThickness 0.1; nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 10; }}
meshQualityControls {{ maxNonOrtho 65; maxBoundarySkewness 10; maxInternalSkewness 4; maxConcave 80; minVol 1e-16; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }}
mergeTolerance 1e-6;
""")
    tc=2*base/8*1.05; D=100/(1.87e-5*mm_s/1e3*tc/1e3); q=lps/1e3; case.dec(d,n); case.common(d,"laminar",end=end,dt=1e-5,co=co,avg=end*.6,maxdt=.02,write=end/4,nno=0); wl="~("+"|".join(W+["ground"])+")"; op={"draw":f"type flowRateInletVelocity; massFlowRate constant {-q*float(air.rho(Ta)):.8g}; rho rho; rhoInlet {float(air.rho(Ta)):.5g}; value uniform (0 0 0);","blow":f"type flowRateInletVelocity; massFlowRate constant {q*float(air.rho(Ta)):.8g}; rho rho; rhoInlet {float(air.rho(Ta+dT)):.5g}; value uniform (0 0 0);"}
    case.field(d,"U",case.DU,"(0 0 0)",{wl:"type noSlip;",**op,"room":"type pressureInletOutletVelocity; value uniform (0 0 0);"}); io=lambda v:f"type inletOutlet; inletValue uniform {v}; value uniform {v};"
    case.field(d,"T",case.DT,Ta,{wl:"type zeroGradient;",**({"leg":f"type fixedValue; value uniform {skin+273.15};"} if skin else {}),"draw":"type zeroGradient;","blow":f"type outletMappedUniformInlet; outlets {{ draw {{ fraction 1; offset {dT}; }} }} value uniform {Ta+dT};","room":io(Ta)})
    case.field(d,"used","[0 0 0 0 0 0 0]",0,{wl:"type zeroGradient;","draw":"type zeroGradient;","blow":"type fixedValue; value uniform 1;","room":io(0)}); wall="~("+"|".join(W+["ground","draw","blow"])+")"
    case.field(d,"p_rgh",case.DP,1e5,{wall:"type fixedFluxPressure; value uniform 1e5;","room":"type totalPressure; rho rho; psi none; gamma 1; p0 uniform 1e5; value uniform 1e5;"}); case.field(d,"p",case.DP,1e5,{"~.*":"type calculated; value uniform 1e5;"})
    for f,a,b in(("fvSchemes","divSchemes"," div(phi,used) Gauss limitedLinear 1;"),("fvSolution","solvers"," used { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }")): t0=open(f"{d}/system/{f}").read(); i=t0.index("{",t0.index(a))+1; open(f"{d}/system/{f}","w").write(t0[:i]+b+t0[i:])
    w(d,"constant/fvOptions","dictionary",f"cloth {{ type explicitPorositySource; active yes; explicitPorositySourceCoeffs {{ selectionMode cellZone; cellZone cloth; type DarcyForchheimer; d ({D:.4g} {D:.4g} {D:.4g}); f (0 0 0); coordinateSystem {{ origin (0 0 0); e1 (1 0 0); e2 (0 1 0); }} }} }}\n"+(f"warm {{ type limitTemperature; active yes; selectionMode all; min {Ta-5}; max {Ta+80}; }}\nfast {{ type limitVelocity; active yes; selectionMode all; max 12; }}\n" if steady else "")); w(d,"system/topoSetDict","dictionary","actions ( { name cloth; type cellZoneSet; action new; source setToCellZone; set cloth; } );\n")
    pr=" ".join(f"({x/1e3} {y/1e3} {z/1e3})" for x,y,z in((-66.05,.05,75.05),(-60.05,.05,270.05),(45.05,.05,270.05),(-70.05,.05,440.05)))
    s=open(d+"/system/controlDict").read().rstrip()[:-1]+' draw { type surfaceFieldValue; libs (fieldFunctionObjects); fields (T used p_rgh); operation weightedAverage; weightField phi; regionType patch; name draw; writeFields no; writeControl timeStep; writeInterval 20; log no; } blow { $draw; operation areaAverage; name blow; } used { type scalarTransport; libs (solverFunctionObjects); field used; phi phi; rho rho; D 2.6e-5; resetOnStartUp false; writeControl none; log no; } under { type probes; libs (sampling); fields (p_rgh T); writeControl timeStep; writeInterval 20; probeLocations ('+pr+'); } '+(f'pic {{ type surfaces; libs (sampling); surfaceFormat vtk; formatOptions {{ vtk {{ format binary; }} }} fields (T U used); interpolationScheme cell; writeControl adjustableRunTime; writeInterval {1/60:.8f}; timeEnd {frames}; surfaces {{ mid {{ type cuttingPlane; planeType pointAndNormal; pointAndNormalDict {{ point (0 0.0007 0); normal (0 1 0); }} interpolate false; triangulate true; }} }} }} ' if frames else '')+'}\n'; open(d+"/system/controlDict","w").write(s)
    if steady:      # the settled state asked for directly: end = number of steps
        import re; p=d+"/system/controlDict"; s=open(p).read(); s=s.replace("buoyantPimpleFoam","buoyantSimpleFoam").replace("writeControl adjustableRunTime; writeInterval %s;"%(end/4),"writeControl timeStep; writeInterval %d;"%(end/4)).replace("adjustTimeStep yes","adjustTimeStep no").replace("deltaT 1e-05","deltaT 1"); open(p,"w").write(s); assert "deltaT 1;" in s and "writeControl timeStep; writeInterval %d;"%(end/4) in s
        case.w(d,"constant/thermophysicalProperties","dictionary",air.gas(True))
        p=d+"/system/fvSchemes"; s=open(p).read(); s=re.sub(r"(ddtSchemes\s*\{)[^}]*\}",r"\1 default steadyState; }",s); s=re.sub(r"(div\(phi,\w+\)) (?!bounded)",r"\1 bounded ",s); open(p,"w").write(s)
        case.w(d,"system/fvSolution","dictionary",'solvers { p_rgh { solver GAMG; smoother DICGaussSeidel; nCellsInCoarsestLevel 200; tolerance 1e-9; relTol 0.01; minIter 2; } "(U|h|used)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-9; relTol 0.05; } }\nSIMPLE { momentumPredictor yes; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 1e5; }\nrelaxationFactors { fields { p_rgh 0.3; rho 0.2; } equations { U 0.4; h 0.4; used 0.8; } }\n')
    json.dump(dict(steady=int(steady),cloth=1,mouth=1,cells=round(gap/(base/8),1),base=base,room=room,gap=gap,lps=lps,mm_s=mm_s,zin=164,zout="skirt",lip=lip,hem=hem,dT=dT,skin=skin,front=1,frames=frames,layer_mm=tc,Ta_C=Ta-273.15,end=end),open(d+"/case.json","w"))
def clothset(d,geo=""):
    """after meshing and writeCellCentres: which cells are cloth"""
    c=json.load(open(d+"/case.json")); sys.path.insert(0,(geo or H+"/../..")+"/v2"); import layout as L; s=open(d+"/0/C","rb").read(); i=s.index(b"(",s.index(b"internalField")); m=int(s[:i].split()[-1]); X=np.frombuffer(s[i+1:i+1+24*m],float).reshape(-1,3)*1e3; E=np.array([L.env(z) for z in range(501)]); e=E[np.clip(np.round(X[:,2]).astype(int),0,500)]
    x,y=X[:,0]-e[:,0],X[:,1]; r=np.hypot(x,y); f=(np.abs(x)/e[:,1])**L.P+(np.abs(y)/e[:,2])**L.P; off=r*(1-np.maximum(f,1e-9)**(-1/L.P)); t=c["layer_mm"]; k=(X[:,2]>c["hem"])&(((off>c["gap"])&(off<c["gap"]+t)&(X[:,2]<900+t))|((off<c["gap"]+t)&(X[:,2]>900)&(X[:,2]<900+4*t))); i=np.flatnonzero(k); os.makedirs(d+"/constant/polyMesh/sets",exist_ok=True)
    open(d+"/constant/polyMesh/sets/cloth","w").write('FoamFile { version 2.0; format ascii; class cellSet; location "constant/polyMesh/sets"; object cloth; }\n'+f"{len(i)}\n(\n"+"\n".join(map(str,i))+"\n)\n"); print("cloth cells",len(i),"of",len(X))
if __name__=="__main__":
    if sys.argv[1]=="cloth": clothset(sys.argv[2])
    else: make(sys.argv[1],**{k:case.num(v) for k,v in(a.split("=",1) for a in sys.argv[2:])})
