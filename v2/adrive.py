"""ANKLE DRIVE: housing on two trunnions, the same bought motor as the knee's (v2/drivekit.py), bearings, ball screw with its nut, encoder. Drawn along its own axis, z = station s (0 = trunnion, + towards the eye),
placed with adrive_at(0). Local +X = the leg's left (y), local +Y = the leg's front. abody: what swings with the housing. arod: nut and key; push tube, load cell and rod end are v2/spring.py. Nothing was built; sizes are assumed unless a line names a source."""
# What carries what (sums: analysis/leg2/drivejoints.py). Push-off pulls the nut forwards, up to 3.9 kN in a trip: nut, screw, its collar, inner ring, shim, washer, needles, lip of the housing, ears, trunnion pins.
# A push back, 1.3 kN: split keeper in the screw's groove, washer, inner ring, balls, outer ring, bearing nut. Rotor torque: glue, hub, taper sleeve, screw. The lock nut only presses; no torque runs through it.
# Toes-down stop: the push tube meets a polyurethane ring in front of the same lip, .3 before the end of travel would be passed. Open: no rear bearing, the rotor hangs 14 behind the ball bearing; the nut in its tube is the second support.
from drivekit import *
K=Kit("adrive"); A0=adrive_at(0); BD,RD="abody","arod"
def add(id,name,mat,shape,at=None,g=BD,tol=None):
    try: s=shape() if callable(shape) else shape
    except Exception as e: import traceback; print("  FAILED",id); traceback.print_exc(limit=-3); K.bad.append(id+": not built"); return
    if isinstance(s,(list,tuple)): s=G(m3.Manifold.batch_boolean([q.m for q in s],m3.OpType.Add))
    if not s.is_valid: K.bad.append(id+": not valid")
    K.add(id,name,mat,s,[A0*q for q in at] if at else A0,g,tol=tol)
UP=Rot(180,0,0)                                                       # a screw driven towards +z, head on the motor's side
def az(a,r=0,z=0): return R(a)*Pos(r,0,z)
SIDE=[R(a)*Rot(0,90,0) for a in(0,180)]
ZC=-29.; CONN=145.3; ENC=142.8                                        # middle of the motor; angles of the two connectors
LF,LR=-5.3,-8.3                                                       # front and rear face of the housing's lip
CAPS=range(0,360,60); CZ=-41.2; CY_=8.9                                 # radial screws of the end cap; screws of the motor connector
BOLT=(45,90,135,225,270,315)
# ================================================================== housing
RIBBON=bool(__import__('os').environ.get('RIBBON'))                     # the flat ribbon's block in place of the motor's plug (v2/motorlugs.py): off until ribbon and frame are committed with it
if RIBBON: import motorlugs as ML; IA=A0.inverse(); TIP=(IA*Pos(-2.9,-18.6,192.18)).position; TIP=Location((TIP.X,TIP.Y,TIP.Z-.62))      # head of the screw under the tongue, sunk below the ribbon; far enough in from the housing's rim that .6 of metal stands round the thread
GA,GS=248.,-13.3                                                       # angle and station of the bearings' grease hole, between two neck screws
def housing():
    p=[(27.3,-43),(27.5,-42.8),(27.5,-38.6)]; z=-38.6
    while z<-15.5: p+=[(26.0,z+.12),(26.0,z+1.38),(27.5,z+1.5),(27.5,z+2.4)]; z+=2.4
    p+=[(27.5,-2.3),(27.2,-2),(24.4,-2),(24.4,-7),(15.6,-7),(15.6,-3.6),(15.3,-3.3),(12.9,-3.3),(12.9,LF),(7.3,LF),(7,LF-.3),(7,LR),(13.02,LR),*[(13.02+.4*cos(radians(t)),LR-.4+.4*sin(radians(t))) for t in(60,30,0,-30,-60)],(13.02,LR-.8),(13.02,-18.4),(13.45,-18.6),(13.45,-20),(15.3,-20),(15.6,-19.7),(15.6,-16),(16.6,-15),(25.03,-15),(25.03,-41.73),(26.3,-43)]
    q=[p[0]]
    for a in p[1:]:
        if a!=q[-1]: q.append(a)
    h=turned(q)
    boss=[S_*cyl(9.9,6.6,20.4) for S_ in SIDE]; ear=[az(a)*(Pos(22,0,0)*Box(10,16,16)&(cyl(27.2,20,-10)-cyl(18.4,20,-10))) for a in(0,180)]
    room=[az(a)*(Pos(21,0,-1)*Box(6.8,20.4,12)&cyl(24.41,6.,-7.)) for a in(0,180)]
    foot=[az(a)*(Pos(22,0,-9.8)*Box(11,16,5.5)&(cyl(27.4,20,-14)-cyl(18.4,20,-14))) for a in(0,180)]
    h=(h-room)+ear[0]+ear[1]+(boss[0].cut(cyl(24.45,30,-15)))+(boss[1].cut(cyl(24.45,30,-15)))+foot[0]+foot[1]
    h=h-cyl(25.03,27.9,-42.9).cut(cyl(15.6,40,-50))
    cut=[S_*(cyl(4,9,19.4)-cyl(2.6,3.2,19.4)) for S_ in SIDE]+[S_*cyl(1.25,6.5,17) for S_ in SIDE]      # a spigot stands in the bore: 3 mm of whole thread for the M3
    cut+=[S_*cyl(4.,6,22.6) for S_ in SIDE]+[S_*cyl(12,5,27.) for S_ in SIDE]+[S_*cyl(6.3,2,26.5) for S_ in SIDE]      # last: room for the ball ring's inner ring
    cut+=[az(a,21.2)*cyl(1.25,7.7,-13.7) for a in BOLT]+[az(a,21.2)*cyl(1.01,4.4,-11.3) for a in(29,209)]+[X(a,CZ,27.52)*(cyl(.9,6,-5)+turned([(0,-1.1),(.85,-1.1),(1.62,-.1),(1.62,1),(0,1)])) for a in CAPS]+[az(ENC)*Pos(24.4,0,-43.2)*box(9,11.6,.5)]
    cut+=[az(CONN)*Pos(31,0,-44)*box(10,18,26),az(CONN)*Pos(31,0,-18.2)*box(10,21.6,9.2),az(CONN)*Pos(26,0,-16.5)*Rot(0,90,0)*Pos(0,0,-6)*box(3.4,12.2,12,1.6)]+[az(CONN)*Pos(26.2,y,-13.2)*Rot(0,-90,0)*cyl(.8,3.6) for y in(-CY_,CY_)]
    band=cyl(30,14,-36)-cyl(26.6,15,-36.5); cut+=[band&(Pos(27,0,-29)*Box(6,24,14)),band&(R(-90)*Pos(27,0,-28.4)*Box(6,20,8.5))]
    if RIBBON: cut.append(TIP*cyl(.8,4.9,-6.9))
    cut+=[X(GA,GS,12)*cyl(.6,18),X(GA,GS,21)*cyl(1.02,8)]                  # the bearings' grease hole, from the leg's rear
    h=h.cut(*cut); return h
add("housing","Motor housing, turned, with cooling fins and trunnion ears","al_titan",lambda:housing(),tol=.05)
def cap():
    c=turned([(0,-46),(27.0,-46),(27.5,-45.5),(27.5,-43),(24.9,-43),(24.9,-40.2),(24.7,-40.),(24.1,-40.),(23.5,-40.7),(23.5,-44.7),(23.4,-45.1),(0,-45.1)])
    c=c.fuse(*[az(a)*Pos(23.8,0,-45.2)*box(1.8,5,5.2,.3)&cyl(24.9,20,-50) for a in CAPS],*[az(a,17.5)*cyl(2.1,1.05,-45.15) for a in(30,150,270)])
    c=c.cut(*[X(a,CZ,20)*cyl(.65,6) for a in CAPS],*[az(a,17.5)*cyl(.65,1.7,-45.7) for a in(30,150,270)],az(ENC)*Pos(24.4,0,-45.95)*box(9,11.6,6),az(ENC)*Pos(19.7,0,-44.7)*box(3.2,8.6,1),az(CONN)*Pos(31,0,-46.2)*box(10,18,5),tube(21.9,21.3,.5,-46.2),tube(9.2,8.6,.5,-46.2))
    c=engrave(c,"A-DRIVE 02",3.4,Pos(0,14.2,-46)*Rot(180,0,0),.25); return engrave(c,"50 x 14  20 poles",2.2,Pos(0,-14.6,-46)*Rot(180,0,0),.25)
add("end_cap","End cap","al_titan",lambda:cap(),tol=.05)
add("cap_screw","Flat screw M1.6 x 4.5, end cap, radial","steel_black",lambda:screw(1.6,4.5,"flat"),[X(a,CZ,27.42) for a in CAPS])
add("cap_oring","O-ring, end cap","rubber",lambda:Torus(25.31,.5),[Pos(0,0,-42.59)])      # drawn free: cord 1 in a chamfer that leaves it .82
# ================================================================== neck
def neck():
    n=turned([(15,-3.2),(15,36.4),(16,36.4),(16,37.8),(16.2,38),(16.6,38),(17,37.6),(17,-1.4),(17.6,-2),(23.9,-2),(24.2,-2.3),(24.2,-6.7),(23.9,-7),(15.95,-7),(15.65,-6.7),(15.65,-3.2)])
    w=lambda a,l,b,r:R(a)*Pos(0,0,20)*Rot(0,90,0)*Pos(0,0,10)*box(l,b,10,r)
    n=n.cut(*[az(a)*Pos(24,0,-10)*box(11.6,17,20,1.5) for a in(0,180)],*[az(a)*Pos(24,0,-10)*box(20,16.6,20,.5)-cyl(18.1,30,-15) for a in(0,180)],*[w(a,25,13,3) for a in(0,180)],*[w(a,24,6,2.95) for a in(48,132,228,312)],Pos(0,15,-7.2)*box(4.1,8,43.4),*[az(a,21.2)*cyl(1.01,8,-8) for a in(29,209)],*[az(a,21.2)*(cyl(1.6,8,-8)+cyl(3.0,3.4,-5.1)) for a in BOLT])
    return engrave(n,"A2-114",2.6,X(270,19.5,17),.25)
add("neck","Neck with windows","al_titan",lambda:neck(),tol=.05)
add("neck_screw","Cap screw M3 x 8, neck to housing","steel_black",lambda:screw(3,8),[az(a,21.2,-5.1) for a in BOLT])
add("neck_dowel","Dowel pin d 2 x 8, neck","steel_ground",lambda:chamfcyl(1.,8.2,.2),[az(a,21.2,-11.2) for a in(29,209)])
add("wiper","Wiper ring at the mouth of the neck","rubber",lambda:turned([(16.15,36.45),(16.15,37.7),(15.2,37.7),(14.2,38.5),(13.65,38.3),(14.7,37.2),(14.7,36.45)]))
# ================================================================== trunnions
# each trunnion swings in a bought dry ball ring, GE 8 C (8 x 16 x 8, outer ring 5 wide, ball d 13): the frame's bores tilt. The outer ring is pressed into the frame, the inner one glued on the pin when the frame goes on
add("trunnion_pin","Trunnion pin d 8 x 15, hard, ground","steel_ground",lambda:turned([(0,19.7),(3.7,19.7),(3.99,20.0),(3.99,34.4),(3.6,34.8),(0,34.8)]).cut(cyl(1.6,20,17),cyl(2.9,5,31.4),turned([(0,19.6),(2.8,19.6),(2.8,22.4),*[(2.3+.5*cos(radians(t)),22.4+.5*sin(radians(t))) for t in(15,30,45,60,75)],(2.3,22.9),(0,22.9)])),SIDE)
add("trunnion_ball","Ball ring GE 8 C of the trunnion: inner ring","steel_ground",lambda:(chamfcyl(6.49,8.,.2,26.7)&Pos(0,0,30.7)*G(m3.Manifold.sphere(6.49,96)))-turned([(0,26.6),(4.3,26.6),(4.3,26.7),(4.,27.),(4.,34.4),(4.3,34.7),(4.3,34.8),(0,34.8)]),SIDE)
add("trunnion_race","Ball ring GE 8 C of the trunnion: outer ring with its dry lining","bronze",lambda:chamfcyl(7.99,5.,.3,28.2)-Pos(0,0,30.7)*G(m3.Manifold.sphere(6.51,96)),SIDE,"shank")
add("trunnion_washer","Trunnion thrust disc, greased: heat goes through it into the frame","bronze",lambda:tube(9.9,6.6,.42,27.01),SIDE)
add("trunnion_screw","Button screw M3 x 12, holds the trunnion pin","steel_black",lambda:screw(3,12,"button"),[q*Pos(0,0,31.4) for q in SIDE])
# ================================================================== stator and rotor
IN_RESIN=motor(add,ZC,[-CONN-13,-CONN,-CONN+13],(-50,1),flip=True)
add("stator_spacer","Stator locating ring, with a gap for the leads","al_milled",lambda:tube(25,23.7,6.98,-22)-az(CONN)*Pos(24,0,-23)*box(6,15,12))
LV=(-4.7,0,4.7)
def lead(pts,a=CONN): c,q=cos(radians(a)),sin(radians(a)); return spl([(u*c-v*q,u*q+v*c,s) for u,v,s in pts],44)
LP=lambda v:[(22.44*cos(radians(13*v/4.7)),22.44*sin(radians(13*v/4.7)),-16.3),(24.5,v,-16.5),(26.4,v,-16.5),(28.2,v,-16.5)] if RIBBON else [(22.44*cos(radians(13*v/4.7)),22.44*sin(radians(13*v/4.7)),-16.3),(24.5,v,-16.5),(28.6,v,-16.5),(30.1,v,-17.6),(30.2,v,-19.4),(29.5,v,-21.2),(29.2,v,-22.8),(29.2,v,-25.),(29.2,v,-27.6)]
if not RIBBON:
    for n,v,c in zip("uvw",LV,("cable_red","cable_black","cable_blue")): add("lead_"+n,"Phase lead "+n.upper(),c,lambda v=v:run(lead(LP(v)),.95,10))
else:
    LG=lambda p:np.array(tuple((A0*Pos(*p)).position))*(1,-1,1); LEGQ=lambda p:tuple((IA*Pos(float(p[0]),-float(p[1]),float(p[2]))).position); AZ=lambda q:tuple((az(CONN)*Pos(*q)).position)      # LG: leg x, |y|, z
    ST={v:(LG(AZ((28.2,v,-16.5))),LG(AZ((29.2,v,-16.5)))-LG(AZ((28.2,v,-16.5)))) for v in LV}; TE=lambda k:np.array((5.2,*ML.ANKLE["at"][k]))
    ENDS={-4.7:(1,ST[-4.7][1],None),0:(0,np.array((0,-.866,-.5)),(4.,4.)),4.7:(2,np.array((.25,-.93,.27)),(4.,6.))}                    # v: which terminal, direction of arrival, handles of the curve; the leads come into the terminals from the side
    def way(v):
        k,e,h=ENDS[v]; s0=[AZ(q) for q in LP(v)[:-1]]
        return s0+([AZ((31.9,v,-16.5))] if h is None else [LEGQ(q) for q in [*ML.smooth(*ST[v],TE(k),e,*h),TE(k)+.6*e]])
    def HOLE(v,r):      # leg coordinates
        k,e,h=ENDS[v]
        if h is None: return A0*az(CONN)*Pos(24,v,-16.5)*Rot(0,90,0)*cyl(r,8.1)
        q=TE(k); return run([(p[0],-p[1],p[2]) for p in(q-e*7,q,q+e*.7)],r,20)
    for n,v,c in zip("uvw",LV,("cable_red","cable_black","cable_blue")): add("lead_"+n,"Phase lead "+n.upper(),c,lambda v=v:run(way(v),.95,12))
    def ENV(): c=cyl(27.55,45,-46.95).cut(az(CONN)*Pos(31.02,0,-44)*box(10,17.9,26),az(CONN)*Pos(31.02,0,-18.2)*box(10,21.5,9.2)); return [A0*q for q in(c,*[S_*cyl(10.4,12,20) for S_ in SIDE],az(CONN)*X(0,-16.5,26)*box(5.3,14.1,2.),REAR*cyl(2.1,9,0),REAR*cyl(1.05,9,-5),TIP*(cyl(1.05,20,-19)+turned([(0,-1.05),(1.22,-1.05),(2.22,.02),(2.22,3),(0,3)])))]
    REAR=az(CONN)*X(0,-13.2,28.16)*Pos(0,CY_,0); PLATE=az(CONN)*Pos(27.09,CY_+.1,-15.4)*box(2.14,4.2,13.,.3)
    add("ribbon_block","Block for the motor's three lugs and the ribbon's clamp","plastic_black",lambda:IA*ML.ankle(ENV(),A0*PLATE,[HOLE(v,1.12) for v in LV]))
    add("ribbon_block_screw","Cap screw M2 x 5, block","steel_black",lambda:screw(2,5),[REAR]); add("ribbon_tongue_screw","Flat screw M2 x 6, block under the housing","steel_black",lambda:screw(2,6,"flat"),[TIP]); [add(f"ribbon_terminal_{v_}","Terminal M2, its lead soldered in from the side","brass",lambda q=q,v=v:ML.sideways(q.inverse()*HOLE(v,.98)),[IA*q]) for v_,v in zip("uvw",LV) for q in [ML.seats(ML.ANKLE)[ENDS[v][0]]]]; add("ribbon_insert","Insert M1.6, clamp of the ribbon","brass",lambda:ML.small(),[IA*ML.facing(1,ML.ANKLE["face"],*ML.ANKLE["bar"])])
def res():
    q=(Pos(0,0,ZC)*UP).inverse(); return resin(13.95,10.9,23.62,24.95,IN_RESIN+[q*run(lead(LP(v)[:3]),.97,10) for v in LV]+[q*az(CONN)*Pos(24,0,-16.5)*Rot(0,90,0)*box(3.4,12.2,9,1.6)])
add("stator_resin","Casting resin round the end turns","plastic_black",lambda:res(),[Pos(0,0,ZC)*UP],tol=.05)
add("grommet","Grommet, phase leads","rubber",lambda:grommet(3.4,12.2,LV,.94),[X(CONN,-16.5,26)])
add("back_iron","Rotor back iron","steel",lambda:ctube(16.7,15.02,16.1,-37.05))
add("hub","Rotor hub, a bowl with the nut inside","al_milled",lambda:turned([(5.95,-20.2),(7.4,-20.2),(8,-20.6),(16.4,-20.6),(16.4,-20.95),(15,-20.95),(15,-37.7),(14.7,-38),(13.2,-38),(13.2,-25.5),(12.2,-24.5),(9.6,-24.5),(9.6,-32.5),(9.3,-32.8),(6.6,-32.8)]).cut(*[az(45*i,11.2)*cyl(.9,8,-27) for i in range(8)]))
add("taper_sleeve","Taper sleeve","steel_ground",lambda:turned([(5.01,-33.7),(8.2,-33.7),(8.2,-32.9),(6.57,-32.8),(5.92,-20.2),(5.01,-20.2)])-Pos(5.8,0,-26)*Box(4,.7,30))
TABS=[q*Pos(1.4,0,0)*box(2.8,1.8,.6,at=(0,0,-34.3)) for q in ring(9,7.2)][1:]
add("tab_washer","Tab washer, one tab bent into the nut","steel",lambda:(tube(7.6,5.05,.6,-34.3)+Pos(0,-4.86,-34.3)*box(1.5,.56,.6)).fuse(*TABS,Pos(8.45,0,-36.9)*box(.6,1.8,3.2),Pos(7.9,0,-34.3)*box(1.7,1.8,.6)))
add("lock_nut","Lock nut M10 x 0.75","steel_black",lambda:tube(8.3,5,3.2,-37.5).cut(*[q*box(3,2.4,5,at=(0,0,-38.2)) for q in ring(4,8.6)]))
# ================================================================== bearings, a stack that is built on the screw and goes in from the motor's side
add("washer_housing","Thrust washer 26 x 12 x 1, against the lip","steel_ground",lambda:ctube(13,6.05,1,LR-1,.15))
add("needle","Needle d 2 x 5 of the thrust bearing 26 x 12 x 2","steel_ground",lambda:chamfcyl(1,5,.12),[R(18*i)*Pos(7.2,0,LR-2)*Rot(0,90,0) for i in range(20)])
add("needle_cage","Cage of the needle thrust bearing","steel",lambda:ctube(12.9,6.05,1.1,LR-2.55,.1).cut(*[R(18*i)*Pos(9.7,0,LR-2)*Box(5.2,2.08,3) for i in range(20)]))
add("washer_shaft","Thrust washer 26 x 10 x 1, turns with the screw","steel_ground",lambda:ctube(12.9,5.02,1,LR-4,.15))
add("bearing_shim","Shim under the inner ring","steel_ground",lambda:tube(6.9,5.02,.3,LR-4.3))
add("keeper","Split keeper in the screw's groove, two halves","steel_ground",lambda:(tube(5.95,4.23,1.76,LR-2.98)&Pos(10.06,0,0)*Box(20,30,60)),[Pos(),R(180)])
ZB=LR-7.3                                                             # middle of the ball bearing
def angular():
    """angular contact bearing 22 x 10 x 6, turned the other way round than in the knee: it takes the push back"""
    g=Torus(8.,1.62); z=-3
    o=turned([(9.7,z+.1),(10.8,z),(11,z+.2),(11,z+5.8),(10.8,z+6),(8.95,z+6),(8.75,z+5.8),(8.75,z+3),(9.7,z+3),(9.7,z+.1)])-g; i=turned([(5.2,z),(7.05,z),(7.25,z+.2),(7.25,z+3),(6.4,z+3),(6.4,z+5.9),(5.2,z+6),(5.02,z+5.8),(5.02,z+.2)])-g
    return o,i,tube(8.55,7.5,3.4,z+1.3).cut(*[R(360*i/11)*Pos(7,0,z+3)*Rot(0,90,0)*cyl(1.61,3) for i in range(11)])
AB=angular(); AT_=[Pos(0,0,ZB)*UP]
add("pull_outer","Angular contact bearing 22 x 10 x 6: outer ring","steel_ground",AB[0],AT_); add("pull_inner","Angular contact bearing 22 x 10 x 6: inner ring","steel_ground",AB[1],AT_)
add("pull_ball","Angular contact bearing: ball d 3.175","steel_ground",lambda:Sphere(1.5875),[AT_[0]*q for q in ring(11,8.)]); add("pull_cage","Angular contact bearing: cage","brass",AB[2],AT_)
add("bearing_sleeve","Sleeve round the ball bearing","steel_ground",lambda:greased_sleeve(5.9,GS,ZB-2.95)); add("grease_set","Set screw M2.5 x 4, closes the bearings' grease hole","steel_black",lambda:screw(2.5,4,"set"),[X(GA,GS,27.3)])
add("bearing_nut","Bearing nut M27 x 0.75, four slots","steel_black",lambda:ctube(13.47,9.75,1.65,ZB-4.7,.2).cut(*[q*box(3,2.6,1,at=(0,0,ZB-5.)) for q in ring(4,13)]))
# ================================================================== ball screw SKF SD 10 x 4: its ratings and nut size stand in analysis/leg2/ankle.py; what is inside the nut is assumed. Ball 3/32 inch: with it the root of 7.4 in his table comes out; his ball itself is not published in what we could open
S0=-3.; TIP=L.AD["screw_tip"]
def shaft():
    j=turned([(0,-38),(4.7,-38),(4.95,-37.7),(4.95,-34.5),(5,-34.3),(5,-20.2),(6.6,-20.2),(6.6,ZB-3),(5,ZB-3),(5,LR-3.02),(4.2,LR-3.02),(4.2,LR-1.2),(5,LR-1.2),(5,S0+.2),(0,S0+.2)])
    return j.cut(cyl(1.5,4.6,-38.2),Pos(0,-5,-38.3)*box(2,1.6,5.))+Pos(0,0,S0)*ballscrew(10,4,TIP-S0,4.96,1.26)
add("screw","Ball screw d 10 lead 4, rolled thread, ground journals","steel_ground",lambda:shaft(),tol=.03)
N0,N1=L.AD["nut"][:2]; r0=4.96; RBALL=1.1905; th=lambda s:(s-S0-1)*90.; CIRC=(19.,26.5,34.); CR=70.                      # three closed rows; over CR degrees each row climbs over the crest and falls back one turn
def row(z0,n=72):
    a0=th(z0); o=[]
    for k in range(n):
        a=360.*k/n; z=z0+a/90. if a<360-CR else 0.; r=r0
        if a>=360-CR: t=(a-360+CR)/CR; u=t*t*(3-2*t); z=z0+(360-CR)/90.*(1-u); r=r0+1.32*min(1.,sin(pi*t)*1.35)
        o.append((r*cos(radians(a0+a)),r*sin(radians(a0+a)),z))
    return o
def evenly(P,pitch):
    P=np.array(P+P[:1]); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; n=int(d[-1]/pitch); return [Pos(*[float(np.interp(d[-1]*i/n,d,P[:,k])) for k in range(3)]) for i in range(n)]
ROWS=[row(z) for z in CIRC]; TRACK=[run(r,1.26,16,closed=True) for r in ROWS]
PLUG=[R(th(z)+360-CR/2)*Pos(0,0,z+(360-CR)/180.)*Rot(0,90,0) for z in CIRC]
add("ball_nut","Ball nut 21 x 28","steel_ground",lambda:turned([(5.2,N0),(10.2,N0),(10.5,N0+.3),(10.5,N1-.3),(10.2,N1),(5.2,N1)]).cut(cyl(7.4,1.3,N0-.1),cyl(7.4,1.3,N1-1.2),*[q*cyl(4.,12) for q in PLUG],*TRACK,*[X(a,30.5,10.0)*cyl(1.3,3) for a in(-90,110,200)],X(228,24.5,4)*cyl(.8,8)),g=RD,tol=.03)
add("grease_set_nut","Set screw M2.5 x 3, in the push tube, closes the nut's grease hole","steel_black",lambda:screw(2.5,3,"set"),[X(228,24.5,13.75)],RD)
add("return_insert","Return insert, leads one row of balls back","plastic_white",lambda:[(PLUG[0].inverse()*((PLUG[0]*cyl(3.97,10.3))&(cyl(10.35,40,N0)-cyl(5.2,42,N0-1))).cut(*[PLUG[0]*Pos(0,0,-.15*i)*PLUG[0].inverse()*TRACK[0] for i in range(12)]))],PLUG,RD)       # the channel is open towards the screw
BALLS=[q for r in ROWS for q in evenly(r,2.42)]; add("ball","Ball d 2.38 in its track","steel_ground",lambda:Sphere(RBALL),BALLS,RD,tol=.03); print(len(BALLS),"balls")
add("nut_wiper","Nut wiper","nylon",lambda:tube(7.38,5.12,1.,N0+.1),[Pos(),Pos(0,0,N1-N0-1.2)],RD)
KZ=(14.4,20.8); KS=(15.9,19.3)
add("key","Anti-rotation key","bronze",lambda:(Pos(0,14.77,KZ[0])*box(3.9,4.7,KZ[1]-KZ[0],.2)).cut(*[Pos(0,8,z)*Rot(-90,0,0)*(cyl(.86,12)+cyl(1.62,6,6.9)) for z in KS]),g=RD)
add("key_screw","Cap screw M1.6 x 4, key","steel_black",lambda:screw(1.6,4.),[Pos(0,14.9,z)*Rot(-90,0,0) for z in KS],RD)
add("stop_ring","Toes-down stop: ring of polyurethane","rubber_orange",lambda:turned([(8.9,LF),(12.3,LF),(12.6,LF+.4),(12.4,LF+2.),(12.0,LF+2.3),(9.2,LF+2.3),(8.7,LF+2.),(8.6,LF+.4)]))
# ================================================================== encoder
add("enc_holder","Encoder magnet holder","brass",lambda:turned([(0,-34.2),(1.48,-34.2),(1.48,-38.02),(4.2,-38.02),(4.2,-40.4),(3.8,-40.9),(3.05,-40.9),(3.05,-39.),(0,-39.)]))
add("enc_magnet","Encoder magnet d 6 x 2, poles across","magnet",lambda:chamfcyl(3,2.,.15,-41.))
def ebd():
    b=cyl(21.5,1,-44.1)-az(ENC)*Pos(22.4,0,-45)*box(7,10.6,3); return b.cut(*[az(a,17.5)*cyl(.9,3,-45) for a in(30,150,270)])
P0=-43.1; add("enc_board","Encoder board","pcb",lambda:ebd()); add("enc_board_screw","Button screw M1.6 x 3, encoder board","steel_black",lambda:screw(1.6,2.4,"button"),[az(a,17.5,P0) for a in(30,150,270)])
add("enc_chip","Angle chip AS5047P, TSSOP14","chip",lambda:tssop(),[Pos(0,0,P0)]); add("enc_chip_leg","Chip leg","solder",lambda:tssop_leg(),[Pos(0,0,P0)*q for q in tssop_legs()])      # its face stands 1.0 from the magnet, its die about 1.55
add("enc_part","Board capacitor 0603","ceramic",lambda:box(1.6,.8,.7),[Pos(x,0,P0) for x in(-4.5,4.5)])
cy=az(ENC)*Pos(23.2,0,-45.9)
add("enc_conn","Encoder connector, 7 way","plastic_white",lambda:(box(6.4,10.2,2.75,.25)-Pos(1.2,0,.6)*box(5,8.8,1.9)).cut(*[box(2.4,.42,.42,at=(-2.4,y,1.39)) for y in(-3.75,-2.5,-1.25,0,1.25,2.5,3.75)]),[cy]); add("enc_conn_pin","Encoder connector pin","pcb_gold",lambda:(Rot(0,90,0)*box(.4,.4,3.4)).fuse(box(3.4,.4,.4,at=(-1.6,0,-.1))),[cy*Pos(-1.6,y,1.5) for y in(-3.75,-2.5,-1.25,0,1.25,2.5,3.75)])
add("sensor_lead","Leads of the temperature sensor, to the encoder board","cable_black",lambda:run([(cos(radians(a))*r,sin(radians(a))*r,z) for a,r,z in((50,22.1,-40.3),(50,21.6,-41.),(50,20.4,-41.8),(50,19.6,-42.6),(50,19.4,-43.085))],.32,8),[R(-1.1),R(1.1)])
# ================================================================== motor connector; its mouth looks along the drive towards the motor's end, at L.PORTS["ankle_motor"]
def conn():
    c=Pos(29.1,0,-33)*box(6.0,16.2,10.5,.5)+Pos(27.6,0,-23)*box(3.1,16.2,3.4,.4)+[Pos(27.1,q*CY_,-23)*box(2.1,3.5,12.,.3) for q in(-1,1)][0]+Pos(27.1,CY_,-23)*box(2.1,3.5,12.,.3)
    c=c.cut(*[Pos(29.2,y,-34)*cyl(1.55,7) for y in(-4.7,0,4.7)],*[Pos(29.2,y,-28)*(cyl(1.02,8)+turned([(0,4.6),(1.02,4.6),(1.9,6.5),(1.9,12),(0,12)])) for y in(-4.7,0,4.7)],Pos(32.2,0,-29.5)*Box(.8,11,3.5),*[X(0,-13.2,20)*Pos(0,y,0)*cyl(1.05,12) for y in(-CY_,CY_)])
    return c
if not RIBBON: add("motor_conn","Motor connector, three phases","plastic_black",lambda:conn(),[az(CONN)])
if not RIBBON: add("motor_conn_pin","Connector pin, phase","pcb_gold",lambda:chamfcyl(.9,8.5,.3,-36.1),[az(CONN)*Pos(29.2,y,0) for y in(-4.7,0,4.7)])
ACLAMP=False                                                               # clamp of the loom's six phase wires d 1.4 under the plug's lower screw: drawn, off until the loom's wires are settled
def LEG(): t=radians(13.779); O=lambda p:Vector(p[1],cos(t)*(p[0]+20)-sin(t)*(p[2]-198),-sin(t)*(p[0]+20)-cos(t)*(p[2]-198)); a,b,c=O((0,0,0)),O((1,0,0)),O((0,0,1)); return Location(Plane(origin=a,x_dir=b-a,z_dir=c-a))      # leg coordinates seen from the drive's own
LOWER,LX=-1,-3.4                                                           # which screw; the tongue's middle, below the screw
AW=(7.8,9.2,10.6,-19.0,-20.4,1.4,198.,201.)                                # wires' middles x, y; size; the clamp's lower and upper edge
def aclamp():
    x0,x1=AW[0]-.75,AW[2]+.75; b=LEG()*(Pos((5.2+x1+2.6)/2,(AW[4]-.65-16.3)/2,AW[6])*box(x1+2.6-5.2,-16.3-AW[4]+.65,AW[7]-AW[6],.2)); q=az(CONN)*X(0,-13.2,28.16)*Pos(0,CY_ if LOWER>0 else -CY_,0)
    t=q*(box(5.,5.,1.,.2)+Pos(LX,0,0)*box(7.4,5.,1.,.2)); return (b+t).cut(q*cyl(1.1,6,-3),LEG()*(Pos((x0+x1)/2,AW[4]-1.,AW[6]-1)*box(x1-x0,2*(AW[3]-AW[4]+.7+.35),6)),LEG()*(Pos(x1+1.35,AW[4]-1,(AW[6]+AW[7])/2)*Rot(-90,0,0)*cyl(.65,4.4)))
def alid(): x1=AW[2]+.75; return LEG()*((Pos((4.3+x1+2.6)/2,AW[4]-.65-.42,AW[6])*box(x1+2.6-4.3,.8,3.,.1)+Pos(4.7,AW[4]-.25,AW[6])*box(.8,2.4,3.,.1)).cut(Pos(x1+1.35,AW[4]-3,(AW[6]+AW[7])/2)*Rot(-90,0,0)*cyl(.9,6)))
if not RIBBON: add("motor_conn_screw","Cap screw M2 x 5, connector","steel_black",lambda:screw(2,5),[az(CONN)*X(0,-13.2,28.16)*Pos(0,y,0) for y in(-CY_,CY_) if not(ACLAMP and y*LOWER>0)])
if ACLAMP and not RIBBON: add("wire_clamp","Clamp of the motor's phase wires","al_black",lambda:aclamp()); add("wire_clamp_lid","Lid of the wire clamp, bent sheet","steel_black",lambda:alid()); add("wire_clamp_screw","Cap screw M2 x 6, plug and wire clamp","steel_black",lambda:screw(2,6),[az(CONN)*X(0,-13.2,29.16)*Pos(0,LOWER*CY_,0)]); add("wire_lid_screw","Button screw M1.6 x 4, lid","steel_black",lambda:screw(1.6,4.,"button"),[LEG()*Pos(AW[2]+2.1,AW[4]-1.47,(AW[6]+AW[7])/2)*Rot(90,0,0)])
add("label","Motor data label","label",lambda:tube(26.9,26.62,12.6,-35.3)&Pos(26,0,-36)*box(6,20,15))
K.done()

import sizes; sizes.check("adrive")                                         # outside measures against the numbers in the names
