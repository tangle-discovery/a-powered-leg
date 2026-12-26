"""KNEE DRIVE: frameless motor, power-off brake, encoder, ball screw, push tube. Drawn along its own axis with z = station s (s=0 at the trunnion, + towards the knee eye),
then placed by A0 = kdrive_at(0). Local x is the leg's y (left), local y points to the rear. All sizes are assumed."""
# What carries what (sums: analysis/leg2/drivejoints.py): a folding knee pushes the screw back, 4.25 kN in a stumble: shoulder, ball bearing's inner ring, needle bearing, lip of the neck, dowelled flange, trunnions.
# A pulling knee: lock nut, sleeve, hub, spacer, inner ring, balls, outer ring, bearing nut. Rotor torque: glue, hub, taper sleeve, shaft. Brake torque: disc, hexagon, key, shaft. The two torques never meet in one nut.
# Hand release: three balls between ramps lift the armature evenly; a pin through the can's rear slot turns the ramp ring 12 degrees. Open: the stator is held by glue alone; no seal in the release slot.
from drivekit import *
K=Kit("kdrive"); A0=kdrive_at(0); BD,RD="kbody","krod"
def add(id,name,mat,shape,at=None,g=BD,tol=None):
    try: s=shape() if callable(shape) else shape
    except Exception as e: import traceback; print("  FAILED",id); traceback.print_exc(limit=-3); K.bad.append(id+": not built"); return
    if isinstance(s,(list,tuple)): s=G(m3.Manifold.batch_boolean([q.m for q in s],m3.OpType.Add))
    if not s.is_valid: K.bad.append(id+": not valid")
    K.add(id,name,mat,s,[A0*q for q in at] if at else A0,g)
RIBBON=bool(__import__('os').environ.get('RIBBON'))                     # the flat ribbon's block in place of the motor's plug (v2/motorlugs.py): off until ribbon and frame are committed with it
if RIBBON: import motorlugs as ML; ICAN=A0.inverse(); FOOT=[ICAN*q for q in ML.foot()]
PORT=-138.                                                            # angle at which leads leave the can: front right, towards L.PORTS
# ================================================================== housing, lower part: motor and brake can
RAD=[10+60*i for i in range(6)]; BS=-45.2                             # radial screws that hold the brake body
RSA=51.                                                              # the stop of the release cable, angle
port=lambda k:tuple((A0.inverse()*Pos(*L.PORTS[k])).position)
PM,PB,PE=port("knee_motor"),port("knee_brake"),port("knee_encoder"); PM=(PM[0],PM[1]+1.5,PM[2]); pol=lambda p:(hypot(p[0],p[1]),degrees(atan2(p[1],p[0])),p[2])      # the motor plug stands 1.5 mm further back than layout's port: 1 mm of air to the battery's back at every knee angle
rm,am,sm=pol(PM); rb,ab,sb=pol(PB); re_,ae,se=pol(PE)
def SIDE(s,z): return Location(Plane(origin=(26.5*s,0,z),x_dir=(0,s,0),z_dir=(s,0,0)))        # on the flat at the left (1) or right (-1), letters upright
def can():
    b=turned([(25.05,-54),(26.5,-54),(27,-53.5),(27,8.5),(26.5,9),(19.6,9),(19,8.4),(19,2.6),(25.05,2.6)])
    comb=[tube(30,26,1.,-41.5+2*i) for i in range(17)]
    keep=[Pos(s*27,0,-43)*box(12,19,23,1) for s in(-1,1)]+[R(PORT)*Pos(27,0,-44)*box(12,13,26,1)]
    keep+=[X(a,q,27)*box(6.4,6.4,8,1,at=(0,0,-4)) for a,q in((am,-8.5),(ab-14,sb-4.4),(ab+14,sb-4.4),(RSA,-37.),(RSA,-25.4))]      # no groove where a small screw is tapped into the wall: analysis/leg2/threads.py
    if RIBBON: keep+=[Pos(-27,-.5,-43)*box(12,17,26,1)]
    b=b-[c.cut(*keep) for c in comb]
    b=b.cut(*[Pos(s*(26.5+5),0,-42)*box(10,18,21) for s in(-1,1)])
    b=b.fuse(*[(Rot(0,90*s,0)*cyl(12.3,2.9,25.2)).cut(cyl(27.05,10,8.95)) for s in(-1,1)],*[Rot(0,90*s,0)*turned([(0,27),(6.55,27),(6.55,28.1)]+[(6.55-.56*sin(radians(t)),28.66-.56*cos(radians(t))) for t in(15,30,45,60,75,90)]+[(5.99,38.5),(5.6,38.9),(0,38.9)]) for s in(-1,1)])
    h=[Pos(s*(41.2),0,0)*Rot(0,90,0)*Cylinder(1.25,18) for s in(-1,1)]
    h+=[q*cyl(1.35,7,2.8) for q in ring(8,23,0,22.5)]+[q*cyl(1.5,7,2.8) for q in ring(2,23,0,0)]
    h+=[X(a,BS,24)*(cyl(1.35,6,-3)+cyl(2.35,4,1.4)) for a in RAD]
    h+=[X(PORT,-23,24)*box(4.6,8.6,8,2.2,at=(0,0,-3)),X(PORT,-44,24)*box(3.4,5.6,8,1.6,at=(0,0,-2)),R(-122)*Pos(25,0,-55)*box(8,6,3.6),*([q*cyl(.8,8,-7.5) for q in FOOT] if RIBBON else [X(am,-8.5,20)*cyl(.8,9)])]
    h+=[R(90)*sector(24,30,30,4.,-33.2)]+[X(RSA,q,20)*cyl(.8,9) for q in(-37.,-25.4)]
    b=b+((Pos(-23.,-11.8,-50.2)*box(5.,4.6,9.6))&cyl(29.9,20,-54)).cut(cyl(25.6,30,-55),*[Pos(-25.3,-11.8,z)*box(.9,6,1.) for z in(-48.82,-42.98)])       # seat for the sensor plug, stands on the bar the can is turned from; the plug is glued to it
    h+=[X(ab+a,sb-4.4,20)*cyl(.8,9) for a in(-14,14)]
    if RIBBON: h.append(Rot(0,-90,0)*turned([(13.5,26.7),(23,26.7),(24,27.7),(13.5,27.7)]))      # the ribbon moves .15 sideways when the frame tilts: .3 taken off the can under its ring
    b=b.cut(*h); sd=1 if RIBBON else -1; b=engrave(b,"KD-1",5.2,SIDE(sd,-29.5),.25); return engrave(b,"02 / 48",2.6,SIDE(sd,-37.5),.25)
add("can","Housing, lower part: motor and brake can","al_titan",lambda:can(),tol=.05)
# each trunnion swings in a bought dry ball ring, GE 12 C (12 x 22 x 10, outer ring 7 wide, ball d 18): the frame's bores tilt. The outer ring is pressed into the frame, the inner one glued on the stub when the frame goes on; the stub's M3 is only for a puller
add("trunnion_sleeve","Ball ring GE 12 C of the trunnion: inner ring","steel_ground",lambda:(chamfcyl(8.99,10.,.3,28.6)&Pos(0,0,33.6)*G(m3.Manifold.sphere(8.99,96)))-cyl(6.,12,27.6)-turned([(0,28.5),(6.3,28.5),(6.3,28.6),(6.,28.9),(6.,38.3),(6.3,38.6),(6.3,38.7),(0,38.7)]),[Rot(0,90*s,0) for s in(-1,1)])
add("trunnion_race","Ball ring GE 12 C of the trunnion: outer ring with its dry lining","bronze",lambda:chamfcyl(10.99,7.,.3,30.1)-Pos(0,0,33.6)*G(m3.Manifold.sphere(9.01,96)),[Rot(0,90*s,0) for s in(-1,1)],"shank")
add("trunnion_washer","Trunnion thrust disc, greased: heat goes through it into the frame","bronze",lambda:tube(12.3,9.2,.22,28.13),[Rot(0,90*s,0) for s in(-1,1)])
# ================================================================== housing, upper part: bearing seat, slim neck, gland seat
WIN=(0,60,120,180,240,300); WINS=(32,52,72,92)
GZ=11.                                                                 # station of the bearings' grease hole
def upper():
    b=turned([(18.3,3.6),(18.9,4.2),(18.9,5.05),(17.6,5.05),(17.6,7.4),(18.9,7.4),(18.9,9),(26.5,9),(27,9.5),(27,12.5),(26.5,13),(20,13),(19.6,13.6),(18.9,19.5),(17.4,22),(15.2,23.6),(15.2,112),(18.5,115.),(18.9,115.4),(16.4,115.4),(16.4,117.6),(18.9,117.6),(18.9,124),(18.5,124.5),(14,124.5),(13.6,124.1),(13.6,16.7),(13.5,16.6),(13.5,13.45),(13.02,13.2),(13.02,5.1),(13.55,4.5)]+[(12.85+.7*cos(radians(t)),3.9+.7*sin(radians(t))) for t in(0,-15,-30,-45,-60,-75)]+[(12.85,3.2),(7,3.2),(7,1.3),(7.3,1.),(8.9,1.),(8.9,.2),(9.1,0),(14.2,0),(15,.4),(17.3,.4),(17.7,.8),(17.7,3.4),(18.1,3.6)])
    f=[R(30*a+15)*Rot(90,0,0)*poly([(14.9,17),(18.5,18),(18.95,24),(18.95,114),(18.5,117),(14.9,117)],1.5,-.75) for a in range(12)]
    b=b.fuse(*f,X(90,107,14.5)*cyl(3.2,1.3),*[tube(18.95,14.9,1.5,s) for s in(41.3,61.3,81.3,101.5)]).cut(tube(20,16.4,2.2,115.4))      # groove for the gaiter's bead
    h=[q*(cyl(1.6,8,8)+cyl(3.0,12,11.4)) for q in ring(8,23,0,22.5)]+[q*cyl(1.5,8,8) for q in ring(2,23,0,0)]
    h+=[q*cyl(.9,8,118) for q in ring(6,16.6,0,0)]
    h+=[X(90,107,12)*cyl(1.25,8),X(90,GZ,12)*cyl(.6,16),X(90,GZ,21)*cyl(1.02,8)]      # two ways for grease, both look to the leg's rear: to the nut, to the bearings
    h+=[X(a,s,15)*box(14.5,4.6,8,2.2,at=(0,0,-5)) for a in WIN for s in WINS]
    return b.cut(*h,Pos(0,-26.45,80)*Box(60,20,110))      # flat front: with the knee at 120 it swings to within a millimetre of the battery
add("upper","Housing, upper part: bearing seat and slim neck","al_titan",lambda:upper(),tol=.05)
add("sight","Sight window over the screw","glass",lambda:(tube(15.1,13.7,20,-10)&X(0,0,15)*box(14.4,4.5,8,2.15,at=(0,0,-4))),[R(a)*Pos(0,0,s) for a in WIN for s in WINS])
CLAMP=False                                                                # the loom's wire clamp at the eighth flange screw: drawn, off until the lead's size is settled
add("flange_screw","Cap screw M3 x 8, housing flange","steel_black",lambda:Pos(0,0,11.4)*screw(3,8),[q for i,q in enumerate(ring(8,23,0,22.5)) if i!=4 or not CLAMP])
CL=R(202.5)*Pos(23,0,0)                                                   # the eighth flange screw also holds the clamp of the loom's motor leads (x -21.5; y -2.32, 0, 2.28; d 2.0) and brake wires (y -4.12; x -20.9, -22.1; d 1.0): places from the loom's solved ways
LW,LP,LM=2.0,2.3,-.02                                                    # motor lead: slot width, pitch, middle slot: the loom's owner sets them
def wclamp():
    e=LM+LP+LW/2+.7; b=Pos(-20.95,(e-5.35)/2,13.02)*block(3.1,e+5.35,5.98,.2)+(Pos(-21.4,-7.,13.02)*box(3.8,5.4,1.58)&cyl(24.6,9,10))+CL*cyl(2.85,3.2,11.4)
    return b.cut(CL*cyl(1.6,8,10),cyl(19.78,30,0),*[Pos(-20.5-LW/2,LM+i*LP,10)*cyl(LW/2,12)+Pos(-22.-LW/2,LM+i*LP,10)*box(3.,LW,12) for i in(-1,0,1)],Pos(-22.,-4.12,10)*box(3.2,1.0,12))
def wlid(): e=LM+LP+LW/2+.7; return (Pos(-22.9,(e-5.9)/2,14.62)*box(.8,e+5.9,4.3,.1)).fuse(Pos(-21.4,-8.75,14.62)*box(3.8,5.7,.8)&cyl(24.9,9,10)).cut(CL*cyl(1.6,8,10),cyl(19.1,30,0))
if CLAMP: add("lead_clamp","Clamp for motor leads and brake wires","al_black",lambda:wclamp()); add("lead_clamp_lid","Lid of the lead clamp, bent sheet","steel_black",lambda:wlid()); add("clamp_screw","Cap screw M3 x 12, flange and lead clamp","steel_black",lambda:Pos(0,0,15.42)*screw(3,12),[CL])
add("flange_dowel","Dowel d 3 x 9, housing flange","steel_ground",lambda:chamfcyl(1.5,9,.3,3.8),ring(2,23,0,0))
add("flange_oring","O-ring between housing parts","rubber",lambda:Torus(18.49,.89),[Pos(0,0,6.22)])      # drawn free: cord 1.78 in a groove 1.4 deep and 2.35 wide
# ================================================================== stator
Z0,Z1=-16.,-2.; ZC=-9.
EP=(-27.2,-14.5,-45.4); eh=lambda i:EP[2]-(i-3)*1.25                     # sensor plug: beside the can at the right, opening looks forwards (leg +x), contact 1 on top; above z 257, so that the wall at z 250 stays closed
def sens(i):
    """way of the winding sensor's two wires: out beside the phase leads, back along the can, into the encoder plug (contact 1; and together with 3.3 V in contact 2)"""
    w=(1.35,-1.35)[i]; a1=PORT+degrees(w/26.); d=.37*(2*i-1); o=[(22.1+d,-186.6,-21.7),(22.2+d,-185.4,-22.4),(22.4+d,-182.,-23.7),(22.9+d,-165.,-24.3),(23.6+d,a1-5,-24.6),(24.6,a1-.6,-24.65),(26.6,a1,-24.65),(28.2,a1-1.,-24.7-1.1*i),(28.6,-152.,-26.4-.8*i),(28.,-161.+1.7*i,-29.6-.4*i),(27.75+.6*i,-165.2+1.3*i,-33.)]
    return [(r*cos(radians(a)),r*sin(radians(a)),z) for r,a,z in o]+[[(-27.,-5.4,-37.),(-26.95,-6.1,-40.2),(-27.2,-7.6,-41.5)],[(-28.1,-4.6,-37.),(-28.7,-5.2,-40.6),(-28.35,-7.8,-42.2)]][i]+[(EP[0]-.25*i,-9.8+.6*(1-i),eh(i)+.1*i),(EP[0],-11.,eh(i))]
IN_RESIN=motor(add,ZC,[PORT-24,PORT+24,PORT+46],(-190,-1))
add("stator_spacer","Stator locating ring","al_milled",lambda:tube(25,23.7,2.58-Z1,Z1))
# ================================================================== rotor
bal=ring(8,11.2,0,0)
add("back_iron","Rotor back iron","steel",lambda:ctube(16.7,15.02,16.1,-17.05))
add("hub","Rotor hub","al_milled",lambda:turned([(6.9,-18),(14.4,-18),(15,-17.4),(15,-.95),(16.4,-.95),(16.4,-.4),(15.3,-.4),(14.8,-.8),(8.1,-.8),(8.1,.1),(7.4,.8),(5.95,.8)]).cut(*[q*cyl(2.9,30,-20) for q in bal]))
add("taper_sleeve","Taper sleeve","steel_ground",lambda:turned([(5.01,-19),(8.2,-19),(8.2,-18.1),(6.88,-18),(5.92,.8),(5.01,.8)])-Pos(5.8,0,-10)*Box(4,.7,30))
add("hub_spacer","Spacer through the needle bearing","steel_ground",lambda:ctube(5.95,5.01,5.4,.8,.15))
TABS=lambda: [q*Pos(1.4,0,0)*box(2.8,1.8,.6,at=(0,0,-19.6)) for q in ring(9,7.2)][1:]
add("tab_washer","Tab washer, one tab bent into the nut","steel",lambda:(tube(7.6,5.05,.6,-19.6)+Pos(0,-4.86,-19.6)*box(1.5,.56,.6)).fuse(*TABS(),Pos(8.45,0,-22.2)*box(.6,1.8,3.2),Pos(7.9,0,-19.6)*box(1.7,1.8,.6)))
add("lock_nut","Lock nut M10 x 0.75","steel_black",lambda:(tube(8.3,5,3.2,-22.8)-[q*box(3,2.4,5,at=(0,0,-23.5)) for q in ring(4,8.6)]))
# ================================================================== bearings of the screw, all put in from the front through the neck: 3.2 .. 15
add("washer_housing","Thrust washer 26 x 12 x 1, against the lip","steel_ground",lambda:ctube(13,6.05,1,3.2,.15))
add("needle","Needle d 2 x 5 of the thrust bearing 26 x 12 x 2","steel_ground",lambda:chamfcyl(1,5,.12),[R(18*i)*Pos(7.2,0,5.2)*Rot(0,90,0) for i in range(20)])
add("needle_cage","Cage of the needle thrust bearing","steel",lambda:ctube(12.9,6.05,1.1,4.65,.1).cut(*[R(18*i)*Pos(9.7,0,5.2)*Box(5.2,2.08,3) for i in range(20)]))
add("washer_shaft","Thrust washer 26 x 10 x 1, turns with the screw","steel_ground",lambda:ctube(12.9,5.02,1,6.2,.15))
add("bearing_shim","Shim under the inner ring","steel_ground",lambda:tube(6.9,5.02,.3,7.2))
def angular():
    """angular contact bearing 22 x 10 x 6: the outer ring has a shoulder on the front side only, the inner ring on the rear side only. It carries the screw when it is pulled forwards, not when pushed back"""
    g=Torus(8.,1.62); z=7.5
    o=turned([(9.7,z+.1),(10.8,z),(11,z+.2),(11,z+5.8),(10.8,z+6),(8.95,z+6),(8.75,z+5.8),(8.75,z+3),(9.7,z+3),(9.7,z+.1)])-Pos(0,0,z+3)*g
    i=turned([(5.2,z),(7.05,z),(7.25,z+.2),(7.25,z+3),(6.4,z+3),(6.4,z+5.9),(5.2,z+6),(5.02,z+5.8),(5.02,z+.2)])-Pos(0,0,z+3)*g
    b=ring(11,8.,z+3); c=tube(8.55,7.5,3.4,z+1.3).cut(*[R(360*i/11)*Pos(7,0,z+3)*Rot(0,90,0)*cyl(1.61,3) for i in range(11)]); return o,i,b,c
AB=angular()
add("pull_outer","Angular contact bearing 22 x 10 x 6: outer ring","steel_ground",AB[0]); add("pull_inner","Angular contact bearing 22 x 10 x 6: inner ring","steel_ground",AB[1])
add("pull_ball","Angular contact bearing: ball d 3.175","steel_ground",lambda:Sphere(1.5875),AB[2]); add("pull_cage","Angular contact bearing: cage","brass",AB[3])
add("bearing_sleeve","Sleeve round the ball bearing","steel_ground",lambda:greased_sleeve(5.9,GZ-.6,7.6))
add("bearing_nut","Bearing nut M27 x 0.75, four slots","steel_black",lambda:ctube(13.47,9.75,3.,13.5,.2).cut(*[q*box(3,2.6,1,at=(0,0,15.7)) for q in ring(4,13)]))
# ================================================================== ball screw
S0=15.; SL=105.5
def shaft():
    j=turned([(0,-47),(3.7,-47),(4,-46.7),(4,-33.05),(4.5,-33.05),(4.5,-23.4),(4.95,-22.9),(4.95,-19.8),(5,-19.6),(5,13.5),(5.9,13.5),(5.9,15.3),(0,15.3)])
    j=j.cut(cyl(1.5,4.2,-47.2),Pos(4.6,0,-47.5)*box(2.0,2.,19.4),tube(5,4.3,.9,-28.2),Pos(0,-5,-23.6)*box(2,1.6,5.))       # hole for the magnet's holder, seat of the brake key, groove of the snap ring, slot for the washer's tongue
    return j+Pos(0,0,S0)*ballscrew(12,4,SL,6.48,1.69)
add("screw","Ball screw d 12 lead 4 with its journals, one piece","steel_ground",lambda:shaft(),tol=.03)
# ================================================================== brake
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/analysis/leg2"); import brakeparts as BP
BZ=BP.BACK; BT=BP.TOP; BG=BP.GROOVE; BI=BP.POLE[1]; brk=ring(3,22.2,0,40); SPR=ring(BP.N,BP.RING,0,30); REST=6.                    # drawn with the power off: springs press the armature on the disc; 0.3 of air to the magnet body
def bbody():
    b=turned([(8,BZ),(24.4,BZ),(24.95,BZ+.5),(24.95,BT-.4),(24.5,BT),(20.4,BT),(20.4,BG),(BI,BG),(BI,BT),(5.4,BT),(5.4,-42.2),(8,-42.2)])
    return b.cut(*[q*(cyl(1.55,20,BZ-2)+cyl(2.95,4.2,BZ-1)) for q in brk],*[q*cyl(BP.HOLE,8,BP.FLOOR) for q in SPR],X(PORT,-44,16)*cyl(1.7,12),R(PORT)*Pos(17,0,-45.4)*cyl(1.7,4),*[X(a,BS,19.5)*cyl(1.26,8) for a in RAD],*[q*cyl(.85,5,BZ-1) for q in ring(3,20,0,90)])
add("brake_body","Brake magnet body","steel",lambda:bbody())
add("brake_mount","Flat screw M2.5 x 6, brake to can","steel_black",lambda:Pos(0,0,26.75)*screw(2.5,6,"flat"),[X(a,BS) for a in RAD])
def coil_way():
    """one wire, 80 turns drawn: starts under the coil, winds inwards, then layer upon layer, down the outside and back, so that both ends lie side by side at the leads. Steps from ring to ring and from layer to layer stand on opposite sides"""
    C=[(i,0) for i in range(6,-1,-1)]
    for j in range(1,8): C+=[(i,j) for i in (range(9) if j%2 else range(8,-1,-1))]
    C+=[(9,j) for j in range(7,-1,-1)]+[(8,0),(7,0)]; q=lambda c:(BP.COIL_R0+.73*c[0],BG+.36+.74*c[1]); a=0.; W=24.; K=[(0.,*q(C[0]))]
    for c,d in zip(C,C[1:]):
        m=90. if c[0]==d[0] else 180.; t=m+360*np.ceil((a+W-m)/360) if a else m; K+=[(t-W,*q(c)),(t+W,*q(d))]; a=t+W-.01
    K.append((360*np.ceil(a/360)-1.,*q(C[-1]))); K=np.array(K); A=np.unique(np.r_[np.arange(0,K[-1,0],6.),K[:,0]]); r,z=np.interp(A,K[:,0],K[:,1]),np.interp(A,K[:,0],K[:,2]); A=np.radians(A+PORT); return np.c_[r*np.cos(A),r*np.sin(A),z]
add("brake_coil","Brake coil, wound","copper_wire",lambda:run(coil_way(),.358,9),tol=.04)
add("brake_potting","Brake coil potting ring","plastic_black",lambda:tube(20.35,BI+.05,.35,BT-.45))
add("brake_shim","Shim .05 on the inner pole, sets the holding gap","brass",lambda:tube(BI-.2,5.6,BP.SHIM,BT).cut(*[q*cyl(BP.HOLE+.1,2,BT-1) for q in SPR]))      # without it nothing but rough faces keeps armature and pole apart: analysis/leg2/braketest.py
for n,m,sh,pl in bearing(16,8,5): add("rear_"+n,"Rear bearing 16 x 8 x 5: "+n,m,sh,[Pos(0,0,-44.7)*q for q in pl])
add("rear_sleeve","Sleeve between rear bearing and brake hub","steel_ground",lambda:tube(5.1,4.02,9.15,-42.2))
def nest(q,hand):
    """a spring as it stands with the brake shut: end turns closed, active turns spread; hand -1: wound the other way"""
    d,n=q["d"],q["active"]; N_=int((n+1.6)*24); L_=BP.LENGTH; e=.8*d*1.0; z=lambda t: d/2+(t*d*1.002 if t<.8 else .8*d*1.002+(t-.8)*(L_-d-1.6*d*1.002)/n if t<.8+n else L_-d/2-(n+1.6-t)*d*1.002)
    return run([(q["D"]/2*cos(2*pi*i/24),hand*q["D"]/2*sin(2*pi*i/24),z(i/24)) for i in range(N_+1)],d/2*.995,8)&cyl(3,L_-.01,.005)      # ends ground flat
for i_,n_,q_,h_ in(("brake_spring","Brake spring, wire 0.95, outer of a nest",BP.OUT,1),("brake_spring_inner","Brake spring, wire 0.6, inner of a nest, wound the other way",BP.IN,-1)): add(i_,n_,"steel",lambda q_=q_,h_=h_:nest(q_,h_),[q*Pos(0,0,BP.FLOOR) for q in SPR])
LOBE=[106+120*i for i in range(3)]; RB_=21.7                                                        # the three balls of the release, on radius RB_
def ramp(turn,face,up):
    """a groove for a ball d 2.5 that gets 0.23 shallower over 7 degrees; at rest the ball has .15 of play, so that worn lining does not lift the brake (4.6 degrees, 2.3 mm of cable, before it opens); 12 degrees lift .24, less than the .25 to the shim; face: station of the surface, up: which side is solid"""
    return G(m3.Manifold.batch_hull([m3.Manifold.sphere(1.265,20).translate((RB_*cos(radians(a)),RB_*sin(radians(a)),face+up*(d-1.25))) for a,d in((0.,1.16),(turn,.93))]))
def arm_():
    b=chamfcyl(23.9,BP.PLATE,.3,BP.FACE-BP.PLATE).cut(cyl(6.2,9,-40),*[q*cyl(BP.HOLE,BP.PLATE-BP.WEB+3,BP.FACE-BP.PLATE-3) for q in SPR],*[q*cyl(2.15,9,-40) for q in brk],*[Pos(q.position.X*1.09,q.position.Y*1.09,0)*cyl(2.15,9,-40) for q in brk])
    return b.cut(*[R(a)*ramp(-7.,-33.1,-1) for a in LOBE])
add("armature","Brake armature plate","steel_ground",lambda:arm_())
def rring():
    b=ctube(20.05,19,3.2,-32.8,.15).fuse(*[R(a)*sector(19.6,24,88,3.2,-32.8) for a in LOBE])
    return b.cut(*[R(a)*ramp(7.,-32.8,1) for a in LOBE],X(90+REST,-31.2,20)*cyl(1.05,6))
add("release_ring","Release ring with three ramps","steel_ground",lambda:rring())
add("release_ball","Release ball d 2.5","steel_ground",lambda:Sphere(1.25),[R(a)*Pos(RB_,0,-32.95) for a in LOBE])
add("release_washer","Slide washer of the release ring","ptfe",lambda:tube(20,19,.3,-29.6))
add("release_pin","Release pin, screwed into the ring through the can","paint_orange",lambda:(turned([(0,21.),(1.05,21.),(1.23,21.2),(1.23,24.02),(1.75,24.02),(1.75,27.6),(2.6,27.6),(2.75,27.8),(2.75,31.),(2.4,31.4),(0,31.4)])).cut(Pos(0,0,28.75)*Rot(90,0,0)*Cylinder(.55,20),Pos(0,3.45,28.75)*Rot(90,0,0)*Cylinder(1.25,3),Pos(0,0,28.75)*box(.9,9,3)),[X(90+REST,-31.2)])
CY=28.75                                                             # height of the cable over the axis; it leaves towards the leg left at x 14.5
def rstop():
    b=R(RSA)*sector(27.02,28.7,30,14.4,-38.4)+Pos(12.25,0,-33.)*box(4.5,61.2,4.9,.6); b=(b-cyl(27.02,60,-60))&Pos(20,30,-45)*box(60,60,40)
    return b.cut(Pos(0,CY,-31.2)*Rot(0,90,0)*cyl(.8,30),Pos(12.6,CY,-31.2)*Rot(0,90,0)*cyl(1.5,10),*[X(RSA,q,20)*cyl(1.1,20) for q in(-37.,-25.4)],*[X(RSA,q,28.2)*cyl(2.1,4) for q in(-37.,-25.4)])
add("release_stop","Stop for the sheath of the release cable","al_black",lambda:rstop())
add("release_stop_screw","Button screw M2 x 3, cable stop","steel_black",lambda:screw(2,2.9,"button"),[X(RSA,q,28.2) for q in(-37.,-25.4)])
add("release_spring","Return spring on the release cable","steel",lambda:Pos(-.57,CY,-31.2)*Rot(0,90,0)*coil(1.35,.35,10.565,8))
add("disc_ring","Snap ring d 9, front of the brake hub","steel",lambda:tube(5.9,4.32,.8,-28.15)-Pos(5,0,-28)*Box(4,3,3))
add("friction_disc","Brake friction disc, hexagon bore","plastic_black",lambda:(cyl(18.6,3.8,-33.1)-prism(6,7.24,9,-36)).cut(*[R(45*i+22.5)*Pos(14.4,0,-33.4)*box(8.,1.2,1.1) for i in range(8)],*[R(45*i+22.5)*Pos(14.4,0,-30.1)*box(8.,1.2,1.1) for i in range(8)]))
add("disc_carrier","Friction disc hub, six flats","steel",lambda:(prism(6,7.15,4.9,-33.05)-cyl(4.51,10,-36)-Pos(4.7,0,-35)*box(2.6,2.,9)))
add("disc_key","Key 2 x 2","steel_ground",lambda:Pos(4.7,0,-32.98)*box(2.1,1.95,4.7,.2))
add("brake_plate","Brake end plate","steel",lambda:turned([(9,-29.3),(24.2,-29.3),(24.6,-28.9),(24.6,-26.4),(24.2,-26),(9.6,-26),(9,-26.6)]).cut(*[q*cyl(1.25,8,-32) for q in brk],*[q*cyl(1.2,8,-32) for q in ring(9,16.5,0,10)]))
add("brake_spacer","Brake spacer, guides the armature","brass",lambda:tube(2,1.55,BT*-1-29.3,BT),brk)
add("brake_screw","Cap screw M3 x 18, brake","steel_black",lambda:Pos(0,0,BZ+3.2)*Rot(180,0,0)*screw(3,18),brk)
# ================================================================== encoder and end cap
post=ring(3,20,0,90)
add("magnet_cup","Encoder magnet holder","brass",lambda:turned([(0,-43.4),(1.48,-43.4),(1.48,-47.22),(4.4,-47.22),(4.4,-48.75),(3.05,-48.75),(3.05,-47.5),(0,-47.5)]))
add("encoder_magnet","Encoder magnet d 6 x 1.4, poles across","magnet",lambda:cyl(3,1.4,-48.9))
add("encoder_board","Encoder board","pcb",lambda:cyl(23.4,1,-51.5).cut(*[q*cyl(1.1,4,-53) for q in post],R(PORT)*Pos(24,0,-52)*box(4,9,4)))
add("board_post","Encoder board post","brass",lambda:tube(2,1.05,3,-50.5),post)
add("cap_post","End cap spacer","brass",lambda:tube(2,1.05,1.5,-53),post)
add("cap_screw","Flat screw M2 x 9, end cap","steel_black",lambda:Pos(0,0,-53.95)*Rot(180,0,0)*screw(2,9,"flat"),post)
add("encoder_chip","Angle chip AS5047P, TSSOP14","chip",lambda:tssop(),[Pos(0,0,-50.5)])          # its face stands .5 from the magnet, its die about 1.05
add("chip_leg","Chip leg","solder",lambda:tssop_leg(),[Pos(0,0,-50.5)*q for q in tssop_legs()])
add("chip_part","Ceramic capacitor 0603","ceramic",lambda:box(1.6,.8,.7),[Pos(x,0,-52.2) for x in(-4.5,4.5)])
add("end_cap","Encoder end cap","al_black",lambda:engrave(turned([(0,-54),(24.5,-54),(24.9,-53.6),(24.9,-53),(0,-53)]).cut(*[q*turned([(0,-55),(1.95,-55),(1.95,-53.8),(1.05,-52.9),(1.05,-52),(0,-52)]) for q in post]),"KD-1",7,Pos(0,0,-54)*Rot(180,0,0),.25))
# ================================================================== ball nut 107 .. 124
r0=6.48; ph=lambda s:(s-S0-1)*90.                                   # angle of the ball track at station s
N0=107.; T0,T1=110.,116.; RT=((1,116.),(-1,110.))
def rpath(y0=2.):
    """middle line of the return tube: out of the track, over the nut, back into it"""
    (a,za),(b,zb)=RT; m=(za+zb)/2; return [(r0,y0,za),(r0,5,za),(r0,7.2,za)]+[(r0-3+3*cos(radians(t)),7.2+3*sin(radians(t)),za) for t in(20,45,70,90)]+[(0,10.2,m)]+[(-r0+3-3*cos(radians(t)),7.2+3*sin(radians(t)),zb) for t in(90,70,45,20)]+[(-r0,7.2,zb),(-r0,5,zb),(-r0,y0,zb)]
DB=3.175; EX=(DB-2.38)/2                                             # 1/8 inch balls: 3/32 inch ones left a stumble only 4 % of reserve with a micrometre of error in size (analysis/leg2/contact.py)
def back(gap=DB+.06):
    P=np.array(rpath(DB+.06)); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; n=int(d[-1]/gap)+1; return [tuple(np.interp(d[-1]*i/(n-1),d,P[:,k]) for k in range(3)) for i in range(n)]
def nutb():
    b=turned([(6.9,N0),(10.8,N0),(11.4,N0+.6),(11.4,118),(12.5,118),(12.9,118.4),(12.9,123.4),(12.5,123.9),(9.4,123.9),(9,123.5),(9,118.7),(6.9,118.7)])
    b=b-R(ph(T0-.12))*run(helix(r0,4,T0-.12,T1+.12),1.69,20)-run(rpath(4.),1.68+EX,20)
    b=b.cut(tube(8.3,6,1.2,N0-.2),Pos(0,14.2,N0-1)*box(30,10,12.1),*[Pos(s*r0,-1,z)*Rot(-90,0,0)*cyl(1.58+EX,14) for s,z in RT],*[Pos(s*4.1,9.2,z)*box(1.3,2.,2.) for s,z in((1,114.),(-1,110.1))])     # last: room for the inside of the tube's bends
    b=b.cut(X(90,109.3,5)*cyl(.8,8))                                  # grease goes straight in between the ball's turns: this hole stands behind the neck's when the knee is bent by 4 degrees
    return b.cut(*[X(a,121.2,8)*cyl(1.25,8) for a in(30,150,270)],*[q*box(2,3,7,at=(0,0,117.5)) for q in ring(6,13,0,0)])
add("nut","Ball nut","steel_ground",lambda:nutb(),g=RD,tol=.03)
nb=int((T1-T0)/4*2*pi*r0/(DB+.05)); add("ball","Ball d 3.175 in its track","steel_ground",lambda:Sphere(DB/2),[R(ph(T0+(T1-T0)*i/(nb-1)))*Pos(r0,0,T0+(T1-T0)*i/(nb-1)) for i in range(nb)],g=RD,tol=.03); print(nb,"balls")
add("ball_return","Ball d 3.175 on its way back","steel_ground",lambda:Sphere(DB/2),[Pos(*p) for p in back()],g=RD,tol=.03)
def rtube():
    q=rpath(4.); e=[(q[0][0],1.,q[0][2])]+q+[(q[-1][0],1.,q[-1][2])]; return run(q,1.52+EX,14)-run(e,1.225+EX,20)
add("return_tube","Ball return tube","brass",lambda:rtube(),g=RD)
add("nut_wiper","Nut wiper ring","nylon",lambda:tube(8.25,6.15,.95,N0+.03),g=RD)
add("tube_set","Set screw M2.5 x 3.4, nut to push tube","steel_black",lambda:screw(2.5,3.4,"set"),[X(a,121.2,12.6) for a in(30,150,270)],g=RD)
# ================================================================== push tube and rod eye
def ptube():
    return turned([(8.97,118.72),(8.97,124),(9.6,124),(10,124.4),(10,221.9),(9.4,222.5),(8,222.5),(8,127.4),(6.6,126),(6.6,118.72)]).cut(X(0,217.5,-12)*cyl(1.5,24),*[tube(10.5,9.8,.3,s) for s in(219.4,220.3)])
add("push_tube","Push tube, ground","steel_ground",lambda:ptube(),g=RD)
add("eye_pin","Cross pin d 3 in the rod eye","steel_black",lambda:X(0,217.5,-9.7)*chamfcyl(1.5,19.4,.2),g=RD)
def eye():
    s=233.4; b=turned([(0,213),(7.4,213),(7.95,213.6),(7.95,222.55),(9.2,222.55),(9.9,223.4),(9.9,230),(0,230)])
    h=Pos(0,0,s)*Rot(0,90,0)*chamfcyl(9.95,18,.6,-9); b=b+h
    return b.cut(Pos(0,0,s)*Rot(0,90,0)*cyl(6.4,30,-15),*[Pos(q*(9.4+3),0,s)*Rot(0,90,0)*cyl(8.6,6,-3) for q in(-1,1)],Pos(0,0,s+9)*Box(30,.7,8),X(0,217.5,-12)*cyl(1.5,24),*[Pos(x,0,s+8.1)*Rot(90,0,0)*cyl(1.1,15,-.3) for x in(-5,5)],*[Pos(x,0,s+8.1)*Rot(90,0,0)*cyl(.85,9,-9) for x in(-5,5)],*[Pos(x,-3.2,s+8.1)*Rot(90,0,0)*cyl(1.95,10.02,-.02) for x in(-5,5)])
add("eye","Rod eye, split","ti",lambda:eye(),g=RD)
add("eye_bush","Rod eye bush, split, its back a barrel of radius 150: the eye tilts with the frame","bronze",lambda:Pos(0,0,233.4)*Rot(0,90,0)*turned([(5.06,-9.2),*[(6.38-q*q/300,q) for q in np.linspace(-9.2,9.2,25)],(5.06,9.2)])-Pos(0,0,240)*Box(30,.6,8),g=RD)
add("eye_clamp","Cap screw M2 x 7, eye clamp","steel_black",lambda:screw(2,7),[Pos(x,-3.2,241.5)*Rot(90,0,0) for x in(-5,5)],g=RD)
# ================================================================== gland 124.5 .. 130.5
def gland():
    b=turned([(13.4,124.5),(13.4,126.4),(10.2,126.4),(10.2,126.7),(12.8,126.7),(12.8,129.68),(13.45,129.68),(13.45,130.22),(12.8,130.22),(12.8,130.9),(18.55,130.9),(18.95,130.5),(18.95,124.5),(15.45,124.5),(15.45,125.28),(14,125.28),(14,124.5)])
    return b.cut(Pos(0,-26.45,127)*Box(60,20,20),*[q*turned([(0,120),(1.05,120),(1.05,129.3),(1.98,130.2),(1.98,135),(0,135)]) for q in ring(6,16.6,0,0)])
add("gland","Gland cap","al_black",lambda:gland())
add("gland_screw","Flat screw M2 x 9, gland","steel_black",lambda:screw(2,9,"flat"),ring(6,16.6,130.45,0))
add("gland_oring","Gland O-ring","rubber",lambda:Torus(14.6,.5),[Pos(0,0,124.78)])      # drawn free: cord 1 in a groove .78 deep
add("guide_ring","Rod guide ring","ptfe",lambda:tube(13.35,10.03,1.8,124.55)-Pos(11.6,0,125)*Rot(30,0,0)*Box(5,.4,20))
# both lips are drawn free: they stand .25 into the ground tube and .15 into the gland; in place they bend back
add("rod_seal","Rod seal","rubber",lambda:turned([(10.45,126.75),(12.95,126.75),(12.95,127.4),(12.75,127.6),(12.75,128.55),(11.5,128.55),(11.5,127.5),(11.2,127.35),(10.75,127.5),(10.4,128.55),(9.95,128.55),(9.75,128.3),(10.1,127.4)]))
add("wiper","Rod wiper","rubber",lambda:turned([(10.45,128.65),(12.95,128.65),(12.95,129.3),(12.75,129.45),(12.75,129.6),(11.8,129.6),(11.1,129.5),(10.3,130.75),(9.75,130.85),(10.15,129.6)]))
add("gland_clip","Retaining ring, gland","steel",lambda:tube(13.4,11.9,.5,129.7)-Pos(0,12.4,129)*Box(5,3,4))
# ================================================================== gaiter behind the knee, in leg axes: its bead sits in the neck's groove, its rim in the slot of collars, calf shell and front bar
import gaiter_shape as GS
def leg_(pts): c=CS([np.array(pts,float)]); c=c if c.area()>0 else CS([np.array(pts,float)[::-1]]); return c
def gaiter():
    w=m3.Manifold(m3.Mesh(*GS.skin(GS.wall(1.)[0]))); assert w.status()==m3.Error.NoError,w.status()
    bead=A0*(tube(19.9,16.2,2.,115.5)-Pos(0,-27.6,116)*Box(60,20,9)); return (G(w+rim_(-1.15,2.6,1.5))+bead)-hoop()
def rim_(i,o,t):
    P=GS.rimline(160); P=np.r_[P,(P*[1,-1])[-2:0:-1]]; c=leg_(P); return (c.offset(o,m3.JoinType.Round)-c.offset(i,m3.JoinType.Round)).extrude(t).translate((0,0,GS.ZS-t/2))
def hoop():
    P=GS.rimline(160); P=np.r_[P,(P*[1,-1])[-2:0:-1]]; c=leg_(P).offset(1.3,m3.JoinType.Round); q=np.asarray(max(c.to_polygons(),key=len)); q=q[np.r_[True,np.linalg.norm(np.diff(q,axis=0),axis=1)>.05]]; return run(np.c_[q,np.full(len(q),GS.ZS)],.5,12,closed=True)
for i_,n_,m_,f_ in(("gaiter","Knitted sleeve behind the knee, keeps sawdust and fingers out","fabric",gaiter),("gaiter_hoop","Wire hoop in the sleeve's hem","steel",hoop)): K.add(i_,n_,m_,f_(),None,"shank",.05)
# ================================================================== windings: lacing, star ring, splices, sensor
# ================================================================== leads, grommets, connectors. (u,v,s): outwards, sideways and along, in the plane of angle PORT
def lead(pts,a=PORT): c,q=cos(radians(a)),sin(radians(a)); return spl([(u*c-v*q,u*q+v*c,s) for u,v,s in pts],44)
def plug(w,t,l,n,pitch,wire=0.):
    """cable connector, mating face up at z=0, body below; x is its thickness"""
    b=G(m3.Manifold.batch_hull([CS.square((t-.5,w-.5),True).extrude(l).translate((0,0,-l)),CS.square((t,w),True).extrude(l-.5).translate((0,0,-l+.25))]))
    return b.cut(*[Pos(0,(i-(n-1)/2)*pitch,-3 if not wire else -l/2)*Box(pitch*(.56 if wire else .62),pitch*(.56 if wire else .62),8 if not wire else l+2) for i in range(n)],*[Pos(0,(i-(n-1)/2)*pitch,-l-1)*cyl(wire+.07,2.6) for i in range(n) if wire],*[Pos(s*t/2,0,-l*.45)*Box(.7,w*.7,.5) for s in(-1,1)]).fuse(Pos(t/2-.1,0,-l*.8)*block(1.4,w*.4,l*.7,.2),Pos(-t/2,w*.3,-l+.6)*block(.7,.8,l*.7,.1),Pos(-t/2,-w*.3,-l+.6)*block(.7,.8,l*.7,.1))
def pout(v):
    """from the end of its splice, down and out through the grommet at PORT; the middle lead passes under the splice of the third. The plug stands a little beside the grommet"""
    f=lambda a,t:(21.5*cos(radians(a))-t*sin(radians(a)),21.5*sin(radians(a))+t*cos(radians(a)),ZC-12.76); g=1 if v>0 else -1
    P=[f(46,-1.79),f(46,-2.6),(20.4*cos(radians(32)),20.4*sin(radians(32)),-23.7),(19.7*cos(radians(14)),19.7*sin(radians(14)),-23.85),(20.6,1.6,-23.6)] if v==0 else [f(24*g,-1.79*g),f(24*g,-2.7*g),(21.9,g*5.2,-22.5)]
    return [(u*cos(radians(PORT-am))-w*sin(radians(PORT-am)),w*cos(radians(PORT-am))+u*sin(radians(PORT-am)),z) for u,w,z in P]+[(u*cos(radians(PORT-am)),w+u*sin(radians(PORT-am)),s) for u,w,s in((24,v*1.05,-23),(28,v,-23))]
if not RIBBON:
    for k,(c,v) in enumerate(zip(("cable_black","cable_red","cable_blue"),(-2.7,0,2.7))): add(f"phase_lead_{k+1}",f"Motor phase lead {k+1}",c,lambda v=v,q=(sm,rm):run(lead(pout(v)+[(32,v+16*sin(radians(PORT-am)),-22.6),(q[1]-.4,v*1.02,-20.6),(q[1],v*1.05,-18.6),(q[1],v*1.05,q[0]-7.6)],am),1.,10))
else:
    LEGP=lambda p:tuple((ICAN*Pos(p[0],-p[1],p[2])).position); AMP=lambda q:(q[0]*cos(radians(am))-q[1]*sin(radians(am)),q[0]*sin(radians(am))+q[1]*cos(radians(am)),q[2])
    LUGWAY={2.7:[(-6.9,22.8,286.2),(-8.2,26.8,287.7),(-12.6,30.3,287.6),(-19,31.,283.8),(-25.5,29.7,279.7)],0:[(-9.2,24.2,285.2),(-10.4,28.2,284.9),(-14.5,30.5,282.2),(-20,30.6,277.),(-25.5,29.6,274.9)],-2.7:[(-11.9,25.,284.3),(-13.4,28.,280.6),(-15.8,30.2,275.6),(-19.5,30.7,271.4),(-25.5,29.6,269.4)]}      # leg x, |y|, z: from the can's port back to the block
    for k,(c,v,at_) in enumerate(zip(("cable_black","cable_red","cable_blue"),(-2.7,0,2.7),ML.KNEE["at"][::-1])): add(f"phase_lead_{k+1}",f"Motor phase lead {k+1}",c,lambda v=v,w=at_:run(spl([AMP(q) for q in pout(v)]+[LEGP(q) for q in LUGWAY[v]+[(-29.5,*w),(-31.6,*w),(-32.9,*w)]],60),1.,10))
    add("ribbon_block","Block for the motor's three lugs and the ribbon's clamp","plastic_black",lambda:ICAN*ML.knee(A0=A0)); add("ribbon_block_screw","Flat screw M2 x 3, block","steel_black",lambda:screw(2,3.1,"flat"),FOOT)
    add("ribbon_terminal","Terminal M2 with a solder cup","brass",lambda:ML.terminal(),[ICAN*q for q in ML.seats(ML.KNEE)]); add("ribbon_insert","Insert M1.6, clamp of the ribbon","brass",lambda:ML.small(),[ICAN*ML.facing(-1,ML.KNEE["face"],*ML.KNEE["bar"])])
add("stator_resin","Casting resin round the end turns","plastic_black",lambda:resin(13.9,11.5,24.95,23.62,IN_RESIN+[Pos(0,0,9)*run(lead(pout(v),am),1.05,10) for v in(-2.7,0,2.7)]+[Pos(0,0,9)*run(sens(i)[:5],.34,8) for i in(0,1)]+[Pos(0,0,9)*(X(PORT,-23,24)*box(5,9,8,2.2,at=(0,0,-1.5)))]),[Pos(0,0,ZC)],tol=.05)
if not RIBBON: add("phase_band","Numbered sleeve on a phase lead","label",lambda:tube(1.14,1.01,1.6),[R(am)*Pos(rm,v*1.05,sm-10.9) for v in(-2.7,0,2.7)])
add("phase_grommet","Grommet, motor leads","rubber",lambda:grommet(4.6,8.6,(-2.7,0,2.7),1.0).cut(*[Pos(1.65,v,-3)*cyl(.32,6) for v in(-1.35,-4.05)][:1],Pos(1.65,1.35,-3)*cyl(.32,6)),[X(PORT,-23,27)])
if not RIBBON: add("motor_plug","Motor connector, 3 way","plastic_black",lambda:plug(9.2,4.8,9,3,2.835,1.),[R(am)*Pos(rm,0,sm)])
if not RIBBON: add("motor_contact","Connector contact","pcb_gold",lambda:block(1.54,1.54,6.75,.2),[R(am)*Pos(rm,v,sm-7.75) for v in(-2.835,0,2.835)])
def bracket(h,w,r,t,side=False):
    """a foot on the can and an arm under the plug, thickness t; side: two ears round the can instead of a foot along it"""
    e=r-t/2-.37; g=Pos((e+27.02)/2,0,0)*box(e-27.02,w,h,.6)
    if side: return (g+sector(27.02,28.6,40,h,0)).cut(*[X(a,2.,28.62)*(screw(2,3,"flat",False)+cyl(1.05,4,-4)) for a in(-14,14)])
    return g.fuse(Pos(27.77,0,0)*box(1.5,w,h+4.6,.6)).cut(Pos(20,0,h+2.6)*Rot(0,90,0)*cyl(1.05,20))
if not RIBBON: add("motor_bracket","Connector bracket","al_black",lambda q=(rm,):bracket(5,8.6,q[0],4.8),[R(am)*Pos(0,0,sm-7.6)])
if not RIBBON: add("bracket_screw","Button screw M2 x 3, connector bracket","steel_black",lambda:screw(2,3.2,"button"),[X(am,-8.5,28.52)])
add("brake_bracket_screw","Flat screw M2 x 3, brake connector bracket","steel_black",lambda:screw(2,3,"flat"),[X(ab+a,sb-4.4,28.6) for a in(-14,14)])
for k,(c,v) in enumerate(zip(("cable_black","cable_red"),(-1.2,1.2))): add(f"brake_lead_{k+1}",f"Brake lead {k+1}",c,lambda v=v,q=(sb,rb):run(lead([(17.4,v*.5,BG+.006),(17.4,v*.5,BG-.1),(17.6,v*.5,-44.),(18.4,v*.5,-44.3),(20,v*.5,-44.35),(25,v*.8,-44.2),(29,v,-44),(33,v,-43.6),(q[1]-.5,v,-42.2),(q[1],v,-40.6),(q[1],v,q[0]-5.6)],ab),.6,8))
add("brake_grommet","Grommet, brake leads","rubber",lambda:grommet(3.4,5.6,(-1.2,1.2),.6),[X(PORT,-44,27)])
add("brake_plug","Brake connector, 2 way","plastic_white",lambda:plug(6,4.4,7,2,2.4,.6),[R(ab)*Pos(rb,0,sb)])
add("brake_contact","Connector contact, brake","pcb_gold",lambda:block(1.3,1.3,4.8,.2),[R(ab)*Pos(rb,v,sb-5.8) for v in(-1.2,1.2)])
add("brake_bracket","Connector bracket, brake","al_black",lambda q=(rb,):bracket(4,6.4,q[0],4.4,True),[R(ab)*Pos(0,0,sb-6.4)])
def enc_lead(i):
    """from the board through the notch, forward side to the right along the can's edge in three rows of two, up behind the plug and into it; the lead of the lowest contact turns up first"""
    v=(i-3)*.76; k=6-i; x=-27.95-.75*(1-k%2); s=-51.3-.72*(k//2); y=-6.4+.74*k; h=eh(i); r=-x; pol_=lambda r,a,z:(r*cos(radians(a)),r*sin(radians(a)),z)
    return run(spl([pol_(20.5,-120+v*2.6,-51.815),pol_(24,-121.5+v*2.2,-52.6),pol_(26.2,-122.1+v*2.1,(s-52.5)/2),pol_(r-.15,-125+v*2.1,s),pol_(r,-135,s),pol_(r,-145,s),pol_(r+.5,-155,s),(x,y-1.1,s+.25),(x,y,s+1.3),(x,y,h-1.1),(x+.1,y-.9,h-.1),(EP[0],-8.9,h),(EP[0],-11.,h)],70),.33,7)
for i,c in enumerate(c if c in MATS else "cable_white" for c in ("cable_red","cable_blue","cable_white","cable_green","cable_yellow","cable_black")): add(f"encoder_lead_{i+1}",f"Encoder lead {i+1}",c,lambda i=i,q=(re_,ae):enc_lead(i+1))
for i,c in enumerate(("cable_orange","cable_red")): add(f"thermistor_lead_{i+1}",f"Winding sensor lead {i+1}",c,lambda i=i,q=(re_,ae):run(spl(sens(i),70),.3,7))
add("encoder_plug","Encoder connector, 7 way","plastic_white",lambda:plug(9.75,3.3,5.2,7,1.25),[Pos(*EP)*Rot(90,0,0)*R(180)])
add("encoder_contact","Connector contact, encoder","pcb_gold",lambda:block(.5,.5,4,.1),[Pos(EP[0],EP[1]+4.9,eh(i))*Rot(90,0,0) for i in range(7)])
# ================================================================== label, grease screws
add("label","Data label","label",lambda:G(rrect(17,14,1.2).extrude(.14)),[SIDE(1,-31.5)])
add("label_print","Print on the data label","plastic_black",lambda:[Pos(0,y,.12)*q for t,h,y in(("KNEE DRIVE KD-1",1.55,4.6),("screw 12 x 4   20 poles",1.15,1.9),("brake holds when off",1.15,-.2),("DRAWN, NOT BUILT",1.3,-4.7)) for q in text(t,h,.06)]+[Pos(0,3.2,.12)*box(15,.15,.06),Pos(0,-2.4,.12)*box(15,.15,.06)],[SIDE(1,-31.5)])
add("grease_screw","Button screw M3 x 2, closes the nut's grease hole in the neck","steel_black",lambda:screw(3,2,"button"),[X(90,107,15.83)]); add("grease_set","Set screw M2.5 x 4, closes the bearings' grease hole","steel_black",lambda:screw(2.5,4,"set"),[X(90,GZ,26.8)])
K.done()
import json as _j                                                        # where the brake's release cable ends, in leg coordinates: for the loom
_f=os.path.join(os.path.dirname(os.path.abspath(__file__)),"out/kdrive.json"); _o=_j.load(open(_f)); _p=lambda *v:[round(c,2) for c in tuple((A0*Pos(*v)).position)]
_o["ports"]={"brake_release":dict(pin=_p(-7.6,28.75,-31.2),sheath_stop=_p(14.5,28.75,-31.2),sheath_d=3.)}; _j.dump(_o,open(_f,"w"))

import sizes; sizes.check("kdrive")                                         # outside measures against the numbers in the names
