"""Ankle joint: the milled block that carries the foot, its hard shaft in two needle bearings, the angle sensor, and the helper spring that carries much of the standing load beside the motor. Group "foot" turns with the foot, "shank" stays with the frames.
Sizes are assumed unless order/ankle.json says otherwise; nothing has been built or tested.
HELPER SPRING, in front of the joint: a stack of disc springs on a guide sleeve, leaning back FI degrees. Its foot rides on a hard pin in the block through a bronze shoe, from ENG degrees up to the stop at 20 degrees toes-up, where the sleeve meets the hard washer under the bridge: steel on steel over 75 mm2.
Below ENG the pin leaves the shoe, which is glued in the sleeve, and the bolt under the bridge holds the stack at its preload. Pin and shoe part and meet once every step: grease in the shoe and a polyurethane ring on the bolt's head keep that quiet. ND, NP and the disc size may change (see w_ below); the place, guide, shoe and stop stay.
Exchange of the discs: side guards, filter strip, eight cover screws, front shin cover with the front of the ankle boot, toes down 20 degrees, four M5 out from outside, then bridge and spring swing out as one piece: 12 degrees, 14 mm forwards, 10.5 degrees back, then straight out (swept through the solids: analysis/leg2/ankle_sweep.py --service). The shoulder of the bolt sets the first load, so nothing is adjusted afterwards.
Moving: sleeve, bolt end and discs are drawn at 0 degrees. At ankle angle a (toes-up positive) sleeve and shoe slide by wpin(max(a,ENG))-wpin(0) along U, the discs share it.
Toes-down is stopped inside the ankle drive, not here. The shaft carries no torque; it also ties the two frames together at the bottom."""
from kit import *
import hashlib,inspect,keep
K=Kit("ankle"); Z0=L.ANKLE_Z; EX,EZ=L.A_EYE; F="foot"; S="shank"
DIR=os.path.expanduser("~/v2/ankle"); os.makedirs(DIR,exist_ok=True)
def C(fn,*key):
    """solids are kept on disk until their function, anything it reaches, kit.py, layout.py or their numbers change (keep.py)"""
    f=f"{DIR}/{fn.__name__}_{keep.key(fn,*key)}.brep"
    if not (keep.ON and os.path.exists(f)): t=time.time(); s=fn(*key); s=Compound(children=list(s)) if isinstance(s,(list,ShapeList)) else s; export_brep(s,f); print(f"  {fn.__name__}{key} {time.time()-t:.1f} s",flush=True)
    s=import_brep(f); q=s.solids(); return q[0] if len(q)==1 else s
UPY=Rot(-90,0,0); DNY=Rot(90,0,0)                                         # +Z -> +y, +Z -> -y
def ycyl(x,z,r,y0,y1): return Pos(x,y0,z)*UPY*cyl(r,y1-y0)
def rounded(pts,r):
    f=make_face(Polyline(*pts,close=True))
    for q in (r,r*.7,r*.4) if r else ():
        try: return fillet(f.vertices(),q)
        except Exception: pass
    return f
def prof(pts,y0,y1,r=0):
    """a side view cut from a plate that reaches from y0 to y1, corners rounded r"""
    return Pos(0,y1,0)*Rot(90,0,0)*extrude(rounded(pts,r),y1-y0)
def bx(x0,x1,y0,y1,z0,z1,r=0,ax="z"):
    """box by its limits, the edges along one axis rounded"""
    if ax=="z": return Pos((x0+x1)/2,(y0+y1)/2,z0)*box(x1-x0,y1-y0,z1-z0,r)
    if ax=="y": return Pos((x0+x1)/2,y0,(z0+z1)/2)*UPY*box(x1-x0,z1-z0,y1-y0,r)
    return Pos(x0,(y0+y1)/2,(z0+z1)/2)*Rot(0,90,0)*box(z1-z0,y1-y0,x1-x0,r)
def spline(r0,r1,n,y0,y1):
    p=[]
    for i in range(n):
        for a,r in((-.32,r0),(-.17,r1),(.17,r1),(.32,r0)): t=2*pi*(i+a)/n; p.append((r*cos(t),r*sin(t)))
    return Pos(0,y0,Z0)*UPY*extrude(make_face(Polyline(*p,close=True)),y1-y0)
HY=12.6; BOLTS=[(-30,19),(-30,-19),(21,19),(21,-19)]; ZF=L.FOOT_FACE["z"]; FT=8.; DOW=[(0,19),(0,-19)]        # bolts and dowels: the same numbers in v2/foot.py
# ------------------------------------------------ helper spring: numbers
FI=12.; RC=18.2; EC=5.; ENG,TOP=0.,20.; RP=6.                             # lean of the stack; pin centre: distance from the axis and its angle at 0 degrees; pin radius
DE,DI,DT,DH0=34.,16.3,2.,.85; ND,NP=20,1; PRE=.15*DH0                     # disc: outer, inner, thickness, cone height; how many in a row, how many together; deflection at ENG
CU,SU=cos(radians(FI)),sin(radians(FI)); PAX=RC*(1+cos(radians(13)))/2     # lever of the stack's line
wpin=lambda a:RC*sin(radians(EC+a-FI)); CPIN=(RC*cos(radians(EC)),Z0+RC*sin(radians(EC)))
def ST(w): return on_axis((PAX*CU-w*SU,0,Z0+PAX*SU+w*CU),(-SU,0,CU),(1,0,0))       # place on the stack's line at height w, +Z up the line, +X forward
W0=wpin(0)+RP+1.5+3.5                                                      # where the first disc stands at 0 degrees
S0=PRE+(wpin(0)-wpin(ENG))/ND; HC=DH0-S0; PITCH=NP*DT+HC; W1=W0+ND*PITCH; WS=W1-(wpin(TOP)-wpin(0))-.05; WSH=20.      # cone height left at 0; top of the stack; top of the sleeve; shoulder in the sleeve. The .05: the sleeve leans .3 degrees at 20, so its front edge meets the washer first and the rest is pressed home within .2 degrees more
def raw():
    hub=chamf(ycyl(0,Z0,15,-HY,HY),.8); arm=soft(prof([(-46,101.4),(-31,97.6),(-20,101),(-6,105),(-6,69),(-36,69),(-40,76),(-46,82.6)],-15,15,1.5),1.2)
    eye=chamf(ycyl(EX,EZ,9.4,-15,15),.8); nose=chamf(ycyl(*CPIN,10.2,-HY,HY),.6); neck=prof([(-14,64),(-14,90),(14,97),(26.5,99),(28,92),(27.4,84),(23.5,76),(27,70),(27,64)],-HY,HY,2.)
    plan=make_hull([e for q in [Pos(22.4,18.2)*Circle(7.2),Pos(22.4,-18.2)*Circle(7.2),Pos(27,10.5)*Circle(5),Pos(27,-10.5)*Circle(5),Pos(-32,18.2)*Circle(7.6),Pos(-32,-18.2)*Circle(7.6),Pos(-39,12)*Circle(4),Pos(-39,-12)*Circle(4)] for e in q.edges()])
    fl=extrude(Pos(0,0,ZF)*plan,FT); fl=soft(fl,1.2,fl.edges().group_by(Axis.Z)[-1]); fl=soft(fl,1.5,fl.edges().group_by(Axis.Z)[0]); return hub+arm+eye+nose+neck+fl
def room():
    """what the helper spring needs in the block while the ankle turns from 21 down to 21 up"""
    r=[]
    for a in range(-21,22,3):
        w=wpin(max(a,ENG))-wpin(0); T=Pos(0,0,Z0)*Rot(0,a,0)*Pos(0,0,-Z0)          # the spring as the turning block sees it: turned back by a
        r+=[T*ST(W0+w-3.4)*cyl(12.2,40),T*ST(W0+w-.1)*cyl(DE/2+.7,40),T*ST(W0+w-9.6)*box(21.,16.6,12)]
    return r
def cut1(src):
    B=C(raw); cut=[bx(-70,-33.5,-5.6,5.6,60,120,2.5,"y"),ycyl(EX,EZ,5.53,-20,20),ycyl(0,Z0,7.51,-30,30)]
    for r in room(): B-=r
    cut+=[ycyl(0,Z0,17.7,-20,-HY),ycyl(0,Z0,12.,HY,20),ycyl(*CPIN,RP+.01,-20,20),ycyl(*CPIN,RP+1.7,-8.3,8.3)]      # room for sensor and spacer; bore of the spring pin; air round it between the ears
    for x,y in BOLTS: cut+=[Pos(x,y,ZF-1)*cyl(3.3,12),Pos(x,y,ZF+FT)*cyl(6.4,14 if x>0 else 40)]
    for s in(-1,1): cut+=[prof([(-39.3,98.2),(-30,95.),(-25.5,93.5),(-25.5,80),(-33,79.8),(-40,83.4),(-35,91.6)],*sorted((s*12,s*16)),1.4)]     # pocket in the fork cheek
    cut+=[Pos(0,0,Z0)*Rot(0,-DA,0)*Pos(0,0,6)*cyl(2.53,20),Pos(0,0,Z0)*Rot(0,-DA,0)*Pos(0,0,14.)*cyl(2.8,20)]       # dog screw that holds the shaft
    cut+=[soft(bx(-20,24,-8,8,ZF-1,ZF+2.6,3),.5)]+[Pos(x,y,ZF-1)*cyl(2.51,7.6) for x,y in DOW]
    return B-cut
DA=180.                                                                    # the dog screw comes from below, through the clamp face: the foot covers it
def letters(t,h): return Text(t,h/.75,font_path=sys.prefix+"/fonts/DejaVuSans.ttf")                # h: height of the capitals
def cut2(src):
    """engraving, 0.2 deep: on the left of the flange number and side, on its right the screws; on the left cheek the angle marks behind the round ear of the left frame: degrees, toes-up above 0; 14 is where the ankle drive goes in"""
    B=C(cut1,src); t=[Pos(x,y,ZF+FT-.2)*Rot(0,0,90)*extrude(letters(w,h),2) for x,y,w,h in((12.4,18.9,"A92-01",1.7),(9.4,18.9,"LEFT",1.7),(12.4,-18.9,"4x M6",1.8),(9.2,-18.9,"8 Nm",1.8))]
    at=lambda r,a,w:on_axis((-r*cos(radians(a)),15-.2,Z0+r*sin(radians(a))),(0,1,0),(-1,0,0))*w
    for a,long in((0,1),(14,1),(20,1),(-20,1),(10,0),(-10,0)): r1=20.4 if long else 19.; t.append(at((17.7+r1)/2,a,Rot(0,0,a)*box(r1-17.7,.25,2)))
    t+=[at(22.2,a,extrude(letters(w,1.2),2)) for a,w in((0,"0"),(14,"14"),(-20,"20"))]
    return B-t
SRC=hashlib.md5(("".join(inspect.getsource(f) for f in(raw,room,cut1,letters,cut2))+repr((FI,RC,EC,ENG,RP,DE,W0,BOLTS,DOW,FT,DA))).encode()).hexdigest()[:8]
K.add("block","Ankle block, milled from one piece","al_milled",C(cut2,SRC),group=F,tol=.03)
# ------------------------------------------------ screws and dowels to the foot
K.add("flange_screw","Cap screw M6 x 25, block to foot","steel_black",C(screw,6,25),[Pos(x,y,ZF+FT+1.6) for x,y in BOLTS],F)
K.add("flange_washer","Washer M6","steel",chamf(tube(6.,3.15,1.6),.2),[Pos(x,y,ZF+FT) for x,y in BOLTS],F)
K.add("foot_dowel","Dowel pin 5 x 20, stands in the block and takes the foot","steel_ground",pin(5,20),[Pos(x,y,ZF-14.4) for x,y in DOW],F)
# ------------------------------------------------ shaft: a hard round bar, two needle bearings, washers for the side load, end caps that tie the frames
YE=30.4; EAR=(14.6,30.6)
def shaft(DA): return chamf(ycyl(0,Z0,7.5,-YE,YE),.5,ycyl(0,Z0,7.5,-YE,YE).edges().filter_by(GeomType.CIRCLE))-[Pos(0,s*YE,Z0)*(UPY if s>0 else DNY)*turned([(0,1),(3.5,1),(3.5,0),(3.06,-.44),(3.06,-16),(2.5,-16.4),(2.5,-18.5),(0,-20)]) for s in(1,-1)]-[Pos(0,0,Z0)*Rot(0,-DA,0)*Pos(0,0,5.4)*cyl(1.85,9)]
K.add("shaft","Ankle shaft 15 x 61, hard, tapped M6 at both ends","steel_ground",C(shaft,DA),group=F)
def dog(): return chamf(cyl(2.5,6.2,-6.2),.3)+chamf(cyl(1.75,8.4,-8.4),.25)-Pos(0,0,-3)*extrude(RegularPolygon(2.5/sqrt(3),6),4)
K.add("dog_screw","Set screw M5 with dog point, turns the shaft with the block","steel_black",C(dog),Pos(0,0,Z0)*Rot(0,-DA,0)*Pos(0,0,13.9),F)
YS=[Pos(0,EAR[0],Z0)*UPY,Pos(0,-EAR[0],Z0)*DNY]                            # both ears, +Z outwards from the inner face
def ncup(): return turned([(8.4,.05),(10.45,.05),(10.45,15.95),(8.4,15.95),(8.4,15.15),(9.52,15.15),(9.52,.85),(8.4,.85)])
K.add("needle_cup","Needle bearing 15 x 21 x 16, full of needles: drawn cup, pressed into the frame's ear","steel_ground",C(ncup),YS,S)
K.add("needle","Needle bearing: roller 2 x 13.8","steel_ground",chamf(cyl(.995,13.8,1.1),.15),[y*q for y in YS for q in ring(26,8.505)],S)
K.add("thrust_in","Thrust washer between block and ear, bronze","bronze",chamf(tube(11.2,7.58,.5),.1),[Pos(0,14.06,Z0)*UPY,Pos(0,-14.06,Z0)*DNY],F)
K.add("spacer_l","Spacer, left, sets the end play","al_black",tube(11.4,7.53,1.4),Pos(0,HY+.03,Z0)*UPY,F)
K.add("thrust_out","Thrust washer under the end cap, bronze","bronze",chamf(tube(13.,8.,.68),.12),[Pos(0,s*(EAR[1]+.01),Z0)*(UPY if s>0 else DNY) for s in(1,-1)],F)
def endcap(): return turned([(3.2,0),(7.4,0),(7.4,.9),(13.,.9),(13.2,1.1),(13.2,1.7),(12.6,2.05),(9.,2.5),(5.6,2.62),(5.3,2.35),(3.2,.3)])-[Pos(0,0,2.34)*Pos(0,y,0)*extrude(letters(w,1.6),1) for y,w in((7.5,"A92-07"),(-7.5,"M6 8 Nm"))]-box(.8,3.4,1.,at=(0,11.,1.95))           # index line, straight up at level: seen through the pane of the touch guard
K.add("end_cap","Pivot cap, bright: ties the frames through the shaft","steel_ground",C(endcap),[on_axis((0,s*(YE+.02),Z0),(0,s,0),(-s,0,0)) for s in(1,-1)],F)            # turned so that the engraving reads upright from outside
K.add("end_screw","Flat screw M6 x 14 in the shaft end","steel_black",C(screw,6,14,"flat"),[Pos(0,s*(YE+2.42),Z0)*(UPY if s>0 else DNY) for s in(1,-1)],F)
# ------------------------------------------------ fork pin
def fork_pin(): return turned([(0,0),(4.1,0),(4.5,.4),(4.5,.75),(4.15,.75),(4.15,1.42),(4.5,1.42),(4.5,32.58),(4.15,32.58),(4.15,33.25),(4.5,33.25),(4.5,33.6),(4.1,34),(0,34)])-[cyl(2.,40,-1),cyl(2.6,6,30),Pos(0,0,17)*Rot(0,90,0)*Pos(0,0,-6)*cyl(1,12)]
K.add("fork_pin","Fork pin 9 x 34, hollow, cross-drilled for grease","steel_ground",C(fork_pin),Pos(EX,-17,EZ)*UPY,F)
K.add("fork_washer","Hardened washer under the retaining ring","steel_ground",chamf(tube(7.4,4.55,.6),.12),[Pos(EX,15.02,EZ)*UPY,Pos(EX,-15.02,EZ)*DNY],F)
K.add("fork_clip","Retaining ring for the fork pin","steel_black",C(circlip,8.5,.55),[Pos(EX,15.66,EZ)*UPY,Pos(EX,-15.66,EZ)*DNY],F)
K.add("fork_bush","Bronze bush, pressed in from outside; its inner end guides the rod eye","bronze",chamf(tube(5.5,4.52,9.8),.2),[Pos(EX,5.1,EZ)*UPY,Pos(EX,-5.1,EZ)*DNY],F)
K.add("grease_nipple","Grease nipple in the fork pin","brass",turned([(0,0),(2.6,0),(2.6,4),(3.4,4),(3.4,5),(2.,5.6),(1.5,6.2),(1.6,6.7),(1.1,7.),(0,7.)])-cyl(.5,9,-.5),Pos(EX,13,EZ)*UPY,F)
# ------------------------------------------------ angle sensor, right side: the magnets turn with the shaft, the cup sits on the right frame
D=Pos(0,0,Z0)*DNY; A3=[0,180,240]; B3=[30,150,300]                        # D: +Z -> -y, local y -> +z
def carrier():
    """the inner ring goes all round; the magnets only fill the lower half, the helper spring stands over the upper one"""
    c=turned([(7.53,0),(15.3,0),(15.3,3.4),(15.,3.4),(15.,1.4),(7.53,1.4)]); up=Pos(0,20-1.2,-1)*box(60,40,4.7); return c-(up-cyl(11.4,9,-2))
K.add("magnet_carrier","Magnet carrier, lower half","al_black",C(carrier),Pos(0,-HY-.03,Z0)*DNY,F)
K.add("magnet_pole","Magnet pole, twelve in the lower half","magnet",extrude(make_face(Polyline(*[(r*cos(t),r*sin(t)) for r,t in [(12.05,-.118),(14.95,-.118),(14.95,-.06),(14.95,0),(14.95,.06),(14.95,.118),(12.05,.118),(12.05,0)]],close=True)),1.95),[Pos(0,-14.06,Z0)*DNY*Rot(0,0,187.5+15*i) for i in range(12)],F)
def cup(A,B):
    c=turned([(12.45,20.79),(17.2,20.79),(17.2,13.7),(16.4,13.7),(16.4,19.9),(12.45,19.9)])+[Rot(0,0,a)*Pos(14.3,0,18.3)*cyl(1.7,1.7) for a in B]
    return c-[Pos(0,16,6)*box(11.6,12,18)]-[Pos(15,10.5,10)*box(30,21,7.4)]-[Rot(0,0,a)*Pos(14.3,0,15)*cyl(1.1,9) for a in A]-[Rot(0,0,a)*Pos(14.3,0,15)*cyl(.84,5.15) for a in B]
def board(A,B): return tube(16.1,11.85,.8,17.5)-[Rot(0,0,a)*Pos(14.3,0,15)*cyl(2.4,9) for a in A]-[Rot(0,0,a)*Pos(14.3,0,15)*cyl(.85,9) for a in B]
K.add("sensor_cup","Sensor cup, fixed to the right frame","al_black",D*C(cup,A3,B3),group=S)
K.add("sensor_board","Angle sensor board","pcb",D*C(board,A3,B3),group=S)
K.add("hall_chip","Hall angle chip","chip",chamf(box(3,3,.8),.12),[D*Rot(0,0,a)*Pos(13.35,0,16.7) for a in(210,270,330)],S)
K.add("chip_leg","Chip leg","solder",box(.7,.28,.18),[D*Rot(0,0,a)*Pos(13.35,0,17.32)*Rot(0,0,90)*Pos(s*1.75,-.98+.65*i,0) for a in(210,270,330) for s in(-1,1) for i in range(4)],S)
K.add("sensor_mcu","Sensor processor: reads the three chips, votes, sends the angle","chip",chamf(box(3,3,.6),.08),D*Rot(0,0,120)*Pos(13.95,0,16.9),S)
K.add("board_part","Capacitor 0402","ceramic",box(1,.5,.35),[D*Rot(0,0,a)*Pos(13.,0,17.15)*Rot(0,0,90) for a in(163,194,223,256,284,316,345,14,20,41,47,133,139,109,101)],S)
K.add("sensor_socket","Sensor connector, 6-way 1.25 mm","plastic_white",D*Pos(0,14.6,18.3)*(box(9,3.9,2.4,.3)-Pos(0,.8,.5)*box(7.8,3.9,1.4,.1)),group=S)
K.add("sensor_contact","Connector contact","pcb_gold",box(.4,2.8,.4),[D*Pos(-3.125+1.25*i,14.4,19.3) for i in range(6)],S)
K.add("cup_screw","Cap screw M2 x 5, cup to frame","steel_black",C(screw,2,5),[D*Rot(0,0,a)*Pos(14.3,0,19.9)*Rot(180,0,0) for a in A3],S)
K.add("board_screw","Button screw M1.6 x 2.5, board to cup","steel_black",C(screw,1.6,2.5,"button"),[D*Rot(0,0,a)*Pos(14.3,0,17.5)*Rot(180,0,0) for a in B3],S)
# ------------------------------------------------ helper spring
K.add("spring_pin","Pin 12 x 25 in the block, hard: the helper spring stands on it","steel_ground",chamf(cyl(RP,25.),.5),Pos(CPIN[0],-12.5,CPIN[1])*UPY,F)
def pipe(r0,r1,w,y): return Pos(0,y,w)*DNY*tube(r1,r0,2*y)                 # a pipe across the stack's line, its axis along y at height w
def shoe(): return (pipe(RP+.03,RP+1.5,0,8.)&Pos(0,0,2.)*box(16,20,9))-cyl(3.05,30)
WP=wpin(0); PO=RC*cos(radians(EC-FI))-PAX                                  # at 0 degrees the pin stands this far off the line
K.add("spring_shoe","Bronze shoe, glued in the sleeve, greased, turns on the pin","bronze",ST(WP)*Pos(PO,0,0)*C(shoe),group=S)
def sleeve(WP,PO,W0,WS,WSH):
    s=Pos(.5,0,WP+1.6)*box(17.,16.,W0-WP-3.6,2.)+cyl(11.5,2.6,W0-2.6)+cyl(DI/2-.17,WS-W0,W0); s=s-Pos(0,0,W0)*tube(9.,DI/2-.37,1.5)          # undercut .2 deep for the grinding wheel: the first disc lies flat on the shoulder
    s-=Pos(-8.,0,WP+1.6)*Rot(0,45,0)*box(2.2,40,2.2,at=(0,0,-1.1)); s=s-Pos(PO,0,WP)*pipe(0,RP+1.52,0,20.)-cyl(4.5,90,0)-cyl(6.3,WSH-WP-4,WP+4)
    return chamf(s,.5,s.edges().filter_by(GeomType.CIRCLE).group_by(Axis.Z)[-1])
K.add("spring_sleeve","Guide sleeve with its foot: carries the discs, meets the washer at 20 degrees","steel_ground",ST(0)*C(sleeve,WP,PO,W0,WS,WSH),group=S)
def disc(up,DE,DI,DT,HC):
    a=[(DI/2,0),(DE/2-.25,HC-.018),(DE/2,HC+.2),(DE/2,HC+DT),(DI/2+.25,DT+.018),(DI/2,DT-.2)]; return turned(a if up else [(r,HC+DT-z) for r,z in a][::-1])
UPS=[ST(W0+i*PITCH) for i in range(0,ND,2)]; DNS=[ST(W0+i*PITCH) for i in range(1,ND,2)]
K.add("disc_up","Disc spring 34 x 16.3 x 2, wide side up","steel",C(disc,1,DE,DI,DT,HC),UPS,S); K.add("disc_down","Disc spring 34 x 16.3 x 2, wide side down","steel",C(disc,0,DE,DI,DT,HC),DNS,S)
K.add("stop_washer","Hard washer under the bridge: seat of the discs and front stop","steel_ground",chamf(tube(16.2,3.1,2.),.3),ST(W1),S)
WB=W1+2.; BT=168.; NS=6.4; RT=170.5                                                          # under the bridge; its flat top at RT pushes against the cross bar above it; NS: metal under the nut
def bridge(WB):
    def top_(x0,x1,h):                                                       # flat seat for the cross bar; its ends fall away with radius 60 from y 16, so that a bent bridge does not ride on an edge
        z=lambda y:h-(60-sqrt(3600-(y-16.)**2)); f=make_face([Line((0,150),(0,h)),Line((0,h),(16.,h)),ThreePointArc((16.,h),(18.2,z(18.2)),(20.5,z(20.5))),Line((20.5,z(20.5)),(20.5,150)),Line((20.5,150),(0,150))]); return Pos(x0,0,0)*(extrude(Plane.YZ*f,x1-x0)+extrude(Plane.YZ*mirror(f,Plane.YZ),x1-x0))
    b=chamf(bx(-15.,17.,-19.6,19.6,157.,BT+9,3,"z"),.6)&(bx(-20.,20.,-25,25,150.,BT-.6,0,"z")+top_(-5.6,10.6,RT))          # narrow enough to come out through the front between the frames (half opening 20.0)
    for m in(1,-1): b-=Pos(0,m*19.6,157.)*Rot(45,0,0)*box(80,3.,3.,at=(0,0,-1.5))                  # lower outer edges broken by 2.1: they pass the front lips of the frames on the way out
    b-=[ST(WB-30)*cyl(17.7,30),ST(WB-40)*cyl(3.15,90),ST(WB-60)*Pos(20,0,0)*box(30,35.4,60)]
    q=cyl(6.6,20)+box(24,13.2,20,at=(-12,0,0)); q=fillet([e for e in q.edges().group_by(Axis.Z)[0] if e.center().X>-23.],.8); b-=[ST(WB+NS)*q]          # seat of the nut, let in and open to the rear: behind a closed pocket only a sliver of .5 stood, and it took the highest stress; the spring's foot swings out to the front first, which lowers nut and rise under the edge of the motor board
    b-=bx(-20,-7.1,-14.4,14.4,150,180,2,"z")                                   # the ankle drive's neck passes here with 1 mm all round, up to the end stop
    for n in SN: b-=n*cyl(2.56,24,-23)
    for n in SN: o,d=n.position,n.z_axis.direction; k=(abs(o.Y)-19.6)/abs(d.Y); b-=n*Pos(0,0,-k)*turned([(0,1),(3.3,1),(3.3,.2),(2.5,-.7),(0,-.7)])          # mouths of the threads broken
    return b
import json
def frame_screws():
    """places of the four M5 that hold the bridge, as the frame's builder last drew them; +Z out of the leg"""
    p=[p for p in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"out","frame.json")))["parts"] if p["id"]=="bridge_screw_m5"][0]; T=np.array(p["T"]).reshape(-1,3,4); assert len(T)==4 and np.abs(np.abs(T[:,0,3])-7.5).max()<.3 and np.abs(T[:,2,3]-162.5).max()<.3,"the frame's bridge screws have moved: look at the bridge"
    return [on_axis(tuple(np.round(t[:,3],3)),tuple(np.round(t[:,2],5))) for t in T]
SN=frame_screws()
K.add("stop_bridge","Spring bridge between the two frames, hard steel","steel_black",C(bridge,WB),group=S)
BAR=(-5.,10.,RT+.02,RT+8.52); BYM=lambda x:28.9-.16*(x-2.5); BYE=lambda x:31.45-.153*(x-2.5)          # cross bar: x and z from to; middle of the frame's wall and end of the bar (0.8 under the outline), both slanted
def cross_bar():
    """hard steel bar through a window in each frame; the ends' upper faces crowned with radius 60, crest over the middle of the wall: the wall leans outwards by up to 1.6 degrees under the heaviest load and the bar still bears in its middle third"""
    x0,x1,z0,z1=BAR; b=Pos(0,-40,0)*Rot(-90,0,0)*extrude(Pos((x0+x1)/2,-(z0+z1)/2)*RectangleRounded(x1-x0,z1-z0,3.),80)
    for m in(1,-1):
        q=degrees(atan(.153)); b-=Pos(2.5,m*31.45,(z0+z1)/2)*Rot(0,0,-m*q)*box(60,20,40,at=(0,m*10,-20)); w=degrees(atan(.16)); P_=Pos(2.5,m*28.9,0)*Rot(0,0,-m*w); y0=-5.
        f=make_face([Line((y0,z1),(y0,z1+2)),Line((y0,z1+2),(8,z1+2)),Line((8,z1+2),(8,z1-(60-sqrt(3536)))),ThreePointArc((8,z1-(60-sqrt(3536))),(0,z1),(y0,z1-(60-sqrt(3575)))),Line((y0,z1-(60-sqrt(3575))),(y0,z1))]); f=f if m>0 else mirror(f,Plane.YZ); b-=P_*Pos(-15,0,0)*extrude(Plane.YZ*f,30)
    return chamf(b,.5,b.faces().sort_by(Axis.Y)[0].edges()+b.faces().sort_by(Axis.Y)[-1].edges())
K.add("cross_bar","Cross bar over the spring bridge, hard steel: passes the push of spring and stop into both frames","steel_black",C(cross_bar),group=S)
WN=WB+NS
def bbolt(L_,LS):
    """head inside the sleeve, shank 8 up to its shoulder under the washer, thread M6 beyond it with a run-out groove"""
    b=chamf(cyl(6.,4.),.4)+turned([(0,3.9),(4.,3.9),(4.,LS-.3),(3.7,LS),(2.3,LS),(2.3,LS+1.2),(3.,LS+1.6)]+[(3.-(.5 if i%2==0 else 0),LS+1.6+.5*i) for i in range(1,40) if LS+1.6+.5*i<L_-.6]+[(2.4,L_),(0,L_)]); return b-Pos(0,0,-1)*extrude(RegularPolygon(5/sqrt(3),6),3.6)
WH=WSH-(wpin(0)-wpin(ENG))-5.; LS=W1-WH; LB=WN+3.5-WH          # length to the shoulder: it sets the first load, nothing is adjusted
K.add("spring_bolt","Shoulder bolt 8, thread M6, inside the sleeve: its length sets the first load of the stack","steel_black",ST(WH)*C(bbolt,LB,LS),group=S)
K.add("quiet_ring","Ring of hard polyurethane on the bolt's head: the sleeve sits down on it when the pin leaves","rubber",chamf(tube(5.95,4.15,1.),.15),ST(WH+4.),S)
def nut6(): return (extrude(RegularPolygon(10/sqrt(3),6),3.2)&turned([(0,0),(5.,0),(5.8,.7),(5.8,2.5),(5.,3.2),(0,3.2)]))-cyl(3.06,9,-1)
K.add("spring_nut","Thin nut M6, pulls the bolt's shoulder against the washer","steel",C(nut6),ST(WN),S)
print("stack at 0 degrees: first disc w %.2f, top %.2f, bridge at w %.2f; sleeve gap %.2f; bolt length %.1f; stroke %.2f"%(W0,W1,WB,W1-WS,LB,wpin(TOP)-wpin(ENG)))
K.done()
# ------------------------------------------------ how the helper spring moves with the ankle: written beside the parts for the sweep, the prover, the page and the walker
import json,os
def lean(a):
    """degrees the sleeve leans about its top at ankle angle a, right-handed about +y: its foot follows the pin's arc sideways"""
    return round(-degrees(atan2(RC*(cos(radians(EC+a-FI))-cos(radians(EC-FI))),WS-wpin(0))),5) if a>=ENG else 0.
def motion():
    """slide [mm along U] of the sleeve at each ankle angle, from where it is drawn (0 degrees); every other piece takes its share of it. tilt: the sleeve's foot follows the pin's arc, the sleeve's top does not"""
    A=list(range(-22,23)); E=[max(a,ENG) for a in A]; sh={"spring_shoe":1.,"spring_sleeve":1.}
    pieces={k:[1.] for k in sh}; pieces["disc_up"]=[round(1-(i+1)/ND,5) for i in range(0,ND,2)]; pieces["disc_down"]=[round(1-(i+1)/ND,5) for i in range(1,ND,2)]
    return dict(what="helper spring: move each piece by share x slide(angle) along axis; angle toes-up positive; between two angles straight. Everything of the spring not named here stands still with the shank (bolt, quiet ring, nut, washer, bridge); the spring pin turns with the block. Beyond 20 degrees the front stop holds: do not go there",
        axis=[round(-SU,6),0,round(CU,6)],angle=A,slide=[round(wpin(e)-wpin(0),4) for e in E],share=pieces,
        tilt=dict(pivot=[round(PAX*CU-SU*WS,4),0,round(Z0+PAX*SU+CU*WS,4)],axis=[0,1,0],deg=[lean(a) for a in A],share=dict(spring_shoe=1.,spring_sleeve=1.),note="right-handed about the axis, in the drawn place, then the slide. Shoe and sleeve are one glued body; its foot follows the pin's arc, its top stays on the bolt"),
        discs="drawn at 0 degrees; their cone flattens as they close: moved as stiff pieces two neighbours overlap a little towards 20 degrees and are only shown closed in closed_discs. Judge discs against each other at 0 only",engaged_from=ENG,stop_at=TOP,pushed_by=dict(spring_shoe="ankle/spring_pin",spring_sleeve="ankle/spring_shoe"),closed_discs="analysis/leg2/ankle_closed.npz")
_p=os.path.join(os.path.dirname(os.path.abspath(__file__)),"out","ankle.json"); _d=json.load(open(_p)); _d["motion"]=motion(); json.dump(_d,open(_p,"w"),indent=1 if "\n" in open(_p).read(400) else None)
def closed():
    """the discs as they lie at 20 degrees toes-up, cone partly flat: rings of 96 corners, in place in leg coordinates; not parts of the leg, only for the bend check"""
    s=PRE+(wpin(TOP)-wpin(ENG))/ND; hc=DH0-s; p=NP*DT+hc; w0=W1-ND*p; t=np.linspace(0,2*pi,97)[:-1]; out={}
    P0=np.array([(DI/2,0),(DE/2-.25,hc-.018),(DE/2,hc+.2),(DE/2,hc+DT),(DI/2+.25,DT+.018),(DI/2,DT-.2)]); U=np.array([-SU,0,CU]); X=np.array([CU,0,SU]); Y=np.array([0,1.,0]); O=np.array([PAX*CU,0,Z0+PAX*SU])
    for up,k in((1,"disc_up_closed"),(0,"disc_down_closed")):
        q=P0 if up else np.array([(r,hc+DT-z) for r,z in P0][::-1]); n=len(q); V=[]; F=[]
        for i in range(1-up,ND,2): V.append(np.concatenate([O+U*(w0+i*p+z)+r*(np.cos(t)[:,None]*X+np.sin(t)[:,None]*Y) for r,z in q]))
        for a in range(n):
            b=(a+1)%n
            for j in range(96): l=(j+1)%96; F+=[(a*96+j,a*96+l,b*96+l),(a*96+j,b*96+l,b*96+j)]
        g=radians(-lean(TOP))      # each disc shifts with the leaning sleeve and leans less the higher it lies: the lowest lies on the sleeve's collar, the highest on the washer
        for m,i in enumerate(range(1-up,ND,2)):
            w=w0+(i+.5)*p; c=O+U*w; b=g*(1-(i+.5)/ND); d=V[m]-c; e=d@X; h=d@U; V[m]=c+X*(g*(WS+wpin(TOP)-wpin(0)-w))+(e*cos(b)-h*sin(b))[:,None]*X+(h*cos(b)+e*sin(b))[:,None]*U+(d@Y)[:,None]*Y
        F=np.array(F); v=V[0]; vol=np.einsum("ij,ij->i",v[F[:,0]],np.cross(v[F[:,1]],v[F[:,2]])).sum()/6
        out[k+":v"]=np.array(V,"f4"); out[k+":f"]=(F if vol>0 else F[:,::-1]).astype("i4")          # v: disc, corner, xyz; f: the same triangles for each
    np.savez_compressed(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),"analysis","leg2","ankle_closed.npz"),**out); print("discs at 20 degrees: cone left %.2f of %.2f, first disc at w %.2f"%(hc,DH0,w0))
closed()
def solids():
    """block (without its engraving), shaft and bridge in leg coordinates at 0 degrees, for analysis/leg2/ankle_fe.py"""
    d=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),"analysis","leg2","ankle_fe"); os.makedirs(d,exist_ok=True)
    for n,b in(("block",C(cut1,SRC)),("shaft",C(shaft,DA)),("bridge",C(bridge,WB)),("cross_bar",C(cross_bar)),("forkpin",Pos(EX,-17,EZ)*UPY*C(fork_pin))): export_brep(b,os.path.join(d,n+".brep"))
    json.dump(dict(Z0=Z0,FI=FI,CPIN=CPIN,RP=RP,WB=WB,PAX=PAX,HY=HY,ZF=ZF,FT=FT,BOLTS=BOLTS,BT=BT,DE=DE),open(os.path.join(d,"numbers.json"),"w"))
solids()
import sizes; sizes.check("ankle")
