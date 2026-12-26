"""Push tube, load cell and rod end of the ankle drive (group arod). The module keeps its old name: the series spring that stood here is gone, a helper spring in front of the ankle (v2/ankle.py) took its work.
Built upright: local Z is the station s along the drive, local X the leg's y, local Y forwards; the back of the leg is at -90 degrees.
Push-off pulls: rod end, load cell, thread of the tube, the tube's rear shoulder behind the ball nut. A push goes through the ring in front of the nut. The screw's tip runs inside tube and cell up to s 75.9 with the toes 20 down.
Nothing was built; all sizes are assumed. Open: the load cell's connector has no latch; no fatigue sum for the four posts."""
from kit import *
K=Kit("spring"); A0=adrive_at(0); X0=L.A_LEN
def add(id,name,mat,shape,at=None,why="",tol=None):
    at=[Pos()] if at is None else ([at] if isinstance(at,Location) else list(at)); K.add(id,name,mat,shape,at=[A0*q for q in at],group="arod",why=why,tol=tol)
def sec(ri,ro,a0,a1,z0,z1): return Rot(0,0,a0)*revolve(make_face(Polyline((ri,0,z0),(ro,0,z0),(ro,0,z1),(ri,0,z1),close=True)),Axis.Z,a1-a0)
def rad(phi,r,s): c,q=cos(radians(phi)),sin(radians(phi)); return Location(Plane(origin=(r*c,r*q,s),z_dir=(c,q,0),x_dir=(-q,c,0)))   # +Z outwards, +X round, +Y along s
def thr(r,z0,z1,p):
    """points of a threaded flank from z0 to z1 at outer radius r"""
    n=int((z1-z0)/p); o=[(r-.3*p,z0)]
    for i in range(n): z=z0+i*p; o+=[(r,z+.3*p),(r,z+.5*p),(r-.55*p,z+.9*p)]
    return o+[(r-.55*p,z1)]
FONT=os.path.join(sys.prefix,"fonts","Ubuntu-B.ttf")
def mark(s,text,size,at,depth=.2):
    """engrave with a font that is really there"""
    try: q=s-at*Pos(0,0,-depth)*extrude(Text(text,size,font_path=FONT),depth+.6)
    except Exception as e: print("no engraving:",text,e); return s
    if not q.is_valid or q.volume>=s.volume: print("no engraving:",text); return s
    return q
def corners(w,r): return fillet([e for e in w.edges() if e.geom_type==GeomType.LINE and abs(e.tangent_at(.5).Z)<.01],r)
CSK=turned([(0,-2.2),(.8,-2.2),(.8,-.8),(1.55,-.05),(1.55,1),(0,1)]); csk=CSK
# ---------------------------------------------------------------- push tube
N0,N1=L.AD["nut"][:2]; TB=11.62; TE=81.6                                    # bore in front of the nut; front end of the tube
tb=turned([(7,13.2),(13.4,13.2),(13.9,13.7),(13.9,TE-.4),(13.5,TE),(TB,TE),(TB,N1),(10.53,N1),(10.53,15),(7,15)])
SETA=(-90,110,200)
tb-=Pos(0,13.9,14.35)*box(3.95,3,6.5); tb-=[Pos(0,9,z)*Rot(-90,0,0)*cyl(.67,5) for z in(15.9,19.3)]; tb-=[rad(q,9,30.5)*cyl(1.12,6) for q in SETA]; tb-=rad(228,9,24.5)*cyl(1.02,6)      # last: the nut's grease hole, behind the neck's window that looks back and to the right
add("push_tube","Push tube, holds the ball nut","steel_ground",tb,why="its rear shoulder pulls the nut along at push-off")
nr=turned([(6.4,N1+.02),(TB+.1,N1+.02),(TB+.1,N1+4),(6.4,N1+4)])-[q*box(3,2.4,2,at=(0,0,N1+2.6)) for q in ring(4,10.6)]
add("nut_ring","Threaded ring in front of the ball nut","steel_black",nr,why="carries the push of a landing heel")
add("tube_set","Set screw M2.5 x 3.4, nut to push tube","steel_black",screw(2.5,3.4,"set"),[rad(q,13.6,30.5) for q in SETA])
# ---------------------------------------------------------------- load cell
C0,C1=83.,94.
cb=turned([(0,82.6),(5.4,82.6),(5.7,82.3),(5.7,71),(11.3,71),(TB+.1,71.4),(TB+.1,TE),(13.5,TE),(13.9,TE+.4),(13.9,C0-.3),(13.6,C0),(11.4,C0),(11.4,84.9),(8.5,84.9),(8,85.4),(8,91.6),(8.5,92.1),(11.4,92.1),(11.4,C1-.4),(11,C1),(4,C1),(4,90),(4.6,89.6),(4.6,87.1),(4.2,86.7),(0,86.7)])
cb-=[rad(a,3,88.3)*box(5.8,4.8,9,1.2) for a in(45,135,225,315)]
cb-=[rad(a,7.5,88.35)*box(7,5.9,3) for a in(0,90,180,270)]
cb-=[Rot(0,0,a)*Pos(9.6,0,C1-1.2)*cyl(.8,2) for a in(0,180)]
cb-=[rad(a,9.4,92.95)*cyl(.67,2.6) for a in(-20,90,200)]+[rad(a,11.85,92.95)*turned([(0,-.8),(.8,-.8),(1.55,-.05),(1.55,1),(0,1)]) for a in(-20,90,200)]      # only the cone: the core hole below keeps its metal for the thread
add("cell_body","Load cell body with four posts","steel",cb,why="screwed into the push tube; the four posts between the windows stretch and shorten, and the gauges read it")
GA=[rad(a,7.5,88.35) for a in(-90,0,90,180)]
add("gauge_film","Strain gauge backing","kapton",box(3.4,5,.07,.3),GA)
grid=[Pos(-1.08+.24*i,-.75,.07)*box(.13,2.6,.03) for i in range(10)]+[Pos(-.96+.24*i,(.6 if i%2 else -2.1),.07)*box(.37,.16,.03) for i in range(9)]
add("gauge_grid","Strain gauge grid","copper_bar",grid,GA)
add("gauge_tab","Gauge solder tab","copper_bar",box(1,.95,.04),[g*Pos(x,1.55,.07) for g in GA for x in(-.95,.95)])
add("gauge_solder","Solder joint","solder",Sphere(.36)&cyl(1,1),[g*Pos(x,1.6,.11) for g in GA for x in(-.95,.95)])
for x,m,n in((-.95,"cable_red","red"),(.95,"cable_black","black")): add("gauge_wire_"+n,"Gauge wire, "+n,m,cable([(x,1.6,.3),(x,1.95,.75),(x*1.1,2.5,1.5),(x*1.2,2.95,1.9)],.26),GA)
add("cell_board","Load cell amplifier ring, two halves","pcb",tube(11.2,8.45,.7,91.4)&Pos(10.05,0,91)*Box(20,30,6),[Rot(0,0,8),Rot(0,0,188)],why="split, or it could not pass the collars of the cell")
add("cell_pad","Board pad","pcb_gold",box(.7,.8,.04),[g*Pos(x,3.05,1.95)*Rot(90,0,0) for g in GA for x in(-1.14,1.14)])
B=lambda a,r=9.8:Rot(0,0,a)*Pos(r,0,91.4)*Rot(180,0,90)
add("cell_amp","Amplifier chip","chip",box(3,2,.7)-Pos(-1.1,.6,.6)*cyl(.18,1),[B(a) for a in(-58,48)])
add("cell_amp_leg","Amplifier lead","solder",box(.2,.4,.12),[B(a)*Pos(-1.2+.6*i,s*1.15,0) for a in(-58,48) for i in range(5) for s in(-1,1)])
add("cell_res","Resistor 0402","ceramic",box(1,.5,.35),[B(a) for a in(-115,-108,-72,-40,-33,-26,20,27,68,112,119,205,212)])
slv=tube(12,11.42,10.,83.6)-corners(sec(10,14,-150,-30,85.3,91.7),1.5)
slv-=rad(150,10,86.9)*box(7.6,3.6,6,.5); slv-=[rad(a,11.85,92.95)*csk for a in(-20,90,200)]
add("cell_sleeve","Load cell sleeve with window","al_black",slv,why="cut open at the back so that the gauges can be seen")
add("sleeve_screw","Countersunk screw M1.6 x 2, sleeve","steel_black",screw(1.6,2,"flat",False),[rad(a,11.97,92.95) for a in(-20,90,200)])
PC=rad(150,11,86.9)
add("cell_plug","Load cell connector","plastic_black",PC*(box(7.4,3.4,4.6,.4)-Pos(0,0,1.6)*box(6.4,2.4,4,.3)-Pos(0,1.6,3.2)*box(2,1.2,2)))
add("cell_plug_pin","Connector pin","pcb_gold",box(.4,.4,3.2),[PC*Pos(-2.5+1*i,0,1) for i in range(6)])
# ---------------------------------------------------------------- rod end
ex=lambda x:Pos(0,0,X0)*Rot(0,90,0)*Pos(0,0,x)       # +Z along the pin
re=turned([(0,90.2)]+thr(3.98,90.2,97.2,.75)+[(3.4,97.3),(4.9,97.4),(5.2,97.7),(5.2,99.5),(0,99.5)])
re=re+loft([Pos(0,0,99.5)*Circle(5.2),Pos(0,0,103.2)*RectangleRounded(7.2,15.5,2.4)])+ex(0)*chamf(cyl(11,7.4,-3.7),.6)
re-=[Pos(x*6.5,0,97.35)*Box(4,16,2.5,align=(Align.CENTER,Align.CENTER,Align.MIN)) for x in(-1,1)]
re-=ex(0)*cyl(9.1,24,-12); re-=[ex(x)*cyl(9.6,.55) for x in(2.9,-3.45)]
NP=Pos(0,0,X0)*Rot(135,0,0)                            # out of the eye, backwards and up
re-=NP*cyl(1.2,6,8.5); re-=NP*cyl(1.9,3,10.7)
re=mark(re,"9H7",1.5,Pos(0,0,X0)*Rot(-90,0,0)*Pos(0,0,10.95),.25)
add("rod_end","Rod end body","steel",re)
sph=lambda r,w:Sphere(r)&cyl(r+1,w,-w/2)
add("race","Spherical bearing, outer race","steel_ground",ex(0)*(chamf(cyl(9.08,5.8,-2.9),.3)-Sphere(7.55)-Torus(9.08,.35)))
add("race_liner","Spherical bearing, slip liner","ptfe",ex(0)*((Sphere(7.53)-Sphere(7.24))&cyl(9,5.7,-2.85)))
add("ball","Spherical bearing, ball","steel_ground",ex(0)*chamf(sph(7.2,10)-cyl(4.5,20,-10),.25),tol=.02)
add("eye_seal","Dust seal","rubber",turned([(8.5,3.45),(8.5,3.75),(7.6,4.2),(5.4,4.2),(5.4,3.45)])-Sphere(7.05),[ex(0),ex(0)*Rot(180,0,0)])
cl=(tube(9.55,8.55,.5)-Pos(8.6,0,0)*Box(3,4,3))+[Pos(8.1,y*2.7,0)*tube(1,.45,.5) for y in(-1,1)]
add("eye_ring","Internal retaining ring","steel_black",cl,[ex(2.92)*Rot(0,0,180),ex(-3.42)*Rot(0,0,180)])
jn=extrude(RegularPolygon(13/sqrt(3),6),2.7)&turned([(0,0),(6.3,0),(7.5,.6),(7.5,2.1),(6.3,2.7),(0,2.7)])
jn=Rot(0,0,30)*jn-cyl(3.95,5,-1)-[Pos(x,-6.2,1.35)*Rot(0,90,0)*Cylinder(.42,6) for x in(-4,4)]
add("jam_nut","Lock nut M8, thin, drilled for wire","steel_black",Pos(0,0,94.4)*jn)
tw=tube(7.6,4.05,.4)-Pos(0,7.6,0)*Box(3,1.2,2)+[Pos(0,s*8.5,0)*(box(2.6,3.6,.4,.5)) for s in(1,)]
add("tab_washer","Tab washer","steel",Pos(0,0,94)*(tw-[Pos(0,9.4,0)*cyl(.5,2,-1)]))
LW=[(4.6,-7.1,95.75),(5.6,-7.6,95.7),(6.8,-7.45,95.4),(7.6,-6.7,95.0),(7.8,-6.5,94.5),(7.8,-6.5,93.95)]
add("lock_wire","Lock wire strand","steel",twist(LW,.32,2,5),why="twisted from the lock nut to the load cell, so the nut cannot turn back")
add("lock_wire_end","Lock wire crimp","copper_bar",Pos(7.8,-6.5,94.12)*(soft(cyl(.75,.55),.12)-Rot(0,0,135)*Pos(1,0,0)*Box(2.7,.74,4)))
add("nipple","Grease nipple","brass",NP*turned([(0,9.35),(1.15,9.35),(1.15,10.7),(1.75,10.75),(1.75,11.7),(1,12),(.75,12.4),(1,12.9),(.8,13.4),(0,13.4)]))
add("witness","Witness mark","paint_orange",[rad(-90,6.5,95.75)*box(1,1.5,.05),rad(-90,5.2,98.5)*box(1,1.3,.06)],why="shows at a glance if the lock nut has turned")
K.done()

import sizes; sizes.check("spring")                                         # outside measures against the numbers in the names
