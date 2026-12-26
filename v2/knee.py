"""KNEE JOINT: the milled head, its shaft, bearings, crank pin, pyramid, angle sensor and stops.
Knee axis = line x=0, z=500 along y. Everything is drawn; nothing has been built or tested. Every size not in layout.py is assumed."""
from kit import *
K=Kit("knee"); T0=time.time(); S=1
def tick(m): print(f"  {time.time()-T0:5.1f} {m}",flush=True) if os.environ.get("TICK") else None
AZ=L.KNEE_Z; EX,EZ=L.K_EYE
def ext(f,y0,y1): return Pos(0,y1,0)*Rot(90,0,0)*extrude(f,y1-y0)                  # a sketch in (x,z) pulled along y from y0 to y1
def yl(y,x=0,z=AZ,turn=0): return Pos(x,y,z)*Rot(-90,0,0)*Rot(0,0,turn)            # +Z of the part points to +y (left)
def yr(y,x=0,z=AZ,turn=0): return Pos(x,y,z)*Rot(90,0,0)*Rot(0,0,turn)             # +Z of the part points to -y (right)
def both(y,x=0,z=AZ): return [yl(y,x,z),yr(-y,x,z)]
def yc(r,y0,y1,x=0,z=AZ): return yl(y0,x,z)*cyl(r,y1-y0)
def pol(r,a,y=0): return (r*cos(radians(a)),y,AZ+r*sin(radians(a)))
def tang(r,a,y=0,s=1): t=radians(a); return on_axis(pol(r,a,y),(-s*sin(t),0,s*cos(t)))   # +Z along the turning direction (s=1: extending parts away)
def poly(*p): return make_face(Polyline(*p,close=True))
def rnd(f,r):
    """what a round cutter of radius r leaves of a flat pocket: every corner rounded, corners it cannot reach left standing"""
    out=[]
    for q in f.faces():
        for k in (r,r*.7,r*.45):
            try:
                g=[offset(x,k,kind=Kind.ARC) for x in offset(q,-k).faces() if x.area>1]
                if g and all(len(x.faces())==1 and x.is_valid for x in g): out+=[y for x in g for y in x.faces()]; break
            except Exception: pass
    return out
def pocket(f,y0,y1,floor,r=.9):
    """cutter for a pocket: sketch f from y0 to y1, floor edge (the end nearest the web, y=floor) rounded"""
    s=ext(f,y0,y1); e=[q for q in s.edges() if abs(q.center().Y-floor)<.01 and abs(q.bounding_box().max.Y-q.bounding_box().min.Y)<.01]
    return soft(s,r,e)
import keep
CD=os.path.expanduser("~/v2/knee"); os.makedirs(CD,exist_ok=True)
def cached(name,fn):
    """slow shapes are kept on disk; the key (v2/keep.py) covers kit.py, layout.py and every function and number fn reaches"""
    f=os.path.join(CD,name+"_"+keep.key(fn)+".brep")
    if keep.ON and os.path.exists(f): return import_brep(f)
    s=fn(); export_brep(s,f); return s
C0=lambda r,x=0,z=AZ: Pos(x,z)*Circle(r)
# ================================================================ the head, one block
RB=22.; NOSE=41.5
arc=lambda r,a: (r*cos(radians(a)),AZ+r*sin(radians(a)))
def fan(r,a0,a1,n=24): return [arc(r,a0+(a1-a0)*i/n) for i in range(n+1)]
BP=[(sx*16,sy*16) for sx in(1,-1) for sy in(1,-1)]; CS=[-21,0,21]      # clamp screws: past the two inner bosses of the knee cap, which stand over y=+-12
def cap_mounts():
    """the four places where the covers' knee cap is screwed on: +Z out of the leg, origin 0.3 under the outline (CAPS in v2/covers.py: y +-12 and +-30, 54 degrees up)"""
    c,a,b=L.env(500.); f=lambda y:c+a*(1-(abs(y)/b)**L.P)**(1/L.P); t=radians(54); o=[]
    for y in(12.,-12.,30.,-30.):
        d=(f(y+.01)-f(y-.01))/.02; n=np.array([cos(t),-d,sin(t)])/hypot(1,d); q=np.array([f(y)*cos(t),y,500+f(y)*sin(t)])-n*.3; o.append(on_axis(tuple(q),tuple(n)))
    return o
CM=cap_mounts()
def cable_way(d,extra=0.):
    """the thigh cable's way from the chamber under the deck through the top wall of the shaft into its bore; it passes behind the end of the key's slot. d: diameter"""
    a=np.array([0,6.5,527.5]); b=np.array([0,23.,505.]); n=(b-a)/np.linalg.norm(b-a); return on_axis(tuple(a-n*3),tuple(n))*cyl(d/2,float(np.linalg.norm(b-a))+4.2+extra)
def make_head():
    f0,f1=arc(NOSE,-24),arc(NOSE,58)
    sil=make_face([Line((-21.6,546),(23,546)),Line((23,546),f1),ThreePointArc(f1,arc(NOSE,20),f0),Line(f0,arc(15,-24)),Line(arc(15,-24),(-21.6,500)),Line((-21.6,500),(-21.6,546))])
    blk=chamf(ext(sil,-33,33),.8)
    rnose=Pos(0,0,AZ)*revolve(Plane.XY*make_face([ThreePointArc((28.6,-33.5),(NOSE,0),(28.6,33.5)),Line((28.6,33.5),(0,33.5)),Line((0,33.5),(0,-33.5)),Line((0,-33.5),(28.6,-33.5))]),Axis.Y)
    dk=extrude(Pos(-3.5,0)*RectangleRounded(53,66,8),6); dk=chamf(dk,.7,dk.edges().group_by(Axis.Z)[0]+dk.edges().group_by(Axis.Z)[-1])
    top=[Pos(0,0,540)*dk,ext(poly((-30,520),(-30,541),(14,541),(10,530),(-15.5,522)),-34,34)]
    blk=blk&(rnose+top+Pos(-30,0,515)*Box(40,68,51))
    n0=len(blk.edges()); blk=chamf(blk,.6,[e for e in blk.edges() if e.center().X>8 and e.length>6 and e.center().Z<536 and e.geom_type!=GeomType.LINE]); tick(f"block {blk.is_valid} edges {n0}->{len(blk.edges())}")
    barrel=yl(-33)*chamf(cyl(RB,66),.8)
    A=210; lp=(EX+9.5*cos(radians(A)),EZ+9.5*sin(radians(A)))
    ck=poly((-4,546),(-26.6,546),(EX,EZ),lp,(-28.4,511.5),arc(29.4,176.2),(-10,501),(-4,520))+C0(9.5,EX,EZ)
    v=[q for q in ck.vertices() if hypot(q.X+28.4,q.Y-511.5)<.05]
    try: ck=fillet(v,9)
    except Exception: pass
    cheeks=[ext(ck,a,b) for a,b in((12.7,24),(-24,-12.7))]; cheeks=[chamf(c,.6,c.edges().filter_by(lambda e:abs(abs(e.center().Y)-24)<.01)) for c in cheeks]
    bossp=[yc(8.6,a,b,EX,EZ) for a,b in((10.6,13),(-13,-10.6))]
    stop=[ext(poly(arc(20,176.2),arc(29.4,176.2),(-28.6,511),(-24,514),(-15,510)),a,b) for a,b in((23.5,32.3),(-26.4,-23.5))]; stop=[chamf(q,.6,q.edges().filter_by(Axis.Y)) for q in stop]
    head=blk+[barrel]+cheeks+bossp+stop; tick("union")
    T=[]                                                                    # everything the cutter takes away, in one go
    T.append(ext(poly((-21.7,470),(-21.7,560),(-70,560),(-70,470))-C0(8.6,EX,EZ),-12.7,12.7)); T.append(yc(11.4,-10.6,10.6,EX,EZ))     # the way of the push rod
    # front pocket under the deck, its floor an arch round the axis
    cav=ext(poly((-15.5,539.6),(60,539.6),(60,510.2),(12,510.2),(0,518),(-15.5,518))-C0(24.6),-18.6,18.6)
    cav=soft(cav,3,[e for e in cav.edges() if abs(e.center().X+15.5)<.01 and abs(e.length)>8 and abs(abs(e.center().Y)-18.6)<.01]+[e for e in cav.edges() if abs(e.center().Z-539.6)<.01 and abs(abs(e.center().Y)-18.6)<.01])
    cav=cav-([Pos(x,y,534.5)*cyl(5.4,6) for x,y in BP]+[ext(poly((-16,541),(17,541),(21,536),(13.5,519),(-16,515)),s*8.6-1.1,s*8.6+1.1) for s in(1,-1)]); T+=cav.solids()
    # side pockets: rim 3, hub 18.6, ribs 2.4; cheek pockets
    rim=poly((-18.6,537),(13,537),(16.6,527.5),*fan(29.4,52,14,4),(16,506),(-18.6,506)); ribs=[Pos(0,AZ)*Rot(0,0,a)*Pos(30,0)*Rectangle(60,2.4) for a in(38,72,108)]
    side=rnd(rim-C0(18.6)-ribs,2.8)
    ckp=rnd(poly((-23.6,542.6),(-27,542.6),(-27.4,536),(-37,528.5),(-27.4,515),(-23.6,514)),2.)
    for q,f,r in [(q,23.2,.9) for q in side]+[(q,19.5,.7) for q in ckp]: t=pocket(q,f,40,f,r); T+=[t,mirror(t,Plane.XZ)]
    for y,w,a in((22,14,257),(0,20,262),(-17,10,257)): t=radians(a); T.append(on_axis(pol(17,a,y),(cos(t),0,sin(t)))*box(w,21,12,3))      # underside of the barrel
    T+=[yl(-40)*cyl(24.6,13.5),yl(-40)*cyl(28.4,9.7)]                       # room for the angle sensor on the right
    T+=[yl(-40)*cyl(11.03,80),yl(32.2)*turned([(0,0),(11,0),(11.8,.8),(11.8,3),(0,3)]),Pos(0,0,508)*box(6,70,6.6)]                  # bore, and a keyway broached right through: the key rides in with the shaft
    T.append(Pos(12.6,0,470)*box(12,80,11.5))                               # a flat along the barrel: here the head passes the lug of the frame's knee arch on its way in
    T+=[Pos(30,0,499.2)*box(48,80,1.6),yc(1.8,-40,40,11.6,500)]             # clamp slit
    for y in CS: T.append(Pos(30.5,y,0)*turned([(0,z0:=489.2 if y==0 else 480),(2.4,z0),(2.4,500),(2.75,500),(2.75,509.4),(5.4,509.4),(5.4,532),(0,532)]))
    T+=[Pos(0,0,530)*turned([(0,0),(12.05,0),(12.05,15.4),(12.8,16.1),(12.8,20),(0,20)])]+[Pos(x,y,530)*cyl(2.45,20) for x,y in BP]      # deck
    T+=[yc(6.55,-30,30,EX,EZ),tang(37.5,-24,0,-1)*Pos(0,0,-3)*cyl(3.,6),Pos(18,0,536)*cyl(2.02,12),Pos(-16,27.4,540)*cyl(1.25,7),Pos(-16,27.4,545.9)*cyl(4.5,2)]
    head=head-T; tick(f"cut {head.is_valid}")
    web=ext(poly((-16,541),(17,541),(21,536),(13.5,519),(-16,515)),-34,34)
    for q in CM: head=head+q*Pos(0,0,-13)*chamf(cyl(2.9,11.2),.3)            # bosses for the knee cap, grown out of the side walls and the two ribs
    head=head-[q*Pos(0,0,-10.2)*cyl(1.05,12) for q in CM]-[Pos(30.5,y,515)*cyl(4.6,40) for y in CS]; tick(f"bosses {head.is_valid}")
    head=head-cable_way(4.4)
    head=head-yr(33.2,-9.5,543)*cyl(.8,6.4)-yr(33.01,-9.5,543)*turned([(0,0),(1.1,0),(.8,.3),(0,.3)])      # tapped M2, 5 deep: the loom's clip for the thigh's flat cable, left side
    head=engrave(head,"KN-0201",2.6,on_axis((40.9,0,493),(1,0,0),(0,1,0)),.9)
    head=engrave(head,"LEFT",2.2,Pos(4,27.4,546),.25); head=engrave(head,"KN-0201",2.2,Pos(2,-27.4,546),.25)
    if len(head.solids())>1: head=max(head.solids(),key=lambda q:q.volume)
    return head
head=cached('head',make_head)
tick("head done"); print("head valid",head.is_valid,len(head.solids()),round(head.volume/1000,1),"cm3")
K.add("head","Knee head, milled from one block","al_black",head,group="thigh",tol=.05)
# ================================================================ shaft: hollow, journals 20, middle 22, key, threads M16 x 1 at both ends
YA,YB=-46.8,46.8
def thr(z0,z1,r,p=1.,d=.5):
    n=int((z1-z0)/p); o=[]
    for i in range(n): o+=[(r,z0+i*p+.1),(r-d,z0+(i+.5)*p)]
    return o+[(r,z1)]
prof=[(5.5,YA+1),(6.2,YA),(7.4,YA)]+thr(YA+.6,-44.3,8)+[(7.45,-44.3),(7.45,-43.8),(10,-43.8),(10,-27.2),(9.75,-27.0),(9.75,-26.5),(10.7,-26.5),(11,-26.2),(11,32.7),(10.7,33),(9.75,33),(9.75,33.5),(10,33.7),(10,43.8),(7.45,43.8),(7.45,44.3)]+thr(44.3,YB-.6,8)+[(7.4,YB),(6.2,YB),(5.5,YB-1)]
shaft=yl(0)*turned(prof); shaft-=Pos(0,0,507.5)*box(6,28,5,2.95)
shaft-=cable_way(4.)-yl(-10)*cyl(4.2,60)      # hole for the thigh cable, one wall only; edges broken 0.3 and polished
for f in both(46.8): shaft-=[f*Rot(0,0,a)*Pos(6.8,0,-.36)*Box(3.6,1.35,.9) for a in range(0,360,72)]      # five slots across each end face for the tab of the lock plate; they end above the O-ring
K.add("shaft","Knee shaft, hollow, ground","steel_ground",shaft,group="thigh")
K.add("key","Feather key 6 x 6 x 28","steel",Pos(0,0,507.5)*chamf(box(5.95,27.9,6,2.9),.3),group="thigh")
K.add("clamp_screw","Clamp screw M5 x 20","steel_black",screw(5,20),[Pos(30.5,y,510.4) for y in CS],group="thigh")
K.add("washer_m5","Washer M5","steel",washer(5),[Pos(30.5,y,509.4) for y in CS],group="thigh")
# bearings and what holds them
NB=11; BD=4.762; BM=14.25; BA=[Rot(0,0,360/NB*i)*Pos(BM,0,0) for i in range(NB)]      # SKF 61904-2RS1: count and size are not printed there; computed from its C0 and f0 (making/knee_bearing.py)
def ringed():
    """outer ring, inner ring, two rubber seals on steel, 20 x 37 x 9; shoulders 25.6 and 31.4, recess 32.7"""
    g=Torus(BM,BD*.52); w=9.; hi=BM+.3*BD; lo=BM-.3*BD; o=tube(18.5,hi,w,-w/2)-g; i=tube(lo,10,w,-w/2)-g; o=soft(o,.25,o.edges().filter_by(GeomType.CIRCLE).group_by(SortBy.RADIUS)[-1])
    sh=tube(16.35,lo+.02,.5); at=[Pos(0,0,w/2-.75),Pos(0,0,-w/2+.25)]; return o-[q*sh for q in at],i,sh,at
_o,_i,_s,_at=ringed(); _cage=chamf(tube(BM+.85,BM-.85,3.7,-3.),.12)-[q*Sphere(BD/2+.06) for q in BA]                  # snap cage: its pockets are open on one side, a little narrower there than the ball
for n,m,sh,pl in(("outer","steel_ground",_o,[Pos()]),("inner","steel_ground",_i,[Pos()]),("ball","steel_ground",Sphere(BD/2),BA),("cage","nylon",_cage,[Pos()]),("shield","rubber",_s,_at)): K.add("brg_"+n,"Knee bearing 20 x 37 x 9: "+("seal" if n=="shield" else n),m,sh,[a*q for a in both(39.5) for q in pl],"thigh"); tick("bearings")
K.add("spacer_left","Inner spacer, left","steel_ground",yl(33)*chamf(tube(11.45,10.03,.7),.12),group="thigh")
wave=(tube(11.4,10.1,.85)&(Pos(0,0,103)*Rot(0,90,0)*Pos(0,0,-20)*tube(103,102.8,40)))
K.add("shim_02","Shim 0.2","brass",tube(11.45,10.05,.2),[yl(33.7),yl(34.8),yr(-34.8)],group="thigh")
K.add("wave_washer","Curved spring washer, preload","steel",wave,yl(33.92),group="thigh")
K.add("spacer_right","Inner spacer, right","steel_ground",yr(-30)*chamf(tube(11.45,10.03,4.8),.2),group="thigh")
sn=turned([(7.6,0),(11.45,0),(11.45,.6),(11.3,.75),(10,.75),(10,2.8),(9.8,3.),(7.8,3.),(7.6,2.8)])-[Rot(0,0,a)*Pos(8.8,0,1.5)*cyl(.65,3) for a in(0,90,180,270)]
K.add("shaft_nut","Shaft nut M16 x 1, flanged; the frame's seal runs on its ground collar","steel_ground",sn,both(44.),group="thigh"); tick("shaft")
# lock plate: its inner tab sits in a slot of the shaft, one of five fingers is pressed into one of the nut's four holes. 5 slots x 4 holes x 5 fingers: a lock every 3.6 degrees
lk=tube(8.0,5.75,.4)+[Rot(0,0,j*93.6)*Pos(8.6,0,.2)*Box(1.8,1.0,.4) for j in range(1,5)]+Pos(8.3,0,.2)*Box(1.2,1.0,.4)+Pos(8.8,0,-.2)*Box(.4,1.0,1.2)+Pos(6.8,0,-.18)*Box(.4,1.2,1.16)
K.add("nut_lock","Lock plate of the shaft nut","steel",lk,both(47.02),group="thigh")
# end caps, screwed into the bore of the shaft
CSLOT=-45.
def endcap():
    c=turned([(0,-8),(4.6,-8),(5.3,-7.4)]+[(5.62-.45*(i%2),-7.2+i*.4) for i in range(12)]+[(4.6,-2.6),(4.6,-1.4),(5.35,-1.3),(5.35,.0),(8.6,.0),(8.6,.15),(13.2,.15),(13.35,.4),(13.35,.9),(12.7,1.35),(9.4,1.35),(9.1,1.05),(0,1.05)])
    return c
cap=endcap(); cl=cap+tube(5.3,4.5,1.25,-2.62)-Pos(0,0,.35)*(Rot(0,0,0)*extrude(SlotOverall(13,1.9),2)); cl-=[Rot(0,0,a)*Pos(11.2,0,1.15)*Box(2.2 if a%45==0 else 1.2,.3,.6) for a in range(0,360,15)]
cl-=[Pos(0,0,-10)*cyl(2.,14),turned([(0,.55),(2,.55),(2.8,1.35),(2.8,1.6),(0,1.6)]),Rot(0,0,CSLOT)*Pos(7,0,-10)*Box(14,3.,40),Rot(0,0,CSLOT)*Pos(0,0,0)*Rot(90,0,90)*extrude(poly((-1.5,.55),(1.5,.55),(2.3,1.35),(2.3,1.6),(-2.3,1.6),(-2.3,1.35)),14)]      # the thigh cable: middle hole and a slot to the edge, so that the cap goes on sideways over it; at knee 0 it points to 225 degrees (from +x towards +z), where the cable's coil begins; edges broken, the cable bends there
cl=engrave(engrave(cl,"KNEE",1.5,Pos(0,-5.6,1.05),.2),"KN-0232 L",1.25,Pos(0,4.6,1.05),.2)
cr=cap-[Pos(s*6,0,.1)*cyl(1.1,3) for s in(1,-1)]; cr=engrave(engrave(cr,"R",3,Pos(0,0,1.05),.2),"KN-0233",1.25,Pos(0,-5.2,1.05),.2)
K.add("endcap_left","End cap with coin slot and degree marks","al_bead",cl,yl(47.46,turn=180),group="thigh")
K.add("endcap_right","End cap for a pin key","al_bead",cr,yr(-47.46,turn=0),group="thigh")
K.add("endcap_oring","O-ring of the end cap","rubber",oring(10.1,.85),[yr(-47.46)*Pos(0,0,-1.9)],group="thigh")
K.add("index_mark","Index mark, painted","paint_orange",extrude(poly((-1,0),(1,0),(0,1.8)),.12),yl(47.46,turn=180)*Pos(0,9.7,1.35),group="thigh")
# ================================================================ crank pin
bh=[(5.02,.3),(5.3,0),(6.25,0),(6.55,.3),(6.55,11.),(6.25,11.3),(5.3,11.3),(5.02,11.)]      # plain, so that it is pressed in from outside
K.add("pin_bush","Bush of the crank pin","bronze",turned(bh),[yl(10.6,EX,EZ),yr(-10.6,EX,EZ)],group="thigh")
K.add("thrust_washer","Thrust washer beside the rod eye","ptfe",chamf(tube(8.,5.4,1.),.15),[yl(9.58,EX,EZ),yr(-9.58,EX,EZ)],group="thigh")
cp=[(2.,-26.2),(2.6,-27),(4.4,-27),(5,-26.4),(5,-25.5),(4.55,-25.5),(4.55,-24.4),(5,-24.4),(5,24.4),(4.55,24.4),(4.55,25.5),(5,25.5),(5,26.4),(4.4,27),(3.,27),(3.,18),(2.,17)]
cpin=yl(0,EX,EZ)*turned(cp); cpin-=[Pos(EX,s*10.08,EZ)*Rot(0,a,0)*turned([(0,0),(.6,0),(.6,4.75),(.95,5.1),(0,5.1)]) for s,a in((1,0),(-1,180))]      # two grease holes under the thrust washers, not in the middle: there the pin bends most, and solved with three holes and a groove it would have cracked on stairs (making/knee_fe.py)
K.add("crank_pin","Crank pin, hollow, ground","steel_ground",cpin,group="thigh")
K.add("pin_washer","Washer behind the circlip","steel",tube(8,5.1,.4),[yl(24,EX,EZ),yr(-24,EX,EZ)],group="thigh")
K.add("pin_circlip","Circlip 10 x 1","steel_black",circlip(9.25,1.),[yl(24.45,EX,EZ,200),yr(-24.45,EX,EZ,200)],group="thigh")
nip=turned([(0.6,-5),(2.95,-5),(2.95,0),(0.6,0)])+extrude(RegularPolygon(3.6,6),2)+turned([(.6,1.9),(2,2),(1.4,2.9),(1.9,3.7),(1.5,4.8),(.6,5.1)])-cyl(.6,20,-10)
K.add("grease_nipple","Grease nipple","brass",nip,yl(27,EX,EZ),group="thigh")
K.add("grease_plug","Plug of the crank pin bore","brass",chamf(cyl(2.25,4),.3)-Pos(0,0,2.4)*extrude(RegularPolygon(1.1,6),4),yr(-23,EX,EZ),group="thigh"); tick("pin")
# ================================================================ pyramid adapter
fl=chamf(box(43,43,6,7),.7); fl-=[Pos(x,y,-1)*cyl(2.75,9) for x,y in BP]; fl-=[Pos(x,y,5.3)*cyl(5.3,3) for x,y in BP]
dome=turned([(0,0),(12,0),(12,-5.9),(11.4,-6.4),(0,-6.4)])+(Pos(0,0,-4.5)*Sphere(20.2)&(Pos(0,0,4)*cyl(16.4,9.2)))
pyr=loft([Pos(0,0,9)*RectangleRounded(15.4,15.4,1.6),Pos(0,0,28.2)*RectangleRounded(21.6,21.6,1.6)]); pyr=soft(pyr,1.,pyr.edges().group_by(Axis.Z)[-1]) if False else chamf(pyr,.9,pyr.edges().group_by(Axis.Z)[-1])
pa=fl+dome+pyr; pa-=Pos(0,0,-7)*cyl(6.2,50); pa-=Pos(18,0,-1)*cyl(2.02,6.2); pa-=Pos(0,0,24.8)*cyl(7.6,9); pa-=turned([(0,-7),(8.6,-7),(6,-2),(0,-2)])
pa=engrave(pa,"KN-0210 Ti",2,Pos(0,-18.6,6),.2)
K.add("pyramid","Pyramid adapter, four-sided cone on a dome","ti",Pos(0,0,546)*pa,group="thigh",tol=.03)
K.add("pyramid_screw","Pyramid screw M5 x 16","steel_black",screw(5,16),[Pos(x,y,552.3) for x,y in BP],group="thigh"); K.add("pyramid_washer","Washer under the pyramid screw","steel",tube(5.1,2.7,1),[Pos(x,y,551.3) for x,y in BP],group="thigh")
plug=chamf(cyl(7.5,2.4),.4)+turned([(0,-3.8),(6.1,-3.8),(6.1,-1.25),(5.35,-1.25),(5.35,-.25),(6.1,-.25),(6.1,.1),(0,.1)])-Pos(0,0,.6)*extrude(RegularPolygon(3.5,6),5)-cyl(2.5,9,-5)
grom=turned([(1.5,-4.6),(3.4,-4.6),(3.4,-3.9),(2.45,-3.8),(2.45,.62),(2.95,.65),(2.95,1.3),(1.5,1.3)])      # rubber sleeve in the plug, the cable is a snug fit in it
K.add("pyramid_plug","Plug of the pyramid bore","al_black",plug,Pos(0,0,570.8),group="thigh"); K.add("plug_grommet","Rubber sleeve for the thigh cable in the plug","rubber",grom,Pos(0,0,570.8),group="thigh"); K.add("plug_oring","O-ring of the plug","rubber",oring(11.5,.88),Pos(0,0,570.05),group="thigh")
K.add("dowel_pyramid","Dowel 4 x 10 between head and pyramid","steel_ground",pin(4,10),[Pos(18,0,541.2)],group="thigh"); tick("pyramid")
# ================================================================ angle sensor on the right
car=turned([(10.03,0),(12.4,0),(12.4,.2),(16.6,.2),(16.6,3.0),(16.3,3.2),(16.2,1.4),(12.5,1.4),(12.5,3.2),(12.2,3.5),(10.03,3.5)])
K.add("magnet_carrier","Magnet carrier","al_bead",car,yr(-26.5),group="thigh")
seg=extrude(make_face([RadiusArc((16.15,0),(16.15*cos(radians(14.6)),16.15*sin(radians(14.6))),-16.15),Line((16.15*cos(radians(14.6)),16.15*sin(radians(14.6))),(12.55*cos(radians(14.6)),12.55*sin(radians(14.6)))),RadiusArc((12.55*cos(radians(14.6)),12.55*sin(radians(14.6))),(12.55,0),12.55),Line((12.55,0),(16.15,0))]),1.7)
K.add("magnet_north","Magnet segment, north","magnet",seg,[yr(-27.9,turn=a) for a in range(0,360,30)],group="thigh"); K.add("magnet_south","Magnet segment, south","nickel",seg,[yr(-27.9,turn=a+15) for a in range(0,360,30)],group="thigh")
cupp=turned([(14.2,7.7),(14.2,6.4),(22.2,6.4),(22.2,1.2),(22.6,.8),(23.3,.8),(23.6,1.2),(23.6,7.2),(23.1,7.7),(18.75,7.7),(18.75,6.7),(17.65,6.7),(17.65,7.7)])
SA=[0,120,240]
cupp+=[Rot(0,0,a)*Pos(20.6,0,5.8)*cyl(2.3,.8) for a in SA]; cupp-=[Rot(0,0,a)*Pos(20.6,0,z0)*cyl(r_,l) for a in SA for r_,z0,l in((1.1,0,20),(2.25,0,5.8))]; cupp-=Pos(0,-24,3)*Box(12,8,20)
K.add("sensor_cup","Cup of the angle sensor","al_black",cupp,yr(-26.6),group="shank")
bd=(Circle(22.)+Pos(0,-31)*RectangleRounded(9.4,21,1.5))-Circle(13.6); bd=extrude(bd,1.)-[Pos(x,-38.6,-1)*box(1.4,3.4,4,.5) for x in(-3.4,3.4)]-[Rot(0,0,a)*(Pos(20.6,0,-1)*cyl(1.1,4)+Pos(21.8,0,-1)*box(2.4,2.2,4)) for a in SA]
K.add("sensor_board","Angle sensor board, its tail holds the tie of the plug's cable","pcb",bd,yr(-31.4),group="shank")
sb=yr(-31.4)
def chip(x,y,h,mat,id,name,places):
    b=chamf(box(x,y,h),.08*h+.05); K.add(id,name,mat,b,[sb*Rot(180,0,0)*q for q in places],group="shank")
P=lambda r,a,t=0: Rot(0,0,a)*Pos(r,0,0)*Rot(0,0,t)
chip(3,3,.85,"chip","hall_chip","Hall angle sensor chip",[P(16.6,90),P(16.6,45),P(16.6,180)])
chip(3,3,.55,"chip","sensor_mcu","Sensor processor",[P(18.6,-42)])
chip(1.,.5,.4,"ceramic","cap_0402","Capacitor 0402",[P(r,a) for r in(19.6,20.8) for a in(82,98,38,52,172,188,-28,-56,-64,-20)])
chip(1.6,.8,.5,"chip","res_0603","Resistor 0603",[P(18.8,a,90) for a in(70,110,30,60,160,200,-72,-12,-120+16,-120-16)])
K.add("sensor_pad","Gold ring round the screw hole","pcb_gold",(tube(2.,1.12,.05)&Pos(-20.6,0,-1)*cyl(21.8,3))-Pos(1.2,0,-1)*box(2.4,2.24,3),[sb*Rot(180,0,0)*P(20.6,-a) for a in SA],group="shank")
conn=(box(8.2,4.4,5.,.4)-Pos(0,.2,1.)*box(5.8,2.4,5)); conn-=Pos(0,2.1,3.6)*Box(4,1,3)
CP=Pos(0,-33.0,477.8)*Rot(180,0,0)
K.add("sensor_connector","Connector of the angle sensor","plastic_white",conn,Pos(0,-34.6,477.6)*Rot(180,0,0),group="shank")
K.add("connector_pin","Contact of the connector","pcb_gold",box(.45,.45,3.6),[Pos(1.25*(i-1.5),-34.8,477.2)*Rot(180,0,0) for i in range(4)],group="shank")
K.add("sensor_screw","Sensor screw M2 x 6","steel_black",screw(2,6,"button"),[yr(-31.35)*Rot(0,0,a)*Pos(20.6,0,0)*Rot(180,0,0) for a in SA],group="shank")
K.add("sensor_oring","O-ring between cup and frame","rubber",oring(36.4,.99),yr(-33.8),group="shank"); tick("sensor")
# ================================================================ stops: one piece of titanium, the arch that ties the frames in front of the knee with the bar of the bumpers grown out of it
# Its two feet stand on a ledge of each frame and against a wall behind it (frame.py): the push of the stop goes there by pressing; the frames' four flush screws and two dowels only hold it in place
A0,A1=293.1,330.; FT=((18.4,468.4,2.1),(18.,476.5,1.7)); FD=((24.1,468.4),(23.6,478.))        # screws and dowels of each foot
import manifold3d as m3, kit as _kit
def weld(shape,tol=.02,ang=.12):
    """an exact solid as a closed mesh; the arch is put together from such meshes, because cutting its thin curved layer takes the exact kernel many minutes"""
    V,_,F=_kit._mesh0(shape,tol,ang)
    for d in(4,3,2):
        W,i=np.unique(np.round(V,d),axis=0,return_inverse=True); f=i.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; q=m3.Mesh(W.astype("f4"),f.astype("u4")); q.merge(); m=m3.Manifold(q)
        if m.status()==m3.Error.NoError and m.volume()>0: return m
    raise ValueError("open mesh")
class Cut:
    """a closed mesh that the tool box can take as a part"""
    def __init__(s,m): s.m=m; s.is_valid=m.status()==m3.Error.NoError; s.volume=m.volume()
    def bounding_box(s): b=np.array(s.m.bounding_box()); return type("B",(),dict(diagonal=float(np.linalg.norm(b[3:]-b[:3]))))
    def solids(s): return s.m.decompose()
    def arrays(s,crease=30):
        q=s.m.to_mesh(); V=np.array(q.vert_properties)[:,:3].astype(float); F=np.array(q.tri_verts).astype(int); n=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); u=n/np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-12); at=[[] for _ in V]
        for k,f in enumerate(F): [at[v].append(k) for v in f]
        X=[];N=[];o={}
        G=np.zeros(F.shape,int)
        for k,f in enumerate(F):
            for c,v in enumerate(f):
                g=np.array(at[v]); w=n[g][u[g]@u[k]>cos(radians(crease))].sum(0); w/=max(np.linalg.norm(w),1e-12); key=(v,*np.round(w*50).astype(int))
                if key not in o: o[key]=len(X); X.append(V[v]); N.append(w)
                G[k,c]=o[key]
        return np.array(X,"f4"),np.array(N,"f4"),G.astype("i4")
_kit._mesh0=getattr(_kit,"_mesh0",_kit.mesh); _kit.mesh=lambda s,tol,ang: s.arrays() if isinstance(s,Cut) else _kit._mesh0(s,tol,ang)
FF=6.64     # depth of the foot's face under the outline; the floor of the frame's pocket lies at 6.6
RP=2.       # the flexion rubber's pocket in the arch
XF,RS=27.4,1.5; XW=XF+2*RS       # front face of the foot; radius of the slot behind it for the side frame's front wall; from XW the web stands out again
def make_arch():
    lo,hi=464.4,481.4; B={o:weld(body(o,458,490,11)) for o in(2.6,6.6,FF,8.,8.1,9.6,12.,12.1,16.,20.)}; W=weld; add=lambda *q:m3.Manifold.batch_boolean(list(q),m3.OpType.Add)
    bx=lambda x0,x1,z0,z1: m3.Manifold.cube((x1-x0,300,z1-z0)).translate((x0,-150,z0))
    # each foot is a block 9.4 thick in a pocket of the side frame: ledge under it, a wall behind and one in front, a rib over its front half; it goes in sideways, so everything runs along y
    cab=m3.Manifold.cube((5.6,5.6,6.)).translate((22.1,10.8,464.2)); web=add((B[FF]-B[16.])^bx(9,XF,lo,hi),(B[9.6]-B[16.])^bx(9,XW+1,lo,hi),(B[6.6]-B[12.1])^bx(XW,99,lo,hi),((B[12.]-B[20.])^bx(XF-7,99,lo,hi))-cab,(B[12.]^bx(12.5,42,466.4,471.4))-m3.Manifold.cube((60,14,20)).translate((33,-7,460))-m3.Manifold.cube((4.6,5.6,6.)).translate((22.1,10.8,464.4)))
    for k in(1,-1):
        H=[]
        for z in(lo-1,hi+1):                                                        # the slot, its bottom round
            w=L.width_at(XF+RS,min(max(z,lo),hi)); H+=[(XF+RS+RS*cos(t),k*(w-9.6+RS*sin(t)),z) for t in np.linspace(0,2*pi,25)[:-1]]+[(XF,k*(w+3),z),(XW,k*(w+3),z)]
        web-=m3.Manifold.hull_points(np.array(H))
        for x,z,sx,sz in((XF,hi,-1,-1),(XF,lo,-1,1),(9.,lo,1,1)):                    # edges broken 1.0, so that the pocket can have round corners
            web-=m3.Manifold.hull_points(np.array([(a,k*y,c) for a,c in((x-sx*.05,z-sz*.05),(x+sx*1.05,z-sz*.05),(x-sx*.05,z+sz*1.05)) for y in(L.width_at(x,z,10.2),60.)]))
    o=add(web,(B[2.6]-B[12.1])^bx(34.5,99,467.8,480.4))-(B[8.1]^bx(40,99,450,500))      # it dives under the frames and their cover lugs, which reach to x 32.5
    # the four edges round each foot's face broken 1.8: the ball cutter of radius 2 leaves that much standing where the pocket's floor meets its walls. The face itself lies .04 under the floor: the screws close that
    F=lambda x,z:L.width_at(x,z,FF); T_=lambda x,z,dx,dz,k,c=1.8:[(x-.1*dx,k*(F(x,z)-c-.1),z-.1*dz),(x-.1*dx,k*(F(x,z)+.6),z-.1*dz),(x+(c+.1)*dx,k*(F(x+c*dx,z+c*dz)+.1),z+(c+.1)*dz)]
    for k in(1,-1):
        for P in([(x,z,0,d) for x in np.linspace(8.5,XF,14)] for z,d in((lo,1),(hi,-1))): o-=add(*[m3.Manifold.hull_points(np.array(T_(*a,k)+T_(*b,k))) for a,b in zip(P,P[1:])])
        for P in([(x,z,d,0) for z in np.linspace(lo-.5,hi+.5,12)] for x,d in((9.,1),(XF,-1))): o-=add(*[m3.Manifold.hull_points(np.array(T_(*a,k)+T_(*b,k))) for a,b in zip(P,P[1:])])
    o-=add(W(yc(27.6,20,33.5)),W(yc(27.6,-33.5,-20)),W(yl(33.4)*(cone_:=turned([(0,0),(24.4,0),(24.4,3.2),(26.45,6.1),(26.45,26),(0,26)]))),W(yr(-33.4)*cone_),m3.Manifold.cube((1.13,300,1.13),True).rotate((0,45,0)).translate((9,0,lo)))      # room round the knee's bosses; heel of the soles broken 0.8
    o-=W(Pos(0,0,AZ)*revolve(Plane.XY*make_face([ThreePointArc((31.8,-33.5),(44.4,0),(31.8,33.5)),Line((31.8,33.5),(0,33.5)),Line((0,33.5),(0,-33.5)),Line((0,-33.5),(31.8,-33.5))]),Axis.Y))^W(ext(poly((0,500),arc(70,A1),(90,500)),-33.5,33.5))      # above the seats: the nose of the head turns here, and the shroud's third leaf round it
    b=ext(poly(*fan(24.9,A0,A1,8),arc(38.5,A1),(32.8,471.2),(18.6,471.2),arc(30.6,A0)),-30,30); b=chamf(b,.6,b.edges().filter_by(Axis.Y))
    b=add(W(b)^B[12.],W(ext(poly((26,471.2),(41,471.2),(41,477.4),(31.4,477.4),(26,476)),-14,14))^B[8.],W(chamf(q:=ext(poly(arc(29,A1),arc(41.8,A1),(38,471.2),(28,471.2)),-6,6),.6,q.edges().filter_by(Axis.Y)))^B[8.])      # the last: the seat of the hard stop, 37.5 from the axis
    q=W(ext(rnd(poly(*fan(27.6,A0+6,A1-6,6),(31,474),(21.6,474)),1.5)[0],22,40))
    C=[tang(37.5,A1)*Pos(0,0,-30)*cyl(2.4,50)]+[tang(27.6,A0,y,-1)*Pos(0,0,-6)*cyl(.9,7) for y in(11.4,27.6,-11.4,-27.6)]
    C+=[tang(27.6,A0,y,-1)*box(21.3,5.7,3,2.3) for y in(19.5,-19.5)]+[tang(27.6,A0,y,-1)*Pos(0,0,-RP)*box(6.6,3.,RP+1,.8) for y in(19.4,-19.4)]+[Pos(36.,0,470)*box(7,16,3.4)]                       # flat seats for the carriers of the flexion bumpers; room for the button board of the covers
    o=add(o,b-add(q,q.mirror((0,1,0)),*map(W,C)))-W(tang(37.5,A1)*Pos(0,0,-30)*cyl(2.4,50))
    D=[tang(32.8,A1,y)*Pos(0,0,-8.5)*cyl(1.05,9.5) for y in(17.5,-17.5)]      # tapped M2.5 for the extension bumpers' screws, blind; cut here because bar and web both fill the place
    for x,z,rt in FT:
        w=L.width_at(x,z); e=.05; n=np.array([-(L.width_at(x+e,z)-L.width_at(x-e,z))/2/e,1,-(L.width_at(x,z+e)-L.width_at(x,z-e))/2/e]); n/=np.linalg.norm(n); D+=[on_axis((x,k*w,z),(-n[0],-k*n[1],-n[2]))*cyl(rt,15.5) for k in(1,-1)]      # tapped M5 below, M4 above, for the frames' flush screws, blind: the flex_screw hole begins 1.5 behind it
    for x,z in FD: w=L.width_at(x,z); D+=[(yl if k>0 else yr)(k*(w-14.7),x,z)*cyl(2.5,14) for k in(1,-1)]      # 5 mm dowels, 8 deep, along y like the way in
    return o-add(*map(W,D))
plain=make_arch(); sa_=plain-weld(extrude(Text("KN-0240 Ti",2/.75,font_path=FONT),1.2).moved(Pos(30.6,17.6,464.6)*Rot(180,0,0)))          # .2 deep, underneath
_b=[round(float(v),2) for v in sa_.bounding_box()]; print("stop arch",len(sa_.decompose()),_b,round(sa_.volume()/1000,2),"cm3"); _g=plain.to_mesh(); os.makedirs(CD+"/fe",exist_ok=True); np.savez(CD+"/fe/arch.npz",**{"arch:v":np.asarray(_g.vert_properties)[:,:3],"arch:f":np.asarray(_g.tri_verts)})      # for making/knee_fe.py
K.add("stop_arch","Knee arch with the stops","ti",Cut(sa_),group="shank")
EB=[tang(32.8,A1,y) for y in(17.5,-17.5)]
eb=turned([(2.4,1.1),(5.2,1.1),(5.2,1.5),(4.6,1.8),(4.2,2.5),(3.4,3.1),(2.6,3.1),(2.4,2.9)])
EB=[tang(32.8,A1,y) for y in(17.5,-17.5)]
K.add("extension_bumper","Extension bumper","rubber",eb,EB,group="shank"); K.add("bumper_plate","Steel plate under the extension bumper","steel",chamf(tube(5.4,1.35,1.1),.2),EB,group="shank")
K.add("bumper_screw","Extension bumper screw M2.5 x 8","steel_black",screw(2.5,8,"button"),[q*Pos(0,0,1.1) for q in EB],group="shank")
FB=[tang(27.6,A0,y,-1) for y in(19.4,-19.4)]
# End of bending: the head's two rear faces (a plane through the axis at 176.2 when straight) land flat on two steel wedges at END degrees; the rubber in their windows stands 2.3 proud, touches 4.8 degrees earlier and reaches down into a pocket of the arch, so that it is thick enough for that way.
END=112.; FA=176.2+END; wedge=lambda da,up=0.: FB[0].inverse()*ext(poly((0,500),arc(60,FA+da),arc(60,FA+da+30),arc(60,A0+20)),-60,60)
WT=27.6*tan(radians(A0-FA)); sunk=WT-.26
fp=(chamf(box(21,5.4,4.,2.2),.2)-FB[0].inverse()*ext(poly((0,500),arc(60,FA),arc(60,FA-30),arc(60,FA-60)),-60,60))-box(6.6,3.,9,.8,(0,0,-2))-[Pos(x,0,-1)*cyl(1.1,8) for x in(8.1,-8.1)]-[Pos(x,0,sunk)*turned([(0,0),(1.95,0),(1.95,2),(0,2)]) for x in(8.1,-8.1)]-[Pos(x,0,sunk)*turned([(0,-1.15),(1.05,-1.15),(1.95,-.24),(1.95,0),(0,0)]) for x in(8.1,-8.1)]
K.add("flex_plate","Hard end of bending: steel wedge the head lands on","steel",fp,FB,group="shank")
fb=chamf(Pos(0,0,-RP)*box(5.2,2.4,RP+WT+2.3,.7),.4);                  # room for the rubber to go when it is squeezed
K.add("flexion_bumper","Flexion bumper in the window of its wedge","rubber",fb,FB,group="shank")
K.add("flex_screw","Countersunk screw M2 x 8, sunk under the wedge's face","steel_black",screw(2,7.8,"flat"),[q*Pos(x,0,sunk) for q in FB for x in(8.1,-8.1)],group="shank")
hs=tang(37.5,A1); K.add("hard_stop_screw","Adjustable hard stop M5","steel_black",screw(5,15,"set"),hs*Pos(0,0,2.87),group="shank")
ln=extrude(RegularPolygon(8/sqrt(3),6),2)&turned([(0,0),(4,0),(4.9,.5),(4.9,1.5),(4,2),(0,2)]); K.add("hard_stop_nut","Thin lock nut M5","steel",ln-cyl(2.45,5,-1),hs,group="shank")
K.add("stop_button","Hardened stop button in the head","steel_ground",chamf(cyl(3.,3.3,-3.),.3),tang(37.5,-24,0,-1),group="thigh")
K.done(); tick("done")
import sizes; sizes.check("knee")                                         # outside measures against the numbers in the names
