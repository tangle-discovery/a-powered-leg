"""BATTERY PACK: ten 18650 cells in series, two storeys of five, in a case grown into the front of the shin. Slides out forwards. Sizes are assumed unless they come from layout.py.
Every shape is a function, so that a second run only rebuilds what changed (kept in ~/v2/battery/cache under v2/keep.py's keys; V2_KEEP=0 keeps nothing).
Wires run where v2/battery_route.py put them (v2/battery_ways.json): it pushes the ways written here clear of every solid and of each other. After a change of shape: STAGE=1 python v2/battery.py; python v2/battery_route.py; python v2/battery.py
The last block fits plastic and soft parts to the harder ones they touch: holes, seats and notches are cut by the very part that goes in them."""
from kit import *
import functools,keep
K=Kit("battery"); T0=time.time(); CACHE=os.path.expanduser("~/v2/battery/cache"); os.makedirs(CACHE,exist_ok=True)
def lazy(fn):
    """a named solid, made once and kept on disk"""
    @functools.wraps(fn)
    def w():
        if not hasattr(w,"v"):
            f=os.path.join(CACHE,keep.key(fn)+".brep")
            if keep.ON and os.path.exists(f): w.v=import_brep(f)
            else: t=time.time(); w.v=fn(); export_brep(w.v,f); print(f"  {time.time()-T0:5.0f} s  {fn.__name__} took {time.time()-t:.1f}",flush=True)
        return w.v
    return w
def P(id,name,mat,fn,at=None,group="shank",tol=None):
    f=os.path.join(CACHE,keep.key(fn,tol)+".npz"); at=[Location()] if at is None else ([at] if isinstance(at,Location) else list(at))
    if keep.ON and os.path.exists(f):
        z=np.load(f); K.P[id]=dict(id=id,name=name,mat=mat,group=group,why="",T=[mat34(q) for q in at],solids=int(z["s"]),vol_mm3=float(z["vol"])); K.P[id]["_"]=(z["V"],z["N"],z["F"])
        if not z["ok"]: K.bad.append(id+": not a valid solid")
        return
    t=time.time()
    try: n=len(K.bad); K.add(id,name,mat,fn(),at,group,tol); p=K.P[id]; V,N,F=p["_"]; np.savez(f,V=V,N=N,F=F,s=p["solids"],vol=p["vol_mm3"],ok=len(K.bad)==n)
    except Exception as e: print("  FAILED",id,repr(e)[:200],flush=True); K.P.pop(id,None); return
    if time.time()-t>4: print(f"  {time.time()-T0:5.0f} s  {id} took {time.time()-t:.1f}",flush=True)
WAYF=os.path.join(HERE,"battery_ways.json"); WAYS=json.load(open(WAYF)) if os.path.exists(WAYF) else {}; ROPES={}
def rope(id,name,mat,ways,d,group="shank"):
    """round wires through points: the closed skin of each is laid directly, 12 sided, which is a hundred times quicker than a swept solid"""
    from scipy.interpolate import CubicSpline
    VV=[];NN=[];FF=[];n=0;vol=0; ROPES[id]=dict(d=d,ways=[[[round(float(v),3) for v in q] for q in w] for w in ways]); r=WAYS.get(id)
    if r and r["asked"]==ROPES[id]["ways"]: ways=r["ways"]
    for p in ways:
        p=np.array(p,float); t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1)**.6)]; c=CubicSpline(t,p,bc_type="natural"); ln=np.linalg.norm(np.diff(c(np.linspace(0,t[-1],400)),axis=0),axis=1); a=np.r_[0,np.cumsum(ln)]; m=max(8,int(a[-1]/max(d*.9,1.1))); u=np.interp(np.linspace(0,a[-1],m+1),a,np.linspace(0,t[-1],400)); q=c(u); g=c(u,1); g/=np.linalg.norm(g,axis=1)[:,None]
        x=np.cross(g[0],[.3,.5,.8]); x/=np.linalg.norm(x); R=[]
        for i in range(m+1): x=x-g[i]*(x@g[i]); x/=np.linalg.norm(x); y=np.cross(g[i],x); R.append([cos(2*pi*j/12)*x+sin(2*pi*j/12)*y for j in range(12)])
        R=np.array(R); v=(q[:,None]+R*d/2).reshape(-1,3); f=[]
        for i in range(m):
            for j in range(12): k=(j+1)%12; f+=[(i*12+j,i*12+k,(i+1)*12+k),(i*12+j,(i+1)*12+k,(i+1)*12+j)]
        e=len(v); v=np.r_[v,v[:12],v[m*12:(m+1)*12]]; nn=np.r_[R.reshape(-1,3),np.tile(-g[0],(12,1)),np.tile(g[-1],(12,1))]
        for j in range(1,11): f+=[(e,e+j+1,e+j),(e+12,e+12+j,e+13+j)]
        VV.append(v);NN.append(nn);FF.append(np.array(f)+n);n+=len(v);vol+=pi*d*d/4*a[-1]
    K.P[id]=dict(id=id,name=name,mat=mat,group=group,why="",T=[mat34(Location())],solids=len(ways),vol_mm3=round(vol,2)); K.P[id]["_"]=(np.concatenate(VV).astype("f4"),np.concatenate(NN).astype("f4"),np.concatenate(FF).astype("i4"))
CY=L.CELL_XY; (Z0,Z1),(Z2,Z3)=L.CELL_Z; H=L.CELL["l"]
B0,B1=286.,431.                                   # case floor and top; latches, rails and pull tab stand on the top, up to 434
XB,XU=.35,-6.; ZS=350.                            # back wall: behind the lower storey, behind the upper storey, and where it steps
SPLIT=19.5; YO=31.; OFF=2.1; WALL=1.35; YI=YO-1.7
A_,B_,C_,E_,D_=0,1,2,3,4                          # cells of a storey: rear right, rear middle, rear left, front right, front left
UP=[{A_:1,E_:0,B_:1,D_:0,C_:1},{C_:1,D_:0,B_:1,E_:0,A_:1}]
FONT=os.path.join(sys.prefix,"fonts","DejaVuSans.ttf")
def words(t,h): return Text(t,h,font_path=FONT)
def slab(x0,x1,y0,y1,z0,z1): return Pos((x0+x1)/2,(y0+y1)/2,z0)*Box(x1-x0,y1-y0,z1-z0,align=(Align.CENTER,Align.CENTER,Align.MIN))
def surf(y,z,off):
    """a place on the front of the outline moved in by off, +Z outwards, +Y up"""
    f=lambda y,z:(lambda e:e[0]+(e[1]-off)*(1-(abs(y)/(e[2]-off))**L.P)**(1/L.P))(L.env(z)); x=f(y,z); dy=(f(y+.1,z)-f(y-.1,z))/.2; dz=(f(y,z+1)-f(y,z-1))/2
    n=np.array([1,-dy,-dz]); u=np.cross((0,0,1),n); return Location(Plane(origin=(x,y,z),z_dir=n.tolist(),x_dir=u.tolist()))
def cp(s,t,z,side=1):
    """a point in the front corner between a rear and a front cell: s forward along the tangent, t outwards from the line between the centres"""
    return ((CY[C_][0]+CY[D_][0])/2+.501*t+.8655*s,side*((CY[C_][1]+CY[D_][1])/2+.8655*t-.501*s),z)
def cor(s,t,z,side=1): return Location(Plane(origin=cp(s,t,z,side),z_dir=(.501,side*.8655,0),x_dir=(-.8655,.501,0) if side>0 else (.8655,.501,0)))
def turn(st,i): return {0:200,1:20,2:160,3:-25,4:20}[i]+st*7
CAT=[Pos(CY[i][0],CY[i][1],z)*Rot(0,0,turn(st,i)) if UP[st][i] else Pos(CY[i][0],CY[i][1],z+H)*Rot(180,0,0)*Rot(0,0,-turn(st,i)) for st,z in((0,Z0),(1,Z2)) for i in range(5)]
# ------------------------------------------------ one cell, minus end on z=0, plus end up
rc=9.13
P("cell_can","Cell can, drawn steel, rolled groove and crimped rim","steel",lambda:turned([(0,0),(rc-.5,0),(rc,.5),(rc,60.2),(rc-.25,60.6),(rc-1.,60.9),(rc-1.,61.5),(rc-.25,61.8),(rc,62.2),(rc,64.2),(rc-.4,64.75),(rc-1.,64.9),(rc-2.2,64.8),(rc-2.2,64.55),(rc-1.2,64.55),(rc-.35,64.2),(rc-.3,62.4),(rc-1.3,61.6),(rc-1.3,60.8),(rc-.3,60.),(rc-.25,.3),(0,.25)]),CAT)
P("cell_button","Plus button with four vent slots","nickel",lambda:turned([(0,64.1),(3.2,64.1),(3.2,63.4),(rc-1.35,63.4),(rc-1.35,63.75),(3.6,63.8),(3.55,64.95),(3.2,65.2),(0,65.2)])-[q*Box(1.5,1.1,1.2) for q in ring(4,3.4,64.35)],CAT)
P("cell_seal","Crimp seal between can and button","rubber",lambda:turned([(rc-1.33,63.4),(rc-.45,62.5),(rc-.45,64.15),(rc-1.2,64.5),(rc-2.6,64.5),(rc-2.6,63.8),(rc-1.33,63.8)]),CAT)
P("cell_vent_disc","Scored burst disc under the button","al_bead",lambda:turned([(0,62.3),(3,62.3),(4.5,63.1),(rc-1.4,63.1),(rc-1.4,63.35),(4.3,63.35),(2.9,62.6),(0,62.6)]),CAT)
P("cell_ring","White insulating ring round the button","label",lambda:tube(7.5,4.2,.25,64.92),CAT)
def roll(r0,n,p,t): return [tube(r0+i*p+t,r0+i*p,58.9,.6) for i in range(n)]
P("cell_copper","Wound negative foil with graphite","copper_bar",lambda:roll(1.4,6,1.22,.36),CAT,tol=.08)
P("cell_separator","Wound separator film","plastic_white",lambda:roll(1.8,6,1.22,.12),CAT,tol=.08)
P("cell_oxide","Wound positive foil with oxide","chip",lambda:roll(1.96,6,1.22,.46),CAT,tol=.08)
P("cell_disc_low","Insulating disc under the winding","ptfe",lambda:tube(rc-.5,1.5,.3,.3),CAT); P("cell_disc_top","Insulating disc over the winding","ptfe",lambda:tube(rc-.45,2.9,.3,59.5),CAT)
P("cell_tab","Positive tab from winding to disc","al_bead",lambda:slab(2.2,2.32,-1.5,1.5,59.5,62.3),CAT)
P("cell_wrapper","Shrink sleeve","cell_wrap",lambda:[tube(rc+.12,rc+.01,60.,.2),tube(rc+.12,rc+.01,2.6,62.2)],CAT)
P("cell_sleeve_lip","Sleeve edge shrunk over the shoulder","cell_wrap",lambda:turned([(rc-1.6,65.17),(rc-1.6,65.2),(rc-.6,65.16),(rc+.12,64.8),(rc+.01,64.8),(rc-.65,65.1)]),CAT)
P("cell_band","Printed polarity bands","plastic_black",lambda:[tube(rc+.15,rc+.121,5.,9.6),tube(rc+.15,rc+.121,.8,15.4),tube(rc+.15,rc+.121,.8,53)],CAT)
P("cell_print","Printed text on the sleeve: size, kind, polarity","plastic_black",lambda:Plane(origin=(rc+.06,0,34),z_dir=(1,0,0),x_dir=(0,0,1))*extrude(words("18650  Li-ion  +",2.8),.1),CAT,tol=.05)
# ------------------------------------------------ nickel links; local: pads at x=+-HALF, plate on z=0; the dish reaches down through the holder's lip to the cell
HALF=9.83; LIP=.55; NT=.2
def pad(x): return Pos(x,0,-LIP)*(cyl(3.2,LIP+NT)-cyl(3.,LIP+NT,NT)-Pos(0,0,-1)*extrude(Rectangle(3.8,.7),2))
def weld(xs): return [Pos(x+a,b,-LIP+NT)*turned([(0,0),(.55,0),(.45,.08),(.2,.03),(0,.02)]) for x in xs for a in(-1.2,1.2) for b in(-1.3,1.3)]
def linkat(i,j,z,down):
    p,q=np.array(CY[i]),np.array(CY[j]); m=(p+q)/2; d=(q-p)/np.linalg.norm(q-p); return Location(Plane(origin=(m[0],m[1],z),z_dir=(0,0,-1 if down else 1),x_dir=(d[0],d[1],0)))
LAT=[linkat(i,j,z-LIP if dn else z+LIP,dn) for i,j,z,dn in [(E_,B_,Z0,1),(D_,C_,Z0,1),(A_,E_,Z1,0),(B_,D_,Z1,0),(D_,B_,Z2,1),(E_,A_,Z2,1),(C_,D_,Z3,0),(B_,E_,Z3,0)]]
P("nickel_link","Nickel series link, slotted and dished","nickel",lambda:extrude(SlotOverall(2*HALF+8.4,7.6)-Rectangle(9,1.4)-Pos(HALF,0)*Circle(3)-Pos(-HALF,0)*Circle(3),NT)+[pad(HALF),pad(-HALF)],LAT)
P("weld_spots","Weld spots, four to a cell end","nickel",lambda:weld((HALF,-HALF)),LAT)
SAT=[Location(Plane(origin=(CY[i][0],CY[i][1],z),z_dir=(0,0,d),x_dir=(0,1 if i==C_ or z>400 else -1,0))) for i,z,d in((A_,Z0-LIP,-1),(C_,Z1+LIP,1),(C_,Z2-LIP,-1),(A_,Z3+LIP,1))]
P("nickel_end","End tab of a storey, dished","nickel",lambda:extrude(Circle(3.9)+Pos(6.2,0)*Rectangle(6,5)-Circle(3),NT)+pad(0),SAT); P("weld_spots_end","Weld spots on the end tabs","nickel",lambda:weld((0,)),SAT)
P("storey_bridge","Bridge from the lower to the upper storey","copper_bar",lambda:slab(8.5,13.5,28.4,28.9,Z1+LIP+NT,Z2-LIP-NT))
def ctab(): return slab(3.82,7.5,-2,2,0,NT)+slab(7.3,7.5,-2,2,-4.6,NT)
CT=[Location(Plane(origin=cp(0,0,z,sd),x_dir=(.501,sd*.8655,0),z_dir=(0,0,u))) for sd,z,u in((1,Z0-LIP,-1),(-1,Z1+LIP,1),(-1,Z2-LIP,-1),(1,Z3+LIP,1))]
P("sense_tab","Sense tab, bent over the holder edge","nickel",ctab,CT)
def ftab(): return extrude(make_face(Polyline((29.8,6.4),(31.9,8.),(35.5,3.2),(35.5,.8),close=True)),NT)+slab(35.3,35.5,.8,3.2,-4.6,NT)      # 0.7 from the can of the cell whose plus end it taps
P("sense_tab_front","Front sense tab, bent over","nickel",ftab,[Pos(0,0,Z0-LIP)*Rot(180,0,0),Pos(0,0,Z1+LIP)]); P("sense_tab_front_b","Front sense tab, other hand","nickel",lambda:mirror(ftab(),Plane.XZ),[Pos(0,0,Z2-LIP)*Rot(180,0,0),Pos(0,0,Z3+LIP)])
tips=[cp(0,7.5,Z0+2.6,1),cp(0,7.5,Z1-2.6,-1),cp(0,7.5,Z2+2.6,-1),cp(0,7.5,Z3-2.6,1)]; ftips=[(35.5,-2.,Z0+2.6),(35.5,2.,Z1-2.6),(35.5,2.,Z2+2.6),(35.5,-2.,Z3-2.6)]
P("sense_solder","Solder bead on a sense tab","solder",lambda:turned([(0,0),(1.3,0),(1.15,.6),(.6,.95),(0,1.)]),[on_axis(t,(.501,sd*.8655,0)) for t,sd in zip(tips,(1,-1,-1,1))]+[on_axis(t,(1,0,0)) for t in ftips])
# ------------------------------------------------ holders: hexagons on the cells' own lattice, bores, lip with seven windows
RODS=[(22.35,0.),(16.65,-9.85),(16.65,9.85)]
def holder(z,down):
    h=9.; z0=z-LIP if not down else z-h+LIP; o=None
    for x,y in CY: q=Pos(x,y)*RegularPolygon(10.3/cos(pi/6),6,rotation=30); o=q if o is None else o+q
    o=o&(Pos((XB+61.2)/2,0)*Rectangle(60-XB-1.2,2*(YI-.05)))&(Pos(0,0,-z0)*section(z0,OFF+WALL+.12)); o=o-[Pos(x,y)*Circle(1.55) for x,y in RODS]
    u=o-[Pos(x,y)*Circle(9.27) for x,y in CY]; v=o-[Pos(x,y)*Circle(3.35) for x,y in CY]-[Pos(x,y)*Rot(0,0,k*60+30)*Pos(6.6,0)*Circle(1.3) for x,y in CY for k in range(6)]
    return Pos(0,0,z0)*(Pos(0,0,LIP)*extrude(u,h-LIP)+extrude(v,LIP) if not down else extrude(u,h-LIP)+Pos(0,0,h-LIP)*extrude(v,LIP))
for id,nm,z,d in(("holder_1","Cell holder, lower storey, bottom",Z0,0),("holder_2","Cell holder, lower storey, top",Z1,1),("holder_3","Cell holder, upper storey, bottom",Z2,0),("holder_4","Cell holder, upper storey, top",Z3,1)): P(id,nm,"nylon",(lambda z=z,d=d:holder(z,d)) if id!="holder_4" else (lambda z=z,d=d:holder(z,d)+[Pos(x,y,420.5)*tube(1.75,1.25,LIP+z-420.5-.01) for x,y in RODS]))
P("tie_rod","Insulating tie rod through all four holders","plastic_white",lambda:chamf(cyl(1.5,136.7),.3),[Pos(x,y,289.8) for x,y in RODS]); P("tie_nut","Nylon nut on a tie rod","plastic_white",lambda:nut(3),[Pos(x,y,z) for x,y in RODS for z in(Z0-LIP-NT-.35-2.4,)])
def hexes():
    o=None
    for x,y in CY: q=Pos(x,y)*RegularPolygon(10.2/cos(pi/6),6,rotation=30); o=q if o is None else o+q
    return o
def paper(t): f=(Pos(0,0,-300)*section(300,OFF+WALL+.6))&(Pos((XB+61.4)/2,0)*Rectangle(60-XB-1.4,56.6))&hexes(); return extrude(f-[Pos(x,y)*Circle(1.6) for x,y in RODS],t)
P("fish_paper","Fish paper over the links","kapton",lambda:paper(.3),[Pos(0,0,z) for z in(Z0-LIP-NT-.32,Z1+LIP+NT+.02,Z2-LIP-NT-.32)]); P("foam_sheet","Foam sheet between the storeys","foam",lambda:paper(.62),Pos(0,0,Z1+LIP+NT+.33))
P("foam_low","Crush pad under the front cells","foam",lambda:soft(box(9,9,4.35,1.5),.4),[Pos(30,s*7.6,287.52) for s in(1,-1)]); P("foam_top","Crush pad over the front cells","foam",lambda:soft(box(9,9,2.5,1.5),.4),[Pos(29,s*10.6,426.98) for s in(1,-1)])
# ------------------------------------------------ power plug at the pack's foot, left, behind a notch in the case that takes the leg's socket: two blades of the leg slide in through slots as the pack slides home. Live parts lie 1.8 mm inside, so a pack in the hand shows no bare metal
PY=18.; PZ=289.4; PP=(22.,14.); PK_=18.; NX=7.4; NW=1.2             # middle, height, + and -; the notch's end wall and its thickness (boards.py: BY, BP, BX1)
P("plug_shell","Power plug of the pack: housing","plastic_white",lambda:soft(slab(NX+NW+.05,13.3,PY-7.2,PY+7.2,287.52,291.6),.3)-[slab(NX+NW+.6,14,y-1.75,y+1.75,287.95,290.9) for y in PP]-[slab(8,10,y-1.75,y+1.75,PZ-.6,PZ+.6) for y in PP]-slab(NX+NW+.6,14,PK_-.95,PK_+.95,288.1,290.7)-slab(8,10,PK_-.8,PK_+.8,PZ-.6,PZ+.6))
P("plug_pin","Power plug: contact with two sprung leaves","brass",lambda:slab(9.3,13.1,-1.5,1.5,-1.35,-.95)+slab(9.3,13.1,-1.5,1.5,.95,1.35)+slab(12.7,13.1,-1.5,1.5,-1.35,1.35)+[extrude(Plane.XZ*make_face(Polyline((9.7,s*1.0),(10.6,s*.42),(11.3,s*.42),(12.2,s*1.0),close=True)),1.3,both=True) for s in(1,-1)]+slab(13.,15.6,.1,1.4,.3,.8),[Pos(0,y,PZ) for y in PP])
P("plug_key_pin","Power plug: small third contact for the pack's thin wire","brass",lambda:slab(9.3,13.1,-.7,.7,-1.2,-.85)+slab(9.3,13.1,-.7,.7,.85,1.2)+slab(12.75,13.1,-.7,.7,-1.2,1.2)+[extrude(Plane.XZ*make_face(Polyline((9.32,s*.9),(9.65,s*.42),(10.25,s*.42),(11.4,s*.9),close=True)),.6,both=True) for s in(1,-1)]+slab(13.,15.5,-.3,.3,.3,.7)+slab(14.7,15.5,-.3,.3,.3,1.45),Pos(0,PK_,PZ))
# ------------------------------------------------ protection board behind the upper storey, parts facing back. A U: the knee drive's neck swings into the groove between its two arms (|y| < 15, above z 361). u = -y, v = z - 390
BP=Location(Plane(origin=(.1,0,390),z_dir=(-1,0,0),x_dir=(0,-1,0)))
def on(u,v,a=0,h=0.): return BP*Pos(u,v,h)*Rot(0,0,a)
def bx(x,y,z,c=.15): return chamf(box(x,y,z),c) if c else box(x,y,z)
CORN=[(-26.6,-35.9),(26.6,-35.9),(-26.8,22.6),(26.9,-15.)]; UA=22.9; BX0=[(-29.2,-38.4),(29.2,-38.4),(29.2,36.8),(16.6,36.8),(16.6,-30.7),(-16.6,-30.7),(-16.6,36.8),(-29.2,36.8)]
def board(): b=extrude(make_face(Polyline(*BX0,close=True)),-1.2); return chamf(b,1.,b.edges().filter_by(Axis.Z))-[Pos(u,v,-2)*cyl(1.52,4) for u,v in CORN]
P("board","Protection board, U-shaped","pcb",board,BP); P("board_sheet","Mica sheet between board and cells","kapton",lambda:[slab(1.34,1.52,*sorted((s*16.7,s*28.)),352,426.9) for s in(1,-1)]+[slab(1.34,1.52,-17,17,352,359.4)])
P("board_nut","Pressed brass nut in the board","brass",lambda:turned([(.85,-1.2),(1.5,-1.2),(1.5,0),(1.85,0),(1.85,.4),(.85,.4)]),[on(u,v) for u,v in CORN]); P("board_screw","Screw M2 x 6, from behind through the case into the board","steel_black",lambda:screw(2,5.9,"button"),[on(u,v,0,4.95) for u,v in CORN])
FET=[on(u,v) for v in(14.6,7.4,.2,-7.) for u in(19.6,26.2)]
P("fet","Power transistor, 5 x 6 over its legs: plastic body 5 x 5.7","chip",lambda:Pos(0,0,.05)*bx(5,5.7,1.05),FET); P("fet_legs","Legs and drain tab of a power transistor","solder",lambda:[Pos(0,3.05,0)*box(4.4,.6,.25)]+[Pos(k*1.27-1.905,-3.05,0)*box(.5,.6,.25) for k in range(4)],FET)
P("bus_bar","Tinned bus bar for the main current","copper_bar",lambda:bx(1.2,28.4,1.9,.2),on(UA,3.8))
SH=[on(20.2,-13.2),on(20.2,-17.2)]; P("shunt","Shunt resistor 6.4 x 3.2","ceramic",lambda:Pos(0,0,.05)*bx(4.5,3.2,.8,.1),SH); P("shunt_ends","Shunt terminals","solder",lambda:[Pos(s*2.75,0,0)*box(.95,3.3,.9) for s in(1,-1)],SH)
PR=on(1.05,-34.6,90); P("precharge_res","Precharge resistor 24 ohm, 3.2 x 1.6","chip",lambda:Pos(0,0,.03)*box(2.26,1.6,.55),PR); P("precharge_ends","Precharge resistor's ends","solder",lambda:[Pos(s*1.36,0,0)*box(.46,1.66,.62) for s in(1,-1)],PR)
PC=on(26.2,-23.9); P("precharge_ptc","Self-limiting resistor (PTC) 50 ohm, 60 V, 5 mm disc: Vishay PTCCL05H940","ceramic",lambda:soft(cyl(2.4,2.2,.35),.5),PC); P("precharge_ptc_legs","Its two wires, bent flat onto the board","solder",lambda:[Pos(s*1.5,0,0)*box(.6,3.6,.34) for s in(1,-1)],PC)
PT=on(26.2,-19.55); P("precharge_fet","Small transistor that lets the precharge through","chip",lambda:Pos(0,0,.1)*bx(2.9,1.3,.95,.12),PT); P("precharge_legs","Legs of the small transistor","solder",lambda:[Pos(u,v,0)*box(.45,.6,.2) for u,v in((-.95,-.95),(.95,-.95),(0,.95))],PT)
# every other part of the board stands in the netlist v2/circuits/pack.json; v2/place.py gave it its place, v2/track.py its copper
NET=json.load(open(HERE+"/circuits/place_pack.json"))["parts"]; BIG_=set("J1 J2 J3 J4 J5 J6 J7 W1 R1 R2 R3 RT1 Q9 Q1 Q2 Q3 Q4 Q5 Q6 Q7 Q8 TP1".split()); PINS_=__import__("place").PK
def stand(k): return [on(q[1],q[2],q[3]) for r,q in NET.items() if q[0]==k and r not in BIG_]
def ends2(l,w,h,e): return [Pos(s*(l/2-e/2+.06),0,0)*box(e+.12,w+.06,h+.05) for s in(1,-1)]
for k,nm,l,w,h,m in(("r0402","Resistor 1.0 x 0.5",1.,.5,.35,"chip"),("c0402","Ceramic capacitor 1.0 x 0.5",1.,.5,.5,"ceramic"),("c0603","Ceramic capacitor 1.6 x 0.8",1.6,.8,.8,"ceramic"),("r0805","Resistor 2.0 x 1.25, for higher voltage",2.,1.25,.5,"chip"),("c1206","Ceramic capacitor 3.2 x 1.6",3.2,1.6,1.6,"ceramic"),("sod","Small diode",1.4,.85,.7,"chip")):
    if stand(k): P("part_"+k,nm,m,functools.partial(lambda l,w,h:Pos(0,0,.03)*box(l*.6,w,h),l,w,h),stand(k)); P("ends_"+k,nm+": tinned ends","solder",functools.partial(ends2,l,w,h,l*.2),stand(k),tol=.05)
def legs(k,t,w,h): return [Pos(x,(abs(y)+t)/2*(1 if y>0 else -1),0)*box(w,abs(y)-t+.5,.16)+Pos(x,(t+.02)*(1 if y>0 else -1),.1)*box(w,.16,h) for x,y in sorted({q for q in PINS_[k][3].values() if q!=(0,0)})]
P("part_sot3","Small transistor, three legs","chip",lambda:Pos(0,0,.1)*bx(2.9,1.3,.9,.12),stand("sot3")); P("legs_sot3","Legs of a small transistor","solder",lambda:legs("sot3",.65,.42,.4),stand("sot3"))
P("monitor_chip","Cell monitor chip, thirty legs, body 7.8 x 4.4: Texas Instruments BQ76930","chip",lambda:Pos(0,0,.12)*(bx(7.8,4.4,1.,.15)-Pos(-3.3,-1.6,.85)*cyl(.3,1)),stand("ts30")); P("monitor_legs","Legs of the monitor chip","solder",lambda:legs("ts30",2.2,.22,.5),stand("ts30"),tol=.05)
P("micro","Processor 5 x 5, thirty-two contacts under its edge: STM32C092KCU6","chip",lambda:Pos(0,0,.03)*(bx(4.98,4.98,.55,.1)-Pos(-2.,-2.,.45)*cyl(.25,1)),stand("qfn32")); P("micro_legs","Solder at the processor's contacts","solder",lambda:[Rot(0,0,q*90)*Pos((k-3.5)*.5,2.62,0)*box(.24,.25,.2) for q in range(4) for k in range(8)],stand("qfn32"),tol=.05)
KEYP=(23.,35.2); P("key_pad","Solder dome on the thin wire of the third contact","solder",lambda:turned([(0,0),(.9,0),(.75,.4),(.5,.9),(0,.9)]),on(*KEYP))
JX=-UA; JW=11.; JP=1.                             # balance connector, 10 pins, opening upwards; the minus end of the pack comes in on the heavy lead
P("jst_header","Balance connector on the board, 10 way","plastic_white",lambda:box(JW+1.2,5.4,4.)-Pos(0,1.2,.7)*box(JW,5.4,2.7)-[Pos(s*3.5,1.5,3)*box(1.4,4,3) for s in(1,-1)],on(JX,28.4))
P("jst_plug","Balance plug, 10 way","plastic_black",lambda:bx(JW-.2,5.6,2.5,.25)-[Pos((k-4.5)*JP,1.9,1.25)*Rot(-90,0,0)*cyl(.44,2) for k in range(10)]-[Pos((k-4.5)*JP,.15,.78)*box(.74,5.5,.94) for k in range(10)]+[Pos(s*3.5,1.2,2.4)*box(1.2,3.4,.8) for s in(1,-1)],on(JX,30.2,0,.8))
P("jst_pin","Balance pin with solder foot","pcb_gold",lambda:Pos(0,.3,0)*box(.4,.9,.25)+Pos(0,.925,0)*box(.4,.45,2.25)+Pos(0,2.65,1.85)*box(.4,3.9,.4),[on(JX+(k-4.5)*JP,25.) for k in range(10)])
NT2=[on(20.1,22.4),on(25.9,22.4)]; P("ntc_header","Two-pin sensor socket","plastic_white",lambda:box(4.4,4.4,2.8)-Pos(0,1.2,.6)*box(3.4,4.4,1.7),NT2); P("ntc_plug","Two-pin sensor plug","plastic_black",lambda:bx(3.2,4,1.5,.2)-[Pos(.7*s,.35,.33)*box(.74,3.5,.84) for s in(1,-1)],[q*Pos(0,1.6,.7) for q in NT2])
P("jst_contact","Contact of the balance plug, crimped on its wire","copper_bar",lambda:Pos(0,2.2,1.6)*box(.7,4.4,.9)-Pos(0,1.1,1.85)*box(.4,2.7,.4),[on(JX+(k-4.5)*JP,27.6) for k in range(10)])
P("ntc_pin","Pin of a sensor socket with solder foot","pcb_gold",lambda:Pos(0,-.4,0)*box(.4,1.4,.25)+box(.4,.4,1.65)+Pos(0,1.85,1.25)*box(.4,4.1,.4),[q*Pos(.7*s,-2.0,0) for q in NT2 for s in(1,-1)])
P("ntc_contact","Contact of a sensor plug, crimped on its wire","copper_bar",lambda:Pos(0,1.5,1.05)*box(.7,3.,.8)-Pos(0,.8,1.25)*box(.4,1.8,.4),[q*Pos(.7*s,.2,0) for q in NT2 for s in(1,-1)])
TP_=NET["TP1"]; P("test_point","Gold pad for loading the program","pcb_gold",lambda:box(1.2,1.2,.05),[on(TP_[1],TP_[2],TP_[3])*Pos(0,3.2-1.6*k,0) for k in range(5)])
def silk():
    t=lambda s,h,u,v,a=0:Pos(u,v,0)*Rot(0,0,a)*extrude(words(s,h),.03); f=lambda u,v,x,y:Pos(u,v,0)*extrude(Rectangle(x+.3,y+.3)-Rectangle(x,y),.03)
    return [t("B-",1.6,19.,29.6),t("P-",1.6,27.1,29.6),t("10S  REV D",1.1,-20.,21.7) if 0 else t("10S",1.2,17.9,-36.6) if 0 else t("KEY",.8,23.,37.6) if 0 else t("Q1-Q8",1.1,28.7,-26.,90)]
P("board_print","White printing on the board","label",silk,BP,tol=.04)
PADS=[(19.,33.4),(27.,33.4)]                      # B-, P-
P("lead_pad","Solder dome on a heavy lead","solder",lambda:turned([(0,0),(2.1,0),(1.9,.5),(1.35,1.3),(1.15,1.9),(0,1.9)]),[on(u,v) for u,v in PADS])
FY=19.6                                           # the flex comes over the top at y 6, turns to the left arm and runs down behind the balance plug
P("flex_socket","Socket of the light board's flex","plastic_black",lambda:bx(5.4,2.6,1.5,.2),on(-FY,20.4))
def flex():
    top=extrude(make_face(Polyline((9.,4.),(9.,8.),(-1.,FY+2.),(-4.,FY+2.),(-4.,FY-2.),(-1.5,FY-2.),(7.6,4.),close=True)),.18)
    hump=[(8.9,429.24),(17.,429.24),(18.4,429.62),(24.2,429.62),(25.6,429.24),(38.3,429.24)]; top+=Pos(0,6,-429.24)*extrude(Plane.XZ*make_face(Polyline(*hump,*[(x,z+.18) for x,z in hump[::-1]],close=True)),2,both=True)      # rises over the red lead and two wires, into a groove of the shell
    return Pos(0,0,429.24)*top+Pos(0,6,0)*extrude(Plane.XZ*make_face(Polyline((38.3,421),(38.3,429.42),(38.06,429.42),(38.12,421),close=True)),2,both=True)+Pos(0,FY,0)*extrude(Plane.XZ*make_face(Polyline((-3.9,429.42),(-4.35,429),(-4.35,414.),(-1.45,411.6),(-1.45,410.6),(-1.25,410.6),(-1.25,411.7),(-4.2,414.1),(-4.2,428.9),(-3.8,429.24),close=True)),2,both=True)
P("flex","Flex from the light board to the protection board","kapton",flex)
# ------------------------------------------------ balance wires: 10, from the board's plug over the top, down the corners and the front notch
W=.82; ZT=428.5; ZL=428.38
def jp(k): return (-1.95,-(JX+(k-5.5)*JP),422.)
def way(k):
    a=[jp(k),(-1.8,jp(k)[1],427.),(2.5,jp(k)[1]-1.5,ZT)]; y={4:2.6,5:1.2,6:-1.2,7:-3.7}
    if k in y:
        tp={4:ftips[2],5:ftips[1],6:ftips[0],7:ftips[3]}[k]; a+=[(14,jp(k)[1]*.4+y[k]*.6,ZT),(29,y[k],ZT)]+([(34.6,y[k],428.3)] if k==7 else [(35.6,y[k],427.7)])
        return a+([(36.7,y[k],425.),(36.8,y[k],420.)]+([(36.8,y[k],390.),(36.8,y[k],tp[2]+40)] if tp[2]<350 else [])+[(36.8,y[k],tp[2]+6),(36.0,tp[1],tp[2]+.2)] if tp[2]<420 else [(36.2,y[k],427.8),(36.4,y[k],426.),(36.0,-3.55,tp[2]-.3)])      # wire 7 comes down beside the tab's foot and meets the bead from the side
    sd,tp,s0={1:(1,tips[0],1.5),2:(1,tips[3],-1.5),3:(1,(35,0,0),0),8:(-1,tips[2],1.5),9:(-1,tips[1],-1.5)}[k]
    if k==3: return a+[(12,jp(k)[1]-2.,ZT),cp(3.,7.6,ZT-.2,1),cp(3.2,9.4,425.,1),cp(3.2,9.6,418,1),cp(3.2,9.4,364,1),cp(1.6,8.9,359.8,1),(18.4,28.2,359.6),(15.6,28.85,359.6),(13.2,28.88,359.6)]     # middle of the pack: to the bridge between the storeys
    return a+([(12,18.+k,ZT)] if sd>0 else [(8.,-4.-1.2*(k-8),ZT),(14.,-15.-1.2*(k-8),ZT)])+[cp(s0,7,ZT,sd),cp(s0,8.9,426,sd)]+([cp(s0,9.3,419,sd),cp(s0,9.3,tp[2]+8,sd)] if tp[2]<410 else [])+[cp(0,8.05 if k==8 else 8.2,tp[2]+.3,sd)]
for k in (1,2,3,4,5,6,7,8,9): rope(f"balance_wire_{k}",f"Balance wire {k}","cable_blue" if k%2 else "cable_black",[way(k)],W)
rope("balance_wire_10","Balance wire 10, plus end of the pack","cable_red",[[jp(10),(-1.8,jp(10)[1],427.),(2.5,15.,ZT),(5.5,-2.,ZT),(9.8,-12.6,427.36)]],W)
# ------------------------------------------------ heavy leads and the main fuse
def lp(i): q=on(PADS[i][0],PADS[i][1],0,2.75).position; return (q.X,q.Y,q.Z)
rope("lead_fuse","Red lead, top of the pack to the fuse","cable_red",[[(12.2,-13.,427.95),(15.6,-14.4,428.1),(19.6,-13.3,428.2),(21.4,-9.8,428.3),(20.9,-5.,ZL),(20.3,0.,ZL),(19.6,9.,ZL),(18.6,17.,ZL),(18.6,23.,ZL),cp(1,10.6,427.2,1),cp(1,11.8,422,1),cp(1,11.8,400,1),cp(1,12.4,374.6,1),cp(1,12.4,370.6,1)]],2.2)
rope("lead_out","Red lead, fuse to power plug","cable_red",[[cp(1,12.4,349.4,1),cp(1,12.4,345.4,1),cp(1,11.8,335,1),cp(1,11.6,305,1),cp(1.5,9.5,293.2,1),(22.,24.2,290.),(18.5,23.,291.),(15.,22.75,291.3)]],2.2)
rope("lead_bminus","Black lead, bottom of the pack to the board","cable_black",[[(13.0,-24.0,291.18),(18.4,-23.9,290.9),cp(1,10.6,295,-1),cp(1,11.5,305,-1),cp(1,11.6,360,-1),cp(1,11.6,418,-1),cp(1,10.4,427.2,-1),(14,-19.6,ZL),(5,-18.6,ZL),(.2,-18.8,428.),(-2.6,-19.,426.2),lp(0)]],2.2)
rope("lead_pminus","Black lead, board to power plug","cable_black",[[(15.,14.75,291.3),(18.6,14.9,290.8),(21.5,12.,289.6),(21.5,3.5,288.42),(21.5,-3.5,288.42),(20.5,-12.,289.2),(21.,-19.,289.4),cp(4.6,9.,294,-1),cp(4.6,11.2,305,-1),cp(4.6,11.4,360,-1),cp(4.6,11.4,418,-1),cp(4,9.6,427.3,-1),(16,-24.6,ZL),(6,-25.,ZL),(.2,-26.6,428.),(-2.6,-27.,426.2),lp(1)]],2.2)
rope("lead_key","Thin wire of the third contact, plug to the board","cable_blue",[[(14.9,PK_,291.2),(17.4,17.6,291.3),(20.2,14.,290.6),(20.2,3.5,290.4),(20.2,-3.5,290.4),(19.4,-12.,290.7),(20.4,-18.4,290.9),cp(2.8,9.4,295,-1),cp(2.8,10.,305,-1),cp(2.8,10.,360,-1),cp(2.8,10.,418,-1),cp(2.6,9.,427.4,-1),(15,-22.2,ZL),(5.6,-22.,ZL),(.2,-22.8,428.6),(-1.4,-23.,427.),(-1.05,-23.,425.4)]],.8)
FQ=cor(1,10,360,1)
P("fuse_holder","Main fuse holder","plastic_black",lambda:chamf(box(10,29,4.7),1.1,box(10,29,4.7).edges().group_by(Axis.Z)[-1])-Pos(0,0,1.2)*box(7.8,20.6,6)-[Pos(0,s*12,2.4)*Rot(90,0,0)*cyl(1.2,8,-4) for s in(1,-1)],FQ)
FY,FT=5.95,2.7      # clamp screw's place along the holder; the fuse's tabs lie on the blocks' tops
P("fuse_body","Main fuse, clear body","glass",lambda:soft(box(6.8,8.2,3.4,.5),.3)-Pos(0,0,.6)*box(5,6.4,1.9)-Pos(0,0,FT-1.26)*box(4.5,9,.52),FQ*Pos(0,0,1.25)); P("fuse_wire","Fusible strip with its two tabs","pcb_gold",lambda:(box(.9,5,.5)+[Pos(0,s*4.9,0)*box(4.4,5.4,.5) for s in(1,-1)])-[Pos(0,s*FY,-1)*cyl(1.1,3) for s in(1,-1)],FQ*Pos(0,0,FT))
P("fuse_blade","Brass block: the fuse is screwed on it, the lead soldered in its cup","brass",lambda:Pos(0,.4,0)*box(5.4,5.8,FT-1.22)+Pos(0,2.1,0)*box(5.4,2.4,2.4)-Pos(0,2.1,1.18)*(Rot(90,0,0)*cyl(.85,2.6,-1.3)+box(1.7,2.6,3))-Pos(0,FY-6.9,-1)*cyl(.8,5),[FQ*Pos(0,s*6.9,1.22)*Rot(0,0,0 if s>0 else 180) for s in(1,-1)])
P("fuse_clamp_screw","Screw M2 x 2 on the fuse's tab","steel_black",lambda:screw(2,1.95,"button"),[FQ*Pos(0,s*FY,FT+.5) for s in(1,-1)]); P("lead_end","Bared, tinned end of a lead","copper_bar",lambda:Rot(90,0,0)*cyl(.85,2.7,-10.6),[FQ*Pos(0,0,2.4)*Rot(0,0,0 if s>0 else 180) for s in(1,-1)])
# ------------------------------------------------ sensors in the valleys between the cells
NTC=[(-1,398.),(-1,304.)]; HOT=(7.6,-9.85)      # the second bead sits at the pack's warmest place: in the valley behind the lower middle cell, nearest to the knee motor's can (analysis/leg2/pack_neighbour.py)
P("ntc_bead","Temperature sensor bead","chip",lambda:Sphere(1.05)+Pos(0,0,.7)*cyl(.7,2.6),[Pos(*cp(0,3.75,NTC[0][1],-1)),Pos(*HOT,NTC[1][1])])
def nway(b,q):
    y=-(25.9,20.1)[b]-.7*q; end=[(2.,y,ZT),(-1.5,y,425.),(-1.35,y,415.6)]
    if b: return [(HOT[0]-.3*q,HOT[1],NTC[1][1]+2.5),(5.2,HOT[1]+.45*q,NTC[1][1]+9),(5.2,HOT[1]+.45*q,424.),(4.6,-13.+.7*q,ZT)]+end
    z=NTC[0][1]; return [cp(.4*q,3.8,z+2.5,-1),cp(.5*q-.6,5.4,z+8,-1),cp(-3+.7*q,8.6,z+17,-1),cp(-3+.7*q,8.8,424,-1),cp(-3+.7*q,7.6,428.3,-1),(12.,-22.+.7*q,ZT+.3)]+end
rope("ntc_wire","Sensor wires","cable_black",[nway(b,q) for b in(0,1) for q in(1,-1)],.62)
# ------------------------------------------------ charge lights and button on their own small board
def fx(y): return Location(Plane(origin=(39.1,y,423.6),z_dir=(1,0,0),x_dir=(0,1,0)))
LY=(-11.,-7.,-3.,1.); LT=[surf(y,423.6,OFF) for y in LY]; BT=surf(8.,423.6,OFF)
P("light_board","Charge light board","pcb",lambda:chamf(slab(38.3,39.1,-16.4,16.4,419.4,428.2),.8,slab(38.3,39.1,-16.4,16.4,419.4,428.2).edges().filter_by(Axis.X))-[fx(s*14.6)*cyl(.9,4,-2) for s in(1,-1)])
P("light","Charge light","led",lambda:bx(1.6,1.6,.9,.2),[fx(y) for y in LY]); P("light_dot","White dot beside a charge light, at its minus end","label",lambda:cyl(.3,.04),[fx(y-1.35) for y in LY]); P("light_pipe","Light pipe","glass",lambda:cyl(1.,2.6,-2.55),LT); P("switch_body","Push switch","steel",lambda:bx(5,5,.8,.2),fx(8))
P("button","Charge check button","rubber",lambda:soft(cyl(2.95,1.95,-1.7),.35),BT)
P("light_post","Shouldered peg: the light board hangs on it, pinched against the cell holder","plastic_black",lambda:cyl(1.6,1.1)+cyl(.82,.75,-.75),[fx(s*14.6) for s in(1,-1)])
# ------------------------------------------------ latches, slide rails, pull tab on the top
# a lever turns on a pin at its rear end; its tooth stands behind the frame's keeper (x 21.8, y 30.8) 1.1 deep, its long arm ends at the pack's front edge: thumb and finger pinch both arms there with the cover off, 3.3 mm, the teeth come free, and the same grip draws the pack out (analysis/leg2/pack_hand.py). A pull on the pack turns the tooth outwards: it holds itself, and leans on the end of the aluminium rail (x 17.7), so the little pin carries nothing
LX=[(9.5,23.2),(9.5,-23.2)]
def lever(): l=extrude(make_face(Polyline(*[(x-9.5,y-23.2) for x,y in((7.,21.6),(8.2,20.9),(12.,21.),(36.9,21.8),(37.3,22.2),(37.1,24.1),(36.5,25.3),(33.5,24.9),(23.2,25.9),(21.45,27.5),(21.45,31.9),(20.2,31.9),(17.8,29.4),(17.8,26.35),(8.6,26.3),(7.,24.8))],close=True)),2.4); return soft(l,.3)-cyl(1.12,5,-1)
P("latch_left","Sprung latch, left","al_black",lever,Pos(LX[0][0],LX[0][1],B1+.1)); P("latch_right","Sprung latch, right","al_black",lambda:mirror(lever(),Plane.XZ),Pos(LX[1][0],LX[1][1],B1+.1))
P("latch_mark","Orange mark under a latch arm: hidden when locked, seen when it stands open","rubber_orange",lambda:chamf(box(2.8,1.8,.05),0.) if 0 else box(2.8,1.8,.05),[Pos(33.,s*23.4,B1) for s in(1,-1)],tol=.05)
P("latch_pin","Latch pivot pin with head","steel_ground",lambda:turned([(0,-1.4),(.85,-1.4),(1.,-1.2),(1.,2.55),(1.9,2.55),(1.9,2.8),(1.7,3.),(0,3.)]),[Pos(x,y,B1) for x,y in LX])
P("latch_spring","Latch spring","steel",lambda:coil(1.05,.25,4.25,4),[Pos(31.6,s*21.6,B1+1.35)*Rot(s*90,0,0) for s in(1,-1)]); P("latch_post","Post behind a latch spring, with a nose that stops the pinched arm before the coils meet","plastic_black",lambda:soft(box(4.4,1.6,2.5,.6),.25)+Pos(2.25,.775,0)*bx(1.7,2.85,2.5,.2),[Pos(31.6,16.5,B1),Pos(31.6,-16.5,B1+2.5)*Rot(180,0,0)])
RT=[Pos(1.2,28.4,B1),Pos(17.7,-28.4,B1)*Rot(0,0,180),Pos(1.2,28.4,B0)*Rot(180,0,0),Pos(17.7,-28.4,B0)*Rot(180,0,0)*Rot(0,0,180)]     # two on the top, two under the floor
P("rail","Slide rail","al_milled",lambda:extrude(Plane.YZ*make_face(Polyline((-1.9,0),(1.9,0),(1.9,.9),(1.3,1.5),(1.3,2.),(1.9,2.6),(-1.9,2.6),close=True)),16.5)-[Pos(x,0,1.3)*cyl(1.85,3) for x in(3,14)]-[Pos(x,0,-1)*cyl(1.05,5) for x in(3,14)],RT); P("rail_screw","Rail screw M2 x 3","steel_black",lambda:screw(2,3.9,"button"),[q*Pos(x,0,1.3) for q in RT for x in(3,14)])
def tab():
    t=extrude(Plane.XZ*make_face(Polyline((10,.05),(30,.05),(34,1.2),(42.3,.9),(42.3,2.3),(34,2.6),(30,1.25),(10,1.25),close=True)),6.5,both=True); t=soft(t,3.,[e for e in t.edges().filter_by(Axis.Z)]); return t-[Pos(15,s*3.6,-1)*cyl(1.15,6) for s in(1,-1)]-Pos(27,0,-1)*extrude(SlotOverall(8,5),6)-[slab(x,x+.5,-5,5,1.95,4) for x in(35.6,36.8,38,39.2,40.4)]
P("pull_tab","Pull tab","rubber_orange",tab,Pos(0,0,B1)); P("tab_plate","Clamp plate of the pull tab","al_black",lambda:chamf(box(6.4,11.4,.9,1.5),.25)-[Pos(0,s*3.6,-1)*cyl(1.1,4) for s in(1,-1)],Pos(15,0,B1+1.26)); P("tab_screw","Screw M2 x 4 of the pull tab","steel_black",lambda:screw(2,4.4,"button"),[Pos(15,s*3.6,B1+2.17) for s in(1,-1)])
# ------------------------------------------------ clips that hold the wires and leads to the cells
def cells2(r): return [Pos(x,y)*Circle(r) for x,y in CY]
def face(pts): return make_face(Polyline(*[(q[0],q[1]) for q in pts],close=True))
P("wire_comb","Wire comb gripping the two front cells","plastic_black",lambda:extrude(Pos(35.4,0)*RectangleRounded(5,9.6,.9)-cells2(9.26)-[Pos(36.8,y)*Circle(.44) for y in(-2.6,-1.2,1.2,2.6)],3),[Pos(0,0,z) for z in(312,338,376,404)])
def clip(sd,h): return extrude(face([cp(-3.2,6.5,0,sd),cp(6.4,6.5,0,sd),cp(7.,10.4,0,sd),cp(5.6,13.,0,sd),cp(0,13.3,0,sd),cp(-2.6,11.,0,sd)])-cells2(9.26)-[Pos(*cp(a,b,0,sd)[:2])*Circle(r) for a,b,r in h],4)
P("lead_clip_right","Lead clip, right corner","plastic_black",lambda:clip(-1,[(1,11.6,1.12),(4.6,11.35,1.12),(1.5,9.3,.43),(-1.5,9.3,.43)]),[Pos(0,0,z) for z in(311,344,399)]); P("lead_clip_left","Lead clip, left corner","plastic_black",lambda:clip(1,[(1,11.65,1.12),(1.5,9.3,.43),(3.2,9.5,.43)]),[Pos(0,0,z) for z in(311,397)])
P("fuse_saddle","Saddle between the fuse holder and the cells","plastic_black",lambda:extrude(face([cp(-3,6,0),cp(5,6,0),cp(5,10,0),cp(-3,10,0)])-cells2(9.26)-[Pos(*cp(a,b,0)[:2])*Circle(.45) for a,b in((1.5,9.3),(3.2,9.4))],5),[Pos(0,0,z) for z in(343.4,370.6)])
# ------------------------------------------------ label on the front shell, right of the windows
def XF(y,z,o): c,a,b=L.env(z); return c+(a-o)*(1-(abs(y)/(b-o))**L.P)**(1/L.P)
def patch(y0,y1,z0,z1,o0,o1): ys=[y0+(y1-y0)*i/7 for i in range(8)]; return loft([make_face(Polyline(*[(XF(y,z,o0),y,z) for y in ys],*[(XF(y,z,o1),y,z) for y in ys[::-1]],close=True)) for z in(z0,(z0+z1)/2,z1)],ruled=True)
P("label","Rating label","label",lambda:patch(-27.6,-16.4,302,356,OFF-.14,OFF+.02)); P("label_band","Printed band of the label","plastic_black",lambda:[patch(-27.4,-16.6,350,355.6,OFF-.17,OFF-.13),patch(-27.4,-16.6,314.6,315,OFF-.17,OFF-.13)])
def printed():
    r=[surf(y,332.4,OFF-.13)*Rot(0,0,90)*extrude(words(t,h),.05) for t,y,h in(("TEN CELLS IN SERIES",-18.2,2.),("Li-ion 36 V 2.6 Ah 94 Wh",-20.8,1.7),("DO NOT CRUSH OR OPEN",-23.2,1.6),("DRAWING, NOT BUILT",-25.6,1.6))]
    return r+[surf(-18-j*.9,304.2+i*.9,OFF-.13)*box(.9,.9,.05) for i in range(9) for j in range(9) if i==0 or j==0 or (i==8 and j%2==0) or (j==8 and i%2==0) or (i*7+j*5+i*j)%3==0]
P("label_print","Print and square code of the label","plastic_black",printed,tol=.04)
print(f"  {time.time()-T0:5.0f} s  inside done",flush=True); STAGE=int(os.environ.get("STAGE","9"))
if STAGE<1: K.done(); sys.exit()
# CASE BEGIN ------------------------------------------------ the case, laid as closed grids of small blocks (numpy only: the swept surface made every cut take a minute)
BZ=[298.,336.,385.,421.]; BX=22.6; WZ=[(302.,350.),(369.,411.)]; WY=12.5; PXW=[(306.,328.),(344.,349.5),(368.,378.),(392.,410.)]
def grid(id,name,mat,X,mask,group="shank"):
    """X: corner points (i,j,k,3); mask (i,j,k): which blocks are filled. Only outside faces are kept; normals are averaged over neighbours that turn less than 40 degrees"""
    m=np.pad(mask,1); Q=[]; I=np.arange(X[...,0].size).reshape(X.shape[:3])
    for ax in range(3):
        for d in(0,1):
            nb=np.roll(m,1 if d==0 else -1,ax)[1:-1,1:-1,1:-1]; a=np.argwhere(mask&~nb); e=np.zeros(3,int); e[ax]=d; u=np.zeros(3,int); u[(ax+1)%3]=1; v=np.zeros(3,int); v[(ax+2)%3]=1; c=[a+e,a+e+u,a+e+u+v,a+e+v]; c=c if d else c[::-1]; Q.append(np.stack([I[tuple(q.T)] for q in c],1))
    Q=np.concatenate(Q); P0=X.reshape(-1,3); q=P0[Q]; n=np.cross(q[:,2]-q[:,0],q[:,3]-q[:,1]); l=np.linalg.norm(n,axis=1); k=l>1e-6; Q,q,n=Q[k],q[k],n[k]/l[k][:,None]
    vol=(np.einsum("ij,ij->i",q[:,0],np.cross(q[:,1],q[:,2])).sum()+np.einsum("ij,ij->i",q[:,0],np.cross(q[:,2],q[:,3])).sum())/6
    if vol<0: Q=Q[:,::-1]; n=-n; q=P0[Q]
    by={}
    for f,r in enumerate(Q):
        for c in r: by.setdefault(c,[]).append(f)
    N=np.array([[(lambda w:w/np.linalg.norm(w))(sum(n[g] for g in by[c] if n[g]@n[f]>.766)) for c in r] for f,r in enumerate(Q)]); b=np.arange(len(Q))*4; F=np.r_[np.c_[b,b+1,b+2],np.c_[b,b+2,b+3]]
    K.P[id]=dict(id=id,name=name,mat=mat,group=group,why="",T=[[[1.,0.,0.,0.],[0.,1.,0.,0.],[0.,0.,1.,0.]]],solids=1,vol_mm3=round(abs(float(vol)),2)); K.P[id]["T"]=[[1.,0.,0.,0.,0.,1.,0.,0.,0.,0.,1.,0.]]; K.P[id]["_"]=(q.reshape(-1,3).astype("f4"),N.reshape(-1,3).astype("f4"),F.astype("i4"))
def ray(t,z,o,ym):
    """from the middle of the seam plane outwards at angle t: where it meets the outline moved in by o, or the flat side y=+-ym"""
    c,a,b=L.env(z); a-=o; b-=o; dx,dy=cos(t),sin(t); lo,hi=0.,90.
    for _ in range(40):
        m=(lo+hi)/2; x,y=SPLIT+.1+m*dx,m*dy; ins=abs(y)<=ym and abs((x-c)/a)**L.P+abs(y/b)**L.P<1; lo,hi=(m,hi) if ins else (lo,m)
    return (SPLIT+.1+lo*dx,lo*dy,z)
def aim(y,z=360.): 
    """angle whose ray leaves the case at this y"""
    lo,hi=-pi/2,pi/2
    for _ in range(40): m=(lo+hi)/2; lo,hi=(m,hi) if ray(m,z,OFF,YO)[1]<y else (lo,m)
    return lo
def front_shell():
    fine=lambda a,b,s:list(np.linspace(a,b,max(1,int(ceil((b-a)/s)))+1)); w=aim(WY); w2=aim(WY+1.6); bt=[aim(y,423.6) for y in(-12.,-10.,-8.,-6.,-4.,-2.,0.,2.,5.4,10.6)]
    T=sorted(set(np.round([-pi/2,pi/2,-w,w,-w2,w2]+bt,5))); T=[q for a,b in zip(T,T[1:]) for q in fine(a,b,.05)[:-1]]+[T[-1]]
    zs=sorted({B0,B0+1.5,B1-1.5,B1,422.6,424.6,421.,426.2}|{q for a,b in WZ for q in(a-1.6,a,b,b+1.6)}); zs=[q for a,b in zip(zs,zs[1:]) for q in fine(a,b,9.)[:-1]]+[zs[-1]]
    lay=lambda t,z:[(SPLIT+.1,0,z),ray(t,z,OFF+WALL,YI),ray(t,z,OFF+.8,YO-.5),ray(t,z,OFF,YO)]; X=np.array([[[p for p in lay(t,z)] for z in zs] for t in T]).transpose(0,2,1,3)     # angle, layer, height
    tm=(np.array(T)[1:]+np.array(T)[:-1])/2; zm=(np.array(zs)[1:]+np.array(zs)[:-1])/2; M=np.ones((len(tm),3,len(zm)),bool); M[:,0,:]=(zm<B0+1.5)|(zm>B1-1.5)
    for a,b in WZ: M[np.ix_(abs(tm)<w,[1],(zm>a)&(zm<b))]=False; M[np.ix_(abs(tm)<w2,[2],(zm>a-1.6)&(zm<b+1.6))]=False
    for a,b,c,d in((bt[0],bt[1],422.6,424.6),(bt[2],bt[3],422.6,424.6),(bt[4],bt[5],422.6,424.6),(bt[6],bt[7],422.6,424.6),(bt[8],bt[9],421.,426.2)): M[np.ix_((tm>a)&(tm<b),[1,2],(zm>c)&(zm<d))]=False
    grid("case_front","Case, front shell, follows the leg's outline","nylon",X,M)
    for k,(a,b) in enumerate(WZ):
        i=[q for q,t in enumerate(T) if abs(t)<=w2+1e-6]; j=[q for q,z in enumerate(zs) if a-1.61<=z<=b+1.61]; Y=np.array([[[ray(T[p]*.992,zs[q]+(.1 if q==j[0] else -.1 if q==j[-1] else 0),o,YO) for q in j] for o in(OFF+.78,OFF+.03)] for p in i]); grid(f"window_{k}","Clear window, set flush in its step","glass",Y,np.ones((len(i)-1,1,len(j)-1),bool))
GY,GZ,GW=15.,361.,1.2                              # the neck's groove: half width, foot, thickness of its walls; behind the centre cell the wall is 1.15 thick, x 0.35 to 1.5, and the cell's sleeve starts at 1.75
def rear_tray():
    xs=[XU,XU+1.2,XB-1.2,XB,XB+1.15,2.4,3.5,12.5,13.6,SPLIT]; ys=[-YO,-30.,-YI,-24.3,-GY-GW,-GY,GY,GY+GW,24.3,YI,30.,YO]; zs=sorted({B0,B0+1.5,ZS-1.2,ZS,ZS+1.2,GZ-GW,GZ,B1-1.5,B1}|{q+e for a,b in PXW for q,e in((a,0),(a,-1.1),(b,0),(b,1.1))}); X=np.array([[[(x,y,z) for z in zs] for y in ys] for x in xs])
    x,y,z=np.meshgrid(*[(np.array(q)[1:]+np.array(q)[:-1])/2 for q in(xs,ys,zs)],indexing="ij"); up=z>ZS; o=(x>XB)|(up&~((abs(y)<GY)&(z>GZ))); near=(abs(y)<GY+GW)&(z>GZ-GW); hol=(abs(y)<YI)&(z>B0+1.5)&(z<B1-1.5)&np.where(up&~near,(x>XU+1.2)&((z>ZS+1.2)|(x>XB+1.15)),x>XB+1.15); M=o&~hol
    for a,b in PXW: M&=~((x>3.5)&(x<12.5)&(abs(y)>YI)&(z>a)&(z<b)); M&=~((x>2.4)&(x<13.6)&(abs(y)>30)&(z>a-1.1)&(z<b+1.1))
    grid("case_back","Case, rear tray, glass-filled nylon","nylon",X,M)
    for k,(a,b) in enumerate(PXW):
        for s in(1,-1): grid(f"side_strip_{k}{'l' if s>0 else 'r'}","Clear strip in the tray's side","glass",np.array([[[(x,y,z) for z in(a-1.05,b+1.05)] for y in sorted((s*30.,s*31.))] for x in(2.45,13.55)]),np.ones((1,1,1),bool))
    g=np.array([[[(x,y,z) for z in(B0+.35,B0+1.1,B1-1.1,B1-.35)] for y in(-29.72,-29.36,29.36,29.72)] for x in(SPLIT,SPLIT+.1)]); m=np.ones((1,3,3),bool); m[0,1,1]=False; grid("case_gasket","Cord seal in the seam","silicone",g,m)
front_shell(); rear_tray()
# CASE END
SAT8=[on_axis((BX,s*YO,z),(0,s,0)) for s in(1,-1) for z in BZ]; VT=surf(21.5,331,OFF)
P("case_screw","Case screw M2 x 5","steel_black",lambda:screw(2,4.6,"button"),[q*Pos(0,0,.31) for q in SAT8]); P("case_washer","Washer under a case screw","steel",lambda:washer(2),SAT8)
P("case_insert","Knurled brass insert M2 in its boss","brass",lambda:tube(1.58,.95,3.2)-[q*Box(.3,.25,8) for q in ring(12,1.6)],[q*Pos(0,0,-1.75-3.3) for q in SAT8])
P("vent_cap","Vent cap with slots","plastic_black",lambda:chamf(cyl(4.05,.7),.2)-[Pos(0,k*1.5,.35)*extrude(SlotOverall(4.6,.6),3) for k in(-1,0,1)],VT*Pos(0,0,-.02))
# ------------------------------------------------ the case gets its bosses, ears, thick places and holes; then everything soft gives way to what is harder
import battery_fit as bf, manifold3d as m3
def mb(x0,x1,y0,y1,z0,z1): return m3.Manifold.cube((x1-x0,y1-y0,z1-z0)).translate((x0,min(y0,y1),z0))
def mc(r,a,b):
    """a round bar from a to b"""
    a,b=np.array(a,float),np.array(b,float); d=b-a; h=np.linalg.norm(d); z=d/h; x=np.cross(z,(0,0,1) if abs(z[2])<.9 else (1,0,0)); x/=np.linalg.norm(x); return m3.Manifold.cylinder(h,r,r,40).transform(np.c_[x,np.cross(z,x),z,a])
def copper():
    """the tracks on the parts' side of the board, as v2/track.py laid them (v2/circuits/track_pack.json)"""
    o=[]
    for n,l,a,b,c,d,w in json.load(open(HERE+"/circuits/track_pack.json"))["tracks"]:
        if l==0: q=degrees(atan2(d-b,c-a)); o.append(m3.Manifold.cube((hypot(c-a,d-b)+w,w,.035),True).rotate((0,0,q)).translate(((a+c)/2,(b+d)/2,.0175)))
    m=np.array([[0,0,-1,.1],[-1,0,0,0],[0,1,0,390.]],float); return m3.Manifold.batch_boolean(o,m3.OpType.Add).transform(m)-m3.Manifold.batch_boolean([mc(1.9,(-1,-u,390+v),(1,-u,390+v)) for u,v in CORN],m3.OpType.Add)
if os.path.exists(HERE+"/circuits/track_pack.json"): P("board_tracks","Tracks on the board's parts side, under the varnish","pcb",lambda:box(1,1,.03),Pos(0,0,0)); bf.put(K.P["board_tracks"],copper())
def rework(i,add,cut): m=m3.Manifold.batch_boolean([bf.man(K.P[i]["_"][0],K.P[i]["_"][2])]+add,m3.OpType.Add); bf.put(K.P[i],m3.Manifold.batch_boolean([m]+cut,m3.OpType.Subtract))
def side(s,a,b): return (a,b) if s>0 else (-b,-a)
hump=[mb(16.4,26.2,3.7,8.3,428.9,429.9)]       # groove in the roof for the flex, 1.1 of wall left
pads=[mc(2.3,(q.position.X+(x if a else -x),q.position.Y,z0),(q.position.X+(x if a else -x),q.position.Y,z1)) for q,a,z0,z1 in((RT[0],1,428.1,430.),(RT[1],0,428.1,430.),(RT[2],1,287.,288.9),(RT[3],0,287.,288.9)) for x in(3,14)]+[mc(2.3,(15,s*3.6,428.3),(15,s*3.6,430.)) for s in(1,-1)]
tabh=[mc(.85,(15,s*3.6,427),(15,s*3.6,432)) for s in(1,-1)]; railh=[mc(.85,(q.position.X+(x if a else -x),q.position.Y,z0),(q.position.X+(x if a else -x),q.position.Y,z1)) for q,a,z0,z1 in((RT[0],1,428,432),(RT[1],0,428,432),(RT[2],1,285,289),(RT[3],0,285,289)) for x in(3,14)]
notch=[mb(-1,NX,PY-8.7,min(PY+8.7,26.7),285,290.9)]; shell=[mb(XB,NX+NW,PY-9.9,27.9,286.,292.05-.1)]; slots=[mb(NX-1,NX+NW+1,y-1.75,y+1.75,PZ-.6,PZ+.6) for y in PP]+[mb(NX-1,NX+NW+1,PK_-.8,PK_+.8,PZ-.6,PZ+.6)]
ears=[mb(18.,25.2,*side(s,29.78,YO),z-2.9,z+2.9) for s in(1,-1) for z in BZ]; earh=[mc(1.15,(BX,s*28,z),(BX,s*33,z)) for s in(1,-1) for z in BZ]
boss=[mb(19.7,25.6,*side(s,25.9,29.72),z-2.9,z+2.9) for s in(1,-1) for z in BZ]; earr=[mb(19.,25.35,*side(s,29.73,YO+1),z-3.05,z+3.05) for s in(1,-1) for z in BZ]; bossh=[mc(1.05,(BX,s*25,z),(BX,s*33,z)) for s in(1,-1) for z in BZ]
vh=VT*Pos(0,0,-4); ve=VT*Pos(0,0,3); vt=lambda q:(q.position.X,q.position.Y,q.position.Z)
post=[mc(2.6,(XU+.6,-u,390+v),(-.32,-u,390+v)) for u,v in CORN]; posth=[mc(1.12,(XU-1,-u,390+v),(1,-u,390+v)) for u,v in CORN]+[mc(2.05,(XU-1,-u,390+v),(-4.84,-u,390+v)) for u,v in CORN]
cellroom=[mc(9.42,(28.,s*9.85,B0+3.),(28.,s*9.85,B1-3.)) for s in(1,-1)]
# the knee motor's can swings past the wall's foot, 0.34 away at 60 degrees: a hollow 0.7 deep there, the wall as thick as before (1.15) because it steps inwards into the free room under the cells
hollow=[m3.Manifold.hull_points(np.array([(x,y,z) for y,z in((-7.5,284),(7.5,284),(-7.5,291.),(7.5,291.)) for x in(-1,XB+.7)]+[(x,y,z) for y,z in((-8.6,284),(8.6,284),(-8.6,291.6),(8.6,291.6)) for x in(-1,XB)]))]; shell.append(mb(XB,XB+1.95,-10.,10.,286.,291.8))
rework("case_back",pads+shell+ears+post,notch+slots+railh+tabh+earh+posth+hollow+hump); FE=[(18.6,40.1),(20.,39.65),(22.,38.9),(24.,38.1),(26.,37.1),(28.,36.),(29.6,35.)]            # front edge of the pack's top, y and x
def dip(s):                                       # finger dips: the top edge slopes away in front of both latch arms, so that a fingertip reaches them
    w=lambda y,x,k:[(x+.6,s*y,430.95-2.6*k),(x-2.4*k,s*y,431.6),(x+.6,s*y,431.6)]
    return m3.Manifold.batch_boolean([m3.Manifold.hull_points(np.array(w(*FE[i],.05 if i==0 else 1.)+w(*FE[i+1],.05 if i==len(FE)-2 else 1.),float)) for i in range(len(FE)-1)],m3.OpType.Add)
rework("case_front",boss,[dip(1),dip(-1)]+cellroom+earr+bossh+hump+[mc(3.1,vt(vh),vt(ve))])
if STAGE>1: bf.fit(K.P)
json.dump(ROPES,open(os.path.expanduser("~/v2/battery/ropes.json"),"w")); K.done()
import sizes; sizes.check("battery")
