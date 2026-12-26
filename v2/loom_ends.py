"""The motors' leads as flat copper ribbons: the rings round both trunnions, the lugs, clamp bars, covers and screws at both ends, and the two terminal blocks on the right side frame.
The drives' owner draws the blocks on the drives (v2/motorlugs.py). Switched off (RIBBON=1 switches on) until blocks, frame and loom go in together. The ring's middle line comes from v2/loom_ring.py.
An end is drawn flat, in its own place: X along the ribbon's tail, Y across it, Z out of the block's face; the clamp's near edge is x 0. Drawn, not built; sizes assumed."""
from kit import *
import loom_ring as G
LAYER,PITCH,WIDE,N=.09,.098,7.6,18; HALF=.5*N*PITCH      # one layer is one bought part: rolled copper 0.018 between films. Drawn 0.09 thick so that layers do not touch; the pitch is the real thickness
LUG=.4; GRIP=2.2; FOIL=.108; STACK=N*PITCH/3; UP=.66; SK=.035                         # copper lug, its six bare foils welded on it, and the height each phase has for both and a film between
def frame(o,x,z): return Location(Plane(origin=o,x_dir=x,z_dir=z))
u=lambda a:(cos(radians(a)),0.,sin(radians(a)))
NOSE=3.4                                                   # radius of the block's nose at the knee's upper end: the inmost layer is bent round it once, at assembly
def knee_frame():
    """the ring ends at 105 degrees and runs to the rear; the block's nose turns it up"""
    m=G.middle("knee")[0]; e=m[-1]; a=degrees(atan2(*(m[-1]-m[-2])[::-1]))%360; r=NOSE+HALF; c=e+r*np.array([sin(radians(a)),-cos(radians(a))]); return dict(mid=m,end=e,head=a,c=c,r=r,face=(c[0]-NOSE,-31.2,c[1]))
def ankle_frame():
    """the ring runs up and to the rear on to a sloping block, without a tight bend"""
    m=G.middle("ankle")[0]; e=m[-1]; a=degrees(atan2(*(m[-1]-m[-2])[::-1]))%360; n=np.array([sin(radians(a)),-cos(radians(a))]); return dict(mid=m,end=e,head=a,n=n,face=(e[0]+HALF*n[0],-20.4,e[1]+HALF*n[1]))
KF,AF=knee_frame(),ankle_frame()
# place, clamp length, screws (along, across), the strip of the tails (edge beside the screws, outer edge), notch of the clamp screw (along, across), side of the bar's hook
CK,CA=3.2,3.8
ENDS=dict(
 knee_drive=dict(at=frame((-36.92,-31.2,281.4),(0,0,-1),(-1,0,0)),clamp=5.6,screws=((2.2,-1.8),(6.8,-1.8),(12.4,-1.8)),tails=(.55,3.3),notch=(-3.2,2.6),hook=(-3.95,-3.05,-2.35),group="kbody"),
 ankle_drive=dict(at=frame((10.02,-20.4,201.6),(0,0,1),(1,0,0)),clamp=5.8,screws=((3.0,3.0),(7.6,3.0),(13.2,3.0)),tails=(.6,-2.9),notch=(-2.2,3.0),hook=(-4.05,-3.25,-2.85),group="abody"),
 knee_frame=dict(at=frame((KF["face"][0],-31.2,KF["face"][2]+CK),(0,0,1),(-1,0,0)),clamp=CK,screws=((2.5,1.8),(6.95,1.8),(11.68,1.8)),tails=(-.55,-3.3),notch=(-1.6,-2.6),hook=(3.95,3.05,-2.0),group="shank"),
 ankle_frame=dict(at=frame(tuple(np.array(AF["face"])+CA*np.array(u(AF["head"]))),u(AF["head"]),(-AF["n"][0],0,-AF["n"][1])),clamp=CA,screws=((2.5,5.3),(6.95,5.3),(11.68,5.3)),tails=(2.9,.45),notch=(-1.8,-2.6),hook=(4.0,3.1,-1.6),group="shank"))
def way(j):
    """middle line of the whole ribbon, drive to frame, in leg coordinates (x,z): what is held at the drive, the ring, what is held at the frame; and the lengths where the clamps begin and end"""
    arc=lambda cx,cz,r,a,b,n=16:np.array([(cx+r*cos(radians(t)),cz+r*sin(radians(t))) for t in np.linspace(a,b,n)])
    if j=="knee": m=KF["mid"]; A=[np.array([(-36.92-HALF,281.4),(-36.92-HALF,287.)]),arc(-32.9,287.,4.02+HALF,180,82.2)[1:-1]]; B=[arc(*KF["c"],KF["r"],KF["head"]+90,180)[1:],np.array([(KF["face"][0]-HALF,KF["face"][2]+CK)])]
    else: m=AF["mid"]; A=[np.array([(10.03+HALF,201.6),(10.03+HALF,195.8)]),arc(6.4,195.8,3.63+HALF,0,-90)[1:],arc(-4,186.8,5.35-HALF,90,145)[:-1]]; B=[AF["end"][None]+CA*np.array([[cos(radians(AF["head"])),sin(radians(AF["head"]))]])]
    return np.vstack([*A,m,*B])
def layer(j,i):
    """layer i of 18, counted from the block outwards: vertices, normals, faces, volume; cut to its own length, notched where the clamp's screws pass"""
    P=way(j); y0=-31.2 if j=="knee" else -20.4; a,b=ENDS[j+"_drive"],ENDS[j+"_frame"]; s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; L_=s[-1]; cut=[]
    for e,at in((a,-a["notch"][0]),(b,L_+b["notch"][0])): cut.append((at-1.2,at+1.2,3.8-2.3))
    S=np.unique(np.r_[s,[q+d for c in cut for q in c[:2] for d in(0,.01)]]); Q=np.stack([np.interp(S,s,P[:,k]) for k in(0,1)],1); T=np.gradient(Q,S,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; M=np.stack([-T[:,1],T[:,0]],1); o=(i-(N-1)/2)*PITCH; C=Q+M*o; m=len(S)
    out=np.full(m,3.8)
    for lo,hi,w in cut: out[(S>lo+.005)&(S<hi+.005)]=w
    V=[];Nn=[];F=[];k0=0; ring=[(C+M*LAYER/2,-out),(C+M*LAYER/2,np.full(m,3.8)),(C-M*LAYER/2,np.full(m,3.8)),(C-M*LAYER/2,-out)]; X=[np.stack([q[:,0],y0+w,q[:,1]],1) for q,w in ring]; n3=np.stack([M[:,0],0*S,M[:,1]],1); yy=np.tile((0.,1.,0.),(m,1))
    for (p,q),n in(((0,1),n3),((1,2),yy),((2,3),-n3),((3,0),-yy)):
        j_=np.arange(m-1); V+=[X[p],X[q]]; Nn+=[n,n]; F.append(np.concatenate([np.stack([j_,j_+1,m+j_+1],1),np.stack([j_,m+j_+1,m+j_],1)])+k0); k0+=2*m
    for e,sg in((0,-1),(m-1,1)): V.append(np.array([x[e] for x in X])); Nn.append(np.tile((T[e,0]*sg,0,T[e,1]*sg),(4,1))); f=np.array([(0,1,2),(0,2,3)]); F.append((f if sg<0 else f[:,::-1])+k0); k0+=4
    V,Nn,F=np.concatenate(V),np.concatenate(Nn),np.concatenate(F); vol=(np.cross(V[F[:,0]],V[F[:,1]])*V[F[:,2]]).sum()/6
    if vol<0: F=F[:,::-1]; vol=-vol
    return V,Nn,F,vol
def bx(x0,x1,y0,y1,z0,z1): return Pos((x0+x1)/2,(y0+y1)/2,(z0+z1)/2)*Box(abs(x1-x0),abs(y1-y0),abs(z1-z0))
def strip(e,k):
    """across: the strip of phase k (0 lies on the block and goes to the farthest screw). Each lower strip is .45 narrower beside the screws, so that the steps of those above pass it"""
    a,b=e["tails"]; s=1 if b>a else -1; return a+s*.45*(2-k),b,s
# Every lug's arm is at least .4 wider on one side than every wrong gap; the middle lug at the frame fits no gap at the drive, so a ribbon laid end for end is refused too
POST=3.05; TIP=2.7                                           # walls on the block, taller than a screw's tip stands below its lug: a lug that does not fit strikes before its screw can catch
CODE=dict(knee_drive=((1.0,1.9),(1.45,1.45),(1.9,1.0)),knee_frame=((1.9,1.0),(.95,2.3),(1.4,1.4)),ankle_drive=((1.0,1.9),(1.45,1.45),(1.9,1.0)),ankle_frame=((1.9,1.0),(.95,2.3),(1.4,1.4)))
def posts(e,grow=0.):
    """walls between the strips and the screws. The gap opposite each screw is as wide as its own lug's arm and lies differently to it: (towards the clamp, away from it)"""
    q=ENDS[e]; t0,t1=q["tails"]; d=1 if t1>t0 else -1; v=(t0-d*(.65+grow),t0-d*(.05-min(grow,.04))); S=q["screws"]; W_=[S[0][0]-CODE[e][0][0]-1.1]; out=[]
    for (x,_),(a,b) in zip(S,CODE[e]): W_+=[x-a,x+b]
    W_.append(S[-1][0]+CODE[e][2][1]+.6)
    for a,b in zip(W_[::2],W_[1::2]):
        if b>.5: out.append(bx(max(a,.12)-grow,b+grow,*sorted(v),-.0,POST+grow))
    return out
def lug(e,k):
    """copper sheet 0.4: a strip under the foils, a step down to the terminal's face, a ring for the screw. Only this end is stiff, 6 mm at most, so that the row follows the ring when a new ribbon is drawn through; from the clamp to it the bare foils stay soft. The walls (posts) let each lie on its own screw only: v2/loom_wrong.py tries it"""
    q=e; e=ENDS[e]; x,y=e["screws"][2-k]; a,b,s=strip(e,k); z=k*UP+SK+.01; r=1.85; n,m=CODE[q][2-k]; n-=.08; m-=.08; t=1.85
    b_=bx(max(.3,x-n-GRIP),x+m,a,b,z,z+LUG); b_+=Pos(x,y,0)*cyl(r,LUG)+bx(x-min(n,1.4),x+min(m,1.4),y,a+s*LUG,0,LUG)+bx(x-n,x+m,y+s*1.15,a+s*LUG,0,LUG)+bx(x-t,x+t,y,y-s*2.15,0,LUG)      # ring, arm, and a square foot on the far side: turned over, it would have to stand where the walls are
    if k: b_+=bx(x-n,x+m,a,a+s*LUG,0,z+LUG)
    b_=b_&bx(.3,40,-20,20,-9,9)
    for w in posts(q,.07): b_-=w
    return b_-Pos(x,y,0)*cyl(.86,3,-1)
def weld(e,k):
    """along the row: where the lug's strip begins, and where its arm begins"""
    x,_=ENDS[e]["screws"][2-k]; n=CODE[e][2-k][0]-.08; return max(.3,x-n-GRIP),x-n
def foils(e,k): x0,_=weld(e,k); x=ENDS[e]["screws"][2-k][0]; a,b,s=strip(ENDS[e],k); z=k*UP+SK+.01+LUG; return bx(max(.05,x0-.25),x+.9,a+s*.2,b-s*.2,z,z+FOIL)
def tail(e,k):
    """the six layers in their own film, 2.75 to 1.85 wide, on from the clamp to the weld: no bare copper lies over another phase"""
    x0,_=weld(e,k); a,b,s=strip(ENDS[e],k); z=k*UP+SK+.01; return bx(.02,x0-.3,a,b,z,z+.568) if x0>1 else None
def sleeve(e,k):
    """polyimide film .035 wound round the weld and 1 mm of the tail; open only where its own arm leaves it"""
    x0,x1=weld(e,k); a,b,s=strip(ENDS[e],k); z=k*UP; w0=max(.03,x0-1.3); return bx(w0,x1-.1,a-s*SK,b+s*SK,z,z+.65)-bx(w0-1,x1+1,a-s*.005,b+s*.005,z+SK,z+.65-SK)
def lugscrew():
    """M2, its neck turned to 1.5: once through the lug's threaded hole it cannot fall out"""
    return screw(2,.5+LUG+TIP)-(tube(1.6,.75,1.35,-1.36))
def bar(e):
    """clamp bar: presses the three stacks on the block, hooks round its inner side into a groove, held by one M1.6; its front edge is round, so that it presses the ribbon round the nose while it is tightened"""
    q=e; e=ENDS[e]; c=e["clamp"]; h0,h1,hz=e["hook"]; s=1 if h1>h0 else -1; z=2*HALF+.03; nx,ny=e["notch"]
    b=bx(-c+.1,-.15,h0-s*.6,-h0,z,z+1.9); b+=bx(-c+1,-.15,h0-s*.6,h0,hz-.75,z+.5)+bx(-c+1,-.15,h0-s*.4,h1,hz-.75,hz)
    b=b-Pos(nx,ny,z)*(cyl(.9,6,-3)+cyl(1.65,3,.9)); b+=Pos(nx,ny,0)*(cyl(1.1,z+.2,.25)-cyl(.86,9,-2)); tx,ty=TAP[q]; return b-bx(-c-1,1,ty-1.8,ty+1.8,2.99,9)-Pos(tx,ty,0)*cyl(.62,3,2.0)
TAP=dict(knee_drive=(-1.5,-1.2),ankle_drive=(-1.5,-.5),knee_frame=(-1.6,1.2),ankle_frame=(-1.9,1.2))      # the cover's screw in the clamp bar (along, across)
HOOK=dict(knee_drive=(.3,2.6),ankle_drive=(-2.4,.3),knee_frame=(-1.45,-.3),ankle_frame=(.3,3.1))               # across: where the cover's hook grips the block's end
def cover(e):
    """glass filled nylon: walls between the three lugs down to the block, against chips and tools; hooks round the block's end, one M1.6 draws it to the clamp bar. Not tight: sweat can creep under it"""
    q=e; e=ENDS[e]; S=e["screws"]; X=S[-1][0]+2.05; t0,t1=e["tails"]; d=1 if t1>t0 else -1; far=min(d*b for a,b in S)*d-d*2.25; low,high=2.2,3.15; w=.45; g0,g1=HOOK[q]; tx,ty=TAP[q]
    b=bx(.1,X+w,far-d*w,t0+d*.0,.05,high+w)+bx(.1,X+w,t0-d*w,t1+d*(.12+w),.05,low+w); b=b-bx(-1,X,far,t0-d*0,-1,high)-bx(-1,X,t0-d*w*2,t1+d*.12,-1,low)
    for (p,r),(p1,r1) in zip(S,S[1:]): b+=bx((p+p1)/2-.17,(p+p1)/2+.17,far-d*.1,t0-d*.42,.05,high+.1)
    b+=bx(.1,.6,ty-1.7,ty+1.7,low,3.69)+bx(tx-1.5,.6,ty-1.7,ty+1.7,3.02,3.69)
    if q=="knee_frame": b=b-bx(X-.75,X+3,-9,-1.0,-1,9)+bx(X-1.2,X-.75,t1-.57,-1.0,.65,low+w)
    b+=bx(X+.03,X+w,g0,g1,-1.4,1.)+bx(X-.42,X+w,g0,g1,-1.4,-.85)
    for w_ in posts(q,.12): b=b-w_
    for x,y in S: b=b-Pos(x,y,0)*cyl(2.05,3.1)
    b=b-Pos(tx,ty,0)*(cyl(.9,9,0)+turned([(0,2.7),(.8,2.7),(1.62,3.5),(1.62,5),(0,5)]))
    if q=="ankle_frame": b=e["at"].inverse()*extrude(Plane.XY*make_face(Polyline((-30,-24.4),(-37,-24.4),(-40,-23.8),(-44,-21.2),(-48.5,-17.1),(-60,-8),(-60,0),(-30,0),close=True)),300)&b      # the frame's rear wall stands close: nothing beyond this line (x, |y|)
    return max(b.solids(),key=lambda w_:w_.volume)
def knee_block():
    """glass filled PEEK, screwed to the land on the right side frame with two M2 from inside"""
    e=ENDS["knee_frame"]; X=e["screws"][-1][0]+2.; c=e["clamp"]; D=4.6
    b=bx(-c,X,-4.,3.85,-D,0)+Pos(-c,-.075,-NOSE)*Rot(90,0,0)*Pos(0,0,-3.925)*cyl(NOSE,7.85); b=b-bx(-c-9,.05,2.95,9,-2.85,-1.95)-bx(-c-9,.05,3.85,9,-20,9)-bx(-9,40,3.85,3.86,9,10)
    L_=e["at"].inverse(); b+=L_*(Pos(-41.9,-36.87,330.4)*box(8.6,3.02,12,.8,at=(0,0,-6)))+L_*(Pos(-36.6,-35.7,333.6)*Box(4.4,3.,6.))
    b=b.cut(*[Pos(x,y,0)*box(3.74,3.74,3,.4,at=(0,0,-2.64)) for x,y in e["screws"]],*[Pos(x,y,-1.3)*Rot(-90,0,0)*cyl(1.3,9)+Pos(x,y,-4.1)*cyl(1.05,4) for x,y in e["screws"]],Pos(*e["notch"],0)*cyl(1.27,3.5,-3.45))
    b=b-bx(X-1.35,X+1,-9,-1.6,-D-1,1)                                                    # the calf's bridge passes there
    b=b-bx(X-.5,X+1,HOOK["knee_frame"][0]-.15,HOOK["knee_frame"][1]+.15,-1.5,-.7)
    for w in posts("knee_frame"): b+=w
    return (e["at"]*b).cut(*[Location(Plane(origin=(-42,-35.3,z),x_dir=(1,0,0),z_dir=(0,1,0)))*(cyl(1.05,9,-6)+turned([(0,-1.05),(1.05,-1.05),(2.1,.0),(2.1,3),(0,3)])) for z in(327,333)])
def ankle_block():
    """the same for the ankle: hangs on the boss of the frame with two M2 from behind, its sloping face in line with the ribbon"""
    e=ENDS["ankle_frame"]; c=e["clamp"]; X=e["screws"][-1][0]+1.95; L_=e["at"]; q=lambda x,z:(lambda t:(t[0],t[2]))(tuple((L_*Pos(x,0,z)).position)); D=2.7
    f=q(0,-D); g=q(1,-D); t=(200.4-f[1])/(g[1]-f[1]); mid=(f[0]+t*(g[0]-f[0]),200.4)
    pts=[q(-c,0),q(X,0),q(X,-D+1.2),q(X-1.2,-D),mid,(-38.08,200.4),(-38.08,194.7),(-34.6,194.7),q(-c,-3.3)]
    b=extrude(Plane.XZ*make_face(Polyline(*pts,close=True)),7.4); b=Pos(0,-16.55-b.bounding_box().max.Y,0)*b                       # |y| 16.55 to 23.95
    b+=L_*(bx(.1,X,3.7,7.2,-D,0)-bx(X-1.2,X+1,0,9,-D-1,-D+1.2))
    b=b.cut(*[L_*Pos(x,y,0)*box(3.54,3.54,3,.4,at=(0,0,-2.64)) for x,y in e["screws"]],*[L_*Pos(x,y,0)*(Pos(0,0,-1.3)*Rot(-90,0,0)*cyl(1.3,9)+cyl(1.05,5,-6)) for x,y in e["screws"]],L_*Pos(*e["notch"],0)*cyl(1.27,3.5,-3.45),L_*bx(-c-9,.05,3.0,9,-2.45,-1.55),L_*bx(-c-9,.05,3.88,9,-20,9))
    b=b-L_*bx(X-1.6,X+1,-9,-2.6,-D-1,1)                                                   # the calf shell passes there
    b=b-L_*bx(X-.45,X+1,HOOK["ankle_frame"][0]-.15,HOOK["ankle_frame"][1]+.15,-1.5,-.7)
    for w in posts("ankle_frame"): b+=L_*w
    return b.cut(*[Location(Plane(origin=(-39.9,-y,197.8),x_dir=(0,0,1),z_dir=(-1,0,0)))*(cyl(1.05,9,-6)+turned([(0,-1.08),(1.08,-1.08),(2.0,-.12),(2.0,9),(0,9)])) for y in(19.,22.8)])
def pieces():
    """(id, name, material, group, solid in leg coordinates) of everything but the 36 layers"""
    out=[]; nm=dict(knee_drive="knee, at the drive",ankle_drive="ankle, at the drive",knee_frame="knee, at the frame",ankle_frame="ankle, at the frame")
    for e,q in ENDS.items():
        g,at=q["group"],q["at"]
        for k in range(3):
            w="nearest the axis,middle,outermost".split(",")[k]; out+=[(f"{e}_lug_{k+1}",f"Lug of the phase {w}, {nm[e]}","copper_bar",g,at*lug(e,k)),(f"{e}_foils_{k+1}",f"Six bare foils welded on the lug, phase {w}, {nm[e]}","copper_wire",g,at*foils(e,k))]
            out.append((f"{e}_sleeve_{k+1}",f"Film sleeve round the weld, phase {w}, {nm[e]}","kapton",g,at*sleeve(e,k))); q_=tail(e,k); q_ and out.append((f"{e}_tail_{k+1}",f"Tail of the ribbon in its film, phase {w}, {nm[e]}","kapton",g,at*q_))
        out+=[(f"{e}_bar",f"Clamp bar of the ribbon, {nm[e]}","al_black",g,at*bar(e)),(f"{e}_cover",f"Cover of the lugs, {nm[e]}","plastic_black",g,at*cover(e)),(f"{e}_cover_screw","Flat screw M1.6, cover to clamp bar","steel_black",g,at*Pos(*TAP[e],3.69)*screw(1.6,1.6,"flat")),(f"{e}_bar_screw","Cap screw M1.6 x 5, clamp bar","steel_black",g,at*Pos(*q["notch"],2*HALF+.93)*screw(1.6,5.))]
        out+=[(f"{e}_lug_screw_{i+1}","Cap screw M2 with a turned neck, captive in the lug","steel_black",g,at*Pos(x,y,LUG+.5)*lugscrew()) for i,(x,y) in enumerate(q["screws"])]+[(f"{e}_lock_{i+1}","Wedge locking washer M2","steel",g,at*Pos(x,y,LUG+.01)*tube(1.9,1.06,.48)) for i,(x,y) in enumerate(q["screws"])]
    for e,f in(("knee_frame",knee_block),("ankle_frame",ankle_block)):
        q=ENDS[e]; out+=[(e+"_block",f"Terminal block of the motor's ribbon, {nm[e]}","plastic_black","shank",f()),(e+"_insert","Insert M1.6, clamp bar","brass","shank",q["at"]*Pos(*q["notch"],0)*tube(1.25,.62,3.4,-3.4))]
        a=3.7 if e[0]=="k" else 3.5
        for i,(x,y) in enumerate(q["screws"]): t=(box(a,a,2.6,.4,at=(0,0,-2.6))+Pos(0,0,-1.3)*Rot(-90,0,0)*cyl(1.25,4.4))-Pos(0,0,-1.3)*Rot(-90,0,0)*cyl(.95,9,2.)-cyl(.8,9,-5); out.append((f"{e}_terminal_{i+1}","Terminal M2 with a solder cup","brass","shank",q["at"]*Pos(x,y,-.02)*t))
    out+=[(f"knee_frame_block_screw_{i+1}","Flat screw M2 x 5, block to frame","steel_black","shank",Location(Plane(origin=(-42,-35.3,z),x_dir=(1,0,0),z_dir=(0,1,0)))*screw(2,5.,"flat")) for i,z in enumerate((327,333))]
    out+=[(f"ankle_frame_block_screw_{i+1}","Flat screw M2 x 5, block to frame","steel_black","shank",Location(Plane(origin=(-39.9,-y,197.8),x_dir=(0,0,1),z_dir=(-1,0,0)))*screw(2,5.,"flat")) for i,y in enumerate((19.,22.8))]
    return out
if __name__=="__main__":
    import pickle
    o=[]
    for i,n,m,g,b in pieces():
        k=len(b.solids()); (k==1 and b.is_valid) or print("NOT ONE SOUND SOLID",i,k,b.is_valid); V,Nn,F=mesh(b,.02,.3); o.append((i,n,m,g,V,F,b.volume))
    for j in("knee","ankle"):
        for i in range(N): V,Nn,F,v=layer(j,i); o.append((f"{j}_ribbon_{i+1}",f"Ribbon layer {i+1}, {j}","kapton","ring_"+j,V.astype("f4"),F.astype("i4"),v))
    pickle.dump(o,open(sys.argv[1],"wb")); print(len(o),"pieces,",sum(len(q[5]) for q in o),"triangles")
