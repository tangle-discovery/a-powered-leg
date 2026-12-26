# The laminate, inner socket, liner, laces and pads are closed meshes (class Skin), not exact solids.
"""The socket: laminated carbon frame with one window, flexible inner socket, liner, air valve, one dial-and-lace closure under a cover, lamination anchor, rotation adapter, load cell, pyramid clamp.
Azimuth t in degrees: 0 front (+x), 90 outside (+y), -90 inside (-y), 180 back: a LEFT leg since 24 December, afternoon (the release lever sits on +y and belongs outside). Every size is chosen here (assumed), nothing is a published figure."""
if __name__!="__main__":                                          # this file has the name of Python's own socket module and hides it from every script started in this folder: hand the real one over
    import importlib.util as _u,sys as _s,sysconfig as _c,os as _o
    _p=_u.spec_from_file_location("socket",_o.path.join(_c.get_paths()["stdlib"],"socket.py")); _m=_u.module_from_spec(_p); _s.modules["socket"]=_m; _p.loader.exec_module(_m)
else:
  from kit import *
  from scipy.interpolate import make_interp_spline, PchipInterpolator
  import manifold3d as m3
  import kit; memo=getattr(kit,"MEMO",lambda k,f:f())
  if "silicone_dark" not in kit.MATS: kit.MATS.append("silicone_dark")      # defined in renders/materials.json
  K=Kit("socket"); LEFT=[]; Q={}
  def add(id,name,mat,shape,at=None,why=""):
      if isinstance(shape,(list,tuple,ShapeList)): shape=Compound(children=list(shape)) if len(shape)>1 else shape[0]
      assert id not in Q,id; Q[id]=dict(name=name,mat=mat,s=shape,at=[Location()] if at is None else [at] if isinstance(at,Location) else list(at),why=why,m=None)
  def closed(id):
      """the piece as a closed mesh, with the very triangles it will be drawn with"""
      q=Q[id]
      if q["m"] is None:
          if isinstance(q["s"],Skin): q["m"]=q["s"].m
          else: z=q["s"].bounding_box().diagonal; q["m"]=weld(*[_mesh(q["s"],min(.12,max(.02,z/900)),.22 if z>12 else .35)[k] for k in(0,2)])
      return q["m"]
  M4=lambda loc:np.array(mat34(loc)).reshape(3,4)
  def inv(T): R=T[:,:3].T; return np.c_[R,-R@T[:,3]]
  def less(id,*others):
      """take the room of other pieces out of this one, wherever it and they stand: what is moulded, bonded or cut to fit its neighbour gets the neighbour's own surface"""
      m=closed(id); C=[]
      for T in map(M4,Q[id]["at"]):
          B=np.array(m.transform(T).bounding_box())
          for o in others:
              for L_ in ([M4(q) for q in Q[o]["at"]] if isinstance(o,str) else [np.eye(3,4)]):
                  c=(closed(o) if isinstance(o,str) else man(o)).transform(L_); b=np.array(c.bounding_box())
                  if (b[:3]<B[3:]).all() and (b[3:]>B[:3]).all(): C.append(c.transform(inv(T)))
      if C:
          m=m-m3.Manifold.batch_boolean(C,m3.OpType.Add); D=m.decompose(); D=[d for d in D if d.volume()>max(.02,1e-4*m.volume())]; m=m3.Manifold.batch_boolean(D,m3.OpType.Add) if len(D)>1 else D[0]; len(D)>1 and print("  in pieces:",id,[round(d.volume(),1) for d in D]); Q[id].update(m=m,s=Skin(m))
  def flush():
      for i,q in Q.items():
          try: K.add(i,q["name"],q["mat"],q["s"],at=q["at"],group="thigh",why=q["why"])
          except Exception as e: LEFT.append(i); print("left out",i,repr(e)[:160],flush=True)
  tick=lambda n:print(f"{n} {time.time()-K.t:.1f}s",flush=True)
  def weld(V,F):
      for d in(4,3,2):
          W,i=np.unique(np.round(V,d),axis=0,return_inverse=True); f=i.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
          try: q=m3.Mesh(W.astype("f4"),f.astype("u4")); q.merge(); m=m3.Manifold(q)
          except Exception: continue
          if m.status()==m3.Error.NoError and m.volume()>0: return m
      raise ValueError("open mesh")
  # ------------------------------------------------ skins: one smooth surface through rows of points, closed round, flat caps at the ends. Made as a closed mesh, because cutting windows into a doubly curved shell takes the exact kernel minutes and this no time
  _mesh=getattr(kit,"_mesh0",kit.mesh); kit._mesh0=_mesh
  class Skin:
      """a closed mesh that behaves like a solid for the tool box: - + & with skins or build123d solids"""
      def __init__(s,m): s.m=m
      def __sub__(s,o): return Skin(s.m-man(o))
      def __add__(s,o): return Skin(s.m+man(o))
      def __and__(s,o): return Skin(s.m^man(o))
      def bounding_box(s): b=s.m.bounding_box(); return type("B",(),dict(diagonal=float(np.linalg.norm(np.array(b[3:])-np.array(b[:3])))))
      def solids(s): return [s]
      volume=property(lambda s:s.m.volume()); is_valid=property(lambda s:s.m.status()==m3.Error.NoError and s.m.volume()>0)
      def arrays(s,crease=38):
          q=s.m.to_mesh(); V=np.array(q.vert_properties)[:,:3].astype(float); F=np.array(q.tri_verts).astype(int); fn=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); un=fn/np.maximum(np.linalg.norm(fn,axis=1,keepdims=True),1e-12)
          c=F.reshape(-1); f=np.repeat(np.arange(len(F)),3); o=np.argsort(c,kind="stable"); cs=c[o]; st=np.searchsorted(cs,np.arange(len(V))); dg=np.bincount(c,minlength=len(V)); N=np.zeros((len(c),3))
          for k in range(min(int(dg.max()),40)):                   # every corner takes the mean of the faces round it that are not across an edge
              ok=np.where(k<dg[c])[0]; g=f[o[st[c[ok]]+k]]; w=(un[g]*un[f[ok]]).sum(1)>cos(radians(crease)); N[ok]+=fn[g]*w[:,None]
          N/=np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1e-12); _,a,inv=np.unique(np.column_stack([c,np.round(N*50)]).astype(int),axis=0,return_index=True,return_inverse=True); return V[c[a]].astype("f4"),N[a].astype("f4"),inv.reshape(-1,3).astype("i4")
  def man(o):
      if isinstance(o,Skin): return o.m
      if isinstance(o,(list,tuple)): return m3.Manifold.batch_boolean([man(q) for q in o],m3.OpType.Add)
      V,_,F=_mesh(o,.03,.15); return weld(V,F)
  kit.mesh=lambda s,tol,ang:s.arrays() if isinstance(s,Skin) else _mesh(s,tol,ang)
  def _fine(R,k):
      """closed cubic through the rows of R, k points for one"""
      n=len(R); return make_interp_spline(np.arange(n+7)-3,R[np.arange(-3,n+4)%n],3)(np.arange(n*k)/k) if k>1 else R
  def skin(R,loop=False,up=3,vp=3):
      R=np.array(R,float); R=_fine(R.swapaxes(0,1),up).swapaxes(0,1)
      if loop: R=_fine(R,vp)
      elif vp>1: s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(R,axis=0),axis=2).mean(1))]; R=make_interp_spline(s,R,3)(np.interp(np.arange((len(s)-1)*vp+1)/vp,np.arange(len(s)),s))
      nv,nu=R.shape[:2]; V=R.reshape(-1,3); a,b=np.meshgrid(np.arange(nv if loop else nv-1),np.arange(nu),indexing="ij"); a,b=a.ravel(),b.ravel(); c,d=(a+1)%nv,(b+1)%nu; F=np.vstack([np.column_stack([a*nu+b,a*nu+d,c*nu+d]),np.column_stack([a*nu+b,c*nu+d,c*nu+b])])
      if not loop: k=np.arange(nu); n=len(V); V=np.vstack([V,R[0].mean(0),R[-1].mean(0)]); F=np.vstack([F,np.column_stack([(k+1)%nu,k,k*0+n]),np.column_stack([(nv-1)*nu+k,(nv-1)*nu+(k+1)%nu,k*0+n+1])])
      x=np.einsum("ij,ij->",V[F[:,0]],np.cross(V[F[:,1]],V[F[:,2]])); F=F if x>0 else F[:,::-1]; m=m3.Manifold(m3.Mesh(V.astype("f4"),F.astype("u4"))); assert m.status()==m3.Error.NoError,m.status(); return Skin(m)
  def rpoly(pts,r,n=5):
      """closed outline through pts with rounded corners"""
      o=[]; m=len(pts); r=r if isinstance(r,(list,tuple)) else [r]*m
      for i in range(m):
          p,a,b=np.array(pts[i],float),np.array(pts[i-1],float),np.array(pts[(i+1)%m],float); u=(a-p)/np.linalg.norm(a-p); v=(b-p)/np.linalg.norm(b-p); h=acos(max(-1,min(1,u@v)))/2; q=r[i]/tan(h); c=p+(u+v)/np.linalg.norm(u+v)*r[i]/sin(h); A=p+u*q-c; B=p+v*q-c; w=acos(max(-1,min(1,A@B/(r[i]**2))))
          o+=[c+(A*sin((1-k/(n-1))*w)+B*sin(k/(n-1)*w))/sin(w) for k in range(n)]
      return np.array(o)
  def even(P,n):
      P=np.vstack([P,P[:1]]); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; return np.column_stack([np.interp(np.linspace(0,s[-1],n,endpoint=False),s,P[:,k]) for k in range(P.shape[1])])
  # ------------------------------------------------ the form: polar radius at azimuth and height, normal, brim
  SZ=[604,607,612,624,640,700,760,820,850]; _c=PchipInterpolator(SZ,[0,0,.3,1,2,4,4,2,0]); _a=PchipInterpolator(SZ,[31,36,41,50,58,71,78,84,87]); _b=PchipInterpolator(SZ,[31,36,40,48,54,65,71.5,77,80])
  def S(t,z):
      t=np.asarray(t,float); z=np.asarray(z,float); a,b=_a(z),_b(z); r=(np.abs(np.cos(t)/a)**2.25+np.abs(np.sin(t)/b)**2.25)**(-1/2.25); w=np.clip((z-640)/140,0,1); w=w*w*(3-2*w)
      g=lambda c,s:np.exp(-(((-t-c+pi)%(2*pi)-pi)/s)**2); r=r*(1+w*(-.055*g(2.45,.55)+.03*g(1.0,.5)-.03*g(-1.7,.6)+.02*g(-.75,.5)+.015*g(-2.5,.5))); return np.stack([_c(z)+r*np.cos(t),r*np.sin(t),z*np.ones_like(t)],-1)
  def Nn(t,z): e=1e-3; n=np.cross(S(t+e,z)-S(t-e,z),S(t,z+e*50)-S(t,z-e*50)); return n/np.linalg.norm(n,axis=-1,keepdims=True)
  def P(t,z,off=0.): return S(t,z)-Nn(t,z)*off                      # off: mm inwards from the outer face of the carbon
  NU=40; T=np.linspace(0,2*pi,NU,endpoint=False)
  def brim(t): t=-np.asarray(t,float); return 800+17*np.cos(t+1.45)+7*np.cos(2*(t+1.2))-3*np.cos(3*t+.6)
  def surf(tdeg,z,off=0.):
      """a place on the skin: +Z outwards along the normal, +Y up the socket"""
      t=radians(tdeg); n=Nn(t,z); y=np.array([0,0,1.])-n*n[2]; return Location(Plane(origin=tuple(P(t,z,off)),x_dir=tuple(np.cross(y,n)),z_dir=tuple(n)))
  def flat(R,z,s): c=R.mean(0); Q=c+(R-c)*s; Q[:,2]=z; return Q
  U=lambda z0,top,n,off:[P(T,z0+(top-z0)*u,off) for u in np.linspace(0,1,n)]
  def dome(off,zj,z): R=P(T,zj*np.ones(NU),off); d=zj-z; return [flat(R,z+d*(1-sin(f)),cos(f)**.75) for f in np.radians([80,68,55,42,28,14])]
  def cup(o1,o2,top,zj,z0,th,n=12):
      """a cup between two offsets with a round lip: floor at z0, th thick there"""
      m=(o1+o2)/2; r=(o2-o1)/2; tp=top(T)-r; lip=[P(T,tp+r*sin(f),m-r*cos(f)) for f in np.radians([35,65,90,115,145])]; return skin(dome(o1,zj,z0)+U(zj,tp,n,o1)+lip+(dome(o2,zj,z0+th)+U(zj,tp,n,o2))[::-1])
  def sleeve(o1,o2,bot,top,n=12):
      """an open sleeve between two offsets, round at both ends"""
      m=(o1+o2)/2; r=(o2-o1)/2; lo=bot(T)+r; hi=top(T)-r; f=np.radians([45,90,135]); return skin(U(lo,hi,n,o1)+[P(T,hi+r*sin(q),m-r*cos(q)) for q in f]+U(hi,lo,n,o2)+[P(T,lo-r*sin(q),m+r*cos(q)) for q in f],True)
  def outline(tc,zc,ht,hz,e=2.6,n=64,tilt=0.,egg=0.):
      """window outline on the skin: list of (t,z)"""
      o=[]
      for a in np.linspace(0,2*pi,n,endpoint=False): u=copysign(abs(cos(a))**(2/e),cos(a)); v=copysign(abs(sin(a))**(2/e),sin(a)); u*=1+egg*v; o.append((radians(tc+ht*u+tilt*v),zc+hz*v))
      return np.array(o)
  def cutter(o,tc,far=60,near=-14):
      """prism through the outline, square to the socket at azimuth tc"""
      t=radians(tc); d=np.array([cos(t),sin(t),0]); q=S(o[:,0],o[:,1]); m=q.mean(0); q=q-np.outer((q-m)@d,d)+d*near; return extrude(Face(Wire(Spline(*[tuple(p) for p in q],periodic=True))),far,dir=tuple(d))
  def rimband(o,prof,n=72):
      """a bead round a window; profile in (away from the opening, off the skin)"""
      o=even(o*np.array([70,1]),n)/np.array([70,1]); q=S(o[:,0],o[:,1]); N=Nn(o[:,0],o[:,1]); tg=np.roll(q,-1,0)-np.roll(q,1,0); tg/=np.linalg.norm(tg,axis=1,keepdims=True); M=np.cross(tg,N); M*=np.sign(((q-q.mean(0))*M).sum(1).mean()); return skin([q+M*a+N*b for a,b in prof],True,2,2)
  # ================================================================ laminate, flexible socket, liner
  WIN=dict(out=dict(o=outline(64,738,31,45,egg=.10,tilt=3),tc=64)); ZB=brim(T); FOUR=[(x,y) for x in(-15,15) for y in(-15,15)]
  def frame():
      lo=[flat(P(T,604.*np.ones(NU)),604,.96)]+[P(T,z*np.ones(NU)) for z in(605.2,607,610,614,620,628)]; B=[(-14,0),(-9.5,.15),(-7,.8),(-5.2,1.9)]+[(-3+3*sin(f),-.2+3*cos(f)) for f in np.radians([-20,15,50,90,130,160])]+[(-5,-3.2),(-9,-3.2),(-14,-3.2)]; M=U(628,ZB-14,12,0)[1:-1]; I=U(628,ZB-14,12,3.2)[1:-1][::-1]
      R=lo+M+[P(T,ZB+h,-o) for h,o in B]+I+[P(T,z*np.ones(NU),3.2) for z in(628,620,614)]; e=R[-1]; return skin(R+[flat(e,e[:,2].mean()-3.2,.93),flat(e,607.6,.84),flat(e,607.2,.74)])
  def inner():
      """3 mm skin, 10 above the carbon, rolled out over it at R7"""
      c=(3.,.65); arc=lambda r,A:[(c[0]+r*sin(f),c[1]+r*cos(f)) for f in np.radians(A)]; tip=5.5; a=-12.
      B=[(-10,-3.35),(-4,-3.35),(0,-3.35)]+arc(4,[180,150,120,90,60,30,5])+[(c[0]+tip*sin(radians(a))-1.5*cos(q)*0+1.5*sin(q)*-1*1.,c[1]+tip*cos(radians(a))-1.5*cos(q)) for q in np.radians([20,60,100,140,170])]+arc(7,[5,30,60,90,120,150,180])+[(0,-6.35),(-4,-6.35),(-10,-6.35)]
      return skin(dome(3.35,650,627)+U(650,ZB-10,12,3.35)[:-1]+[P(T,ZB+h,-o) for h,o in B]+(dome(6.35,650,630)+U(650,ZB-10,12,6.35)[:-1])[::-1])
  VT,VZ=-5.,651.; VP=surf(VT,VZ)
  def cut_frame():
      f=frame()
      for w in WIN.values(): f=f-cutter(w["o"],w["tc"])
      return f-VP*cyl(10.6,30,-12)-[Pos(x,y,600)*Cylinder(3.3,20) for x,y in FOUR]-cyl(6.2,10,602)
  f=memo("frame4",cut_frame); tick("frame")
  add("frame","Laminated carbon frame","carbon",f,why="carries the body weight; the windows let it flex and breathe")
  q=memo("inner4",lambda:inner()-VP*cyl(10.6,40,-25)-VP*cyl(15.,12,-18.4)); tick("inner")
  add("inner_socket","Flexible inner socket","silicone_dark",q,why="soft wall against the limb, holds the vacuum")
  add("liner_gel","Liner, gel body","silicone",cup(7.55,11.,lambda t:brim(t)+24,686,662,5)); tick("gel"); add("liner_textile","Liner, knitted cover","fabric",sleeve(6.45,7.5,lambda t:0*t+712,lambda t:brim(t)+25))
  tick("skins")
  # ================================================================ clamp collar on the knee's pyramid. The whole stack from here to the socket is 54 across
  def ngon(af,h,z=0): return Pos(0,0,z)*extrude(RegularPolygon(af/sqrt(3),6),h)
  TILT=degrees(atan2(3.1,19.2)); SET=[Rot(0,0,a)*Pos(9.96+14*cos(radians(TILT)),0,569-14*sin(radians(TILT)))*Rot(0,90+TILT,0) for a in(0,90,180,270)]; EAR=Rot(0,0,-45)
  def collar():
      c=turned([(0,562),(26.4,562),(27,562.6),(27,588.2),(26.4,588.8),(0,588.8)])+cyl(17,9,553.5)
      c=c+EAR*(Pos(25,.4,577.6)*box(14,17.6,11.2,2.2)); c=c-extrude(RectangleRounded(24,24,3),24.5).moved(Pos(0,0,552.5))-cyl(17,20,577)-turned([(0,588),(17,588),(17.9,589),(0,589)])-Pos(0,0,541.5)*Sphere(20.25)
      c=c-EAR*(Pos(26,0,571)*Box(22,1.8,40)+Pos(20.5,0,571)*Rot(0,90,0)*Cylinder(1.6,20))-EAR*(Pos(26,0,583.2)*Rot(90,0,0)*(cyl(3.2,15,0)+cyl(2.6,15,-15)+cyl(5.4,26,7.6)))      # clearance on the head's side of the slit, thread on the other
      for q in SET: c=c-q*(cyl(3.6,30,-20)+cyl(5.6,12,.15)+turned([(0,-.9),(4,-.9),(5.1,.2),(0,.2)]))
      return c-Pos(0,0,562)*Rot(0,0,90)*Pos(22,0,-1)*cyl(1,2)
  add("collar","Pyramid clamp collar","al_black",collar(),why="grips the knee's pyramid; four set screws tilt and lock the leg under the socket")
  def setscrew():
      p=[(0,0),(3.4,0),(4,-.6)]; z=-.9
      while z>-12.3: p+=[(4,z),(3.35,z-.62),(4,z-1.24)]; z-=1.25
      return turned(p+[(4,-13.0),(2.6,-14),(1.6,-13.1),(0,-12.6)])-ngon(4,6,-5.5)
  add("set_screw","Set screw M8 x 14, cup point","steel",setscrew(),SET,why="four, at 90 degrees, square to the pyramid's faces")
  add("set_paint","Paint line across set screw and collar","paint_orange",Pos(4.05,0,.0)*box(3.3,1.1,.29,.4)-(cyl(4,3,-3)+tube(5.6,5.1,3.15,-3)+turned([(4,-3),(5.2,-3),(5.2,.15),(5.05,.15),(4,-.9)])),SET,why="when the line is broken, the screw has turned; looked at every week with the cuff rolled up")
  add("pinch_bolt","Pinch bolt M6 x 18","steel_black",screw(6,18),EAR*Pos(26,-8.6,583.2)*Rot(90,0,0)); add("pinch_washer","Washer under the pinch bolt","steel_black",tube(5.2,3.1,.9),EAR*Pos(26,-7.65,583.2)*Rot(90,0,0))
  # ================================================================ load cell between collar and rotation adapter
  SR=[Rot(0,0,22.5+45*i)*Pos(23.6,0,590) for i in range(8)]
  def cell():
      c=chamf(cyl(27,7.9,590),.5)-cyl(20.7,20,585)+cyl(12.6,7.3,589.5)+cyl(16.92,12.7,577)
      for a in(0,90): c=c+Rot(0,0,a)*(Pos(15.5,0,593.2)*box(14,12,3.6)+Pos(-15.5,0,593.2)*box(14,12,3.6))      # 12 wide and hard stainless: 7 wide in 7075 gave way at 0.4 of the test push (making/recount/9.py)
      c=c-cyl(4.5,40,570)-tube(18,15.8,1.3,582.95)
      c=c-Pos(0,0,592.4)*Rot(0,0,45)*Rot(0,90,0)*Pos(0,0,3)*cyl(1.5,13)            # the cable leaves inwards, between two beams, into the middle bore; potted
      for q in SR: c=c-q*(cyl(1.65,20,-5)+cyl(2.95,3.2,-.1))
      return c
  add("load_cell","Load cell, four-beam spider","steel",cell(),why="weighs the leg and feels its twist"); add("cell_screw","Cap screw M3 x 10","steel_black",screw(3,10),[q*Pos(0,0,3.1)*Rot(180,0,0) for q in SR])
  gauge=box(4.6,3.4,.12)+[Pos(x,0,.12)*box(.35,2.4,.06) for x in(-1.2,-.6,0,.6,1.2)]+[Pos(1.9,y,.12)*box(.7,.8,.08) for y in(-.9,.9)]
  add("strain_gauge","Strain gauge on its film","kapton",gauge,[Rot(0,0,a)*Pos(16.6,0,596.8) for a in(0,90,180,270)]+[Rot(0,0,a)*Pos(16.6,0,593.2)*Rot(180,0,0) for a in(0,90,180,270)])
  add("cell_board","Load cell ring board","pcb",tube(20.6,17.05,1,590.9)); add("cell_chip","Bridge amplifier","chip",soft(box(2.8,3,.9),.15),[Rot(0,0,a)*Pos(18.8,0,591.9) for a in(45,135,225,315)]); add("cell_cap","Capacitor 0603","ceramic",box(1.6,.8,.7),[Rot(0,0,a+s_)*Pos(18.8,0,591.9) for a in(45,135,225,315) for s_ in(-14,14,20)])
  add("cell_lid","Load cell lid","al_black",tube(20.6,17.2,.6,590.1),why="keeps sweat off the board; bonded in with silicone"); add("cell_oring","O-ring on the spigot","rubber",oring(32.8,1.2),Pos(0,0,583.6))
  # ================================================================ rotation adapter with its scale
  def adapter():
      a=chamf(cyl(27,6,598),.6)-[Pos(x,y,598)*Rot(180,0,0)*(cyl(3.3,20,-15)+turned([(0,.1),(5.2,.1),(5.2,-.3),(3.2,-2.4),(0,-2.4)])) for x,y in FOUR]-cyl(5.2,30,585)-cyl(9,3,597)
      return a-[Rot(0,0,5*i)*Pos(27,0,598.7+(1.2 if i%3 else 0))*box(.9,.35,3.9-(1.2 if i%3 else 0)) for i in range(-6,7)]-[q*Pos(0,0,2)*cyl(1.4,11.7) for q in SR]
  add("rot_adapter","Rotation adapter","al_black",engrave(adapter(),"KN-0305",1.5,on_axis((-27,0,601),(-1,0,0),(0,-1,0)),.5),why="turns the foot in or out; read on the engraved scale"); add("anchor_screw","Countersunk screw M6 x 16","steel_black",screw(6,16,"flat"),at=[Pos(x,y,598)*Rot(180,0,0) for x,y in FOUR])
  add("scale_mark","Pointer of the scale","brass",chamf(Pos(26.1,0,594.2)*box(2.,1.2,3.7),.2)); add("center_bush","Centre bush","bronze",tube(5.15,3.2,11.8,598.4))
  # ================================================================ cuff over the neck: a knitted sleeve with three soft folds, round on the collar, on the socket's outline above
  def cuff(z0=557.,z1=622.):
      top=P(T,np.full(NU,z1),-.8); f=np.arctan2(top[:,1],top[:,0]); u=np.column_stack([np.cos(f),np.sin(f)]); rt=np.hypot(top[:,0],top[:,1]); sm=lambda x:(lambda q:q*q*(3-2*q))(np.clip(x,0,1)); back=sm((-np.cos(f)-.2)/.5)      # behind it stays on the collar up to 603: at 120 degrees that side comes down to the calf shell
      from scipy.interpolate import PchipInterpolator as Pc
      hollow=Pc([z0,580,600,z1],[0,2.2,7.7,7.7+1.])                               # half width 28.3, 30.5, 36, then the socket's skin: a soft hollow curve
      FOLD=((566,1.,.4,1.5),(577,.8,2.6,-1.),(592,.5,4.6,2.))                          # height, depth, where it is deepest, how far off level: three unequal folds that run out round the neck
      def ring_(z,o):
          g=sm((z-600)/(z1-600)); front=28.3+float(hollow(z)); front=front*(1-g)+rt*g; w=sm((z-603)/(z1-603)); r=front*(1-back)+(27.75*(1-w)+rt*w)*back
          for h,d_,at,sl in FOLD: r=r+d_*np.exp(-((z-h-sl*np.sin(f-at))/2.6)**2)*(.25+.75*np.cos((f-at)/2)**2)*(1-back)
          if z>=606: q=P(T,np.full(NU,z),-.7); r=np.maximum(r,np.hypot(q[:,0],q[:,1])+.6)
          deg=np.degrees(f); lug=sm((deg+92)/14)*sm((-8-deg)/14)*sm((z-567)/9)*sm((600-z)/10); r=r+np.maximum(35.1-r,0)*lug      # stretched over the lugs and the bolt of the collar's clamp, which stand 34.2 out
          hem=.6*max(1-float(sm((z-z0-4.2)/1.2)),float(sm((z-z1+5.4)/1.2))) if o>0 else 0.      # hems 5 high, doubled
          return np.column_stack([u*(r+o+hem)[:,None],np.full(NU,z)])
      zs=np.linspace(z0+.7,z1-.7,40); c=skin([ring_(z,.6) for z in zs]+[ring_(z1-.7,.3)+[0,0,.6]]+[ring_(z,-.6) for z in zs[::-1]]+[ring_(z0+.7,.3)-[0,0,.6]],True,vp=2)
      return c
  add("cuff","Knitted sleeve over the neck","fabric",cuff(),why="keeps cloth, rain and fingers away from the set screws and the load cell; pushed up by hand"); tick("cuff")
  # ================================================================ lamination anchor inside the foot of the socket
  def anchor():
      a=chamf(cyl(30,3.6,607.3),.5)
      for k in range(4):
          t=radians(45+90*k); zz=np.linspace(617,639,6); rad=lambda o:[(float(np.hypot(*p[:2])),float(p[2])) for p in P(np.full(6,t),zz,o)]; o=[(26,607.4),(31.5,608.2),(36,611.2)]+rad(3.35); i=[(26,610.9),(30.5,611.5),(34,614.)]+rad(5.7)
          f=make_face(Polyline(*o,*i[::-1],close=True)); a=a+Rot(0,0,45+90*k)*Pos(0,7,0)*extrude(Plane.XZ*f,14)
      a=a+[Pos(x,y,607.6)*chamf(cyl(5.2,9.6),.6) for x,y in FOUR]      # four posts, tapped blind: the screws bite 7 deep and no resin gets in
      a=a-[Pos(x,y,600)*cyl(2.6,15.4) for x,y in FOUR]-cyl(5.2,20,600)-[Rot(0,0,a_)*Pos(23,0,600)*cyl(3,20) for a_ in(0,90,180,270)]
      return engrave(engrave(a,"28 R",2.4,Pos(0,-11.,610.9),.3),"DRAWING ONLY",1.2,Pos(0,10.,610.9),.3)
  add("anchor","Lamination anchor plate with four arms","ti",memo("anchor3",anchor),why="spreads the load of the leg into the laminate"); tick("anchor")
  riv=turned([(0,.9),(1.4,.85),(2.6,.3),(2.7,0),(1.5,0),(1.5,-6.),(2.3,-6.),(2.2,-6.8),(0,-6.9)]); add("arm_rivet","Rivet through laminate and arm","steel_black",riv,[surf(45+90*k,z)*Pos(x,0,0) for k in range(4) for z,x in((624,3.5),(633,-3.5))])
  fill=turned([(0,611.2),(23,611.2),(27,612.6),(30,617),(32,623),(32.5,630.3),(24,628.9),(13,627.8),(0,627.7)]); add("distal_filler","Distal spacer, rigid foam","foam",Pos(.6,0,0)*fill-[Pos(x,y,605)*cyl(5.35,12.4) for x,y in FOUR])      # drilled where the four posts of the anchor stand
  # ================================================================ liner seals and end cap
  for k,z in enumerate((690,695,700,705)): add(f"seal_{k+1}",f"Liner seal ring {k+1}","rubber",sleeve(6.4,7.7,lambda t,z=z:0*t+z,lambda t,z=z:0*t+z+2.4,3))
  add("liner_cap","Liner end cap","al_milled",Pos(3,0,0)*(turned([(0,654),(5,654),(5.5,654.5),(5.5,657),(13,658.4),(15.4,660),(15.4,661.5),(14.8,662.2),(0,662.2)])-ngon(5,3,653.5)))
  # ================================================================ one-way air valve
  v=lambda id,name,mat,s,why="":add(id,name,mat,s,VP,why)
  v("valve_pad","Flat pad in the laminate","carbon",turned([(10.6,-3),(17.6,-3),(17.6,-.6),(16,.8),(10.6,.8)]))
  v("valve_body","Valve body, threaded","plastic_black",turned([(8.2,-13),(9.6,-13),(10.4,-12.4),(10.4,2.6),(8.2,2.6),(8.2,0),(1.35,0),(1.35,-1.1),(8.2,-1.1)])-[q*cyl(.8,4,-2) for q in ring(6,5.4)]-tube(8.75,8.1,.7,-6.45))
  def vring():
      r=turned([(10.55,.95),(11.7,.95),(11.7,1.8),(12.5,1.8),(12.5,5.2),(11.7,5.95),(7.2,5.95),(7.2,5.0),(8.3,5.0),(8.3,2.7),(10.55,2.7)]); return r-[q*Rot(0,0,45)*Box(1.0,1.0,14) for q in ring(36,12.75,3)]
  v("valve_ring","Knurled valve ring","plastic_black",vring(),"a hand unscrews it to pull the limb in"); v("valve_oring","O-ring under the valve ring","rubber_orange",Pos(0,0,1.3)*oring(24.45,1.0),"seals the ring on the pad; the one orange line of the socket: here a hand goes")
  v("valve_washer","Sealing washer inside","rubber",tube(13.4,10.6,.9,-7.3)); v("valve_nut","Valve nut","nylon",chamf(ngon(25,3.6,-10.95),.3)-cyl(10.5,9,-13)); v("valve_seat","Valve seat","brass",turned([(1.2,-4.2),(8.1,-4.2),(8.1,-1.15),(6.9,-1.15),(6.9,-2.6),(2.6,-2.6),(2.2,-2.0),(1.2,-2.0)])-[q*cyl(.8,9,-8) for q in ring(6,4.7)])
  v("valve_membrane","Membrane","silicone",turned([(1.2,-1.95),(2.3,-1.95),(6.2,-2.5),(6.3,-2.1),(2.4,-1.3),(1.2,-1.3)])); v("valve_stem","Stem","steel_ground",turned([(0,-6.4),(2.6,-6.4),(2.6,-5.6),(1.1,-5.2),(1.1,1.4),(0,1.4)])); v("valve_spring","Return spring","steel",coil(3.4,.55,3.2,3.5)); v("valve_button","Release button","plastic_black",turned([(0,1.4),(2.2,1.4),(2.2,3.3),(7.9,3.3),(7.9,4.4),(6,4.4),(6,5.6),(5.3,6.4),(3,6.9),(0,7.)]))
  v("valve_filter","Sintered filter","bronze",tube(7.9,2.9,1.5,-5.75)); v("valve_clip","Retaining ring","steel_black",tube(8.65,6.6,.6,-6.4)-Pos(7.4,0,-6)*Box(4,3,3)); tick("valve")
  # ================================================================ the closure: one lace under one cover, one dial. Strip coordinates: u mm round the socket from the middle of the window, z mm up from it
  import shapely.geometry as sg
  def rope(pts,r,nu=10):
      """lace through (azimuth deg, z, off) points"""
      a=np.radians(pts[:,0]); q=P(a,pts[:,1],pts[:,2][:,None]); N=Nn(a,pts[:,1]); t=np.gradient(q,axis=0); t/=np.linalg.norm(t,axis=1,keepdims=True); N=N-(N*t).sum(1,keepdims=True)*t; N/=np.linalg.norm(N,axis=1,keepdims=True); B=np.cross(t,N); w=np.linspace(0,2*pi,nu,endpoint=False); return skin([q[i]+r*(np.outer(np.cos(w),N[i])+np.outer(np.sin(w),B[i])) for i in range(len(q))],False,1,1)
  def smooth(p,step=1.2):
      p=np.array(p,float); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]; o=PchipInterpolator(s,p); return o(np.linspace(0,s[-1],int(s[-1]/step)))
  TC,ZC=64.,738.; RR=float(np.hypot(*S(radians(TC),ZC)[:2])); A_=lambda u:TC+u/RR*57.296; ZD=-65.; w_=WIN["out"]["o"]; win=sg.Polygon([((degrees(t)-TC)/57.296*RR,z-ZC) for t,z in w_])
  spot_=lambda u,z,off=0.:surf(A_(u),ZC+z,off); DP=spot_(0,ZD)
  def lace_path():
      arc=lambda s_,z0:[(s_*(42+4.5*sin(f)),z0+4.5-4.5*cos(f),-1.7) for f in np.radians([20,45,90,135,160])]; row=lambda s_,z:[(s_*u,z,o) for u,o in((41,-1.7),(37,-.9),(33,.1),(24,.25),(12,.25),(0,.25),(-12,.25),(-24,.25),(-33,.1),(-37,-.9),(-41,-1.7))]
      sag=lambda u,z,h:(u,ZD+z,-(h+u*u/150)); a=[sag(6.65,-1,3.7),sag(6.7,4,3.7),sag(7.6,10,3.6),(10.5,ZD+15.5,-3.0),(17,-49.7,-2.0),(27,-44.5,-1.7),(36.5,-35.5,-1.7),(43.5,-25,-1.7),(45.4,-18.5,-1.7),(44.2,-14.6,-1.7)]
      a+=row(1,-13.5)+arc(-1,-13.5)+row(-1,-4.5)+arc(1,-4.5)+row(1,4.5)+arc(-1,4.5)+row(-1,13.5)
      a+=[(45.5,12.4,-1.7),(48.8,8.4,-1.7),(49.9,2,-1.7),(49.8,-12,-1.7),(48.2,-24,-1.7),(42.5,-36,-1.7),(33,-49,-1.7),(27,-57,-1.8),(22.5,ZD+.5,-2.0),(18.3,ZD-4.6,-2.4),sag(13.5,-6.4,3.1),sag(8,-6.65,3.7),sag(0,-6.65,3.7)]
      q=smooth(a); k=np.exp(-np.linspace(-2,2,5)**2); k/=k.sum(); r=q.copy()
      for i in range(2,len(q)-2): r[i]=(q[i-2:i+3]*k[:,None]).sum(0)
      return np.column_stack([A_(r[:,0]),ZC+r[:,1],r[:,2]])
  LP=lace_path(); add("lace","Lace, steel strands in nylon","braid_nylon",rope(LP,.62),why="pulls the pad onto the limb when the dial is turned; four crossings, 9 apart")
  sh=lambda o:LP+np.array([0,0,o]); groove=lambda r,O:Skin(m3.Manifold.batch_boolean([rope(sh(o),r,8).m for o in O],m3.OpType.Add))
  # the cover: a smooth collar round the window that runs out round the dial. Rows of points: from the window's edge up, over and down to the laminate
  outer=win.buffer(12,32).union(sg.Point(0,ZD).buffer(24,48)).convex_hull; inner_=win.buffer(.8,32)
  def loop(poly,n=120):
      o=[]; c=(0.,-6.)
      for a in np.linspace(0,2*pi,n,endpoint=False): x=poly.exterior.intersection(sg.LineString([c,(c[0]+200*cos(a),c[1]+200*sin(a))])); x=x if x.geom_type=="Point" else x.geoms[0]; o.append((x.x,x.y))
      return np.array(o)
  I0,O0=loop(inner_),loop(outer); mid=lambda k,o:(I0+(O0-I0)*k,o); H=3.6
  rows=[(I0,0.),(I0,-1.6),(I0,-H+.9),(loop(inner_.buffer(.25)),-H+.25),(loop(inner_.buffer(.9)),-H)]+[mid(k,-H) for k in(.2,.4,.6,.8)]+[(loop(outer.buffer(-1.6)),-H+.1),(loop(outer.buffer(-.6)),-H+.7),(loop(outer.buffer(-.1)),-H+1.6),(O0,-1.),(O0,0.)]+[mid(k,0.) for k in(.8,.6,.4,.2)]
  bez=skin([P(np.radians(A_(q[:,0])),ZC+q[:,1],o) for q,o in rows],True,1,1)
  CS_=[(16,51.4),(-16,51.4),(47.2,25),(-47.2,25),(13,ZD-16),(-13,ZD-16)]; CP=[spot_(u,z,-H+.15) for u,z in CS_]
  add("lace_cover","Cover of the closure","plastic_black",bez-[q*(cyl(1.4,9,-6)+turned([(0,.6),(2.5,.6),(2.5,-.1),(1.35,-1.25),(0,-1.25)])) for q in CP]-groove(.95,(0,.7,1.4,2.2)),why="keeps the lace off trousers and skin; it is seen only where it crosses the pad")
  add("cover_screw","Countersunk screw M2.5 x 6","steel_black",screw(2.5,6,"flat"),CP)
  pw=lambda k:outline(TC,ZC,17-k/RR*57.3,30-k,e=2.8,n=48); band=lambda a,b,k:sleeve(a,b,lambda t:0*t+ZC-36,lambda t:0*t+ZC+36,6)&cutter(pw(k),TC)
  add("pad","Pressure pad","carbon",band(.9,1.5,.6)+band(1.45,3.25,0),why="spreads the pull of the lace; hook tape holds it to the inner socket"); tick("closure")
  # ------------------------------------------------ the dial
  body_=turned([(0,-2.8),(15.5,-2.8),(15.5,4.6),(14.2,4.6),(14.2,7.2),(13.2,7.2),(13.2,2.4),(0,2.4)])-cyl(1.25,20,-9)
  flange_=sleeve(-1.2,.0,lambda t:0*t+ZC+ZD-22,lambda t:0*t+ZC+ZD+22,8)&(DP*cyl(17.4,20,-10))
  add("dial_base","Dial housing","plastic_black",(Skin(man(DP*body_))+flange_)-(DP*Pos(0,0,2.41)*cyl(13.19,3))-(DP*cyl(1.25,20,-9))-groove(.9,(0,)),why="stands in the cover; its flange is held under it")
  def dialcap():
      """clockwise pulls the lace in: a curved arrow on the right, its two heads point at the two words"""
      c=turned([(3.2,11.65),(10.2,11.65),(10.2,12.6),(9.6,13.1),(3.2,13.1)]); c=engrave(engrave(c,"TIGHTER",1.2,Pos(0,-7.2,13.1),.2),"LOOSER",1.2,Pos(0,7.2,13.1),.2); c=engrave(c,"KN-0317",1.,Pos(-6.6,0,13.1)*Rot(0,0,90),.15)
      p=lambda r,a:(r*cos(radians(a)),r*sin(radians(a))); A=np.linspace(-24,24,17); arc=make_face(Polyline(*[p(7.,a) for a in A],*[p(6.5,a) for a in A[::-1]],close=True)); hd=[make_face(Polyline(p(7.7,s*23),p(5.8,s*23),p(6.75,s*38),close=True)) for s in(1,-1)]
      return c-Pos(0,0,12.9)*extrude(arc,1)-[Pos(0,0,12.9)*extrude(h,1) for h in hd]
  D_=lambda id,name,mat,s,q=Pos(),why="":add(id,name,mat,s,DP*q,why)
  D_("dial_ratchet","Ratchet ring","nylon",tube(13.15,11.9,2.,5.05)-[q*Rot(0,0,38)*Pos(0,0,6)*Box(1.6,1.0,4) for q in ring(36,11.9)])
  D_("dial_spool","Lace spool","al_milled",turned([(1.65,2.45),(8.6,2.45),(8.6,2.85),(5.9,2.95),(5.9,4.45),(8.6,4.57),(8.6,4.95),(1.65,4.95)])-[q*cyl(1.,3,4) for q in ring(3,4.1)])
  D_("dial_pawl","Pawl spring","steel",tube(9.6,8.95,1.6,5.2)-Pos(9.2,0,6)*Box(5,4,4)+[Rot(0,0,a)*Pos(10.6,0,5.2)*box(2.4,1,1.6) for a in(60,180,300)])
  knob=turned([(1.65,5.),(8.9,5.),(8.9,7.5),(14.45,7.5),(14.45,4.75),(15.5,4.75),(16.1,5.3),(16.1,11.6),(14.9,12.9),(10.3,12.9),(10.3,11.6),(1.65,11.6)])
  D_("dial_knob","Dial knob, thirty grips","rubber",knob-[q*cyl(.95,12,4) for q in ring(30,16.55)]+[q*cyl(.93,1.2,4.1) for q in ring(3,4.1)],why="a hand turns it"); D_("dial_cap","Dial cap","al_black",dialcap()); D_("dial_screw","Button screw M3 x 12","steel_black",screw(3,11.6,"button"),Pos(0,0,11.7)); tick("dial")
  # ================================================================ pieces that are moulded, laid or cut to fit each other take each other's surface
  screwholes=[q*cyl(1.05,9,-6.5) for q in CP]
  less("anchor","arm_rivet"); less("frame","anchor","valve_pad","arm_rivet",*screwholes); less("inner_socket","frame","anchor","arm_rivet","cover_screw"); less("distal_filler","anchor","frame","inner_socket")
  less("dial_base","frame"); less("lace_cover","frame","dial_base",DP*cyl(15.4,20,-9),*[Skin(flange_.m.transform(M4(DP*Pos(0,0,-t)*DP.inverse()))) for t in(.25,.5,.8,1.2,1.7,2.2)]); less("liner_gel","liner_textile","seal_1","seal_2","seal_3","seal_4"); less("load_cell","scale_mark"); less("cuff","frame","arm_rivet"); less("pad","inner_socket"); tick("fitted")
  flush(); K.done(); print("left out:",LEFT or "nothing")
  import sizes; sizes.check("socket")
