"""python analysis/leg2/foot.py [--fe] [--boot] [-c OUT]     strength of foot, ankle block, shaft and helper spring for a 100 kg wearer.
Sizes are read from the solids (v2/foot.py and v2/ankle.py must be built). Hand sums take seconds; --fe adds one CalculiX solve of the two carbon blades on three meshes (the finest belongs on the farm); --boot tries the foot in a shoe (scan of one boot, outside only).
Floor of the load lines: z 0, as in the first drawing; the sole now stands at z -23, which makes the moments at clamp and ankle 2 to 4 % smaller than printed here.
LOADS, all SECOND HAND: ISO 10328 level P5 (user to 100 kg), never read in the standard itself. Opened: https://pmc.ncbi.nlm.nih.gov/articles/PMC9075626/ (a foot tested to P5: ultimate 4480 N at toe -20 and heel +15 degrees, 2240 N after 2 million steps of 50 to 1330 N) and https://pmc.ncbi.nlm.nih.gov/articles/PMC10443464/ (offsets and forces of conditions I and II). More: research/loads/loads.md. Stumble: The parent leg's road of the load is in the history of this repository.
Nothing has been built or tested. Strengths of carbon come from another maker's plies and an assumed lay-up, so its safety factors rank ideas, they do not release a part."""
import sys,os,re,json,subprocess,numpy as np
from math import *
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); FE="--fe" in sys.argv; out={}
def mesh(n,i=0):
    """points in leg coordinates and triangles of piece i of a kind"""
    m,k=n.split("/"); Z=np.load(f"{O}/{m}.npz"); p=[p for p in json.load(open(f"{R}/v2/out/{m}.json"))["parts"] if p["id"]==k][0]; t=np.array(p["T"]).reshape(-1,3,4)[i]; return Z[k+":v"]@t[:,:3].T+t[:,3],Z[k+":f"]
BRMAT=[p for p in json.load(open(f"{R}/v2/out/ankle.json"))["parts"] if p["id"]=="stop_bridge"][0]["mat"]; BRE,BRN=(114e3,"titanium") if BRMAT.startswith("ti") else (206e3,"hard steel (about 1300 at 45 HRC, assumed)") if BRMAT.startswith("steel") else (71e3,"aluminium")
def box(n,i=0): W=mesh(n,i)[0]; return np.r_[W.min(0),W.max(0)]
_e={}
def cut(names,x):
    """limits of a blade in the plane at station x: y0,y1,z0,z1, from the triangle edges that cross it"""
    B=[]
    for n in names:
        if n not in _e: W,F=mesh(n); E=np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]); _e[n]=W[E[:,0]],W[E[:,1]]
        p,q=_e[n]; k=(p[:,0]-x-1e-4)*(q[:,0]-x-1e-4)<0
        if k.any(): f=((x+1e-4-p[k,0])/(q[k,0]-p[k,0]))[:,None]; B.append((p[k]+f*(q[k]-p[k]))[:,1:])
    B=np.concatenate(B); return B[:,0].min(),B[:,0].max(),B[:,1].min(),B[:,1].max()
TOP=("foot/top_ply_long","foot/top_ply_cross"); FT=("foot/foot_ply_long","foot/foot_ply_cross")
def say(*a): print(*a,flush=True)
say(__doc__.split("\n")[1]+"\n"+__doc__.split("\n")[2]+"\n")
Z0=92.; ax=box("ankle/shaft"); rs=(ax[5]-ax[2])/2; ear=[box("ankle/needle_cup",i) for i in(0,1)]; yb=abs(np.mean([ear[0][1],ear[0][4]])); washers=[box("ankle/thrust_in",i) for i in(0,1)]
fw=[box("ankle/flange_washer",i) for i in range(4)]; bolts=[((b[0]+b[3])/2,(b[1]+b[4])/2) for b in fw]; blk=box("ankle/block"); pl=box("foot/clamp_plate"); XF=blk[3]; root=XF; SZ=62.                                                           # front edge of the block's flange: the blade bends round it, the bolts pull about it; height of the clamp face
# ---------------------------------------------------------------- loads in the foot's own axes: x forward, z up; force on the sole
L_=dict(
 toe_ultimate=(4025*sin(radians(-6.4)),4025*cos(radians(6.4)),129.,"ISO 10328 principal test II, ultimate upper level, P5: force line through 129 mm at the floor and 120 at the ankle"),
 toe_proof=(2013*sin(radians(-6.4)),2013*cos(radians(6.4)),129.,"the same, proof"),
 toe_walking=(1250*sin(radians(-6.4)),1250*cos(radians(6.4)),129.,"the same, cyclic, 3 million times"),
 stumble=(-295.,1960.,(153e3+295*Z0)/1960,"stumble of 100 kg: 1960 N down, 295 N back, 153 Nm at the ankle over the toe"))
def moment(c,z,x0=0.): fx,fz,x,_=L_[c]; return (fz*(x-x0)+fx*z)*1e-3      # Nm toes-up about (x0,z), force on the floor z=0
for c in L_: out[c]=dict(fx=round(L_[c][0]),fz=round(L_[c][1]),x=round(L_[c][2],1),ankle_Nm=round(moment(c,Z0))); say(f"{c:13s} floor force {L_[c][1]:5.0f} N up, {-L_[c][0]:4.0f} N backwards at x {L_[c][2]:5.1f}: {moment(c,Z0):4.0f} Nm at the ankle   [{L_[c][3]}]")
# ---------------------------------------------------------------- four M6: prying, one loose
AS=20.1; SP=970*AS; SU=1220*AS; Fv=8e3/(.13*6)                             # M6 class 12.9: proof and breaking load; preload at 8 Nm, threads greased with anti-seize paste, friction figure 0.13 (assumed)
SY=503.; tf=8.; b=19-12.6-3.; a=min(26-19,1.25*b)+3.; per=22.; dl=1-6.6/per               # flange 7075-T6: yield, thickness; bolt's near edge to the hub it hangs on; bolt's near edge to the flange edge; width that works with one bolt; share left beside the hole
def tension(c,off=()):
    """largest bolt pull: rigid flange turning about its front edge. A loose bolt leaves the pull to the others; sideways the pressure at the front edge moves over to balance them, by yp mm (the flange is 26 mm half wide). The sideways bending of condition II (86 Nm at ultimate) comes on top, on the bolts of one side"""
    fx,fz,x,_=L_[c]; M=fz*(x-XF)+fx*SZ; P=np.array([(XF-bx,by) for i,(bx,by) in enumerate(bolts) if i not in off]); T=M*P[:,0]/(P[:,0]**2).sum(); fr=86e3*fz/4000.; n=max(1,sum(1 for i,(bx,by) in enumerate(bolts) if i not in off and by==bolts[off[0] if off else 0][1])); return T.max()+fr/(n*(19+26)),M*1e-3,abs((T*P[:,1]).sum())/(T.sum()+fz)
def pry(T):
    """hook force at the flange edge, T-stub as in steel design: none while the flange is thicker than it needs to be without it"""
    need=4*T*b/(per*SY); al=min(1,max(0,(need/tf**2-1)/dl)); return T*dl*al/(1+dl*al)*b/a,sqrt(need)
say("\nFOUR M6 x 25, class 12.9, tightened to 8 Nm on greased threads (steel in titanium): preload %.1f kN each at friction figure 0.13, %.1f to %.1f between 0.16 and 0.11, %.1f if somebody forgets the paste (0.20); all friction figures assumed"%tuple(8/(k*6) for k in(.13,.16,.11,.2))); out["bolts"]={}
for c in("toe_ultimate","toe_proof","toe_walking","stumble"):
    r=[]
    for off,name in(((),"all four"),((0,),"one rear screw loose"),((2,),"one front screw loose")):
        T,M,yp=tension(c,off); Q,need=pry(T); S=T+Q; assert yp<26; r.append((name,round(T),round(Q),round(SP/S,1),round(SU/S,1),S<Fv)); out["bolts"][c+", "+name]=dict(pull=round(T),prying=round(Q),sf_proof=round(SP/S,2),sf_break=round(SU/S,2),stays_shut=bool(S<Fv),flange_needed_mm=round(need,1),pressure_moves_mm=round(yp,1))
    say(f"  {c:13s}"+"; ".join(f"{n}: {t} + prying {q} N, {p} to proof load, {u} to breaking{'' if k else ', face opens'}" for n,t,q,p,u,k in r))
STI=880.; LE=pl[5]-pl[2]-1.; Ath=.75*pi*6*min(LE,25-tf-1.6-8); say(f"  thread in the clamp plate of titanium Ti-6Al-4V (yield 880 MPa assumed): {min(LE,25-tf-1.6-8):.1f} mm engaged, strips at {Ath*.58*STI/1e3:.0f} kN by yield in shear: the screw breaks first at {SU/1e3:.0f} kN" if Ath*.58*STI>SU else f"  thread in the clamp plate of titanium Ti-6Al-4V (yield 880 MPa assumed): {min(LE,25-tf-1.6-8):.1f} mm engaged, strips at {Ath*.58*STI/1e3:.0f} kN by yield in shear, before the screw breaks at {SU/1e3:.0f} kN")
out["thread"]=dict(engaged=round(min(LE,25-tf-1.6-8),1),strip_kN=round(Ath*.58*STI/1e3,1),screw_kN=round(SU/1e3,1))
# ---------------------------------------------------------------- blades by hand
say("\nBLADES by hand: the top blade alone carries the toe (the foot blade helps, see the FE solve)")
y0,y1,z0,z1=cut(TOP,root+.5); w,t=y1-y0,z1-z0; W=w*t*t/6; out["top_root"]=dict(x=round(root+.5,1),width=round(w,1),thickness=round(t,2))
for c in("toe_ultimate","toe_proof","toe_walking","stumble"):
    M=moment(c,58,root); s=M*1e3/W; q=1.5*L_[c][1]/(w*t); out.setdefault("hand_top",{})[c]=round(s); say(f"  {c:13s} {M:4.0f} Nm at the clamp's front edge x {root:.0f} ({w:.0f} x {t:.1f}): {s:4.0f} MPa along the fibres; between plies {q:4.1f} MPa")
# strength of the laminate from its plies: 13 along, 12 at 45 degrees (both hands). Ply: Toray T700 with epoxy, elastic constants and strengths measured: https://www.mdpi.com/2077-1312/13/9/1737 (compression to ASTM D6641; a plate for a pressure hull, not our lay-up of the foot)
def laminate():
    E1,E2,G,n=128890.,10210.,5840.,.33; q=1-n*n*E2/E1; Q=np.array([E1/q,E2/q,n*E2/q,G]); a=13/25; b=1-a; t=Q[0]+Q[1]; A11=a*Q[0]+b*(t+2*Q[2]+4*G)/4; A22=a*Q[1]+b*(t+2*Q[2]+4*G)/4; A12=a*Q[2]+b*(t+2*Q[2]-4*G)/4; A66=a*G+b*(t-2*Q[2])/4; return A11-A12**2/A22,A22-A12**2/A11,A66,A12/A22,Q
EL=laminate(); XT,XC=2131.55,986.45; p0=(EL[4][0]-EL[3]*EL[4][2])/EL[0]          # stress of an outer ply along the foot for 1 MPa in the laminate, free to narrow sideways
SC,ST=XC/p0,XT/p0; out["laminate"]=dict(E_along=round(EL[0]),E_across=round(EL[1]),shear=round(EL[2]),nu=round(EL[3],2),ply_factor=round(p0,2),compression=round(SC),tension=round(ST))
say(f"  laminate from its plies: {EL[0]/1e3:.0f} GPa along, {EL[1]/1e3:.0f} across. The outer ply along the foot carries {p0:.2f} times the laminate's stress; it crushes at 986 MPa (measured on that ply in pure compression), so the laminate is good for {SC:.0f} MPa on the pressed side and {ST:.0f} on the pulled side. Bending usually bears more than pure compression: not counted. Between plies 60 MPa assumed")
CF=.6*SC                                                                   # carbon/epoxy with 0 and +-60 degree layers lived through 1 million pulls at 60 % of its strength (R 0.1; weaker lay-ups with 30 degrees did not at 70 %): https://pmc.ncbi.nlm.nih.gov/articles/PMC8709138/
hy0,hy1,hz0,hz1=cut(FT,-28); hs=box("foot/heel_spring"); A=pi*((hs[3]-hs[0])/2)**2; hF=4318.; say(f"HEEL STRIKE, principal test I, ultimate upper, P5: 4318 N down at x -48. Rubber of the heel spring {hs[3]-hs[0]:.0f} mm wide: {hF/A:.1f} MPa mean pressure; foot blade there {hy1-hy0:.0f} x {hz1-hz0:.1f}: {hF*20*6/((hy1-hy0)*(hz1-hz0)**2):.0f} MPa from the 20 mm between the pad and the ground force")
sh=hF*20*6/((hy1-hy0)*(hz1-hz0)**2); shw=sh*1380/4480; stw=out["hand_top"]["toe_walking"]; say(f"FATIGUE OF THE CARBON: allowed {CF:.0f} MPa for a million strides (60 % of the pressed side's {SC:.0f}, share from an opened test in tension, not on our laminate). Heel of the foot blade {shw:.0f} MPa at the cyclic load of 1380 N: {CF/shw:.1f} times below; once at the ultimate load {sh:.0f}: {SC/sh:.1f} below what the pressed side bears. Top blade at its root {stw} MPa at every ISO cycle: {CF/stw:.1f} below. Drop of strength beyond a million strides is not covered")
out["carbon"]=dict(allowed_1e6=CF,heel_cyclic=round(shw),heel_sf=round(CF/shw,1),top_cyclic=stw,top_sf=round(CF/stw,1))
out["heel"]=dict(rubber_MPa=round(hF/A,1),blade_MPa=round(hF*20*6/((hy1-hy0)*(hz1-hz0)**2)))
# ---------------------------------------------------------------- helper spring, front stop
EM,NU=206e3,.3
def disc(De,Di,t,h0,s):
    """Almen-Laszlo: force of one disc and the tension at its two lower edges"""
    d=De/Di; al=1/pi*((d-1)/d)**2/((d+1)/(d-1)-2/log(d)); k2=1/log(d)*6/pi*((d-1)/log(d)-1); k3=3/pi*(d-1)/log(d); K0=4*EM/(1-NU**2)*t*t/(al*De**2)
    F=K0*t*t*(s/t)*((h0/t-s/t)*(h0/t-s/(2*t))+1); s2=-K0*(s/t)*(k2*(h0/t-s/(2*t))-k3)*1.; s3=-K0*(s/t)/d*((k2-2*k3)*(h0/t-s/(2*t))-k3); return F,max(s2,s3)
FI,RC,EC,ENG=12.,18.2,5.,0.; arm=lambda a:RC*cos(radians(EC+a-FI)); wp=lambda a:RC*sin(radians(EC+a-FI))
DR=(2.,.85,20,1)                                                            # the drawn stack: 20 single discs 34 x 16.3 x 2, cone .85 (size assumed: no size table opened)
def spring(t,h0,n,p,a,eng=ENG,De=34.,Di=16.3,pre=.15,flat=0):
    """flat: that many discs have broken and lie flat; the rest share the travel"""
    s=(n*pre*h0+max(0,wp(a)-wp(eng))-flat*h0)/(n-flat)
    if s<=0: return 0.,0.,0.
    F,sg=disc(De,Di,t,h0,s); return F*p,F*p*arm(a)/1e3,sg
def life(lo,hi):
    """51CrV4, mean lines (half the bars broken) of two fits: bending bars; all bars together. Opened: https://www.mdpi.com/2075-4701/15/3/315 table 5"""
    sa=(hi-lo)/2; r=[]
    for i,k1,k2 in((25.09,7.046,1.008),(37.81,11.26,6.537)): r.append(10**(i-k1*log10(sa)-k2*log10(hi/sa)))
    return r
STEPS=2000*365.                                                             # strides of this leg a year; active amputees take 3000 to 4200 steps a day with both feet: https://pmc.ncbi.nlm.nih.gov/articles/PMC4627943/ (opened by the owner of the ankle sums)
MIX=((9.5,.75,"level"),(13.,.15,"slopes, rough ground, people who bend further"),(16.,.08,"stairs and steep ramps"),(17.6,.0195,"kneeling, sitting down, standing up"),(20.,.0005,"against the stop"))      # ASSUMED shares of a carpenter's day; angles of level walk, stairs and sitting down from the ankle sums. No opened source counts them
def mix_life(f):
    """damage of the day's mix added up (Miner): strides until half of plain bars break, by both fits"""
    lo=f(ENG)[2]; N=[life(lo,f(x)[2]) for x,_,_ in MIX]; return sorted(1/sum(w/n[i] for (_,w,_),n in zip(MIX,N)) for i in(0,1))
BUSY=10700/2*365                                                            # the busiest twentieth of 95 leg users: 10,700 steps a day, both feet: https://pmc.ncbi.nlm.nih.gov/articles/PMC13554556/
say(f"\nHELPER SPRING, engaged from {ENG:.0f} degrees to the stop at 20 toes-up. A day's strides, shares assumed: "+"; ".join(f"{w*100:g} % to {x:g} ({t})" for x,w,t in MIX)); out["spring"]={}
for name,De,t,h0,n,p,pre in(("20 discs, 34 wide, 2 thick (drawn)",34.,2.,.85,20,1,.15),("21 discs, 31.5 wide, 2 thick (before)",31.5,2.,.75,21,1,.15),("24 discs, 31.5 wide, 1.75 thick",31.5,1.75,.7,24,1,.2)):
    f=lambda x,k=0:spring(t,h0,n,p,x,pre=pre,flat=k,De=De); A_=(ENG,5.,9.5,13.,16.,20.); v=[f(x) for x in A_]; N=mix_life(f); y=[q/10/STEPS for q in N]; yb_=[q/10/BUSY for q in N]
    out["spring"][name]=dict(angle=A_,torque=[round(q[1],1) for q in v],force=[round(q[0]) for q in v],tension=[round(q[2]) for q in v],mean_life_million=[round(q/1e6,1) for q in N],years_2000_strides=[round(q,1) for q in y],years_busy=[round(q,1) for q in yb_])
    say(f"  {name}: "+"; ".join(f"{x:+.1f} deg {q[1]:.0f} Nm {q[2]:.0f} MPa" for x,q in zip(A_,v))); say(f"     half of plain bars broken after {N[0]/1e6:.1f} to {N[1]/1e6:.1f} million such strides. A tenth of that is the planned life: {y[0]:.1f} to {y[1]:.1f} years at 2000 strides a day, {yb_[0]:.1f} to {yb_[1]:.1f} at 5350")
say("  the fits are for bars of the disc steel 51CrV4, not for discs. The makers' fatigue diagram for discs stands on hosts we may not open: this life is an estimate until it or a test replaces it")
f=lambda x,k=0:spring(*DR,x,flat=k); D0=(1-.15)*DR[1]; dg=D0/(arm(ENG)*pi/180); e=[(x,f(x)[1],f(x,1)[1]) for x in(5.,9.5,13.)]; out["broken_disc"]=dict(lower_mm=round(D0,2),degrees=round(dg,1),torque={str(x):[round(a),round(b)] for x,a,b in e})
say(f"  ONE DISC BROKEN (taken as gone flat): the stack is {D0:.2f} mm shorter, so it starts {dg:.1f} degrees later; "+", ".join(f"{b:.0f} instead of {a:.0f} Nm at {x:g}" for x,a,b in e)+". The wearer feels the first support come later and a click; he does not fall: the motor makes up the rest, and the stop comes from the sleeve, not from the discs")
# the same curve as data for the walker and the ankle sums
MU,RPIN,GU=.1,6.,.03                                                        # assumed: greased bronze on hard steel; pin radius; share lost between discs, sleeve and washer
def stop_k():
    """stop by hand, N/mm: sleeve pressed, bridge bent between its screws, pin and shaft bent; Nm per degree at the lever at 20 degrees"""
    br=box("ankle/stop_bridge"); h=10.; k1=206e3*75/52; k2=lambda E:48*E*(17*h**3/12)/(br[4]-br[1])**3; k3=48*206e3*(pi*12**4/64)/20.8**3; k4=48*206e3*(pi*15**4/64)/(2*yb)**3; k0,k=[1/(1/k1+1/k2(E)+1/k3+1/k4) for E in(114e3,BRE)]; nm=lambda q:q*arm(20.)**2/1e3*pi/180      # k0: as the walker was taught, bridge still titanium, no bar
    b=json.load(open(R+"/analysis/leg2/bar_fe.json"))["cases"]["toe_walking"][-1]; kb=2*b["put_on_half_N"]/b["bar_middle_moves"]; q=1/(1/k+1/kb); return k0,nm(k0),q,nm(q)        # the last two with the cross bar bending in its windows, as solved
ks_,kt,ksb,ktb=stop_k(); AN=np.arange(-20,20.01,1.); row=[(lambda F,T,_:(T,T*(1+GU)+MU*F*RPIN/1e3,T*(1-GU)-MU*F*RPIN/1e3))(*spring(*DR,x)) if x>=ENG else (0.,0.,0.) for x in AN]
json.dump(dict(made_by="analysis/leg2/foot.py",sign="angle: toes-up positive, degrees; torque: Nm, pushes the toes down",state="computed, not built or tested",discs="20 single 34 x 16.3 x 2, cone 0.85 (assumed size)",engages_at=ENG,preload_torque=round(row[int(20+ENG)][0],1),angle=AN.tolist(),torque_no_friction=[round(q[0],1) for q in row],torque_toes_going_up=[round(q[1],1) for q in row],torque_toes_going_down=[round(q[2],1) for q in row],
  friction="assumed: 0.1 between shoe and pin, 3 % in the stack",below_engagement="no torque; at the engagement angle the torque steps from 0 to the preload",stop_toes_up=dict(angle=20.,stiffness_Nm_per_degree=round(kt),stiffness_N_per_mm=round(ks_),lever_mm=round(arm(20.),1),with_cross_bar=dict(stiffness_Nm_per_degree=round(ktb),stiffness_N_per_mm=round(ksb)),note="added to the spring beyond 20 degrees; hand sum of sleeve, bridge, pin and shaft. The first two are what the walker was taught with: bridge in titanium, no cross bar. with_cross_bar is what is drawn: bridge in steel, and how far the cross bar gives in its windows (bar_fe.py, mesh 3.0). Frames and block taken as rigid, so the real stop is softer"),stop_toes_down=dict(angle=-20.,stiffness_Nm_per_degree=None,note="a ring inside the ankle drive; its owner has the stiffness")),open(R+"/analysis/leg2/helper-spring.json","w"),indent=1)
say(f"  written: analysis/leg2/helper-spring.json; stop {kt:.0f} Nm per degree by hand, {ktb:.0f} with the cross bar")
sl=box("ankle/spring_sleeve"); Ast=pi*((16.3/2-.17)**2-6.3**2)
Fsp,Tsp,_=spring(*DR,20.); say("\nFRONT STOP at 20 degrees: end of the hard sleeve on the hard washer, %.0f mm2"%Ast); out["stop"]={}
for c in("stumble","toe_proof","toe_ultimate"):
    M=moment(c,Z0); Fs=max(0,(M-Tsp)*1e3/arm(20.)); tot=Fs+Fsp; p=Fs/Ast; out["stop"][c]=dict(stop_N=round(Fs),bridge_N=round(tot),pressure=round(p),sf_yield_1500=round(1500/p,1) if p else None); say(f"  {c:13s} dead motor: {M:3.0f} Nm, spring holds {Tsp:.0f}, stop holds the rest: {Fs/1e3:5.1f} kN on the stop = {p:4.0f} MPa ({1500/p if p else 99:.1f} to yield of steel at 50 HRC, 1500 MPa assumed); bridge, pin and shaft see {tot/1e3:.1f} kN")
br=box("ankle/stop_bridge"); W_br=17*11.**2/6; say(f"  bridge, hand sum at the middle, 17 wide beside its hole and notch, 11 high, the push spread by the washer: "+"; ".join(f"{c} {out['stop'][c]['bridge_N']/2*(br[4]-8.)/W_br:.0f} MPa" for c in out["stop"])+f". 7075 aluminium yields at 503, titanium 6Al-4V at about 880 (assumed): {BRN} is drawn; what counts is the solve of bridge, cross bar and frame in contact, bar_fe.py"); out["bridge_MPa"]={c:round(out['stop'][c]['bridge_N']/2*(br[4]-8.)/W_br) for c in out["stop"]}
say("  what the wearer feels with a dead motor: the shin runs forward against a spring that grows from %.0f to %.0f Nm, about %.1f Nm more each degree over the last ten, then stands hard at 20 degrees: a firm end, no drop. Standing still at 100 kg balances before the stop as long as the weight stays less than %.0f mm in front of the ankle; beyond that the heel lifts over a locked ankle, as on a stiff boot."%(spring(*DR,ENG)[1],Tsp,(Tsp-spring(*DR,10.)[1])/10,Tsp*1e3/981))
# ---------------------------------------------------------------- pin, block, shaft, bearings, washers, bridge screws' share
say("\nPIN, SHAFT, BEARINGS"); out["joint"]={}
for c in("stumble","toe_proof","toe_ultimate"):
    M=moment(c,Z0); tot=Fsp+max(0,(M-Tsp)*1e3/arm(20.)); fz=L_[c][1]; half=abs(tot-fz)/2; fr=86e3*(M/479.)/(2*yb)
    Bm=tot/2*(12.5+8.3)/2-tot/2*8./2; spin=32*Bm/(pi*12**3); C0=28000.*.75; reac=half+fr; Lsh=yb-12.6; Msh=half*Lsh; assert Lsh>0; ss=32*Msh/(pi*(2*rs)**3)
    out["joint"][c]=dict(pin_MPa=round(spin),shaft_MPa=round(ss),bearing_N=round(reac),bearing_sf=round(C0/reac,2)); say(f"  {c:13s} spring pin {spin:3.0f} MPa bending, {tot/(2*12*4.2):3.0f} MPa on its seats in the block; shaft {ss:3.0f} MPa bending at the block's wall; worse needle bearing {reac/1e3:.1f} kN against 21 kN (HN 1516 full of needles, C0 28 kN in the opened SKF catalogue, less the 4 mm that stand in a thin ring; the maker asks for 3 or more): {C0/reac:.1f}; below 1 the needles would dent the raceway, not break. Shaft {1700/max(ss,1):.1f} to yield of hard bearing steel (1700 MPa assumed)")
say(f"  side load on the thrust washers, walking: the force line of condition I leans 124 mm sideways over 650 (loads.md): {1380*124/650:.0f} N, {1380*124/650/(pi*(11.6**2-7.6**2)):.1f} MPa on bronze"); out["washer_N"]=round(1380*124/650)
# ---------------------------------------------------------------- finite elements: both blades, hexahedra on the measured sections
def fe(hx,nt,ny,tag):
    N=[];E=[];sets={"FIX":[],"PAD":[],"TOE":[]}; el={}; strips=[]
    def blade(names,x0,x1,name,fixed=None):
        X=np.linspace(x0,x1,max(2,round((x1-x0)/hx))*2+1); C=np.array([cut(names,x) for x in X]); nx=len(X); idx=np.full((nx,2*ny+1,2*nt+1),0)
        for i,x in enumerate(X):
            for j in range(2*ny+1):
                for k in range(2*nt+1):
                    if (i%2)+(j%2)+(k%2)>1: continue
                    y=C[i,0]+(C[i,1]-C[i,0])*j/(2*ny); z=C[i,2]+(C[i,3]-C[i,2])*k/(2*nt); N.append((x,y,z)); idx[i,j,k]=len(N)
        for i in range(0,nx-1,2):
            s=[]
            for j in range(0,2*ny,2):
                for k in range(0,2*nt,2):
                    g=lambda a,b,c:int(idx[i+a,j+b,k+c]); E.append([g(0,0,0),g(2,0,0),g(2,2,0),g(0,2,0),g(0,0,2),g(2,0,2),g(2,2,2),g(0,2,2),g(1,0,0),g(2,1,0),g(1,2,0),g(0,1,0),g(1,0,2),g(2,1,2),g(1,2,2),g(0,1,2),g(0,0,1),g(2,0,1),g(2,2,1),g(0,2,1)]); s.append(len(E))
            slope=(C[i+2,2:].mean()-C[i,2:].mean())/(X[i+2]-X[i]); strips.append((name,s,slope,(X[i]+X[i+2])/2))
        return idx,X,C
    ti,tx,tc=blade(TOP,-42.,128.,"T"); fi,fx,fc=blade(FT,-66.,170.,"F"); P=np.array(N); top=set(ti[ti>0]); foot=set(fi[fi>0])
    fix=[n for i,x in enumerate(tx) if x<=root for n in ti[i,:,[0,-1]].ravel() if n>0]
    pad=[int(n) for i,x in enumerate(fx) if abs(x+28)<=13 for n in fi[i,:,-1] if n>0 and abs(P[n-1][1])<=13]; toe=[int(n) for i,x in enumerate(fx) if abs(x-129)<=9 for n in fi[i,:,0] if n>0]
    BL=[((b_:=box("foot/ball_bolt",i))[0]+b_[3])/2 for i in(0,1)]; BY=[(box("foot/ball_bolt",i)[1]+box("foot/ball_bolt",i)[4])/2 for i in(0,1)]; tie=[]
    near=lambda n:any(hypot(P[n-1][0]-u,P[n-1][1]-v)<=10.5 for u,v in zip(BL,BY)); lo=[int(n) for n in ti[:,:,0].ravel() if n>0 and near(n)]; hi=[int(n) for n in fi[:,:,-1].ravel() if n>0 and near(n)]
    f=f"{W_}/{tag}"; ks=200./len(pad); fxn,fzn=L_["toe_ultimate"][0]/len(toe),L_["toe_ultimate"][1]/len(toe)
    with open(f+".inp","w") as h:
        w=lambda *a:print(*a,file=h); w("*NODE")
        for i,p in enumerate(N): w(f"{i+1},{p[0]:.5f},{p[1]:.5f},{p[2]:.5f}")
        for i,(nm,s,m,xm) in enumerate(strips):
            w(f"*ELEMENT,TYPE=C3D20R,ELSET=S{i}")
            for e in s: q=E[e-1]; w(f"{e},"+",".join(map(str,q[:15]))+","); w(",".join(map(str,q[15:])))
        w("*ELSET,ELSET=ALL"); [w(f"S{i},") for i in range(len(strips))]
        w("*MATERIAL,NAME=C\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n%.0f,%.0f,10210.,%.3f,.3,.3,%.0f,4900.,\n4900.,20."%(EL[0],EL[1],EL[3],EL[2]))
        for i,(nm,s,m,xm) in enumerate(strips): c=1/hypot(1,m); w(f"*ORIENTATION,NAME=O{i},SYSTEM=RECTANGULAR\n{c:.6f},0.,{m*c:.6f},0.,1.,0.\n*SOLID SECTION,ELSET=S{i},MATERIAL=C,ORIENTATION=O{i}")
        ne=len(E)
        for n in pad: ne+=1; w(f"*ELEMENT,TYPE=SPRING1,ELSET=PADS\n{ne},{n}")
        w(f"*SPRING,ELSET=PADS\n3\n{ks:.4f}")
        for a,b in((lo,"LO"),(hi,"HI")): w(f"*NSET,NSET={b}"); [w(f"{n},") for n in a]
        # the bolted patches move together: every lower node of the top blade follows the nearest upper node of the foot blade
        for n in lo:
            q=min(hi,key=lambda v:(P[v-1][0]-P[n-1][0])**2+(P[v-1][1]-P[n-1][1])**2)
            for d in(1,2,3): w(f"*EQUATION\n2\n{n},{d},1.,{q},{d},-1.")
        w("*BOUNDARY"); [w(f"{n},1,3") for n in fix]; w("*STEP\n*STATIC\n*CLOAD")
        for n in toe: w(f"{n},1,{fxn:.5f}\n{n},3,{fzn:.5f}")
        w("*NSET,NSET=TOE"); [w(f"{n},") for n in toe]; w("*NODE PRINT,NSET=TOE\nU\n*EL PRINT,ELSET=ALL,GLOBAL=NO\nS\n*END STEP")
    r=subprocess.run(["ccx",tag],cwd=W_,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get("FARM_CPUS","2"))); 
    if "*ERROR" in r.stdout: print("\n".join(l for l in r.stdout.splitlines() if "ERROR" in l or "rror" in l)[:800]); raise SystemExit("ccx stopped")
    U,S,mode=[],[],0
    for l in open(f+".dat"):
        if "displacements" in l: mode=1
        elif "stresses" in l: mode=2
        else:
            v=l.split()
            if mode==1 and len(v)==4: U.append([float(q) for q in v])
            if mode==2 and len(v)>=8: S.append([float(q) for q in v[:8]])
    U,S=np.array(U),np.array(S); st={e:(nm,xm) for nm,s,m,xm in strips for e in s}; res={}
    for nm in "TF":
        for lab,sel in(("clear of clamp, bolts and load",lambda x:root+4<x<98 if nm=="T" else -60<x<98),):
            q=S[[st[int(e)][0]==nm and sel(st[int(e)][1]) for e in S[:,0]]]; i=np.argmax(abs(q[:,2])); res[nm]=dict(along=round(float(q[i,2])),at_x=round(st[int(q[i,0])][1]),between_plies=round(float(abs(q[:,6:8]).max()),1),peel=round(float(q[:,4].max()),1))
    res["toe_up_mm"]=round(float(U[:,3].mean()),1); res["nodes"]=len(N); return res
# ---------------------------------------------------------------- thick sole: height and feel
FLOOR=float(re.search(r"^FLOOR_Z=(-?[0-9.]+)",open(R+"/v2/layout.py").read(),re.M)[1]); EPU=6.          # sole foam, firm polyurethane of 0.40 g/cm3: modulus N/mm2, ASSUMED, no source opened
pad=lambda b,l,t:EPU*(b+t)*(l+t)/t                                         # N/mm of a foam pad under a stiff patch b x l, load spreading at 27 degrees to each side
kh,kb,KS=pad(44,42,24.),pad(78,46,24.),265.; out["sole"]=dict(heel_N_mm=round(kh),ball_N_mm=round(kb),heel_mm=round(1380/kh,1),ball_mm=round(1250/kb,1),pressure_heel=round(1380/(44*42),2))
say(f"\nTHICK SOLE, {9-FLOOR:.0f} mm under heel and ball, foam {EPU:g} N/mm2 (assumed): under the heel it gives {1380/kh:.1f} mm at 1380 N beside the heel spring's {1380/KS:.1f} (265 N/mm: analysis/leg2/heel_fe.py, 80 Shore A polyurethane assumed), so heel strike is {100*KS/kh:.0f} % softer; under the ball {1250/kb:.1f} mm at 1250 N. Pressure at the heel {1380/(44*42):.2f} N/mm2. If the foam gives back half: {.5*1380**2/2/kh/1e3:.1f} J lost at a heel strike")
_x=np.arange(118,192,.1); sl_=(_x-118)/np.sqrt(156.**2-(_x-118)**2); rr_=[(g,round(float(np.interp(tan(radians(g)),sl_,_x)),1),round(float(np.interp(tan(radians(g)),sl_+np.maximum(0,_x-160)/75,_x)),1)) for g in(10,15,20,25)]; out["sole"]["roll"]=rr_
say("  ROLLING: the floor touches the sole, with the heel lifted by "+", ".join(f"{g} degrees, at x {b:.0f} (without the raised toe {a:.0f})" for g,a,b in rr_)+f". The thickness itself carries the ankle forward by {-FLOOR*sin(radians(20)):.0f} mm at 20 degrees, as a shoe does")
if FE:
    W_=os.path.expanduser("~/v2/foot/fe"); os.makedirs(W_,exist_ok=True); say("\nFE, CalculiX, linear, both blades, 4025 N at the toe (ultimate): stiffness from the plies; bolted patches tied, clamp rigid, heel spring 265 N/mm (heel_fe.py); the split toe is left out"); out["fe"]={}
    for tag,hx,nt,ny in(("coarse",6.,2,6),("fine",3.,4,10),("finest",2.,6,16)):
        r=fe(hx,nt,ny,tag); out["fe"][tag]=r; say(f"  {tag:6s} {r['nodes']} nodes: top blade {r['T']['along']} MPa along at x {r['T']['at_x']}, {r['T']['between_plies']} between plies, peel {r['T']['peel']}; foot blade {r['F']['along']} at x {r['F']['at_x']}, {r['F']['between_plies']} between plies, peel {r['F']['peel']}; toe rises {r['toe_up_mm']} mm")
def boot():
    """does the foot without its sole stand in a shoe? person/src/boot.npz is a scan of the OUTSIDE of one work boot; walls are assumed. Low shoe: the same scan cut off 75 above the floor"""
    from scipy.spatial import ConvexHull
    z=np.load(R+"/person/src/boot.npz"); V=z["V"].astype(float)*1000; V[:,0]-=84; T=V[z["F"]]; LIFT=-FLOOR; P=[]; N=[]; own=("outsole","midsole","sole_plate","heel_bar","heel_bar_screw")
    def slice_(ax,v):
        s_=T[:,:,ax]-v; Q=[]
        for a,b in((0,1),(1,2),(2,0)): k=s_[:,a]*s_[:,b]<0; f=(s_[k,a]/(s_[k,a]-s_[k,b]))[:,None]; Q.append(T[k,a]+f*(T[k,b]-T[k,a]))
        return np.concatenate(Q)
    for m in("foot","ankle","covers"):
        Z=np.load(f"{O}/{m}.npz")
        for q in json.load(open(f"{R}/v2/out/{m}.json"))["parts"]:
            if m=="foot" and q["id"] in own or m=="covers" and "boot" in q["id"]: continue
            for t in np.array(q["T"],float).reshape(-1,3,4): w=Z[q["id"]+":v"]@t[:,:3].T+t[:,3]; w=w[w[:,2]<145]; P.append(w); N+=[m+"/"+q["id"]]*len(w)
    P=np.concatenate(P)+[0,0,LIFT]; N=np.array(N)
    def room(ax,lo,hi):
        A=[]; o=[k for k in range(3) if k!=ax]
        for a in np.arange(lo,hi,3.):
            k=(P[:,ax]>=a)&(P[:,ax]<a+3)&((ax!=0)|(P[:,2]<75+LIFT))
            if k.any(): H=ConvexHull(slice_(ax,a+1.5)[:,o]); e=H.equations if ax else H.equations[H.equations[:,1]>-.5]; d=-(P[k][:,o]@e[:,:2].T+e[:,2]); m_=d.min(1); q=m_.argmin(); A.append((float(m_[q]),str(N[k][q]),(P[k][q]-[0,0,LIFT]).round().tolist()))
        return min(A)
    say("\nIN A SHOE, without the sole: distance from the foot to the OUTSIDE of the scanned boot; its wall (4 assumed, 6 to 8 at toe cap and heel) is still to be taken off")
    for name,q in(("ball",room(0,90,150)),("toes",room(0,150,202)),("heel and sides up to 75 above the floor: a low shoe",room(2,33,72)),("shaft from 75 to 140: a high boot",room(2,75,140)),("shaft from 140 to 165",room(2,140,165))): say(f"  {q[0]:5.1f} mm  {name}, at {q[1]} {q[2]}"); out.setdefault("shoe",{})[name]=[round(q[0],1),q[1],q[2]]
    say("  its shaft stands against the covers and in front of the air exits at z 118 to 142 and the heel mouth at z 42. The inside of no shoe is known here: whether the foot goes into one is not settled by this")
if "--boot" in sys.argv: boot()
json.dump(out,open(sys.argv[sys.argv.index("-c")+1] if "-c" in sys.argv else R+"/analysis/leg2/foot.json","w"),indent=1)
