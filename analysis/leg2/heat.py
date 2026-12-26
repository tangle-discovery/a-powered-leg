"""Where the heat goes: both motors, the stage and the battery inside the closed shin, after an hour of walking, on stairs, and until a winding is too hot.
python heat.py            heat.json, heat_walls.json (for analysis/air) and the headline
python heat.py --check    balance of watts, the stored file, areas by hand
Eleven lumps: two windings, two housings, frame, cells, stage, inside air, front and top covers, calf shell, foot (in a shoe). Watts come from drive.py for what the leg really gives, areas and gaps from the solids.
Films: our own (free convection, radiation, walking wind) until analysis/air/result.json is there; then both answers are printed side by side. See HEAT-HOOK.md."""
import sys,json,os,functools
import numpy as np
import leg,drive as D,motor as M
from leg import HERE,ROOT,L
ROOM=30.; LIM=120.                                     # C. The motor's sheet allows the stator 125 (published); 5 kept back
K=dict(kapton=.12,bundle=.5,glue=.2,pad=3.,al=130.,steel=45.,grease=.15,carbon=.6)      # W/mK: handbook values; bundle, glue, pad: assumed
GAP=dict(glue=1e-4,grease=5e-5)                        # m: assumed
NODE=["knee_winding","knee_housing","ankle_winding","ankle_housing","frame","cells","stage","inside_air","covers","calf_shell","foot"]; NL=len(NODE); IX={n:i for i,n in enumerate(NODE)}
def tri(m,i):
    """centres, area vectors [mm2] of one kind, all places, leg coordinates"""
    Z=leg._mod(m)[1]; F=Z[i+":f"].astype(int); C=[];N=[]
    for V in leg.verts(m,i): a,b,c=V[F[:,0]],V[F[:,1]],V[F[:,2]]; C.append((a+b+c)/3); N.append(np.cross(b-a,c-a)/2)
    return np.concatenate(C),np.concatenate(N)
def has(m,i): return any(p["module"]==m and p["id"]==i for p in leg.parts())
def envelope(j,ids,s0,s1):
    """area [m2] of the round outside of a housing between two stations: the largest radius in each 2 mm and 6 degrees, fins filled in (still air does not enter 1.4 mm grooves)"""
    g=leg.geometry()[j]; t=np.array([g["trunnion"][0],0,g["trunnion"][1]]); e=np.array([g["eye"][0],0,g["eye"][1]]); u=(e-t)/np.linalg.norm(e-t); y=np.array([0,1.,0]); x=np.cross(y,u); R=np.zeros((int((s1-s0)/2)+1,60)); mod="kdrive" if j=="knee" else "adrive"
    for i in ids:
        if not has(mod,i): continue
        for V in leg.verts(mod,i): s=(V-t)@u; k=(s>=s0)&(s<=s1); P=V[k]-t; a=np.arctan2(P@y,P@x); np.maximum.at(R,(((s[k]-s0)/2).astype(int),((a+np.pi)/2/np.pi*60).astype(int)%60),np.hypot(P@x,P@y))
    r=R.max(1); r=r[r>0]; e=float(np.median(R[R>0])); return float((2*np.pi*r*2).sum()+2*np.pi*e*e)*1e-6,e       # ends and film size: the can's own radius, not that of its trunnion ears
@functools.lru_cache(None)
def shape():
    """areas m2 and metal paths K/W, from the solids"""
    o={}; AK=L.KD["housing"]; AA=L.AD["housing"]; o["A_knee_housing"],o["r_knee"]=envelope("knee",("can","upper","end_cap"),AK[0],AK[1]); o["A_ankle_housing"],o["r_ankle"]=envelope("ankle",("housing","end_cap"),AA[0],AA[1])
    fo=fi=0.
    for i in("frame_left","frame_right"):
        C,N=tri("frame",i); a=np.linalg.norm(N,axis=1); near=np.array([abs(abs(c[1])-L.width_at(c[0],c[2]))<1.2 and n[1]*c[1]>.3*q*abs(c[1]) for c,n,q in zip(C,N,a)]); fo+=a[near].sum(); inn=N[:,1]*C[:,1]<-.3*a*np.abs(C[:,1]); fi+=a[inn].sum()
    o["A_frame_out"],o["A_frame_in"]=fo*1e-6,fi*1e-6; co=0.
    for i in [p["id"] for p in leg.parts() if p["module"]=="covers" and p["group"]=="shank" and (p["id"].startswith("shell_") or p["id"].startswith("window_f")) and "frame" not in p["id"] and p["id"]!="shell_ca"]: C,N=tri("covers",i); co+=np.linalg.norm(N,axis=1).sum()/2
    C,N=tri("covers","shell_ca"); o["A_calf"]=float(np.linalg.norm(N,axis=1).sum()/2)*1e-6; o["A_foot"]=.045                 # foot: its outside in a shoe, assumed
    o["A_covers"]=co*1e-6; g=lambda m,i:next(p for p in leg.parts() if p["module"]==m and p["id"]==i)
    for j,m in(("knee","kdrive"),("ankle","adrive")):
        q=g(m,"slot_liner"); C,N=tri(m,"slot_liner"); A=np.linalg.norm(N,axis=1).sum()/2*1e-6; t=q["n"]*q["vol"]*1e-9/A; lam=g(m,"lamination"); V=leg.verts(m,"lamination",world=False); r=np.hypot(V[:,0],V[:,1]).max()/1000; st=lam["n"]*(V[:,2].max()-V[:,2].min())/1000; coil=g(m,"coil"); half=coil["n"]*coil["vol"]*1e-9/A
        R=dict(varnish_and_copper=half/3/K["bundle"]/A,slot_liner=t/K["kapton"]/A,iron=(.35*r)/25/(.45*2*np.pi*r*st),glue=GAP["glue"]/K["glue"]/(2*np.pi*r*st)); o[f"R_winding_{j}"]=float(sum(R.values())); o[f"R_winding_{j}_parts"]={k:float(v) for k,v in R.items()}
        s=("kdrive","trunnion_sleeve") if j=="knee" else ("adrive","trunnion_pin"); V=leg.verts(*s)[0]; ln=(V[:,1].max()-V[:,1].min())/1000; d=round(float(np.ptp(V[:,0])),1)/1000; R1=.5*ln/K["steel"]/(np.pi/4*d*d)+GAP["grease"]/K["grease"]/(np.pi*d*ln*.7); o[f"R_trunnions_{j}"]=float(R1/2)
    pads=[p for p in leg.parts() if p["module"]=="frame" and p["id"].startswith("heat_pad")]; Gp=0.
    for p in pads: C,N=tri("frame",p["id"]); A=np.linalg.norm(N,axis=1).sum()/2*1e-6*.85; t=p["vol"]*1e-9/A; Gp+=1/(t/K["pad"]/A+GAP["grease"]*4/K["grease"]/A)
    o["heat_pads_drawn"]=len(pads); o["G_pads_ankle"]=float(Gp); kg=json.load(open(HERE+"/mass.json"))["kinds"] if os.path.exists(HERE+"/mass.json") else {}
    w=lambda f:sum(v["g"] for k,v in kg.items() if f(k,v))/1000
    o["C"]=dict(knee_winding=.045*390+.055*450,knee_housing=w(lambda k,v:v["group"]=="kbody" and v["mat"].startswith("al"))*900+.15*470,ankle_winding=.045*390+.055*450,ankle_housing=w(lambda k,v:v["group"]=="abody" and v["mat"].startswith("al"))*900+.06*470,frame=w(lambda k,v:k.startswith("frame/"))*890,cells=w(lambda k,v:k.startswith("battery/"))*950,stage=w(lambda k,v:k.startswith("boards/"))*900,inside_air=8.,covers=w(lambda k,v:k.startswith("covers/") and k!="covers/shell_ca")*1000,calf_shell=w(lambda k,v:k=="covers/shell_ca")*1000,foot=w(lambda k,v:v["group"]=="foot")*900)
    disc_size("knee"); disc_size("ankle"); return o                                        # read once here: processes that share one open file of meshes must not read it at the same time
FILMS=json.load(open(ROOT+"/analysis/air/film_outside.json"))["walking"]["1.25"]["by_surface"]      # W/m2K, air helper: Schmidt and Wenner's cylinder carried down to our speed; frame 7.8 / 9.7, and 13.6 if the flow stays on it as on a plate
ENV=dict(film="less",cloth=False,wiring=None,stage_x=1.,guard=None,field=False,blow=None)                                                       # which film ("less", "film", "more"), long trousers or shorts. Rated on the unlucky side: "less"
def wind(v,face):
    """W/m2K, convection only, wall minus room, at walking speed v"""
    q=lambda n:13.6 if n=="frame" and ENV["film"]=="more" else FILMS[n][ENV["film"]]; A=[FILMS[n]["area_cm2"] for n in face]; return sum(a*q(n) for a,n in zip(A,face))/sum(A)*(v/1.25)**.622
SKIN=dict(frame=("frame",),covers=("shin_lower","shin_upper","brow"),calf_shell=("calf_lower","calf_upper"))
BRAKE=dict(W=3.8,A=2.5,span_W=(2.9,3.9),kind="computed",why="holds the knee's brake open on every walk: the drives' owner, 2.5 A, 2.9 W with a cold coil, 3.8 at 100 C, held gap 0.05 mm assumed; nothing measured")
EPS={k:v[0] for k,v in json.load(open(HERE+"/densities.json"))["_emissivity"].items() if k!="about"}
FACE=dict(knee_housing="al_titan",ankle_housing="al_titan",frame="al_black",covers="carbon",calf_shell="carbon")       # finish that radiates, by lump
WHATIF={}
CLOTH=.078                                            # m2K/W, half a clo and the air under it: assumed
WINDOW=dict(share=.5,height=.10)                       # of the guard's width that has windows in it, and the guard's height between two of them: v2/guard sketch, three of 45 x 53
def gap_film(b,Tf,Tg,panes=True,H=.40):
    """W/m2K from one face to the air that rises between frame and guard, gap b metres, open above and below: Elenbaas' rule for two warm plates, textbook, from memory. Open windows let fresh air in half way"""
    dT=max((Tf+Tg)/2-ROOM,.5); Tm=(Tf+Tg)/2; k=.0265+7e-5*(Tm-30); nu=1.6e-5+9e-8*(Tm-30)
    def one(L): El=max(9.81/(Tm+273)*dT*b**3/nu**2*.71*b/L,1e-3); return El/24*(1-np.exp(-35/El))**.75*k/b
    return (one(H) if panes else (1-WINDOW["share"])*one(H)+WINDOW["share"]*one(WINDOW["height"])),k/b
def guard(Tf,h_of,b,panes=True):
    """a thin plastic plate b metres off the frame: its temperature and what leaves the frame [W/m2] by rays, by still air and by the air that rises in the gap. h_of(T): film with rays outside the plate"""
    e=_rays(FLOW["still_in"]); lo,hi=ROOM,max(Tf,ROOM+.01)
    for _ in range(24):
        Tg=(lo+hi)/2; hc,kb=gap_film(b,Tf,Tg,panes); cross=(4*5.67e-8*((Tf+Tg)/2+273)**3*e+kb)*(Tf-Tg); air=hc*(Tg-ROOM); lo,hi=(Tg,hi) if cross>h_of(Tg)*(Tg-ROOM)+air else (lo,Tg)
    hc,_=gap_film(b,Tf,Tg,panes); return Tg,cross+hc*(Tf-ROOM)
# the leg with a small blower: outside air in low at the ankle, through a filter, past the ribs behind the drive stages' field in the shin, up between the frames and their guards, out at the knee
FIELD=dict(m2=.0086,rib=.006,pitch=.006,thick=.0015,long=.107,posts_W_K=.004,back=3.,board_K_W=3.1,out_shorts=.335,out_cloth=.054,out_still=.13,source="analysis/leg2/shin_field.py and its json, rows with ribs of 6 mm, unlucky film; board over field per stage watt from the same rows; still air in shorts: assumed")
FLOW=dict(gap=.004,wide=.062,high=.175,fin=0.,fin_pitch=.004,fin_thick=.001,inside=False,share=.5,field_W_K=.84,field_Pa_2=72.,inlet_K=0.,clog=1.,closed=True,shroud=.004,inner_h=6.,filter_Pa_s_l=8.3,eta=.2,film_x=1.,field_x=1.,flow_x=1.,two=False,line=False,full=False,fan_W=None,plate=False,one_side=False,board_share=.333,inlet_cloth_K=0.,foil_e=.2,guard_in=.9,still_in=.9,rest_hidden=False,zones=False,low_cm2=32.,low_l_s=.08,low_gap=.008,foil_cm2=200.,top_cm2=38.,top_frame_cm2=24.,top_gap=.008,pane=.39,frame_out=None,circles=False,cap_cm2=0.,cap_e=.2,open_back=False,knee_air=1.,
    circles_kind="outline of 6a0df59, a side, measured on the frame's outward faces: 139 cm2 between the fans' outlet at z 443 and the lowest way back in at 170, of which the lowest 44, where the air leaves to the side, count half; still behind 6 mm: 33 below, 21 above, 22 of the half; 30 cm2 behind the two hollow caps, 6 mm, bright film inside (0.2 when aged, assumed)",
    kind="gap from the lead's drawing, mean width and the swept height from the lowest window up, 0.175, from the frame's owner; high: how much of the height the air sweeps; inside: the share `share` of the air past the cans, through a shroud of 4 mm over 70 % of them, and along the frame's inner face at 6 W/m2K; field_W_K: from the stages' finned plate to the air, 0.84 at 1.3 l/s with a pitch of 4 mm and a weak blower, and its pressure: boards' owner's hand sum, air_ways.py, not solved; inlet_K: air drawn in again, over the room; clog: filter's resistance over a clean one; closed: the stages' plate stands inside, in the stream, the shell closed over it (decided 24 December): nothing leaves outward and no hand reaches it; two: two inlets, decided 24 December: board_share of the air goes to the drive stages' ribbed block alone (_block), the rest from the top down behind the guards and past the cans, all out at the heel; line: one way for all the air instead, asked for later that day: stages' block, past the knee can and the frames' inner faces, then half behind each guard from the top down, then past the ankle can, over `high`, the rest of the guard not swept; inlet_cloth_K: the air under trousers is that much warmer than the room at the high inlet, warmed by the leg's skin (flow helper, first seconds of a coarse solution); foil_e, foil_cm2: emissivity and area of an aged metallised film behind the calf shell, full: both fans at full speed, 4.08 W by their sheet, all of it heat in the stream; fan_W: watts of the fans otherwise, twofans.json; plate: the drive stages' plate of onelayout.py instead of the solved block; one_side: one of two fans dead, each feeding its own side: all the air behind one guard, the other still; zones: the frame's outer face in three parts, a side: low_cm2 round the ankle ear, low_gap wide, swept by low_l_s that runs on down from the duct; top_cm2 round the knee disc (top_frame_cm2 of it frame, the rest ring nut) behind still air, top_gap wide; the rest swept (frame's owner, by hand from the outline); rest_hidden: the part of the frame no air sweeps lies where no hand gets, it still sheds heat; still_in: of the inner face of a guard no air sweeps; guard_in: of the inner face of the guard's opaque wall; pane: share of the guard that is clear, always as black as plastic is to heat rays (picture-maker's sketch: 83 of 211 cm2 a side); the pane is then the warmest place; frame_out: of the frame's outer face, None for black: assumed; filter 25 Pa at 3 l/s, 20 % from battery to air: assumed; films and pressure: textbook laminar channels with their entrance (Hausen's form), from memory; above Re 2300 the film is therefore on the low side and so is the pressure")
WARM_X=1.
def warm_in(): return FLOW["inlet_K"]+(FLOW["inlet_cloth_K"]*WARM_X if ENV["cloth"] else 0.)      # K the blower's air is over the room
def _rays(inner=.9): return 1/(1/(FLOW["frame_out"] or EPS["al_black"])+1/inner-1)
PLATE=sorted((float(k.split()[0]),v["ribs"]["W_K"],v["ribs"]["Pa"]) for k,v in json.load(open(HERE+"/onelayout.json")).items() if isinstance(v,dict) and "Pa" in v and "ribs" in v)      # read once: its owner goes on writing it while draws run
def _block(Q):
    """the stages' ribbed block, both stages on it: W/K from its plates to the air as counted from the INLET, and Pa. Pitch 4: the flow helper's solution on a coarse mesh, 0.52 W/K and 18 Pa at 1.3 l/s, carried to other flows by sandwich.py's hand formula, which alone would say 0.43"""
    import air_ways as Y
    if FLOW["plate"]:                                                                      # the plate as laid out since: onelayout.json, W/K from the inlet and Pa, hand sum; straight between its flows, by the root of the flow below them
        t=PLATE; q=max(Q,.02); c=1.14*1.007*q; g=np.interp(q,[a[0] for a in t],[a[1] for a in t])*min(1.,q/t[0][0])**.5; return min(g*FLOW["field_x"]**.7,.97*c),float(np.interp(q,[a[0] for a in t],[a[2] for a in t])*min(1.,q/t[0][0]))
    ua,p=Y.ribs(max(Q,.02)/1000,.054,.046,8.,4.); return Y.take(max(Q,.02)/1000,1.255*ua*FLOW["field_x"]),p
def _tube(Re,D_,L_,base): Gz=max(Re*.71*D_/L_,1e-6); return base+.0668*Gz/(1+.04*Gz**(2/3))
def blower(Q):
    """for Q l/s: air W/K, film in the gap, W/K from the field to the air, pressure, watts from the battery"""
    w=FLOW; Q=Q*w["flow_x"]; k,nu,rho,mu=.0265,1.65e-5,1.14,1.9e-5; C=rho*1007*Q/1000; Qr=Q*(1-w["board_share"]) if w["two"] else Q; Qg=Qr*(1-w["share"]) if w["inside"] and not w["line"] else Qr; b=w["gap"]; s=w["fin_pitch"]-w["fin_thick"]; ff=w["fin"]
    if ff: across=w["wide"]*b-w["wide"]/w["fin_pitch"]*w["fin_thick"]*ff; wet=2*w["wide"]+2*w["wide"]/w["fin_pitch"]*ff; Dg=4*across/wet; base,cc=3.66,32.
    else: across=w["wide"]*b; Dg=2*b; base,cc=4.86,48.
    V=Qg/(1000 if w["one_side"] else 2000)/across; Re=V*Dg/nu; hg=_tube(Re,Dg,w["high"],base)*k/Dg*w["film_x"]
    Gf=w["field_W_K"]*w["field_x"]; pf=w["field_Pa_2"]*(Q/2)**1.3
    dp=cc*mu*w["high"]*V/Dg**2+1.5*rho*V*V/2+(0. if w["two"] else pf)+w["filter_Pa_s_l"]*Q*w["clog"]; mf=np.sqrt(2*hg/130/w["fin_thick"])*ff if ff else 1.; more=1-w["fin_thick"]/w["fin_pitch"]+2*ff/w["fin_pitch"]*np.tanh(mf)/mf if ff else 1.
    x=(1-np.exp(-Gf/C))*C                                                                 # watts per kelvin of plate over inlet
    if w["two"]: x,p=_block(Q*w["board_share"]); dp=max(dp,p+w["filter_Pa_s_l"]*Q*w["clog"])+12*Q*Q
    if w["line"]: x,p=_block(Q); dp+=p+12*Q*Q-pf
    if w["open_back"]: x=.05; dp-=p+w["filter_Pa_s_l"]*Q*w["clog"]                          # the fans draw through the open back of the knee: a little air still rises past the plate, as with a dead fan, assumed
    return dict(C=C,h_gap=hg,frame_area_x=more,G_field=Gf,stage_W_K=x,Pa=dp,W=4.08 if w["full"] else w["fan_W"] if w["fan_W"] is not None else dp*Q/1000/w["eta"],gap_m_s=V,Re=Re)
def blown(Tf,Ts,Q,h_out,cans=None,n=20):
    """frame Tf, field Ts, Q l/s, cans (ankle, knee): watts the field, the frame's outer face, the inside path (ankle can, frame inner face, knee can) give; hottest guard; air out. The guard is warmed by rays and by the air in the gap, and gives off outside"""
    B=blower(Q); C=B["C"]; w=FLOW; s=shape(); Tin=ROOM+warm_in(); q1=B["stage_W_K"]*(Ts-Tin); Cr=C*(1-w["board_share"]) if w["two"] else C; T0=Ta=Tin+(0. if w["two"] or w["open_back"] else q1/C)+B["W"]/C; Ci=Cr*w["share"]; Cg=Cr-Ci if w["inside"] else Cr; A=(FILMS["frame"]["area_cm2"]-2*(w["low_cm2"]+w["top_frame_cm2"]) if w["zones"] else min(1.,w["high"]/.45)*FILMS["frame"]["area_cm2"])*1e-4/n; Ag=2*w["wide"]*w["high"]/n; still=0.; q=0.; top=ROOM; h=B["h_gap"]; ho=h_out(45.)
    inn=(0.,0.,0.); hs=4.86*.0265/2/w["shroud"]*w["film_x"]
    def inside(Ti,Ci,only=None):
        way=[(.7*s["A_ankle_housing"]*hs,cans[0]),(.8*s["A_frame_in"]*w["inner_h"]*w["film_x"],Tf),(max(w["knee_air"],1e-9)*.7*s["A_knee_housing"]*hs,cans[1])]; r=[]
        for G,T in(way[::-1] if w["two"] or w["line"] else way) if only is None else [way[i] for i in only]: x=(1-np.exp(-G/Ci))*Ci*(T-Ti); Ti+=x/Ci; r.append(x)
        return tuple(r[::-1] if only is None and (w["two"] or w["line"]) else r),Ti
    if w["line"]: (k_,f_),Ta=((0.,0.),T0) if w["open_back"] else inside(T0,C,(2,1)); Cg=C                                                # one line: stages' block, knee can and frames' inner faces, then half behind each guard, then the ankle can
    enters=Ta
    if w["one_side"]: still=A*n/2; A/=2; Ag/=2
    for _ in range(n):
        a=A*h*B["frame_area_x"]*(Tf-Ta); q+=a; gain=a
        for part,inner in((w["pane"],.9),(1-w["pane"],w["guard_in"])): hr=4*5.67e-8*((Tf+Ta)/2+273)**3*_rays(inner); Tg=(A/Ag*hr*Tf+h*Ta+ho*ROOM)/(A/Ag*hr+h+ho); gain+=part*Ag*h*(Tg-Ta); q+=part*A*hr*(Tf-Tg); top=max(top,Tg)
        Ta+=gain/Cg
    swept=top; rest=FILMS["frame"]["area_cm2"]*1e-4-A*n; low=None
    if w["zones"] and w["circles"]:                                                        # nothing is swept outside the duct: guard over still air, and the two caps
        rest=2*w["top_cm2"]*1e-4; e_=w["still_in"]; w["still_in"]=w["cap_e"]; Tc,qc=guard(Tf,h_out,w["top_gap"],True); w["still_in"]=e_; q+=2*w["cap_cm2"]*1e-4*qc; top=max(top,Tc); low=Tc
    elif w["zones"]:
        al=w["low_cm2"]*1e-4/8; D_=2*w["low_gap"]; wl=al*8/.083; Vl=w["low_l_s"]*w["flow_x"]*1e-3/(wl*w["low_gap"]); hl=_tube(Vl*D_/1.65e-5,D_,.083,4.86)*.0265/D_*w["film_x"]; cl=1.14*1007*w["low_l_s"]*w["flow_x"]*1e-3; Tl=Ta; hr=4*5.67e-8*((Tf+Ta)/2+273)**3*_rays()
        for _ in range(8): Tg=(hr*Tf+hl*Tl+ho*ROOM)/(hr+hl+ho); g=al*hl*(Tf-Tl); q+=2*(g+al*hr*(Tf-Tg)); Tl+=(g+al*hl*(Tg-Tl))/cl; low=max(low or 0.,Tg)
        top=max(top,low); rest=2*w["top_cm2"]*1e-4
    if still: Tq,qs=guard(Tf,h_out,w["gap"],True); q+=still*qs; top=max(top,Tq); B["guard_of_the_dead_side_C"]=Tq
    Tq,qs=guard(Tf,h_out,w["top_gap"] if w["zones"] else w["gap"],True); q+=rest*qs; top=max(top,Tq) if rest>1e-6 and not w["rest_hidden"] else top          # the part of the frame no air sweeps
    out=Ta
    if w["line"]: (a_,),out=inside(Ta,C,(0,)); inn=(a_,f_,k_)
    if w["inside"] and not w["line"]: inn,Ti=inside(T0,Ci); out=(Ta*Cg+Ti*Ci)/Cr
    if w["two"]: out=(out*Cr+(Tin+B["W"]/C)*(C-Cr)+q1)/C
    B.update(into_the_guards_C=enters,guard_unswept_C=Tq if rest>1e-6 else None,guard_swept_C=swept,guard_low_C=low)
    return q1,q,inn,top,out,B
def ours_out(x):
    """film with rays and cloth outside a guard, as ours() last set it"""
    return ours_out.f(x)
def ours(T,v=0.,trousers=None):
    """conductances W/K between lumps with our own films at the temperatures T"""
    trousers=ENV["cloth"] if trousers is None else trousers; s=shape(); t=lambda n:T[IX[n]]; G={}; e={k:EPS[v] for k,v in FACE.items()}; pair=lambda a,b:1/(1/e[a]+1/e[b]-1); f=lambda A,d,a,b,kind="cyl",r=True:(lambda q:A*(q[0]+(q[1] if r else 0)))(M.film(d,abs(a-b),max(a,b),kind,.85 if r else 0.,min(a,b)))
    for j in("knee","ankle"):
        h=t(j+"_housing"); hc,_=M.film(2*s["r_"+j]/1000,abs(h-t("inside_air")),max(h,t("inside_air")),"cyl",.85,min(h,t("inside_air"))); hr=4*5.67e-8*((h+t("covers"))/2+273)**3; G[j+"_winding",j+"_housing"]=1/s["R_winding_"+j]
        G[j+"_housing","inside_air"]=s[f"A_{j}_housing"]*hc; G[j+"_housing","covers"]=.2*s[f"A_{j}_housing"]*hr*pair(j+"_housing","covers"); G[j+"_housing","calf_shell"]=.35*s[f"A_{j}_housing"]*hr*pair(j+"_housing","covers"); G[j+"_housing","frame"]=.45*s[f"A_{j}_housing"]*hr*pair(j+"_housing","frame")+1/s["R_trunnions_"+j]+(s["G_pads_ankle"] if j=="ankle" else 0)
    hi=lambda A,n:A*M.film(.15,abs(t(n)-t("inside_air")),max(t(n),t("inside_air")),"plate",.85,min(t(n),t("inside_air")))[0]
    G["frame","inside_air"]=.8*hi(s["A_frame_in"],"frame"); G["covers","inside_air"]=hi(s["A_covers"],"covers"); G["cells","inside_air"]=.030*3.; G["calf_shell","inside_air"]=hi(s["A_calf"],"calf_shell"); G["cells","covers"]=.012*6.+.012*.03/.0015; G["frame","foot"]=.1; G["foot","room"]=s["A_foot"]*5.;        # frame to foot over two needle bearings and a shaft: 0.1 W/K, foot in a shoe 5 W/m2K: assumed
    G["stage","inside_air"]=.006*8.; G["stage","frame"]=1/3.59+1/5.1       # the two coolers as drawn, electric.json
    def out(n,at=None,em=None):
        x=t(n) if at is None else at; hc,hr=M.film(.3,abs(x-ROOM),x,"plate",em or e[n],ROOM); hc=max(hc,wind(v,SKIN[n])) if v and not trousers else hc; x=hc+hr; return 1/(1/x+CLOTH) if trousers else x      # half a clo of cloth and the air under it, no wind: 0.078 m2K/W, assumed
    hf=out("frame"); ours_out.f=lambda x:out("frame",x,.9)
    if ENV["guard"]: Tf=max(t("frame"),ROOM+.5); Tg,qf=guard(Tf,lambda x:out("frame",x,.9),*ENV["guard"]); hf=qf/(Tf-ROOM); ours.guard_C=Tg
    ours.blown=None; ours.src={}                                                        # watts that air warmer than the room brings to a lump
    if ENV["field"]:
        w=FIELD; G["stage","frame"]=w["posts_W_K"]; G["stage","inside_air"]=.006*8.+w["m2"]*w["back"]; G["stage","room"]=0. if FLOW["closed"] else (w["out_cloth"]*.078/CLOTH if trousers else w["out_shorts"]*(v/1.25)**.622 if v else w["out_still"])
    if ENV["blow"] is not None:                                                             # 0: the blower is dead, the gap breathes by itself with its panes closed
        Tf=max(t("frame"),ROOM+.5); fo=lambda x:out("frame",x,.9)
        if ENV["blow"]>0:
            q1,qf,inn,ours.guard_C,To,B=blown(Tf,t("stage"),ENV["blow"],fo,(t("ankle_housing"),t("knee_housing"))); ours.blown=dict(B,out_C=To,field_W=q1,frame_W=qf,cans_W=inn[0]+inn[2],knee_can_W=inn[2],inner_face_W=inn[1])
            for n_,x_ in(("ankle_housing",inn[0]),("knee_housing",inn[2])): G[n_,"room"]=G.get((n_,"room"),0.)+max(x_,0.)/max(t(n_)-ROOM,.5)
            qf+=max(inn[1],0.); G["stage","room"]+=B["stage_W_K"]; ours.src=dict(stage=B["stage_W_K"]*warm_in())
        else: ours.guard_C,qf=guard(Tf,fo,FLOW["gap"],True); qf*=FILMS["frame"]["area_cm2"]*1e-4; G["stage","room"]+=.05        # a little air rises through the dead duct: assumed
        hf=max(qf,1e-3)/(Tf-ROOM)/(FILMS["frame"]["area_cm2"]*1e-4)
    m=np.sqrt(2*hf/(K["al"]*.0065))*.226; G["frame","room"]=FILMS["frame"]["area_cm2"]*1e-4*hf*np.tanh(m)/m; G["covers","room"]=out("covers")*s["A_covers"]; G["calf_shell","room"]=out("calf_shell")*s["A_calf"]; G["inside_air","room"]=0.
    for k,x in WHATIF.items():                                                            # honest changes to try, empty for the leg as drawn: a factor on a path, or watts per kelvin added
        G[k]=G.get(k,0.)*x[0]+x[1]
    return G
AIR=ROOT+"/analysis/air/result.json"
def solved(G,case):
    """our films replaced by the solved air's where it has them"""
    if not os.path.exists(AIR): return G,[]
    r=json.load(open(AIR)); c=(r.get("cases") or {}).get(case)
    if not c: return G,[]
    G=dict(G); done=[]; Ti,Tr=c["inside_air_C"],c["room_C"]; s=shape(); W=c["walls"]
    def h(n,ref): w=W.get(n); return None if not w or not w["area_cm2"] or abs(w["T_C"]-ref)<2 else max(0.,w["W_air"])/(w["area_cm2"]*1e-4*abs(w["T_C"]-ref))
    for n,A,k in(("knee_motor",s["A_knee_housing"],("knee_housing","inside_air")),("ankle_motor",s["A_ankle_housing"],("ankle_housing","inside_air")),("frame_inside",s["A_frame_in"]*.8,("frame","inside_air")),("shin_lower_inside",s["A_covers"],("covers","inside_air"))):
        q=h(n,Ti)
        if q is not None: G[k]=q*A; done.append(n)
    if c.get("vent_W") is not None and Ti-Tr>1: G["inside_air","room"]=max(0.,c["vent_W"])/(Ti-Tr); done.append("vents")
    return G,done
def matrix(G):
    n=len(NODE); A=np.zeros((n,n)); b=np.zeros(n)
    for (p,q),g in G.items():
        i=IX[p]
        if q=="room": A[i,i]+=g; b[i]+=g*ROOM
        else: k=IX[q]; A[i,i]+=g; A[k,k]+=g; A[i,k]-=g; A[k,i]-=g
    for p,w in getattr(ours,"src",{}).items(): b[IX[p]]+=w
    return A,b
WIRING="star-parallel"                                 # both motors, decided 24 December; ENV can say otherwise. The solids may lag: wiring_in_the_solids
FADE=(105.,125.)                                       # C at the winding: full current up to the first, none from the second (the sheet's highest stator temperature). Our rule for the software, not a published one
FADE_FRAME=(lambda f:(json.load(open(f))["falls_from_C"],json.load(open(f))["none_from_C"]) if os.path.exists(f) else (74.,77.))(HERE+"/touch_rule.json")   # C at the side frames' own sensor (boards/heat_lug): the ONE rule, touch_rule.py; keeps the guard under 60 C where a hand meets it. Cuts the ANKLE motor only. Cutting the knee for the sake of a warm edge would take the support from under the wearer
def fade(T,rule=FADE): return float(np.clip((rule[1]-T)/(rule[1]-rule[0]),0,1))
EXTRA=dict(winding=0.,stage=0.)                                                    # watts put into the knee's motor or its drive stage on top, to try what a published miss would cost
def watts(case,m,T,wiring=None,charge=60,**kw):
    c=D.cases()[case] if isinstance(case,str) else case; z=D.run(c,m,charge,float(min(T[0],200.)),float(min(T[2],200.)),wiring or ENV["wiring"] or WIRING,**kw); q=np.zeros(NL)
    for j,w,h in(("knee",0,1),("ankle",2,3)): q[w]+=D.mean(z[j]["Pcu"])+.6*D.mean(np.abs(D.A["c_e"]*z[j]["wm"]+np.sign(z[j]["wm"])*D.A["T_h"])*np.abs(z[j]["wm"])); q[h]+=max(0.,D.mean(z[j]["Prub"])-.6*D.mean(np.abs(D.A["c_e"]*z[j]["wm"]+np.sign(z[j]["wm"])*D.A["T_h"])*np.abs(z[j]["wm"]))); q[6]+=ENV["stage_x"]*D.mean(z[j]["Pst"])
    q[0]+=EXTRA["winding"]; q[6]+=EXTRA["stage"]; q[7]+=D.A["P_board"]; q[1]+=BRAKE["W"]; I=(z["knee"]["Pe"]+z["ankle"]["Pe"]+D.A["P_board"])/z["V"]; q[5]=D.mean(I**2)*(D.pack(charge)["R"]-D.WIRE_R); return q,z
def near_cell(T):
    """warmest cell, the one beside the knee motor's can 2 mm away: hand sum and constants from the boards' owner's pack_neighbour.py (27 cm2 facing, 2.6 K/W to the nearest cell, 2.8 K/W pack to air), on top of our cells' mean. Air drawn through the gap: only rays cross"""
    a=.06*.045; hr=1/(2/.8-1)*4*5.67e-8*((T[1]+T[5])/2+273.15)**3; g=a*(hr+(0. if ENV["blow"] else .028/.002)); return float(T[5]+max(0.,T[1]-T[5])/(1/g+2.6+1/(.045*8.))*(2.6+1/(.045*8.)))
PACK_MAY=60.                                                                       # C, the maker's warmest surroundings for discharge, P26A sheet
_Q={}
def quick(case,m,T,wiring=None,charge=60,**kw):
    """watts() read from a table over the winding temperature: each motor's losses follow its own winding"""
    k=((case if isinstance(case,str) else hash(np.asarray(case["mankle"]).tobytes()+np.asarray(case["mknee"]).tobytes())),m,json.dumps(wiring or ENV["wiring"] or WIRING),ENV["stage_x"],charge,json.dumps(kw,sort_keys=True)); X=(20.,60.,100.,140.,200.)
    if k not in _Q: _Q[k]=np.array([watts(case,m,np.full(NL,x),wiring,charge,**kw)[0] for x in X])
    Y=_Q[k]; g=lambda x:np.array([np.interp(min(x,200.),X,Y[:,i]) for i in range(NL)]); a,b=g(T[0]),g(T[2]); q=a.copy(); q[2:4]=b[2:4]; q[5:7]=(a[5:7]+b[5:7])/2; return q
def walk(case,m,minutes,T0=None,v=1.25,trousers=None,air=False,until=None,wiring=None,charge=60,dt=2.,**kw):
    """temperatures after so many minutes; stops when a winding reaches `until`. Films and watts renewed as things warm"""
    T=np.full(NL,ROOM) if T0 is None else np.array(T0,float); C=np.array([shape()["C"][n] for n in NODE]); s=0.; k=0
    while s<minutes*60:
        if k%max(1,int(90/dt))==0: G=ours(T,v,trousers); G=solved(G,"walking" if v else "still")[0] if air else G; Am,b=matrix(G); q=watts(case,m,T,wiring,charge,**kw)[0] if "st" in kw or "pk" in kw else quick(case,m,T,wiring,charge,**kw); S=np.linalg.inv(np.diag(C/dt)+Am)
        T=S@(C/dt*T+b+q); s+=dt; k+=1
        if until and max(T[0],T[2])>=until: break
    return T,s/60,q
RATED=63                                               # kg: the walker whose walls the air is solved for; the heaviest that stays below LIM for an hour today
def fading(case,m,minutes=(10,20,60),v=1.25,wiring=None,charge=60,dt=10.,touch=True):
    """an hour with the motors' peak current cut back by FADE as they warm, and by FADE_FRAME as the frame warms (touch); the helper spring stays. What is left at push-off"""
    c=D.cases()[case] if isinstance(case,str) else case; T=np.full(NL,ROOM); C=np.array([shape()["C"][n] for n in NODE]); o={}; n=int(max(minutes)*60/dt); f=np.ones(2); f1=f.copy(); i=int(np.argmax(c["mankle"])); F=dict(knee=1.,ankle=1.)
    for k in range(n+1):
        if k%9==0: Am,b=matrix(ours(T,v)); S=np.linalg.inv(np.diag(C/dt)+Am)
        r=fade(T[4],FADE_FRAME) if touch else 1.; f1=np.array([fade(T[0]),min(fade(T[2]),r)]); f=.8*f+.2*f1; F=dict(knee=float(max(f[0],.02)),ankle=float(max(f[1],.02))); q,z=watts(c,m,T,wiring,charge,peak=F)
        for x in minutes:
            if k==int(x*60/dt): a=z["ankle"]; o[x]=dict(ankle_winding_C=round(float(T[2])),knee_winding_C=round(float(T[0])),frame_C=round(float(T[4])),push_off_asked_Nm=round(float(a["ask"][i])),push_off_given_Nm=round(float(a["give"][i])),of_it_helper_Nm=round(float(D.helper([a["deg"][i]],D.BASE["ankle"])[0])),Nm_per_kg=round(float(a["give"][i])/m,2),motor_current_left_pct=round(100*F["ankle"]),knee_met=bool(D.met(z,("knee",))))
        T=S@(C/dt*T+b+q)
    return o
LINKS={"winding to can, ankle":("ankle_winding","ankle_housing"),"can to frame, ankle":("ankle_housing","frame"),"can to calf shell, ankle (sheet)":("ankle_housing","calf_shell"),"can to inside air, ankle (fins, moving air)":("ankle_housing","inside_air"),"frame to calf shell":("frame","calf_shell"),"frame to front and top covers":("frame","covers"),"frame to foot":("frame","foot"),"frame to room (area, fins, or on through the foot)":("frame","room"),"inside air to covers":("covers","inside_air"),"covers to room":("covers","room"),"inside air to room (vents)":("inside_air","room"),"winding to can, knee":("knee_winding","knee_housing"),"can to frame, knee":("knee_housing","frame")}
def links(m=RATED):
    """degrees the windings lose after an hour when one link gains so many W/K"""
    WHATIF.clear(); b=walk("level_1.25",m,60,dt=15.)[0]; G=ours(b,1.25); o={}
    for n,l in LINKS.items():
        o[n]=dict(now_W_K=round(float(G.get(l,0.)),2))
        for x in(.1,.5,2.): WHATIF.clear(); WHATIF[l]=(1,x); t=walk("level_1.25",m,60,dt=15.)[0]; o[n][f"plus_{x}"]=dict(ankle=round(float(b[2]-t[2]),1),knee=round(float(b[0]-t[0]),1),frame=round(float(b[4]-t[4]),1),calf=round(float(b[9]-t[9]),1))
    WHATIF.clear(); return dict(kg=m,ankle_C=round(float(b[2])),knee_C=round(float(b[0])),links=dict(sorted(o.items(),key=lambda q:-q[1]["plus_0.1"]["ankle"])))
def potted(k,ring=False):
    """winding to can [K/W] when the stator is cast into the housing with a resin of k W/mK: the slot way (bundle takes the resin's k, 0.05 mm gap filled) beside one way for each end's turns. Sizes from the drives' owner: turns r 18.2 to 23.1, bore r 25.04; free side 4.4 mm long, 1.95 mm of resin; the other side 6.95 long, 4 of it with an aluminium ring reaching in to r 23.7 (0.6 of resin, 0.03 joint), and the housing floor behind 0.1 mm of air. ring: the same ring on the free side too"""
    s=shape(); o={}; rs=lambda l,t:2*np.pi*.0236*l*k/t                                        # W/K through t of resin over a length l
    ringed=lambda l:1/(1/rs(l,.0006)+1/(2*np.pi*.025*l*k/3e-5)); inner=lambda l:.0049/3/k/(2*np.pi*.0231*l); floor=np.pi*(.0231**2-.0182**2)*.028/1e-4
    way=lambda l,g:1/(inner(l)+1/g); free=way(.0044,ringed(.004)+rs(.0004,.00195) if ring else rs(.0044,.00195)); other=way(.00695,ringed(.004)+rs(.00295,.00195)+floor)
    for j in("knee","ankle"): p=s[f"R_winding_{j}_parts"]; slot=p["varnish_and_copper"]*K["bundle"]/k+p["slot_liner"]+p["iron"]+p["glue"]*(5e-5/GAP["glue"])*(K["glue"]/k); o[j]=1/(1/slot+free+other)
    return o
@functools.lru_cache(None)
def disc_size(j):
    """area of a side, outer diameter, thickness of the trunnions' thrust disc [m], off the solid"""
    V=leg.verts("kdrive" if j=="knee" else "adrive","trunnion_washer")[0]*1e-3; c=(V.max(0)+V.min(0))/2; r=np.hypot(V[:,0]-c[0],V[:,2]-c[2]); return float(np.pi*(r.max()**2-r.min()**2)),float(2*r.max()),float(np.ptp(V[:,1]))
def discs(j,h_film):
    """bronze thrust discs between housing and frame, both sides [W/K]: two films each, boss, spreading in the 6.5 mm plate. Sizes from the solids; the boss behind it 3 and 7 mm, from the drives' owner"""
    A,b,d=disc_size(j); L_=dict(knee=.003,ankle=.007)[j]; return 2/(2/(h_film*A)+d/60/A+L_/(K["al"]*np.pi/4*b*b)+np.log(.06/(b/2))/(2*np.pi*K["al"]*.0065))
GREASE,DRY=1./1e-4,.028/1e-4                               # W/m2K of one 0.1 mm film: grease at 1 W/mK, or air when someone forgets it
def held_off(j,t=None):
    """drive on glass laminate instead of bronze and grease: a disc each side, t metres thick (None: today's room, 0.3 and 0.5 mm), and a 1 mm bush round each trunnion [W/K]; 0.3 W/mK; sizes and the bush's 0.06 from the drives' owner, assumed"""
    A,_,d=disc_size(j); return 2*(.3/(t or d)*A+.06)
def drawn_ways():
    s=shape(); R=lambda k,g=False:{(j+"_winding",j+"_housing"):(1,1/potted(k,g)[j]-1/s["R_winding_"+j]) for j in("knee","ankle")}; B={**R(1.),**{(j+"_housing","frame"):(1,discs(j,GREASE)) for j in("knee","ankle")}}; off=lambda t:{**R(1.),**{(j+"_housing","frame"):(1,held_off(j,t)-1/s["R_trunnions_"+j]) for j in("knee","ankle")}}; I=off(.001)
    a,k,st=("ankle_housing","calf_shell"),("knee_housing","covers"),("stage","frame"); g=1/3.59+1/5.1; f=("frame","room"); ac=("ankle_housing","covers"); dry={**R(1.),**{(j+"_housing","frame"):(1,discs(j,DRY)) for j in("knee","ankle")}}
    return {"without resin and grease":{},"drawn: resin and greased discs":B,"drawn, but discs put in dry":dry,"drawn, second aluminium ring":{**B,**R(1.,True)},
     "+ sheet, ankle can to calf shell, 0.5 W/K":{**B,a:(1,.5)},"+ that sheet, frame to room 0.3 W/K more":{**B,a:(1,.5),f:(1,.3)},"+ ankle to calf shell and knee to front shells, 0.5 W/K each":{**B,a:(1,.5),k:(1,.5)},
     "held off in today's room, nothing else":off(None),"held off by 1 mm, nothing else":I,"held off by 1 mm, stages on the calf shell":{**I,st:(.1,0),("stage","calf_shell"):(1,g)},"held off by 1 mm, ankle to calf shell 0.5, stages on the front shells":{**I,a:(1,.5),st:(.1,0),("stage","covers"):(1,g)},
     "held off by 1 mm, ankle to calf shell, knee to front shells, 1 W/K each":{**I,a:(1,1.),k:(1,1.)},"held off by 1 mm, both drives to the front shells, 1 W/K each":{**I,ac:(1,1.),k:(1,1.)},"held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K":{**I,ac:(1,1.),k:(1,1.),a:(1,.5),st:(.1,0),("stage","room"):(1,.4)},
     "drawn, with a small blower: 1 litre a second through the leg (assumed)":{**B,("inside_air","room"):(1,1.1),("knee_housing","inside_air"):(4,0),("ankle_housing","inside_air"):(4,0),("frame","inside_air"):(3,0),("covers","inside_air"):(2,0),("calf_shell","inside_air"):(2,0)}}
# ---------------------------------------------------------------- what may be touched
CPSC="US Consumer Product Safety Commission, notice on ATVs, 5 July 2023, table 1, quoting ISO 13732-1: https://www.cpsc.gov/s3fs-public/Federal-Register-Notice-Amendment-to-Standard-for-All-Terrain-Vehicles-Notice-of-Proposed-Rulemaking.pdf"
IEC="IEC 60601-1 as quoted in https://pmc.ncbi.nlm.nih.gov/articles/PMC9677811/ (moulded material, plastic, rubber; small area)"
TC=json.load(open(HERE+"/touch.json"))                                                 # touch.py: the published limits and what they mean for carbon and rubber
SHELL=float(int(TC["layers"]["carbon 1.2 mm, warm sheet that stays warm behind"]["as_safe_as_metal_at_51_for_60_s_C"]))
MAY=dict(winding=LIM,frame=51.,covers=SHELL)          # a hand for up to a minute: bare metal, published; carbon with a warm metal sheet behind, touch.py. Plastic alone might be 60
LONG=dict(winding=LIM,frame=44.,covers=44.)          # a minute or longer: a hand that rests there, a seated leg against the other calf
def ok(P,may=MAY): return max(P[0],P[2])<may["winding"] and P[4]<may["frame"] and max(P[8],P[9])<may["covers"]
def stand(T,minutes,dt=20.):
    """standing still: boards and idle stages only; knee braced, ankle at rest: assumed"""
    C=np.array([shape()["C"][n] for n in NODE]); q=np.zeros(NL); q[7]=D.A["P_board"]; q[6]=2*D.stage()["P_idle"]; P=T.copy()
    for k in range(max(1,int(round(minutes*60/dt)))):
        if k%5==0: A_,b=matrix(ours(T,0.)); S=np.linalg.inv(np.diag(C/dt)+A_)
        T=S@(C/dt*T+b+q); P=np.maximum(P,T)
    return T,P
DAY=dict(what="a carpenter's working day of 8.5 hours on this leg: every 10 minutes 2.25 minutes of walking at 1.25 m/s, the rest standing; a flight of stairs every hour; one unbroken walk of 10 minutes in the third hour; half an hour of lunch",steps="about 12,000 at work",kind="made up by us from published totals",sources="construction workers walked about 15,700 steps a day: https://pmc.ncbi.nlm.nih.gov/articles/PMC10959276/ ; 55 US construction workers had 3 (median 2) bouts of 10 minutes of moderate work a WEEK: https://stacks.cdc.gov/view/cdc/200901 ; people with a below-knee prosthesis: median 4,295 steps a day, the most active twentieth about 10,700: https://pmc.ncbi.nlm.nih.gov/articles/PMC13554556/ . Bout lengths of carpenters on powered legs: nobody has published them that we found")
def day(c,m,may=None):
    """hottest each lump gets in that day; stops early once `may` is broken"""
    T=np.full(NL,ROOM); P=T.copy(); up=dict(D.cases()["stair_up"]); up=D.soft(up) if c.get("soft") else up
    def go(case,t,v,T):
        n=max(1,int(round(t*60/15))); C=np.array([shape()["C"][x] for x in NODE]); A_,b=matrix(ours(T,v)); q=quick(case,m,T); S=np.linalg.inv(np.diag(C/15.)+A_); p=T
        for k in range(n):
            if k and k%8==0: A_,b=matrix(ours(T,v)); q=quick(case,m,T); S=np.linalg.inv(np.diag(C/15.)+A_)
            T=S@(C/15.*T+b+q); p=np.maximum(p,T)
        return T,p
    for h_ in range(17):                                                                   # half hours
        if h_==8: T,p=stand(T,30); continue
        for s in range(3):
            long=h_==5 and s==0
            T,p=go(c,10. if long else 2.25,1.25,T); P=np.maximum(P,p)
            if s==1 and h_%2: T,p=go(up,.25,.5,T); P=np.maximum(P,p)
            T,p=stand(T,7.5); P=np.maximum(P,p)
            if may and not ok(P,may): return P
    return P
BOARD=dict(stop_C=75.,margin_K=7.,imax_A=100.,iderate_A=-20.,maker_margin_K=25.,kind="rule published (github.com/mjbots/moteus at 5d9c669, fw/bldc_servo_control.h and bldc_servo_structs.h, read by the boards' owner); margin 7 is the lead's setting, the maker's is 25",note="the drive board's own thermistor; the allowed current falls from imax at stop - margin towards iderate at the stop; at the stop all torque goes")
def board_amps(T,margin=None):
    """peak of the sine the drive lets through when its thermistor reads T"""
    b=BOARD; m=margin or b["margin_K"]; return 0. if T>=b["stop_C"] else float(np.clip(b["imax_A"]+(T-b["stop_C"]+m)/m*(b["iderate_A"]-b["imax_A"]),0,b["imax_A"]))
def board_C_for(I,margin=None):
    """warmest board that still lets I amperes through"""
    b=BOARD; m=margin or b["margin_K"]; return b["stop_C"]-m+m*(b["imax_A"]-min(I,b["imax_A"]))/(b["imax_A"]-b["iderate_A"])
@functools.lru_cache(None)
def _net(j):
    import electric as E
    top,_=E.comb(j); G,gf,ga=E.network(top); A=np.linalg.inv(np.diag(G.sum(1)+gf+ga)-G); w=np.r_[np.full(6,1/6),0,0]; return float((A@gf)[6]),float((A@ga)[6]),float((A@w)[6]),{"ankle":3.59,"knee":5.1}[j]
def thermistor(j,W,P,off):
    """what the board of joint j reads at W watts: its comb on the frame, or on whatever the stages hang on (off)"""
    a,b,c,R=_net(j); return a*(P[6] if off else P[4]+W*R)+b*P[7]+c*W
_S={}
def stage_now(case,m):
    """watts and peak current of the two stages, windings at 90 C"""
    w=ENV["wiring"] or WIRING; k=(hash(np.asarray(case["mankle"]).tobytes()),m,w)
    if k not in _S: z=D.run(case,m,60,90.,90.,w); _S[k]={j:(D.mean(z[j]["Pst"]),float(np.abs(z[j]["I"]).max())) for j in("knee","ankle")}
    return _S[k]
def board_over(case,m,P,off):
    """K by which the warmer board is past the point where it lets less current through than this walk needs, for each joint; negative: it does not limit"""
    o=[]
    for j,(W,I) in stage_now(case,m).items(): W=W*ENV["stage_x"]; o.append(thermistor(j,W,P,off)-board_C_for(I))
    return max(o)
COPPER=dict(winding=LIM,frame=999.,covers=999.); KG=(40,55,70,85,100,120); LIMITS=dict(copper=COPPER,board=dict(COPPER,board=True),touch_minute=MAY,touch_longer=LONG,all_minute=dict(MAY,board=True),all_longer=dict(LONG,board=True))
def peaks(way,what,push,room,film="less",cloth=False,wiring=None,stage_x=1.,gap=None):
    """hottest each lump gets, by weight"""
    global ROOM
    keep=ROOM,dict(ENV); ROOM=float(room); ENV.update(film=film,cloth=cloth,wiring=wiring,stage_x=stage_x,guard=gap); WHATIF.clear(); WHATIF.update(way); c=D.cases()["level_1.25"]; c=dict(D.soft(c),soft=True) if push==D.PUSH[1] else c
    off=("stage","frame") in way
    try:
        o=[]
        for m in KG:
            P=walk(c,m,60,dt=30.)[0] if what=="hour" else day(c,m); face=P[4]
            if gap: ours(P,1.25); face=ours.guard_C
            o.append(np.r_[P,board_over(c,m,P,off),face])
        return o
    finally: ROOM=keep[0]; ENV.update(keep[1]); WHATIF.clear()
def upto(P,may):
    """heaviest kg inside the limits, straight between the weights; 0: not even 40 kg"""
    r=np.array([max((max(p[0],p[2])-may["winding"]),(p[NL+1] if len(p)>NL else p[4])-(may["frame"] if len(p)<=NL or p[NL+1]==p[4] or may["frame"]!=51. else 60.),max(p[8],p[9])-may["covers"],p[NL] if may.get("board") else -99.) for p in P])
    if r[0]>=0: return 0
    k=np.nonzero(r>=0)[0]
    if not len(k): return KG[-1]
    k=k[0]; return int(KG[k-1]+(KG[k]-KG[k-1])*-r[k-1]/(r[k]-r[k-1]))
def cell(a):
    n,w,what,room,push,cloth,film=a; P=peaks(w,what,push,room,film,cloth,"delta-parallel" if DEL in n else None,1.45 if WORSE in n else 1.,(.0035,"panes" in n) if "guard" in n else None); return n,f"{what}, room {room}, {'trousers' if cloth else 'shorts'}, film {film}, {push} Nm/kg",{k:upto(P,l) for k,l in LIMITS.items()}
DEL,WORSE=", motors in delta",", stage losses 1.45 times higher"
def table():
    """by copper, by copper and a minute's touch, by copper and a longer touch; unlucky film; middle and lucky ones for the hour at 30 C"""
    import multiprocessing as mp
    W=drawn_ways(); d=lambda n:next(k for k in W if k.startswith(n)); B=W[d("drawn: ")]; b=d("drawn: "); own={("stage","frame"):(.1,0),("stage","room"):(1,.4)}; a=d("+ sheet"); q=d("+ ankle to calf"); z=d("held off by 1 mm, both drives to the front shells, ankle")
    use=[(b,B),(b+DEL,B),(b+WORSE,B),("drawn, stages on their own plate in the air",{**B,**own}),("drawn, guard 3.5 mm off, open windows",B),("drawn, guard 3.5 mm off, panes",B),("guard with panes, stages on their own plate",{**B,**own}),(a,W[a]),(q,W[q]),("guard with panes, stages on their own plate, ankle to calf shell, knee to front shells",{**W[q],**own}),(z,W[z]),(d("drawn, with a small blower"),W[d("drawn, with a small blower")])]; J=[(n,w,what,r,p,c,"less") for n,w in use for what in("hour","day") for r in(20,30) for p in D.PUSH for c in(False,True)]+[(n,w,"hour",30,p,False,f) for n,w in use for p in D.PUSH for f in("film","more")]
    o={}
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",4))) as q:
        for n,k,v in q.imap(cell,J,chunksize=16): o.setdefault(n,{})[k]=v
    return o
def board_minutes(m,push,room=30.,cloth=False,own=False):
    """minutes of level walking until the first board starts to cut current, until it lets less through than the walk needs, and until it stops all torque; None: not in four hours"""
    global ROOM
    keep=ROOM,dict(ENV); ROOM=room; ENV.update(cloth=cloth); WHATIF.clear(); WHATIF.update(drawn_ways()["drawn: resin and greased discs"]); own and WHATIF.update({("stage","frame"):(.1,0),("stage","room"):(1,.4)}); c=D.cases()["level_1.25"]; c=D.soft(c) if push==D.PUSH[1] else c; T=None; o=[None]*3
    try:
        for k in range(120):
            T=walk(c,m,2,T0=T,dt=30.)[0]; b=max(thermistor(j,W,T,own) for j,(W,_) in stage_now(c,m).items())
            for i,x in enumerate((board_amps(b)<M.motor(WIRING)["Ipk"],board_over(c,m,T,own)>0,b>=BOARD["stop_C"])):
                if x and o[i] is None: o[i]=2*k+2
            if o[2]: break
        return dict(cuts_from_min=o[0],too_little_for_this_walk_min=o[1],stops_min=o[2])
    finally: ROOM=keep[0]; ENV.update(keep[1]); WHATIF.clear()
def heaviest(way,push,room=30.): return upto(peaks(way,"hour",push,room),COPPER)
def budget(m=80,room=30.,way=None,case="level_1.25"):
    """watts at the end of the hour: what comes into the frame and from whom, and what leaves by which face"""
    global ROOM
    keep=ROOM; ROOM=room; WHATIF.clear(); WHATIF.update(way or {}); T,_,q=walk(case,m,60,dt=20.); G=ours(T,1.25); WHATIF.clear(); ROOM=keep; f=lambda a,b:sum(g*(T[IX[x]]-(room if y=="room" else T[IX[y]]))*(1 if x==a else -1) for (x,y),g in G.items() if (x,y) in((a,b),(b,a)))
    z=watts(case,m,T)[1]; pk,pa=(D.mean(z[j]["Pst"]) for j in("knee","ankle")); b=BRAKE["W"]; r=lambda x:round(float(x),1); st=float(f("stage","frame")); kn=float(f("knee_housing","frame")); share=b/(q[0]+q[1]); A=[FILMS[n]["area_cm2"] for n in SKIN["covers"]]; cv=float(f("covers","room"))
    return dict(kg=m,room_C=room,made_W=dict(ankle_motor_and_screw=r(q[2]+q[3]),knee_motor_and_screw=r(q[0]+q[1]-b),knee_brake_coil=r(b),ankle_stage=r(pa),knee_stage=r(pk),main_board=r(D.A["P_board"]),battery=r(q[5]),all=r(q.sum())),
     into_frame_W=dict(ankle_drive=r(f("ankle_housing","frame")),knee_drive_without_brake=r(kn*(1-share)),knee_brake_coil=r(kn*share),ankle_stage=r(st*pa/(pa+pk)),knee_stage=r(st*pk/(pa+pk)),inside_air_with_board_battery_and_cans=r(f("inside_air","frame"))),
     out_to_room_W=dict(frame=r(f("frame","room")),calf_shell=r(f("calf_shell","room")),front_shells=r(cv*(A[0]+A[1])/sum(A)),cowl=r(cv*A[2]/sum(A)),foot=r(f("foot","room")),stages_direct=r(f("stage","room"))),still_warming_W=r(q.sum()-sum(f(n,"room") for n in NODE)),lumps_C={n:round(float(x)) for n,x in zip(NODE,T)},
     frame_would_shed_at_51_C_W=r(G["frame","room"]*(51-room)),shells_would_shed_at_limit_W=r((G["covers","room"]+G["calf_shell","room"])*(SHELL-room)))
GRAMS={"can to calf shell, ankle (sheet)":("graphite sheet, 1000 W/mK and 2.0 g/cm3, 70 mm of way",2000*.07**2/1000*1000),"frame to calf shell":("aluminium 1050 sheet, 229 W/mK, 50 mm of way",2700*.05**2/229*1000),"frame to front and top covers":("aluminium 1050 sheet, 229 W/mK, 50 mm of way",2700*.05**2/229*1000),"frame to foot":("aluminium bar, 160 W/mK, 120 mm of way",2700*.12**2/160*1000),"frame to room (area, fins, or on through the foot)":("aluminium fins 1 mm thick, both faces at 13 W/m2K",2700*.001/26*1000),"can to frame, ankle":("greased bronze disc and pad, 12 g for 1.5 W/K",8.),"winding to can, ankle":("resin, 15 g for 0.7 W/K",21.)}      # grams for one W/K: way of the heat and material assumed, then density x length2 / conductivity
def rating(case="level_1.25",minutes=60):
    """the old table: copper alone, room 30, one hour, and what each change gains"""
    o={}
    for n,w in drawn_ways().items():
        o[n]=dict(gains_W_K={a+" > "+b:round(float(x[1]),2) for (a,b),x in w.items()},**{str(p):heaviest(w,p) for p in D.PUSH}); WHATIF.clear(); WHATIF.update(w); T=walk("level_1.25",RATED,minutes,dt=20.)[0]; WHATIF.clear(); o[n]["at_rated_kg_C"]={x:round(float(T[IX[x]])) for x in("ankle_winding","knee_winding","frame","covers","calf_shell")}
    return o
def hook(o):
    """writes the ranking into HEAT-HOOK.md, so that it never drifts from the sum"""
    f=HERE+"/HEAT-HOOK.md"; t=open(f).read(); a=t.split("## Touch comes first")[0].split("## What each link is worth")[0]; q=o["links"]; W=o["walls_at_the_hour_C"]; own={"can to calf shell, ankle (sheet)":"drives, covers","winding to can, ankle":"drives (potting)","frame to room (area, fins, or on through the foot)":"frame, foot","can to inside air, ankle (fins, moving air)":"drives, air","frame to calf shell":"frame, covers","frame to front and top covers":"frame, covers","frame to foot":"frame, foot","inside air to room (vents)":"covers, air","can to frame, ankle":"drives, frame","inside air to covers":"covers","covers to room":"covers","winding to can, knee":"drives (potting)","can to frame, knee":"drives, frame"}; c=lambda z:f"{z['ankle']:.0f} ({z['knee']:.0f})"
    fl=sorted(q["links"].items(),key=lambda z:-z[1]["plus_0.5"]["frame"]); T=o["what_a_day_allows_kg"]; col=[(w,r) for w in("hour","day") for r in(20,30)]; B=o["budget"]; TCL=TC["layers"]
    ce=lambda v,w,r,c,k,f="less":" / ".join(str(v[f"{w}, room {r}, {c}, film {f}, {p} Nm/kg"][k] or "<40") for p in D.PUSH); row=lambda c:"".join(f"| {n} | {lab} | "+" | ".join(ce(v,w,r,c,k) for w,r in col)+" |\n" for n,v in T.items() for lab,k in(("copper","copper"),("board","board"),("a minute's touch","touch_minute"),("**all, a minute**","all_minute"),("all, 44 C","all_longer")))
    head="| change | limit | hour, 20 C | hour, 30 C | working day, 20 C | working day, 30 C |\n|---|---|---|---|---|---|\n"
    Z=B[str(D.PUSH[0])],B[str(D.PUSH[1])]; bm=o["board"]["minutes"]
    a+=f"""## Touch comes first

**At their touch limits the frame can shed {Z[0]['frame_would_shed_at_51_C_W']:.0f} W and all shells together {Z[0]['shells_would_shed_at_limit_W']:.0f} W; the leg makes {Z[1]['made_W']['all']:.0f} to {Z[0]['made_W']['all']:.0f} W at 80 kg (30 C room, level, 1.25 m/s, shorts).**

The drive boards come before that: each cuts its current by the maker's rule from {BOARD['stop_C']-BOARD['margin_K']:.0f} C (margin {BOARD['margin_K']:.0f} K, his own is 25) and stops all torque at 75 C on its own thermistor. Minutes of level walking at 30 C, long trousers, until it starts to cut / until this walk gets too little / until it stops, stages on the frame as drawn, then on their own plate in the air (0.4 W/K, assumed):

| walker | on the frame | own plate |
|---|---|---|
"""+"".join(f"| {m} kg, {p} Nm/kg | "+" | ".join(" / ".join("never" if x is None else str(x) for x in bm[f"{m} kg, {p} Nm/kg, trousers, {pl}"].values()) for pl in("on the frame","own plate"))+" |\n" for m in(60,80,100) for p in D.PUSH)+f"""
Written by `python heat.py`; computed, nothing is built. A rating holds only if the windings stay below {LIM:.0f} C **and** no reachable face is too hot. A hand for up to a minute: bare metal {MAY['frame']:.0f} C, plastic 60 C ([ISO 13732-1 as quoted by the US Consumer Product Safety Commission]({CPSC.split(': ')[-1]})). That table names neither carbon nor rubber. By our own skin model (touch.py, on the careful side of NASA's published rule by 1 to 12 K) 1 mm of rubber on a warm frame is as safe as bare metal at 51 C up to {TCL['1 mm rubber on the frame']['as_safe_as_metal_at_51_for_60_s_C']} C, and carbon with a warm metal sheet behind it up to {TCL['carbon 1.2 mm, warm sheet that stays warm behind']['as_safe_as_metal_at_51_for_60_s_C']} C: so {SHELL:.0f} C for the shells here. "Longer touch": a minute or more, 44 C on every face (a hand that rests, a seated leg against the other calf). No rubber is counted: strips on the edges leave the flat faces bare.
Kilograms at {D.PUSH[0]} / {D.PUSH[1]} Nm/kg of push-off (able-bodied / wearers of the Open Source Leg), motors in star where not said, level, 1.25 m/s, film on the outside on the unlucky side (frame 7.8 W/m2K), rays apart (emissivity: frame {EPS['al_black']}, carbon {EPS['carbon']}).

Shorts, wind reaches the leg:

{head}{row('shorts')}
Long trousers, no wind:

{head}{row('trousers')}
The same hour at 30 C in shorts, a minute's touch, by film on the frame:

| change | 7.8 | 9.7 | 13.6 |
|---|---|---|---|
"""+"".join(f"| {n} | "+" | ".join(ce(v,"hour",30,"shorts","touch_minute",f) for f in("less","film","more"))+" |\n" for n,v in T.items())+f"""
The working day: {DAY['what']}; {DAY['steps']}. {DAY['kind'].capitalize()}: {DAY['sources']}.

## Where the watts go

80 kg, room 30 C, end of an hour at 1.25 m/s, drawn leg (resin, greased discs), motors in star, shorts, unlucky film. Brake coil {BRAKE['W']} W at {BRAKE['A']} A, may be {BRAKE['span_W'][0]} to {BRAKE['span_W'][1]}: assumed.

| | {D.PUSH[0]} Nm/kg | {D.PUSH[1]} Nm/kg |
|---|---|---|
"""+"".join(f"| {lab}: {k.replace('_',' ')} | {B[str(D.PUSH[0])][g][k]} | {B[str(D.PUSH[1])][g][k]} |\n" for lab,g in(("made","made_W"),("into the frame","into_frame_W"),("out to the room","out_to_room_W")) for k in B[str(D.PUSH[0])][g])+f"""| **frame C** | {B[str(D.PUSH[0])]['lumps_C']['frame']} | {B[str(D.PUSH[1])]['lumps_C']['frame']} |
| the frame may shed at 51 C | {B[str(D.PUSH[0])]['frame_would_shed_at_51_C_W']} | {B[str(D.PUSH[1])]['frame_would_shed_at_51_C_W']} |
| all shells at {SHELL:.0f} C | {B[str(D.PUSH[0])]['shells_would_shed_at_limit_W']} | {B[str(D.PUSH[1])]['shells_would_shed_at_limit_W']} |

## What cools the frame's face

Walker of {q['kg']} kg, one hour, room {ROOM:.0f} C: frame {W['frame']} C, calf shell {W['calf_shell']} C. Degrees the frame's face loses when one link gains 0.1 or 0.5 W/K (minus: it gets hotter); ankle winding in brackets. Grams: what the metal path weighs for one W/K, way and material assumed.

| link | +0.1 | +0.5 | g for 1 W/K | frame degrees for 10 g |
|---|---|---|---|---|
"""+"".join(f"| {n} | {l['plus_0.1']['frame']:.1f} ({l['plus_0.1']['ankle']:.0f}) | {l['plus_0.5']['frame']:.1f} ({l['plus_0.5']['ankle']:.0f}) | "+(f"{GRAMS[n][1]:.0f}, {GRAMS[n][0]} | {l['plus_0.1']['frame']*100/GRAMS[n][1]:.1f} |\n" if n in GRAMS else "- | - |\n") for n,l in fl)+f"""
## What each link is worth

Written by `python heat.py`; computed, nothing is built. Walker of {q['kg']} kg, level, 1.25 m/s, one hour, room {ROOM:.0f} C, able-bodied push-off ({D.PUSH[0]} Nm/kg): ankle winding {q['ankle_C']} C, knee winding {q['knee_C']} C, frame {W['frame']} C. Degrees the **ankle winding** loses when one link alone gains 0.1, 0.5 or 2 W/K; knee winding in brackets.

| link | now W/K | +0.1 | +0.5 | +2 | whose |
|---|---|---|---|---|---|
"""+"".join(f"| {n} | {l['now_W_K']:.2f} | {c(l['plus_0.1'])} | {c(l['plus_0.5'])} | {c(l['plus_2.0'])} | {own[n]} |\n" for n,l in q["links"].items())+f"""
Heaviest walker below {LIM:.0f} C for the hour, at {D.PUSH[0]} Nm/kg (able-bodied) and at {D.PUSH[1]} (wearers of the Open Source Leg), and the three temperatures at {q['kg']} kg:

| change | {D.PUSH[0]} | {D.PUSH[1]} | ankle winding, knee winding, frame, covers, calf shell C |
|---|---|---|---|
"""+"".join(f"| {n} | {v[str(D.PUSH[0])]} kg | {v[str(D.PUSH[1])]} kg | "+", ".join(str(x) for x in v["at_rated_kg_C"].values())+" |\n" for n,v in o["hour_rating_kg"].items())+"""
A better path into the frame (greased discs) cools the windings and makes the frame hotter to the touch; a path into the calf shell cools both. The sum treats the calf shell as one temperature: that needs a metal or graphite sheet bonded inside it, since carbon laminate conducts badly along its face. The foot is counted in a shoe, 5 W/m2K over 450 cm2, joined to the frame by 0.1 W/K today: all assumed.
"""
    open(f,"w").write(a)
def small(m=60):
    """four numbers a motor for a live sum: winding, can, one frame between both, room. Frame to room is chosen so that the hour ends as in the full sum; the miss half way is printed"""
    T,_,q=walk("level_1.25",m,60,dt=10.); s=shape(); G=ours(T,1.25); g={j:G[j+"_housing","frame"] for j in("knee","ankle")}; C=s["C"]; Cf=C["frame"]+C["inside_air"]+.5*C["covers"]+C["stage"]
    def run(gr,minutes=60):
        X=np.full(5,ROOM); dt=5.                                                                # knee winding, can, ankle winding, can, frame
        for _ in range(int(minutes*60/dt)):
            a,b=(X[0]-X[1])/s["R_winding_knee"],(X[2]-X[3])/s["R_winding_ankle"]; c,d=g["knee"]*(X[1]-X[4]),g["ankle"]*(X[3]-X[4]); w=watts("level_1.25",m,np.array([X[0],X[1],X[2],X[3],0,0,0,0,0]))[0] if _%12==0 else w
            X=X+dt*np.array([(w[0]-a)/C["knee_winding"],(w[1]+a-c)/C["knee_housing"],(w[2]-b)/C["ankle_winding"],(w[3]+b-d)/C["ankle_housing"],(w[6]+w[7]+c+d-gr*(X[4]-ROOM))/Cf])
        return X
    lo,hi=.1,4.
    for _ in range(12): x=(lo+hi)/2; lo,hi=(x,hi) if run(x)[2]>T[2] else (lo,x)
    h=walk("level_1.25",m,20,dt=10.)[0]; r=run(x,20); return dict(frame_to_room_K_per_W=round(1/x,2),frame_J_per_K=round(float(Cf)),knee_can_to_frame_K_per_W=round(float(1/g["knee"]),2),ankle_can_to_frame_K_per_W=round(float(1/g["ankle"]),2),miss_at_20_min_C=dict(ankle=round(float(r[2]-h[2]),1),knee=round(float(r[0]-h[0]),1)),miss_at_60_min_C=dict(ankle=round(float(run(x)[2]-T[2]),1),knee=round(float(run(x)[0]-T[0]),1)))
def main():
    s=shape(); o=dict(made_from=leg.fingerprint(),wiring_used=WIRING,wiring_in_the_solids=D.wired(),room_C=ROOM,limit_C=LIM,lumps=NODE,shape={k:v for k,v in s.items()},conductivity_W_mK=K,assumed="films by textbook fits; contact gaps, pad and bundle conductivity; how housings see frame and covers; half a clo for trousers"); W={}
    for m in(60,80,100):
        T,t,q=walk("level_1.25",m,60); a={n:round(float(x),1) for n,x in zip(NODE,T)}; Tt,_,_=walk("level_1.25",m,60,trousers=True); _,tl,_=walk("level_1.25",m,240,until=LIM); T2,ts,_=walk("stair_up",m,30,T0=T,v=.5,until=LIM,charge=30); Ta,_,_=walk("level_1.25",m,60,air=True) if os.path.exists(AIR) else (None,0,0)
        W[m]=dict(after_1h_walk_C=a,with_trousers_C={n:round(float(x),1) for n,x in zip(NODE,Tt)},with_solved_air_C=None if Ta is None else {n:round(float(x),1) for n,x in zip(NODE,Ta)},watts={n:round(float(x),2) for n,x in zip(NODE,q)},minutes_of_walking_to_limit=None if tl>=239 else round(tl,1),stairs_then_minutes_to_limit=None if ts>=29.9 else round(ts,2),stairs_then_steps=None if ts>=29.9 else int(ts*60/D.cases()["stair_up"]["T"]*2))
    o["walkers"]=W; o["links"]=links(); o["hour_rating_kg"]=rating(); o["touch"]={k:TC[k] for k in("iso","iec","layers")}; o["may_C"]=MAY; o["day"]=DAY; o["brake_coil"]=BRAKE; o["board"]=dict(BOARD,minutes={f"{m} kg, {p} Nm/kg, {cl}, {pl}":board_minutes(m,p,30.,cl=="trousers",pl=="own plate") for m in(60,80,100) for p in D.PUSH for cl in("shorts","trousers") for pl in("on the frame","own plate")}); W0=drawn_ways()["drawn: resin and greased discs"]; o["budget"]={str(p):budget(80,30.,W0,c) for p,c in zip(D.PUSH,(D.cases()["level_1.25"],D.soft(D.cases()["level_1.25"])))}; o["what_a_day_allows_kg"]=table(); T=walk("level_1.25",RATED,60)[0]; o["walls_at_the_hour_C"]={n:round(float(x)) for n,x in zip(NODE,T)}; hook(o); o["fade_C"]=FADE; o["fade_frame_C"]=FADE_FRAME; o["fading"]={m:{n:fading(c,m) for n,c in(("push-off asked 1.51 Nm/kg",D.cases()["level_1.25"]),("push-off asked 1.2 Nm/kg",D.soft(D.cases()["level_1.25"])))} for m in(60,80,100)}
    o["model_error_seen"]={"what":"the same way of reckoning on two published motors, motor.json","winding rise, pct":[c["miss_pct"] for c in json.load(open(HERE+"/motor.json"))["checks"] if "K above" in c["unit"]]}
    walls={}
    for case,v,T in(("walking",1.25,walk("level_1.25",RATED,60)[0]),("still",0.,None)):
        if T is None: T=Tw                                                                      # just stopped
        Tw=T
        G=ours(T,v); t=lambda n:float(T[IX[n]]); f=lambda a,b:round(G.get((a,b),0.)*(t(a)-(ROOM if b=="room" else t(b))),2)
        walls[case]=dict(room_C=ROOM,wind_m_s=v,expected_inside_air_C=round(t("inside_air"),1),walls={"knee_motor":dict(T_C=round(t("knee_housing"),1),W=f("knee_housing","inside_air"),area_cm2=round(s["A_knee_housing"]*1e4)),"ankle_motor":dict(T_C=round(t("ankle_housing"),1),W=f("ankle_housing","inside_air"),area_cm2=round(s["A_ankle_housing"]*1e4)),"frame":dict(T_C=round(t("frame"),1),W=f("frame","room"),area_cm2=round(s["A_frame_out"]*1e4)),"frame_inside":dict(T_C=round(t("frame"),1),W=f("frame","inside_air"),area_cm2=round(s["A_frame_in"]*1e4)),
            **{n:dict(T_C=round(t("calf_shell" if n[:4]=="calf" else "covers"),1),W=None) for n in("shin_lower","shin_upper","calf_lower","calf_upper","brow")},**{n+"_inside":dict(T_C=round(t("calf_shell" if n[:4]=="calf" else "covers"),1),W=None) for n in("shin_lower","shin_upper","calf_lower","calf_upper","brow")},"battery":dict(T_C=round(t("cells"),1),W=f("cells","inside_air")),"drive_boards":dict(T_C=round(t("stage"),1),W=f("stage","inside_air"))})
    json.dump(dict(ready=True,made_from=o["made_from"],person=f"{RATED} kg, an hour at 1.25 m/s, the ankle of 24 Dec (helper spring, no series spring)",cases=walls),open(HERE+"/heat_walls.json","w"),indent=1); return o
def say(o):
    s=o["shape"]; print(f"winding to housing {s['R_winding_knee']:.2f} and {s['R_winding_ankle']:.2f} K/W (measured on another motor: 0.5 to 1.3); housings {s['A_knee_housing']*1e4:.0f} and {s['A_ankle_housing']*1e4:.0f} cm2; ankle pads to the frame {s['G_pads_ankle']:.1f} W/K ({s['heat_pads_drawn']} drawn); frame outside {s['A_frame_out']*1e4:.0f} cm2, covers {s['A_covers']*1e4:.0f} cm2")
    for m,w in o["walkers"].items(): a=w["after_1h_walk_C"]; print(f"  {m} kg, an hour at 1.25 m/s, room {ROOM:.0f} C: windings knee {a['knee_winding']:.0f}, ankle {a['ankle_winding']:.0f} C (trousers {w['with_trousers_C']['knee_winding']:.0f}, {w['with_trousers_C']['ankle_winding']:.0f}); ankle makes {w['watts']['ankle_winding']:.1f} W; reaches {LIM:.0f} C after "+(f"{w['minutes_of_walking_to_limit']:.0f} min" if w["minutes_of_walking_to_limit"] else "never")+"; then stairs: "+(f"{w['stairs_then_steps']} steps to {LIM:.0f} C" if w["stairs_then_steps"] else "no limit in 30 min")+("" if not w["with_solved_air_C"] else f"; with the solved air knee {w['with_solved_air_C']['knee_winding']:.0f}, ankle {w['with_solved_air_C']['ankle_winding']:.0f}"))
    q=o["links"]; print(f"degrees the ankle winding loses (knee in brackets) at {q['kg']} kg, {q['ankle_C']} C, per link and W/K gained:")
    for n,l in q["links"].items(): print(f"  {n:52s}now {l['now_W_K']:.2f}; "+"; ".join(f"+{x}: {l['plus_'+x]['ankle']:.1f} ({l['plus_'+x]['knee']:.1f})" for x in("0.1","0.5","2.0")))
    print("heaviest for the hour at 1.51 / 1.2 Nm/kg, and what each change does:"); [print(f"  {n:70s}{v['1.51']} / {v['1.2']} kg; at {q['kg']} kg {v['at_rated_kg_C']}; {v['gains_W_K']}") for n,v in o["hour_rating_kg"].items()]; print("lumps at the hour,",q["kg"],"kg:",o["walls_at_the_hour_C"]); print("room 30, fade from",o["fade_C"][0],"to",o["fade_C"][1],"C at the winding and from",o["fade_frame_C"][0],"to",o["fade_frame_C"][1],"at the frame:")
    for m,A in o["fading"].items():
        for n,B in A.items(): print(f"  {m} kg, {n}: "+"; ".join(f"{t} min {b['push_off_given_Nm']} of {b['push_off_asked_Nm']} Nm ({b['Nm_per_kg']} Nm/kg, helper {b['of_it_helper_Nm']}), winding {b['ankle_winding_C']}/{b['knee_winding_C']} C, frame {b['frame_C']}, knee {'met' if b['knee_met'] else 'short'}" for t,b in B.items()))
def check():
    bad=[]
    def t(ok,x): print("ok  " if ok else "FAIL",x); bad.append(x) if not ok else None
    F=json.load(open(HERE+"/heat.json")); t(F["made_from"]==leg.fingerprint(),"heat.json is from the solids as they are now"); s=shape(); a=2*np.pi*.027*.074+2*np.pi*.027**2; t(abs(s["A_knee_housing"]/a-1)<.12,f"knee housing {s['A_knee_housing']*1e4:.0f} cm2, a plain can by hand {a*1e4:.0f}")
    T,_,q=walk("level_1.25",80,1500,dt=120.); G=ours(T,1.25); out=sum(g*(T[IX[p]]-ROOM) for (p,r),g in G.items() if r=="room"); t(abs(out/q.sum()-1)<.03,f"after a day {q.sum():.2f} W go in, {out:.2f} W go out"); T,_,_=walk("level_1.25",80,60); t(abs(T[2]-F["walkers"]["80"]["after_1h_walk_C"]["ankle_winding"])<.3,f"ankle winding {T[2]:.1f} C as stored"); return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/heat.json","w"),indent=1,default=float); say(o)
