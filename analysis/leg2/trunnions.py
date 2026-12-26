"""python analysis/leg2/trunnions.py     trunnions of both drives that tilt with the frame: hand comparison of four ways, and the heat bridge they need. A second; writes trunnions.json
Asked: tilt of 1.5 degrees or more without play in the pushing direction, one side fixed along the axis, the other sliding .6 mm.
Bearing figures and the life rule are read in SKF's catalogue of spherical plain bearings (sizes and ratings: its product table, clearance and highest frictional moment: its table 4, life: page 54, friction: its table 1): SRC. Loads: drivejoints.py, 100 kg, half to each side.
ASSUMED: 50 strides a minute; bronze takes 100 MPa again and again and 300 once; needles as steel on steel; ball diameters 13 and 16 of the two smaller rings. Nothing was built or measured."""
import json,os; from math import *
H=os.path.dirname(os.path.abspath(__file__)); SRC="https://cdn.skfmediahub.skf.com/api/public/0901d19680154a05/pdf_preview_medium/0901d19680154a05_pdf_preview_medium.pdf"
GE={"GE 8 C":dict(d=8,D=16,B=8,C=5,tilt=15,Cdyn=5.85,C0=14.6,g=8,dk=13.,clear_um=28),"GE 10 C":dict(d=10,D=19,B=9,C=6,tilt=12,Cdyn=8.65,C0=21.6,g=12,dk=16.,clear_um=28),"GE 12 C":dict(d=12,D=22,B=10,C=7,tilt=10,Cdyn=11.4,C0=28.5,g=17,dk=18.,clear_um=28)}
J=dict(knee=dict(once=4252/2,step=2252/2,half_swing=3.05,arm_mm=(33.9,53.9),old_play=.10),ankle=dict(once=3900/2,step=2300/2,half_swing=1.9,arm_mm=(40.,46.),old_play=.11))
f=50.
def ge(n,j):
    b,q=GE[n],J[j]; p=lambda F: 100*F/1000/b["Cdyn"]; v=5.82e-7*b["dk"]*q["half_swing"]*f; h=.2*1400/(p(q["step"])**1.3*v); play=b["clear_um"]/1000
    return dict(ring=n,size=f"{b['d']} x {b['D']} x {b['B']}, outer ring {b['C']} wide",tilt_deg=b["tilt"],MPa_once=round(p(q["once"]),1),may_once=250,MPa_each_step=round(p(q["step"]),1),may_each_step=40,static_safety=round(b["C0"]*1000/q["once"],1),life_million_swings=round(60*f*h/1e6,1),play_mm_at_most=play,joint_moves_free_deg=[round(degrees(play/a),3) for a in reversed(q["arm_mm"])],before_deg=[round(degrees(q["old_play"]/a),2) for a in reversed(q["arm_mm"])],friction_Nm_each_at_step=[round(.5*m*q["step"]/1000*b["dk"],2) for m in(.05,.25)],grams=b["g"])
def crown(j,r,L,bore,Rc=150.):
    """barrel-shaped hard sleeve in a plain bronze bush: Hertz, long ellipse taken as mean of both curvatures"""
    q=J[j]; Es=1/(.91/206000+.88/110000); R=sqrt(1/(1/r-1/(r+bore/2))*Rc); P=lambda F:(6*F*Es**2/(pi**3*R*R))**(1/3)
    return dict(barrel_mm=Rc,contact_wanders_mm_at_1_5_deg=round(Rc*radians(1.5),1),of_length=L,MPa_peak_once=round(P(q["once"])),MPa_peak_each_step=round(P(q["step"])),bronze_may=[300,100],play_mm=bore)
def own_ball(j,R,w):
    q=J[j]; A=2*R*w; return dict(ball_mm=2*R,seat_mm=w,MPa_once=round(q["once"]/A,1),MPa_each_step=round(q["step"]/A,1),wear="grease only; steel on bronze may have 50 again and again, 80 once (same catalogue, specific load factors); no life without a grease plan",play="as good as it is lapped, .02 to .04: assumed")
def needles(j,d,n,l,dn):
    q=J[j]; Q=5*q["once"]/n; return dict(needles=n,N_on_the_worst_once=round(Q),swing_moves_each_needle_mm=round(radians(2*q["half_swing"])*d/4,2),spacing_mm=round(pi*(d+dn)/n,2),verdict="each needle rolls less than one spacing: it works its own dent into the race and no fresh grease comes in; a crown gives only part of a degree: textbook, not opened")
eye=100*2.252/8.65
out=dict(about=__doc__.split("     ")[1].split("\n")[0],source=SRC,ways={"1 bought ball ring, PTFE on sintered bronze":dict(knee=ge("GE 12 C","knee"),ankle=ge("GE 8 C","ankle")),"2 barrel-shaped sleeve in today's bush":dict(knee=crown("knee",6.5,11,.1),ankle=crown("ankle",5.,5,.1)),"3 our own ball on the pin in a split bronze seat":dict(knee=own_ball("knee",9.,7.),ankle=own_ball("ankle",6.5,5.)),"4 crowned needle ring":dict(knee=needles("knee",12.,16,8.,2.),ankle=needles("ankle",8.,12,6.,2.))},
 rod_eye_at_the_knee=dict(tilts_now_deg=round(degrees(.12/18.4),2),as_ball_ring=dict(MPa_each_step=round(eye,1),life_million_strides=round(60*f*.2*1400/(eye**1.3*5.82e-7*16*40*f)/1e6,2)),verdict="a GE 10 C in the eye would turn 80 degrees at every stair step: by the same rule its life is far too short. The eye must stay a plain bush for turning; if it has to tilt more than now, the bush gets a barrel-shaped back"),
 stub=dict(knee="aluminium d 12 in the ring: %.0f MPa in the stumble before its corner, which is solved in drivenotch.py; the d 11.2 stub before it %.0f"%(4252/2*5.5/(pi/4*(6**4-1.25**4)/6),4252/2*6/(pi/4*(5.6**4-1.25**4)/5.6)),ankle="steel pin 8, bored 3.2: %.0f MPa in the trip, %.0f at each step"%tuple(F*4.2/(pi/4*(4**4-1.6**4)/4) for F in(1950,1150))),
 chosen="")
# ---- heat bridge from can to frame: a pack of foils in a U, clamped at both ends, lying in the plane of the swing's push (x) and the plates' closing (y), its width along z
# It sits straight below (knee) or above (ankle) the pivot, for there the swing moves it along x only, which the U takes by bending; to the sides the swing would pull it in its stiff direction.
import numpy as np
PGS="https://industrial.panasonic.com/cdbs/www-data/pdf/AYA0000/AYA0000C28.pdf"           # sheet of 70 micrometres: 1000 W/mK along, 1.21 g/cm3, 20 MPa, 10000 folds, conducts electricity: read there
FOIL={"graphite sheet":dict(t=.07,k=1000,rho=1.21,film=.02),"copper foil":dict(t=.025,k=390,rho=8.96,film=0.)}
def u_strain(R,leg,dx,dy,t):
    """linear bending of a clamped U: legs along x, bend of radius R; far end moved by dx, dy without turning. Largest strain in one foil that slides freely on the next"""
    n=400; a=np.linspace(0,np.pi,n); X=np.r_[np.linspace(-leg,0,n),R*np.sin(a),np.linspace(0,-leg,n)]; Y=np.r_[np.zeros(n),R-R*np.cos(a),np.full(n,2*R)]; w=np.r_[np.full(n,leg/n),np.full(n,np.pi*R/n),np.full(n,leg/n)]
    B=np.stack([np.ones(3*n),-(Y-Y[-1]),X-X[-1]]); K=(B*w)@B.T; m=np.linalg.solve(K,[0,dx,dy]); return float(np.abs(m@B).max()*t/2)
def bridge(j,mat,R,leg,wide,n,r,lug=10.):
    f=FOIL[mat]; free=pi*R+2*leg; A=wide*n*f["t"]; G=f["k"]*A/free/1000; a=wide*lug*1e-6
    tot=lambda h: 1/(1/G+2/(h*a)); step=radians(J[j]["half_swing"])*r; full=radians(dict(knee=4.7,ankle=1.9)[j])*r
    return dict(material=mat,foils=n,foil_mm=f["t"],pack_mm=round(n*(f["t"]+f["film"]),2),wide_mm=wide,free_length_mm=round(free,1),bend_radius_mm=R,lug_mm=[wide,lug],W_K_foils_alone=round(G,2),W_K_a_side_low_high=[round(tot(4e3),2),round(tot(2e4),2)],grams_a_side=round(A*(free+2*lug)*f["rho"]/1000,1),
        moves_x_mm_each_step=round(step,2),moves_x_mm_whole_travel=round(full,2),strain_each_step_pct=round(100*u_strain(R,leg,step,.2,f["t"]),3),strain_whole_travel_pct=round(100*u_strain(R,leg,full,.6,f["t"]),3))
out["heat_bridge"]=dict(source=PGS,asked="1 W/K a drive, half a side: heat.py's owner",assumed="contact of a lug 4000 to 20000 W/m2K, pressed by two M2.5 screws on bare metal; copper 390 W/mK; plates move 0.2 each step and 0.6 at most in y; annealed copper foil bears about 0.1 per cent five million times; graphite: the maker tests 10000 folds, nothing beyond is known",
 knee={m:bridge("knee",m,4.5,7.,24.,n,30.,12.) for m,n in(("graphite sheet",12),("copper foil",64))},ankle={m:bridge("ankle",m,2.9,7.,24.,n,34.,12.) for m,n in(("graphite sheet",12),("copper foil",64))},
 fold_test_strain_pct="at a bend of radius 5, if that is the maker's test, .07/10 = 0.7 per cent",electric="ties the can to the frame, a few milliohm: wanted as the earth way")
# ---- the stiffer frame section (its owner's first coarse solve, not final): each bore's own tilt, degrees, at each step and at most once. Then a flat barrel in today's bush and a greased disc may do, without rings and foils
def flat(j,step,once,L,play,area,air):
    Rc=round(L/2/tan(radians(once))*1.1,-1); c=crown(j,J[j]["r"],L,play,Rc); half=.5*air
    return dict(tilt_each_step=step,tilt_once=once,off_over_the_bush_mm=[round(radians(a)*L,3) for a in(step,once)],barrel_mm=Rc,MPa_peak_each_step=c["MPa_peak_each_step"],MPa_peak_once=c["MPa_peak_once"],play_mm=play,disc_air_mm_a_side=air,disc_W_K_a_side=[round(k*area*1e-6/(air*1e-3),2) for k in(.15,.3)])
J["knee"]["r"]=6.5; J["ankle"]["r"]=5.
out["if_the_stiffer_frame_holds"]=dict(assumed="grease .15 to .3 W/mK filling the air beside the disc; bronze bears 100 MPa again and again",knee=flat("knee",.21,.54,11.,.05,336.,.10),ankle=flat("ankle",.05,.18,5.1,.05,241.,.10))
# ---- 24 December, asked by the lead: no lining against its maker's word on tilt. Tilts now from the frame's fine run F5 (260 000 elements, joints glued), ten per cent kept in hand
BUSH="https://cdn.skfmediahub.skf.com/api/public/0901d19680090e01/pdf_preview_medium/0901d19680090e01_pdf_preview_medium.pdf"; WOUND="https://cdn.skfmediahub.skf.com/api/public/0901d19680154acc/pdf_preview_medium/0901d19680154acc_pdf_preview_medium.pdf"
F5=dict(knee=dict(each_step=.203,once=.513),ankle=dict(each_step=.053,once=.171))
def disc_G(ro,ri,air=.10): A=pi*(ro*ro-ri*ri); return [round(k*A*1e-6/(air*1e-3),2) for k in(.15,.3)]
def ring_G(n,pin):
    """W/K from the drive's body through pin and ball ring into the plate; pin: list of (W/mK, bore, outside, length) in a row; the ball's seat, half pressed and half .014 of air: 600 to 1500 W/m2K, assumed; pin in ball 3000 to 8000"""
    q=GE[n]; o=[]
    for hs,hp in((600,3000),(1500,8000)): o.append(round(1/(sum(l*1e-3/(k*pi/4*(D*D-d*d)*1e-6) for k,d,D,l in pin)+1/(hp*pi*q["d"]*q["B"]*1e-6)+log(q["dk"]/q["d"])/(2*pi*40*q["B"]*1e-3)+1/(hs*pi*q["dk"]*q["C"]*1e-6)+log(q["D"]/q["dk"])/(2*pi*40*q["C"]*1e-3)),2))
    return o
add=lambda a,b:[round(x+y,2) for x,y in zip(a,b)]; RK,RA=ring_G("GE 12 C",[(160,2.8,10.4,5.5)]),ring_G("GE 8 C",[(40,3.2,8.,5.)]); GK,GA=ge("GE 12 C","knee"),ge("GE 8 C","ankle")
out["tilt_by_the_makers_word"]=dict(frame_tilt_deg=dict(F5,source="the frame's owner, run F5; up to 18 per cent more from coarse to fine mesh, screws and joints glued: the real frame is softer"),
 today_disc_W_K_a_side=dict(knee=disc_G(12.3,6.65),ankle=disc_G(9.9,4.6)),
 ways={"PTFE composite bush on a barrel":dict(maker="'Insensitive to misalignment': 'not suitable' (SKF bushings, thrust washers and strips, page 19, column PTFE composite)",source=BUSH,limit_MPa=[80,250],MPa_strip_each_step=[25.1,33.8],MPa_peak_each_step=[126,153],note="the sheet gives force over bore times width and does not say whether a strip or a peak may be held against it",heat_W_K_a_side=dict(knee=disc_G(11,6.65),ankle=disc_G(9.9,4.6)),verdict="falls: only our own sum speaks for it"),
  "wound fibre bush":dict(maker="'Insensitive to misalignment': 'good' (same page, column Filament wound); 'Insensitivity to edge loading and misalignment' (its own leaflet, page 3)",source=[BUSH,WOUND],limit_MPa=[140,200],small_play="'Small operating clearance': 'not suitable'",smallest_bore_in_stock=20,verdict="falls: our pins are 13 and 10; a bore of 20 would need a new stub and a hole near 24 in the plate, with play the crank feels at each step"),
  "ball ring, PTFE on sintered bronze":dict(maker="permissible angle of tilt 10 degrees (GE 12 C) and 15 (GE 8 C), product table",source=SRC,limit_MPa=[100,250],MPa_each_step=[GK["MPa_each_step"],GA["MPa_each_step"]],MPa_once=[GK["MPa_once"],GA["MPa_once"]],factor_each_step=[round(100/GK["MPa_each_step"],1),round(100/GA["MPa_each_step"],1)],factor_once=[round(250/GK["MPa_once"],1),round(250/GA["MPa_once"],1)],life_million_swings=[GK["life_million_swings"],GA["life_million_swings"]],play_mm_at_most=.028,tilt_in_hand=[round(10/(1.1*F5["knee"]["once"])),round(15/(1.1*F5["ankle"]["once"]))],
   room="agreed with the frame's owner earlier on 24 December for both sizes: bores 22 and 16, bosses 14 and 11; not drawn",
   heat_W_K_a_side=dict(through_the_ring=dict(knee=RK,ankle=RA),greased_disc_beside_it=dict(knee=disc_G(13,9.75),ankle=disc_G(11,7)),together=dict(knee=add(RK,disc_G(13,9.75)),ankle=add(RA,disc_G(11,7)))),
   care="rings run dry: 'SKF does not recommend the use of lubricants' for this pair (page 18), and open ones 'have to be protected against contaminants'. OPEN: a dry lip between the disc's grease and the ring, to be drawn. The disc's grease stays outside the plate's shoulder; the outside is closed by the frame's caps",verdict="CHOSEN"),})
W=[q for q in json.load(open(H+"/drivenotch.json"))["solved"] if "wall_mm" in q]
out["wall_round_the_rings"]=dict(solved="analysis/leg2/drivenotch.py, boss(): the side frame's wall, 3 mm at its thinnest, with the ring pressed in at the largest oversize of the fit we chose (N7), the load of a stumble at 100 kg across it, and the ring's own friction when it tilts",places=[{k:q[k] for k in("place","stumble_MPa","stumble_safety","press_fit_MPa","five_million_steps_safety","settles_pct")} for q in W],
    tilt="the frame's solves tilt the bores by .35 degrees in a stumble and .71 at most, with a dead motor on its stop; the rings may tilt 10 (knee) and 15 (ankle)",not_in_it="what the plate itself carries beside the bore: a round piece held at 40 mm was solved, the rest is in the frame's own solves",loosest_pair="a ring at the loose end of the fit may lose its hold by about .01 mm on a frame 50 degrees warmer; the frame's cap, .05 beside it, keeps it in its bore. Not tried")
out["chosen"]="bought ball rings in the plates, GE 12 C at the knee and GE 8 C at the ankle, with greased discs outside the rings' shoulders; pins plain, no barrels. Foil bridge only if the sums' owner finds the ankle's winding too warm"
json.dump(out,open(H+"/trunnions.json","w"),indent=1); print(json.dumps(out['tilt_by_the_makers_word'],indent=1))
