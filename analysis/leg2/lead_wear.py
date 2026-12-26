"""python analysis/leg2/lead_wear.py     can the leg feel at switch-on that a moving motor lead loses strands? Writes lead_wear.json; states.py reads it. Computed; nothing measured."""
import json,os; H=os.path.dirname(os.path.abspath(__file__)); RHO=.0175          # ohm mm2/m, copper at 20 C
PH,AL,COIL=96.5,.00393,470.                                                      # mohm: one phase of the winding (drive.json, maker's sheet), its rise per K; the brake's coil (brakeparts.py)
SEE=dict(alone=PH*AL*5+.5,three_phases_compared=1.0,brake=COIL*AL*5+COIL*.01)     # mohm. alone: the winding's warmth is known to 5 K; compared: 1 % of a phase, what is left of amplifiers, dead time and transistors after subtracting the values stored when the leg was new; brake: 5 K and 1 % of the current reading. All assumed
def gone(mm2,mm,rise): return 1-1/(1+rise/(RHO*mm/mm2))                          # share of the strands broken at one spot when the lead has risen by `rise` mohm; mm: length over which the whole strands carry alone
o=dict(about=__doc__.split("     ")[1],one_phase_mohm_20C=PH,warmth_mohm_per_K=round(PH*AL,2),brake_coil_mohm=COIL,brake_warmth_mohm_per_K=round(COIL*AL,2),smallest_rise_seen_mohm={k:round(v,1) for k,v in SEE.items()},leads={})
for n,s,m,see in(("knee phase",.75,60,"three_phases_compared"),("ankle phase",.5,60,"three_phases_compared"),("brake wire",.14,60,"brake")):
    r=RHO/s; o["leads"][n]=dict(mm2=s,mohm_per_m=round(r*1000,1),half_the_strands_gone_mohm={f"{k} mm carried by the rest":round(r*k,2) for k in(3,10,m)},seen_when_this_share_is_gone_pct={f"{k} mm":round(100*gone(s,k,SEE[see]),1) for k in(3,10,m)})
    if see!="brake": o["leads"][n]["one_phase_alone_pct"]={f"{k} mm":round(100*gone(s,k,SEE["alone"]),1) for k in(3,10)}
W=2.; STOP=10.; o["warn_mohm"]=W; o["stop_mohm"]=STOP; o["share_gone_pct"]={f"{n}, {w:.0f} mohm":{f"{k} mm":round(100*gone(s,k,w),1) for k in(3,10)} for n,s in(("knee phase",.75),("ankle phase",.5)) for w in(W,STOP)}; o["heat_at_the_spot_W"]={f"{w:.0f} mohm at 20 A rms":round(w*.4,1) for w in(W,STOP)}
o["verdict"]="not in time: a lead is felt only when nearly all strands at one spot are gone. The interval of change protects the wearer; the test catches the last stretch and a clean break"
json.dump(o,open(H+"/lead_wear.json","w"),indent=1); print(json.dumps(o,indent=1))
