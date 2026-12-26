"""What the leg takes from the pack besides its motors' work: walking, standing, sitting, on its hook; what may sleep and how fast it wakes; cells that fit the case.   python analysis/leg2/standby.py -> standby.json
No schematic of our own boards exists and the drive's maker publishes no idle figure that could be opened, so nearly every watt here is ASSUMED. Measure the first boards."""
import json; from pathlib import Path
H=Path(__file__).parent; A="assumed"; ITEMS={  # W at the pack: walking, standing, sitting, on its hook; source
"knee's drive board, without its work":(1.25,.7,.7,.01,A+"; analysis/leg2/electric.py has 1.25 awake; stopped (transistors open, processor and sensor awake) 0.5 to 1.0; on the hook its supply is cut. The maker's documents give no idle figure for this board; for his older board a search summary quotes 0.3 to 0.4 W, not opened, so 1.25 may be too high"),
"ankle's drive board, without its work":(1.25,.7,.01,.01,A+"; as the knee's; its supply may be cut while sitting, by the switch that is wanted anyway"),
"computer and memory":(.8,.5,.15,.02,A+"; with radio, sensors and converters 1.5 W awake, inside the 1 to 2 W published for the Open Source Leg's electronics (see drive.py P_board)"),
"radio":(.1,.05,.05,0.,A),"motion sensors, angle sensors, load cell":(.35,.3,.15,.01,A),"own converters' loss":(.25,.15,.05,.01,A+", 15 to 20 %"),
"two fans at 1.0 l/s":(2.1,0.,0.,0.,"computed, onelayout.py 1.9 W, converter 0.9; from search summaries of the fan; 4.5 at full speed, about 0.3 at their slowest"),
"knee brake's coil":(2.2,0.,.39,0.,"seated the brake is open only while the leg moves, see seated; the holding current of 2.1 A cannot be cut further, the springs would shut it (drives' owner); heat.py BRAKE 2.0 W (assumed, 1.5 to 4.5), converter 0.9; without current the brake is closed")}
SIT=dict(openings_an_hour=20,open_s_each=32,coil_W=2.2); SIT.update(coil_mean_W=round(SIT['openings_an_hour']*SIT['open_s_each']/3600*SIT['coil_W'],2),why='twenty openings an hour assumed, two seconds of moving and thirty at rest before the brake closes; thirty and not ten because the brake\'s springs have little margin over ten years')
assert abs(SIT['coil_mean_W']-.39)<.01
Tt=[round(sum(v[i] for v in ITEMS.values()),2) for i in range(4)]
WAKE=dict(stopped_drive_ms=dict(value=9,why="256 samples of current offset at an assumed 30 kHz, read from the maker's source, commit 5d9c669; not measured"),brake_opens_ms=dict(value=[20,50],why="drives' owner, assumed"),sensors_and_decision_ms=dict(value=[10,20],why=A),
 sum_ms=[39,79],supply_cut_ms=dict(value="100 to 1000",why=A+": precharge of 0.56 mF and the board's own ceramics through 22 ohm takes 60 ms to 1 % (computed), then the board starts its program; no published time found"))
M="https://www.molicel.com/wp-content/uploads/"; CELLS={"P26A (drawn)":dict(Ah=2.6,Wh=9.5,A=35,charge_A=[2.6,6.0],ohm="AC 20 mOhm at most",g=50,link=M+"INR18650P26A_1.4_Product-Data-Sheet-of-INR-18650-P26A-80087.pdf"),"P28A":dict(Ah=2.8,Wh=10.3,A=35,charge_A=[2.8,8.4],ohm="DC 20 mOhm (10 A, 1 s)",link=M+"INR18650P28A-V2-80093.pdf"),
 "P30B":dict(Ah=3.0,Ah_min=2.9,Wh=10.8,A=30,charge_A=[3.0,9.0],ohm="DC 17 mOhm at half charge",g=47,mm=[18.6,65.2],link=M+"Product-Data-Sheet-of-INR-18650-P30B-80111-2.pdf"),"M35A":dict(Ah=3.5,A=10,charge_A=[1.7,None],link="https://www.molicel.com/product/inr-18650-m35a/")}
V=36.; day={}
for n in("P26A (drawn)","P30B"):
    c=CELLS[n]; wh=10*c["Wh"]*.9; walk=[V*a*2 for a in(1.3,1.7)]; st=6.5*Tt[1]; day[n]=dict(usable_Wh=round(wh),walking_2h_Wh=[round(w) for w in walk],standing_6h30_Wh=round(st),packs_for_the_day=[round((w+st)/wh,2) for w in walk],half_hour_at_standard_current_pct=round(50*c["charge_A"][0]/c["Ah"]),
        half_hour_at_most_pct="about 80, assumed: constant current ends early, then it tapers",charger_W=[round(42*q) for q in c["charge_A"]],cells_own_heat_at_most_W=round(10*.02*c["charge_A"][1]**2,1))
SIT.update(Wh_for_8_h=round(8*Tt[2],1),Wh_for_8_h_if_always_open=round(8*(Tt[2]-SIT['coil_mean_W']+SIT['coil_W']),1),Wh_for_8_h_always_shut=round(8*(Tt[2]-SIT['coil_mean_W']),1))
o=dict(seated=SIT,states=["walking","standing","sitting","on its hook"],items={k:dict(W=v[:4],source=v[4]) for k,v in ITEMS.items()},total_W=Tt,wake=WAKE,cells=CELLS,day=dict(note="0.9 of the printed energy used, assumed; walking 1.3 to 1.7 A from the sums' owner, taken as holding everything",**day))
(H/"standby.json").write_text(json.dumps(o,indent=1)); print(Tt,json.dumps(day,indent=0))
