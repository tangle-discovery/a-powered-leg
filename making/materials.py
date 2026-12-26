"""python making/materials.py       three material chains, from atoms to the finished piece, and the number one spoiled step changes: writes making/steel.json, magnet.json, copper.json
Sources were opened and read; a step without a source is common practice, not looked up. Every sum below is a rough one with its assumptions beside it. Nothing was made or measured."""
import json,os,sys
from math import *
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../analysis/leg2"); import drivejoints as DJ
BH="https://www.phase-trans.msm.cam.ac.uk/2011/Bearings"; NI="https://pmc.ncbi.nlm.nih.gov/articles/PMC8183520/"; PA="https://link.springer.com/article/10.1007/s10973-010-0883-9"; EN="https://www.arxiv.org/pdf/2004.09187"; TQ=DJ.TQ
def st(scale,what,why,source=None): return dict(scale=scale,what=what,why=why,source=source or "common practice, not looked up")
def out(n,d): json.dump(d,open(f"{H}/{n}.json","w"),indent=1); print(n,json.dumps(d["spoil"]["changes"]))
def steel(hv=(700.,390.)):
    """soft track: the pressure a track bears goes with its hardness, the force with the third power of the pressure (Hertz). Hardness 60 HRC is about 700 HV, a slow quench about 40 HRC, 390 HV: both assumed"""
    C,_=DJ.knee()[1:]; return C["push_N"],round(C["push_N"]*(hv[1]/hv[0])**3)
def magnet(T,Hc20,Br=1.2,tm=1.18,gap=.25+.1,beta=-.006,peak=1.75):
    """share of the field left after the peak torque at magnet temperature T. Load line of a thin magnet; coercivity Hc20 (tesla) falls by beta per degree; the coils' own field from the peak torque. Br, gap, beta assumed"""
    r=.0181; A=peak/(2*pi*r*r*.014*.8); F=A*(2*pi*r/20)/2; Ha=4e-7*pi*F/((tm+gap)/1000); P=tm/gap; return min(1.,max(0.,(Hc20*(1+beta*(T-20))-Ha)*(1+P)/Br)),Ha
def shorted(w=300.,turns=108,kt=.103,p=10):
    """one turn short circuited to its neighbour: drag Nm, heat W, how fast it warms K/s, at rotor speed w. Turns per phase assumed; kt from the maker"""
    phi=kt/1.5/p/(turns*.945); E=p*w*phi; a=pi*.25**2; l=45.; R=1.72e-5*l/a; P=E*E/2/R; return P/w,P,P/(l*a*8.96e-3*.385)
if __name__=="__main__":
    g,b=steel()
    out("steel",dict(part="kdrive/screw",name="Ball screw: bearing steel 52100, about 1 % carbon and 1.5 % chromium",steps=[
     st("atom","Iron ore gives up its oxygen to carbon; or scrap is melted again. What counts: iron atoms, one carbon to about 21 of them by number, a little chromium.","Carbon will lock the iron's lattice; chromium lets the quench reach the core."),
     st("melt","Vacuum over the melt draws gas out. Oxygen is kept under 10 parts in a million.","Oxygen makes hard oxide grains, and rolling cracks start at them.",BH),
     st("bar","Cast, rolled hot, cooled fast enough that no net of carbide forms.","A net round the grains makes the steel brittle.",BH),
     st("grain","Soft annealed: the carbide plates draw together into little balls.","Now it can be turned and the ball groove cut.",BH),
     st("part","Bar turned, groove, keyway and slots cut, a little too large.","Soft steel cuts easily."),
     st("lattice","Heated to about 840 C for about 20 minutes: carbon goes into solution, 3 to 4 % of carbide stays.","The carbide left over keeps the grains small and resists wear.",BH),
     st("lattice","Quenched: the lattice shears into martensite with the carbon caught inside; about 6 % stays as the old lattice.","Caught carbon is what makes it hard.",BH),
     st("lattice","Tempered at about 160 C.","Takes the glassy brittleness out, keeps the hardness.",BH),
     st("surface","Groove and bearing seats ground, then lapped.","Balls run on a track true to a few thousandths of a millimetre."),
     st("inspection","Hardness, lead, run-out and cracks tested.","A soft track cannot be seen by eye.")],
     spoil=dict(step=6,title="Quenched too slowly",how="The bar lies in still air instead of oil: carbon has time to leave the lattice, pearlite forms instead of martensite, about 40 HRC instead of 60.",changes=[dict(parameter="knee.push_capacity_N",right=g,wrong=b)],felt="Level walking is quiet. On stairs the balls press dents into the track (asked 2.3 kN), the knee turns rough and then ticks at the same bend each step.",computed_by="making/materials.py, steel()",assumed="hardness of both; force borne goes with the third power of hardness")))
    c=.85; ok=c*1.275; tab=[dict(magnet_C=T,annealed=round(magnet(T,ok)[0],2),not_annealed=round(magnet(T,c)[0],2)) for T in(20,60,80,100,120,140)]
    out("magnet",dict(part="kdrive/magnet",name="Rotor magnet: neodymium, iron, boron",steps=[
     st("atom","Two neodymium, fourteen iron, one boron: a flat sided crystal cell. The iron's moments stand together, neodymium holds them to one axis.","One easy axis is why it stays a magnet.",NI),
     st("melt","Neodymium won from its salt, melted with iron and boron, cast in thin strips.","Cooled fast, no lumps of soft iron are left.",NI),
     st("powder","Strips broken with hydrogen, then milled in a gas jet to a few thousandths of a millimetre.","Each speck shall be one crystal; smaller grains hold their field better.",NI),
     st("field","Powder turned by a strong field and pressed while it points one way.","All easy axes in line: the strongest direction.",NI),
     st("grain","Sintered at 950 to 1100 C; a neodymium rich melt runs between the grains.","Makes it dense, but it resists reversal only up to .8 to .9 tesla yet.",NI),
     st("grain boundary","Annealed at 520 to 600 C: a thin skin that is not magnetic closes round every grain.","A reversed grain no longer tips its neighbour: 25 to 30 % more resistance.",NI),
     st("part","Ground with water to a curved tile 5.2 wide, 14 long and 1.2 thick, its hollow side on a radius of 16.7; plated with nickel.","It is brittle like china and rusts from its edges."),
     st("part","Magnetised in a pulse, field measured, glued to the rotor, poles by turns.","Glue .03 to .05 thick gives way when steel and magnet grow differently.","https://patents.google.com/patent/US7116026B2/en")],
     table=tab,spoil=dict(step=5,title="Annealing left out",how="No skin round the grains. Hot and at full torque the coils' own field turns some of them round for good.",changes=[dict(parameter="knee.torque_factor",right=round(magnet(120,ok)[0],2),wrong=round(magnet(120,c)[0],2),when="after one peak torque with magnets at 120 C; at 100 C it is 1.00 against .96, below 80 C nothing")],felt="Cold: nothing. After hot stairs the same step takes more current, the motor gets hotter, and it does not come back when it cools. At 120 C even the annealed plain magnet loses some: a real motor needs a better grade; which one the maker uses is not published in what was read.",computed_by="making/materials.py, magnet()",assumed="remanence 1.2 T, gap, fall of .6 % per degree, plain alloy without heavy rare earths")))
    d,P,k=shorted()
    out("copper",dict(part="kdrive/coil",name="Winding: copper wire and its varnish, polyamide-imide",steps=[
     st("atom","Copper: each atom lends an electron that wanders. Sulphide ore is roasted and melted to raw copper.","Foreign atoms are what the electrons bump into."),
     st("atom","Raw copper goes atom by atom through an acid bath onto a clean plate, 99.99 % pure.","The bath leaves the dirt behind."),
     st("rod","Melted without air, cast and rolled to 8 mm rod.","No oxygen, no steam cracks."),
     st("wire","Drawn cold through ever smaller dies to .5 mm.","Drawing makes it long, and hard."),
     st("grain","Annealed in steam or nitrogen: new grains, soft wire.","Must bend round a 3.3 mm tooth."),
     st("molecule","Polyamide-imide, stiff rings joined by amide and imide bonds, dissolved in a solvent.","The rings bear heat.",PA),
     st("film","Ten to twenty thin passes through varnish and oven; each pass bakes and links the last.","One thick coat would blister; a pinhole in one pass is covered by the next. Under-baked varnish goes on curing in the motor.",EN),
     st("part","Wound on paper lined teeth, joined, then cast in resin.","Wire must not rub on wire."),
     st("inspection","Resistance of the three phases compared; a pulse sent through each.","A short between two turns shows in the pulse, not in the resistance."),
     st("ageing","In use heat breaks amide, then imide bonds; copper speeds it and wanders into the film.","Life falls steeply with temperature.",PA)],
     spoil=dict(step=6,title="One varnish pass instead of many",how="A pinhole is left; where two turns cross, copper meets copper: one turn is a closed ring in the magnets' field.",changes=[dict(parameter="knee.motor_drag_Nm",right=0.,wrong=round(d,3),when="at 300 rad/s"),dict(parameter="knee.motor_extra_heat_W",right=0.,wrong=round(P,1),when="at 300 rad/s"),dict(parameter="copper.shorted_turn_warms_K_per_s",right=0.,wrong=round(k),when="at 300 rad/s, no heat led away")],felt="The drag is far too small to feel. But the one ring takes all that heat: within some seconds of fast swing its neighbours' varnish cooks, then the coil fails and the board switches off in mid step.",computed_by="making/materials.py, shorted()",assumed="108 turns a phase, 45 mm a turn, no leakage inductance")))
    print(tab)
if __name__=="__main__":                                                        # what a solved field says about the same motor: numbers beside the story
    F=json.load(open(os.path.join(H,"..","analysis","leg2","field.json"))); sh="https://www.tq-group.com/filedownloads/files/products/robodrive/extended_data-sheets/DRVA_DB-ILM-Kits_ILM50x14_Rev201.pdf"; pc=lambda a,b:round(100*(a/b-1),1); T=F["meshes"]["0.13"]["load"]
    row=lambda w,a,b,u:dict(what=w,ours=a,makers_sheet=b,unit=u,miss_pct=pc(a,b))
    chk=dict(magnet=[row("torque per ampere, small currents",F["kT_small_Nm_per_A"],F["sheet"]["kT"],"Nm/A"),row("torque at the rated 10.6 A",T["10.6"]["T_Nm"],F["sheet"]["T_rated"],"Nm"),row("torque at 42 A, his peak",T["42"]["T_Nm"],F["sheet"]["T_peak"],"Nm")],copper=[row("resistance between two leads, 20 C",F["lead_to_lead_ohm_20C"],F["sheet_ohm"],"ohm"),row("inductance between two leads, ends of the coils left out",F["lead_to_lead_uH_without_end_turns"],F["sheet_uH"],"uH")])
    for n,r in chk.items(): d=json.load(open(f"{H}/{n}.json")); d["checked"]=dict(by="analysis/leg2/field.py, our own finite elements on a flat slice of the drawn motor, three meshes within .2 %",rows=r,source=sh,assumed="magnet strength 1.29 T, steel curve, stack 95 % iron. Not tuned to the sheet: our drawn motor is a little weaker than his"); json.dump(d,open(f"{H}/{n}.json","w"),indent=1); print(n,[(q["what"],q["miss_pct"]) for q in r])
    r0=T["10.6"]["T_Nm"]; rel=lambda t,c=1.:dict(torque_pct=round(100*(t/r0-1),1),copper_heat_for_the_same_torque_pct=round(100*(c*(r0/t)**2-1),1)); q={x["parameter"]:x["wrong"] for x in json.load(open(f"{H}/copper.json"))["spoil"]["changes"]}; one=1/324.   # 18 coils of 18 turns
    tab=dict(magnet=[dict(id="magnet_weak_batch",what="Magnets of 1.23 T instead of 1.29",**rel(F["other"]["magnet 1.23 T"]["10.6"])),dict(id="magnets_at_100C",what="Magnets at 100 C instead of 20, copper still at 20; comes back on cooling",**rel(F["other"]["magnet at 100 C, 1.18 T"]["10.6"])),dict(id="magnets_and_copper_at_100C",what="Magnets and copper at 100 C",**rel(F["other"]["magnet at 100 C, 1.18 T"]["10.6"],1+.00393*80))],
        copper=[dict(id="turn_missing",what="One turn missing in one coil of 18",**rel(r0*(1-one),1-one)),dict(id="turn_shorted",what="One turn shorted in one coil, at 300 rad/s",torque_pct=round(-100*(one+q["knee.motor_drag_Nm"]/.54),1),copper_heat_for_the_same_torque_pct=round(100*q["knee.motor_extra_heat_W"]/16.,0),note="against his rated .54 Nm and 16 W; the drag and heat fall to nothing standing still and grow with speed")])
    for n,r in tab.items(): d=json.load(open(f"{H}/{n}.json")); d["spoil_table"]=dict(by="making/materials.py from analysis/leg2/field.json; at the same current of 10.6 A",note="per cent: use them on the maker's sheet values, not on our drawn motor's",rows=r); json.dump(d,open(f"{H}/{n}.json","w"),indent=1); print(n,json.dumps(r))
