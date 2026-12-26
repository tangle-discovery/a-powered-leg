"""Netlist of the motor drive, moteus n1 r1.3 by mjbots, read from the maker's own files, plus what we do with it (our wires, our voltages, ratings, open questions).
python3 -I v2/circuits/from_moteus.py <folder with moteus_n1.brd and moteus_n1.sch>  -> v2/circuits/drive.json
Source: https://github.com/mjbots/moteus hw/n1, Apache License 2.0 (v2/n1/LICENSE). Changed by us: parts, pins and nets only, as JSON; copper tracks are left out. Everything under OURS is ours, assumed where it says so."""
import sys,json,os,re,xml.etree.ElementTree as E
H=os.path.dirname(os.path.abspath(__file__)); D=sys.argv[1]
s=E.parse(D+"/moteus_n1.sch").getroot(); b=E.parse(D+"/moteus_n1.brd").getroot().find("drawing/board")
con={(l.get("name"),d.get("name"),v.get("name"),pad):c.get("pin") for l in s.iter("library") for d in l.iter("deviceset") for v in d.iter("device") for c in v.iter("connect") for pad in c.get("pad").split()}
part={p.get("name"):p for p in s.iter("part")}; net={(c.get("element"),c.get("pad")):x.get("name") for x in b.find("signals") for c in x.findall("contactref")}
pk={(l.get("name"),p.get("name")):p for l in b.find("libraries") for p in l.iter("package")}
NAME={"N$14":"VCP","N$13":"CPH","N$10":"CPL","N$2":"VGLS","N$16":"DVDD","N$4":"5V_CONV_VCC","VSW":"5V_SWITCH","N$5":"3V3_SWITCH"}
nm=lambda q: None if q is None else NAME.get(q,q.replace("$","_"))
# ------------------------------------------------ OURS: roles, by the maker's own references
def half(x,hi,lo,sh,c,rh,rl,ds):
    o={hi:"upper switch: joins the phase to battery plus",lo:"lower switch: joins the phase to minus",sh:"current shunt: the only measure of this phase's current",c:"keeps this half bridge's supply still, close to its switches",rh:"slows the upper gate",rl:"slows the lower gate"}
    for d,empties in ds.items(): o[d]="lets the gate empty faster than it fills" if empties else "keeps the lower gate from being pulled under minus"
    return {k:("half bridge "+x,t) for k,t in o.items()}
R={**half("A","Q1","Q2","RA","C44","R28","R27",{"D5":1,"D3":1,"D4":0}),**half("B","Q3","Q4","RB","C45","R30","R29",{"D8":1,"D6":1,"D7":0}),**half("C","Q5","Q6","RC","C46","R32","R31",{"D11":1,"D9":1,"D10":0}),
 "U7":("gate driver","drives six gates, amplifies three shunts, stops on too much current"),"U3":("processor","reads currents and angle, turns the field"),"U1":("5 V","converter, battery to 5 V"),"L1":("5 V","coil of that converter"),"U2":("3.3 V","converter, 5 V to 3.3 V"),"L2":("3.3 V","coil of that converter"),
 "U4":("CAN","CAN transceiver: the line to the main board"),"U8":("not used by us","RS-422 for other sensors"),"U5":("not used by us","the board's own angle chip; ours sits behind each motor"),"D12":("battery in","takes the peak when a cable is pulled or the motor feeds back"),"SH4":("battery in","copper bridge: the one place where the logic's ground meets battery minus"),
 "R15":("sensing","divides the battery's voltage"),"R16":("sensing","divides the battery's voltage"),"C31":("sensing","calms that reading"),"R17":("sensing","feels the warmth beside the switches"),"R18":("sensing","its divider"),"C32":("sensing","calms that reading"),"R19":("sensing","divider of the motor winding's sensor"),"C33":("sensing","calms that reading"),
 "D1":("lights","status light"),"D2":("lights","status light"),"R20":("lights","sets its current"),"R21":("lights","sets its current"),"VP":("our wires","battery plus"),"VN":("our wires","battery minus"),"A":("our wires","motor phase A"),"B":("our wires","motor phase B"),"C":("our wires","motor phase C"),"AUX2H":("our wires","the motor's own angle sensor"),"TEMP":("our wires","warmth of the motor's winding"),"CAN2":("our wires","data line, soldered to the pads of the left out socket"),
 "CAN1":("sockets, left out","data line"),"J1":("sockets, left out","battery plug"),"SWD":("sockets, left out","programming"),"AUX1":("sockets, left out","second sensor"),"AUX2":("sockets, left out","sensor"),"J3":("sockets, left out","RS-422")}
def role(r,N):
    if r in R: return R[r]
    n={q for q in N if q}; has=lambda t: any(q.startswith(t) for q in n)
    if r in("SH1","SH2","SH3"): return "gate driver","copper bridge: takes the shunt's voltage straight to the amplifier"
    if r[0]=="C" and r[1:2].isdigit():
        if n=={"V+","V-"}: return "battery in","one of the ceramic capacitors that feed the switches"
        if n=={"V+","GND"}: return "5 V","input capacitor"
        if "5V_CONV_VCC" in n: return "5 V","the converter's own supply"
        if n&{"VCP","CPH","CPL","VGLS","DVDD"}: return "gate driver","holds one of the driver's own voltages"
        if n=={"+5V","GND"}: return "5 V","holds 5 V"
        if n=={"+3V3","GND"}: return "3.3 V","holds 3.3 V beside a chip"
        if "NRST" in n: return "processor","holds the reset still"
    if has(("CUR","FCUR")): return "sensing","calms a current reading"
    if n&{"DRV8323_MISO","MOTOR_FAULT"}: return "gate driver","pulls the line up"
    if r=="R38": return "5 V","ties the mode"
    if r=="R39": return "3.3 V","ties the mode"
    if r in("R2","R3","DAC"): return "processor","tells the software which board it is"
    if r=="R40" or has("RS422"): return "not used by us","belongs to a part we do not use"
    if "CAN_P" in n: return "CAN","closing resistor or test holes of the data line"
    if has("AUX2") or r in("D15","D16"): return "sensor lines","in the lines of the motor's angle sensor"
    if has("AUX1") or r in("D13","D14"): return "not used by us","in the lines of a second sensor"
    return "board","mounting hole or test point"
# at: "sheet" = data sheet opened, with link; "number" = read out of the part number, the code from memory; "memory" = from memory, sheet not opened
TI="https://www.ti.com/lit/ds/symlink/"; F=lambda v: dict(across=v,at="number")
RATE={"DRV8353FSRTAR":dict(V={"VM":75,"VDRAIN":100,"SHA":100,"SHB":100,"SHC":100,"DVDD":5.75,"VGLS":18},at="sheet",link=TI+"drv8353f.pdf"),"TCAN1057AEVDRQ1":dict(V={"VCC":6,"VIO":6,"CANH":58,"CANL":58},at="sheet",link=TI+"tcan1057a-q1.pdf"),"SN65HVD35DR":dict(V={"VCC":6,"VCC_2":6},at="sheet",link=TI+"sn65hvd35.pdf"),
 "TPH2R408QM,L1Q":dict(across=80,A=120,at="memory"),"SMBJ51D-M3/I":dict(standoff=51,clamp=82.4,at="memory"),"BAT41KFILM":dict(across=100,at="memory"),"MAX15062BATA+T":dict(V={"VIN":60},at="memory"),"HCS1206FTL500":dict(W=2,at="number"),
 **{q:F(100) for q in("GCJ188R72A104KA01D","12061C104KAT2A","08051C474KAT2A","GCM21BC72A105KE36L","GRJ31CC72A475KE01K")},"C1608X7R1E105K080AE":F(25),**{q:F(10) for q in("GRM31CR71A226KE15L","CL31B226KPHNNNE","CL10A475KP8NNNC")}}
SEES={"C38":(16,"VCP stands at most 16 V over V+ (driver's sheet)"),"C39":(54,"flying capacitor of the charge pump: up to V+"),"C40":(18,"VGLS to minus, at most 18 V (driver's sheet)"),"C41":(5.75,"DVDD, at most 5.75 V (driver's sheet)"),"C3":(5.5,"the converter's own 5 V supply, assumed")}
for q in("D3","D4","D5","D6","D7","D8","D9","D10","D11"): SEES[q]=(20,"gate against source or minus: at most about 20 V")
P=[]
for e in b.find("elements"):
    r=e.get("name"); p=part.get(r); a={x.get("name"):x.get("value") for x in p.findall("attribute")} if p is not None else {}; a.update({x.get("name"):x.get("value") for x in e.findall("attribute") if x.get("value")}); pins=[]
    for q in pk[e.get("library"),e.get("package")]:
        if q.tag in("smd","pad"):
            n=q.get("name"); fn=con.get((p.get("library"),p.get("deviceset"),p.get("device") or "",n)) if p is not None else None; pins.append([n,fn or n,nm(net.get((r,n)))])
    blk,does=role(r,[q[2] for q in pins]); rot=e.get("rot") or "R0"; ours=r in("J1","CAN1","AUX1","AUX2","J3","SWD"); no=a.get("POPULATE")=="0"
    q=dict(ref=r,block=blk,does=does,value=e.get("value") or None,maker=a.get("MF") or None,number=a.get("MPN") or None,package=e.get("package"),at=[float(e.get("x")),float(e.get("y")),float(rot.strip("SMR") or 0),"back" if "M" in rot else "front"],fitted=not(no or ours),pins=pins)
    if ours: q["left_out"]="by us: wires are soldered from the rear instead"
    elif no: q["left_out"]="by the maker: an empty place, a hole or bare copper"
    if e.get("package").startswith("SHORT"): q["copper"]=True
    if q["number"] in RATE: q["rated"]=RATE[q["number"]]
    if r in SEES: q["sees"]=dict(V=SEES[r][0],why=SEES[r][1])
    if r in("RA","RB","RC"): q["sees"]=dict(W=round(73.4**2/2*.0005,2),why="73.4 A peak for 0.1 s at the knee, computed; steady on stairs under 0.1 W")
    P.append(q)
big=(("A","motor phase 1"),("VN","drive power minus"),("B","motor phase 2"),("VP","drive power plus"),("C","motor phase 3")); J=("ankle","knee")
O=dict(board="motor drive, moteus n1 r1.3, by mjbots",maker="bought; the circuit is the maker's",source="https://github.com/mjbots/moteus/tree/main/hw/n1 , Apache License 2.0",state="Circuit complete and published by its maker. Ours are only the wires, the voltages and the open points. Nothing measured.",
 copies=[dict(name="ankle",board="boards/n1_board[0]"),dict(name="knee",board="boards/n1_board[1]")],drawn="boards/n1_",ground=["V-","GND"],
 nets={"V+":dict(V=[0,54],usual=42,A=29,why="full pack 42 V; the drive's software gives up at 54 V. 29 A: largest pack peak on stairs, computed (electric.json)"),"V-":dict(V=[0,0],A=29),"GND":dict(V=[0,0]),"+5V":dict(V=[5,5]),"+3V3":dict(V=[3.3,3.3]),
  **{"SH"+x:dict(V=[0,54],A=73.4,why="knee's test at switch-on: 73.4 A for 0.1 s, computed") for x in "ABC"},"VCP":dict(V=[0,70],why="V+ and 16 V"),"CPH":dict(V=[0,70]),"CPL":dict(V=[0,54]),"VGLS":dict(V=[0,18]),"DVDD":dict(V=[0,5.75]),"5V_CONV_VCC":dict(V=[0,5.5]),"5V_SWITCH":dict(V=[0,54]),"3V3_SWITCH":dict(V=[0,5]),"CAN_P":dict(V=[-2,7]),"CAN_N":dict(V=[-2,7]),
  **{q:dict(V=[-.5,.5]) for q in("SXA_P","SXB_P","SXC_P","SXA_N","SXB_N","SXC_N")},**{"GH"+x+t:dict(V=[0,70]) for x in "ABC" for t in("","_D")},**{"GL"+x+t:dict(V=[-1,18]) for x in "ABC" for t in("","_D")}},
 order=["our wires","battery in","half bridge A","half bridge B","half bridge C","gate driver","processor","sensing","sensor lines","CAN","5 V","3.3 V","lights","not used by us","sockets, left out","board"],signal_V=[0,5],parts=P,
 sockets=[dict(ref=q,pin="1",pieces=[f"boards/big_solder[{i}]",f"boards/big_solder[{i+5}]"],rows=[f"{j} {w}" for j in J]) for i,(q,w) in enumerate(big)]
  +[dict(ref="CAN2",pin=n,rows=[None,None],todo=t) for n,t in(("1","CAN high"),("2","CAN low"),("3","ground: our port asks for three wires, the loom draws two for each drive"))]
  +[dict(ref="AUX2H",pin=p,rows=[f"{j} motor angle, {w}" for j in J],todo="the solder in this hole is not drawn") for p,w in(("P$4","3.3 V"),("P$6","ground"),("P$7","clock"),("P$5","data out of the chip"),("P$3","data into the chip"),("P$1","chip select"))]
  +[dict(ref="TEMP",pin="2",rows=[f"{j} winding warmth" for j in J],todo="the solder in this hole is not drawn; the sensor's other end is fed with 3.3 V from the angle board, as this divider wants it")],
 open=[
  "Data line: R37 is an empty place as delivered. Agreed: we solder 120 ohm there on both drives, the two ends of the line; the main board sits in the middle without one. The step for it is not in the order of building yet.",
  "Data line: three wires to each drive are agreed, two are drawn.",
  "Surge diode D12 stands at 51 V and holds at 82 V under its full pulse, the switches are made for 80 V (all from memory): it does not guard them by itself. What does is the two large capacitors and the software's stop at 54 V.",
  "The winding's sensor: 10 kohm (R19) stands below it. Agreed sensor: 47 kohm at 25 C, beta 4050 (from memory, not checked against its sheet); its table in the software is not written.",
  "R15, size 0402, sees up to 52 V at the software's stop; such sizes are commonly allowed 50 V (from memory). At a full pack of 42 V it is inside. The maker sells the board for 54 V.",
  "Nothing outside its own software stops this drive: no enable wire goes to the main board. If the main board falls silent only the drive's own time limit helps: 0.1 s as delivered, then up to 5 Nm against turning (mode 12). We ask for 10 ms and mode 15, leads joined: analysis/leg2/states.json, silence."])
t=json.dumps(O,indent=1,ensure_ascii=False); t=re.sub(r"\[[^\[\]{}]*\]",lambda m:re.sub(r"\s*\n\s*"," ",m[0]),t); json.loads(t); open(H+"/drive.json","w").write(t+"\n"); print(len(P),"places,",sum(p["fitted"] for p in P),"fitted")
