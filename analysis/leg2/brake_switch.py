"""python analysis/leg2/brake_switch.py      the switch of the knee's brake coil: how fast it closes with one diode and with two, where the coil's energy goes when the pack is gone, how far a wearer sinks until the brake holds, and whether the thin supply wire is guarded. A few seconds; writes brake_switch.json.
Coil, springs and iron: braketest.py. Circuit: v2/circuits/main.json. Computed; nothing built or measured."""
import json,os,sys; sys.dont_write_bytecode=True; from math import sqrt,log,sin,cos,radians,degrees
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
s=open(H+"/braketest.py").read(); g={"__file__":H+"/braketest.py","__name__":"brake_switch"}; exec(compile(s[:s.index("json.dump(out")],"braketest.py","exec"),g); close,n,FE,R=g["close"],g["n"],g["FE"],g["Rc20"]
cases={"cold coil, gap .05":{},"coil 80 C":dict(T=80),"gap .03, shim squeezed":dict(gap=.03),"lining worn .15":dict(worn=.15)}; HOLD=2.5
way=lambda V:{k:close(clamp=V,I0=HOLD,**q) for k,q in cases.items()}
one,two,low=way(None),way(42+.6+.8),way(30+.6+.8); worst=lambda w:max(v["nine_tenths"] for v in w.values()); half=lambda w:max(v["half"] for v in w.values())
# opening: 42 V (30 V: empty pack) on the coil until 8 A flow, then 8 A held. Same iron, same turn of current in it, same plate as in braketest.close(), run the other way
def opening(U=42.,worn=0.,T=20,Imax=8.,gap=.05):
    from math import pi
    R_=R*(1+.0039*(T-20)); mu,kA,m=g["MU0"],g["kA"],g["B"].MASS; Ge=.03/(8*pi*1.3e-7); G=.30+worn; x=G; v=0.; t=0.; dt=5e-6; phi=0.; got={}
    while t<.3:
        rel=x*1e-3*kA/mu; I=(phi*rel+Ge*U/n)/(n+Ge*R_/n); dphi=(U-R_*I)/n if I<Imax else (Imax*n-phi*rel)/Ge; phi=min(FE,max(0.,phi+dphi*dt)); F=phi**2/2/mu*kA; S=g["Fsp"](G-x,worn)
        if F>S or x<G: got.setdefault("disc_free",round(t*1000,1)); v=max(0.,v+(F-S)/m*dt); x=x-v*dt*1000
        if x<=gap: got["wide_open"]=round(t*1000,1); return got
        t+=dt
    return got|dict(wide_open="never")
OPEN={"42 V, cold coil":opening(),"30 V, coil 100 C":opening(30.,T=100),"30 V, coil 100 C, lining worn .10":opening(30.,.10,100)}
# silence: watchdog 1 ms closed, 3 ms open, 10 % off; then the coil
WD=4.4; t=(WD+worst(two))/1000; t1=(WD+worst(one))/1000; fall=lambda t:9.81*t*t/2*1000
a_,b_=.40,.43; L=lambda q:sqrt(a_*a_+b_*b_+2*a_*b_*cos(radians(q))); bend=lambda q,mm:next(x/100 for x in range(9000) if (L(q)-L(q+x/100))*1000>=mm)
# energy of the coil: iron full at both currents, so flux times current, at the most
E=lambda I:n*FE*I; volt=lambda I,C,V=42.:sqrt(V*V+2*E(I)/C)
# wire: copper without cooling from 40 to 200 C
K2=226**2*log((234.5+200)/(234.5+40)); burn=lambda S,I:K2*S*S/I**2*1000; Rw=lambda S,l:.0175*2*l/S; short=lambda S,l,Rb=.15:42/(Rb+Rw(S,l))
o=dict(about=__doc__.split("\n")[0],hold_A=HOLD,closing_ms=dict(one_diode_across_the_coil=one,two_diodes_back_to_42_V=two,two_diodes_back_to_30_V=low,worst_nine_tenths=dict(one=worst(one),two=worst(two)),worst_half=dict(one=half(one),two=half(two)),why_not_faster="more volts do not help: the currents in the solid iron set the pace"),
 opening_ms=dict(rows=OPEN,left_out="time until the board gives the order; what stays in the iron; the screw still pressing on the disc. Nothing measured: count with twice the slowest row, as for closing"),program_dead=dict(watchdog_ms=WD,until_nine_tenths_ms=dict(two=round(t*1000,1),one=round(t1*1000,1)),sinks_mm_at_most=dict(two=round(fall(t),1),one=round(fall(t1),1)),knee_bends_deg_at_most={f"from {q} deg":dict(two=round(bend(q,fall(t)),1),one=round(bend(q,fall(t1)),1)) for q in(10,20,40)},rule="free fall of the whole body from rest, as if nothing held the knee: worse than any real case from rest. A knee that already bends fast is not covered: how much he sinks then is the walker's question"),
 pack_gone=dict(coil_J={"opening, 8 A":round(E(8),3),"held, 2.5 A":round(E(HOLD),3)},volts={"into the leg's two large capacitors, 1120 uF":round(volt(8,1120e-6),1),"feed's fuse blown, only this board's 19 uF of ceramics at half value":round(volt(8,9.5e-6))},so="alone the board would go past 100 V: D1, SMAJ45A, takes it at up to 72.7 V. It is made for 400 W over a millisecond; this pulse is .3 J in several ms"),
 heat_W=dict(coil_20C=round(HOLD**2*R,2),coil_100C=round(HOLD**2*R*1.312,2),freewheel_diode=round(HOLD*.57,2),freewheel_transistor=round(HOLD**2*.0078*1.3,2),shunt=round(HOLD**2*.01,2)),
 supply_wire=dict(length_m=.3,short_A={f"{S} mm2":round(short(S,.3)) for S in(.5,1.)},ms_to_200C={f"{S} mm2":round(burn(S,short(S,.3))) for S in(.5,1.)},at_100_A_ms={f"{S} mm2":round(burn(S,100)) for S in(.5,1.)},pack_ohm="0.15 with its transistors, assumed",verdict="the pack's main fuse is not chosen and must pass 35 A for seconds; a common 40 A blade fuse is allowed about 100 ms at six times and seconds at 2.5 times its current (from memory). It does not guard 0.5 mm2, and at 100 A not even 1 mm2. The guard board cuts a hard short first, but a wire must not hang on that alone: a 3 A fuse at the beginning of the wire"))
json.dump(o,open(H+"/brake_switch.json","w"),indent=1); print(json.dumps(o,indent=1))
