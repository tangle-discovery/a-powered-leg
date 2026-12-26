"""python analysis/leg2/pack_wire.py      the thin wire between pack, power key and main board: what each of its faults does, how long the pack warns before it switches off, whether the watch chip alone keeps the cells level. Instant; writes pack_wire.json. Circuits: v2/circuits/pack.json, main.json, node.json. Computed; nothing built or measured."""
import json,os; H=os.path.dirname(os.path.abspath(__file__)); R=round
par=lambda a,b:a*b/(a+b); D=.3
# levels. each end: 3.3 V, transistor, diode, 1 kohm; listens through a diode with 47 kohm to its minus
up=(3.3-D); load=par(47e3,47e3); high=up*load/(load+1e3); rx=high-D
wet=[dict(leak_kohm=k,high_V=R(up*par(load,k*1e3)/(par(load,k*1e3)+1e3)-D,2)) for k in(100,10,5,3)]
need=.7*3.3
# pack off: the leg's minus floats up to the pack's plus through the leg's own parts
wake=lambda V:R((V-D)*par(110e3,1e12)/110e3*10e3/110e3,2); thr=(.3,1.0)
leak=20e-6 # diode of a hot day, BAT41 at 100 C, from memory
idle=leak*47e3*10/110
FA=[("broken anywhere","no words arrive for 0.5 s","'pack unknown': two buzzes, orange light, push at the toe and lift on stairs fade to half within 30 s, as for a warm cell; holding and brake stay","no: the pack never waits for an answer"),
 ("chafed to the leg's minus, or the key held down","both ends speak and read nothing: 3 mA flow, no harm. Main board tells it from a break: it pulls up and still reads low","as above; if it ends within 2 s it was the key","no. Off needs a word of 32 bits from the main board, sent three times; a short cannot spell it. The main board sends it only after a press of the key, foot unloaded or standing still, brake shut"),
 ("chafed to battery plus, 42 V","both diodes block, the listening pins see 0.4 mA into their 3.3 V zener","as above","no, and nothing is damaged: every part on the wire is chosen for 100 V or limited by 47 kohm and more"),
 ("wet","down to about 10 kohm of water the words still arrive","nothing, below that as 'broken'","no"),
 ("wrong words from noise","each word carries a check sum; three wrong in a row count as silence","as 'broken'","no"),
 ("pack off, wire chafed to minus","looks like a pressed key","the pack wakes, finds the wire low for 10 s and goes back to sleep; the leg cannot be switched off for long: it empties on the hook in days. Buzz at the next switch-on","not walking")]
AH=2.6; I=8.0; Ip=13.4; Rp=.294; C=10*.048*1000
heat=lambda i:i*i*Rp/C
o=dict(about=__doc__.split("\n")[0],levels=dict(high_V=R(high,2),main_board_reads_V=R(rx,2),needed_V=R(need,2),wet=wet,speed="9600 bits a second, one end at a time; the pack speaks first, every 100 ms, the main board answers in the pause"),
 words=["highest cell warmth","charge left","lowest cell","current","why it last switched off","counter","check sum"],
 waking=dict(key_V=wake(42),at_30V=wake(30),chip_wakes_at_V=thr,unpressed_at_most_V=R(idle,3),so="between: a pressed key wakes it surely, a hot day's leakage does not"),
 faults=[dict(fault=a,seen=b,wearer=c,can_it_switch_the_pack_off=d) for a,b,c,d in FA],
 warning_before_off=dict(rule="the pack says 'I stop in 30 s' and only then stops; a short, or a cell at its last limit, is the only exception",
  warm=dict(warns_at_C=50,fades_from_C=55,stops_at_C=62,rise_K_per_min=dict(stairs=R(heat(I)*60,1),hardest_strides=R(heat(Ip)*60,1)),seconds_from_55_to_62=dict(stairs=R(7/heat(I)),hardest_strides=R(7/heat(Ip))),how="all heat stays in the cells, 0.29 ohm at a tenth of charge, 480 J/K; so the true time is longer"),
  empty=dict(warns_at_pct=10,stops_at_pct=2,minutes_on_stairs=R(.08*AH/I*60,1),how="at 8 A without pause, computed stairs figure; the drives fade from 5 % on"),
  at_once=["short circuit, within 0.1 ms: brake shuts by its springs","a cell below 2.5 V for 1 s although the current was already faded","fuse"],
  he_can="stop and stand in two steps, about 2 s; sit down in 30"),
 order_of_contacts=dict(rule="the thin contact is 1.5 mm shorter: it meets last and parts first",in_="plus and minus stand before the wire: the pack is off then in any case, both ends block",out="the wire parts first, plus and minus a moment later; the brake shuts because the current is gone",other_way_round="harmless too: the wire alone carries at most 0.4 mA from pack to leg through 100 kohm"),
 level_cells=dict(who="the watch chip itself, cell by cell through two of its input resistors of 510 ohm",mA=R(4.2/(1020+5)*1000,1),in_use="70 % of the time, every second cell at once: a third of that as a mean",mAh_per_charge_of_3_h=R(4.2/1025*1000*.7*.5*3,1),drift_mAh_a_day="0.3, assumed: a tenth of a self-discharge of 3 % a month",enough="yes, by a factor of ten and more; a cell that drifts faster is ill, and the pack says so"))
o["level_cells"]["drift_covered_x"]=R(o["level_cells"]["mAh_per_charge_of_3_h"]/.3)
assert rx>need and wake(30)>thr[1] and idle<thr[0]
json.dump(o,open(H+"/pack_wire.json","w"),indent=1); print(json.dumps({k:o[k] for k in("levels","waking","warning_before_off","level_cells")},indent=1))
