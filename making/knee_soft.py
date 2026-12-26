"""The knee's soft parts: how far they are squeezed and where they go.   python making/knee_soft.py     writes making/knee_soft.json
Turns the solids (V2_OUT, else ~/v2/out) and measures on them: when the two bumpers touch, how deep the head stands in them at the hard ends, the volume they must give up and the room beside them, and the way to the parts next to them.
The force is a formula, not a test: pressure = E (1 + 2 S^2) e, S the pressed face over the free sides, e the strain; E 6 MPa for rubber of about 75 Shore A and 25 for the polyurethane, both from memory. Good to a factor of two. Nothing has been built."""
import os,sys,json; import numpy as np, manifold3d as m3
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from thread_wall import pieces
P=lambda i:[p[0] for p in pieces("knee/"+i)]; T=lambda q,b:q.translate((0,0,-500)).rotate((0,-b,0)).translate((0,0,500))
head=P("head")+P("stop_button")
def touch(A,B,lo,hi):
    """first bend, coming from lo, at which one of A (turning) meets one of B"""
    f=lambda b:sum((T(a,b)^q).volume() for a in A for q in B)>.02
    assert f(hi) and not f(lo),(lo,hi); 
    for _ in range(14): mid=(lo+hi)/2; lo,hi=(lo,mid) if f(mid) else (mid,hi)
    return hi
def pressed(A,i,b,E):
    """squeeze of one piece of kind i with the head at bend b"""
    q=P(i)[0]; v=[(T(a,b)^q) for a in A]; w=max(v,key=lambda k:k.volume()); vol=sum(k.volume() for k in v); X=q.to_mesh().vert_properties[:,:3]; n=np.array(pieces("knee/"+i)[0][1])[:,2]; n=n/np.linalg.norm(n); s=X@n; t=float(np.ptp(s)); W=w.to_mesh().vert_properties[:,:3]
    d=float(np.ptp(W@n)) if len(W) else 0.; mid=q.volume()/t; per=(q.surface_area()-2*mid)/t; S=mid/(per*t); e=d/t; p=E*(1+2*S*S)*e
    return dict(thick_mm=round(t,2),squeezed_mm=round(d,2),share=round(e,2),gives_way_mm3=round(vol,1),force_each_N=round(p*mid),bulge_each_side_mm=round(vol/(per*(t-d)),2)),q
o={}
b0=touch(head,P("extension_bumper"),10.,-12.); b1=touch(head,P("hard_stop_screw"),10.,-14.); r,q=pressed(head,"extension_bumper",b1,25.); near={i:round(min(a.min_gap(c,9) for a in P("extension_bumper") for c in P(i)),2) for i in("hard_stop_screw","hard_stop_nut","flex_plate")}
o["extension_bumper"]=dict(touches_at_deg=round(b0,2),steel_at_deg=round(b1,2),at_the_steel=r,way_to_neighbours_mm=near)
f0=touch(head,P("flexion_bumper"),100.,118.); f1=touch(head,P("flex_plate"),100.,118.); r,q=pressed(head,"flexion_bumper",f1,6.)
box=q.bounding_box(); win=sum((a.hull() for a in P("flex_plate")[:1]),m3.Manifold())-P("flex_plate")[0]; cav=[c for c in win.decompose() if (c^q).volume()>1]; 
room=sum(c.volume() for c in cav)-(q^win).volume(); near={i:round(min(a.min_gap(c,9) for a in P("flexion_bumper") for c in P(i)),2) for i in("flex_screw","sensor_board")}
o["flexion_bumper"]=dict(touches_at_deg=round(f0,2),steel_at_deg=round(f1,2),at_the_steel=r,room_in_the_window_mm3=round(room,1),way_to_neighbours_mm=near)
o["head_at_the_hard_end"]=dict(to_sensor_board_mm=round(min(T(a,f1+.6).min_gap(c,9) for a in head for c in P("sensor_board")),2),with_deg_more=.6)
for i,cord,note in(("endcap_oring",1.,"static"),("sensor_oring",1.2,"static"),("plug_oring",1.,"static, also holds the plug")):
    q=P(i)[0]; X=q.to_mesh().vert_properties[:,:3]; ax=np.array(pieces("knee/"+i)[0][1])[:,2]; t=float(np.ptp(X@(ax/np.linalg.norm(ax)))); o[i]=dict(cord_free_mm=cord,gap_mm=round(t,2),squeezed_mm=round(cord-t,2),share=round(1-t/cord,2),note=note+"; the ring is drawn as it lies squeezed; the free size is our choice")
json.dump(o,open(H+"/knee_soft.json","w"),indent=1)
if __name__=="__main__": print(json.dumps(o,indent=1))
