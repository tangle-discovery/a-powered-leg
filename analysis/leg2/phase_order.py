"""Do the three phases of a motor sit on the right terminals? A check at switch-on, before the leg carries anybody. Writes phase_order.json.
The rotor may move only inside the play between hexagon, key and armature while the brake is shut (3.9 degrees at the shaft, analysis/leg2/drivejoints.py and states.py).
Torque of a current vector at angle b on a rotor whose field stands at t (electrical): sin(b-t). Exchanged leads turn b into another angle; every one of the six orders is tried at every standing angle.
Units: degrees, Nm, A. Nothing was built or measured."""
import json,os,itertools,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); POLES=20; PLAY=3.9; A=5.; KT=2.7/72                     # KT: the brake test's 2.7 Nm at 72 A
COUNT=360/2**14; FR=.05                                                                              # the angle chip's step; FR: friction of bearings and unloaded screw, assumed
ph=np.radians([0,120,240]); vec=lambda b,o:(lambda i:np.degrees(np.angle(sum(i[o[k]]*np.exp(1j*ph[k]) for k in range(3)))))(np.cos(np.radians(b)-ph))
s=lambda x:np.sin(np.radians(x)); E=PLAY*POLES/2; ORD=list(itertools.permutations(range(3)))
def walk(o,t0,tests,where):
    """rotor in its play [t0,t0+E]; each test is a current at an angle to the field as the controller reads it. -> the list of (from, to, torque at the start)"""
    t=t0+where*E; out=[]
    for d in tests:
        a=t; b=vec(t+d,o); q=s(b-t)
        for _ in range(400):                                                                          # the vector stands still while the rotor moves, as in a pulse
            m=s(b-t)*A*KT
            if abs(m)<FR: break
            n=min(max(t+np.sign(m)*.25,t0),t0+E)
            if n==t: break
            t=n
        out.append((t-a,q))
    return out,t
def seen(o,t0,where,tests):
    good,_=walk(ORD[0],t0,tests,where); bad,_=walk(o,t0,tests,where); return max(abs(g[0]-b[0]) for g,b in zip(good,bad))/(POLES/2)
def main():
    one=[90,-90]; full=[90,0,180,-90,0,180]; R={}
    for name,T in(("push to and fro only",one),("push to and fro, and a current along the field at either end",full)):
        R[name]={"".join("ABC"[k] for k in o):round(min(seen(o,t0,w,T) for t0 in range(0,360,2) for w in(0,.5,1)),2) for o in ORD[1:]}
    kinds={}
    for o in ORD[1:]: q=[s(vec(t+90,o)-t) for t in range(0,360)]; kinds["".join("ABC"[k] for k in o)]=[round(float(min(q)),2),round(float(max(q)),2)]
    w=min(R["push to and fro, and a current along the field at either end"].values())
    o=dict(about=__doc__.split("\n")[0],current_A=A,torque_Nm=round(A*KT,2),friction_assumed_Nm=FR,play_deg=PLAY,play_electrical_deg=E,sensor_step_deg=round(COUNT,3),torque_of_each_wrong_order=dict(note="share of the asked torque, least and greatest over all rotor angles",orders=kinds),least_difference_in_motion_deg=R,answer=f"every wrong order differs from the right one by at least {w} degrees at the motor's shaft, {round(w/COUNT)} steps of the sensor",how="moteus: 'd dq <d_A> <q_A>', https://raw.githubusercontent.com/mjbots/moteus/main/docs/protocol/diagnostic.md")
    json.dump(o,open(H+"/phase_order.json","w"),indent=1); return o
if __name__=="__main__": print(json.dumps(main(),indent=0))
