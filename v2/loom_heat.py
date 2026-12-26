"""python v2/loom_heat.py     how warm the motor leads get, for one wire or two side by side in each phase. A second or two; writes v2/loom_heat.json.
Current: analysis/leg2/drive.json, strides: lead_rms_A, what one lead carries.
Both motors are wound in star. Should its key say delta again, this script divides by 1.732.
How long each case lasts: ACT in analysis/leg2/evening.py (assumed there: stairs 1.5 min, 15 % ramp 5 min, level walk 60 min, from cool).
Model: heat runs along the copper to both ends and through the sleeve into still air at 60 C; the resistance grows with the warmth. Lengths: v2/loom_ways.json.
Assumed, not measured: both ends stay at 90 C; h = 12 W/m2K for air and radiation; in a bundle only 60 % of the wire's skin gives off heat; silicone 0.45 mm thick; the strands fill 78 % of the conductor's circle; silicone may be 180 C. A standing motor can put the full amplitude into one lead for longer: not counted. Nothing here has been built.
For comparison NASA EEE-INST-002, table 4A, AWG 16 (1.3 mm2): 13 A single, 6.5 A bundled, but endless and in a vacuum: https://nepp.nasa.gov/docuploads/FFB52B88-36AE-4378-A05B2C084B5EE2CC/EEE-INST-002_add1.pdf"""
import json,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); J=json.load(open(H+"/../analysis/leg2/drive.json")); KEY=[k for k in J if k.startswith("strides_")][0]; D=J[KEY]; STAR=3**-.5 if "delta" in KEY else 1.; C={c["id"]:c for c in json.load(open(H+"/loom_ways.json"))["cables"]}
MIN=dict(stair_up=1.5,ramp_up_15=5,ramp_down_15=5); MIN["level_1.25"]=60; AIR,END,h,SKIN,WALL,FILL=60.,90.,12.,.6,.45,.78; PICK=dict(ankle=("stair_up","ramp_up_15","level_1.25"),knee=("stair_up","ramp_down_15","level_1.25"))
od=lambda a:(4*a/np.pi/FILL)**.5+2*WALL
def warm(I,a,L,minutes,n=41):
    """hottest spot after so many minutes; I amps in one wire of a mm2, L mm long"""
    A=a*1e-6; d=od(a)*1e-3; dx=L*1e-3/(n-1); ins=np.pi/4*d*d-A/FILL; cap=A*3.45e6+ins*1.9e6; T=np.full(n,AIR); T[[0,-1]]=END; N=240; dt=minutes*60/N; g=390*A/dx**2; e=h*SKIN*np.pi*d
    for _ in range(N):
        r0=1.72e-8/A; q0,q1=I*I*r0*(1-.0039*20),I*I*r0*.0039; M=np.diag(np.full(n,cap/dt+2*g+e-q1))-np.diag(np.full(n-1,g),1)-np.diag(np.full(n-1,g),-1); b=cap/dt*T+q0+e*AIR; M[[0,-1]]=0; M[0,0]=M[-1,-1]=1; b[[0,-1]]=END; T=np.linalg.solve(M,b)
    return float(T.max())
out=[]
for j in("ankle","knee"):
    L=max(sum(np.linalg.norm(np.diff(np.array(C[f"{j}_phase_{i}"]["path"]),axis=0),axis=1)) for i in(1,2,3))
    for case in PICK[j]:
        for kg in("110",):
            if kg not in D[case]: continue
            I=D[case][kg][j]["lead_rms_A"]*STAR
            for n,a in((1,.5),(1,.75),(1,1.),(1,1.5)): t=warm(I/n,a,L,MIN[case]); out.append(dict(drive=j,case=case,kg=int(kg),minutes=MIN[case],lead_A=round(I,1),wires=n,mm2_each=a,thick_mm=round(od(a),2),longest_mm=round(L),hottest_C=round(t)))
# the battery's side: current of each stage over a stride, from the same solver
import sys; sys.path.insert(0,H+"/../analysis/leg2"); import drive as DR
z=DR.run(DR.cases()["stair_up"],110,30,70.,70.,KEY.split("70C_")[1] if "delta-" in KEY else None); i={j:np.asarray(z[j]["Pe"])/np.asarray(z["V"]) for j in("knee","ankle")}; i["both"]=i["knee"]+i["ankle"]; q=lambda x:float(np.sqrt(np.mean(x**2)))
for j,cb,a in(("knee","knee_power_plus",.75),("ankle","ankle_power_plus",.75),("both","pack_plus",1.5)): L=float(sum(np.linalg.norm(np.diff(np.array(C[cb]["path"]),axis=0),axis=1))); out.append(dict(drive=j[:5],case="battery side",kg=110,minutes=1.5,lead_A=round(q(i[j]),1),wires=1,mm2_each=a,thick_mm=round(od(a),2),longest_mm=round(L),hottest_C=round(warm(q(i[j]),a,L,1.5))))
for o in out: print("{drive:6s}{case:13s}{kg:4d} kg {minutes:4} min  {lead_A:5.1f} A  {wires} x {mm2_each} mm2 ({thick_mm} thick, {longest_mm} long): {hottest_C} C".format(**o))
json.dump(out,open(H+"/loom_heat.json","w"),indent=0)
