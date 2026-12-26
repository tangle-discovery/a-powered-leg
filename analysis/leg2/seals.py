"""python analysis/leg2/seals.py     how hard the drives' lips press on their tubes, and what they cost: line force, friction along the tube, knee torque. Writes seals.json
A lip is a short tube with one free edge, bent out by its squeeze: line force from the shell formula for an edge load, plus the ring's own tension. ASSUMED: E of nitrile 70 Shore 6 MPa, polyurethane 90 Shore 40 MPa, friction .2 greased to .8 dry. No maker's sheet for lips of this size could be opened; nothing is measured."""
import json,os
from math import *
H=os.path.dirname(os.path.abspath(__file__)); ARM=dict(knee=(.024,.054),ankle=.0447)
def lip(r,t,l,E,d):
    """N per mm of circumference: radius, thickness, free length, stiffness, squeeze"""
    b=(3*.75)**.25/sqrt(r*t); D=E*t**3/9; edge=2*b**3*D*d/ max(.2,tanh(b*l)); hoop=E*t*l/3*d/r**2; return max(edge,hoop)+min(edge,hoop)*.5
rows=[]
for nm,r,t,l,E,d,mu in(("knee, rod seal",10.,.55,1.1,6.,.25,(.2,.6)),("knee, wiper",10.,.65,1.6,40.,.25,(.3,.8)),("ankle, wiper",13.9,.75,1.6,40.,.25,(.3,.8))):
    q=lip(r,t,l,E,d); N=2*pi*r*q; rows.append(dict(lip=nm,squeeze_mm=d,N_per_mm=round(q,3),pressure_MPa=round(q/.2,2),drag_N=[round(N*mu[0]*.6,1),round(N*mu[1]*1.6,1)]))
k=[rows[0]["drag_N"][i]+rows[1]["drag_N"][i] for i in(0,1)]
o=dict(about=__doc__,rows=rows,knee_along_tube_N=[round(v,1) for v in k],knee_joint_Nm=[round(k[0]*ARM["knee"][0],2),round(k[1]*ARM["knee"][1],2)],ankle_along_tube_N=rows[2]["drag_N"],ankle_joint_Nm=[round(v*ARM["ankle"],2) for v in rows[2]["drag_N"]],speed="taken as the same at every speed; dry rubber may rise by half from creep to walking speed",low_high="friction as stated, line force times .6 and 1.6 for what the formula leaves out")
json.dump(o,open(H+"/seals.json","w"),indent=1); print(json.dumps({k:v for k,v in o.items() if k!="about"},indent=0))
