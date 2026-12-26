"""python v2/loom_tipped.py     the ankle drive goes into the leg swung back 14 degrees about its pins and is then swung home (order/adrive.json, adrive.900 and 901). How much do the ankle motor's plug, its lid and its leads cut the right frame on that way? Solids cut with each other, every 2 degrees. Prints mm3; ends with 1 if anything cuts."""
import sys,os; _h=os.path.dirname(os.path.abspath(__file__)); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=_h]
import importlib.util,numpy as np
s_=importlib.util.spec_from_file_location("pairs",_h+"/pairs.py"); W=importlib.util.module_from_spec(s_); s_.loader.exec_module(W); P,G=W.load(); bad=0
sol=lambda p:W.man(*G[p[0]]).transform(p[2]); F=sol([p for p in P if p[0]==("frame","frame_right")][0]); o=np.array([-20.,0,198.])
Q=[(p[0][1],sol(p)) for p in P if p[0][0]=="loom" and (p[0][1] in("am3_plug","am3_lid","e7a_plug") or p[0][1].startswith("ankle_phase_") and "_end_1" in p[0][1])]
for deg in range(14,-1,-2):
    a=np.radians(deg); c,s=np.cos(a),np.sin(a); R=np.array([[c,0,s],[0,1,0],[-s,0,c]]); v={n:(q.transform(np.c_[R,o-R@o])^F).volume() for n,q in Q}; v={n:round(x,1) for n,x in v.items() if x>.05}; bad+=bool(v); print(deg,"degrees back:",v or "nothing")
sys.exit(bool(bad))
