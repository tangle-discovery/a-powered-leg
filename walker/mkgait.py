"""python walker/mkgait.py : packs the measured walking and stair climbing (analysis/gait/gait.json) into src/gaitdata.js. Angles rad, moments N m/kg; walking 41 samples, stairs 101 over one stride from foot contact."""
import json,os,numpy as np
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); g=json.load(open(R+'/analysis/gait/gait.json'))['cases']; d=np.pi/180; A=lambda x:np.array(x,float); o=[]
for k in ('level_0.8','level_1.25','level_1.6'):
    c=g[k]; f=lambda a:np.interp(np.linspace(0,100,41),np.arange(101),a); r=lambda a,n=4:[round(float(x),n) for x in a]
    o.append(dict(v=c['speed_mps'],T=c['stride_s'],th=r(f(A(c['knee_deg'])-A(c['shank_lean_deg']))*d),kn=r(f(c['knee_deg'])*d),an=r(f(c['ankle_deg'])*d),ft=r(f(c['foot_pitch_deg'])*d),mh=r(f(c['hip_Nm_per_kg']),3),mk=r(f(c['knee_Nm_per_kg']),3),ma=r(f(c['ankle_Nm_per_kg']),3)))
c=g['stair_up']; close=lambda a:a-np.linspace(0,1,101)*(a[-1]-a[0])      # last sample = first
S=[close(A(x)) for x in ((A(c['knee_deg'])-A(c['shank_lean_deg']))*d,A(c['knee_deg'])*d,A(c['ankle_deg'])*d,c['knee_Nm_per_kg'],c['ankle_Nm_per_kg'])]
open(R+'/walker/src/gaitdata.js','w').write('// Written by walker/mkgait.py from analysis/gait/gait.json. Do not edit.\nexport const GAIT='+json.dumps(o,separators=(',',':'))+';\nexport const STAIRS='+json.dumps([[round(float(x),4) for x in s] for s in S],separators=(',',':'))+';\n')
print('thigh, knee, ankle on stairs:',[[round(float(x/d)) for x in s[::10]] for s in S[:3]])
