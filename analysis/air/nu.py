"""python nu.py <tube case> ...   heat transfer on the wall against Hallman's experiment: water pushed up a warm vertical tube, NASA TN D-1104, 1961, https://ntrs.nasa.gov/citations/19980235517
MEAS: Ra, lowest and highest Nu among his measured points near it, read off Fig. 9 by eye (+-0.1). His own middle is not given; the middle here is halfway between the two.
theory: his analysis, Nu = 1.40 Ra^0.28 (Ra 100 to 10,000); a separate solution of the settled flow agrees within 1 % from Ra 175 to 1000.
Ours is air, his is water: same Ra, other Pr. In settled flow Pr drops out; near the inlet, and through changing properties, it does not."""
import pyvista as pv,numpy as np,json,sys
from math import *; import air
MEAS=np.array([(175,6.0,6.8),(200,6.17,6.91),(240,6.26,6.91),(273,6.53,6.96)])
def against(Ra,Nu):
    lo,hi=(float(np.interp(Ra,MEAS[:,0],MEAS[:,i])) for i in(1,2)); th=1.4*Ra**.28; return dict(measured=[round(lo,2),round(hi,2)],inside_band=lo<=Nu<=hi,miss_to_middle_pct=round(100*(Nu/((lo+hi)/2)-1),1),miss_to_theory_pct=round(100*(Nu/th-1),1)) if MEAS[0,0]-3<=Ra<=MEAS[-1,0]+3 else dict(miss_to_theory_pct=round(100*(Nu/th-1),1))
def read(d):
    c=json.load(open(d+'/case.json')); open(d+'/c.foam','w').close(); r=pv.OpenFOAMReader(d+'/c.foam'); r.cell_to_point_creation=False; r.set_active_time_value(r.time_values[-1]); m=r.read(); g=m["internalMesh"]; b=m["boundary"]["tube"]; z=b.cell_centers().points[:,2]; Tw=np.array(b.cell_data["T"]); X=g.cell_centers().points; V=np.abs(g.compute_cell_sizes().cell_data["Volume"]); W=np.array(g.cell_data["U"])[:,2]; T=np.array(g.cell_data["T"]); o=[]
    for f in(.3,.45,.6,.75,.88):
        i=np.abs(z-f*c["L"]).argmin(); k=np.abs(X[:,2]-z[i])<1e-6+.1*c["cell_mm"]*1e-3; w=V[k]*W[k]/T[k]; Tb=(w*T[k]).sum()/w.sum(); Tf=(Tw[i]+Tb)/2; mu,kf,rho=float(air.mu(Tf)),float(air.k(Tf)),float(air.rho(Tf)); md=float(air.rho(c["Tin"]))*c["u"]*c["D"]/4; A=c["q"]/(md*1007); Ra=rho**2*9.81/Tb*1007*c["D"]**4*A/16/mu/kf; Nu=c["q"]*c["D"]/kf/(Tw[i]-Tb); o.append(dict(X=round(2*z[i]/c["D"]/(4*md*1007/kf),3),Ra=round(float(Ra)),Nu=round(float(Nu),2),**against(float(Ra),float(Nu))))
    return dict(cells_across=c["cells_across"],cell_mm=round(c["cell_mm"],3),along=o)
if __name__=="__main__":
    for d in sys.argv[1:]: print(d,json.dumps(read(d)))
