"""the knee brake's magnet and springs, one place for all: read by v2/kdrive.py (drawing), braketest.py, shorted.py, drivejoints.py. mm, N, MPa.
Drawn with the power off. The springs stand in pairs, one in the other, wound in opposite hands; they reach from holes in the magnet's inner pole into pockets of the armature.
ASSUMED: iron carries 1.6 T; shear stiffness of the wire 80 GPa; fatigue of the wire after Zimmerli as textbooks give it, from memory, not opened: 241 about 379 MPa plain, 398 about 534 shot-peened; wire of 2000 MPa, .67 of it in shear."""
from math import pi
POLE=(5.4,12.9); OUTER=(20.4,24.95); BACK=-47.5; TOP=-37.2; GROOVE=-43.6      # inner pole's radii, outer pole's, magnet body from BACK to TOP, floor of the coil's groove
PLATE=3.8; FACE=-33.1; AIR=.30; SHIM=.05; TURNS=80; COIL_R0=13.26              # armature's thickness and the side that meets the disc
N=6; RING=9.5; HOLE=2.5; FLOOR=-41.7; WEB=1.1                                  # nests of springs, their circle, the holes' radius, the holes' floor, what stays of the armature under a pocket
LENGTH=FACE-WEB-FLOOR; TRAVEL=AIR-SHIM; SHUT=330.
OUT=dict(d=.95,D=3.85,active=5.75,share=.73); IN=dict(d=.6,D=2.0,active=10.,share=.27); CLOSINGS=160*365*10      # 160 in a day of eight sitting hours: states.json, 30 s of rest first
A1=pi*(POLE[1]**2-POLE[0]**2)-N*pi*HOLE**2; A2=pi*(OUTER[1]**2-OUTER[0]**2); kA=(1/A1+1/A2)*1e6; NECK=2*pi*POLE[1]*PLATE; FULL=1.6*min(A1,NECK)*1e-6; MU0=4e-7*pi
OHM=2.0/2.1**2*(COIL_R0+3.285)/16.045                                          # 20 C; the wire on its middle ring
MASS=(pi*(23.9**2-6.2**2)*PLATE-N*pi*HOLE**2*(PLATE-WEB))*7.85e-6
def spring(q,peened=False):
    """one spring of a nest: rate, load, stress shut and held open, safety of the wire for closings without number (Goodman)"""
    d,D,n=q["d"],q["D"],q["active"]; C=D/d; k=80000*d**4/(8*D**3*n); s=8*D/(pi*d**3)*((4*C-1)/(4*C-4)+.615/C); F=SHUT/N*q["share"]; lo,hi=s*F,s*(F+k*TRAVEL); a,m=(hi-lo)/2,(hi+lo)/2; Su=2000*.67; A,M=(398.,534.) if peened else (241.,379.)
    return dict(wire=d,outside=round(D+d,2),active_turns=n,all_turns=round(n+1.6,2),N_per_mm=round(k,1),N_shut=round(F,1),N_open=round(F+k*TRAVEL,1),free_mm=round(LENGTH+F/k,1),shut_mm=round(LENGTH,2),open_mm=round(LENGTH-TRAVEL,2),pressed_solid_mm=round((n+1.6)*d,2),MPa=[round(lo),round(hi)],safety=round(1/(a/(A/(1-M/Su))+m/Su),2))
RATE=N*(spring(OUT)["N_per_mm"]+spring(IN)["N_per_mm"])
def pull(flux): return flux**2/2/MU0*kA
if __name__=="__main__":
    print("area inner pole %.0f, outer %.0f, armature's neck %.0f mm2; armature %.0f g; most pull %.0f N against %.0f N held open"%(A1,A2,NECK,MASS*1000,pull(FULL),SHUT+RATE*TRAVEL)); [print(n,spring(q),"peened",spring(q,True)["safety"]) for n,q in(("outer",OUT),("inner",IN))]
