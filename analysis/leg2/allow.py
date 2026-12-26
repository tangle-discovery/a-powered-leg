"""Material strength and fatigue allowables, MPa. Every number tagged.
7075-T6  Su 572, Sy 503  published: PMC7180959 table 1 (typical, not A-basis). Curve: PMC8836612 eq 13-14 (restates the unnotched handbook fit):
         log10 N = 18.21 - 7.73 log10(Seq - 10), Seq = Smax (1-R)^0.62, stress in ksi (unit inferred: only ksi gives sane values).
17-4PH   565 MPa max stress at 1e6 cycles, R 0.1, machined wrought, NOT aged: published PMC13860700. H900 Sy 1103, Su 1343: published as index text
         (Univ. Waterloo fatigue database, Boeing 1968). Using the un-aged curve for H900 is conservative; slope beyond 1e6 assumed flat x0.93.
6082-T6  Su 310, Sy 260: ASSUMED (sheet minimum, not checked here); fatigue ASSUMED = the 7075 curve times 310/572.
Ti-6Al-4V 445 MPa max stress at 1e7, R 0.1: published PMC8201223. Su 895, Sy 828: assumed (grade 5 minimum, not checked here).
Factors  ASSUMED textbook (Marin/Shigley) values, not opened here: machined surface 4.51 Su^-0.265 (Al, steel), 99 % reliability 0.814, size 0.90."""
from math import log10
KSI=6.8948
SU={'al':572.,'alw':572.,'al6':310.,'steel':1343.,'ti':895.}; SY={'al':503.,'alw':503.,'al6':260.,'steel':1103.,'ti':828.}
def smax_al(N,R): return (10**((18.21-log10(N))/7.73)+10)*KSI/(1-R)**.62
def factors(m): return min(1.,4.51*SU[m]**-.265)*.814*.90
def fat_allow(m,N,R):
    """largest permitted peak (local, elastic) stress at N cycles, after all factors; SF = this / computed peak"""
    base={'al':lambda:smax_al(N,R),'alw':lambda:smax_al(N,R),'al6':lambda:smax_al(N,R)*310/572,'steel':lambda:565*.93*(.9/(1-R))**.5,'ti':lambda:445*(.9/(1-R))**.5}[m](); return base*factors(m)
def life(m,S,R=.04):
    """cycles to failure at computed peak S after the same factors (None: beyond 1e9, outside the test data)"""
    lo,hi=3.,9.
    if fat_allow(m,1e9,R)>=S: return None
    for _ in range(60):
        a=(lo+hi)/2
        if fat_allow(m,10**a,R)>S: lo=a
        else: hi=a
    return 10**lo
if __name__=='__main__':
    for m in SU: print(m,'factors',round(factors(m),3),{N:round(fat_allow(m,N,.036)) for N in (2e6,3e6)},'raw Al' if m=='al' else '',round(smax_al(3e6,.036)) if m=='al' else '')
