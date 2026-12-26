"""Where the covers are screwed to the side frames. Read by frame.py (which makes the lugs and their threads) and covers.py (which makes the holes over them), so that the two can never disagree. Owner: frame and covers.
Every lug is short on purpose: it ends 6.9 mm along the skin from the frame's edge and 4.2 mm deep, so it never reaches further in than the frame's own front edge and the boards and the battery pass between the lugs."""
import layout as L
from math import *
ARC,DEEP=4.3,4.2                                            # screw: mm along the skin from the frame's edge; how deep below the skin the lug ends
FRONT=dict(fl=(150.,223.8,245.5,274.),fu=(295.,340.,385.,428.),br=(448.,479.))      # lower shin cover, battery cover, knee brow
BACK=dict(cl=(186.,222.,258.,294.),cu=(330.,384.,424.))                           # calf shell, lower and upper
def _pt(z,t,d=0.): c,a,b=L.env(z); a-=d; b-=d; return c+a*cos(t)**(2/L.P),b*sin(t)**(2/L.P)
def x_at(z,s,arc=ARC):
    """x of a point `arc` mm along the skin past the frame's edge, front (s=1) or back (s=-1)"""
    c,a,b=L.env(z); lo,hi=1e-4,pi/2-1e-4
    for _ in range(40): m=(lo+hi)/2; lo,hi=(m,hi) if _pt(z,m)[0]-c>L.FR*a else (lo,m)
    t=lo; p=_pt(z,t); g=0.
    while g<arc and t>.02: t-=.002; q=_pt(z,t); g+=hypot(q[0]-p[0],q[1]-p[1]); p=q
    return c+s*(p[0]-c)
LUGS=[(x_at(z,1),z,1) for g in FRONT.values() for z in g]+[(x_at(z,-1),z,-1) for g in BACK.values() for z in g]      # (x, z, which way it points)

def on_wall(x,z,s,left): return s<0 and 162.<z<410. and not any(u<z<v for u,v in(((262.,306.),) if left else ((186.,205.),)))      # behind the frames' rear edge the calf shell is screwed to the rear wall's flange, except where the wall leaves a gap

# the guard outside each frame, and the fan's collar inside it: places (x, z) on the skin that frame.py cuts and covers.py fills
GUARD_STUDS=[(-9.,130.),(11.,130.)]                       # two headed studs M3: the guard's keyholes go over them and slide up by GUARD_LIFT
GUARD_LIFT=8.
GUARD_TURN=(-29.5,466.5)                                     # the quarter turn: a slot through the frame that the stud's cross pin passes, then turns behind
COLLAR_SCREWS=[(-42.,419.5),(-20.,432.)]                   # M2.5, from outside, under the guard
CAN_SCREWS=[(-40.,338.)]                                   # left frame, M2.5 from outside, under the guard: into the clip of a capacitor can (boards)
CAN_HOLE=(-40.,342.6)                                      # right frame, M2.5 blind, 3 deep, from inside: the other can's clip
TEMP=(-20.,212.5)                                          # M2.5, 4 deep, from inside: temperature sensor's ring lug, 14.5 from the ankle drive's pin (boards)
WALL_PEGS=[-38.,13.]                                       # x of the wall's pegs on each side; their height follows the wall
WALL=[(-66.,249.3),(-48.,249.6),(-44.,250.2),(-37.,251.2),(-30.,252.),(-20.,252.2),(-14.,251.2),(-6.,250.4),(6.,249.8),(24.,250.)]      # the wall's middle line (x, z): 1.2 mm from both drives in every position, measured on their solids
FAN=(-27.,30.,394.5)                                       # middle of the fan 40 x 40 x 15, axis along y
def _sm(z,a,b): t=min(1.,max(0.,(z-a)/(b-a))); return t*t*(3-2*t)
def gap(z): return 6.-2.*_sm(z,128.,184.)+2.*_sm(z,446.,482.)      # air between frame and guard: 4 where the fans sweep it, 6 of still air below and above
KNEE_R,ANKLE_R=31.,23.                                     # round caps over the two joints, set into the guard
def back(z):
    """how far the guard's rear edge stands behind the frame's: one smooth line, so that the air gets round the frame's edge and the calf shell's screws are covered"""
    def sm(a,b): t=min(1.,max(0.,(z-a)/(b-a))); return t*t*(3-2*t)
    return 9.*sm(135.,190.)*(1-sm(455.,492.))+4.2*sm(150.,170.)*(1-sm(246.,268.))      # further back where the duct's air goes in under it
