"""THE SHARED LAYOUT of the rebuilt leg. One owner: the lead. Everybody reads it, nobody else changes it.
Units mm. x forward, y left, z up. Ground z=FLOOR_Z (-23: a boot sole lower than the old z=0). Neutral pose: knee straight, foot flat. Knee axis = line x=0,z=500 (along y). Ankle axis = line x=0,z=92.
Carried over from an earlier leg: knee and ankle height, foot length, knee crank, frameless motors 50 x 22.6, ball screws 12 x 4, brake length, ten 18650 cells.
New here: the outline, and what had to move to stay inside it (ankle crank 60 -> 46, ankle motor forward and up, series spring in line with the ankle screw instead of two springs in front).
What the leg bears and gives is worked out in analysis/leg2 from these numbers and the solids; nothing here has been built, and this file claims no strength."""
from math import *
KNEE_Z,ANKLE_Z=500.,92.
FLOOR_Z=-23.                                                               # the floor under the sole or under the wearer's own boot, level ground: knee axis 523 and ankle axis 115 above it. Every solid keeps its place, only the floor moved (before: 0). 23 = 32 of boot sole under the heel (assumed until a source is opened) less the 9 between z 0 and the bare blade's underside
# ------------------------------------------------ the outline: a slim shin, calf and ankle. z: centre x, half depth (x), half width (y)
ENV=[(62,-12,48,31),(92,-12,48,32),(120,-12,45,31),(150,-12,43.5,31.5),(180,-11,45,34),(210,-10,47,38),(250,-12,51,43),(300,-15,56,48),(350,-17,59,51),(400,-16,59,52),(440,-11,56,51),(470,-6,53,50),(500,-3,52,49),(540,-3,49,46),(575,0,44,44)]
P=2.4                                              # sections are superellipses |x|^P+|y|^P=1: a soft rounded oval
def env(z):
    """centre x, half depth, half width of the outline at height z (smooth)"""
    from bisect import bisect_right
    Z=[e[0] for e in ENV]; z=min(max(z,Z[0]),Z[-1]); i=min(max(bisect_right(Z,z)-1,0),len(Z)-2); t=(z-Z[i])/(Z[i+1]-Z[i]); out=[]
    for k in (1,2,3):
        y=[e[k] for e in ENV]; d=lambda j:(y[min(j+1,len(y)-1)]-y[max(j-1,0)])/(Z[min(j+1,len(Z)-1)]-Z[max(j-1,0)])*(Z[i+1]-Z[i])
        out.append((2*t**3-3*t**2+1)*y[i]+(t**3-2*t**2+t)*d(i)+(-2*t**3+3*t**2)*y[i+1]+(t**3-t**2)*d(i+1))
    return tuple(out)
def width_at(x,z,off=0.):
    """half width in y of the outline at (x,z), moved inwards by off; 0 if x is outside"""
    c,a,b=env(z); a-=off; b-=off; u=abs(x-c)/a; return 0. if u>=1 else b*(1-u**P)**(1/P)
def inside(x,y,z,off=0.): return abs(y)<=width_at(x,z,off)
# ------------------------------------------------ layers, measured inwards from the outline
SKIN=(0.,1.8)          # covers: outer face on the outline, 1.8 thick. Owner: covers
FRAME=(0.,6.5)         # two side frames, left and right: outer face on the outline, up to 6.5 thick. Owner: frame
HARD=8.                # everything else stays at least this far inside the outline
# the two frames run from the ankle bearing (z 74) to the knee bearing (z 526). At each height a frame covers |x-cx| <= FR*a; covers fill the rest, front and back, 0.8 gap, flush
FR=.60; GAP=.8
WINDOWS=[(-16,268,46,40),(-16,326,50,46),(-14,386,50,44),(-20,212,34,34)]    # openings through each side frame (x,z,width,height, corners r 8): the drives and cells show through
# ------------------------------------------------ joints
KNEE=dict(axis=(0,500),shaft_d=20.,shaft_y=(-46,46),bearing=dict(od=32,id=20,w=7,y=39.5),head_y=(-33,33),flex_max=113.,   # steel ends the bend at 112.0; one degree more for tolerance
    pyramid_base_z=546.,pyramid_top_z=575.)
#   bearing: 2 crossed-roller or deep-groove bearings centred at y=+-39.5, outer ring in the frame (frame owns the seat and the retaining ring), inner ring on the shaft (knee owns shaft and bearings)
#   knee head is an aluminium body between y=-33 and 33 (thigh side). Crank eye pin K_EYE runs between its two rear cheeks
ANKLE=dict(axis=(0,92),shaft_d=15.,shaft_y=(-29,29),bearing=dict(od=24,id=15,w=5,y=24.),block_y=(-20,20),pf=20.,df=20.)
#   ankle block between y=-20 and 20 (foot side). Frame seats for the bearings centred at y=+-24
FOOT_FACE=dict(z=62.,x=(-28,48),y=(-22,22),bolts=[(-30,19),(-30,-19),(21,19),(21,-19)],dowels=[(0,19),(0,-19)],bolt="M6")   # ankle block sits on the foot clamp here; ankle owns the block and the four bolts, foot owns what they screw into
# ------------------------------------------------ the two drives. A drive is a line from a trunnion (fixed in the frame, pivots about y) to an eye pin
K_TRUN=(-30.,308.); K_EYE=(54*cos(radians(130)),500+54*sin(radians(130)))        # (-34.7, 541.4), pin d 10 along y, between y=-27 and 27
A_TRUN=(-20.,198.); A_EYE=(-46.,92.)                                              # crank 46 behind the ankle axis; pin d 9 along y, between y=-17 and 17
def line(p,q): L=hypot(q[0]-p[0],q[1]-p[1]); return ((q[0]-p[0])/L,(q[1]-p[1])/L),L
K_DIR,K_LEN=line(K_TRUN,K_EYE); A_DIR,A_LEN=line(A_TRUN,A_EYE)                    # unit vector in (x,z) and length, neutral pose. 233.4 and 109.1
# corrected 05:11: knee housing r 27 with a slim neck r 19 (it swings 6.1 degrees back and 5.8 forward over knee 0 to 120 and must stay inside the calf), both housings shorter so that they clear each other
# stations s along each drive from the trunnion towards the eye. Radii are the largest allowed
KD=dict(encoder=(-53,-48.5,24),brake=(-47.5,-22.5,25),housing=(-54,20,27),neck=(20,130.5,19),motor=(-20,3,25),thrust=(3.5,14,19),rod=(118,233,12),screw_d=12.,lead=4.,nut=(107,124,13),gland=(124.5,130.5,19),travel=(-91.7,0),trunnion_pin=dict(d=10,y=(28,42)))
# ankle screw decided 24 Dec: rolled ball screw SKF SD 10x4, nut 21 x 28 (analysis/leg2/ankle.py). Ratings read by the parent, not opened again
AD=dict(encoder=(-46,-42,24),housing=(-46,-2,27.5),neck=(-2,38,17),motor=(-41,-17,25),thrust=(-16,-6,19),screw_d=10.,lead=4.,screw_tip=60.,nut=(15,43,11),tube=(13.2,83,14),travel=(-15.9,14.8),trunnion_pin=dict(d=10,y=(27.5,33)),cell=(83,94,12),eye=(94,109.1,11))
#   kdrive owns the whole knee drive with its push tube and eye. adrive owns the ankle housing, motor, screw, nut. spring (the module keeps its old name) owns the push tube from s=13.2, the load cell and the rod end
#   travel: how far the sliding parts move from the neutral pose (knee bends 120: 91.7 back; ankle 20 down: 15.9 back, 20 up: 14.8 out). They must clear everything on that way.
#   the ankle neck is bored 30 so that the push tube (d 28) can slide 16 mm into it; tube and load cell stub are bored d 11 up to s=82.5, because the screw tip (s=60) reaches s=75.9 in them with the toes 20 down. The spring in line with the screw is gone: a helper spring stands in front of the ankle (owner: ankle)
#   housings: the frame owns the bushed holes the trunnion pins turn in
# ------------------------------------------------ battery and electronics
CELL=dict(d=18.5,l=65.2); CELL_XY=[(11,-19.7),(11,0),(11,19.7),(28,-9.85),(28,9.85)]; CELL_Z=[(293,358.2),(361,426.2)]     # ten cells upright, two storeys of five, front of the shin
BATTERY_BOX=dict(x=(0.3,39.5),y=(-31,31),z=(286,434))     # case follows the outline at offset HARD-6 in front; slides out forwards after the front cover; blind connector at its foot, x=14, y=0, z=286
BOARDS_BOX=dict(x=(9,34),z=(150,282),back_board=dict(x=11,z=(253,283)),front_board=dict(x=21,z=(226,283)),main_board=dict(x=17,z=(160,222)))                      # width: inside outline minus HARD. The ankle motor reaches x=18.4 at z 239 (it slopes down and back), so: ankle motor board at x=11, z 253 to 283, up to 56 wide; knee motor board at x=21, z 226 to 283, parts on its front only below z 246; main board at x=17, z 160 to 222, capacitors between; owner: boards
KNEE_NODE=dict(x=(6,34),y=(-30,30),z=(438,470))            # small knee sensor and power board in front of the drive rod; owner: boards
# ------------------------------------------------ foot: carbon, split toe, in a low open shell
FOOT=dict(toe_x=185.,heel_x=-68.,width=78.,clamp_z=(44,62),toe_leaf_t=8.,heel_leaf_t=4.5,split_y=0.,split_from_x=70.,sole_t=9.)
# ------------------------------------------------ socket (thigh side): axis leans 0; pyramid receiver on the head's pyramid
SOCKET=dict(z=(575,850),adapter=(562,604),bottom_r=30.,sections=[(604,0,36,36),(640,2,58,54),(700,4,72,66),(760,4,80,73),(820,2,86,79),(850,0,90,82)])
# ------------------------------------------------ cables: the ways everybody keeps free. Owner of all cable runs: loom
LOOM=dict(main=[(2,-27,150),(2,-29,200),(4,-34,250),(3,-37,300),(2,-39,360),(2,-39,430),(6,-34,462)],left=[(2,27,150),(2,29,200),(4,34,250),(3,37,300),(2,39,360),(2,39,430)])   # two trunks along the inside of the frames, d 7, clamped every 30
PORTS=dict(knee_motor=(-6,-27,300),knee_brake=(-6,-27,276),knee_encoder=(-14,-24,252),ankle_motor=(4,-24,226),ankle_encoder=(6.1,-21.1,237.3),load_cell=(-34,-12,112),battery=(14,0,284),knee_angle=(0,-34.6,472.6),ankle_angle=(0,-20,104),charge=(36,0,455))   # where each cable ends; the owner of the thing puts a connector there, loom puts its mate
PORT_DIRS=dict(ankle_encoder=dict(out=(.587,-.797,-.144),wide=(-.798,-.569,.196)),ankle_motor=dict(out=(.238,0,.971),wide=(-.798,-.569,.196)),knee_angle=dict(out=(0,0,-1)))      # which way the plug leaves, and along which line it is wide (from the owners of the sockets)
# ------------------------------------------------ who owns what, what moves with what
MODULES="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()
GROUPS="thigh shank foot kbody krod abody arod".split()   # thigh: socket, knee head. shank: frame, covers, battery, boards, loom. foot: ankle block, foot. kbody/krod: knee housing with its insides / push tube, nut, eye. abody/arod: same for the ankle; push tube, load cell and eye are arod
COLOURS="carbon, black anodising, bare machined aluminium and titanium, dark steel; one small orange accent per module at most, and only on something a hand touches"
