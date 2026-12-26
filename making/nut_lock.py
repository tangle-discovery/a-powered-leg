"""What tries to turn the knee's shaft nuts, and what holds them. Plain sums, nothing measured, nothing built.
python making/nut_lock.py     sizes from v2/knee.py; every assumed number stands in A with its reason"""
from math import pi,sqrt
A=dict(mu=.15,          # dry to greasy steel on steel; assumed, both for what drags and for what holds
 wave_N=100.,           # force of the wave washer squeezed between ring and shoulder; assumed, a workshop measures it
 load_N=2000.,          # one bearing's share of a hard step (about 4 kN across the knee); assumed
 seal_Nm=.10,           # drag of the frame's lip seal on the nut's collar, 20 mm, stiff with dirt; assumed high
 tight_Nm=20.,          # torque put on the right nut
 settle=.5,             # share of its squeeze left after the faces have bedded in; assumed
 tau_MPa=300.,          # shear stress at which tempered spring steel strip starts to give; assumed low
 lock_Nm=0.)            # thread lock is not counted: it may be forgotten or oily
r_face,r_bore,r_thread,pitch=10.7,10.,7.7,1.  # mm: middle of the nut's face on the ring, shaft, thread flank, pitch
t,w_finger,r_finger,w_tab,r_tab=.4,1.,8.8,1.2,6.8 # mm: lock plate
g=globals(); g.update(A); m=1e-3
creep=mu*load_N*r_bore*m                                           # the most a ring that creeps on the shaft can pull with
def nut(F):  # friction in the thread against turning off, at squeeze F: flank friction less the slope that helps it off
    return F*(mu/.866*r_thread-pitch/2/pi)*m
F_right=settle*tight_Nm/((mu/.866*r_thread+pitch/2/pi+mu*r_face)*m)
plate=min(t*w_finger*tau_MPa*r_finger,t*w_tab*tau_MPa*r_tab)*m
def side(name,F):
    hold=2*mu*F*r_face*m; slips=creep>hold; drag=(min(creep,mu*F*r_face*m) if slips else 0)+seal_Nm
    print(f"{name}: squeeze {F:.0f} N; the ring {'can creep' if slips else 'cannot creep'} (pull up to {creep:.1f} Nm, its two faces hold {hold:.2f}); reaches the nut {drag:.2f} Nm; thread friction alone holds {nut(F):.2f} Nm = {nut(F)/drag:.1f} times; lock plate alone {plate:.2f} Nm = {plate/drag:.1f} times")
    return dict(squeeze_N=F,reaches_Nm=drag,friction_Nm=nut(F),plate_Nm=plate,margin_without=nut(F)/drag,margin_plate=plate/drag)
def mistakes():
    """numbers of order/mistakes-knee.json"""
    from math import degrees,atan
    drop,mu_dry=.25,.3                                            # end cap r 13.35 in the bore 13.6 of the frame's ring nut: that lands first; dry aluminium on aluminium, assumed
    swing=60.                                                      # degrees the knee turns one way in a walking step, rounded; the most one step could turn the nut
    return dict(nut=dict(steps_to_cap=.46/pitch*360/swing,steps_off=2.6/pitch*360/swing),bearing_missing=dict(friction_Nm=mu_dry*load_N*13.35*m,angle_deg=degrees(atan(drop/17.))),      # the angle chips stand 17 off the axis
      set_screw=dict(tilt_deg_per_turn=degrees(atan(1.25/27.5)),turn_mm=1.25),                                # M8 pitch; the screws press 27.5 above the middle of the dome
      flexion_bumper=dict(deg=1.9))                                                             # carrier and rubber 3.0 thick, 27.6 from the axis
if __name__=="__main__":
    print("Computed; nothing here has been built or measured."); side("left nut, on the wave washer",wave_N); side("right nut, tightened",F_right)
    print(f"steps between two locking places: {360/5/4/5:.1f} degrees = {pitch*3.6/360:.2f} mm of travel; the finger has {(1.3-w_finger)/2/r_finger*57.3:.1f} degrees of play in its hole"); print(mistakes())
