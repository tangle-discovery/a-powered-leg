"""Planar inverse dynamics of foot, shank and thigh (Newton-Euler, bottom up).

Axes: x forward, z up. Angles of segments are measured from vertical (shank, thigh: the
direction distal joint -> proximal joint, positive when the top leans forward) and from
horizontal (foot: ankle -> 5th metatarsal head, positive toe up).
Returned moments are internal, per kg of body mass: knee and hip extension positive,
ankle plantarflexion positive.
"""
import numpy as np
G = 9.81

# Segment data of the able-bodied limb as fractions of body mass M, segment length l, height H.
# de Leva 1996 (adjusted Zatsiorsky-Seluyanov), mean of female and male columns; see README.
INTACT = dict(m_foot=0.0133, m_shank=0.0457, m_thigh=0.1447,
              c_shank=0.4374, c_thigh=0.3854,        # COM from the proximal joint / l
              r_foot=0.278, r_shank=0.259, r_thigh=0.349,  # radius of gyration / l
              l_foot=0.15)                            # foot length / H, for its inertia


def d1(y, t):
    return np.gradient(y, t, edge_order=2)


def smooth(y, n):
    """Periodic-free zero-lag smoothing used before the second derivative."""
    from scipy.signal import savgol_filter
    return savgol_filter(y, n, 3) if n > 3 else y


def inverse_dynamics(t, ax, az, th_sh, th_ft, knee, Fx, Fz, Mw, M=1.0, H=1.75,
                     l_shank=0.246, l_thigh=0.245, l_mt=0.075, seg=None, abs_seg=None, ns=9):
    """t [s]; ax, az ankle position [m]; th_sh shank lean, th_ft foot pitch, knee flexion [rad];
    Fx, Fz ground force on the foot per kg body mass [N/kg]; Mw = moment of the ground force about
    the ankle, Fz*(cop_x-ax) + Fx*(az-z_ground), per kg [N m/kg] (plantarflexor demand positive).
    l_* are fractions of H. abs_seg overrides masses in kg: dict(m_foot, m_shank, c_shank, r_shank...)."""
    p = dict(INTACT)
    p.update(seg or {})
    a = abs_seg or {}
    mf = a.get('m_foot', p['m_foot'] * M) / M
    ms = a.get('m_shank', p['m_shank'] * M) / M
    mt = p['m_thigh']
    ls, lt = l_shank * H, l_thigh * H
    cs = a.get('c_shank', p['c_shank']) * ls     # from the knee
    ct = p['c_thigh'] * lt                       # from the hip
    If = mf * (p['r_foot'] * p['l_foot'] * H) ** 2
    Is = ms * (a.get('r_shank', p['r_shank']) * ls) ** 2
    It = mt * (p['r_thigh'] * lt) ** 2
    th_th = th_sh - knee                          # thigh lean: knee flexion tilts the thigh back
    dd = lambda q: d1(d1(smooth(q, ns), t), t)
    # segment points
    fx, fz = ax + .5 * l_mt * H * np.cos(th_ft), az + .5 * l_mt * H * np.sin(th_ft)
    kx, kz = ax + ls * np.sin(th_sh), az + ls * np.cos(th_sh)
    sx, sz = kx - cs * np.sin(th_sh), kz - cs * np.cos(th_sh)
    hx, hz = kx + lt * np.sin(th_th), kz + lt * np.cos(th_th)
    tx, tz = hx - ct * np.sin(th_th), hz - ct * np.cos(th_th)
    # counter-clockwise (toe-up / lean-back) positive about +(-y) ; work with N = r_x F_z - r_z F_x
    cr = lambda rx, rz, ax_, az_: rx * az_ - rz * ax_
    # foot
    Ax, Az = mf * dd(fx) - Fx, mf * (dd(fz) + G) - Fz          # force on foot from shank
    # ground force moment about ankle, N-convention: (cop-a)x*Fz-(z0-az)*Fx = Mw
    Nf = If * dd(th_ft)
    # moments about ankle: N_ankle(on foot) + Mw + gravity/inertia terms
    Na = Nf + cr(fx - ax, fz - az, mf * dd(fx), mf * (dd(fz) + G)) - Mw
    # shank: angle in N convention is -th_sh
    Kx, Kz = ms * dd(sx) + Ax, ms * (dd(sz) + G) + Az
    Nk = -Is * dd(th_sh) + cr(sx - kx, sz - kz, ms * dd(sx), ms * (dd(sz) + G)) \
        + cr(ax - kx, az - kz, Ax, Az) + Na
    Hx, Hz = mt * dd(tx) + Kx, mt * (dd(tz) + G) + Kz
    Nh = -It * dd(th_th) + cr(tx - hx, tz - hz, mt * dd(tx), mt * (dd(tz) + G)) \
        + cr(kx - hx, kz - hz, Kx, Kz) + Nk
    # N_a is the moment on the foot from the shank, toe-up positive: plantarflexor = -Na.
    # On the shank from the thigh, N positive swings the ankle forward = extension.
    # On the thigh from the pelvis, N positive swings the knee forward = flexion.
    return dict(ankle=-Na, knee=Nk, hip=-Nh, ankle_Fx=-Ax, ankle_Fz=-Az, knee_Fx=-Kx, knee_Fz=-Kz)
