// Written by walker/mkleg.mjs. Do not edit.
export const LEG = {
 "sources": {
  "analysis/leg2/mass.json": {
   "commit": "7773a15",
   "what": "weights, centres and inertias of shin, foot, socket part"
  },
  "analysis/leg2/drive.json": {
   "commit": "7773a15",
   "what": "motor torque and speed with the voltage, losses, heat, brake slip"
  },
  "order/mistakes-drives.json": {
   "commit": "d8a6ff0",
   "what": "what the knee drive bears in push and pull, where it lets go for good, and how hard its program may pull"
  },
  "analysis/leg2/states.json": {
   "commit": "f1765cc",
   "what": "the six states, written in src/core.js by hand after it"
  },
  "v2/layout.py": {
   "commit": "ff9134f",
   "what": "axes, cranks, screw leads, floor"
  },
  "v2/knee.py": {
   "commit": "ab25890",
   "what": "hard end of the knee"
  },
  "analysis/leg2/helper-spring.json": {
   "commit": "0d7d054",
   "what": "the ankle's spring and stop"
  },
  "analysis/leg2/braketest.json": {
   "commit": "cc63c22",
   "what": "closing time of the brake, computed and doubled by the drives' owner"
  },
  "analysis/leg2/heat.py": {
   "commit": "1878012",
   "what": "the coil that holds the brake open, and where the rubbing heats"
  },
  "analysis/leg2/drivejoints.py": {
   "commit": "d8a6ff0",
   "what": "the screw efficiency with which the brake was counted"
  },
  "analysis/leg2/drivejoints.json": {
   "commit": "d8a6ff0",
   "what": "the drives' own stiffness"
  },
  "analysis/leg2/heel_curve.json": {
   "commit": "770f68c",
   "what": "force against travel at the ground under heel and ball"
  },
  "v2/mesh/foot.npz": {
   "commit": "bc80246",
   "what": "how high the drawn sole is over the floor at heel, ball and toe tip, foot flat"
  }
 },
 "geometry": {
  "from": "v2/layout.py",
  "knee_z_m": 0.5,
  "ankle_z_m": 0.092,
  "knee_crank_m": 0.054,
  "knee_crank_deg": 130,
  "knee_trunnion_m": [
   -0.03,
   -0.192
  ],
  "ankle_crank_m": 0.046,
  "ankle_trunnion_m": [
   -0.02,
   0.106
  ],
  "knee_max_deg": 112,
  "knee_rubber_deg": 107,
  "floor_m": -0.023,
  "knee_over_floor_m": 0.523,
  "ankle_over_floor_m": 0.115
 },
 "mass": {
  "from": "analysis/leg2/mass.json, groups; both drives and their rods counted with the shank",
  "shank": {
   "kg": 4.7769,
   "com_below_knee_m": 0.2077,
   "com_ahead_m": -0.0101,
   "inertia_kgm2": 0.066569
  },
  "foot": {
   "kg": 1.0116,
   "com_below_ankle_m": 0.0456,
   "com_ahead_m": 0.0177,
   "inertia_kgm2": 0.00455
  },
  "thigh_part_kg": 2.3681,
  "thigh_part_com_above_knee_m": 0.1232,
  "thigh_part_inertia_kgm2": 0.027701,
  "thigh_kept": 0.7,
  "thigh_kept_note": "assumed: share of the thigh that is left"
 },
 "drive": {
  "from": "analysis/leg2/drive.json, walker",
  "torque_peak_Nm": 1.75,
  "no_load_rad_s": 557,
  "no_load_by_charge": {
   "100 %": 656,
   "30 %": 557,
   "10 %": 520
  },
  "torque_limit": {
   "copper_C": [
    20,
    60,
    80,
    100,
    105,
    110,
    115,
    120,
    125
   ],
   "motor_Nm": [
    1.75,
    1.673,
    1.634,
    1.596,
    1.586,
    1.183,
    0.784,
    0.389,
    0
   ]
  },
  "torque_loss_per_K": 0.0011,
  "efficiency_knee": 0.848,
  "efficiency_ankle": 0.858,
  "lead_m": 0.004,
  "inertia_knee_kgm2": 0.00001139,
  "inertia_ankle_kgm2": 0.00001,
  "friction_motor_Nm": 0.0295,
  "friction_motor_Nm_per_rad_s": 0.000051,
  "kt_Nm_per_A": 0.052,
  "ke_Vs_per_rad": 0.0347,
  "phase_ohm": 0.0965,
  "idle_W": 6.1,
  "sensor_delay_s": 0.01,
  "sensor_delay_note": "assumed; the network decides every 20 ms on top",
  "ankle_parallel_spring": {
   "from": "analysis/leg2/helper-spring.json",
   "preload_Nm": 23.2,
   "k_Nm_per_rad": 166.32,
   "softens_Nm_per_rad2": 59.85,
   "free_rad": 0,
   "friction_share": 0.0644,
   "worst_miss_of_fit_Nm": 0.16
  },
  "ankle_stop": {
   "toes_down_Nm_per_rad": 11974,
   "from": "helper-spring.json, stop_toes_up, in series with the carbon foot (180 Nm per degree, its owner's run with assumed carbon); an upper bound, frames taken as rigid",
   "toes_up_rad": 0.34907,
   "Nm_per_rad": 6797,
   "toes_down_note": "assumed 3000 Nm per rad at -20 degrees: no number yet"
  },
  "pack": {
   "from": "analysis/leg2/drive.py pack(30): 30 % charge, cells aged by half, 30 mohm of wiring assumed",
   "no_load_V": 35.22,
   "ohm": 0.3118,
   "limit_A": 35
  },
  "knee_straight_stop": {
   "from": "told by the knee's owner, 24 Dec: hand sums on solved parts; rubber 15 to 60 Nm at its end, steel 15,000 to 40,000",
   "rubber_from_deg": 0.05,
   "steel_from_deg": 0.97,
   "rubber_Nm_per_rad": 1868,
   "steel_Nm_per_rad": 27000
  },
  "brake": {
   "on": true,
   "slip_Nm": 3.316,
   "close_s": 0.05,
   "give_Nm_per_rad": 35575,
   "give_note": "the drive alone; frame and bearing seats taken as rigid",
   "screw_efficiency": 0.9,
   "close_note": "analysis/leg2/braketest.json, closing: twice the slowest sum, nothing measured"
  },
  "joints": {
   "from": "order/mistakes-drives.json, the values of the right leg",
   "knee_push_N": 7091,
   "knee_pull_N": 5230,
   "knee_pull_note": "gives way for good above this; from 2789 N on the small ball bearing is dented and carries on",
   "knee_pull_limit_N": 1850,
   "ankle_push_N": 2790,
   "ankle_pull_N": 5500
  },
  "heat": {
   "winding_J_per_K": 42.3,
   "knee_can_J_per_K": 273,
   "ankle_can_J_per_K": 156,
   "knee_winding_to_can_K_per_W": 1.29,
   "ankle_winding_to_can_K_per_W": 1.29,
   "knee_can_to_frame_K_per_W": 1.04,
   "ankle_can_to_frame_K_per_W": 0.5,
   "frame_J_per_K": 1142,
   "frame_to_room_K_per_W": 0.96,
   "air_C": 30,
   "derate_from_C": 105,
   "derate_to_C": 125,
   "derate_frame_from_C": 74,
   "derate_frame_to_C": 77,
   "frame_note": "a warm frame cuts the ankle motor only, never the knee",
   "brake_coil_W": 3.8,
   "brake_coil_note": "analysis/leg2/heat.py, BRAKE: warms the knee can while the brake is held open",
   "drag_into_copper": 0.397,
   "drag_note": "heat.py, watts(): 0.6 of the motor's own drag (iron, eddies) heats the copper, the rest and all that rubs the can; T_h of drive.json over the whole friction",
   "varnish_gone_C": 200,
   "varnish_note": "assumed: only reached when the winding sensor is missing"
  }
 },
 "contact": {
  "from": "analysis/leg2/heel_curve.json (computed, rubber and foam assumed)",
  "heel_behind_m": 0.06,
  "heel_N_per_m": 108696,
  "heel_N_per_m2": 2803161,
  "worst_miss_of_fit": 0.024,
  "heel_damping_s_per_m": 0.75,
  "loss_note": "force times 1 + 0.75 x speed of pressing in: about a fifth of the energy lost at a strike; its owner assumes 15 to 30 %",
  "ball_ahead_m": 0.129,
  "ball_N_per_m": 374000,
  "ball_N_per_m_range": [
   310000,
   420000
  ],
  "toe_ahead_m": 0.174,
  "toe_N_per_m": 137000,
  "toe_note": "blades only; foam and rubber under the toes unknown, so the real tip is softer",
  "heel_up_m": 0.0029,
  "ball_up_m": 0.0004,
  "toe_up_m": 0.011699999999999999,
  "shear_N_per_m": [
   120000,
   200000,
   120000
  ],
  "front_N_per_m": [
   110000,
   400000
  ],
  "front_foam_m": 0.008,
  "shear_and_front_from": "told by the foot's owner, 24 Dec, hand estimates on assumed foam: shear heel 60 to 240, ball 100 to 400, toe 60 to 240 N/mm; front 60 to 400",
  "foot_front_m": 0.1936
 },
 "standin": []
};
