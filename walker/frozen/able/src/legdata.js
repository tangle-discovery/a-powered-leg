// Written by walker/mkleg.mjs. Do not edit.
export const LEG = {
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
  "knee_max_deg": 120
 },
 "mass": {
  "from": "analysis/leg2/mass.json, groups; both drives and their rods counted with the shank",
  "shank": {
   "kg": 4.0357,
   "com_below_knee_m": 0.2022,
   "inertia_kgm2": 0.056332
  },
  "foot": {
   "kg": 0.8909,
   "com_below_ankle_m": 0.0376,
   "com_ahead_m": 0.0151,
   "inertia_kgm2": 0.003194
  },
  "thigh_part_kg": 2.2018,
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
  "efficiency_ankle": 0.856,
  "lead_m": 0.004,
  "inertia_knee_kgm2": 0.00001139,
  "inertia_ankle_kgm2": 0.0000102,
  "friction_motor_Nm": 0.0295,
  "friction_motor_Nm_per_rad_s": 0.000051,
  "kt_Nm_per_A": 0.052,
  "ke_Vs_per_rad": 0.0347,
  "phase_ohm": 0.0965,
  "idle_W": 4,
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
   "from": "helper-spring.json, stop_toes_up, in series with the carbon foot (180 Nm per degree, its owner's run with assumed carbon); an upper bound, frames taken as rigid",
   "toes_up_rad": 0.34907,
   "Nm_per_rad": 6797,
   "toes_down_note": "assumed 3000 Nm per rad at -20 degrees: no number yet"
  },
  "brake": {
   "on": true,
   "slip_Nm": 3.316,
   "close_s": 0.075
  },
  "joints": {
   "from": "order/mistakes-drives.json, right (knee; no ankle numbers yet)",
   "knee_push_N": 5773,
   "knee_pull_N": 3703
  },
  "heat": {
   "winding_J_per_K": 42.3,
   "knee_can_J_per_K": 276,
   "ankle_can_J_per_K": 158,
   "knee_winding_to_can_K_per_W": 1.29,
   "ankle_winding_to_can_K_per_W": 1.29,
   "knee_can_to_frame_K_per_W": 1.39,
   "ankle_can_to_frame_K_per_W": 1.42,
   "frame_J_per_K": 953,
   "frame_to_room_K_per_W": 1.05,
   "air_C": 30,
   "derate_from_C": 105,
   "derate_to_C": 125,
   "derate_frame_from_C": 46,
   "derate_frame_to_C": 51,
   "frame_note": "a warm frame cuts the ankle motor only, never the knee",
   "varnish_gone_C": 200,
   "varnish_note": "assumed: only reached when the winding sensor is missing"
  }
 },
 "standin": []
};
