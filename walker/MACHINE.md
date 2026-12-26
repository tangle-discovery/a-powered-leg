# What the walker takes for the machine leg

Written by `node walker/check/machine.mjs -w`. Computed from the drawing and the owners' files; nothing was built. A wearer of 80 kg.

| | what | unit | walker | drawing or owner | from |
|---|---|---|---|---|---|
| length | hip to knee axis | m | 0.441 | assumed | the wearer's hip height; the machine only fixes the knee; as the sound leg: the wearer's own body: his hip joint |
| length | knee axis to ankle axis | m | 0.408 | 0.408 | v2/layout.py; as the sound leg: made to measure: his sound knee and ankle are put at the machine's heights |
| length | ankle axis over the floor | m | 0.115 | 0.115 | v2/layout.py; as the sound leg: made to measure |
| length | knee axis over the floor | m | 0.523 | 0.523 | v2/layout.py |
| length | leg longer than drawn | m | 0 | 0 | only a mistake changes it |
| joint | knee crank | m | 0.054 | 0.054 | v2/layout.py |
| joint | knee crank, direction | rad | 2.269 | 2.269 | v2/layout.py |
| joint | knee drive's pivot, ahead | m | -0.03 | -0.03 | v2/layout.py |
| joint | knee drive's pivot, above the knee | m | -0.192 | -0.192 | v2/layout.py |
| joint | ankle crank | m | 0.046 | 0.046 | v2/layout.py |
| joint | ankle drive's pivot, ahead | m | -0.02 | -0.02 | v2/layout.py |
| joint | ankle drive's pivot, above the ankle | m | 0.106 | 0.106 | v2/layout.py |
| joint | screw lead, knee | m | 0.004 | 0.004 | v2/layout.py |
| joint | screw lead, ankle | m | 0.004 | 0.004 | v2/layout.py |
| range | knee meets the rubber | rad | 1.868 | assumed | 107 deg, told by the lead; in no file |
| range | knee, end of travel | rad | 1.955 | 1.955 | v2/knee.py END |
| range | knee rubber, stiffness | Nm/rad | 2000 | assumed | assumed; no sheet |
| range | knee end, stiffness | Nm/rad | 20000 | assumed | assumed |
| range | ankle stop, toes up | rad | 0.3491 | 0.3491 | analysis/leg2/helper-spring.json |
| range | ankle stop, stiffness | Nm/rad | 6797 | 6797 | analysis/leg2/helper-spring.json with 180 Nm a degree of carbon foot in series |
| range | ankle stop, toes down | rad | -0.349 | -0.3491 | analysis/leg2/helper-spring.json |
| range | ankle stop toes down, stiffness | Nm/rad | 11970 | 11970 | analysis/leg2/drivejoints.py stops(): ring and drive in line, its pieces assumed there |
| range | knee straight stop | rad | 0 | 0 | straight at 0 deg, v2/layout.py; as the sound leg: both knees end straight |
| range | knee straight stop, rubber | Nm/rad | 1868 | assumed | told by the knee's owner: hand sums on solved parts; varied in teaching |
| range | knee straight stop, steel behind it | Nm/rad | 27000 | assumed | told by the knee's owner: hand sums on solved parts; varied in teaching |
| range | knee straight stop, rubber touches at | rad | 0.0008727 | assumed | told by the knee's owner: hand sums on solved parts; varied in teaching |
| range | knee straight stop, steel touches at | rad | 0.01693 | assumed | told by the knee's owner: hand sums on solved parts; varied in teaching |
| mass | thigh with socket | kg | 7.83 | 7.83 | analysis/leg2/mass.json thigh, and 0.7 of a thigh of 10 % of his mass (assumed) |
| mass | thigh with socket, centre below the hip | m | 0.2167 | 0.2167 | analysis/leg2/mass.json; what is left of the thigh at 0.40 of its length (assumed) |
| mass | thigh with socket, inertia | kg m2 | 0.1564 | 0.1564 | analysis/leg2/mass.json |
| mass | thigh with socket, centre ahead | m | 0 | assumed | drawn 2.54 mm for the machine's part: left out; as the sound leg: under 3 mm |
| mass | shin with both drives | kg | 4.392 | 4.392 | analysis/leg2/mass.json |
| mass | shin, centre below the knee | m | 0.2045 | 0.2045 | analysis/leg2/mass.json |
| mass | shin, centre ahead | m | -0.009 | -0.009003 | analysis/leg2/mass.json |
| mass | shin, inertia | kg m2 | 0.06251 | 0.06251 | analysis/leg2/mass.json |
| mass | foot | kg | 1.012 | 1.012 | analysis/leg2/mass.json |
| mass | foot, centre below the ankle | m | 0.0456 | 0.0456 | analysis/leg2/mass.json |
| mass | foot, centre ahead | m | 0.0177 | 0.01769 | analysis/leg2/mass.json |
| mass | foot, inertia | kg m2 | 0.004551 | 0.004551 | analysis/leg2/mass.json |
| foot | heel, ahead of the ankle | m | -0.06 | -0.06 | analysis/leg2/heel_curve.json |
| foot | heel, over the floor, foot flat | m | 0.0029 | 0.0029 | v2/mesh/foot.npz through walker/train/sole.py |
| foot | heel, stiffness at first | N/m | 108700 | assumed | fitted to the owner's curve, next row |
| foot | heel, worst miss of the curve against its table | share | 0.02418 | 0 | analysis/leg2/heel_curve.json |
| foot | heel, damping | s/m | 0.75 | assumed | assumed so that 15 to 30 % is lost at a strike, as its owner assumes (check/heel_check.mjs) |
| foot | ball, ahead of the ankle | m | 0.129 | 0.129 | analysis/leg2/heel_curve.json |
| foot | ball, over the floor, foot flat | m | 0.0004 | 0.0004 | v2/mesh/foot.npz through walker/train/sole.py |
| foot | ball, stiffness | N/m | 374000 | 374000 | analysis/leg2/heel_curve.json, provisional |
| foot | toe tip, ahead of the ankle | m | 0.174 | 0.174 | analysis/leg2/heel_curve.json |
| foot | toe tip, over the floor, foot flat | m | 0.0117 | 0.0117 | v2/mesh/foot.npz through walker/train/sole.py |
| foot | toe tip, stiffness | N/m | 137000 | 137000 | analysis/leg2/heel_curve.json, blades only: the real tip is softer |
| foot | ball and toe, damping | s/m | 0.5 | assumed | told by the foot's owner, 24 Dec: keep 0.5; ball 0.3 to 3, toe 0.1 to 1; as the sound leg: its owner's own estimate comes to the same number |
| foot | friction on the floor | - | 0.6 | assumed | told by the foot's owner: 0.6, 0.45 to 0.8; no test; as the sound leg: rubber sole like a shoe's |
| foot | heel, shear along the floor | N/m | 120000 | assumed | told by the foot's owner, 60 to 240 N/mm |
| foot | ball, shear along the floor | N/m | 200000 | assumed | told by the foot's owner, 100 to 400 N/mm |
| foot | toe tip, shear along the floor | N/m | 120000 | assumed | told by the foot's owner, 60 to 240 N/mm |
| foot | front of the foot against an edge, foam | N/m | 110000 | assumed | told by the foot's owner, 60 to 400 N/mm |
| foot | front of the foot, foam pressed flat | N/m | 400000 | assumed | told by the foot's owner |
| foot | front of the foot, foam flat after | m | 0.008 | assumed | told by the foot's owner |
| foot | front of the foot, damping at the edge | s/m | 1.5 | assumed | assumed; as the sound leg: no number for either |
| foot | knee on the floor in a fall | N/m | 25000 | assumed | assumed; only after the count is over; as the sound leg: the counts end with the fall; the pictures alone use it |
| drive | motor torque at the most | Nm | 1.75 | 1.75 | analysis/leg2/drive.json |
| drive | motor speed at the most, 30 % charge | rad/s | 557 | 557 | analysis/leg2/drive.json |
| drive | torque per ampere | Nm/A | 0.052 | 0.052 | analysis/leg2/drive.json |
| drive | voltage per speed | V s/rad | 0.0347 | 0.0347 | analysis/leg2/drive.json |
| drive | phase resistance | ohm | 0.0965 | 0.0965 | analysis/leg2/drive.json |
| drive | resistance, rise per degree | 1/K | 0.00393 | 0.00393 | analysis/leg2/drive.json |
| drive | torque lost per degree | 1/K | 0.0011 | 0.0011 | analysis/leg2/drive.json |
| drive | screw efficiency, knee | - | 0.848 | 0.848 | analysis/leg2/drive.json |
| drive | screw efficiency, ankle | - | 0.858 | 0.858 | analysis/leg2/drive.json |
| drive | rotor and screw, knee | kg m2 | 0.00001139 | 0.00001139 | analysis/leg2/drive.json |
| drive | rotor and screw, ankle | kg m2 | 0.00001 | 0.00001 | analysis/leg2/drive.json |
| drive | friction at the motor | Nm | 0.0295 | 0.0295 | analysis/leg2/drive.json |
| drive | friction at the motor, with speed | Nm s | 0.000051 | 0.000051 | analysis/leg2/drive.json |
| drive | friction in the drive's pivots, under load | Nm/N | 0 | 0.00025; left out: about 1 Nm at the joint at the greatest push of 4,250 N | analysis/leg2/drive.json |
| drive | motor in a short, (pole pairs x inductance / resistance)^2 | s2 | 0.000123 | 0.0001218 | motor sheet, told by the drives' and the boards' owner |
| drive | boards while idle | W | 6.1 | 6.1 | analysis/leg2/drive.json |
| drive | extra force limit of the screw | N | no limit | no limit | none: the next four rows limit it |
| drive | knee drive bears, pushed | N | 7091 | 7091 | order/mistakes-drives.json |
| drive | knee drive lets go for good, pulled | N | 5230 | 5230 | order/mistakes-drives.json |
| drive | knee drive's program pulls at the most | N | 1850 | 1850 | order/mistakes-drives.json |
| drive | ankle drive bears, pushed | N | 2790 | 2790 | order/mistakes-drives.json |
| drive | ankle drive bears, pulled | N | 5500 | 5500 | order/mistakes-drives.json |
| spring | ankle spring, preload | Nm | 23.2 | 23.2 | analysis/leg2/helper-spring.json |
| spring | ankle spring, worst miss against its table | Nm | 0.1641 | 0 | analysis/leg2/helper-spring.json |
| spring | ankle spring takes hold at | rad | 0 | 0 | analysis/leg2/helper-spring.json |
| spring | ankle spring, friction | share | 0.0644 | 0.06338 | analysis/leg2/helper-spring.json |
| brake | brake there | - | 1 | 1 | analysis/leg2/drive.json |
| brake | brake slips at | Nm | 3.316 | 3.316 | order/mistakes-drives.json |
| brake | screw efficiency while it holds | - | 0.9 | 0.9 | analysis/leg2/drivejoints.py, how its owner counts it |
| brake | brake closes within | s | 0.05 | 0.05 | analysis/leg2/braketest.json |
| brake | brake opens within | s | 0.035 | assumed | 12.5 to 21.6 ms in analysis/leg2/brake_switch.json, twice that counted by its owner: 25 to 43; 35 taken, 21 to 56 in teaching |
| brake | a short takes hold after | s | 0.009 | assumed | told by the boards' owner: 256 samples at 30 kHz; for a drive whose windings were open, which is the case here |
| brake | slow enough to lock | rad/s | 0.5236 | assumed | assumed |
| brake | without power the brake waits for the foot | - | 0 | 0 | analysis/leg2/states.json: supply lost, it closes by its springs |
| brake | give of the closed brake | Nm/rad | 35580 | 35580 | analysis/leg2/drivejoints.json, the drive alone, its pieces assumed there; frame taken as rigid; its play of 0.05 deg left out |
| heat | knee copper | J/K | 42.3 | 42.3 | analysis/leg2/drive.json |
| heat | knee can | J/K | 273 | 273 | analysis/leg2/drive.json |
| heat | knee copper to can | K/W | 1.29 | 1.29 | analysis/leg2/drive.json |
| heat | knee can to frame | K/W | 1.04 | 1.04 | analysis/leg2/drive.json |
| heat | ankle copper | J/K | 42.3 | 42.3 | analysis/leg2/drive.json |
| heat | ankle can | J/K | 156 | 156 | analysis/leg2/drive.json |
| heat | ankle copper to can | K/W | 1.29 | 1.29 | analysis/leg2/drive.json |
| heat | ankle can to frame | K/W | 0.5 | 0.5 | analysis/leg2/drive.json |
| heat | frame | J/K | 1142 | 1142 | analysis/leg2/drive.json |
| heat | frame to room | K/W | 0.96 | 0.96 | analysis/leg2/drive.json |
| heat | air | C | 30 | 30 | analysis/leg2/drive.json |
| heat | copper: holds back from | C | 105 | 105 | analysis/leg2/drive.json |
| heat | copper: nothing left at | C | 125 | 125 | analysis/leg2/drive.json |
| heat | frame: holds back from | C | 74 | 74 | analysis/leg2/drive.json |
| heat | frame: nothing left at | C | 77 | 77 | analysis/leg2/drive.json |
| heat | coil that holds the brake open, heats the knee can | W | 3.8 | 3.8 | analysis/leg2/heat.py BRAKE |
| heat | motor friction that heats the copper, the rest the can | share | 0.397 | 0.3966 | analysis/leg2/heat.py watts(), drive.json |
| heat | varnish gone | C | 200 | assumed | assumed; only without the winding sensor |
| sense | the leg hears its sensors after | s | 0.01 | assumed | assumed; it decides every 20 ms on top; varied in teaching; the boards' owner has none, their program does not exist |
| sense | knee drive asleep while standing, wakes in | s | 0 | 0 | not used in walking |
| sense | ankle drive asleep while standing | - | 0 | 0 | not used in walking |
| power | battery at 30 % charge, no load | V | 35.22 | 35.22 | analysis/leg2/drive.py pack(30) |
| power | battery, resistance with wiring | ohm | 0.3118 | 0.3118 | analysis/leg2/drive.py pack(30), cells aged by half |
| power | battery, current limit | A | 35 | 35 | analysis/leg2/drive.py pack(30) |
| hip | hip on the machine's side, strength | share | 0.7 | assumed | assumed 0.70, drawn between 0.55 and 0.85 |
| hip | hip on the machine's side, stiffness | - | 300 | assumed | a person's; as the sound leg: the wearer's own body |
| hip | hip on the machine's side, damping | - | 15 | assumed | a person's; as the sound leg: the wearer's own body |
| hip | hip on the machine's side, strength forward | - | 1.6 | assumed | a person's; as the sound leg: the wearer's own body; lowered by the share above |
| hip | hip on the machine's side, strength back | - | 2.4 | assumed | a person's; as the sound leg: the wearer's own body; lowered by the share above |
| hip | hip on the machine's side, highest speed | - | 14 | assumed | a person's; as the sound leg: the wearer's own body |
| hip | hip on the machine's side, range back | - | -0.6 | assumed | a person's; as the sound leg: the wearer's own body |
| hip | hip on the machine's side, range forward | - | 2.1 | assumed | a person's; as the sound leg: the wearer's own body |
| hip | stump turning in the socket, stiffness | Nm/rad | 0 | assumed | 0 = rigid, the kinder case; judged soft too (check/socket.mjs) |
