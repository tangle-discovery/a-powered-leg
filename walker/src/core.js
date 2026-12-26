// The body, the leg and the ground: one plane, 12 rigid segments, 14 degrees of freedom. Plain JS, no dependencies.
// Written in a narrow style on purpose: train/js2c.mjs turns this very text into C for training, and train/parity.mjs shows both give the same bits.
// Style: persistent numbers live in typed arrays; variables named i j k l n r b (with a digit or not) are whole numbers, all others are doubles; no Math.sin (browsers differ in the last bit).
// x forward, z up, metres, newtons, radians. Every segment has one absolute angle, counter-clockwise positive seen with x to the right:
// legs and arms 0 = hanging straight down, trunk 0 = upright, foot 0 = flat. Thigh forward +, toe up +, trunk leaning FORWARD is negative.
import { GAIT, STAIRS } from './gaitdata.js';
const { sqrt, abs, floor } = Math, toInt = x => x | 0, min = (a, b) => a < b ? a : b, max = (a, b) => a > b ? a : b;

export function createCore() {
//<core>
const NS = 12; const ND = 14; const NJ = 11; const NPT = 17; const NBOX = 4; const NREC = 38; const NHIST = 20;
const NA = 12; const NAD = 4; const NOB = 92; const NOD = 36; const NCR = 72;
const GRAV = 9.81; const DT = 0.001; const SLACKJ = 0.011; const PI = 3.141592653589793; const PIO2 = 1.5707963267948966; const TWOPI = 6.283185307179586;
const PEL = 0; const TOR = 1; const THS = 2; const SHS = 3; const FTS = 4; const THP = 5; const SHP = 6; const FTP = 7; const UAS = 8; const FAS = 9; const UAP = 10; const FAP = 11;
// parameters, set by the host before setup()
const P_LIMB = 0; const P_MASS = 1; const P_HEIGHT = 2; const P_SPEED = 3; const P_STR = 4; const P_RHIP = 5; const P_DELAY = 6; const P_MU = 7; const P_DDELAY = 8; const P_KNEEZ = 9;
const P_SHM = 10; const P_SHC = 11; const P_SHI = 12; const P_FTM = 13; const P_FTCZ = 14; const P_FTCX = 15; const P_FTI = 16; const P_SOCKM = 17; const P_THKEPT = 18;
const P_TPEAK = 20; const P_W0 = 21; const P_ETA = 22; const P_LEAD = 23; const P_JROT = 24; const P_KARM = 25; const P_KPHI = 26; const P_KAX = 27; const P_KAZ = 28; const P_AARM = 29; const P_AAX = 30; const P_AAZ = 31;
const P_KT = 32; const P_RES = 33; const P_IDLE = 34; const P_SPK = 35; const P_SPFREE = 36; const P_BRON = 37; const P_BRSLIP = 38; const P_BRCLOSE = 39;
const P_KCW = 40; const P_KCC = 41; const P_KRWC = 42; const P_KRCA = 43; const P_ACW = 44; const P_ACC = 45; const P_ARWC = 46; const P_ARCA = 47; const P_TAMB = 48; const P_TWARN = 49; const P_TMAX = 50;
const P_KE = 51; const P_DMAXF = 52; const P_DMAXP = 53; const P_KFMAX = 54; const P_KEMIN = 55;
// what a wrongly built leg changes. Right = the values set in index.js (RIGHT); a mistake only ever writes here or in the leg's own numbers above
const M_KTAU = 60; const M_ATAU = 61; const M_KPULL = 62; const M_APULL = 63; const M_KSENS = 64; const M_ASENS = 65; const M_KFRIC = 66; const M_AFRIC = 67; const M_APLAY = 68; const M_KSLIPN = 69; const M_KSCREW = 70; const M_ASLIPN = 71;
const M_LSENS = 72; const M_KPUSH = 73; const M_APUSH = 74; const M_KPLAY = 75; const M_KSPEED = 76; const M_ASPEED = 77; const M_KAMP = 78; const M_AAMP = 79; const M_KTSENS = 80; const M_ATSENS = 81; const P_TBURN = 82; const P_SPT0 = 83; const P_SPK2 = 84; const P_SPFR = 85; const P_AETA = 86; const P_AJROT = 87; const P_MFR = 88; const P_MFRW = 89; const P_CUPERK = 90; const P_FRC = 92; const P_FRR = 93; const M_KLOCK = 94; const M_KSOCK = 95; const P_ASTOP = 96; const P_ASTOPK = 97; const M_BRFROM = 98; const M_BRTO = 99; const M_BRIN = 100; const P_BXK = 101; const P_BXD = 102; const P_BXM = 103; const P_BXMU = 104; const P_BXFIX = 105; const P_FRW = 106; const P_FRM = 107; const P_XLEN = 108; const P_ELC = 109; const P_SLOW = 110; const P_BRLAND = 111; const P_BROPEN = 112; const P_SHORTIN = 113; const P_WAKE = 114; const P_WAKEA = 115; const P_ANKZ = 116; const P_KHARD = 117; const P_HEELX = 118; const P_HEELK = 119; const P_HEELK2 = 120; const P_BALLX = 121; const P_BALLK = 122; const P_HEELD = 123; const M_KHALT = 124; const M_AHALT = 125; const P_HEELZ = 126; const P_BALLZ = 127; const P_TOEX = 128; const P_TOEZ = 129; const P_TOEK = 130; const P_SOCKC = 131; const P_SOCKI = 132; const P_SHCX = 133; const P_BRETA = 134; const P_KSTOP = 135; const P_ADSTOP = 136; const P_BRK = 137; const P_PACKV = 138; const P_PACKR = 139; const P_PACKI = 140; const P_SOFT = 141; const P_SOFTC = 142; const P_HEELT = 143; const P_BALLT = 144; const P_TOET = 145; const P_BXF = 146; const P_BXF2 = 147; const P_BXFS = 148; const P_KSTOP2 = 149; const P_KSTOPA = 150; const P_KSTOPB = 151; const M_KNUT = 152;
const P_BRCOIL = 154; const P_DRAGCU = 155;
const NP = 156;
// scalars of the state
const TIME = 0; const PH = 1; const PHD = 2; const FALL = 3; const TFALL = 4; const DOWN = 5; const VD = 6; const TSTR = 7; const TRIPL = 8; const TRIPAT = 9; const TRIPH = 10; const TTRIP = 11; const PUF = 12; const PUH = 13; const PUT = 14; const NTICK = 15;
const COMX = 16; const COMV = 17; const COMZ = 18; const NHP = 19; const BRKA = 20; const BRKH = 21; const BRKT = 22; const BRKC = 23; const KBROKE = 24; const ABROKE = 25; const KTW = 26; const KTC = 27; const ATW = 28; const ATC = 29; const PEL_W = 30; const ENERGY = 31;
const MOTK = 32; const MOTA = 33; const CAPK = 34; const CAPA = 35; const XM = 36; const VM = 37; const POWER = 38; const TCUT = 39; const TDIST = 40; const TRIPPED = 41; const TRIPSW = 42; const STANCE0 = 43; const STANCE1 = 44; const TOFF0 = 45; const TOFF1 = 46; const SWD0 = 47; const SWD1 = 48;
const LOAD0 = 49; const LOAD1 = 50; const TFX0 = 51; const TFX1 = 52; const STX0 = 53; const STRUN = 54; const STRISE = 55; const STN = 56; const SPRA = 57; const MODE = 58; const SLIPT = 59; const SATT = 60; const PUF0 = 61; const STAGE = 62; const GOALX = 63; const VBUS = 64; const HEATSC = 65; const FMAXK = 66; const FMAXA = 67; const TKNEE = 68; const TANK = 69; const FLOORZ = 70; const TSET = 71; const TERR = 72; const KSLIDE = 73; const AHEAD = 74; const KNOWB0 = 75; const KNOWT0 = 77; const KPB = 79; const APB = 80; const XK = 81; const VK = 82; const KBURN = 83; const ABURN = 84; const HITT0 = 85; const HITS0 = 87; const HITN0 = 89; const FRT = 91; const STD1 = 92; const TDN1 = 93; const SWC0 = 94; const LST = 96; const TLAND = 97; const LOCK = 98; const NUTGO = 99;
const NU = 100;
const p = new Float64Array(NP); const u = new Float64Array(NU);
const q = new Float64Array(ND); const v = new Float64Array(ND); const Q = new Float64Array(ND); const acc = new Float64Array(ND); const W = new Float64Array(196); const S = new Float64Array(NS); const C = new Float64Array(NS);
const m = new Float64Array(NS); const I = new Float64Array(NS); const ca = new Float64Array(NS); const cb = new Float64Array(NS); const att = new Float64Array(NS);
const C1 = new Float64Array(144); const C2 = new Float64Array(144); const SA = new Float64Array(NS); const SN = new Float64Array(NS); const K1 = new Float64Array(144); const MD = new Float64Array(NS);
const PAR = new Int32Array(NS); const ANC = new Int32Array(48); const ANN = new Int32Array(NS); const PL = new Int32Array(68); const PLN = new Int32Array(NPT);
const PA = new Float64Array(204); const PN = new Float64Array(204); const PK = new Float64Array(NPT); const PK2 = new Float64Array(NPT); const PR = new Float64Array(NPT); const THICK = new Float64Array(NPT); const PX = new Float64Array(NPT); const PZ = new Float64Array(NPT); const PVX = new Float64Array(NPT); const PVZ = new Float64Array(NPT); const PFX = new Float64Array(NPT); const PFZ = new Float64Array(NPT); const PAX = new Float64Array(NPT); const PON = new Float64Array(NPT);
const D = new Float64Array(16);          // sizes: 0 thigh, 1 shank, 2 ankle height, 3 heel, 4 ball, 5 toe, 6 lumbar, 7 shoulder, 8 upper arm, 9 forearm, 10 hip height, 11 total mass, 12 knee nut ratio, 13 ankle nut ratio, 14 mass/80
const BX = new Float64Array(NBOX); const BH = new Float64Array(NBOX); const BW = new Float64Array(NBOX); const BL = new Float64Array(NBOX); const BON = new Float64Array(NBOX); const BV = new Float64Array(NBOX); const BF = new Float64Array(NBOX); const BN = new Float64Array(NBOX);
const JP = new Int32Array(NJ); const JC = new Int32Array(NJ); const KP = new Float64Array(NJ); const KD = new Float64Array(NJ); const CP = new Float64Array(NJ); const CN = new Float64Array(NJ); const WM = new Float64Array(NJ); const LO = new Float64Array(NJ); const HI = new Float64Array(NJ); const ASC = new Float64Array(NA);
const TG = new Float64Array(NJ); const FF = new Float64Array(NJ); const LP = new Float64Array(NJ); const TAU = new Float64Array(NJ); const ACT = new Float64Array(NA); const ACTD = new Float64Array(NAD); const TGD = new Float64Array(2);
const AH = new Float64Array(36); const AHD = new Float64Array(12); const HIST = new Float64Array(760); const REC = new Float64Array(NREC); const OB = new Float64Array(NOB); const OD = new Float64Array(NOD); const CR = new Float64Array(NCR);
const GT = new Float64Array(774); const GV = new Float64Array(3); const REF = new Float64Array(246); const CTMP = new Float64Array(NS); const NTMP = new Float64Array(NS); const SC = new Float64Array(2);
const ST = new Float64Array(505);        // stairs up: th kn an pel(=0) ... 101 samples x 5 channels: thigh, knee, ankle, knee moment, ankle moment

function clamp(x, lo, hi) { return x < lo ? lo : x > hi ? hi : x; }
function sm(x) { return x <= 0.0 ? 0.0 : x >= 1.0 ? 1.0 : x * x * (3.0 - 2.0 * x); }
function sgn1(x) { return x / (0.05 + abs(x)); }
function sincos(x) {                      // fdlibm kernels, good to the last bit or two; same in every browser and in C
  const n = toInt(floor(x * 0.6366197723675814 + 0.5)); const y = (x - n * 1.5707963267341256) - n * 6.077100506506192e-11; const z = y * y;
  const s = y + y * z * (-1.66666666666666324348e-01 + z * (8.33333333332248946124e-03 + z * (-1.98412698298579493134e-04 + z * (2.75573137070700676789e-06 + z * (-2.50507602534068634195e-08 + z * 1.58969099521155010221e-10)))));
  const c = 1.0 - 0.5 * z + z * z * (4.16666666666666019037e-02 + z * (-1.38888888888741095749e-03 + z * (2.48015872894767294178e-05 + z * (-2.75573143513906633035e-07 + z * (2.08757232129817482790e-09 + z * -1.13596475577881948265e-11)))));
  const k = n & 3; if (k === 0) { SC[0] = s; SC[1] = c; } else if (k === 1) { SC[0] = c; SC[1] = -s; } else if (k === 2) { SC[0] = -s; SC[1] = -c; } else { SC[0] = -c; SC[1] = s; }
}
function setSeg(i, mm, a, b1x, Ic) { m[i] = mm; ca[i] = a; cb[i] = b1x; I[i] = Ic; }
function chain(i, a, bb) { for (let j = 0; j < NS; j++) { CTMP[j] = 0.0; NTMP[j] = 0.0; } CTMP[i] = a; NTMP[i] = bb; let k = i; while (PAR[k] >= 0) { CTMP[PAR[k]] += att[k]; k = PAR[k]; } }
function setPt(n, i, a, bb, k1k, rad) { chain(i, a, bb); let l = 0; for (let j = 0; j < NS; j++) { PA[n * 12 + j] = CTMP[j]; PN[n * 12 + j] = NTMP[j]; if (CTMP[j] !== 0.0 || NTMP[j] !== 0.0) { PL[n * 4 + l] = j; l = l + 1; } } PLN[n] = l; PK[n] = k1k; PR[n] = rad; }
function setJ(i, j, k, kp, kd, cp, cn, wm, lo, hi) { JP[i] = j; JC[i] = k; KP[i] = kp; KD[i] = kd; CP[i] = cp; CN[i] = cn; WM[i] = wm; LO[i] = lo; HI[i] = hi; }

function setup() {                        // sizes, masses, joints: call after p is filled
  const H = p[P_HEIGHT]; const M = p[P_MASS]; const s = H / 1.8; const aS = p[P_ANKZ] > 0.0 ? p[P_ANKZ] * s : 0.045 * H; const L2 = p[P_KNEEZ] * s - aS; const L1 = 0.245 * H; const heel = 0.035 * H; const ball = 0.082 * H; const tip = 0.115 * H;
  const lum = 0.09 * H; const sho = 0.21 * H; const Lua = 0.186 * H; const Lfa = 0.20 * H; const able = p[P_LIMB] < 0.5 ? 1.0 : 0.0; const ms = M / 80.0;
  D[0] = L1; D[1] = L2; D[2] = aS; D[3] = heel; D[4] = ball; D[5] = tip; D[6] = lum; D[7] = sho; D[8] = Lua; D[9] = Lfa; D[10] = L1 + L2 + aS; D[14] = ms;
  PAR[0] = -1; PAR[1] = 0; PAR[2] = 0; PAR[3] = 2; PAR[4] = 3; PAR[5] = 0; PAR[6] = 5; PAR[7] = 6; PAR[8] = 1; PAR[9] = 8; PAR[10] = 1; PAR[11] = 10;
  const dev = able > 0.5 ? 0.0 : p[P_SHM] + p[P_FTM] + p[P_SOCKM]; const m0 = able > 0.5 ? M : (M - dev) / (1.0 - (0.0465 + 0.0145 + 0.1 * (1.0 - p[P_THKEPT])));
  setSeg(PEL, 0.142 * m0, -0.03 * H, 0.0, 0.142 * m0 * (0.09 * H) * (0.09 * H) * 0.6);
  setSeg(TOR, 0.436 * m0, -0.15 * H, 0.0, 0.436 * m0 * (0.125 * H) * (0.125 * H));
  for (let i = 0; i < 2; i++) { const j = 2 + 3 * i;
    setSeg(j, 0.1 * m0, 0.433 * L1, 0.0, 0.1 * m0 * (0.323 * L1) * (0.323 * L1));
    setSeg(j + 1, 0.0465 * m0, 0.433 * L2, 0.0, 0.0465 * m0 * (0.302 * L2) * (0.302 * L2));
    setSeg(j + 2, 0.0145 * m0, 0.6 * aS, 0.03 * H, 0.0145 * m0 * (0.072 * H) * (0.072 * H)); 
    const k = 8 + 2 * i; setSeg(k, 0.028 * m0, 0.436 * Lua, 0.0, 0.028 * m0 * (0.322 * Lua) * (0.322 * Lua)); setSeg(k + 1, 0.022 * m0, 0.55 * Lfa, 0.0, 0.022 * m0 * (0.35 * Lfa) * (0.35 * Lfa)); }
  if (able < 0.5) { const mr = 0.1 * m0 * p[P_THKEPT]; const mt = mr + p[P_SOCKM]; const xr = 0.40 * L1; const xs = L1 - p[P_SOCKC]; const xt = (mr * xr + p[P_SOCKM] * xs) / mt;      // what is left of the thigh, and the machine's thigh part where it is drawn
    setSeg(THP, mt, xt, 0.0, mr * ((0.30 * L1) * (0.30 * L1) + (xr - xt) * (xr - xt)) + p[P_SOCKI] + p[P_SOCKM] * (xs - xt) * (xs - xt)); setSeg(SHP, p[P_SHM], p[P_SHC] * L2, p[P_SHCX], p[P_SHI]); setSeg(FTP, p[P_FTM], p[P_FTCZ], p[P_FTCX], p[P_FTI]); }
  for (let i = 0; i < NS; i++) att[i] = 0.0;
  att[TOR] = -lum; att[SHS] = L1; att[FTS] = L2; att[SHP] = L1; att[FTP] = L2; att[UAS] = -sho; att[UAP] = -sho; att[FAS] = Lua; att[FAP] = Lua;
  for (let i = 0; i < 144; i++) { C1[i] = 0.0; C2[i] = 0.0; K1[i] = 0.0; } for (let i = 0; i < NS; i++) { SA[i] = 0.0; SN[i] = 0.0; }
  let mtot = 0.0;
  for (let k = 0; k < NS; k++) { chain(k, ca[k], cb[k]); mtot += m[k];
    for (let i = 0; i < NS; i++) { SA[i] += m[k] * CTMP[i]; SN[i] += m[k] * NTMP[i]; for (let j = 0; j < NS; j++) { C1[i * NS + j] += m[k] * (CTMP[i] * CTMP[j] + NTMP[i] * NTMP[j]); C2[i * NS + j] += m[k] * (CTMP[i] * NTMP[j] - NTMP[i] * CTMP[j]); } }
    C1[k * NS + k] += I[k]; }
  D[11] = mtot;
  D[12] = 2.0 * PI * p[P_KARM] / p[P_LEAD]; D[13] = 2.0 * PI * p[P_AARM] / p[P_LEAD];
  for (let j = 0; j < NS; j++) { MD[j] = C1[j * NS + j]; let l = 0; let k = PAR[j]; while (k >= 0) { ANC[j * 4 + l] = k; l = l + 1; k = PAR[k]; } ANN[j] = l; }
  if (able < 0.5) { const JK = p[M_KPLAY] + p[M_KSOCK] + p[P_SOFT] > 0.0 ? (p[P_SOFT] > 0.0 ? 0.0 : SLACKJ) : p[P_JROT] * D[12] * D[12]; const JA = p[M_APLAY] > 0.0 ? SLACKJ : p[P_AJROT] * D[13] * D[13]; MD[THP] += JK; MD[SHP] += JK + JA; MD[FTP] += JA; K1[SHP * NS + THP] = -JK; K1[FTP * NS + SHP] = -JA; }
  // what can touch the ground: heel, ball, toe of each foot, then knees, seat, back, chest, shoulder, head, elbows, hands
  for (let i = 0; i < 2; i++) { const j = 4 + 3 * i; const xl = i === 1 ? p[P_XLEN] : 0.0; setPt(i * 3, j, aS + xl, -heel, 4e4, 0.0); setPt(i * 3 + 1, j, aS + xl, ball, 4e4, 0.0); setPt(i * 3 + 2, j, aS * 0.72 + xl, tip, 1.2e4, 0.0); setPt(6 + i, 2 + 3 * i, L1, 0.02, 2.5e4, 0.05); }
  for (let i = 0; i < NPT; i++) PK2[i] = 0.0;
  if (able < 0.5 && p[P_HEELK] > 0.0) { const hz = aS + p[P_XLEN]; setPt(3, 7, hz - p[P_HEELZ], -p[P_HEELX], p[P_HEELK], 0.0); setPt(4, 7, hz - p[P_BALLZ], p[P_BALLX], p[P_BALLK], 0.0); setPt(5, 7, hz - p[P_TOEZ], p[P_TOEX], p[P_TOEK], 0.0); PK2[3] = p[P_HEELK2]; }      // the machine's own heel, ball and toe, each as high over the floor as the drawn sole is there with the foot flat: heel force = k x + k2 x^2 at the ground
  setPt(8, PEL, 0.0, -0.06, 2.5e4, 0.08); setPt(9, PEL, -lum, 0.03, 2.5e4, 0.09); setPt(10, TOR, -0.12 * H, 0.03, 2.5e4, 0.10); setPt(11, TOR, -sho, 0.0, 2.5e4, 0.08); setPt(12, TOR, -0.335 * H, 0.02, 2e4, 0.09);
  for (let i = 0; i < 2; i++) { setPt(13 + 2 * i, 9 + 2 * i, 0.0, 0.0, 3e4, 0.045); setPt(14 + 2 * i, 9 + 2 * i, Lfa, 0.0, 3e4, 0.035); }
  // clothed flesh round those points, only once a fall is decided, so that the drawn body does not lie in the floor; the counts are over by then
  for (let i = 0; i < NPT; i++) THICK[i] = 0.0; THICK[6] = 0.04; THICK[7] = 0.04; for (let i = 8; i < 12; i++) THICK[i] = 0.05; THICK[12] = 0.03; for (let i = 13; i < 17; i++) THICK[i] = 0.025;
  // joints: angle = child - parent. stiffness and damping are what the muscles give without any reflex; strengths in N m per kg (assumed, near published isometric means), speed at which they fade
  setJ(0, PEL, TOR, 600.0, 30.0, 3.2, 2.0, 12.0, -0.5, 0.35);
  for (let i = 0; i < 2; i++) { const j = 2 + 3 * i; setJ(1 + 3 * i, PEL, j, 300.0, 15.0, 1.6, 2.4, 14.0, -0.6, 2.1); setJ(2 + 3 * i, j, j + 1, 250.0, 8.0, 3.0, 1.5, 18.0, -2.4, 0.0); setJ(3 + 3 * i, j + 1, j + 2, 200.0, 5.0, 0.5, 1.8, 14.0, -0.8, 0.5);
    const k = 8 + 2 * i; setJ(7 + 2 * i, TOR, k, 40.0, 3.0, 0.8, 0.8, 15.0, -1.0, 3.0); setJ(8 + 2 * i, k, k + 1, 25.0, 1.5, 0.7, 0.5, 15.0, 0.0, 2.5); }
  for (let i = 0; i < NJ; i++) { KP[i] *= ms; KD[i] *= ms; }
  ASC[0] = 0.15; for (let i = 0; i < 2; i++) { ASC[1 + 3 * i] = 0.3; ASC[2 + 3 * i] = 0.4; ASC[3 + 3 * i] = 0.25; ASC[7 + 2 * i] = 0.4; ASC[8 + 2 * i] = 0.4; } ASC[11] = 0.4;
  setSpeed(p[P_SPEED]);
}
function setSpeed(x) {                    // measured stride at the same Froude number; the measured people averaged 1.70 m
  const f = sqrt(p[P_HEIGHT] / 1.7); const ve = x / f; const i = ve < 1.25 ? 0 : 1; const w = clamp((ve - GV[i]) / (GV[i + 1] - GV[i]), -0.6, 1.4);
  for (let k = 0; k < 6; k++) for (let j = 0; j < 41; j++) { const a = GT[(i * 6 + k) * 41 + j]; REF[k * 41 + j] = a + w * (GT[((i + 1) * 6 + k) * 41 + j] - a); }
  u[VD] = x; u[TSTR] = (0.886 + 0.4175 * ve) * (p[P_HEIGHT] / 1.7) / max(x, 0.3);
}
function ref(k, x) { let y = (x - floor(x)) * 40.0; let i = toInt(y); if (i > 39) i = 39; const a = REF[k * 41 + i]; return a + (y - i) * (REF[k * 41 + i + 1] - a); }
function stref(k, x) { let y = (x - floor(x)) * 100.0; let i = toInt(y); if (i > 99) i = 99; const a = ST[k * 101 + i]; return a + (y - i) * (ST[k * 101 + i + 1] - a); }
function refAng(i, x) { return u[MODE] === 0.0 ? ref(i, x) : u[MODE] === 1.0 ? stref(i, x) : 0.0; }          // 0 thigh, 1 knee, 2 ankle
function trig() { for (let j = 0; j < NS; j++) { sincos(q[2 + j]); S[j] = SC[0]; C[j] = SC[1]; } }
function com() { let x = 0.0; let xd = 0.0; let z = 0.0; for (let j = 0; j < NS; j++) { x += SA[j] * S[j] + SN[j] * C[j]; z += SN[j] * S[j] - SA[j] * C[j]; xd += (SA[j] * C[j] - SN[j] * S[j]) * v[2 + j]; } u[COMX] = q[0] + x / D[11]; u[COMV] = v[0] + xd / D[11]; u[COMZ] = q[1] + z / D[11]; }
function points() { for (let i = 0; i < NPT; i++) { let x = q[0]; let z = q[1] - PR[i] - (u[FALL] > 0.5 ? THICK[i] * sm((u[TIME] - u[TFALL]) / 0.3) : 0.0); let vx = v[0]; let vz = v[1]; const n = PLN[i]; for (let k = 0; k < n; k++) { const j = PL[i * 4 + k]; const a = PA[i * 12 + j]; const c = PN[i * 12 + j]; const w = v[2 + j]; const ex = a * C[j] - c * S[j]; const ez = a * S[j] + c * C[j]; x += a * S[j] + c * C[j]; z += c * S[j] - a * C[j]; vx += ex * w; vz += ez * w; } PX[i] = x; PZ[i] = z; PVX[i] = vx; PVZ[i] = vz; } }
function groundAt(x) { if (u[STN] < 0.5 || x < u[STX0]) return 0.0; return min(u[STN], floor((x - u[STX0]) / u[STRUN]) + 1.0) * u[STRISE]; }

function begin(ph) {                      // put the person in the middle of a stride, moving. ph: phase of the sound leg, 0 = its heel lands
  const e = 1e-3; const T = u[TSTR]; for (let i = 0; i < ND; i++) { q[i] = 0.0; v[i] = 0.0; } const vv = u[VD]; const tt = u[TSTR]; const md = u[MODE]; const st0 = u[STX0]; const st1 = u[STRUN]; const st2 = u[STRISE]; const st3 = u[STN];
  for (let i = 0; i < NU; i++) u[i] = 0.0; u[VD] = vv; u[TSTR] = tt; u[MODE] = md; u[STX0] = st0; u[STRUN] = st1; u[STRISE] = st2; u[STN] = st3; u[STAGE] = 0.0;
  for (let i = 0; i < 2; i++) { const j = 4 + 3 * i; const x = ph + 0.5 * i; const a = refAng(0, x); const k1n = refAng(1, x); const an = refAng(2, x); const g = 1.0 / (2.0 * e * T);
    const da = (refAng(0, x + e) - refAng(0, x - e)) * g; const dk = (refAng(1, x + e) - refAng(1, x - e)) * g; const dn = (refAng(2, x + e) - refAng(2, x - e)) * g;
    q[j] = a; q[j + 1] = a - k1n; q[j + 2] = a - k1n + an; v[j] = da; v[j + 1] = da - dk; v[j + 2] = da - dk + dn; }
  q[2] = -0.03; q[3] = -0.05; q[10] = 0.75 * q[7] - 0.12; q[11] = q[10] + 0.35; q[12] = 0.75 * q[4] - 0.12; q[13] = q[12] + 0.35;
  trig(); points(); let zm = 9.0; for (let i = 0; i < 6; i++) if (i !== 2 && i !== 5) zm = min(zm, PZ[i] - groundAt(PX[i])); q[1] = -zm - 0.003; v[0] = u[VD];
  u[PH] = ph - floor(ph); u[PHD] = u[PH]; u[TRIPL] = -1.0; u[TTRIP] = -1.0; u[TDIST] = -1.0; u[POWER] = 1.0; u[LST] = 1.0; u[TCUT] = -1.0; u[VBUS] = 1.0; u[FRT] = p[P_TAMB]; u[KTW] = p[P_TAMB]; u[KTC] = p[P_TAMB]; u[ATW] = p[P_TAMB]; u[ATC] = p[P_TAMB]; u[SWD0] = 0.38 * T; u[SWD1] = 0.38 * T;
  for (let i = 0; i < 2; i++) { let x = ph + 0.5 * i; x -= floor(x); u[STANCE0 + i] = x < 0.6 ? 1.0 : 0.0; u[TOFF0 + i] = x < 0.6 ? -1.0 : -(x - 0.62) * T; }
  for (let i = 0; i < NPT; i++) { PON[i] = 0.0; PFX[i] = 0.0; PFZ[i] = 0.0; PAX[i] = 0.0; } for (let i = 0; i < NBOX; i++) BON[i] = 0.0;
  for (let i = 0; i < NA; i++) ACT[i] = 0.0; for (let i = 0; i < NAD; i++) ACTD[i] = 0.0; for (let i = 0; i < 36; i++) AH[i] = 0.0; for (let i = 0; i < 12; i++) AHD[i] = 0.0; for (let i = 0; i < NJ; i++) { TAU[i] = 0.0; }
  settle();
}
function beginStand(ph) {                 // standing still, feet together, about to take a first step or not
  const md = u[MODE]; u[MODE] = 2.0; begin(ph); u[MODE] = md; for (let i = 0; i < ND; i++) v[i] = 0.0; for (let i = 0; i < NS; i++) q[2 + i] = 0.0; q[3] = -0.03; q[11] = 0.3; q[13] = 0.3; q[5] = 0.01; q[8] = 0.01; trig(); points(); let zm = 9.0; for (let i = 0; i < 6; i++) if (i !== 2 && i !== 5) zm = min(zm, PZ[i] - groundAt(PX[i])); q[1] = -zm - 0.004;
  for (let i = 0; i < 2; i++) { u[STANCE0 + i] = 1.0; u[TOFF0 + i] = -1.0; } settle(); for (let i = 0; i < NJ; i++) LP[i] = KP[i] * (q[2 + JC[i]] - q[2 + JP[i]]); }
function setMode(md, stage) {             // hand over to another set of networks: 0 walk, 1 stairs, 2 stand or get up (stage 1: from the floor)
  u[MODE] = md; u[STAGE] = stage; if (md === 1.0) { u[VD] = 2.0 * u[STRUN] / 1.1888; u[TSTR] = 1.1888; } else if (md === 2.0) { u[VD] = 0.0; u[TSTR] = 1.2; } else setSpeed(p[P_SPEED]); if (stage > 0.5) { u[FALL] = 0.0; u[DOWN] = 0.0; } }
function settle() {                       // fill the memory of what was sensed, and let the muscles already be at work
  u[STD1] = 0.75; u[TDN1] = u[TIME]; u[XK] = q[2 + SHP] - q[2 + THP]; u[VK] = v[2 + SHP] - v[2 + THP]; trig(); points(); com(); for (let i = 0; i < NHIST; i++) record(); targets(); for (let i = 0; i < NJ; i++) LP[i] = KP[i] * TG[i] + FF[i]; const n = JP[6]; u[XM] = q[2 + FTP] - q[2 + n]; u[VM] = v[2 + FTP] - v[2 + n]; u[XK] = q[2 + SHP] - q[2 + THP]; u[VK] = v[2 + SHP] - v[2 + THP];
}
function footLoad(i) { return PFZ[3 * i] + PFZ[3 * i + 1] + PFZ[3 * i + 2]; }
function record() {                       // every 10 ms: what nerves and sensors could report
  const n = toInt(u[NHP]) * NREC; for (let i = 0; i < ND; i++) { HIST[n + i] = q[i]; HIST[n + 14 + i] = v[i]; }
  const g = 1.0 / (p[P_MASS] * GRAV); HIST[n + 28] = footLoad(0) * g; HIST[n + 29] = footLoad(1) * g; HIST[n + 30] = u[TFX0] * g; HIST[n + 31] = u[TFX1] * g; HIST[n + 32] = u[COMX]; HIST[n + 33] = u[COMV]; HIST[n + 34] = u[COMZ]; HIST[n + 35] = u[FLOORZ]; if (p[M_KSOCK] + p[P_SOFT] > 0.0) { HIST[n + 36] = -u[XK]; HIST[n + 37] = -u[VK]; } else { HIST[n + 36] = q[2 + THP] - q[2 + SHP]; HIST[n + 37] = v[2 + THP] - v[2 + SHP]; }
  u[NHP] = (toInt(u[NHP]) + 1) % NHIST; }
function recall(d) {                      // REC = what it was d seconds ago
  const x = d * 100.0; const i = toInt(x); const w = x - i; const n = toInt(u[NHP]); const j = ((n - 1 - i + 2 * NHIST) % NHIST) * NREC; const k = ((n - 2 - i + 2 * NHIST) % NHIST) * NREC; for (let l = 0; l < NREC; l++) REC[l] = HIST[j + l] + w * (HIST[k + l] - HIST[j + l]); }
function feel(n) {                        // 40 numbers of the body's own state from REC into CR[n..]: also the first part of what the person's network hears
  const zf = REC[35]; const vr = u[VD]; const H0 = D[10]; CR[n] = 3.0 * REC[2 + TOR]; CR[n + 1] = REC[16 + TOR] * 0.4; CR[n + 2] = 3.0 * REC[2]; CR[n + 3] = REC[16] * 0.4; CR[n + 4] = 8.0 * ((REC[1] - zf) / H0 - 0.96); CR[n + 5] = REC[15]; CR[n + 6] = 2.0 * (REC[33] - vr); CR[n + 7] = 2.0 * (vr - 1.0);
  for (let i = 0; i < 2; i++) { const j = 4 + 3 * i; const k = n + 8 + 12 * i; const th = REC[j]; const sh = REC[j + 1]; const ft = REC[j + 2]; const vt = REC[14 + j]; const vs = REC[15 + j]; const vf = REC[16 + j];
    CR[k] = 2.0 * th; CR[k + 1] = 1.5 * (th - sh) - 0.6; CR[k + 2] = 2.5 * (ft - sh); CR[k + 3] = vt * 0.25; CR[k + 4] = (vt - vs) * 0.15; CR[k + 5] = (vf - vs) * 0.2; CR[k + 6] = 1.5 * REC[28 + i] - 0.6; CR[k + 7] = clamp(3.0 * REC[30 + i], -2.0, 2.0);
    sincos(th); const s1 = SC[0]; const c1 = SC[1]; sincos(sh); const s2 = SC[0]; const c2 = SC[1]; const ax = REC[0] + D[0] * s1 + D[1] * s2; const az = REC[1] - D[0] * c1 - D[1] * c2;
    CR[k + 8] = 3.0 * (ax - REC[32]); CR[k + 9] = 6.0 * (az - zf - D[2]); CR[k + 10] = 2.0 * ft; CR[k + 11] = 3.0 * (ax - REC[32] - 0.32 * REC[33]); }
  for (let i = 0; i < 4; i++) { CR[n + 32 + i] = REC[10 + i]; CR[n + 36 + i] = 0.15 * REC[24 + i]; } }
function look() {                         // eyes: how far the next riser is from the hips, in treads, and how many of the next two steps are still to climb
  if (u[STN] < 0.5) { u[TERR] = 0.0; u[AHEAD] = 0.0; return; } const y = (q[0] - u[STX0]) / u[STRUN]; const f = floor(y); if (y >= u[STN] - 1.0) { u[TERR] = 0.0; u[AHEAD] = 0.0; } else { u[TERR] = min(4.0, max(f, -1.0) + 1.0 - y); u[AHEAD] = 0.5 * min(2.0, u[STN] - 1.0 - max(f, -1.0)); } }
function struck(i, d, x) {                // once a foot has struck something, its owner remembers where the thing stands: 0 = nothing known, else larger the further ahead it is
  if (u[KNOWB0 + i] < 0.5 || u[TIME] - u[KNOWT0 + i] < d) return 0.0; return 1.5 + 2.0 * clamp(BX[toInt(u[KNOWB0 + i]) - 1] - x, -0.5, 0.5); }
// The leg hears only itself: its shank's tilt, its two joints, its load cell, its own clock, how long its last stance was, when its load cell felt the toe hit, and what was set at the fitting (weight, height).
// With play in the socket the knee sensor reads the leg's own knee (its side of the gap), not the angle between thigh and shank.
function hear() {                         // OB: what the person knows, a reflex delay late. OD: what the leg's own sensors know. CR: the truth now (only for training)
  look(); recall(p[P_DELAY]); feel(0); for (let i = 0; i < 40; i++) OB[i] = CR[i];
  sincos(TWOPI * u[PH]); OB[40] = SC[0]; OB[41] = SC[1]; for (let i = 0; i < 36; i++) OB[42 + i] = 0.5 * AH[i];
  OB[78] = (p[P_MASS] - 80.0) * 0.05; OB[79] = (p[P_HEIGHT] - 1.75) * 8.0; OB[80] = (p[P_STR] - 1.0) * 5.0; OB[81] = p[P_LIMB] > 0.5 ? (u[POWER] < 0.5 ? 2.0 : (u[LST] > 2.5 ? 1.0 : 0.0)) : (p[P_DELAY] - 0.095) * 40.0;      // on the leg: its light and buzz
  OB[82] = u[MODE] === 0.0 ? struck(0, p[P_DELAY] + 0.02, 0.333333 * CR[16] + REC[32]) : u[TERR]; OB[83] = u[MODE] === 0.0 ? struck(1, p[P_DELAY] + 0.02, 0.333333 * CR[28] + REC[32]) : u[AHEAD];
  for (let i = 0; i < 2; i++) { const n = 84 + 4 * i; const t = u[TIME] - u[HITT0 + i] - p[P_DELAY]; const on = u[HITN0 + i] > 0.5 && t > 0.0 && t < 2.5 ? 1.0 : 0.0; OB[n] = on; OB[n + 1] = on * (1.0 - min(1.0, t * 2.5)); OB[n + 2] = on * (1.0 - min(1.0, t)); OB[n + 3] = on * clamp(6.0 * (u[HITS0 + i] - 0.42), -2.0, 2.0); }      // struck: that it happened, how long ago, and how far the swing had come
  if (p[P_LIMB] > 0.5) { for (let k = 0; k < 2; k++) { recall(p[P_DDELAY] + 0.04 * k); const n = 8 * k; const sh = REC[2 + SHP]; const vs = REC[16 + SHP]; const s1 = p[M_LSENS]; OD[n] = 2.0 * sh; OD[n + 1] = vs * 0.25; OD[n + 2] = 1.5 * (REC[36] + p[M_KSENS]) - 0.6; OD[n + 3] = REC[37] * 0.15; OD[n + 4] = 2.5 * (REC[2 + FTP] - sh + p[M_ASENS]); OD[n + 5] = (REC[16 + FTP] - vs) * 0.2; OD[n + 6] = 1.5 * REC[29] * s1 - 0.6; OD[n + 7] = clamp(3.0 * REC[31] * s1, -2.0, 2.0); }
    sincos(TWOPI * u[PHD]); OD[16] = SC[0]; OD[17] = SC[1]; for (let i = 0; i < 12; i++) OD[18 + i] = 0.5 * AHD[i]; OD[30] = 4.0 * (u[STD1] - 0.75); OD[31] = OB[78]; OD[32] = OB[79]; { const t = u[TIME] - u[HITT0 + 1] - p[P_DDELAY]; OD[33] = u[HITN0 + 1] > 0.5 && t > 0.0 && t < 1.5 && p[M_LSENS] > 0.0 ? 1.5 - t : 0.0; } OD[34] = u[STAGE]; OD[35] = u[POWER] > 0.5 ? (u[LST] > 2.5 ? 0.5 : 1.0) : 0.0; }
  recall(0.0); feel(0); CR[40] = OB[40]; CR[41] = OB[41]; for (let i = 0; i < 12; i++) CR[42 + i] = 0.5 * AH[i];
  CR[54] = OB[78]; CR[55] = OB[79]; CR[56] = OB[80]; CR[57] = OB[81]; CR[58] = p[P_LIMB]; sincos(TWOPI * u[PHD]); CR[59] = SC[0]; CR[60] = SC[1]; CR[61] = u[PUT] > u[TIME] ? u[PUF] * 0.005 : 0.0; CR[62] = 0.0; CR[63] = 0.0; CR[64] = 0.0; CR[65] = 0.0;
  for (let i = 0; i < NBOX; i++) if (BON[i] > 0.5) { const j = BL[i] === 1.0 ? 1 : 0; const dx = BX[i] - PX[3 * j + 2]; if (dx > -0.35 && dx < 0.3) { CR[62 + 2 * j] = 1.0 + 3.0 * dx; CR[63 + 2 * j] = 8.0 * (BH[i] - PZ[3 * j + 2]); } }
  CR[66] = (p[P_MU] - 0.6) * 5.0; CR[67] = p[P_RHIP]; CR[68] = u[TTRIP] >= 0.0 ? min(1.0, u[TIME] - u[TTRIP]) : 1.0; CR[69] = u[TERR]; CR[70] = u[AHEAD]; CR[71] = 0.0; }
function act() {                          // take ACT and ACTD (just decided) into use for the next 20 ms
  for (let i = 0; i < NA; i++) ACT[i] = clamp(ACT[i], -5.0, 5.0); for (let i = 0; i < NAD; i++) ACTD[i] = clamp(ACTD[i], -5.0, 5.0);
  for (let i = 35; i >= 12; i--) AH[i] = AH[i - 12]; for (let i = 0; i < 12; i++) AH[i] = ACT[i]; for (let i = 11; i >= 4; i--) AHD[i] = AHD[i - 4]; for (let i = 0; i < 4; i++) AHD[i] = ACTD[i]; }
function targets() {                      // measured walking plus what the networks add
  const wide = 1.0 + u[STAGE];              // getting up from the floor needs the whole range of the joints
  const T = u[TSTR]; const M = p[P_MASS]; const lag = 0.04 / T; TG[0] = -0.02 + wide * ASC[0] * ACT[0]; FF[0] = 0.0;
  for (let i = 0; i < 2; i++) { const x = u[PH] + 0.5 * i + lag; const j = 1 + 3 * i; const th = refAng(0, x); const k1n = refAng(1, x); const an = refAng(2, x);
    TG[j] = th + 0.03 + wide * ASC[j] * ACT[j]; TG[j + 1] = -k1n + wide * ASC[j + 1] * ACT[j + 1]; TG[j + 2] = an + wide * ASC[j + 2] * ACT[j + 2];
    if (u[MODE] === 0.0) { FF[j] = -ref(3, x) * M; FF[j + 1] = ref(4, x) * M; FF[j + 2] = -ref(5, x) * M; } else if (u[MODE] === 1.0) { FF[j] = 0.0; FF[j + 1] = stref(3, x) * M; FF[j + 2] = -stref(4, x) * M; } else { FF[j] = 0.0; FF[j + 1] = 0.0; FF[j + 2] = 0.0; }
    const y = u[MODE] === 2.0 ? 0.0 : refAng(0, u[PH] + 0.5 * (1 - i)); const k = 7 + 2 * i; TG[k] = 0.75 * y - 0.08 + wide * ASC[k] * ACT[k]; TG[k + 1] = 0.35 + 0.3 * max(0.0, y) + wide * ASC[k + 1] * ACT[k + 1]; FF[k] = 0.0; FF[k + 1] = 0.0; }
  if (p[P_LIMB] > 0.5) { const x = u[PHD] + 0.5 + 0.005 / T; TG[5] = -refAng(1, x) + wide * 0.4 * ACTD[0]; TG[6] = refAng(2, x) + 0.25 * ACTD[1]; if (u[MODE] === 0.0) { FF[5] = ref(4, x) * M; FF[6] = -ref(5, x) * M; } else if (u[MODE] === 1.0) { FF[5] = stref(3, x) * M; FF[6] = -stref(4, x) * M; } } }
function brace() {                        // a certain fall: arms reach, hips and knees only soften the landing, then the body goes slack
  const s = u[TIME] - u[TFALL]; const z = 1.0 - 0.94 * sm((s - 0.6) / 0.7); const fw = q[3] < 0.1 ? 1.0 : 0.0; const slack = sm((s - 1.2) / 0.8);
  TG[0] = -0.15; for (let i = 0; i < 2; i++) { const j = 1 + 3 * i; TG[j] = 0.7 * (1.0 - slack) + 0.05 * slack; TG[j + 1] = -0.7 * (1.0 - slack) - 0.08 * slack; TG[j + 2] = -0.1; const k = 7 + 2 * i; TG[k] = fw > 0.5 ? 1.5 : -0.7; TG[k + 1] = 0.35; }
  for (let i = 0; i < NJ; i++) { const a = q[2 + JC[i]] - q[2 + JP[i]]; const w = v[2 + JC[i]] - v[2 + JP[i]]; const kk = i === 0 ? 0.5 : i < 7 ? 0.25 * z + 0.05 * slack : 0.6 * z; TAU[i] = kk * KP[i] * (TG[i] - a) - 0.5 * KD[i] * w; } }
function armOf(ra, a0, ax, az, th) { sincos(a0 + th); const x = ra * SC[1]; const z = ra * SC[0]; return max(0.012, abs((x * (z - az) - z * (x - ax)) / sqrt((x - ax) * (x - ax) + (z - az) * (z - az)))); }
// What the voltage leaves for torque at this speed: winding resistance, its inductance and the magnets' own voltage against the battery's. No field weakening. cap: the current's limit. All at the joint, w0 = speed without load.
// torque of a motor whose three leads are joined, against its turning; copper taken as cold
function shorted(w) { return 1.5 * p[P_KE] * p[P_KE] / p[P_RES] * w / (1.0 + w * w * p[P_ELC]); }
// The motor's numbers at this copper temperature, as the sums have them (analysis/leg2/motor.py): copper resists more, magnets give less, and near the peak the iron carries a fifth less than in proportion.
function motorCap(w, cap, w0, tau, rat, eff, hot) { if (tau * w <= 0.0) return cap; const wm = abs(w) * rat; const wn = w0 * rat; const weak = 1.0 - p[P_CUPERK] * max(0.0, hot - 20.0); const ohm = p[P_RES] * (1.0 + 0.00393 * (hot - 20.0)); const back = p[P_KE] * weak * wm; const have = p[P_KE] * wn; if (back >= have) return 0.0; const e = 1.0 + p[P_ELC] * wm * wm; const amps = (sqrt(back * back + e * (have * have - back * back)) - back) / (ohm * e); const a = amps * 0.8 * p[P_KT] / p[P_TPEAK]; if (a >= 1.0) return cap; return min(cap, amps * p[P_KT] * weak * (1.0 - 0.2 * a * sqrt(a) * sqrt(sqrt(a))) * rat * eff); }
function ampsOf(tm, hot) { const weak = 1.0 - p[P_CUPERK] * max(0.0, hot - 20.0); const x = tm / (p[P_TPEAK] * weak); const x2 = x * x; return tm / (p[P_KT] * weak) * (1.0 + 0.19 * x2 + 0.06 * x2 * x2 * x2 * x2); }      // the other way round: current for a torque; within 0.4 % of the sums' curve up to the peak
function slack(x, w, xm, vm, play, jm) {     // torque that crosses a joint with free play: motor side xm, body side x. Taken at the end of the step (implicit): the motor's side here, the body's side as SLACKJ in the joint's inertia (solve). Stepped forward from its beginning it broke the sum as soon as the two stayed in contact
  const gap = xm - x; const pen = gap > play ? gap - play : gap < -play ? gap + play : 0.0; if (pen === 0.0) return 0.0; const vr = vm - w; const t = (3000.0 * (pen + DT * vr) + 8.0 * vr) / (1.0 + SLACKJ / jm); return pen > 0.0 ? max(0.0, t) : min(0.0, t); }
function derate(t) { return (1.0 - p[P_CUPERK] * (t - 20.0)) * clamp((p[P_TMAX] - t) / (p[P_TMAX] - p[P_TWARN]), 0.0, 1.0); }      // warm magnets pull less; from TWARN the drive holds back on purpose, spring and brake stay
// the ankle's helper spring stands beside the motor and is pressed together before it is touched (preload P_SPT0)
// the machine's knee past straight: rubber from KSTOPA on, the steel screw from KSTOPB on
function straight(x, w) { if (x <= p[P_KSTOPA]) return 0.0; const y = max(0.0, x - p[P_KSTOPB]); return p[P_KSTOP] * (x - p[P_KSTOPA] - y) + p[P_KSTOP2] * y + (y > 0.0 ? 40.0 : 15.0) * max(0.0, w); }
function device() {                       // the powered knee and ankle: TAU[5], TAU[6]
  const T = u[TIME]; const kn = -(q[2 + SHP] - q[2 + THP]); const kw = -(v[2 + SHP] - v[2 + THP]); const an = q[2 + FTP] - q[2 + SHP]; const aw = v[2 + FTP] - v[2 + SHP]; const lead = p[P_LEAD]; const ms = D[14];
  const ak = armOf(p[P_KARM], p[P_KPHI], p[P_KAX], p[P_KAZ], max(0.0, kn)); const aa = armOf(p[P_AARM], PI, p[P_AAX], p[P_AAZ], an); const rk = 2.0 * PI * ak / lead; const ra = 2.0 * PI * aa / lead; // rad of motor per rad of joint
  const sd = an - p[P_SPFREE]; const sprung = p[P_SPK] > 0.0 && sd > 0.0 ? (p[P_SPT0] * min(1.0, sd / 0.0087) + p[P_SPK] * sd - p[P_SPK2] * sd * sd) * (1.0 + p[P_SPFR] * sgn1(aw)) : 0.0; u[SPRA] = sprung; let tk = 0.0; let ta = 0.0;
  const play = p[M_APLAY]; const am = play > 0.0 ? u[XM] : an; const amw = play > 0.0 ? u[VM] : aw; const pk = p[M_KPLAY] + p[M_KSOCK]; const soft = p[P_SOFT]; const kn1 = pk + soft > 0.0 ? -u[XK] : kn; const kw1 = pk + soft > 0.0 ? -u[VK] : kw;
  const down = u[STANCE1] > 0.5 ? 1.0 : 0.0; if (down < 0.5) { u[TLAND] = T; u[LOCK] = 0.0; }
  // to save the battery the drives may sleep while he stands: knee brake shut, no knee torque, until P_WAKE s after a disturbance; P_WAKEA 1: the ankle sleeps too
  const asleep = p[P_WAKE] > 0.0 && u[MODE] === 2.0 && u[STAGE] < 0.5 && (u[TDIST] < 0.0 || T - u[TDIST] < p[P_WAKE]) ? 1.0 : 0.0;
  if (u[POWER] > 0.5 && u[LST] < 2.5) {
    const g = 1.0 / 6.0; LP[5] += g * (KP[5] * TG[5] + FF[5] - LP[5]); LP[6] += g * (KP[6] * TG[6] + FF[6] - LP[6]);
    let wk = LP[5] - KP[5] * (-(kn1 + p[M_KSENS])) + KD[5] * kw1; let wa = LP[6] - KP[6] * (am + p[M_ASENS]) - KD[6] * amw;      // wished torques: knee straightening +, toe up +
    const fk = p[P_DMAXF]; if (abs(wk) > fk * ak) wk = fk * ak * (wk > 0.0 ? 1.0 : -1.0); if (abs(wa) > fk * aa) wa = fk * aa * (wa > 0.0 ? 1.0 : -1.0);
    const fp = p[P_DMAXP]; if (wk < -fp * ak) wk = -fp * ak;      // the knee drive's program pulls no harder than this along its screw (its small ball bearing); pushing stays free
    const ek = wk * -kw1 > 0.0 ? p[P_ETA] : 1.0 / p[P_ETA]; const ea = wa * amw > 0.0 ? p[P_AETA] : 1.0 / p[P_AETA];      // screw losses take from the push and help the hold
    const c1 = p[P_TPEAK] * ek * (p[M_KTSENS] > 0.5 ? derate(u[KTW]) : 1.0) * (1.0 - u[KBURN]); const c2 = p[P_TPEAK] * ea * (p[M_ATSENS] > 0.5 ? derate(u[ATW]) : 1.0) * (p[P_FRM] > p[P_FRW] ? clamp((p[P_FRM] - u[FRT]) / (p[P_FRM] - p[P_FRW]), 0.0, 1.0) : 1.0) * (1.0 - u[ABURN]);
    u[CAPK] = motorCap(-kw1, c1 * rk, p[P_W0] * p[M_KSPEED] * u[VBUS] / rk, wk, rk, ek, u[KTW]); u[CAPA] = motorCap(amw, c2 * ra, p[P_W0] * p[M_ASPEED] * u[VBUS] / ra, wa, ra, ea, u[ATW]); if (abs(wk) > u[CAPK]) u[SATT] += DT; tk = clamp(wk, -u[CAPK], u[CAPK]); ta = clamp(wa, -u[CAPA], u[CAPA]); if (asleep > 0.5) { tk = 0.0; if (p[P_WAKEA] > 0.5) ta = 0.0; }
    if (p[M_KHALT] > 0.5) { const wq = kw1 * rk; tk = shorted(wq) * rk; } if (p[M_AHALT] > 0.5) { const wq = -amw * ra; ta = shorted(wq) * ra; }      // the orders to this drive have stopped: its leads are joined, the motor only brakes (the 10 ms until then are left out)
     u[MOTK] = tk; u[MOTA] = ta; tk *= p[M_KTAU]; ta *= p[M_ATAU];      // the share of the wished torque that a wrongly set motor really makes (-1: the wrong way)
    // a rotor held to the screw only by friction slips above that torque
    if (abs(tk) > p[M_KSLIPN] * rk) { tk = p[M_KSLIPN] * rk * (tk > 0.0 ? 1.0 : -1.0); u[KSLIDE] += DT; } if (abs(ta) > p[M_ASLIPN] * ra) { ta = p[M_ASLIPN] * ra * (ta > 0.0 ? 1.0 : -1.0); u[KSLIDE] += DT; }
  } else {      // passive (LST 3): knee windings shorted while the foot is on the ground, P_SHORTIN after it lands, open in swing, ankle idle. No power (dropped): all windings open. The brake is below
    const wmk = kw1 * rk; if (u[POWER] > 0.5 && down > 0.5 && T - u[TLAND] >= p[P_SHORTIN]) { tk = 1.5 * p[P_KE] * p[P_KE] / p[P_RES] * wmk / (1.0 + wmk * wmk * p[P_ELC]) * rk * abs(p[M_KTAU]); if (abs(kw) < p[P_SLOW]) u[LOCK] = 1.0; }
    u[MOTK] = tk; u[MOTA] = 0.0; u[CAPK] = 0.0; u[CAPA] = 0.0; LP[5] = 0.0; LP[6] = 0.0; }
  // brake on the knee motor shaft behind a one-way clutch: stops bending, never straightening; slips above its torque
  const want = p[P_BRON] > 0.5 && (u[POWER] > 0.5 ? (u[LST] < 2.5 ? ACTD[3] > 1.0 || asleep > 0.5 || p[M_KHALT] > 0.5 : u[LOCK] > 0.5) : p[P_BRLAND] < 0.5 || down > 0.5 || u[BRKC] > 0.0) ? 1.0 : 0.0; if (p[M_KLOCK] > 0.5) u[BRKC] = 1.0; else u[BRKC] = clamp(u[BRKC] + (want > 0.5 ? DT / p[P_BRCLOSE] : -DT / p[P_BROPEN]), 0.0, 1.0); let bt = 0.0;
  if (u[BRKC] >= 1.0) { if (u[BRKH] < 0.5) { u[BRKH] = 1.0; u[BRKA] = kn1; } if (kn1 < u[BRKA]) u[BRKA] = kn1; const slip = p[M_BRTO] > p[M_BRFROM] && kn1 >= p[M_BRFROM] && kn1 <= p[M_BRTO] ? p[M_BRIN] : p[P_BRSLIP]; const lim = slip / p[P_BRETA] * rk; bt = p[P_BRK] * (kn1 - u[BRKA]) + 40.0 * max(0.0, kw1); if (bt > lim) { bt = lim; u[BRKA] = kn1 - lim / p[P_BRK]; } if (kn1 <= u[BRKA]) bt = 0.0; } else u[BRKH] = 0.0;
  // motor and brake held on the screw by the friction of one nut (M_KNUT, a mistake): asked for more, by either, it lets go; from then on the motor turns nothing and the brake holds no more than that friction
  if (p[M_KNUT] > 0.0) { if (abs(tk) / rk > p[M_KNUT] || bt * p[P_BRETA] / rk >= 0.999 * p[M_KNUT]) u[NUTGO] = 1.0; if (u[NUTGO] > 0.5) { tk = 0.0; u[MOTK] = 0.0; } bt = min(bt, p[M_KNUT] / p[P_BRETA] * rk); }
  u[BRKT] = bt; tk += bt;
  // the line from screw to frame carries only so much, pushed (the knee folding, the toe pressed up) and pulled; what lets go carries nothing more in that direction, for good. Motor and brake count here; friction and the rotor's own jerks do not (check/pull.mjs counts them)
  const Fk = abs(tk) / ak; const Fa = abs(ta) / aa; if (Fk > u[FMAXK]) u[FMAXK] = Fk; if (Fa > u[FMAXA]) u[FMAXA] = Fa;
  if (tk > 0.0) { if (Fk > p[M_KPUSH]) u[KBROKE] = 1.0; if (u[KBROKE] > 0.5) tk = 0.0; } else { if (Fk > p[M_KPULL]) u[KPB] = 1.0; if (u[KPB] > 0.5) tk = 0.0; }
  if (ta > 0.0) { if (Fa > p[M_APUSH]) u[ABROKE] = 1.0; if (u[ABROKE] > 0.5) ta = 0.0; } else { if (Fa > p[M_APULL]) u[APB] = 1.0; if (u[APB] > 0.5) ta = 0.0; }
  { const wm = kw1 * rk; tk += (p[P_MFR] * sgn1(wm) + p[P_MFRW] * wm) * rk; } { const wm = amw * ra; ta -= (p[P_MFR] * sgn1(wm) + p[P_MFRW] * wm) * ra; }
  if (p[M_KFRIC] > 0.0) tk += p[M_KFRIC] * sgn1(kw); if (p[M_AFRIC] > 0.0) ta -= p[M_AFRIC] * sgn1(amw);
  if (play > 0.0) { const jm = p[P_AJROT] * ra * ra; const tc = slack(an, aw, u[XM], u[VM], play, jm); u[VM] += DT * (ta - tc) / jm; u[XM] += DT * u[VM]; ta = tc; }
  // the stump turns in its socket (P_SOFT Nm/rad, taken in line with the knee): the knee's own stops then hold the machine's side, not the thigh bone
  if (soft > 0.0) { const xk = u[XK]; if (xk > 0.0) tk -= straight(xk, u[VK]); if (xk < -p[P_KFMAX]) tk -= (xk < -p[P_KHARD] ? 20000.0 : 2000.0) * (xk + p[P_KFMAX]) + 16.0 * min(0.0, u[VK]);
    const gap = xk + kn; const x = gap > pk ? gap - pk : gap < -pk ? gap + pk : 0.0; const tc = soft * x + p[P_SOFTC] * (u[VK] + kw); u[VK] += DT * (tk - tc) / (p[P_JROT] * rk * rk); u[XK] += DT * u[VK]; tk = tc; }
  else if (pk > 0.0) { const jm = p[P_JROT] * rk * rk; const tc = slack(-kn, -kw, u[XK], u[VK], pk, jm); u[VK] += DT * (tk - tc) / jm; u[XK] += DT * u[VK]; tk = tc; }
  ta -= sprung; TAU[5] = tk; TAU[6] = ta;
  // battery and copper: heat goes winding -> can -> the frame both drives share -> room
  const ek2 = u[MOTK] * -kw1 > 0.0 ? p[P_ETA] : 1.0 / p[P_ETA]; const ea2 = u[MOTA] * amw > 0.0 ? p[P_AETA] : 1.0 / p[P_AETA];
  const ik = ampsOf(u[MOTK] / (rk * ek2), u[KTW]) * p[M_KAMP]; const ia = ampsOf(u[MOTA] / (ra * ea2), u[ATW]) * p[M_AAMP]; const lk = 1.5 * p[P_RES] * ik * ik * (1.0 + 0.00393 * (u[KTW] - 20.0)); const la = 1.5 * p[P_RES] * ia * ia * (1.0 + 0.00393 * (u[ATW] - 20.0));
  // what rubs heats too: the screws' loss and the bearings go into the cans, of the motors' own drag P_DRAGCU into the copper; the coil that holds the brake open warms the knee's can. The battery pays for the screws' loss and the coil (the drag is already in the torque above)
  const wmk = abs(kw1 * rk); const wma = abs(amw * ra); const dragk = (p[P_MFR] + p[P_MFRW] * wmk) * wmk; const draga = (p[P_MFR] + p[P_MFRW] * wma) * wma; const lossk = u[MOTK] * -kw1 * (1.0 / ek2 - 1.0); const lossa = u[MOTA] * amw * (1.0 / ea2 - 1.0); const coil = p[P_BRON] > 0.5 && u[POWER] > 0.5 && u[BRKC] < 0.5 ? p[P_BRCOIL] : 0.0;
  const f1 = (u[KTW] - u[KTC]) / p[P_KRWC]; const f2 = (u[ATW] - u[ATC]) / p[P_ARWC]; const g1 = (u[KTC] - u[FRT]) / p[P_KRCA]; const g2 = (u[ATC] - u[FRT]) / p[P_ARCA];
  u[KTW] += DT * (lk + p[P_DRAGCU] * dragk - f1) / p[P_KCW]; u[KTC] += DT * (f1 + (1.0 - p[P_DRAGCU]) * dragk + lossk + coil - g1) / p[P_KCC]; u[ATW] += DT * (la + p[P_DRAGCU] * draga - f2) / p[P_ACW]; u[ATC] += DT * (f2 + (1.0 - p[P_DRAGCU]) * draga + lossa - g2) / p[P_ACC]; u[FRT] += DT * (g1 + g2 - (u[FRT] - p[P_TAMB]) / p[P_FRR]) / p[P_FRC];
  if (u[KTW] > p[P_TBURN]) u[KBURN] = 1.0; if (u[ATW] > p[P_TBURN]) u[ABURN] = 1.0;      // varnish gone, winding shorted: no more torque
  u[PEL_W] = u[POWER] * (u[MOTK] * -kw + u[MOTA] * amw + lossk + lossa + lk + la + coil + p[P_IDLE]); u[ENERGY] += DT * u[PEL_W];
  // the pack's voltage sinks with the power drawn (one step late, smoothed over 2 ms by the boards' capacitors, assumed); never lower than at the pack's current limit
  if (p[P_PACKV] > 0.0) { const v0 = p[P_PACKV]; const rp = p[P_PACKR]; const vb = max(0.5 * (v0 + sqrt(max(0.0, v0 * v0 - 4.0 * rp * u[PEL_W]))), v0 - rp * p[P_PACKI]); u[VBUS] += 0.5 * (vb / v0 - u[VBUS]); } }
function muscles() {                      // called every millisecond
  const M = p[P_MASS]; const g = DT / 0.04; const dev = p[P_LIMB] > 0.5 ? 1.0 : 0.0; if (u[FALL] > 0.5) brace(); else targets();
  for (let i = 0; i < NJ; i++) { if (dev > 0.5 && (i === 5 || i === 6)) continue;
    const a = q[2 + JC[i]] - q[2 + JP[i]]; const w = v[2 + JC[i]] - v[2 + JP[i]]; let t = TAU[i]; if (u[FALL] < 0.5) { LP[i] += g * (KP[i] * TG[i] + FF[i] - LP[i]); t = LP[i] - KP[i] * a - KD[i] * w; }
    let cap = (t > 0.0 ? CP[i] : CN[i]) * M * p[P_STR]; if (i === 4 && dev > 0.5) cap *= p[P_RHIP]; if (t * w > 0.0) { const x = abs(w) / WM[i]; cap *= clamp((1.0 - x) / (1.0 + 2.0 * x), 0.0, 1.0); } else cap *= 1.0 + 0.3 * min(1.0, abs(w) * 0.5); TAU[i] = clamp(t, -cap, cap); }
  if (dev > 0.5) device();
  for (let i = 0; i < NJ; i++) { const a = q[2 + JC[i]] - q[2 + JP[i]]; const w = v[2 + JC[i]] - v[2 + JP[i]]; let lo = LO[i]; let hi = HI[i]; let ks = i > 6 ? (u[FALL] > 0.5 ? 3000.0 : 200.0) : 2000.0; if (u[FALL] > 0.5 && (i === 8 || i === 10)) hi = 2.35; if (dev > 0.5 && i === 6) { lo = -0.349; hi = p[P_ASTOP]; ks = a > 0.0 ? p[P_ASTOPK] : p[P_ADSTOP]; } if (dev > 0.5 && i === 5) { lo = a < -p[P_KHARD] ? -p[P_KHARD] + 0.1 * (p[P_KHARD] - p[P_KFMAX]) : -p[P_KFMAX]; ks = a < -p[P_KHARD] ? 20000.0 : 2000.0; if (p[P_SOFT] > 0.0) ks = 0.0; else if (a > 0.0) { ks = 0.0; TAU[5] -= straight(a, w); } }
    let t = TAU[i]; const kd = min(0.008 * ks, 40.0); const im = dev > 0.5 && i === 6 && p[M_APLAY] > 0.0 ? 1.0 / (1.0 + DT * (kd + ks * DT) / (p[P_FTI] + SLACKJ)) : 1.0;      // with play the foot is light, without the motor behind it: its stop too is then taken at the end of the step
    if (a > hi) t -= im * (ks * (a - hi) + kd * max(0.0, w)); if (a < lo) t -= im * (ks * (a - lo) + kd * min(0.0, w)); if (i === 1 || i === 4) t -= 1.5 * D[14] * w; TAU[i] = t; Q[2 + JP[i]] -= t; Q[2 + JC[i]] += t; }
  u[TKNEE] = TAU[5]; u[TANK] = TAU[6]; }
function flat(i, depth, mu) { let nf = (PK[i] * depth + PK2[i] * depth * depth) * (1.0 - (i === 3 && PK2[3] > 0.0 ? p[P_HEELD] : i < 6 ? 0.5 : 1.5) * PVZ[i]); if (nf < 0.0) nf = 0.0; const x = PX[i]; const vx = PVX[i]; if (PON[i] < 0.5) { PON[i] = 1.0; PAX[i] = x; } const kt = p[P_LIMB] > 0.5 && p[P_BALLT] > 0.0 && i > 2 && i < 6 ? p[P_HEELT + i - 3] : 3e4; let f = -kt * (x - PAX[i]) - 150.0 * vx; const lim = mu * nf; if (f > lim) { f = lim; PAX[i] = x + (lim + 150.0 * vx) / kt; } else if (f < -lim) { f = -lim; PAX[i] = x + (150.0 * vx - lim) / kt; } PFX[i] += f; PFZ[i] += nf; }
function edge(i, x) { if (i < 3 || p[P_LIMB] < 0.5 || p[P_BXF] <= 0.0) return p[P_BXK] * x; return p[P_BXF] * x + max(0.0, x - p[P_BXFS]) * (p[P_BXF2] - p[P_BXF]); }      // a block against the front of a foot; the machine's has foam first, then only its blades
function contacts() {
  const mu = p[P_MU] * (u[FALL] > 0.5 ? 1.0 - 0.6 * sm((u[TIME] - u[TFALL] - 1.0) / 0.8) : 1.0); points(); u[TFX0] = 0.0; u[TFX1] = 0.0;
  for (let i = 0; i < NPT; i++) { PFX[i] = 0.0; PFZ[i] = 0.0; let near = 0.0; const x = PX[i]; const z = PZ[i]; const gz = groundAt(x);
    if (z < gz) { near = 1.0; let e1 = 9.0; if (gz > 0.0) { const y = (x - u[STX0]) / u[STRUN]; e1 = y >= u[STN] ? 9.0 : (y - floor(y)) * u[STRUN]; }
      if (e1 < 0.04 && gz - z > e1 && gz - z > 0.02) { const f = max(0.0, 2.4e4 * e1 * (1.0 + 1.5 * PVX[i])); PFX[i] -= f; if (i < 6) u[i < 3 ? TFX0 : TFX1] -= f; } else flat(i, gz - z, mu); }
    if (i < 6) for (let b = 0; b < NBOX; b++) if (BON[b] > 0.5 && (BL[b] < 0.0 || BL[b] === (i > 2 ? 1.0 : 0.0)) && x > BX[b] && x < BX[b] + BW[b] && z < BH[b]) { near = 1.0; const e1 = x - BX[b]; const e2 = BH[b] - z; const e3 = BX[b] + BW[b] - x;
      if (e2 < 0.03 && e2 < e3 && (e2 < e1 || PON[i] > 0.5)) { const f0 = PFX[i]; const fz0 = PFZ[i]; flat(i, e2, mu); BF[b] -= PFX[i] - f0; BN[b] += PFZ[i] - fz0; } else if (e1 <= e3) { const f = max(0.0, edge(i, e1) * (1.0 + p[P_BXD] * (PVX[i] - BV[b]))); PFX[i] -= f; BF[b] += f; PFZ[i] -= 0.3 * f * sgn1(PVZ[i]); const k = i < 3 ? 0 : 1; u[TFX0 + k] -= f; if (u[KNOWB0 + k] < 0.5) { u[KNOWB0 + k] = b + 1.0; u[KNOWT0 + k] = u[TIME]; if (u[HITN0 + k] < 0.5 || u[TIME] - u[HITT0 + k] > 1.0) { u[HITS0 + k] = swingOf(k); u[HITT0 + k] = u[TIME]; u[HITN0 + k] = 1.0; } } if (u[TDIST] < 0.0 || u[TIME] - u[TDIST] > 2.0) u[TDIST] = u[TIME]; } else { const f = max(0.0, edge(i, e3) * (1.0 - p[P_BXD] * (PVX[i] - BV[b]))); PFX[i] += f; BF[b] -= f; } }
    if (near < 0.5) { PON[i] = 0.0; continue; } const fx = PFX[i]; const fz = PFZ[i]; Q[0] += fx; Q[1] += fz; const n = PLN[i]; for (let k = 0; k < n; k++) { const j = PL[i * 4 + k]; const a = PA[i * 12 + j]; const c = PN[i * 12 + j]; Q[2 + j] += (a * C[j] - c * S[j]) * fx + (a * S[j] + c * C[j]) * fz; } }
  for (let b = 0; b < NBOX; b++) if (BON[b] > 0.5) for (let i = 0; i < 2; i++) { if (BL[b] >= 0.0 && BL[b] !== i) continue; const k = 3 * i; const xm = BX[b] + 0.5 * BW[b]; const y = (xm - PX[k]) / (PX[k + 1] - PX[k]); if (!(y > 0.05 && y < 0.95)) continue;      // a stone under the middle of the sole
      const zz = PZ[k] + y * (PZ[k + 1] - PZ[k]); const dp = BH[b] - zz; if (dp <= 0.0 || dp > 0.05) continue; const vz = PVZ[k] + y * (PVZ[k + 1] - PVZ[k]); const vx = PVX[k] + y * (PVX[k + 1] - PVX[k]); const f = max(0.0, 4e4 * dp * (1.0 - 0.5 * vz)); const fx = -mu * f * sgn1(vx); Q[0] += fx; Q[1] += f; PFZ[k] += (1.0 - y) * f; PFZ[k + 1] += y * f; PFX[k] += (1.0 - y) * fx; PFX[k + 1] += y * fx;
      const n = PLN[k]; for (let l = 0; l < n; l++) { const j = PL[k * 4 + l]; const a = PA[k * 12 + j] + y * (PA[k * 12 + 12 + j] - PA[k * 12 + j]); const c = PN[k * 12 + j] + y * (PN[k * 12 + 12 + j] - PN[k * 12 + j]); Q[2 + j] += (a * C[j] - c * S[j]) * fx + (a * S[j] + c * C[j]) * f; } if (u[TDIST] < 0.0) u[TDIST] = u[TIME]; }
  if (u[TIME] < u[PUT]) { const F = u[PUF]; const hz = u[PUH] - q[1] + u[FLOORZ]; Q[0] += F; if (hz > D[6]) { Q[2 + PEL] -= F * D[6] * C[PEL]; Q[2 + TOR] -= F * (hz - D[6]) * C[TOR]; } else Q[2 + PEL] -= F * hz * C[PEL]; } }
// Mass matrix of a tree is sparse: a segment only couples to its own ancestors. Factor from the leaves in (M = L'L), no fill-in.
function solve() {
  const mt = D[11]; for (let i = 0; i < ND; i++) acc[i] = Q[i]; W[0] = mt; W[15] = mt; W[14] = 0.0; acc[1] -= mt * GRAV;
  for (let i = 0; i < NS; i++) { const s = S[i]; const c = C[i]; const jx = SA[i] * c - SN[i] * s; const jz = SA[i] * s + SN[i] * c; const w2 = v[2 + i] * v[2 + i]; const r = (2 + i) * ND; W[r] = jx; W[r + 1] = jz; W[r + 2 + i] = MD[i]; acc[0] += jz * w2; acc[1] -= jx * w2; acc[2 + i] -= jz * GRAV; const n = ANN[i];
    for (let k = 0; k < n; k++) { const j = ANC[i * 4 + k]; const a = C1[i * NS + j]; const e = C2[i * NS + j]; const cc = c * C[j] + s * S[j]; const ss = s * C[j] - c * S[j]; const g = a * ss - e * cc; W[r + 2 + j] = a * cc + e * ss + K1[i * NS + j]; acc[2 + i] -= g * v[2 + j] * v[2 + j]; acc[2 + j] += g * w2; } }
  for (let i = NS - 1; i >= 0; i--) { const r = (2 + i) * ND; const d = 1.0 / sqrt(W[r + 2 + i]); W[r + 2 + i] = d; acc[2 + i] *= d; const y = acc[2 + i]; const n = ANN[i];
    for (let k = 0; k < n; k++) { const j = 2 + ANC[i * 4 + k]; W[r + j] *= d; acc[j] -= W[r + j] * y; } W[r] *= d; W[r + 1] *= d; const w0 = W[r]; const w1 = W[r + 1]; acc[0] -= w0 * y; acc[1] -= w1 * y;
    for (let k = 0; k < n; k++) { const j = 2 + ANC[i * 4 + k]; const w = W[r + j]; const r2 = j * ND; for (let l = k; l < n; l++) { const j2 = 2 + ANC[i * 4 + l]; W[r2 + j2] -= w * W[r + j2]; } W[r2] -= w * w0; W[r2 + 1] -= w * w1; } W[15] -= w1 * w1; W[14] -= w1 * w0; W[0] -= w0 * w0; }
  const d1 = 1.0 / sqrt(W[15]); const l10 = W[14] * d1; const y1 = acc[1] * d1; const d0 = 1.0 / (W[0] - l10 * l10); acc[0] = (acc[0] - l10 * y1) * d0; acc[1] = (y1 - l10 * acc[0]) * d1;
  for (let i = 0; i < NS; i++) { const r = (2 + i) * ND; const n = ANN[i]; let x = acc[2 + i] - W[r] * acc[0] - W[r + 1] * acc[1]; for (let k = 0; k < n; k++) { const j = 2 + ANC[i * 4 + k]; x -= W[r + j] * acc[j]; } acc[2 + i] = x * W[r + 2 + i]; } }
function push(F, dur, h) { u[PUF] = F; u[PUT] = u[TIME] + dur; u[PUH] = h; u[TDIST] = u[TIME]; }
function addBox(x, h, w, leg) { let k = 0; for (let b = 0; b < NBOX; b++) { if (BON[b] < 0.5) { k = b; break; } if (BX[b] < BX[k]) k = b; } BX[k] = x; BH[k] = h; BW[k] = w; BL[k] = leg; BON[k] = 1.0; BV[k] = 0.0; BF[k] = 0.0; BN[k] = 0.0; }
function slide() {                        // a loose block (P_BXM kg) is pushed along the floor against its own friction; with no mass given it stands fast
  for (let b = 0; b < NBOX; b++) { if (BON[b] > 0.5 && p[P_BXM] > 0.0) { const g = p[P_BXMU] * (GRAV + BN[b] / p[P_BXM]) * DT; let w = BV[b] + DT * BF[b] / p[P_BXM]; if (w > g) w -= g; else if (w < -g) w += g; else w = 0.0; BV[b] = w; BX[b] += DT * w; } BF[b] = 0.0; BN[b] = 0.0; } }
function swingOf(i) { return u[STANCE0 + i] > 0.5 ? -1.0 : (u[TIME] - u[TOFF0 + i]) / u[SWD0 + i]; }      // share of the swing that has passed, by the running mean of this leg's last swings
// A toe that only grazes the floor (in the first 0.7 of its swing, under 0.6 of body weight; under 0.2 once he has been disturbed) does not start the swing afresh.
function watch() {                        // every millisecond after the step: feet, falls, a trip that waits for its moment
  const T = u[TIME]; const M = p[P_MASS] * GRAV; u[FLOORZ] = groundAt(q[0]);
  for (let i = 0; i < 2; i++) { const f = footLoad(i) / M; if (u[STANCE0 + i] > 0.5) { if (f < 0.05) { u[STANCE0 + i] = 0.0; u[TOFF0 + i] = T; if (i === 1 && T - u[TDN1] > 0.3 && T - u[TDN1] < 1.5) u[STD1] = T - u[TDN1]; } } else if (f > (u[TDIST] >= 0.0 && T - u[TDIST] < 2.0 ? 0.2 : 0.6) || (f > 0.05 && T - u[TOFF0 + i] > max(0.3, 0.7 * u[SWD0 + i]))) { const d = T - u[TOFF0 + i]; if (i === 1) u[TDN1] = T; if (d > 0.1) { u[STANCE0 + i] = 1.0; if (d > 0.3 && u[TDIST] < 0.0 && u[TOFF0 + i] > 0.05) { u[SWC0 + i] += 1.0; u[SWD0 + i] += (d - u[SWD0 + i]) / min(u[SWC0 + i], 4.0); } } else u[STANCE0 + i] = 1.0; } }
  for (let i = 0; i < 2; i++) if (u[KNOWB0 + i] > 0.5) { const b = toInt(u[KNOWB0 + i]) - 1; if (BON[b] < 0.5 || PX[3 * i] > BX[b] + BW[b] + 0.1 || BX[b] - PX[3 * i] > 1.2) u[KNOWB0 + i] = 0.0; }
  if (u[TRIPL] >= 0.0 && u[FALL] < 0.5) { const i = toInt(u[TRIPL]); const s = swingOf(i); if (s >= u[TRIPAT] && s < u[TRIPAT] + 0.02) { const k = 3 * i + 2; addBox(PX[k] + 0.004, p[P_BXFIX] > 0.5 ? u[TRIPH] : max(u[TRIPH], PZ[k] + 0.02), 0.125, u[TRIPL]); u[TRIPL] = -1.0; u[TTRIP] = T; u[TRIPPED] = i + 1.0; u[TRIPSW] = s; u[TDIST] = T; } }
  if (u[FALL] < 0.5 && u[STAGE] < 0.5) { let hit = 0.0; for (let i = 8; i < 13; i++) if (PFZ[i] > 0.15 * M) hit = 1.0; for (let i = 6; i < 8; i++) if (PFZ[i] > 0.15 * M) hit = 1.0; if (hit > 0.5 || abs(q[3]) > 1.0 || q[1] - u[FLOORZ] < (u[MODE] === 1.0 ? 0.55 : 0.70) * D[10]) { u[FALL] = 1.0; u[TFALL] = T; } }
  if (u[FALL] > 0.5 && u[DOWN] < 0.5) { let f = 0.0; for (let i = 8; i < 13; i++) f += PFZ[i]; if (f > 0.15 * M) u[DOWN] = 1.0; } }
function tick() {
  for (let i = 0; i < ND; i++) Q[i] = 0.0; trig(); contacts(); slide(); muscles(); solve(); for (let i = 0; i < ND; i++) { v[i] += DT * acc[i]; q[i] += DT * v[i]; }
  const T = u[TSTR]; u[PH] += DT / T * clamp(1.0 + ASC[11] * ACT[11], 0.0, 3.0); u[PH] -= floor(u[PH]); u[PHD] += DT / T * clamp(1.0 + 0.4 * ACTD[2], 0.0, 3.0); u[PHD] -= floor(u[PHD]);
  u[TIME] += DT; u[NTICK] += 1.0; const n = toInt(u[NTICK]); if (n % 10 === 0) { trig(); com(); record(); } watch(); }
//</core>
  for (let a = 0; a < 3; a++) { const g = GAIT[a]; GV[a] = g.v; ['th', 'kn', 'an', 'mh', 'mk', 'ma'].forEach((k, c) => { for (let j = 0; j < 41; j++) GT[(a * 6 + c) * 41 + j] = k === 'an' ? g.ft[j] - g.th[j] + g.kn[j] : g[k][j]; }); }
  STAIRS.forEach((a, c) => a.forEach((y, j) => { ST[c * 101 + j] = y; }));
  const arrays = { p, u, q, v, Q, acc, W, S, C, m, I, ca, cb, att, C1, C2, SA, SN, K1, MD, PAR, ANC, ANN, PL, PLN, PA, PN, PK, PK2, PR, THICK, PX, PZ, PVX, PVZ, PFX, PFZ, PAX, PON, D, BX, BH, BW, BL, BON, BV, BF, BN, JP, JC, KP, KD, CP, CN, WM, LO, HI, ASC, TG, FF, LP, TAU, ACT, ACTD, TGD, AH, AHD, HIST, REC, OB, OD, CR, GT, GV, REF, CTMP, NTMP, SC, ST };
  const ix = { P_LIMB, P_MASS, P_HEIGHT, P_SPEED, P_STR, P_RHIP, P_DELAY, P_MU, P_DDELAY, P_KNEEZ, P_SHM, P_SHC, P_SHI, P_FTM, P_FTCZ, P_FTCX, P_FTI, P_SOCKM, P_THKEPT, P_TPEAK, P_W0, P_ETA, P_LEAD, P_JROT, P_KARM, P_KPHI, P_KAX, P_KAZ, P_AARM, P_AAX, P_AAZ, P_KT, P_KE, P_RES, P_IDLE, P_SPK, P_SPFREE, P_BRON, P_BRSLIP, P_BRCLOSE, P_KCW, P_KCC, P_KRWC, P_KRCA, P_ACW, P_ACC, P_ARWC, P_ARCA, P_TAMB, P_TWARN, P_TMAX, P_DMAXF, P_DMAXP, P_KFMAX,
    M_KTAU, M_ATAU, M_KPULL, M_APULL, M_KSENS, M_ASENS, M_KFRIC, M_AFRIC, M_APLAY, M_KSLIPN, M_ASLIPN, M_LSENS, M_KPUSH, M_APUSH, M_KPLAY, M_KSPEED, M_ASPEED, M_KAMP, M_AAMP, M_KTSENS, M_ATSENS, P_TBURN, P_SPT0, P_SPK2, P_SPFR, P_AETA, P_AJROT, P_MFR, P_MFRW, P_CUPERK, P_FRC, P_FRR, M_KLOCK, M_KSOCK, P_ASTOP, P_ASTOPK, M_BRFROM, M_BRTO, M_BRIN, P_BXK, P_BXD, P_BXM, P_BXMU, P_BXFIX, P_FRW, P_FRM, P_XLEN, P_ELC, P_SLOW, P_BRLAND, P_BROPEN, P_SHORTIN, P_WAKE, P_WAKEA, P_ANKZ, P_KHARD, P_HEELX, P_HEELK, P_HEELK2, P_BALLX, P_BALLK, P_HEELD, M_KHALT, M_AHALT, P_HEELZ, P_BALLZ, P_TOEX, P_TOEZ, P_TOEK, P_SOCKC, P_SOCKI, P_SHCX, P_BRETA, P_KSTOP, P_ADSTOP, P_BRK, P_PACKV, P_PACKR, P_PACKI, P_SOFT, P_SOFTC, P_HEELT, P_BALLT, P_TOET, P_BXF, P_BXF2, P_BXFS, P_KSTOP2, P_KSTOPA, P_KSTOPB, M_KNUT, P_BRCOIL, P_DRAGCU,
    TIME, PH, PHD, FALL, TFALL, DOWN, VD, TSTR, TRIPL, TRIPAT, TRIPH, TTRIP, PUF, PUH, PUT, NTICK, COMX, COMV, COMZ, NHP, BRKT, BRKC, KBROKE, ABROKE, KTW, KTC, ATW, ATC, PEL_W, ENERGY, MOTK, MOTA, CAPK, CAPA, XM, POWER, TCUT, TDIST, TRIPPED, TRIPSW, STANCE0, STANCE1, TOFF0, SWD0, STX0, STRUN, STRISE, STN, SPRA, MODE, SATT, STAGE, AHEAD, VBUS, FMAXK, FMAXA, TERR, KSLIDE, FLOORZ, TFX0, TFX1, LOAD0, KPB, APB, KBURN, ABURN, XK, VK, VM, LST, TLAND, LOCK, NUTGO, THP, SHP, FTP, FRT };
  return { arrays, ix, setup, setSpeed, begin, beginStand, setMode, settle, hear, act, tick, device, push, addBox, swingOf, solve, trig, com, points, ref, stref, recall, record, targets, NOB, NOD, NA, NAD, NCR };
}
