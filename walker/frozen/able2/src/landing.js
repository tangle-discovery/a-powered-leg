// What a tripped foot did, by the rule of the papers: "elevating defined by the foot moving upwards and crossing over the obstacle, lowering defined by the foot moving downwards, and delayed lowering
// defined by the foot moving upwards briefly then back downwards without crossing the obstacle", from the path of the swing foot's centre of mass (King 2024, https://pmc.ncbi.nlm.nih.gov/articles/PMC11245817/).
// Ours, to turn that into a program: the foot has come down once it carries more than 90 N (their threshold for a heel strike, King 2019) and its centre has moved slower than 0.3 m/s for 20 ms (assumed). Then its centre is
// past the block's far edge: 'over'; above the block: 'on'; short of its front edge: 'behind', or 'propped' if the front of the foot rests on the block (the papers name no such foot: counted by itself).
// Upwards means its centre rose by 1.5 cm or more after the hit (assumed).
export function footWatch(A, l, b) { const h = 3 * l, x = () => A.PX[h] + 0.556 * (A.PX[h + 1] - A.PX[h]), z = () => A.PZ[h] + 0.556 * (A.PZ[h + 1] - A.PZ[h]), z0 = z(); let x0 = x(), slow = 0, up = 0, where = null;
  return ms => { if (where) return where; const y = x(), v = Math.abs(y - x0) / 0.001; x0 = y; up = Math.max(up, z() - z0); slow = v < 0.3 && A.PFZ[h] + A.PFZ[h + 1] + A.PFZ[h + 2] > 90 ? slow + 1 : 0; if (slow < 20 || ms < 30) return null;
    const a = A.BX[b], e = a + A.BW[b], prop = A.PX[h + 2] > a + 0.03 && A.PZ[h + 1] > 0.6 * A.BH[b]; where = { at: y > e ? 'over' : y > a ? 'on' : prop ? 'propped' : 'behind', rose: up > 0.015, ms }; return where; }; }
