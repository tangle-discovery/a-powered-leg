// Knee and ankle bent: where every moving group of the leg stands beside the shin.
import * as T from 'three';
const rad = Math.PI / 180;
const ab = (x, z, t) => new T.Matrix4().makeTranslation(x, 0, z).multiply(new T.Matrix4().makeRotationY(t)).multiply(new T.Matrix4().makeTranslation(-x, 0, -z));
export function bent(j, kn, an) {                                  // where every moving group stands beside the shin: pose() of v2/shoot.py
  const G = {shank: new T.Matrix4(), thigh: ab(0, j.KNEE_Z, -kn * rad), foot: ab(0, j.ANKLE_Z, -an * rad)};
  for (const [b, r, [ex, ez], [tx, tz], z, th] of [['kbody', 'krod', j.K_EYE, j.K_TRUN, j.KNEE_Z, kn], ['abody', 'arod', j.A_EYE, j.A_TRUN, j.ANKLE_Z, an]]) { const e = new T.Vector3(ex, 0, ez).applyMatrix4(ab(0, z, -th * rad)), t = Math.atan2(e.x - tx, e.z - tz) - Math.atan2(ex - tx, ez - tz); G[b] = ab(tx, tz, t); G[r] = new T.Matrix4().makeTranslation(e.x, 0, e.z).multiply(new T.Matrix4().makeRotationY(t)).multiply(new T.Matrix4().makeTranslation(-ex, 0, -ez)); }
  return G;
}
