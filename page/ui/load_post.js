// The packs of a post lie in the page itself, as text of 86 signs (build/post.mjs): two signs carry 12 or 13 bits.
const got = new Map(), SIGNS = '!#$%&\'()*+,.0123456789:;=>?ABCDEFGHIJKLMNOPQRSTUVWXYZ[]^`abcdefghijklmnopqrstuvwxyz{|}', AT = new Uint8Array(128).fill(255); for (let i = 0; i < 86; i++) AT[SIGNS.charCodeAt(i)] = i;
export function bytes(s, n) { const out = new Uint8Array(n); let o = 0, b = 0, k = 0; for (let i = 0; i + 1 < s.length; i += 2) { const v = AT[s.charCodeAt(i)] + 86 * AT[s.charCodeAt(i + 1)]; b |= v << k; k += (v & 4095) >= 3300 ? 12 : 13; while (k > 7) { if (o < n) out[o++] = b & 255; b >>>= 8; k -= 8; } } if (o < n) out[o++] = b & 255; return out; }
async function open(name) {
  const e = document.getElementById('p-' + name); if (!e) throw new Error('nothing called ' + name + ' in this page'); const z = bytes(e.textContent, +e.dataset.bytes); e.remove();
  const a = await new Response(new Blob([z]).stream().pipeThrough(new DecompressionStream('deflate-raw'))).arrayBuffer(), n = new DataView(a).getUint32(0, true), head = JSON.parse(new TextDecoder().decode(new Uint8Array(a, 4, n))), blocks = {}; for (const [k, [o, l]] of Object.entries(head.blocks || {})) blocks[k] = new Uint8Array(a, 4 + n + o, l); return {...head, blocks};
}
export const pack = name => { if (!got.has(name)) got.set(name, open(name)); return got.get(name); };
export const FILES = Object.fromEntries([...document.querySelectorAll('[id^="p-"]')].map(e => [e.id.slice(2), 1]));
