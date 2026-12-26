// Packs hand themselves over through __leg(name, text): that works from a folder on disk and from any host, and asks nobody else for anything.
const wait = new Map(), got = new Map();
globalThis.__leg = (name, s) => { const w = wait.get(name); if (w) w(s); };
async function open(s) {
  const b = Uint8Array.from(atob(s), c => c.charCodeAt(0)), a = await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('deflate-raw'))).arrayBuffer(), n = new DataView(a).getUint32(0, true), head = JSON.parse(new TextDecoder().decode(new Uint8Array(a, 4, n)));
  const blocks = {}; for (const [k, [o, l]] of Object.entries(head.blocks || {})) blocks[k] = new Uint8Array(a, 4 + n + o, l); return {...head, blocks};
}
export function pack(name) {
  if (!got.has(name)) got.set(name, new Promise((ok, no) => { const e = document.createElement('script'); wait.set(name, s => { wait.delete(name); e.remove(); open(s).then(ok, no); }); e.onerror = () => { got.delete(name); no(new Error('could not load ' + name)); }; e.src = `data/${name}.js?v=${FILES[name]}`; document.head.append(e); }));
  return got.get(name);
}
export const FILES = globalThis.__files || {};
