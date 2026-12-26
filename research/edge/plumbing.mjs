// Steady walking only, no disturbance: the hooked walker is bit-identical to the committed one, and so is a walk resumed from a snapshot.
const c = process.argv[2]; const A = await import(`./frozen/${c}/walker.orig.js`), B = await import(`./frozen/${c}/walker.js`);
const go = (w, n) => { for (let i = 0; i < n; i++) w.raw.tick(); return w.raw.q.join(); }, o = { limb: 'powered' };
const a = A.createWalker(o), b = B.createWalker({ ...o, hook: () => { } }); go(a, 6000); go(b, 6000); const s = b.snap();
const x = go(a, 14000), y = go(b, 14000), d = B.createWalker(o); d.load(s); const z = go(d, 14000); b.load(s); const e = go(b, 14000);
console.log('hook identical', x === y, '| snapshot into a new walker', x === z, '| snapshot reused', x === e); if (!(x === y && x === z && x === e)) process.exit(1);
