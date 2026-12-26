// node train/base.mjs > build/base.txt : the numbers of the standard body on two sound legs, then on the leg
import { createCore } from '../src/core.js'; import { fill } from '../src/leg.js'; const c = createCore(); for (const l of ['able', 'powered']) { fill(c.arrays.p, c.ix, {}, l); console.log([...c.arrays.p].join(' ')); }
