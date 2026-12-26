// A picture of the page as a visitor's browser draws it.   node page/test/shot.mjs OUT.png [width height scale] ['js run in the page before the picture']
import {open, settle} from './browser.mjs';
const [out, w = '390', h = '844', s = '2', js] = process.argv.slice(2), {page, close, log} = await open({w: +w, h: +h, s: +s}); if (js) await page.evaluate(js); await settle(page); await page.screenshot({path: out}); console.log(log.join('\n') || 'no complaints'); await close();
