// Known-answer test for the generator's island grouping, export and import:
//   node tests/generator.js [other_generator.html]
// With a second page, every tests/*.in must export the same from both.
const fs = require('fs'), path = require('path'), vm = require('vm');
const root = path.join(__dirname, '..');
function load(file) {
  const js = fs.readFileSync(file, 'utf8').match(/<script>([\s\S]*)<\/script>/)[1];
  // an element that accepts everything; the tests only look at the page's state
  const store = () => new Proxy(function () {}, {
    get: (t, k) => k in t && k !== 'name' && k !== 'length' ? t[k] : k === Symbol.toPrimitive ? () => '' : k === Symbol.iterator ? function* () {} :
      k === 'width' || k === 'height' ? 128 : k === 'value' || k === 'textContent' || k === 'innerHTML' ? '' : (t[k] = store()),
    set: (t, k, v) => { t[k] = v; return true; }, apply: () => store()
  });
  const els = new Map(), document = store();
  document.querySelector = s => { if (!els.has(s)) els.set(s, store()); return els.get(s); };
  document.getElementById = id => document.querySelector('#' + id);
  document.querySelectorAll = () => [];
  document.addEventListener = () => {};
  const ctx = {document, window: {}, addEventListener() {}, requestAnimationFrame() {}, localStorage: {getItem: () => null, setItem() {}}, getComputedStyle: () => ({getPropertyValue: () => ''}), setTimeout: () => 0, clearTimeout() {}, navigator: {}, console, Option: function () {}};
  vm.createContext(ctx); vm.runInContext(js, ctx);
  return code => vm.runInContext(code, ctx);
}
const page = path.join(root, 'generator/catforce_in_generator.html'), g = load(page);
let bad = 0;
const check = (name, got, want) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) bad++; console.log((ok ? 'ok   ' : 'FAIL ') + name + (ok ? '' : ': got ' + JSON.stringify(got) + ', want ' + JSON.stringify(want))); };
// cells per object (sorted) after pasting `rle`, with these cat lines in the form
const paste = (rule, rle, cats = []) => g(`(() => { S = defaultState(); S.rule = ${JSON.stringify(rule)}; catCache = new Map();
  for (const c of ${JSON.stringify(cats)}) S.cats.push(Object.assign(newCat(), {rle: c}));
  S.paste = ${JSON.stringify(rle)}; analysePaste(true); return split.objs.map(o => o.cells.length + ':' + o.isl.length + ':' + o.role).sort(); })()`);

const PIECES = '7b2o$8bo$5b3o$5bo2$b2o$o2bob2o$o2bob2o$b2o2$5bo$5b3o$8bo$7b2o!';   // B36/S23 catalyst in several islands
const P32 = '9b2o$9bo$4b2o4b3o$5bo6bo$2b3o7bobo$2bo10b2o$obo$2o$7b2o$7bo2bo4b2o$8bobo3bobo$2b2o4b3o3bo$2bobo7b3o$4bo6bo$4b3o4b2o$7bo$6b2o!';   // B36/S23 p32 hassler
const PULSAR = '2b3o3b3o2$o4bobo4bo$o4bobo4bo$o4bobo4bo$2b3o3b3o2$2b3o3b3o$o4bobo4bo$o4bobo4bo$o4bobo4bo2$2b3o3b3o!';
const HL = 'B36/S23';

// B3/S23 as MAP (index bits NW = 256 ... SE = 1, centre 16) with a
// birth on W+SW, which a block's right side has unless something stands there, and none on NW+W+E or W+SW+SE
const M = (() => {
  const B = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/', bits = [];
  for (let k = 0; k < 512; k++) { let n = 0; for (let b = 0; b < 9; b++) if (b !== 4 && (k >> b) & 1) n++; bits.push(k & 16 ? +(n === 2 || n === 3) : +((n === 3 && k !== 296 && k !== 37) || k === 36)); }
  let s = 'MAP'; for (let i = 0; i < 512; i += 6) { let v = 0; for (let j = 0; j < 6; j++) v = v * 2 + (bits[i + j] || 0); s += B[v]; }
  return s;
})();
const EAST = '2o2bo$2obobo$4bo!', WEST = 'bo2b2o$obob2o$bo!';   // block with a tub to its east; the mirror image
module.exports = {g, paste, PIECES, EAST, WEST, M};
if (require.main !== module) return;

// ---- grouping: cells:islands:role of every object
check('independent islands stay apart', paste(HL, PIECES), ['4:1:bait', '7:1:bait', '7:1:pattern', '8:1:bait']);
check('a cat line joins them', paste(HL, PIECES, [PIECES]), ['26:4:pattern']);
check('hassler: catalysts not joined to the active object', paste(HL, P32), ['11:1:bait', '11:1:bait', '11:1:bait', '11:1:bait', '9:1:pattern']);
check('pulsar is one object', paste('B3/S23', PULSAR), ['48:12:pattern']);
check('bi-block', paste('B3/S23', '2ob2o$2ob2o!'), ['4:1:bait', '4:1:pattern']);

// ---- an asymmetric two-island cat line in all 8 orientations beside an active object
const ASYM = '2o$2o4b2o$6bobo$8bo$8b2o!';
for (const rule of ['B3/S23', 'B36/S23-k']) for (let t = 0; t < 8; t++) {
  const rle = g(`encodeRle(decodeRle('${ASYM}').cells.map(OR[${t}]).concat([[41,0],[42,0],[40,1],[41,1],[41,2]]))`);
  const objs = paste(rule, rle, [ASYM]), stable = g(`isStable(classifyCells(decodeRle('${ASYM}').cells, ruleOk()))`);
  check(rule + ' orientation ' + t, objs, stable ? ['11:2:bait', '5:1:pattern'] : objs);
  if (!stable) { bad++; console.log('FAIL  the test shape is not stable in ' + rule); }
}

// ---- islands stable only together, in one orientation only
check('MAP: joined when the tub is east', paste(M, EAST), ['8:2:pattern']);
check('MAP: not when it is west', paste(M, WEST), ['4:1:bait', '4:1:pattern']);
check('MAP: nor by a cat line, being unstable that way', paste(M, WEST, [EAST]), ['4:1:bait', '4:1:pattern']);

// ---- fixed list: roles, join, split, edits, reopened draft
g(`S.cats = []`);
const rows = () => g(`S.fixed.map(f => decodeRle(f.rle).cells.length + '@' + f.x + ',' + f.y + '/' + f.maxActive)`);
const where = () => g(`[...keySet([].concat(...S.fixed.map(fixedCells)))].sort()`);
const setRoles = `split.objs.forEach(o => { o.role = isStable(o.info) ? 'fixed' : 'pattern'; }); recomputeSetups(true);`;
paste(HL, 'bo$2o$bo17$' + PIECES.replace(/!$/, '') + '!'); g(setRoles);
check('4 rows', rows().length, 4);
const cells0 = where();
g(`S.fixed[1].maxActive = '35'; joinFixed([0, 1, 2, 3])`);
check('joined to 1 row, edited max-active kept', [rows().length, g('S.fixed[0].maxActive')], [1, '35']);
check('cells unchanged by the join', where(), cells0);
check('one fixed-cat line', g(`build(S).text.split('\\n').filter(l => /^fixed-cat/.test(l)).length`), 1);
g(`saved = JSON.parse(JSON.stringify(S)); loadState(saved)`);
check('a reopened draft keeps the join', g(`split.objs.map(o => o.isl.length + o.role)`), ['1pattern', '4fixed']);
g('recomputeSetups(true)');
check('and re-applying keeps the edit', [rows().length, g('S.fixed[0].maxActive')], [1, '35']);

// ---- layout export: a catalyst in several islands must read back as one
check('layout export reads back as 1 fixed-cat', g(`layoutToLines(layoutFromState().text).filter(l => /^fixed-cat/.test(l))`), g(`build(S).text.split('\\n').filter(l => /^fixed-cat/.test(l))`));
// the fixed-whole role of a layout
const whole = fs.readFileSync(path.join(__dirname, 'layout-whole.rle'), 'utf8'), fc = t => g(`layoutToLines(${JSON.stringify(t)}).filter(l => /^fixed-cat/.test(l))`);
check('layout role fixed-whole', fc(whole), ['fixed-cat 2b2o6b2o$bobo6b2o$obo$bo! 8 -2 90']);
check('layout role fixed', fc(whole.replace('fixed-whole', 'fixed')).length, 2);
g('splitFixed(0)');
check('split again', [rows().length, g('S.fixed.map(f => f.maxActive)'), JSON.stringify(where()) === JSON.stringify(cells0)], [4, ['35', '35', '35', '35'], true]);
check('single islands are still drawn', g(`/E/.test(layoutFromState().text.split('History')[1]) && layoutToLines(layoutFromState().text).filter(l => /^fixed-cat/.test(l)).length`), 4);
g(`split.objs.forEach(o => { o.role = 'fixed'; }); recomputeSetups(true);`);
check('everything fixed: still listed', [rows().length, g('S.patRaw')], [5, '']);
// rows added by hand
g(`S.fixed = [Object.assign(newFixed(), {rle: '2o$2o!', x: '3', y: '4'}), Object.assign(newFixed(), {rle: 'bo$obo$bo!', x: '-6', y: '9'})]; joinFixed([0, 1])`);
check('hand-added rows join', rows(), ['8@-6,4/20']);
g('splitFixed(0)');
check('and split', rows().sort(), ['4@-6,9/20', '4@3,4/20']);

// ---- a pasted result
g(`S = defaultState(); S.rule = '${HL}'; catCache = new Map(); S.patRaw = 'bo$2o$bo!'; S.cats = [Object.assign(newCat(), {rle: '${PIECES}', maxActive: '27'})];`);
check('result import: 1 catalyst with its cat line\'s max-active', [g(`importResult('bo$2o$bo17$${PIECES}')`), rows().map(r => r.replace(/@.*\//, '/'))], [{added: 1}, ['26/27']]);

// ---- every tests/*.in exports as from another page
if (process.argv[2]) {
  const h = load(path.resolve(process.argv[2])); let n = 0;
  const conv = (p, t) => p(`(() => { const r = parseIn(${JSON.stringify(t)}); S = r.st; catCache = new Map(); return build(S).text + layoutFromState().text; })()`);
  for (const f of fs.readdirSync(__dirname).filter(f => /\.in$/.test(f))) { const t = fs.readFileSync(path.join(__dirname, f), 'utf8'); n++; if (conv(g, t) !== conv(h, t)) check(f + ' exports the same', 'different', 'same'); }
  console.log('compared ' + n + ' input files');
}
console.log(bad ? bad + ' FAILED' : 'all ok');
process.exit(bad ? 1 : 0);
