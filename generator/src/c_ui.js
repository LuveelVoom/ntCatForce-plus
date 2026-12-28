/* ================= page logic ================= */
const $ = (s, r = document) => r.querySelector(s);
const $$ = (s, r = document) => [...r.querySelectorAll(s)];
const esc = s => String(s ?? '').replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const isInt = v => /^-?\d+$/.test(String(v).trim());
const tr = v => String(v ?? '').trim();
function getPath(o, p) { return p.split('.').reduce((a, k) => a == null ? a : a[k], o); }
function setPath(o, p, v) { const ks = p.split('.'); const last = ks.pop(); ks.reduce((a, k) => a[k], o)[last] = v; }

/* ---------- symmetry of the whole search (matches LifeAPI.h transforms, origin at the torus centre) ---------- */
const SYMS = [
  ['C1', 'None'],
  ['D2|', 'Mirror left–right, axis through x = 0'],
  ['D2|even', 'Mirror left–right, axis between x = −1 and 0'],
  ['D2-', 'Mirror top–bottom, axis through y = 0'],
  ['D2-even', 'Mirror top–bottom, axis between y = −1 and 0'],
  ['D2\\', 'Mirror on the diagonal y = x'],
  ['D2/', 'Mirror on the diagonal y = −x'],
  ['C2', 'Rotate 180° about cell (0,0)'],
  ['C2even', 'Rotate 180° about the corner at (−½,−½)'],
  ['C2|even', 'Rotate 180°, even width'],
  ['C2-even', 'Rotate 180°, even height'],
  ['C4', 'Rotate 90° about cell (0,0)'],
  ['C4even', 'Rotate 90° about the corner at (−½,−½)'],
  ['D4+', 'Both orthogonal mirrors, through cell (0,0)'],
  ['D4+even', 'Both orthogonal mirrors, even width and height'],
  ['D4+|even', 'Both orthogonal mirrors, even width'],
  ['D4+-even', 'Both orthogonal mirrors, even height'],
  ['D4x', 'Both diagonal mirrors'],
  ['D4xeven', 'Both diagonal mirrors, even'],
  ['D8', 'All 8 symmetries, about cell (0,0)'],
  ['D8even', 'All 8 symmetries, about the corner at (−½,−½)']
];
const TF = {
  RX: ([x, y]) => [x, -y], RXe: ([x, y]) => [x, -1 - y], RY: ([x, y]) => [-x, y], RYe: ([x, y]) => [-1 - x, y],
  R180: ([x, y]) => [-x, -y], R180e: ([x, y]) => [-1 - x, -1 - y], R180v: ([x, y]) => [-x, -1 - y], R180h: ([x, y]) => [-1 - x, -y],
  D: ([x, y]) => [y, x], AD: ([x, y]) => [-y, -x], ADe: ([x, y]) => [-1 - y, -1 - x],
  R90: ([x, y]) => [-y, x], R90e: ([x, y]) => [-1 - y, x]
};
const CHAIN = {
  'C1': [], 'D2|': ['RY'], 'D2|even': ['RYe'], 'D2-': ['RX'], 'D2-even': ['RXe'], 'D2\\': ['D'], 'D2/': ['AD'],
  'C2': ['R180'], 'C2even': ['R180e'], 'C2|even': ['R180h'], 'C2-even': ['R180v'],
  'C4': ['R90', 'R180'], 'C4even': ['R90e', 'R180e'],
  'D4+': ['RX', 'RY'], 'D4+even': ['RXe', 'RYe'], 'D4+|even': ['RYe', 'RX'], 'D4+-even': ['RXe', 'RY'],
  'D4x': ['D', 'AD'], 'D4xeven': ['D', 'ADe'], 'D8': ['R90', 'R180', 'D'], 'D8even': ['R90e', 'R180e', 'D']
};
// torus size (64, or 128 with "torus 128") and wrapping onto it, centre at (0,0)
const TOR = () => S.torus === '128' ? 128 : 64;
const wrapT = v => { const T = TOR(), h = T / 2; return ((v + h) % T + T) % T - h; };
function symExpand(cells, sym) {
  let T = cells.map(c => [c[0], c[1]]);
  for (const h of CHAIN[sym] || []) T = T.concat(T.map(TF[h]));
  const seen = new Set(), out = [];
  for (const [x, y] of T) { const k = wrapT(x) + ',' + wrapT(y); if (!seen.has(k)) { seen.add(k); out.push([wrapT(x), wrapT(y)]); } }
  return out;
}

/* ---------- catalyst orientations ---------- */
// The 8 orientations: I, R90, R180, R270, flip y, flip x, transpose, anti-transpose
const OR = [p => [p[0], p[1]], p => [-p[1], p[0]], p => [-p[0], -p[1]], p => [p[1], -p[0]],
            p => [p[0], -p[1]], p => [-p[0], p[1]], p => [p[1], p[0]], p => [-p[1], -p[0]]];
// transforms CatForce applies for each catalyst symmetry character (CharToTransforms in CatForce.cpp)
const CHAR_TF = {'.': [0], '|': [0, 5], '-': [0, 4], '\\': [0, 6], '/': [0, 7], '+': [0, 1, 2, 3], '@': [0, 1, 2, 3], 'x': [0, 1, 4, 6], '*': [0, 1, 2, 3, 4, 5, 6, 7]};
const CHAR_NAMES = {'.': 'as drawn', '|': 'mirror left–right', '-': 'mirror top–bottom', '\\': 'diagonal mirror', '/': 'other diagonal mirror', '+': '4 rotations', 'x': 'rotation + mirrors', '*': 'all 8'};
function normKey(cells) {
  let mx = Infinity, my = Infinity;
  for (const [x, y] of cells) { if (x < mx) mx = x; if (y < my) my = y; }
  return cells.map(([x, y]) => (x - mx) + ',' + (y - my)).sort().join(';');
}
function symGroup(cells) { const k = normKey(cells); return OR.map((f, i) => normKey(cells.map(f)) === k ? i : -1).filter(i => i >= 0); }
function autoChar(H) {
  const n = H.length;
  if (n === 8) return '.';
  if (n === 1) return '*';
  if (n === 2) return H.includes(2) ? 'x' : '+';
  if (n === 4) return H.includes(4) && H.includes(5) ? '/' : '|';
  return '*';
}
function orientCount(cells, ch) { return new Set((CHAR_TF[ch] || [0]).map(i => normKey(cells.map(OR[i])))).size; }

const LIB = [
  ['Block', '2o$2o!'], ['Beehive', 'b2o$o2bo$b2o!'], ['Loaf', 'b2o$o2bo$bobo$2bo!'], ['Boat', '2o$obo$bo!'],
  ['Ship', '2o$obo$b2o!'], ['Tub', 'bo$obo$bo!'], ['Pond', 'b2o$o2bo$o2bo$b2o!'], ['Long boat', '2o$obo$bobo$2bo!'],
  ['Eater 1', '2o$obo$2bo$2b2o!'], ['Snake', '2obo$ob2o!'], ['Barge', 'bo$obo$bobo$2bo!'],
  ['Aircraft carrier', '2o$o2bo$2b2o!'], ['Long ship', '2o$obo$bobo$2b2o!'], ['Mango', 'b2o$o2bo$bo2bo$2b2o!'],
  ['Blinker', '3o!'], ['Toad', 'b3o$3o!'], ['Beacon', '2o$o$3bo$2b2o!']
];
const KEYWORDS = new Set(['sort-by', 'rule', 'include', 'cat', 'max-gen', 'num-catalyst', 'num-transparent', 'group-max', 'group-min', 'group-lines', 'group-zone', 'stable-interval', 'pat', 'search-area',
  'exclude-area', 'start-gen', 'last-gen', 'output', 'full-report', 'filter', 'andfilter', 'orfilter', 'match', 'fit-in-width-height',
  'max-category-size', 'symmetry', 'also-required', 'stop-after-cats-destroyed', 'max-junk', 'junk-ignore', 'keep-duplicates', 'keep-ship-shifts', 'keep-interacting',
  'output-gap', 'bait', 'threads', 'max-time', 'max-results', 'output-list', 'verbose', 'part', 'unique-output', 'lightcone',
  'lightcone-tight', 'resume-from', 'contact-filter', 'unique-recovery', 'find-oscillators', 'goal-survive', 'trivial-goals', 'goal-from', 'complete-hasslers', 'hassler-overlap', 'split-level', 'spaceship-cutoff', 'torus', 'fixed-cat', 'catalyst-zone',
  'no-catalyst-zone', 'keep-empty', 'torus-edge', 'layout', 'legend']);
const YES_NO = new Set(['keep-duplicates', 'keep-ship-shifts', 'keep-interacting', 'verbose', 'contact-filter', 'unique-recovery', 'trivial-goals', 'lightcone', 'lightcone-tight', 'hassler-overlap']);
const GOAL_CHIPS = [['Glider', 'bo$2bo$3o!'], ['Block', '2o$2o!'], ['Herschel', 'o$3o$obo$2bo!']];

/* ---------- state ---------- */
function defaultState() {
  return {
    rule: '', paste: '', sym: 'C1', patRaw: '', patDx: '0', patDy: '0', baits: [],
    cats: [], goals: [], maxJunk: '', junkIgnore: '', goalSurvive: '', goalFrom: 'contact', trivialGoals: false, hasslers: 'no',
    maxGen: '', numCat: '', stable: '', areas: [],
    startGen: '', lastGen: '', numTransparent: '', stopAfter: '', maxCatSize: '', fitW: '', fitH: '', alsoRle: '', alsoX: '0', alsoY: '0',
    output: '', outputList: '', fullReport: '', threads: '', maxTime: '', maxResults: '', part: '', outputGap: '',
    includes: [], keepDup: false, keepShipShifts: false, keepInteract: false, verbose: false, splitGap: '6', splitMerge: false, splitObjs: null,
    torus: '64', spaceshipCutoff: '', torusEdge: 'flag', contactFilter: false, uniqueRecovery: false, findOsc: false, lightconeOff: false,
    uniqueOutput: '', resumeFrom: '', splitLevel: '', fixed: [], extra: '', groupSet: {}
  };
}
function newCat() {
  // rel: forbidden/req/anti/locus x, y count from the catalyst RLE's top-left (see catCellsToFile)
  return {name: '', rle: '', maxActive: '20', sym: 'auto', autoOff: true, dx: '0', dy: '0', rel: true,
    forbidden: [], req: {rle: '', x: '0', y: '0'}, anti: {rle: '', x: '0', y: '0'}, locus: {rle: '', x: '0', y: '0'},
    transparent: false, mustinclude: false, checkRecovery: false, sacrificial: false, isBlinker: false, period: '',
    maxUses: '', groups: '', zone: {rle: '', x: '0', y: '0'}};
}
const newBait = () => ({rle: '', x: '0', y: '0', survive: '', absent: ''});
const newArea = mode => ({mode, x: '', y: '', w: '', h: ''});
const newGoal = type => ({type, gen: '', rle: '', dx: '0', dy: '0'});
const newFixed = () => ({rle: '', x: '0', y: '0', maxActive: '20', opts: ''});

// Fields built from these lists, one list per container in the page (see initStatic)
const GEN_FIELDS = [
  ['maxGen', 'Generations to simulate', 'max-gen', '250', 'How long each candidate is run.'],
  ['stable', 'Recovery time', 'stable-interval', '15', 'Generations every catalyst must stay intact at the end to count as recovered.'],
  ['startGen', 'First contact no earlier than', 'start-gen', '1', 'Generation of the first catalyst contact.'],
  ['lastGen', 'First contact no later than', 'last-gen', 'max-gen − 1', '']
];
const CAT_COUNT_FIELDS = [
  ['numCat', 'Catalysts per result', 'num-catalyst', '2', 'Exactly this many (1–5), or a range such as 1-3 for every count in it, plus their symmetric copies. Each extra catalyst multiplies the search time.', false],
  ['numTransparent', 'Transparent catalysts allowed', 'num-transparent', '100', 'Counts catalysts marked transparent.']
];
const WHERE_FIELDS = [
  ['spaceshipCutoff', 'Ignore spaceships farther than', 'spaceship-cutoff', '10', 'Cells from the rest of the reaction. No catalyst is placed for an escaped spaceship this far away ("off" to allow it).', false]
];
const RESULT_FIELDS = [
  ['stopAfter', 'Give up after a catalyst breaks', 'stop-after-cats-destroyed', 'never', 'Generations to keep checking goals after a catalyst fails.']
];
const OUTPUT_FIELDS = [
  ['output', 'Results file', 'output', 'results.rle', 'Solutions as one RLE, a row per outcome.', false],
  ['outputList', 'Text list of results', 'output-list', 'none', 'Each result as catalyst names and positions.', false],
  ['fullReport', 'Unfiltered results file', 'full-report', 'none', 'Every result, ignoring the goals in What counts as a result.', false],
  ['uniqueOutput', 'One square per outcome', 'unique-output', '<output>_unique.rle', 'File with the first result of each row, in a square grid.', false],
  ['sortBy', 'Order of results', 'sort-by', 'found', 'recovery, cells, catalysts, junk or frequency; several with commas, e.g. catalysts,recovery.', false],
  ['outputGap', 'Gap between results', 'output-gap', '10', 'Empty cells between results in the RLE.', true],
  ['maxCatSize', 'Results per output row', 'max-category-size', 'no limit', 'Further results with the same outcome are dropped.']
];
const RUN_FIELDS = [
  ['threads', 'CPU threads', 'threads', 'all cores', 'Same results, only faster.', true],
  ['maxTime', 'Time limit', 'max-time', 'none', 'Stops cleanly and saves: 90, 15m, 2h, 1d.', false],
  ['maxResults', 'Stop after this many results', 'max-results', 'no limit', '', true],
  ['part', 'Run one share of the search', 'part', 'whole search', 'K/N, e.g. 2/4 on the second of four computers.', false],
  ['resumeFrom', 'Resume a stopped run', 'resume-from', 'from the start', 'The number a stopped run printed (also in <file>.resume).', true],
  ['splitLevel', 'Thread sharing level', 'split-level', '1', '2 = threads share second-catalyst placements (helps many cores with few first placements).', true]
];
function fieldHTML([k, label, kw, ph, help, numeric]) {
  return `<label class="fld"><span class="lbl">${esc(label)} <code>${esc(kw)}</code></span>
    <input type="text" id="f-${k}" data-k="${k}" placeholder="${esc(ph)}" spellcheck="false"${numeric !== false ? ' inputmode="numeric"' : ''}>
    ${help ? `<small>${esc(help)}</small>` : ''}</label>`;
}

let S = defaultState();
let split = {objs: [], setups: [], pick: 0, islands: []};
let catCache = new Map();

function effRule() { return String(S.rule || '').replace(/\s+/g, '') || 'B3/S23'; }
function ruleOk() { return ruleTables(effRule()); }
function ruleIsotropic() { const rc = checkRule(effRule()); return !(rc.ok && /not isotropic/.test(rc.note || '')); }

function catInfo(rle) {
  const key = effRule() + '|' + rle;
  if (catCache.has(key)) return catCache.get(key);
  const cl = cleanRle(rle), d = decodeRle(cl.rle);
  const info = {error: cl.error, cells: d.cells, w: d.w, h: d.h, n: d.cells.length};
  if (d.cells.length) {
    const H = symGroup(d.cells);
    info.full = 8 / H.length; info.auto = autoChar(H);
    const R = ruleOk();
    try { info.cls = R.ok && d.cells.length < 2000 ? classifyObject(new Set(d.cells.map(c => c.join(','))), R, 64) : null; } catch (e) { info.cls = null; }
  }
  catCache.set(key, info);
  return info;
}
function catResolved(c) {
  const info = catInfo(cleanRle(c.rle).rle);
  const sym = c.sym === 'auto' ? (ruleIsotropic() ? info.auto || '.' : '.') : c.sym;
  const dx = c.autoOff ? String(-(info.w >> 1)) : tr(c.dx), dy = c.autoOff ? String(-(info.h >> 1)) : tr(c.dy);
  return {info, sym, dx, dy, tries: info.n ? orientCount(info.cells, sym) : 0};
}
function catLabel(c, i) { return c.name || 'Catalyst ' + (i + 1); }

/* ---------- catalyst groups (cat option group; keywords group-max, group-min, group-lines, group-zone) ---------- */
function catGroups(c) { return [...new Set(String(c.groups || '').split(/[\s,]+/).filter(Boolean))]; }
function usedGroups(S) { const s = new Set(); for (const c of S.cats) for (const g of catGroups(c)) s.add(g); return [...s]; }
const newGroup = () => ({max: '', min: '', lines: '', zones: []});
function groupOf(S, n) { S.groupSet = S.groupSet || {}; return S.groupSet[n] || (S.groupSet[n] = newGroup()); }
let groupsShown = null;
function renderGroups() {
  const names = usedGroups(S), key = names.join('\n');
  if (key === groupsShown) return;   // unchanged: keep focus in a field being typed
  groupsShown = key;
  const box = $('#groupLimits');
  if (!box) return;
  const inp = (n, gk, v, ph, lbl, kw) => `<label class="fld"><span class="lbl">${lbl} <code>${kw}</code></span><input type="text" data-group="${esc(n)}" data-gk="${gk}" value="${esc(v ?? '')}" inputmode="numeric" placeholder="${ph}"></label>`;
  box.innerHTML = `<h3 style="margin-bottom:4px">Catalyst groups <span class="opt">limits on the searched catalysts of each group, per result</span></h3>` +
    (names.length ? '<div class="list">' + names.map(n => {
      const g = groupOf(S, n);
      return `<div class="goal"><b style="flex:0 0 100%">${esc(n)}</b>
        ${inp(n, 'max', g.max, 'no limit', 'At most', 'group-max')}${inp(n, 'min', g.min, '0', 'At least', 'group-min')}${inp(n, 'lines', g.lines, 'no limit', 'Different cat lines at most', 'group-lines')}
        ${g.zones.map((z, zi) => `<div class="inline" style="flex:0 0 100%">
          <label class="fld grow"><span class="lbl">Must lie inside <code>group-zone</code></span><textarea rows="1" spellcheck="false" data-group="${esc(n)}" data-gk="zrle" data-zi="${zi}" placeholder="cells on the torus">${esc(z.rle)}</textarea></label>
          <label class="fld"><span class="lbl">x</span><input type="text" data-group="${esc(n)}" data-gk="zx" data-zi="${zi}" value="${esc(z.x)}" inputmode="numeric"></label>
          <label class="fld"><span class="lbl">y</span><input type="text" data-group="${esc(n)}" data-gk="zy" data-zi="${zi}" value="${esc(z.y)}" inputmode="numeric"></label>
          <button class="small danger" data-act="delGroupZone" data-group="${esc(n)}" data-zi="${zi}">Remove</button></div>`).join('')}
        <div class="btnrow" style="flex:0 0 100%"><button class="small" data-act="addGroupZone" data-group="${esc(n)}">Add a zone</button><span class="opt">Several zones of one group add up; a catalyst in several groups must satisfy each.</span></div></div>`;
    }).join('') + '</div>'
      : '<small class="hint">Give catalysts a group name (More options on a catalyst) to limit how many of them a result uses, require some, or keep them in an area.</small>');
}

/* ---------- building the file ---------- */
function build(S, forSetup) {
  const L = [], issues = [];
  const err = m => issues.push({t: 'err', m}), warn = m => issues.push({t: 'warn', m}), tip = m => issues.push({t: 'tip', m});
  const num = (kw, v, min = 0) => {
    v = tr(v); if (!v) return;
    if (!isInt(v) || +v < min) { err(kw + ': "' + v + '" must be a whole number' + (min > 0 ? ' of at least ' + min : '')); return; }
    L.push(kw + ' ' + v);
  };
  const rleOf = (raw, what) => { const c = cleanRle(raw); if (c.error) err(what + ': ' + c.error); return c.rle; };
  const fname = v => tr(v).replace(/\s+/g, '_');

  const rule = String(S.rule || '').replace(/\s+/g, '');
  const rc = checkRule(rule);
  if (!rc.ok) err('Rule: ' + rc.error);
  L.push('rule ' + (rule || 'B3/S23'));  // blank fields write CatForce's defaults, so the file shows them
  const T = TOR(), H = T / 2;
  if (T !== 64) L.push('torus ' + T);

  num('max-gen', tr(S.maxGen) || '250', 1); num('stable-interval', tr(S.stable) || '15');
  const ncRange = tr(S.numCat).match(/^(\d+)-(\d+)$/);
  if (ncRange) {
    if (+ncRange[1] < 1 || +ncRange[1] > +ncRange[2]) err('Catalysts per result: a range must look like 1-3 (smallest first, at least 1).');
    else L.push('num-catalyst ' + tr(S.numCat));
  } else num('num-catalyst', tr(S.numCat) || '2', 1);
  num('start-gen', S.startGen); num('last-gen', S.lastGen); num('num-transparent', S.numTransparent);
  num('stop-after-cats-destroyed', S.stopAfter); num('max-category-size', S.maxCatSize);
  const g = (v, d) => tr(v) === '' || !isInt(v) ? d : +v;
  const groupNames = usedGroups(S);
  if (groupNames.length > 8) err('Catalyst groups: CatForce allows at most 8 (' + groupNames.length + ' named).');
  for (const name of groupNames) {
    if (!/^[^\s#.]+$/.test(name)) { err('Group name "' + name + '" may not contain "#" or ".".'); continue; }
    const gs = (S.groupSet || {})[name] || newGroup(), out = [];
    for (const [k, kw] of [['max', 'group-max'], ['min', 'group-min'], ['lines', 'group-lines']]) {
      const v = tr(gs[k]); if (!v) continue;
      if (!isInt(v) || +v < 0) err('Group "' + name + '" ' + kw + ': must be a whole number.');
      else out.push(kw + ' ' + name + ' ' + v);
    }
    if (tr(gs.max) && tr(gs.min) && isInt(gs.max) && isInt(gs.min) && +gs.min > +gs.max) err('Group "' + name + '": at least (' + tr(gs.min) + ') is more than at most (' + tr(gs.max) + ').');
    if (tr(gs.min) && isInt(gs.min) && +gs.min > g(S.numCat.split('-').pop(), 2)) err('Group "' + name + '": at least ' + tr(gs.min) + ' is more than the catalysts per result.');
    for (const z of gs.zones || []) {
      const r = rleOf(z.rle, 'Group "' + name + '" zone'); if (!r) continue;
      if (!isInt(z.x) || !isInt(z.y)) err('Group "' + name + '" zone: x and y must be whole numbers.');
      else out.push('group-zone ' + name + ' ' + r + ' ' + tr(z.x) + ' ' + tr(z.y));
    }
    if (!out.length) err('Group "' + name + '" needs at least one setting (Catalysts → Catalyst groups).');
    L.push(...out);
  }
  const maxGen = g(S.maxGen, 250), startGen = g(S.startGen, 1), lastGen = g(S.lastGen, maxGen - 1), nc = ncRange ? +ncRange[2] : g(S.numCat, 2), stable = g(S.stable, 15);
  if (startGen > lastGen) warn('The first contact window is empty (start-gen ' + startGen + ' is after last-gen ' + lastGen + ').');
  if (nc > 5) err('num-catalyst: CatForce places at most 5 catalysts.');
  else if (nc >= 4) tip(nc + ' catalysts per result can take days. Try a smaller number first.');
  if (stable >= maxGen) warn('Recovery time (' + stable + ') must be shorter than the generations simulated (' + maxGen + ').');

  if (S.sym && S.sym !== 'C1') {
    if (!CHAIN[S.sym]) err('Unknown symmetry "' + S.sym + '".');
    L.push('symmetry ' + S.sym);
  }
  S.areas.forEach((r, i) => {
    const v = [r.x, r.y, r.w, r.h].map(tr);
    if (v.every(t => t === '')) return;
    const n = (r.mode === 'exclude' ? 'Excluded rectangle ' : 'Search rectangle ') + (i + 1);
    if (v.some(t => !isInt(t))) { err(n + ' needs four whole numbers: x, y, width, height.'); return; }
    if (+v[2] <= 0 || +v[3] <= 0) { err(n + ': width and height must be positive.'); return; }
    if (r.mode !== 'exclude' && (+v[0] < -H || +v[1] < -H || +v[0] + +v[2] > H || +v[1] + +v[3] > H)) warn(n + ' reaches past the edge of the torus (−' + H + ' to ' + (H - 1) + ').');
    L.push((r.mode === 'exclude' ? 'exclude-area ' : 'search-area ') + v.join(' '));
  });

  const pat = rleOf(S.patRaw, 'Active pattern');
  if (!pat || pat === '!') err('There is no active pattern yet (Starting pattern).');
  else if (!isInt(S.patDx) || !isInt(S.patDy)) err('The active pattern position must be whole numbers.');
  else L.push('pat ' + pat + ' ' + tr(S.patDx) + ' ' + tr(S.patDy));

  if (S.baits.length > 8) err('CatForce accepts at most 8 baits.');
  S.baits.forEach((b, i) => {
    const n = 'Bait ' + (i + 1), rle = rleOf(b.rle, n);
    if (!rle) { err(n + ' has no pattern.'); return; }
    if (!isInt(b.x) || !isInt(b.y)) { err(n + ': x and y must be whole numbers.'); return; }
    let line = 'bait ' + rle + ' ' + tr(b.x) + ' ' + tr(b.y);
    for (const k of ['survive', 'absent']) {
      const t = tr(b[k]); if (!t) continue;
      if (!/^\d+$/.test(t)) { err(n + ': ' + k + ' must be a whole number.'); return; }
      line += ' ' + k + ' ' + t;
    }
    L.push(line);
  });

  const also = rleOf(S.alsoRle, 'Always present');
  if (also) {
    if (!isInt(S.alsoX) || !isInt(S.alsoY)) err('Always present: x and y must be whole numbers.');
    else L.push('also-required ' + also + ' ' + tr(S.alsoX) + ' ' + tr(S.alsoY));
  }
  S.fixed.forEach((f, i) => {
    const n = 'Fixed catalyst ' + (i + 1), rle = rleOf(f.rle, n);
    if (!rle || rle === '!') { err(n + ' has no pattern.'); return; }
    if (!isInt(f.x) || !isInt(f.y)) { err(n + ': x and y must be whole numbers.'); return; }
    if (!isInt(f.maxActive) || +f.maxActive < 0) { err(n + ': "may be missing for" must be a whole number.'); return; }
    const ap = fixedAutoPeriod(f);
    L.push('fixed-cat ' + rle + ' ' + tr(f.x) + ' ' + tr(f.y) + ' ' + tr(f.maxActive) + (tr(f.opts) ? ' ' + tr(f.opts) : '') + (ap ? ' period ' + ap : ''));
    const cls = catInfo(rle).cls;
    if (cls && cls.type !== 'still' && cls.type !== 'osc') warn(n + ' is not stable in this rule (' + cls.label + '), so it can never recover.');
  });
  if (S.fixed.length && nc + S.fixed.length > 8) err('Catalysts per result plus fixed catalysts may be at most 8.');
  if (tr(S.fitW) || tr(S.fitH)) {
    if (!isInt(S.fitW) || !isInt(S.fitH)) err('Fit in width and height needs both numbers.');
    else L.push('fit-in-width-height ' + tr(S.fitW) + ' ' + tr(S.fitH));
  }

  // goals
  if (S.goals.length) L.push('', '# goal');
  S.goals.forEach((f, i) => {
    const n = 'Goal ' + (i + 1), rle = rleOf(f.rle, n), gen = tr(f.gen) || defaultGoalGen();
    if (!rle) { err(n + ' has no pattern.'); return; }
    if (!/^(\d+(-(\d+|max)(\/[1-9]\d*)?)?)(,\d+(-(\d+|max)(\/[1-9]\d*)?)?)*$/.test(gen)) { err(n + ': generation must be a number such as 60, a range such as 20-150 (or 20-max, or 20-150/4 for every 4th generation), or a list such as 21-150/8,23-150/8.'); return; }
    if (f.type === 'match' || f.type === 'matcho') { L.push('match ' + gen + ' ' + rle + (f.type === 'matcho' ? ' oriented' : '')); return; }
    if (!isInt(f.dx) || !isInt(f.dy)) { err(n + ': x and y must be whole numbers.'); return; }
    L.push(f.type + ' ' + gen + ' ' + rle + ' ' + tr(f.dx) + ' ' + tr(f.dy));
  });
  num('max-junk', S.maxJunk);
  if (tr(S.goalSurvive)) {
    if (/^auto$/i.test(tr(S.goalSurvive))) L.push('goal-survive auto');
    else num('goal-survive', S.goalSurvive);
  }
  if (S.goalFrom === 'success') L.push('goal-from success');
  else if (S.goalFrom && S.goalFrom !== 'contact') err('Start checking goals: unknown setting "' + S.goalFrom + '".');
  if (S.trivialGoals) L.push('trivial-goals yes');
  const ji = String(S.junkIgnore || '').split('\n').map(tr).filter(Boolean);
  ji.forEach((l, i) => {
    const t = l.split(/\s+/), n = 'Not counted as extra cells, line ' + (i + 1);
    if (t.length > 2 || (t.length === 2 && t[1] !== 'oriented')) { err(n + ': write an RLE, optionally followed by "oriented".'); return; }
    const rle = rleOf(t[0], n);
    if (!rle || rle === '!') { err(n + ' has no pattern.'); return; }
    L.push('junk-ignore ' + rle + (t[1] ? ' oriented' : ''));
  });
  if (ji.length && !tr(S.maxJunk)) warn('"Not counted as extra cells" only matters with "Allow extra cells" (max-junk) set.');
  if (/^MAP/i.test(tr(S.rule)) && S.goals.some(f => f.type === 'match')) tip('With a non-isotropic MAP rule, a goal usually only works as drawn: choose "appears anywhere, only as drawn" (match … oriented).');
  if (S.goals.length) tip('Goal searches also write ' + (tr(S.output) || 'results.rle').replace(/(\.[^.\/]*)?$/, '_history$1') + ': the same results in the History rule, with the goal cells in red.');
  if (!S.goals.length && !S.baits.length) tip('No goal (What counts as a result): every reaction where the catalysts recover is reported, including ones where the pattern just dies.');

  // output and running
  L.push('', 'output ' + (fname(S.output) || 'results.rle'));
  if (tr(S.outputList)) L.push('output-list ' + fname(S.outputList));
  if (tr(S.fullReport)) L.push('full-report ' + fname(S.fullReport));
  num('threads', S.threads);
  if (tr(S.maxTime)) { if (!/^\d+[smhd]?$/i.test(tr(S.maxTime))) err('Time limit must look like 90, 15m, 2h or 1d.'); else L.push('max-time ' + tr(S.maxTime)); }
  num('max-results', S.maxResults, 1);
  if (tr(S.part)) {
    const m = tr(S.part).match(/^(\d+)\/(\d+)$/);
    if (!m || +m[1] < 1 || +m[1] > +m[2]) err('Share of the search must look like 2/4 (K from 1 to N).');
    else L.push('part ' + tr(S.part));
  }
  num('output-gap', S.outputGap);
  if (tr(S.sortBy)) {
    const keys = tr(S.sortBy).split(',').map(tr);
    const bad = keys.find(k => !['found', 'recovery', 'cells', 'catalysts', 'junk', 'frequency'].includes(k));
    if (bad) err('Order of results: unknown key "' + bad + '" (use found, recovery, cells, catalysts, junk, frequency).');
    else L.push('sort-by ' + keys.join(','));
  }
  if (tr(S.uniqueOutput)) L.push('unique-output ' + fname(S.uniqueOutput));
  num('resume-from', S.resumeFrom);
  num('split-level', S.splitLevel, 1);
  if (tr(S.spaceshipCutoff)) {
    const v = tr(S.spaceshipCutoff);
    if (/^(off|no)$/i.test(v)) L.push('spaceship-cutoff off');
    else if (/^\d+$/.test(v)) L.push('spaceship-cutoff ' + v);
    else err('Ignore spaceships farther than: a whole number, or "off".');
  }
  if (S.torusEdge && S.torusEdge !== 'flag') L.push('torus-edge ' + S.torusEdge);
  if (S.contactFilter) L.push('contact-filter yes');
  if (S.uniqueRecovery) L.push('unique-recovery yes');
  if (S.findOsc) L.push('find-oscillators yes');
  if (S.hasslers === 'yes' || S.hasslers === 'only') L.push('complete-hasslers ' + S.hasslers);
  else if (S.hasslers && S.hasslers !== 'no') err('Complete hasslers: unknown setting "' + S.hasslers + '".');
  if (S.lightconeOff) L.push('lightcone no');
  if (S.keepDup) L.push('keep-duplicates yes');
  if (S.keepShipShifts) L.push('keep-ship-shifts yes');
  if (S.keepInteract) L.push('keep-interacting yes');
  if (S.verbose) L.push('verbose yes');
  const includes = S.includes.map(tr).filter(Boolean);
  includes.forEach(x => L.push('include ' + x));
  const extra = String(S.extra || '').split(/\r?\n/).map(tr).filter(Boolean);
  if (extra.length) L.push('', '# extra lines', ...extra);

  // catalysts
  if (!S.cats.length && !includes.length) err('Add at least one catalyst (Catalysts).');
  if (S.cats.length) L.push('', '# catalysts');
  let fewOrient = 0, longMissing = 0;
  S.cats.forEach((c, i) => {
    const n = catLabel(c, i), rle = rleOf(c.rle, n);
    if (!rle || rle === '!') { err(n + ' has no pattern.'); return; }
    const rs = catResolved(c), info = rs.info;
    if (!isInt(c.maxActive) || +c.maxActive < 0) { err(n + ': "may be missing for" must be a whole number.'); return; }
    if (!isInt(rs.dx) || !isInt(rs.dy)) { err(n + ': offset must be whole numbers.'); return; }
    if (!CHAR_TF[rs.sym]) { err(n + ': unknown orientation code "' + rs.sym + '".'); return; }
    let line = 'cat ' + rle + ' ' + tr(c.maxActive) + ' ' + rs.dx + ' ' + rs.dy + ' ' + rs.sym;
    // shift = true: x, y are from the catalyst's top-left; CatForce wants them in the frame
    // where that top-left sits at (dx, dy). zone is in torus coordinates and is not shifted.
    const xy = (kw, o, shift) => {
      const r2 = rleOf(o.rle, n + ' ' + kw); if (!r2) return '';
      if (!isInt(o.x) || !isInt(o.y)) { err(n + ' ' + kw + ': x and y must be whole numbers.'); return ''; }
      const x = +tr(o.x) + (shift ? +rs.dx : 0), y = +tr(o.y) + (shift ? +rs.dy : 0);
      return ' ' + kw + ' ' + r2 + ' ' + x + ' ' + y;
    };
    for (const f of c.forbidden) line += xy('forbidden', f, true);
    line += xy('required', c.req, true) + xy('antirequired', c.anti, true) + xy('locus', c.locus, true) + xy('zone', c.zone || {rle: ''}, false);
    for (const m of checkCatCells(c)) (m.t === 'err' ? err : m.t === 'warn' ? warn : tip)(n + ': ' + m.m);
    if (tr(c.maxUses)) { if (!isInt(c.maxUses) || +c.maxUses < 1) err(n + ': "at most" must be a whole number of at least 1.'); else line += ' max-uses ' + tr(c.maxUses); }
    for (const gname of catGroups(c)) line += ' group ' + gname;
    if (c.transparent) line += ' transparent';
    if (c.mustinclude) line += ' mustinclude';
    if (c.checkRecovery) line += ' check-recovery';
    if (c.sacrificial) line += ' sacrificial';
    if (c.isBlinker) line += ' any-phase';
    if (tr(c.period)) { if (!isInt(c.period) || +c.period < 1) err(n + ': period must be a positive whole number.'); else line += ' period ' + tr(c.period); }
    L.push(line);
    const cls = info.cls;
    if (cls && !c.sacrificial) {
      if (cls.type === 'osc' && !tr(c.period)) warn(n + ' oscillates with period ' + cls.period + '. Set its period (Catalysts) or it can never count as recovered.');
      else if (cls.type !== 'still' && cls.type !== 'osc') warn(n + ' is not stable in this rule (' + cls.label + '), so it can never recover.');
    }
    if (rs.tries < info.full) fewOrient++;
    if (+c.maxActive >= 50) longMissing++;
  });
  if (fewOrient) warn(fewOrient + ' catalyst' + (fewOrient > 1 ? 's are' : ' is') + ' only tried in some orientations. Use "Try every orientation" in Catalysts unless that is deliberate.');
  if (longMissing) tip(longMissing + ' catalyst' + (longMissing > 1 ? 's' : '') + ' may be missing for 50 or more generations, so a destroyed catalyst that happens to reform still counts. 10 to 30 is typical.');
  return {text: L.join('\n').replace(/^\n+/, '') + '\n', issues};
}
function defaultGoalGen() { const mg = isInt(S.maxGen) ? +S.maxGen : 250; return '1-' + mg; }


/* ---------- layout files (multi-state RLE, see CatForce README) ---------- */
// Decodes an RLE body: b/. = 0, o = 1, A..X = 1..24. Returns Map "x,y" -> state.
function decodeStates(body) {
  const cells = new Map(); let x = 0, y = 0, n = '';
  for (const ch of body) {
    if (/\s/.test(ch)) continue;
    if (/\d/.test(ch)) { n += ch; continue; }
    const k = n ? +n : 1; n = '';
    if (ch === '!') break;
    if (ch === '$') { y += k; x = 0; continue; }
    const v = ch === 'b' || ch === '.' ? 0 : ch === 'o' ? 1 : (ch >= 'A' && ch <= 'X') ? ch.charCodeAt(0) - 64 : -1;
    if (v < 0) throw new Error('unsupported character "' + ch + '" in the RLE');
    if (v) for (let i = 0; i < k; i++) cells.set((x + i) + ',' + y, v);
    x += k;
  }
  return cells;
}
const isRleHeader = t => /^\s*x\s*=/.test(t);
function comps8(cells) { // cells: array of [x,y]; 8-connected pieces
  const left = new Set(cells.map(c => c.join(','))), out = [];
  for (const start of cells) {
    const k0 = start.join(','); if (!left.has(k0)) continue;
    left.delete(k0); const comp = [], todo = [start];
    while (todo.length) {
      const [x, y] = todo.pop(); comp.push([x, y]);
      for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) { const k = (x + dx) + ',' + (y + dy); if (left.has(k)) { left.delete(k); todo.push([x + dx, y + dy]); } }
    }
    out.push(comp);
  }
  return out;
}
// RLE drawn from the corner (0,0), not cropped (so offsets keep their meaning)
function encodeRleFrom00(cells) {
  if (!cells.length) return '!';
  const set = new Set(cells.map(c => c.join(','))), x1 = Math.max(...cells.map(c => c[0])), y1 = Math.max(...cells.map(c => c[1]));
  let out = '', blank = 0;
  for (let y = 0; y <= y1; y++) {
    let row = '', x = 0;
    while (x <= x1) {
      const v = set.has(x + ',' + y); let n = 0;
      while (x <= x1 && set.has(x + ',' + y) === v) { n++; x++; }
      if (v || x <= x1) row += (n > 1 ? n : '') + (v ? 'o' : 'b');
    }
    row = row.replace(/\d*b$/, '');
    if (y > 0) blank++;
    if (row) { if (blank) out += (blank > 1 ? blank : '') + '$'; blank = 0; out += row; }
  }
  return out + '!';
}
function placedRle(cells) { const b = bbox(cells); return {rle: encodeRle(cells.map(([x, y]) => [x - b.x0, y - b.y0])), x: b.x0, y: b.y0}; }
const LAYOUT_ROLES = ['pat', 'zone', 'exclude', 'bait', 'required', 'fixed', 'fixed-whole', 'goal', 'keep-empty', 'ignore'];
function applyLegend(spec, roles) {
  for (const w of spec.trim().split(/\s+/)) {
    if (w === 'legend' || !w) continue;
    const m = w.match(/^(\d+)=([a-z-]+)((?::[^:\s]*)*)$/);
    if (!m) throw new Error('legend entry "' + w + '" must look like 4=goal');
    let kind = m[2];
    kind = {'catalyst-zone': 'zone', 'no-catalyst-zone': 'exclude', 'also-required': 'required', 'fixed-cat': 'fixed'}[kind] || kind;
    if (!LAYOUT_ROLES.includes(kind)) throw new Error('unknown legend role "' + kind + '"');
    roles[+m[1]] = {kind, args: m[3] ? m[3].slice(1).split(':') : []};
  }
}
// Layout RLE text -> keyword lines (same rules as CatForce's LayoutToLines)
function layoutToLines(text, outerLegend = []) {
  const kw = [], legends = [];
  let header = '', body = '', pos = null;
  for (const raw of text.split(/\r?\n/)) {
    const t = raw.trim(); if (!t) continue;
    if (/^#CXRLE/.test(t)) { const m = t.match(/Pos=(-?\d+),(-?\d+)/); if (m) pos = [+m[1], +m[2]]; }
    else if (/^#[Cc]/.test(t)) {
      const rest = t.slice(2).trim(), w = rest.split(/\s+/)[0];
      if (w === 'legend') legends.push(rest); else if (KEYWORDS.has(w)) kw.push(rest);
    } else if (t[0] === '#') continue;
    else if (!header && !body && isRleHeader(t)) header = t;
    else if (body.includes('!')) kw.push(t);
    else body += t;
  }
  const roles = {};
  applyLegend('1=pat 2=zone 3=bait 4=goal 5=fixed 6=keep-empty', roles);
  [...legends, ...outerLegend].forEach(l => applyLegend(l, roles));
  const cells = decodeStates(body);
  let w = 0, h = 0;
  for (const k of cells.keys()) { const [x, y] = k.split(',').map(Number); w = Math.max(w, x + 1); h = Math.max(h, y + 1); }
  const hf = key => { const m = header.match(new RegExp('(?:^|,)\\s*' + key + '\\s*=\\s*([^,]*)')); return m ? m[1].trim() : ''; };
  if (+hf('x')) w = Math.max(w, +hf('x')); if (+hf('y')) h = Math.max(h, +hf('y'));
  const [ox, oy] = pos || [-(w >> 1), -(h >> 1)];
  const out = [];
  const rule = hf('rule').replace(/(History|Super)$/i, '');
  if (rule) out.push('rule ' + rule);
  const byState = new Map();
  for (const [k, v] of cells) {
    if (!roles[v]) throw new Error('cells in state ' + v + ' have no meaning; add a legend line such as "#C legend ' + v + '=ignore"');
    const [x, y] = k.split(',').map(Number);
    if (!byState.has(v)) byState.set(v, []);
    byState.get(v).push([x + ox, y + oy]);
  }
  const unions = {};
  for (const [v, list] of [...byState].sort((a, b) => a[0] - b[0])) {
    const r = roles[v], a = i => r.args[i] || '';
    if (r.kind === 'ignore') continue;
    if (['pat', 'required', 'zone', 'exclude', 'keep-empty'].includes(r.kind)) { (unions[r.kind] = unions[r.kind] || []).push(...list); continue; }
    for (const comp of r.kind === 'fixed-whole' ? [list] : comps8(list)) {
      const p = placedRle(comp), at = ' ' + p.x + ' ' + p.y;
      if (r.kind === 'bait') out.push('bait ' + p.rle + at + (a(0) ? ' survive ' + a(0) : '') + (a(1) ? ' absent ' + a(1) : ''));
      else if (r.kind === 'fixed' || r.kind === 'fixed-whole') out.push('fixed-cat ' + p.rle + at + ' ' + (a(0) || '20') + (r.args.length > 1 ? ' ' + r.args.slice(1).join(' ') : ''));
      else if (r.kind === 'goal') out.push('andfilter ' + (a(0) || '1-max') + ' ' + p.rle + at);
    }
  }
  const names = {pat: 'pat', required: 'also-required', zone: 'catalyst-zone', exclude: 'no-catalyst-zone', 'keep-empty': 'keep-empty'};
  for (const k of Object.keys(names)) if (unions[k]) { const p = placedRle(unions[k]); out.push(names[k] + ' ' + p.rle + ' ' + p.x + ' ' + p.y); }
  return out.concat(kw);
}
// Keyword-file text with "#" end-of-line comments removed and "<<" RLE blocks filled in.
function preprocessIn(text) {
  const raw = text.split(/\r?\n/), out = [];
  for (let i = 0; i < raw.length; i++) {
    let line = raw[i];
    if (/^\s*[a-z]/i.test(line)) line = line.replace(/\s#.*$/, '');
    const t = line.trim().split(/\s+/), h = t.indexOf('<<');
    if (h > 0) {
      let body = '', closed = false;
      while (++i < raw.length) {
        const r = raw[i].trim();
        if (!r || r[0] === '#' || isRleHeader(r)) continue;
        body += r; if (r.includes('!')) { closed = true; break; }
      }
      if (!closed) throw new Error('the RLE after "' + line.trim() + '" has no closing "!"');
      const live = [...decodeStates(body)].filter(([, v]) => v % 2 === 1).map(([k]) => k.split(',').map(Number));
      t[h] = encodeRleFrom00(live);
      line = t.join(' ');
    }
    out.push(line);
  }
  return out.join('\n');
}
// True if the text is a layout (an RLE file) rather than a keyword file
function looksLikeLayout(text) {
  for (const raw of text.split(/\r?\n/)) { const t = raw.trim(); if (!t || t[0] === '#') continue; return isRleHeader(t); }
  return false;
}
// The current form as a layout file: pattern (state 1), baits (3) and fixed
// catalysts (5) drawn in LifeHistory states; everything else as "#C" lines.
// CatForce reads every island of a drawn bait or fixed catalyst as its own object,
// so they are drawn only if each is one island and no two touch.
function drawable(list) {
  const cells = list.map(fixedCells);
  return cells.every(c => comps8(c).length === 1) && comps8([].concat(...cells)).length === cells.length;
}
function layoutFromState() {
  const r = build(S), lines = r.text.split('\n');
  const drawn = [];
  const pat = patCellsAbs(); for (const c of pat) drawn.push([c, 1]);
  const kw = [], legend = [];
  const sameOpts = (list, f) => list.length && list.every(o => f(o) === f(list[0]));
  const baitsDrawn = sameOpts(S.baits, b => tr(b.survive) + ':' + tr(b.absent)) && drawable(S.baits);
  if (baitsDrawn) {
    for (const b of S.baits) { const d = decodeRle(cleanRle(b.rle).rle), bx = parseInt(b.x, 10) || 0, by = parseInt(b.y, 10) || 0; for (const [x, y] of d.cells) drawn.push([[x + bx, y + by], 3]); }
    const s0 = S.baits[0]; if (tr(s0.survive) || tr(s0.absent)) legend.push('3=bait:' + tr(s0.survive) + (tr(s0.absent) ? ':' + tr(s0.absent) : ''));
  }
  const fixedDrawn = sameOpts(S.fixed, f => tr(f.maxActive)) && S.fixed.every(f => !tr(f.opts) && !fixedAutoPeriod(f)) && drawable(S.fixed);   // options (and periods) can't go in a legend
  if (fixedDrawn) {
    for (const f of S.fixed) { const d = decodeRle(cleanRle(f.rle).rle), fx = parseInt(f.x, 10) || 0, fy = parseInt(f.y, 10) || 0; for (const [x, y] of d.cells) drawn.push([[x + fx, y + fy], 5]); }
    if (tr(S.fixed[0].maxActive) !== '20') legend.push('5=fixed:' + tr(S.fixed[0].maxActive));
  }
  for (const l of lines) {
    const w = l.trim().split(/\s+/)[0];
    if (!w || w[0] === '#' || w === 'rule' || w === 'pat') continue;
    if ((w === 'bait' && baitsDrawn) || (w === 'fixed-cat' && fixedDrawn)) continue;
    kw.push(l.trim());
  }
  if (!drawn.length) return {text: '', error: 'There is nothing to draw yet (no active pattern).'};
  const grid = new Map();
  for (const [[x, y], v] of drawn) if (!grid.has(x + ',' + y)) grid.set(x + ',' + y, v);
  const xs = [...grid.keys()].map(k => +k.split(',')[0]), ys = [...grid.keys()].map(k => +k.split(',')[1]);
  const x0 = Math.min(...xs), y0 = Math.min(...ys), w = Math.max(...xs) - x0 + 1, h = Math.max(...ys) - y0 + 1;
  const rows = [];
  for (let y = y0; y < y0 + h; y++) {
    let row = '', run = 0, cur = null;
    const flush = () => { if (run) row += (run > 1 ? run : '') + (cur ? String.fromCharCode(64 + cur) : '.'); };
    for (let x = x0; x < x0 + w; x++) { const v = grid.get(x + ',' + y) || 0; if (v !== cur) { flush(); cur = v; run = 0; } run++; }
    if (cur) flush();
    rows.push(row);
  }
  let body = '';
  for (let i = 0, blank = 0; i < rows.length; i++) {
    if (i > 0) blank++;
    if (rows[i]) { if (blank) body += (blank > 1 ? blank : '') + '$'; blank = 0; body += rows[i]; }
  }
  body += '!';
  const rule = (String(S.rule || '').replace(/\s+/g, '') || 'B3/S23') + 'History';
  const text = ['#C CatForce layout: state 1 (green) = active pattern, 3 (white) = bait, 5 = fixed catalyst.',
    ...(legend.length ? ['#C legend ' + legend.join(' ')] : []), ...kw.map(l => '#C ' + l),
    '#CXRLE Pos=' + x0 + ',' + y0, 'x = ' + w + ', y = ' + h + ', rule = ' + rule, ...(body.match(/.{1,70}/g) || [])].join('\n') + '\n';
  return {text, error: r.issues.some(i => i.t === 'err') ? 'The form still has errors (see the list below the file).' : ''};
}
// Fixed catalysts: the cat line with the same shape (any orientation) gives
// the name and "may be missing for"; otherwise 20.
const rleShapeKey = rle => { const d = decodeRle(cleanRle(rle).rle); return d.cells.length ? canonKey(d.cells) : ''; };
function fixedCatLine(rle) { const k = rleShapeKey(rle); return k ? S.cats.findIndex(c => rleShapeKey(c.rle) === k) : -1; }
function fixedMaxActive(rle) { const j = fixedCatLine(rle); return j >= 0 && tr(S.cats[j].maxActive) ? tr(S.cats[j].maxActive) : '20'; }
// CatForce treats a fixed-cat as a still life unless it has "period n", so an
// oscillating one could never count as recovered: write its period unless the
// options already set one (an explicit period overrides the detected one).
const hasPeriodOpt = opts => /(^|\s)period(\s|$)/.test(tr(opts));
function fixedAutoPeriod(f) {
  const rle = cleanRle(f.rle).rle, cls = rle && rle !== '!' ? catInfo(rle).cls : null;
  return cls && cls.type === 'osc' && !hasPeriodOpt(f.opts) ? cls.period : 0;
}
// options other than "period n" count from the top-left, so turning would move them
const fixedCellOpts = f => tr(String(f.opts || '').replace(/(^|\s)period\s+\S+/g, ' '));
function fixedCells(f) { const d = decodeRle(cleanRle(f.rle).rle), fx = parseInt(f.x, 10) || 0, fy = parseInt(f.y, 10) || 0; return d.cells.map(([x, y]) => [x + fx, y + fy]); }

// A result -> fixed catalysts: a line of the output-list file, or one result
// pasted as RLE (lined up with the active pattern).
function importResult(text) {
  const added = [], maxActiveFor = fixedMaxActive;
  if (/top-left \(/.test(text)) {
    const re = /(?:cat line \d+ \[([^\]]*)\] as (\S+)|fixed-cat \[([^\]]*)\]) top-left \((-?\d+),(-?\d+)\)/g;
    let m;
    while ((m = re.exec(text))) {
      const rle = m[2] || m[3], name = m[1] || m[3];
      added.push({rle: cleanRle(rle).rle, x: m[4], y: m[5], maxActive: maxActiveFor(name), opts: ''});
    }
    if (!added.length) return {error: 'No catalyst positions found in that line.'};
  } else {
    if (S.sym && S.sym !== 'C1') return {error: 'With a symmetry set, paste the line from the output-list file instead (an RLE also holds the symmetric copies).'};
    const cl = cleanRle(text); if (cl.error) return {error: cl.error};
    const got = decodeRle(cl.rle).cells, have = new Set(got.map(c => c.join(',')));
    const pat = patCellsAbs(); if (!pat.length) return {error: 'Set the active pattern first, so the result can be lined up with it.'};
    let t = null;
    for (const q of got) {
      const dx = q[0] - pat[0][0], dy = q[1] - pat[0][1];
      if (pat.every(([x, y]) => have.has((x + dx) + ',' + (y + dy)))) { t = [dx, dy]; break; }
    }
    if (!t) return {error: 'The active pattern was not found in that RLE. Paste exactly one result, as it starts.'};
    const known = new Set(pat.map(([x, y]) => (x + t[0]) + ',' + (y + t[1])));
    for (const b of S.baits) { const d = decodeRle(cleanRle(b.rle).rle), bx = parseInt(b.x, 10) || 0, by = parseInt(b.y, 10) || 0; for (const [x, y] of d.cells) known.add((x + bx + t[0]) + ',' + (y + by + t[1])); }
    const isl = splitComponents(got.filter(c => !known.has(c.join(','))));
    for (const g of groupIslands(isl, ruleOk())) {
      const p = placedRle([].concat(...g.map(k => isl[k])).map(([x, y]) => [x - t[0], y - t[1]]));
      added.push({rle: p.rle, x: String(p.x), y: String(p.y), maxActive: maxActiveFor(p.rle), opts: ''});
    }
    if (!added.length) return {error: 'That result has no catalysts besides the pattern.'};
  }
  S.fixed.push(...added);
  return {added: added.length};
}

/* ---------- reading an existing file ---------- */
function parseIn(text) {
  const st = defaultState(), ignored = [];
  text = looksLikeLayout(text) ? layoutToLines(text).join('\n') : preprocessIn(text);
  Object.assign(st, {maxGen: '', numCat: '', stable: '', output: '', patDx: '0', patDy: '0', rule: ''});
  const simple = {'max-gen': 'maxGen', 'start-gen': 'startGen', 'last-gen': 'lastGen', 'num-catalyst': 'numCat', 'num-transparent': 'numTransparent',
    'stable-interval': 'stable', 'stop-after-cats-destroyed': 'stopAfter', 'max-category-size': 'maxCatSize', 'output-gap': 'outputGap',
    'threads': 'threads', 'max-results': 'maxResults', 'max-time': 'maxTime', 'max-junk': 'maxJunk', 'part': 'part', 'symmetry': 'sym',
    'torus': 'torus', 'spaceship-cutoff': 'spaceshipCutoff', 'sort-by': 'sortBy', 'torus-edge': 'torusEdge', 'resume-from': 'resumeFrom', 'split-level': 'splitLevel'};
  const extra = [];
  const yes = v => !/^(no|false|0|off)$/i.test(v);
  for (const line of text.split(/\r?\n/)) {
    const t = line.trim().split(/\s+/), kw = t[0];
    if (!kw || !/^[a-z]/i.test(kw)) continue;
    if (t.length < 2) { ignored.push(line.trim()); continue; }
    if (simple[kw]) { st[simple[kw]] = t[1]; continue; }
    if (YES_NO.has(kw) && !/^(yes|true|on|1|no|false|off|0)$/i.test(t[1])) { ignored.push(line.trim() + ' (use yes or no)'); continue; }
    switch (kw) {
      case 'group-max': case 'group-min': case 'group-lines':   // a later line overrides, as in CatForce
        if (t.length >= 3) groupOf(st, t[1])[kw.slice(6)] = t[2]; else ignored.push(line.trim()); break;
      case 'group-zone':
        if (t.length >= 5) groupOf(st, t[1]).zones.push({rle: t[2], x: t[3], y: t[4]}); else ignored.push(line.trim()); break;
      case 'rule': st.rule = t.slice(1).join(''); break;
      case 'output': st.output = t.slice(1).join(' '); break;
      case 'output-list': st.outputList = t.slice(1).join(' '); break;
      case 'full-report': st.fullReport = t.slice(1).join(' '); break;
      case 'include': st.includes.push(t.slice(1).join(' ')); break;
      case 'keep-duplicates': st.keepDup = yes(t[1]); break;
      case 'keep-ship-shifts': st.keepShipShifts = yes(t[1]); break;
      case 'keep-interacting': st.keepInteract = yes(t[1]); break;
      case 'verbose': st.verbose = yes(t[1]); break;
      case 'contact-filter': st.contactFilter = yes(t[1]); break;
      case 'unique-recovery': st.uniqueRecovery = yes(t[1]); break;
      case 'find-oscillators': if (/^(yes|no|true|false|on|off|0|1)$/i.test(t[1])) st.findOsc = yes(t[1]); else extra.push(line.trim()); break;   // a period range stays as written
      case 'goal-survive': st.goalSurvive = t[1]; break;
      case 'goal-from': st.goalFrom = t[1]; break;
      case 'trivial-goals': st.trivialGoals = yes(t[1]); break;
      case 'complete-hasslers': st.hasslers = !yes(t[1]) ? 'no' : /^(yes|true|on)$/i.test(t[1]) ? 'yes' : t[1]; break;
      case 'lightcone': st.lightconeOff = !yes(t[1]); break;
      case 'unique-output': st.uniqueOutput = t.slice(1).join(' '); break;
      case 'fixed-cat':
        if (t.length >= 5) st.fixed.push({rle: t[1], x: t[2], y: t[3], maxActive: t[4], opts: t.slice(5).join(' ')});
        else extra.push(line.trim());
        break;
      case 'catalyst-zone': case 'no-catalyst-zone': case 'keep-empty': case 'lightcone-tight': case 'hassler-overlap': extra.push(line.trim()); break;
      case 'layout': ignored.push(line.trim() + ' (open the layout file itself instead)'); break;
      case 'search-area': case 'exclude-area':
        if (t.length >= 5) st.areas.push({mode: kw === 'exclude-area' ? 'exclude' : 'include', x: t[1], y: t[2], w: t[3], h: t[4]}); break;
      case 'pat': st.patRaw = t[1]; if (t.length > 3) { st.patDx = t[2]; st.patDy = t[3]; } break;
      case 'fit-in-width-height': st.fitW = t[1]; st.fitH = t[2] || ''; break;
      case 'also-required': st.alsoRle = t[1]; st.alsoX = t[2] || '0'; st.alsoY = t[3] || '0'; break;
      case 'filter': case 'andfilter': case 'orfilter':
        st.goals.push({type: kw === 'filter' ? 'andfilter' : kw, gen: t[1], rle: t[2] || '', dx: t[3] || '0', dy: t[4] || '0'}); break;
      case 'match': st.goals.push({type: t[3] === 'oriented' ? 'matcho' : 'match', gen: t[1], rle: t[2] || '', dx: '0', dy: '0'}); break;
      case 'junk-ignore': st.junkIgnore = (st.junkIgnore ? st.junkIgnore + '\n' : '') + t.slice(1).join(' '); break;
      case 'bait': {
        if (t.length < 4) { ignored.push(line.trim()); break; }
        const b = newBait(); b.rle = t[1]; b.x = t[2]; b.y = t[3];
        for (let k = 4; k < t.length; k++) { if (t[k] === 'survive') b.survive = t[++k] || ''; else if (t[k] === 'absent') b.absent = t[++k] || ''; }
        st.baits.push(b); break;
      }
      case 'cat': {
        const auto = t[3] === 'auto';
        if (t.length < (auto ? 5 : 6)) { ignored.push(line.trim()); break; }
        const c = newCat();
        c.rle = t[1]; c.maxActive = t[2];
        let i;
        if (auto) { c.autoOff = true; c.sym = t[4][0] === '@' ? '+' : t[4][0]; i = 5; }
        else { c.dx = t[3]; c.dy = t[4]; c.sym = t[5][0] === '@' ? '+' : t[5][0]; c.autoOff = false; i = 6; }
        // the file's option x, y are in the frame where the catalyst's top-left is at (dx, dy)
        const ox = auto ? 0 : parseInt(c.dx, 10) || 0, oy = auto ? 0 : parseInt(c.dy, 10) || 0;
        const rel = (a, b) => ({x: String((parseInt(a, 10) || 0) - ox), y: String((parseInt(b, 10) || 0) - oy)});
        while (i < t.length) {
          const w = t[i];
          if (w === 'forbidden') { c.forbidden.push({rle: t[i + 1] || '', ...rel(t[i + 2], t[i + 3])}); i += 4; }
          else if (w === 'required' || w === 'antirequired' || w === 'locus') {
            c[w === 'required' ? 'req' : w === 'antirequired' ? 'anti' : 'locus'] = {rle: t[i + 1] || '', ...rel(t[i + 2], t[i + 3])}; i += 4;
          }
          else if (w === 'period') { c.period = t[i + 1] || ''; i += 2; }
          else if (w === 'max-uses') { c.maxUses = t[i + 1] || ''; i += 2; }
          else if (w === 'group') { if (t[i + 1]) c.groups = (c.groups ? c.groups + ' ' : '') + t[i + 1]; i += 2; }
          else if (w === 'zone') { c.zone = {rle: t[i + 1] || '', x: t[i + 2] || '0', y: t[i + 3] || '0'}; i += 4; }
          else if (w === 'transparent') { c.transparent = true; i++; }
          else if (w === 'mustinclude') { c.mustinclude = true; i++; }
          else if (w === 'check-recovery') { c.checkRecovery = true; i++; }
          else if (w === 'sacrificial') { c.sacrificial = true; i++; }
          else if (w === 'any-phase' || w === 'isblinker') { c.isBlinker = true; i++; }
          else { ignored.push('catalyst option "' + w + '"'); i++; }
        }
        st.cats.push(c); break;
      }
      default: ignored.push(line.trim().slice(0, 60));
    }
  }
  st.extra = extra.join('\n');
  return {st, ignored};
}

/* ---------- rendering ---------- */
function cssVar(n) { return getComputedStyle(document.documentElement).getPropertyValue(n).trim(); }
function drawCells(cv, cells, color) {
  const ctx = cv.getContext('2d');
  ctx.clearRect(0, 0, cv.width, cv.height);
  if (!cells.length) return;
  const b = bbox(cells), sc = Math.max(2, Math.min(18, Math.floor((cv.width - 12) / Math.max(b.w, b.h))));
  const ox = Math.floor((cv.width - b.w * sc) / 2), oy = Math.floor((cv.height - b.h * sc) / 2);
  ctx.fillStyle = color || cssVar('--cell');
  for (const [x, y] of cells) ctx.fillRect(ox + (x - b.x0) * sc, oy + (y - b.y0) * sc, sc - (sc > 3 ? 1 : 0), sc - (sc > 3 ? 1 : 0));
}

function initStatic() {
  $('#f-sym').innerHTML = SYMS.map(([v, l]) => `<option value="${esc(v)}">${esc(l)}${v === 'C1' ? '' : '  (' + esc(v) + ')'}</option>`).join('');
  for (const [id, list] of [['#genFields', GEN_FIELDS], ['#catCountFields', CAT_COUNT_FIELDS], ['#whereFields', WHERE_FIELDS],
      ['#resultFields', RESULT_FIELDS], ['#outputFields', OUTPUT_FIELDS], ['#runFields', RUN_FIELDS]])
    $(id).innerHTML = list.map(fieldHTML).join('');
  // jump links: mark the section at the top of the window
  const links = $$('.jump a'), secs = links.map(a => $(a.getAttribute('href')));
  const mark = () => {
    let k = 0;
    secs.forEach((sec, i) => { if (sec.getBoundingClientRect().top < 80) k = i; });
    links.forEach((a, i) => a.classList.toggle('on', i === k));
  };
  addEventListener('scroll', mark, {passive: true}); mark();
}
function syncStatic() {
  $$('[data-k]').forEach(el => {
    if (el.closest('.list')) return;
    const v = getPath(S, el.dataset.k);
    if (el.type === 'checkbox') el.checked = !!v;
    else if (el.tagName === 'SELECT') {
      if (v && ![...el.options].some(o => o.value === v)) el.add(new Option(v + ' (not recognised)', v));
      el.value = v || el.options[0].value;
    } else el.value = v ?? '';
  });
  $('#f-includes').value = S.includes.join('\n');
}

function renderObjs() {
  const box = $('#objs');
  if (!split.objs.length) { box.innerHTML = ''; return; }
  const stable = split.objs.filter(o => o.info.type === 'still' || o.info.type === 'osc').length;
  box.innerHTML = (stable > 1 || (stable && split.objs.length > 1) ? `<div class="btnrow"><span class="opt">Continuing a partial? Set every still life and oscillator to:</span>
      <button class="small" data-act="stableRole" data-role="fixed">Fixed catalyst</button><button class="small" data-act="stableRole" data-role="bait">Bait</button></div>` : '') +
    (split.objs.length > 1 ? `<div class="btnrow"><span class="opt">Islands that belong together:</span><button class="small" data-act="joinObjs">Join ticked objects</button></div>` : '') +
    split.objs.map((o, k) => `
    <div class="obj" data-k="${k}">
      <canvas width="128" height="128" aria-hidden="true"></canvas>
      <div><label class="tick"><input type="checkbox" class="objTick"${o.tick ? ' checked' : ''}><b>Object ${k + 1}</b></label> <span class="opt">${o.cells.length} cells, ${o.w}×${o.h}</span><br><span class="opt">${esc(o.info.label)}</span>${o.isl.length > 1 ? `<br><span class="opt">${o.isl.length} islands</span> <button class="small" data-act="splitObj" data-i="${k}">Split</button>` : ''}</div>
      <select class="role" aria-label="Role of object ${k + 1}">
        <option value="pattern"${o.role === 'pattern' ? ' selected' : ''}>Active pattern</option>
        <option value="bait"${o.role === 'bait' ? ' selected' : ''}>Bait</option>
        <option value="also"${o.role === 'also' ? ' selected' : ''}>Always present</option>
        <option value="fixed"${o.role === 'fixed' ? ' selected' : ''}>Fixed catalyst</option>
        <option value="skip"${o.role === 'skip' ? ' selected' : ''}>Leave out</option>
      </select>
    </div>`).join('');
  $$('.obj', box).forEach(row => {
    const o = split.objs[+row.dataset.k];
    drawCells($('canvas', row), o.cells, o.role === 'bait' ? cssVar('--bait') : o.role === 'also' ? cssVar('--warn') : o.role === 'fixed' ? cssVar('--accent') : o.role === 'skip' ? cssVar('--axis') : cssVar('--cell'));
  });
}
function renderSetups() {
  const box = $('#setups'), N = split.setups.length;
  if (!split.objs.length) { box.innerHTML = ''; return; }
  box.innerHTML = (N < 2 ? '' : `<p class="hint">These objects form ${N} separate groups, so they make ${N} independent searches. The form shows the one you pick; you can also export all of them.</p>` +
    split.setups.map((st, i) => `<label class="setup${i === split.pick ? ' on' : ''}"><input type="radio" name="setupPick" value="${i}"${i === split.pick ? ' checked' : ''}>
      <span><b>Search ${i + 1}</b> · ${st.n} object${st.n > 1 ? 's' : ''} · ${st.baits.length} bait${st.baits.length === 1 ? '' : 's'}${st.fixed && st.fixed.length ? ' · ' + st.fixed.length + ' fixed' : ''}${st.pat ? '' : ' · <span class="warn">no active pattern</span>'}</span></label>`).join('')) +
    `<div class="inline">
      <label class="fld"><span class="lbl">Same search if closer than</span><input type="text" id="f-splitGap" data-k="splitGap" inputmode="numeric" value="${esc(S.splitGap)}"><small>cells apart</small></label>
      <label class="check" style="align-self:center"><input type="checkbox" id="f-splitMerge" data-k="splitMerge"${S.splitMerge ? ' checked' : ''}><span>Keep everything as one search</span></label>
    </div>
    ` + (N < 2 ? '' : `<div class="btnrow"><button id="copyAll" class="small">Copy all ${N} files</button><button id="saveAll" class="small" ${dl ? '' : 'hidden'}>Save all ${N} files</button><span id="allMsg" class="msg"></span></div>`);
}
function renderPatSummary() {
  const box = $('#patSummary');
  const pc = cleanRle(S.patRaw), pd = decodeRle(pc.rle);
  const rows = [];
  rows.push(pd.cells.length
    ? `<div class="row"><b>Active</b><span>${pd.cells.length} cells, ${pd.w}×${pd.h}, top-left at (${esc(S.patDx || 0)}, ${esc(S.patDy || 0)})</span></div>`
    : `<div class="row"><b>Active</b><span class="err">none yet: paste a pattern above</span></div>`);
  S.baits.forEach((b, i) => {
    const d = decodeRle(cleanRle(b.rle).rle);
    rows.push(`<div class="row"><b>Bait ${i + 1}</b><span>${d.cells.length} cells at (${esc(b.x)}, ${esc(b.y)})${tr(b.survive) ? ', must survive ' + esc(b.survive) + ' gens' : ''}</span></div>`);
  });
  box.innerHTML = rows.join('');
}
function renderBaits() {
  $('#baits').innerHTML = S.baits.map((b, i) => `
    <div class="goal" data-i="${i}">
      <label class="fld grow"><span class="lbl">Bait ${i + 1} <code>bait</code></span>
        <textarea data-k="baits.${i}.rle" data-rle="1" rows="2" spellcheck="false">${esc(b.rle)}</textarea></label>
      <label class="fld"><span class="lbl">x</span><input type="text" data-k="baits.${i}.x" value="${esc(b.x)}" inputmode="numeric"></label>
      <label class="fld"><span class="lbl">y</span><input type="text" data-k="baits.${i}.y" value="${esc(b.y)}" inputmode="numeric"></label>
      <label class="fld"><span class="lbl">Survive <code>survive</code></span><input type="text" data-k="baits.${i}.survive" value="${esc(b.survive)}" inputmode="numeric" placeholder="recovery time"></label>
      <label class="fld"><span class="lbl">Gone at least <code>absent</code></span><input type="text" data-k="baits.${i}.absent" value="${esc(b.absent)}" inputmode="numeric" placeholder="1"></label>
      <button class="small danger" data-act="delBait" data-i="${i}">Remove</button>
    </div>`).join('') || '<div class="empty">No baits.</div>';
}

// Fixed catalysts: one row each, with a thumbnail and controls to move,
// rotate and flip it.
let placing = null;     // a catalyst waiting for a click on the map: {rle, maxActive}
function renderFixedPlace() {
  if (placing && !S.cats[placing.from]) placing = null;
  const sel = S.cats.map((c, i) => [c, i]).filter(([c]) => decodeRle(cleanRle(c.rle).rle).cells.length);
  $('#fixedPlace').innerHTML = sel.length
    ? `<span class="opt">Place one on the map:</span>` + sel.map(([c, i]) => `<button class="chip${placing && placing.from === i ? ' on' : ''}" data-act="placeFixed" data-i="${i}">${esc(catLabel(c, i))}</button>`).join('') +
      (placing ? ` <span class="msg tip">Click the map where its centre goes (Esc cancels).</span>` : '')
    : '<span class="opt">Add catalysts above to place them here, or paste a partial as the starting pattern and set its catalysts to "Fixed catalyst".</span>';
}
function renderFixed() {
  renderFixedPlace();
  $('#fixed').innerHTML = S.fixed.map((f, i) => {
    const d = decodeRle(cleanRle(f.rle).rle), j = fixedCatLine(f.rle), opt = !!fixedCellOpts(f), ap = fixedAutoPeriod(f);
    const ni = comps8(d.cells).length;
    const tf = opt ? ' disabled title="Its options count from its top-left, so turning it would move them"' : '';
    return `
    <div class="fixedrow" data-i="${i}">
      <canvas width="128" height="128" aria-hidden="true"></canvas>
      <div class="fixed-main">
        <div class="cat-top"><label class="tick"><input type="checkbox" class="fixedTick" aria-label="Tick fixed catalyst ${i + 1} to join it"><span class="name">Fixed catalyst ${i + 1}</span></label><span class="dim">${j >= 0 ? esc(catLabel(S.cats[j], j)) + ' · ' : ''}${d.cells.length ? d.w + '×' + d.h : 'empty'}${ni > 1 ? ' · ' + ni + ' islands' : ''}${ap ? ' · p' + ap + ', writes period ' + ap : ''}</span><span class="spacer"></span>
          ${ni > 1 ? `<button class="small" data-act="splitFixed" data-i="${i}">Split</button>` : ''}
          <button class="small danger" data-act="delFixed" data-i="${i}">Remove</button></div>
        <div class="fixed-fields">
          <label class="fld"><span class="lbl">x</span><input type="text" data-k="fixed.${i}.x" value="${esc(f.x)}" inputmode="numeric"></label>
          <label class="fld"><span class="lbl">y</span><input type="text" data-k="fixed.${i}.y" value="${esc(f.y)}" inputmode="numeric"></label>
          <div class="nudge" role="group" aria-label="Move">
            <button class="small" data-act="nudgeFixed" data-i="${i}" data-dx="-1" data-dy="0" aria-label="Left">←</button><button class="small" data-act="nudgeFixed" data-i="${i}" data-dx="0" data-dy="-1" aria-label="Up">↑</button><button class="small" data-act="nudgeFixed" data-i="${i}" data-dx="0" data-dy="1" aria-label="Down">↓</button><button class="small" data-act="nudgeFixed" data-i="${i}" data-dx="1" data-dy="0" aria-label="Right">→</button>
          </div>
          <div class="nudge" role="group" aria-label="Turn">
            <button class="small" data-act="turnFixed" data-t="rot" data-i="${i}"${tf}>Rotate</button><button class="small" data-act="turnFixed" data-t="flipx" data-i="${i}"${tf}>Flip ↔</button><button class="small" data-act="turnFixed" data-t="flipy" data-i="${i}"${tf}>Flip ↕</button>
          </div>
          <label class="fld"><span class="lbl">May be missing for</span><input type="text" data-k="fixed.${i}.maxActive" value="${esc(f.maxActive)}" inputmode="numeric"></label>
        </div>
        <details${tr(f.opts) ? ' open' : ''}><summary>Pattern and options</summary>
          <div class="fixed-fields">
            <label class="fld grow"><span class="lbl">Pattern (RLE, top-left at x, y)</span><textarea data-k="fixed.${i}.rle" data-rle="1" data-re="fixed" rows="2" spellcheck="false">${esc(f.rle)}</textarea></label>
            <label class="fld grow"><span class="lbl">Catalyst options</span><input type="text" data-k="fixed.${i}.opts" data-re="fixed" value="${esc(f.opts || '')}" spellcheck="false" placeholder="required 2o$2o! 0 0 · period 2 · transparent">
              <small>Written after "may be missing for", as on a <code>cat</code> line; cell options count from the catalyst's top-left.</small></label>
          </div>
        </details>
      </div>
    </div>`;
  }).join('') || '<div class="empty">None: every catalyst is searched for.</div>';
  $('#joinFixed').hidden = S.fixed.length < 2;
  $$('#fixed .fixedrow').forEach(row => drawCells($('canvas', row), decodeRle(cleanRle(S.fixed[+row.dataset.i].rle).rle).cells, cssVar('--accent')));
}
// Rotate 90° clockwise or flip a fixed catalyst about its own centre.
function turnFixed(f, t) {
  const d = decodeRle(cleanRle(f.rle).rle); if (!d.cells.length) return;
  const b = bbox(d.cells), w = b.w, h = b.h;
  const map = {rot: ([x, y]) => [h - 1 - y, x], flipx: ([x, y]) => [w - 1 - x, y], flipy: ([x, y]) => [x, h - 1 - y]}[t];
  const cells = d.cells.map(c => map([c[0] - b.x0, c[1] - b.y0]));
  f.rle = encodeRle(cells);
  if (t === 'rot') { f.x = String((parseInt(f.x, 10) || 0) + ((w - h) >> 1)); f.y = String((parseInt(f.y, 10) || 0) + ((h - w) >> 1)); }
}
function renderLib() {
  const R = ruleOk();
  const have = new Set(S.cats.map(c => { const d = decodeRle(cleanRle(c.rle).rle); return d.cells.length ? canonKey(d.cells) : ''; }));
  $('#lib').innerHTML = LIB.map(([name, rle], i) => {
    const info = catInfo(rle), cls = info.cls;
    const ok = R.ok && cls && (cls.type === 'still' || cls.type === 'osc');
    const on = have.has(canonKey(info.cells));
    const sub = !ok ? 'unstable here' : cls.type === 'osc' ? 'p' + cls.period : '';
    return `<button class="chip${on ? ' on' : ''}" data-lib="${i}" ${ok && !on ? '' : 'disabled'} title="${esc(ok ? (on ? 'Already added' : 'Add ' + name) : name + ' is not a still life or oscillator in this rule')}">${esc(name)}${sub ? ' <span class="sub">' + esc(sub) + '</span>' : ''}</button>`;
  }).join('');
}
function canonKey(cells) { return OR.map(f => normKey(cells.map(f))).sort()[0]; }

function statusBadge(info) {
  const cls = info.cls;
  if (info.error) return `<span class="badge err">bad RLE</span>`;
  if (!info.n) return `<span class="badge warn">empty</span>`;
  if (!cls) return '';
  if (cls.type === 'still') return `<span class="badge ok">still life</span>`;
  if (cls.type === 'osc') return `<span class="badge ok">oscillator p${cls.period}</span>`;
  return `<span class="badge err">${esc(cls.label)}</span>`;
}
function subRow(path, o, label, i, j) {
  return `<div class="subrow"><textarea data-k="${path}.rle" data-rle="1" rows="1" spellcheck="false" aria-label="${esc(label)} pattern" placeholder="RLE">${esc(o.rle)}</textarea>
    <input type="text" data-k="${path}.x" value="${esc(o.x)}" aria-label="x" placeholder="x">
    <input type="text" data-k="${path}.y" value="${esc(o.y)}" aria-label="y" placeholder="y">
    ${j !== undefined ? `<button class="small danger" data-act="delForbid" data-i="${i}" data-j="${j}">Remove</button>` : '<span></span>'}</div>`;
}
function renderCats() {
  const openSet = new Set($$('#cats .cat details[open]').map(d => d.closest('.cat').dataset.i));
  let under = 0;
  $('#cats').innerHTML = S.cats.map((c, i) => {
    const rs = catResolved(c), info = rs.info, cls = info.cls;
    const unstable = info.n && cls && cls.type !== 'still' && cls.type !== 'osc' && !c.sacrificial;
    if (info.n && rs.tries < info.full) under++;
    const opts = [`<option value="auto"${c.sym === 'auto' ? ' selected' : ''}>Every orientation (${info.full || 1})</option>`]
      .concat(Object.keys(CHAR_NAMES).map(ch => {
        const k = info.n ? orientCount(info.cells, ch) : 1;
        return `<option value="${esc(ch)}"${c.sym === ch ? ' selected' : ''}>${esc(CHAR_NAMES[ch])}: ${k} of ${info.full || 1}  (${esc(ch)})</option>`;
      })).join('');
    let note = '';
    if (info.n && rs.tries < info.full) note += `<div class="cat-note warn">Only ${rs.tries} of its ${info.full} orientations are tried. <button class="small" data-act="autoSym" data-i="${i}">Try all ${info.full}</button></div>`;
    if (cls && cls.type === 'osc' && !tr(c.period)) note += `<div class="cat-note warn">It oscillates with period ${cls.period} but has no period set. <button class="small" data-act="setPeriod" data-i="${i}">Set period ${cls.period} and accept any phase</button></div>`;
    if (unstable) note += `<div class="cat-note err">Not stable in this rule, so it can never recover. Remove it or change the rule.</div>`;
    return `<div class="cat${unstable ? ' bad' : ''}" data-i="${i}">
      <canvas width="128" height="128" aria-hidden="true"></canvas>
      <div class="cat-main">
        <div class="cat-top"><span class="name">${esc(catLabel(c, i))}</span>${statusBadge(info)}<span class="dim">${info.w}×${info.h}</span><span class="spacer"></span>
          <button class="small" data-act="dupCat" data-i="${i}">Duplicate</button><button class="small danger" data-act="delCat" data-i="${i}">Remove</button></div>
        <div class="cat-fields">
          <label class="fld"><span class="lbl">Orientations</span><select data-k="cats.${i}.sym" data-re="cats" aria-label="Orientations">${opts}</select></label>
          <label class="fld narrow"><span class="lbl">May be missing for</span><input type="text" data-k="cats.${i}.maxActive" value="${esc(c.maxActive)}" inputmode="numeric" aria-describedby="ma-${i}"><small id="ma-${i}">generations in a row</small></label>
        </div>
        ${note}
        <details class="more"${openSet.has(String(i)) ? ' open' : ''}><summary>More options</summary><div class="body">
          <div class="inline">
            <label class="fld"><span class="lbl">Name</span><input type="text" data-k="cats.${i}.name" value="${esc(c.name)}" placeholder="Catalyst ${i + 1}"></label>
            <label class="fld grow"><span class="lbl">Pattern</span><textarea data-k="cats.${i}.rle" data-rle="1" data-re="cats" rows="2" spellcheck="false">${esc(c.rle)}</textarea></label>
          </div>
          <div class="inline">
            <label class="check" style="align-self:center"><input type="checkbox" data-k="cats.${i}.autoOff" data-re="cats"${c.autoOff ? ' checked' : ''}><span>Centre it automatically <small>top-left at ${esc(rs.dx)}, ${esc(rs.dy)}; the + on the grid is the point the search area applies to</small></span></label>
            ${c.autoOff ? '' : `<label class="fld"><span class="lbl">dx</span><input type="text" data-k="cats.${i}.dx" value="${esc(c.dx)}" inputmode="numeric"></label>
            <label class="fld"><span class="lbl">dy</span><input type="text" data-k="cats.${i}.dy" value="${esc(c.dy)}" inputmode="numeric"></label>`}
            <label class="fld"><span class="lbl">Period <code>period</code></span><input type="text" data-k="cats.${i}.period" value="${esc(c.period)}" inputmode="numeric" placeholder="1"></label>
            <label class="fld"><span class="lbl">At most per result <code>max-uses</code></span><input type="text" data-k="cats.${i}.maxUses" value="${esc(c.maxUses || '')}" inputmode="numeric" placeholder="no limit"></label>
            <label class="fld"><span class="lbl">Groups <code>group</code></span><input type="text" data-k="cats.${i}.groups" value="${esc(c.groups || '')}" spellcheck="false" placeholder="none"><small>names, separated by spaces</small></label>
          </div>
          <div class="checks">
            <label class="check"><input type="checkbox" data-k="cats.${i}.isBlinker"${c.isBlinker ? ' checked' : ''}><span>Accept any phase <code>any-phase</code><small>An oscillator counts as recovered in any of its phases.</small></span></label>
            <label class="check"><input type="checkbox" data-k="cats.${i}.sacrificial" data-re="cats"${c.sacrificial ? ' checked' : ''}><span>Sacrificial <code>sacrificial</code><small>Does not need to recover.</small></span></label>
            <label class="check"><input type="checkbox" data-k="cats.${i}.mustinclude"${c.mustinclude ? ' checked' : ''}><span>Required <code>mustinclude</code><small>Every result uses at least one catalyst marked this way.</small></span></label>
            <label class="check"><input type="checkbox" data-k="cats.${i}.transparent"${c.transparent ? ' checked' : ''}><span>Transparent <code>transparent</code><small>Counts toward "transparent catalysts allowed".</small></span></label>
            <label class="check"><input type="checkbox" data-k="cats.${i}.checkRecovery"${c.checkRecovery ? ' checked' : ''}><span>Check recovery time <code>check-recovery</code><small>It must recover in exactly "may be missing for" generations.</small></span></label>
          </div>
          <h3>Cells <span class="opt">click a cell to add or remove it</span></h3>
          ${cellEditorHTML(c, i, rs)}
          <p class="hint">Every x, y below counts from the catalyst's top-left cell, as on the grid above. The file gets them shifted by the centre offset (${esc(rs.dx)}, ${esc(rs.dy)}).</p>
          <h3>Must be hit first <span class="opt"><code>locus</code></span></h3>${subRow(`cats.${i}.locus`, c.locus, 'Locus')}
          <h3>Must stay as without the reaction <span class="opt"><code>required</code></span></h3>${subRow(`cats.${i}.req`, c.req, 'Required')}
          <h3>Must stay off <span class="opt"><code>antirequired</code></span></h3>${subRow(`cats.${i}.anti`, c.anti, 'Antirequired')}
          <h3>Forbidden nearby <span class="opt"><code>forbidden</code>: drop the result if this pattern ever appears here</span></h3>
          <div class="sub-rows">${c.forbidden.map((f, j) => subRow(`cats.${i}.forbidden.${j}`, f, 'Forbidden ' + (j + 1), i, j)).join('')}</div>
          <div class="btnrow"><button class="small" data-act="addForbid" data-i="${i}">Add a forbidden pattern</button></div>
          <h3>Only inside this area <span class="opt"><code>zone</code>: cells on the torus (x, y = top-left) the catalyst must lie within</span></h3>${subRow(`cats.${i}.zone`, c.zone || {rle: '', x: '0', y: '0'}, 'Zone')}
        </div></details>
      </div>
    </div>`;
  }).join('') || '<div class="empty">No catalysts yet. Click a common catalyst above or paste some.</div>';
  $$('#cats .cat').forEach(el => drawCatThumb(el));
  const fix = $('#orientFix'), longs = S.cats.filter(c => +c.maxActive >= 50).length, parts = [];
  if (under) parts.push(`<p><b>${under} catalyst${under > 1 ? 's are' : ' is'} only tried in some orientations.</b> A shape without symmetry has 8 orientations; CatForce only tries the ones its code allows. <button class="small" id="fixAll">Try every orientation for all</button></p>`);
  if (longs) parts.push(`<p><b>${longs} catalyst${longs > 1 ? 's' : ''} may be missing for 50 or more generations,</b> so a catalyst that is destroyed and happens to reform still counts. <button class="small" id="fixMissing">Set all to 20</button></p>`);
  fix.hidden = !parts.length;
  fix.innerHTML = parts.join('');
  renderLib(); renderFixedPlace();
}

/* ---------- catalyst cells: locus, required, antirequired ----------
   All in the catalyst's own frame: (0, 0) is the top-left of its RLE, x right, y down.
   CatForce's frame puts that top-left at (dx, dy), so the origin (0, 0) there is the
   cell (-dx, -dy) here: the point that search-area limits (marked + on the grid). */
const CELL_KINDS = {
  locus: {key: 'locus', kw: 'locus', label: 'Hit first', color: '--err', help: 'Reactions must touch these cells first.'},
  req: {key: 'req', kw: 'required', label: 'Keep as is', color: '--warn', help: 'Must match the catalyst on its own every generation: a live cell stays on (a dead one stays off).'},
  anti: {key: 'anti', kw: 'antirequired', label: 'Keep off', color: '--tip', help: 'Must stay dead every generation.'}
};
const paintMode = new Map(); // catalyst index -> 'locus' | 'req' | 'anti' (not saved)
function subCells(o) {
  if (!o || !tr(o.rle)) return [];
  const d = decodeRle(cleanRle(o.rle).rle), x = parseInt(o.x, 10) || 0, y = parseInt(o.y, 10) || 0;
  return d.cells.map(([a, b]) => [a + x, b + y]);
}
function setSubCells(c, key, L) {
  if (!L.length) { c[key] = {rle: '', x: '0', y: '0'}; return; }
  const bb = bbox(L);
  c[key] = {rle: encodeRle(L.map(([a, b]) => [a - bb.x0, b - bb.y0])), x: String(bb.x0), y: String(bb.y0)};
}
// Live cells of each phase (phase 0 = as drawn), for the period set or detected.
function catPhases(c) {
  const info = catInfo(cleanRle(c.rle).rle);
  if (!info.n) return [];
  let p = isInt(c.period) && +c.period > 0 ? +c.period : (info.cls && info.cls.type === 'osc' ? info.cls.period : 1);
  p = Math.min(p, 64);
  const key = 'phases|' + effRule() + '|' + cleanRle(c.rle).rle + '|' + p;
  if (catCache.has(key)) return catCache.get(key);
  const R = ruleOk(), out = [new Set(info.cells.map(q => q.join(',')))];
  if (R.ok) for (let k = 1; k < p; k++) out.push(stepCells(out[k - 1], R));
  catCache.set(key, out);
  return out;
}
function checkCatCells(c) {
  const msgs = [], ph = catPhases(c); if (!ph.length) return msgs;
  const live = ([x, y]) => ph.findIndex(P => P.has(x + ',' + y));
  const fmt = L => L.slice(0, 3).map(q => '(' + q[0] + ', ' + q[1] + ')').join(', ') + (L.length > 3 ? '…' : '');
  const badAnti = subCells(c.anti).filter(q => live(q) >= 0);
  if (badAnti.length) msgs.push({t: 'err', m: 'antirequired cell ' + fmt(badAnti) + ' is alive in the catalyst itself' + (ph.length > 1 ? ' (in some phase)' : '') + ', so every placement fails.'});
  const L = subCells(c.locus);
  if (L.length && !L.some(([x, y]) => { for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) if (live([x + a, y + b]) >= 0) return true; return false; }))
    msgs.push({t: 'warn', m: 'the locus is not next to any cell of the catalyst.'});
  const both = subCells(c.req).filter(([x, y]) => subCells(c.anti).some(q => q[0] === x && q[1] === y));
  if (both.length) msgs.push({t: 'warn', m: 'cell ' + fmt(both) + ' is both required and antirequired.'});
  return msgs;
}
function cellEditorHTML(c, i, rs) {
  const mode = paintMode.get(i) || 'locus';
  const btn = k => `<button class="small seg${mode === k ? ' on' : ''}" data-act="paintMode" data-i="${i}" data-mode="${k}" aria-pressed="${mode === k}"><i style="border-color:var(${CELL_KINDS[k].color})"></i>${esc(CELL_KINDS[k].label)} <code>${CELL_KINDS[k].kw}</code></button>`;
  const counts = Object.keys(CELL_KINDS).map(k => subCells(c[k]).length);
  return `<div class="celled">
    <canvas class="celled-cv" data-i="${i}" width="264" height="264" aria-label="Cell editor for ${esc(catLabel(c, i))}"></canvas>
    <div class="celled-side">
      <div class="btnrow">${Object.keys(CELL_KINDS).map(btn).join('')}</div>
      <small>${esc(CELL_KINDS[mode].help)}</small>
      <div class="celled-xy" data-i="${i}">Point at a cell to see its coordinates.</div>
      <div class="btnrow">${Object.keys(CELL_KINDS).map((k, j) => counts[j] ? `<button class="small danger" data-act="clearCells" data-i="${i}" data-mode="${k}">Clear ${esc(CELL_KINDS[k].label.toLowerCase())} (${counts[j]})</button>` : '').join('')}</div>
    </div></div>`;
}
// Grid shown by the editor: the catalyst (all phases) plus its marked cells, with a 2-cell margin.
function editorGeom(c, cv) {
  const ph = catPhases(c), pts = [];
  for (const P of ph) for (const k of P) pts.push(k.split(',').map(Number));
  for (const k of Object.keys(CELL_KINDS)) pts.push(...subCells(c[k]));
  const rs = catResolved(c); pts.push([-(+rs.dx), -(+rs.dy)]);
  const b = bbox(pts), m = 2, x0 = b.x0 - m, y0 = b.y0 - m, w = b.w + 2 * m, h = b.h + 2 * m;
  const sc = Math.max(4, Math.min(28, Math.floor(cv.width / Math.max(w, h))));
  return {x0, y0, w, h, sc, ox: Math.floor((cv.width - w * sc) / 2), oy: Math.floor((cv.height - h * sc) / 2), ph, rs};
}
function drawCellEditor(cv) {
  const c = S.cats[+cv.dataset.i]; if (!c) return;
  const ctx = cv.getContext('2d'); ctx.clearRect(0, 0, cv.width, cv.height);
  const info = catInfo(cleanRle(c.rle).rle); if (!info.n) return;
  const g = editorGeom(c, cv), px = x => g.ox + (x - g.x0) * g.sc, py = y => g.oy + (y - g.y0) * g.sc;
  ctx.strokeStyle = cssVar('--grid'); ctx.lineWidth = 1;
  for (let i = 0; i <= g.w; i++) { ctx.beginPath(); ctx.moveTo(px(g.x0 + i) + .5, py(g.y0)); ctx.lineTo(px(g.x0 + i) + .5, py(g.y0 + g.h)); ctx.stroke(); }
  for (let j = 0; j <= g.h; j++) { ctx.beginPath(); ctx.moveTo(px(g.x0), py(g.y0 + j) + .5); ctx.lineTo(px(g.x0 + g.w), py(g.y0 + j) + .5); ctx.stroke(); }
  // other phases faint, phase 0 (as drawn) solid
  ctx.fillStyle = cssVar('--ghost');
  for (let k = 1; k < g.ph.length; k++) for (const q of g.ph[k]) { const [x, y] = q.split(',').map(Number); if (!g.ph[0].has(q)) ctx.fillRect(px(x) + 2, py(y) + 2, g.sc - 3, g.sc - 3); }
  ctx.fillStyle = cssVar('--cell');
  for (const [x, y] of info.cells) ctx.fillRect(px(x) + 1, py(y) + 1, g.sc - 1, g.sc - 1);
  // the catalyst's top-left (0, 0) in this frame and CatForce's origin (+)
  ctx.strokeStyle = cssVar('--axis'); ctx.lineWidth = 1; ctx.setLineDash([3, 3]);
  ctx.strokeRect(px(0) + .5, py(0) + .5, info.w * g.sc, info.h * g.sc); ctx.setLineDash([]);
  const ox = -(+g.rs.dx), oy = -(+g.rs.dy), cx = px(ox) + g.sc / 2, cy = py(oy) + g.sc / 2, r = Math.max(3, g.sc / 2 - 1);
  ctx.strokeStyle = cssVar('--accent'); ctx.lineWidth = 2;
  ctx.beginPath(); ctx.moveTo(cx - r, cy); ctx.lineTo(cx + r, cy); ctx.moveTo(cx, cy - r); ctx.lineTo(cx, cy + r); ctx.stroke();
  // marks: locus = outline, required = inner square, antirequired = cross
  const L = subCells(c.locus), Q = subCells(c.req), A = subCells(c.anti);
  ctx.lineWidth = 2; ctx.strokeStyle = cssVar('--err');
  for (const [x, y] of L) ctx.strokeRect(px(x) + 1.5, py(y) + 1.5, g.sc - 2, g.sc - 2);
  ctx.strokeStyle = cssVar('--warn'); const in4 = Math.max(2, g.sc / 4);
  for (const [x, y] of Q) ctx.strokeRect(px(x) + in4, py(y) + in4, g.sc - 2 * in4, g.sc - 2 * in4);
  ctx.strokeStyle = cssVar('--tip');
  for (const [x, y] of A) { ctx.beginPath(); ctx.moveTo(px(x) + in4, py(y) + in4); ctx.lineTo(px(x + 1) - in4, py(y + 1) - in4); ctx.moveTo(px(x + 1) - in4, py(y) + in4); ctx.lineTo(px(x) + in4, py(y + 1) - in4); ctx.stroke(); }
}
function editorCell(cv, e) {
  const c = S.cats[+cv.dataset.i], g = editorGeom(c, cv), r = cv.getBoundingClientRect();
  const x = Math.floor(((e.clientX - r.left) * cv.width / r.width - g.ox) / g.sc) + g.x0, y = Math.floor(((e.clientY - r.top) * cv.height / r.height - g.oy) / g.sc) + g.y0;
  if (x < g.x0 || y < g.y0 || x >= g.x0 + g.w || y >= g.y0 + g.h) return null;
  return {c, g, x, y};
}
function describeCell(h) {
  const {c, g, x, y} = h, k = x + ',' + y, onIn = g.ph.findIndex(P => P.has(k));
  const marks = Object.keys(CELL_KINDS).filter(m => subCells(c[m]).some(q => q[0] === x && q[1] === y)).map(m => CELL_KINDS[m].kw);
  return `x ${x}, y ${y} from the top-left · in the file ${x + +g.rs.dx}, ${y + +g.rs.dy} · ` +
    (g.ph[0].has(k) ? 'catalyst cell' : onIn > 0 ? 'alive in phase ' + onIn : 'dead') + (marks.length ? ' · ' + marks.join(', ') : '');
}
function toggleCatCell(c, i, x, y) {
  const mode = paintMode.get(i) || 'locus', L = subCells(c[mode]), k = L.findIndex(q => q[0] === x && q[1] === y);
  if (k >= 0) L.splice(k, 1); else L.push([x, y]);
  setSubCells(c, mode, L);
  renderCats(); update();
}
function drawCatThumb(el) {
  const c = S.cats[+el.dataset.i], info = catInfo(cleanRle(c.rle).rle), cv = $('canvas', el);
  drawCells(cv, info.cells);
  const ed = $('.celled-cv', el); if (ed) drawCellEditor(ed);
  if (!info.n) return;
  const g = thumbGeom(cv, info.cells), ctx = cv.getContext('2d');
  const box = ([x, y], inset) => ctx.strokeRect(g.ox + (x - g.b.x0) * g.sc + inset, g.oy + (y - g.b.y0) * g.sc + inset, g.sc - 2 * inset, g.sc - 2 * inset);
  ctx.lineWidth = 2; ctx.strokeStyle = cssVar('--err'); subCells(c.locus).forEach(q => box(q, 1));
  ctx.strokeStyle = cssVar('--warn'); subCells(c.req).forEach(q => box(q, 3));
  ctx.strokeStyle = cssVar('--tip'); subCells(c.anti).forEach(q => box(q, 3));
}
function thumbGeom(cv, cells) {
  const b = bbox(cells), sc = Math.max(2, Math.min(18, Math.floor((cv.width - 12) / Math.max(b.w, b.h))));
  return {b, sc, ox: Math.floor((cv.width - b.w * sc) / 2), oy: Math.floor((cv.height - b.h * sc) / 2)};
}
document.addEventListener('click', e => {
  const ed = e.target.closest && e.target.closest('canvas.celled-cv');
  if (ed) { const h = editorCell(ed, e); if (h) toggleCatCell(h.c, +ed.dataset.i, h.x, h.y); return; }
  // the small thumbnail: same toggle, for cells on or next to the catalyst
  const cv = e.target.closest && e.target.closest('.cat > canvas'); if (!cv) return;
  const el = cv.closest('.cat'), i = +el.dataset.i, c = S.cats[i], info = catInfo(cleanRle(c.rle).rle); if (!info.n) return;
  const g = thumbGeom(cv, info.cells), r = cv.getBoundingClientRect();
  const x = Math.floor(((e.clientX - r.left) * cv.width / r.width - g.ox) / g.sc) + g.b.x0, y = Math.floor(((e.clientY - r.top) * cv.height / r.height - g.oy) / g.sc) + g.b.y0;
  if (x < g.b.x0 - 1 || y < g.b.y0 - 1 || x > g.b.x1 + 1 || y > g.b.y1 + 1) return;
  toggleCatCell(c, i, x, y);
});
document.addEventListener('pointermove', e => {
  const ed = e.target.closest && e.target.closest('canvas.celled-cv'); if (!ed) return;
  const out = $(`.celled-xy[data-i="${ed.dataset.i}"]`), h = editorCell(ed, e);
  if (out) out.textContent = h ? describeCell(h) : 'Point at a cell to see its coordinates.';
});

// What is under the pointer on the map, in torus coordinates (the ones every x, y in the file uses).
function mapReadout([x, y]) {
  const out = $('#mapXY'); if (!out) return;
  const k = x + ',' + y, what = [];
  if (patCellsAbs().some(([a, b]) => wrapT(a) === x && wrapT(b) === y)) what.push('active pattern');
  for (const bt of S.baits) { const d = decodeRle(cleanRle(bt.rle).rle), bx = parseInt(bt.x, 10) || 0, by = parseInt(bt.y, 10) || 0; if (d.cells.some(([a, b]) => wrapT(a + bx) === x && wrapT(b + by) === y)) { what.push('bait'); break; } }
  { const fi = S.fixed.findIndex(f => fixedCells(f).some(([a, b]) => wrapT(a) === x && wrapT(b) === y)); if (fi >= 0) what.push('fixed catalyst ' + (fi + 1)); }
  const rects = S.areas.map(r => ({mode: r.mode, v: [r.x, r.y, r.w, r.h].map(t => parseInt(t, 10))})).filter(r => r.v.every(Number.isFinite) && r.v[2] > 0 && r.v[3] > 0);
  const inR = r => x >= r.v[0] && x < r.v[0] + r.v[2] && y >= r.v[1] && y < r.v[1] + r.v[3], inc = rects.filter(r => r.mode !== 'exclude');
  if ((inc.length ? inc.some(inR) : (x >= -30 && x < 30 && y >= -30 && y < 30)) && !rects.some(r => r.mode === 'exclude' && inR(r))) what.push('catalyst centres allowed');
  out.textContent = 'x ' + x + ', y ' + y + (what.length ? ' · ' + what.join(', ') : '');
}
// Drag on the map to add a search rectangle (hold Shift to exclude); with a
// catalyst waiting to be placed, click to place it.
function placeAt(rle, [cx, cy]) {   // top-left that puts the pattern's centre on (cx, cy)
  const d = decodeRle(cleanRle(rle).rle); return [cx - (d.w >> 1), cy - (d.h >> 1)];
}
function drawGhost(cells) {
  const cv = $('#map'), ctx = cv.getContext('2d'), T = TOR(), H = T / 2, s = cv.width / T;
  ctx.globalAlpha = 0.55; ctx.fillStyle = cssVar('--accent');
  for (const [x, y] of cells) ctx.fillRect((wrapT(x) + H) * s, (wrapT(y) + H) * s, Math.max(1, s - 1), Math.max(1, s - 1));
  ctx.globalAlpha = 1;
}
function stopPlacing() { if (!placing) return; placing = null; renderFixedPlace(); drawMap(); }
(() => {
  const cv = document.getElementById('map'); let st = null;
  const cell = e => { const r = cv.getBoundingClientRect(), T = TOR(); return [Math.floor((e.clientX - r.left) / r.width * T) - T / 2, Math.floor((e.clientY - r.top) / r.height * T) - T / 2]; };
  cv.style.cursor = 'crosshair'; cv.style.touchAction = 'none';
  cv.addEventListener('pointerdown', e => {
    const c = cell(e);
    if (placing) {
      const [x, y] = placeAt(placing.rle, c);
      S.fixed.push(Object.assign(newFixed(), {rle: placing.rle, x: String(x), y: String(y), maxActive: placing.maxActive}));
      placing = null; renderFixed(); update(); return;   // stays at the click; fine-tune with the row's controls
    }
    st = {a: c, ex: e.shiftKey};
    cv.setPointerCapture(e.pointerId);
  });
  cv.addEventListener('pointermove', e => {
    const b = cell(e);
    if (!st) {
      mapReadout(b);
      if (placing) { drawMap(); const [x, y] = placeAt(placing.rle, b); drawGhost(decodeRle(cleanRle(placing.rle).rle).cells.map(([u, v]) => [u + x, v + y])); }
      return;
    }
    drawMap(); const T = TOR(), s = cv.width / T, ctx = cv.getContext('2d');
    ctx.strokeStyle = cssVar(st.ex ? '--err' : '--accent'); ctx.lineWidth = 2;
    ctx.strokeRect((Math.min(st.a[0], b[0]) + T / 2) * s, (Math.min(st.a[1], b[1]) + T / 2) * s, (Math.abs(b[0] - st.a[0]) + 1) * s, (Math.abs(b[1] - st.a[1]) + 1) * s);
  });
  cv.addEventListener('pointerleave', () => { if (placing && !st) drawMap(); });
  cv.addEventListener('pointerup', e => {
    if (!st) return; const b = cell(e), a = st.a;
    S.areas.push({mode: st.ex ? 'exclude' : 'include', x: String(Math.min(a[0], b[0])), y: String(Math.min(a[1], b[1])), w: String(Math.abs(b[0] - a[0]) + 1), h: String(Math.abs(b[1] - a[1]) + 1)});
    st = null; renderAreas(); update();
  });
  document.addEventListener('keydown', e => { if (e.key === 'Escape') stopPlacing(); });
})();

function renderGoals() {
  const label = {match: 'appears anywhere, in any orientation', matcho: 'appears anywhere, only as drawn', andfilter: 'is at this exact spot', orfilter: 'is at this exact spot (or another "one of" goal matches)'};
  $('#goals').innerHTML = S.goals.map((f, i) => `
    <div class="goal" data-i="${i}">
      <label class="fld"><span class="lbl">Goal ${i + 1}: this pattern…</span>
        <select data-k="goals.${i}.type" data-re="goals">${Object.entries(label).map(([v, l]) => `<option value="${v}"${f.type === v ? ' selected' : ''}>${esc(l)}</option>`).join('')}</select></label>
      <label class="fld grow"><span class="lbl">Pattern</span><textarea data-k="goals.${i}.rle" data-rle="1" rows="2" spellcheck="false" placeholder="RLE">${esc(f.rle)}</textarea>
        <span class="chips">${GOAL_CHIPS.map(([n, r]) => `<button class="chip" data-fill="${i}" data-rle="${esc(r)}">${esc(n)}</button>`).join('')}<button class="chip" data-fill="${i}" data-rle="@pat">The active pattern</button></span></label>
      <label class="fld"><span class="lbl">At generation(s)</span><input type="text" data-k="goals.${i}.gen" value="${esc(f.gen)}" placeholder="${esc(defaultGoalGen())}">
        <small>A single number, or a range such as 20-150 (20-max = to the last generation; 20-150/4 = only 20, 24, 28, …), or a comma-separated list of ranges, any of which will do. A range is only checked once every catalyst has been hit.</small></label>
      ${f.type === 'match' || f.type === 'matcho' ? '' : `<label class="fld"><span class="lbl">x</span><input type="text" data-k="goals.${i}.dx" value="${esc(f.dx)}" inputmode="numeric"></label>
      <label class="fld"><span class="lbl">y</span><input type="text" data-k="goals.${i}.dy" value="${esc(f.dy)}" inputmode="numeric"></label>`}
      <button class="small danger" data-act="delGoal" data-i="${i}">Remove</button>
    </div>`).join('') || '<div class="empty">No goal: any reaction where the catalysts recover counts.</div>';
}

function renderAreas() {
  $('#areas').innerHTML = S.areas.map((r, i) => `
    <div class="area" data-i="${i}">
      <select data-k="areas.${i}.mode" aria-label="Include or exclude"><option value="include"${r.mode !== 'exclude' ? ' selected' : ''}>Include</option><option value="exclude"${r.mode === 'exclude' ? ' selected' : ''}>Exclude</option></select>
      <input type="text" data-k="areas.${i}.x" value="${esc(r.x)}" inputmode="numeric" placeholder="x" aria-label="x">
      <input type="text" data-k="areas.${i}.y" value="${esc(r.y)}" inputmode="numeric" placeholder="y" aria-label="y">
      <input type="text" data-k="areas.${i}.w" value="${esc(r.w)}" inputmode="numeric" placeholder="width" aria-label="width">
      <input type="text" data-k="areas.${i}.h" value="${esc(r.h)}" inputmode="numeric" placeholder="height" aria-label="height">
      <button class="small danger" data-act="delArea" data-i="${i}">Remove</button>
    </div>`).join('') || '<div class="empty">CatForce default: x −30 to 29, y −30 to 29.</div>';
}

function patCellsAbs() {
  const d = decodeRle(cleanRle(S.patRaw).rle), dx = parseInt(S.patDx, 10) || 0, dy = parseInt(S.patDy, 10) || 0;
  return d.cells.map(([x, y]) => [x + dx, y + dy]);
}
function drawMap() {
  const cv = $('#map'), ctx = cv.getContext('2d'), T = TOR(), H = T / 2, s = cv.width / T;
  $('#mapSize').textContent = T + ' × ' + T + ' torus';
  ctx.clearRect(0, 0, cv.width, cv.height);
  const rects = S.areas.map(r => ({mode: r.mode, v: [r.x, r.y, r.w, r.h].map(t => parseInt(t, 10))})).filter(r => r.v.every(Number.isFinite) && r.v[2] > 0 && r.v[3] > 0);
  const inc = rects.filter(r => r.mode !== 'exclude'), exc = rects.filter(r => r.mode === 'exclude');
  const inR = (r, x, y) => x >= r.v[0] && x < r.v[0] + r.v[2] && y >= r.v[1] && y < r.v[1] + r.v[3];
  ctx.fillStyle = cssVar('--area');
  for (let x = -H; x < H; x++) for (let y = -H; y < H; y++) {
    const ok = (inc.length ? inc.some(r => inR(r, x, y)) : (x >= -30 && x < 30 && y >= -30 && y < 30)) && !exc.some(r => inR(r, x, y));
    if (ok) ctx.fillRect((x + H) * s, (y + H) * s, s, s);
  }
  ctx.strokeStyle = cssVar('--grid'); ctx.lineWidth = 1;
  for (let i = 0; i <= T; i += 8) { ctx.beginPath(); ctx.moveTo(i * s + .5, 0); ctx.lineTo(i * s + .5, cv.height); ctx.moveTo(0, i * s + .5); ctx.lineTo(cv.width, i * s + .5); ctx.stroke(); }
  ctx.strokeStyle = cssVar('--axis');
  ctx.beginPath(); ctx.moveTo(H * s + .5, 0); ctx.lineTo(H * s + .5, cv.height); ctx.moveTo(0, H * s + .5); ctx.lineTo(cv.width, H * s + .5); ctx.stroke();
  const pat = patCellsAbs(), key = c => wrapT(c[0]) + ',' + wrapT(c[1]), own = new Set(pat.map(key));
  const sym = CHAIN[S.sym] ? S.sym : 'C1';
  const dot = (x, y) => ctx.fillRect((wrapT(x) + H) * s, (wrapT(y) + H) * s, Math.max(1, s - 1), Math.max(1, s - 1));
  ctx.fillStyle = cssVar('--ghost');
  for (const c of symExpand(pat, sym)) if (!own.has(key(c))) dot(c[0], c[1]);
  ctx.fillStyle = cssVar('--bait');
  for (const b of S.baits) { const d = decodeRle(cleanRle(b.rle).rle), bx = parseInt(b.x, 10) || 0, by = parseInt(b.y, 10) || 0; for (const [x, y] of d.cells) dot(x + bx, y + by); }
  ctx.fillStyle = cssVar('--cell');
  for (const [x, y] of pat) dot(x, y);
  // fixed catalysts, with their symmetric copies
  ctx.fillStyle = cssVar('--accent');
  for (const f of S.fixed) for (const [x, y] of symExpand(fixedCells(f), sym)) dot(x, y);
  // "Always present" (also-required) cells: yellow outline
  const ad = decodeRle(cleanRle(S.alsoRle).rle), ax = parseInt(S.alsoX, 10) || 0, ay = parseInt(S.alsoY, 10) || 0;
  ctx.strokeStyle = cssVar('--warn'); ctx.lineWidth = 1.5;
  for (const [x, y] of ad.cells) ctx.strokeRect((wrapT(x + ax) + H) * s + .75, (wrapT(y + ay) + H) * s + .75, s - 1.5, s - 1.5);
}

function symNote() {
  const box = $('#symMsg'), sym = S.sym;
  if (!sym || sym === 'C1' || !CHAIN[sym]) { box.textContent = ''; return; }
  const pat = patCellsAbs(); if (!pat.length) { box.textContent = ''; return; }
  const k = c => wrapT(c[0]) + ',' + wrapT(c[1]), own = new Set(pat.map(k));
  const all = symExpand(pat, sym), extra = all.filter(c => !own.has(k(c)));
  if (!extra.length) { box.className = 'msg ok'; box.textContent = 'The pattern is already symmetric about this centre.'; return; }
  const touch = extra.some(([x, y]) => { for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) if (own.has(k([x + dx, y + dy]))) return true; return false; });
  box.className = 'msg ' + (touch ? 'warn' : 'tip');
  box.textContent = touch
    ? 'The symmetric copy touches the pattern, so the search starts from the combined ' + all.length + '-cell shape on the map. If that is not what you meant, move the pattern (edit by hand below) or pick another symmetry.'
    : 'The search starts from the pattern plus its symmetric copy (' + all.length + ' cells), shown on the map.';
}

let saveTimer = null;
function update() {
  const r = build(S);
  $('#out').value = r.text;
  const order = {err: 0, warn: 1, tip: 2};
  const list = r.issues.slice().sort((a, b) => order[a.t] - order[b.t]);
  $('#issues').innerHTML = list.length ? list.map(i => `<li class="${i.t}"><span>${esc(i.m)}</span></li>`).join('')
    : '<li class="okline"><span class="ok">Ready to run.</span></li>';
  const rc = checkRule(S.rule), rm = $('#ruleMsg');
  rm.className = 'msg ' + (rc.ok ? 'ok' : 'err');
  rm.textContent = rc.ok ? rc.note[0].toUpperCase() + rc.note.slice(1) + '.' : rc.error[0].toUpperCase() + rc.error.slice(1) + '.';
  $$('[data-rule]').forEach(b => b.classList.toggle('on', b.dataset.rule.toLowerCase() === String(S.rule).replace(/\s+/g, '').toLowerCase()));
  const fn = tr($('#fname').value) || 'search.txt';
  $('#runCheck').textContent = './CatForce ' + fn + ' --check';
  $('#runGo').textContent = './CatForce ' + fn;
  const pm = tr(S.part).match(/^(\d+)\/(\d+)$/), out0 = (tr(S.output) || 'results.rle').replace(/\.[^.\/]*$/, '');
  $('#runMerge').hidden = !pm;
  if (pm) $('#runMerge').querySelector('code').textContent = './CatForce ' + fn + ' --merge ' +
    Array.from({length: +pm[2]}, (_, k) => out0 + '_part' + (k + 1) + 'of' + pm[2] + '.cfdata').join(' ');
  renderPatSummary(); symNote(); drawMap(); renderGroups();
  clearTimeout(saveTimer);
  saveTimer = setTimeout(() => { try { localStorage.setItem('catforce-gen-v2', JSON.stringify({S, fname: $('#fname').value})); } catch (e) {} }, 400);
}
function renderAll() { groupsShown = null; syncStatic(); renderObjs(); renderSetups(); renderBaits(); renderCats(); renderFixed(); renderGoals(); renderAreas(); update(); }

/* ---------- islands that form one object ---------- */
const keySet = cells => new Set(cells.map(c => c.join(',')));
function classifyCells(cells, R) { try { return classifyObject(keySet(cells), R); } catch (e) { return {type: 'other', label: 'could not be simulated'}; } }
const isStable = info => info.type === 'still' || info.type === 'osc';
// Finest grouping of `parts` (cell lists) whose groups, run separately, give the
// same `gens` generations as everything run together. Returns arrays of indices.
function independentGroups(parts, R, gens) {
  let groups = parts.map((_, i) => [i]);
  for (;;) {
    let cur = groups.map(g => keySet([].concat(...g.map(i => parts[i])))), all = keySet([].concat(...parts)), touch = null;
    for (let t = 0; t < gens && !touch; t++) {
      const next = cur.map(c => stepCells(c, R)), whole = stepCells(all, R), sum = new Set();
      for (const c of next) for (const k of c) sum.add(k);
      const diff = [...whole].filter(k => !sum.has(k)).concat([...sum].filter(k => !whole.has(k)));
      if (diff.length) touch = diff.map(k => { const [x, y] = k.split(',').map(Number); return cur.map((c, i) => i).filter(i => cur[i].has(k) || NOFFS.some(([dx, dy]) => cur[i].has((x + dx) + ',' + (y + dy)))); });
      cur = next; all = whole;
    }
    if (!touch) return groups;
    const to = groups.map((_, i) => i), find = i => to[i] === i ? i : (to[i] = find(to[i]));
    for (const t of touch) for (const i of t) to[find(i)] = find(t[0]);
    const m = new Map();
    groups.forEach((g, i) => { const r = find(i); m.set(r, (m.get(r) || []).concat(g)); });
    groups = [...m.values()];
  }
}
// Sets of `parts` that together are exactly a cat line's shape, in any orientation.
function catLineGroups(parts, R) {
  const owner = new Map(), used = new Set(), out = [];
  parts.forEach((c, i) => c.forEach(p => owner.set(p.join(','), i)));
  const shapes = S.cats.map(c => decodeRle(cleanRle(c.rle).rle).cells).filter(c => comps8(c).length > 1).sort((a, b) => b.length - a.length);
  for (const sh of shapes) for (const f of OR) {
    const t = sh.map(f);
    for (const [k, i0] of owner) {
      if (used.has(i0)) continue;
      const [x, y] = k.split(',').map(Number), dx = x - t[0][0], dy = y - t[0][1], hit = new Set();
      if (!t.every(([a, b]) => { const i = owner.get((a + dx) + ',' + (b + dy)); if (i === undefined || used.has(i)) return false; hit.add(i); return true; })) continue;
      const g = [...hit];
      if (g.length < 2 || g.reduce((n, i) => n + parts[i].length, 0) !== t.length || !isStable(classifyCells([].concat(...g.map(i => parts[i])), R))) continue;
      g.forEach(i => used.add(i)); out.push(g);
    }
  }
  return out;
}
// Islands -> objects (arrays of island indices): the shape of a cat line, or
// islands that are stable only together. A still life or oscillator is never
// joined into an oscillator, because that is what a hassler with its catalysts
// looks like.
function groupIslands(isl, R) {
  if (!R.ok) return isl.map((_, i) => [i]);
  const out = catLineGroups(isl, R), info = isl.map(c => classifyCells(c, R));
  const rest = () => { const u = new Set([].concat(...out)); return isl.map((_, i) => i).filter(i => !u.has(i)); };
  const cellsOf = g => [].concat(...g.map(i => isl[i]));
  const ids = rest();
  for (const g of independentGroups(ids.map(i => isl[i]), R, 1).map(g => g.map(k => ids[k]))) {
    if (g.length < 2) continue;
    const c = classifyCells(cellsOf(g), R);
    if (c.type === 'still' || (c.type === 'osc' && !g.some(i => info[i].type === 'still'))) out.push(g);
  }
  // oscillators drawn in a phase where their islands do not touch yet
  for (let gap = 1; gap <= 3; gap++) {
    const un = rest().filter(i => !isStable(info[i]));
    for (const cl of clusterObjects(un.map(i => bbox(isl[i])), gap)) {
      const g = cl.map(k => un[k]), cells = cellsOf(g);
      if (g.length < 2 || cells.length > 400) continue;
      const c = classifyCells(cells, R);
      if (c.type === 'osc') for (const h of independentGroups(g.map(i => isl[i]), R, c.period)) if (h.length > 1) out.push(h.map(k => g[k]));
    }
  }
  return out.concat(rest().map(i => [i])).map(g => g.sort((a, b) => a - b)).sort((a, b) => a[0] - b[0]);
}

/* ---------- starting pattern: split a pasted pattern into objects ---------- */
function makeObj(isl, role) {
  isl = isl.slice().sort((a, b) => a - b);
  const cells = [].concat(...isl.map(i => split.islands[i])), b = bbox(cells), info = classifyCells(cells, ruleOk());
  return {isl, cells, info, w: b.w, h: b.h, role: role || (isStable(info) ? 'bait' : 'pattern')};
}
// Joins the objects at these indices of split.objs
function joinObjs(ks) {
  const parts = ks.map(k => split.objs[k]), roles = new Set(parts.map(o => o.role));
  const o = makeObj([].concat(...parts.map(p => p.isl)), roles.size === 1 ? parts[0].role : roles.has('fixed') ? 'fixed' : '');
  const edited = editedMax(parts);
  split.objs = split.objs.filter((_, k) => !ks.includes(k)).concat(o).sort((a, b) => a.isl[0] - b.isl[0]);
  recomputeSetups(true);
  setMax([o], edited);
}
// A "may be missing for" typed into the fixed rows of these objects survives a join or split
function editedMax(objs) { return S.fixed.filter(f => pasted(f) && objs.some(o => o.isl[0] === f.src) && isInt(f.maxActive) && f.maxActive !== f.m0).map(f => +f.maxActive); }
function setMax(objs, vals) {
  if (!vals.length) return;
  for (const f of S.fixed) if (pasted(f) && objs.some(o => o.isl[0] === f.src)) f.maxActive = String(Math.max(...vals));
  renderFixed(); update();
}
function splitObj(k) {
  const o = split.objs[k], edited = editedMax([o]), parts = o.isl.map(i => Object.assign(makeObj([i], o.role), {apart: true}));
  split.objs.splice(k, 1, ...parts);
  split.objs.sort((a, b) => a.isl[0] - b.isl[0]);
  recomputeSetups(true);
  setMax(parts, edited);
}
// Joins or splits rows of the fixed list. Rows from the pasted pattern go through
// its objects (rows of older drafts have no src and count as added by hand).
const pasted = f => f.fromPaste && f.src !== undefined;
const movedRow = f => f.rle !== f.rle0 || +f.x !== f.x0 || +f.y !== f.y0;
function joinFixed(rows) {
  const fs = rows.map(i => S.fixed[i]);
  if (fs.length < 2) return 'Tick at least two fixed catalysts first.';
  if (fs.some(fixedCellOpts)) return 'Clear their catalyst options first: cell options count from each catalyst\'s own top-left.';
  const ks = fs.map(f => pasted(f) ? split.objs.findIndex(o => o.isl[0] === f.src) : -1);
  if (ks.every(k => k >= 0)) {
    if (fs.some(movedRow)) return 'These were moved or turned after pasting. Join them under Starting pattern, which puts them back where they were pasted.';
    joinObjs(ks); return '';
  }
  if (fs.some(pasted)) return 'Some of these come from the starting pattern and some do not, so they cannot be joined.';
  const p = placedRle([...keySet([].concat(...fs.map(fixedCells)))].map(k => k.split(',').map(Number)));
  const hi = Math.max(...fs.map(f => parseInt(f.maxActive, 10) || 0));
  S.fixed[rows[0]] = Object.assign(newFixed(), {rle: p.rle, x: String(p.x), y: String(p.y), maxActive: String(hi)});
  S.fixed = S.fixed.filter((_, i) => i === rows[0] || !rows.includes(i));
  return '';
}
function splitFixed(i) {
  const f = S.fixed[i];
  if (fixedCellOpts(f)) return 'Clear its catalyst options first: cell options count from its top-left.';
  if (pasted(f)) {
    const k = split.objs.findIndex(o => o.isl[0] === f.src);
    if (k < 0 || movedRow(f) || split.objs[k].isl.length < 2) return 'This one was moved, turned or edited after pasting. Split it under Starting pattern, which puts it back where it was pasted.';
    splitObj(k); return '';
  }
  S.fixed.splice(i, 1, ...comps8(fixedCells(f)).map(c => { const p = placedRle(c); return Object.assign(newFixed(), {rle: p.rle, x: String(p.x), y: String(p.y), maxActive: f.maxActive}); }));
  return '';
}
function analysePaste(apply) {
  const msg = $('#pasteMsg'); msg.className = 'msg'; msg.textContent = '';
  const raw = S.paste || '';
  if (!raw.trim()) { split = {objs: [], setups: [], pick: 0, islands: []}; S.splitObjs = null; renderObjs(); renderSetups(); return; }
  const cl = cleanRle(raw);
  if (cl.error && looksLikeLayout(raw) && /[A-X.]/.test(raw.replace(/^[#x].*$/gm, ''))) { msg.className = 'msg err'; msg.textContent = 'This is a multi-state layout file. Open it with "Open a file" at the top instead.'; return; }
  if (cl.error) { msg.className = 'msg err'; msg.textContent = 'This does not look like an RLE: ' + cl.error + '.'; return; }
  let ruleNote = '';
  if (cl.rule && apply && cl.rule.replace(/\s/g, '').toLowerCase() !== String(S.rule).replace(/\s/g, '').toLowerCase()) {
    S.rule = cl.rule; $('#f-rule').value = S.rule; catCache = new Map(); renderCats();
    ruleNote = 'Rule set to ' + cl.rule + ' from the pattern header. ';
  }
  const R = ruleOk();
  if (!R.ok) { msg.className = 'msg err'; msg.textContent = 'Fix the rule in Rule and board first (' + R.error + ').'; return; }
  const cells = decodeRle(cl.rle).cells;
  if (!cells.length) { msg.className = 'msg err'; msg.textContent = 'The pattern has no live cells.'; return; }
  if (cells.length > 5000) { msg.className = 'msg err'; msg.textContent = 'That pattern is too big to analyse here (' + cells.length + ' cells).'; return; }
  split.islands = splitComponents(cells);
  const kept = !apply && S.splitObjs && S.splitObjs.paste === raw ? S.splitObjs : null;   // a reopened draft keeps its joins and roles
  if (kept) split.objs = kept.objs.map(o => Object.assign(makeObj(o.isl, o.role), {apart: o.apart}));
  else {
    split.objs = groupIslands(split.islands, R).map(g => makeObj(g));
    if (!split.objs.some(o => o.role === 'pattern')) split.objs[0].role = 'pattern';
  }
  split.pick = kept ? kept.pick : 0;
  if (apply) S.fixed = S.fixed.filter(f => !f.fromPaste);
  const n = split.objs.length, ni = split.islands.length;
  msg.className = 'msg ok';
  msg.textContent = ruleNote + n + ' object' + (n > 1 ? 's' : '') + ' found' + (ni > n ? ' (' + ni + ' islands)' : '') + '. Change a role below if the guess is wrong.';
  recomputeSetups(apply);
}
function recomputeSetups(apply) {
  split.setups = makeSetups(split.objs, Math.max(0, parseInt(S.splitGap, 10) || 0), !!S.splitMerge);
  if (split.pick >= split.setups.length) split.pick = 0;
  if (apply && split.setups.length) applySetup(S, split.setups[split.pick]);
  keepSplit();
  renderObjs(); renderSetups(); renderBaits(); renderFixed(); syncStatic(); update();
}
function keepSplit() { S.splitObjs = {paste: S.paste, pick: split.pick, objs: split.objs.map(o => ({isl: o.isl, role: o.role, apart: !!o.apart}))}; }
function applySetup(st, setup) {
  st.patRaw = setup.pat ? setup.pat.rle : '';
  st.patDx = setup.pat ? String(setup.pat.x) : '0';
  st.patDy = setup.pat ? String(setup.pat.y) : '0';
  st.baits = setup.baits.map(b => Object.assign(newBait(), {rle: b.rle, x: String(b.x), y: String(b.y)}));
  st.alsoRle = setup.also ? setup.also.rle : ''; st.alsoX = setup.also ? String(setup.also.x) : '0'; st.alsoY = setup.also ? String(setup.also.y) : '0';
  // fixed catalysts from the paste replace earlier ones from a paste, keeping
  // edits made to the same one (rle0, x0, y0, m0: as pasted); others stay
  const old = st.fixed.filter(f => f.fromPaste);
  st.fixed = st.fixed.filter(f => !f.fromPaste).concat((setup.fixed || []).map(f => {
    const n = Object.assign(newFixed(), {rle: f.rle, x: String(f.x), y: String(f.y), maxActive: fixedMaxActive(f.rle), fromPaste: true, src: f.src, rle0: f.rle, x0: f.x, y0: f.y});
    n.m0 = n.maxActive;
    const o = old.find(o => o.src === f.src && o.rle0 === f.rle);
    if (o) {
      n.rle = o.rle; n.opts = o.opts;
      if (isInt(o.x)) n.x = String(f.x + +o.x - o.x0);
      if (isInt(o.y)) n.y = String(f.y + +o.y - o.y0);
      if (o.maxActive !== o.m0) n.maxActive = o.maxActive;
    }
    return n;
  }));
}
function suffixName(name, k) { const m = String(name).match(/^(.*?)(\.[A-Za-z0-9]+)?$/); return m[1] + '_' + k + (m[2] || ''); }
function allSetupFiles() {
  return split.setups.map((st, i) => {
    const S2 = JSON.parse(JSON.stringify(S));
    applySetup(S2, st);
    for (const f of ['output', 'outputList', 'fullReport']) if (tr(S2[f]) || f === 'output') S2[f] = suffixName(tr(S2[f]) || 'results.rle', i + 1);
    const base = tr($('#fname').value) || 'search.txt';
    return {name: suffixName(base, i + 1), text: build(S2).text};
  });
}

/* ---------- catalysts ---------- */
function addCatalyst(rle, name) {
  const info = catInfo(rle);
  if (!info.n) return 'empty';
  const key = canonKey(info.cells);
  if (S.cats.some(c => { const d = decodeRle(cleanRle(c.rle).rle); return d.cells.length && canonKey(d.cells) === key; })) return 'dup';
  const c = newCat(); c.rle = rle; c.name = name || '';
  if (info.cls && info.cls.type === 'osc') { c.period = String(info.cls.period); c.isBlinker = true; }
  S.cats.push(c);
  return 'ok';
}
function pasteCatalysts() {
  const txt = $('#catPaste').value, m = $('#catPasteMsg');
  if (!txt.trim()) { m.className = 'msg err'; m.textContent = 'Paste something first.'; return; }
  let added = 0, dup = 0;
  if (/^\s*cat\s/m.test(txt)) {
    const r = parseIn(txt.split(/\r?\n/).filter(l => /^\s*cat\s/.test(l)).join('\n'));
    for (const c of r.st.cats) { S.cats.push(c); added++; }
  } else {
    const cl = cleanRle(txt);
    if (cl.error) { m.className = 'msg err'; m.textContent = cl.error; return; }
    const comps = splitComponents(decodeRle(cl.rle).cells);
    const groups = $('#catPasteWhole').checked ? [comps.map((_, k) => k)] : clusterObjects(comps.map(bbox), 1);
    for (const g of groups) {
      const cells = [].concat(...g.map(k => comps[k])), b = bbox(cells);
      const r = addCatalyst(encodeRle(cells.map(([x, y]) => [x - b.x0, y - b.y0])));
      if (r === 'ok') added++; else if (r === 'dup') dup++;
    }
  }
  m.className = 'msg ' + (added ? 'ok' : 'warn');
  m.textContent = 'Added ' + added + ' catalyst' + (added === 1 ? '' : 's') + (dup ? '; ' + dup + ' repeat' + (dup > 1 ? 's' : '') + ' skipped' : '') + '.';
  if (added) $('#catPaste').value = '';
  renderCats(); update();
}

/* ---------- loading ---------- */
function loadState(st, opts = {}) {
  S = Object.assign(defaultState(), st);
  if (st && st.groupMax) { for (const [n, v] of Object.entries(st.groupMax)) if (!(S.groupSet || {})[n]) groupOf(S, n).max = v; delete S.groupMax; }
  // Older drafts: imported cat lines (explicit dx, dy) kept the file's coordinates; cells
  // clicked on the thumbnail were already relative to the top-left. Convert the former.
  for (const c of S.cats) if (!c.rel) {
    if (!c.autoOff) {
      const ox = parseInt(c.dx, 10) || 0, oy = parseInt(c.dy, 10) || 0;
      const mv = o => o && tr(o.rle) ? {...o, x: String((parseInt(o.x, 10) || 0) - ox), y: String((parseInt(o.y, 10) || 0) - oy)} : o;
      c.forbidden = (c.forbidden || []).map(mv); c.req = mv(c.req); c.anti = mv(c.anti); c.locus = mv(c.locus);
    }
    c.rel = true;
  }
  split = {objs: [], setups: [], pick: 0, islands: []};
  catCache = new Map();
  $('#exampleNote').hidden = !opts.example;
  renderAll();
  if (S.paste) analysePaste(false);
}
const EXAMPLE = (() => {
  const st = defaultState();
  Object.assign(st, {
    rule: 'B3/S23', paste: 'x = 3, y = 4, rule = B3/S23\no$3o$obo$2bo!', patRaw: 'o$3o$obo$2bo!', patDx: '-1', patDy: '-2',
    maxGen: '100', numCat: '2', stable: '15', output: 'herschel.rle', maxTime: '2h',
    goals: [{type: 'match', gen: '20-100', rle: 'o$3o$obo$2bo!', dx: '0', dy: '0'}]
  });
  for (const n of ['Block', 'Eater 1', 'Beehive', 'Tub', 'Boat', 'Snake']) {
    const c = newCat(); c.name = n; c.rle = LIB.find(l => l[0] === n)[1]; st.cats.push(c);
  }
  return st;
})();

/* ---------- events ---------- */
let pasteTimer = null;
document.addEventListener('input', e => {
  const el = e.target;
  if (el.id === 'f-includes') { S.includes = el.value.split('\n'); update(); return; }
  if (el.id === 'fname') { update(); return; }
  if (el.dataset && el.dataset.gk) {
    const gs = groupOf(S, el.dataset.group), gk = el.dataset.gk;
    if (gk[0] === 'z') gs.zones[+el.dataset.zi][gk === 'zrle' ? 'rle' : gk.slice(1)] = el.value; else gs[gk] = el.value;
    update(); return;
  }
  const k = el.dataset && el.dataset.k; if (!k) return;
  setPath(S, k, el.type === 'checkbox' ? el.checked : el.value);
  if (k === 'paste') { clearTimeout(pasteTimer); pasteTimer = setTimeout(() => analysePaste(true), 350); return; }
  if (k === 'rule') { catCache = new Map(); renderCats(); }
  if (k === 'splitGap' || k === 'splitMerge') { recomputeSetups(true); return; }
  if (el.type === 'checkbox' || el.tagName === 'SELECT') {
    if (el.dataset.re === 'cats') renderCats();
    if (el.dataset.re === 'goals') renderGoals();
    if (el.dataset.re === 'all') { renderAll(); return; }
  }
  update();
});
document.addEventListener('change', e => {
  const el = e.target;
  if (el.classList.contains('role')) { split.objs[+el.closest('.obj').dataset.k].role = el.value; recomputeSetups(true); return; }
  if (el.classList.contains('objTick')) { split.objs[+el.closest('.obj').dataset.k].tick = el.checked; return; }
  if (el.name === 'setupPick') { split.pick = +el.value; keepSplit(); applySetup(S, split.setups[split.pick]); renderSetups(); renderBaits(); renderFixed(); syncStatic(); update(); return; }
  if (el.dataset && el.dataset.rle && el.dataset.k) {      // tidy a pasted Golly RLE once editing finishes
    const c = cleanRle(el.value);
    if (c.rle && !c.error && c.rle !== el.value) { el.value = c.rle; setPath(S, el.dataset.k, c.rle); }
    if (el.dataset.re === 'cats') renderCats();
    if (el.dataset.re === 'fixed') renderFixed();
    update();
  }
  if (el.dataset && el.dataset.re === 'fixed' && !el.dataset.rle) { renderFixed(); update(); }
});
document.addEventListener('click', async e => {
  const b = e.target.closest('button'); if (!b) return;
  const i = b.dataset.i !== undefined ? +b.dataset.i : -1;
  if (b.dataset.rule) { S.rule = b.dataset.rule; $('#f-rule').value = S.rule; catCache = new Map(); renderCats(); update(); return; }
  if (b.dataset.lib !== undefined) { const [n, r] = LIB[+b.dataset.lib]; addCatalyst(r, n); renderCats(); update(); return; }
  if (b.dataset.quad) {
    const H = TOR() / 2, q = b.dataset.quad; // tl tr bl br
    S.areas.push({mode: 'exclude', x: String(q[1] === 'l' ? -H : 0), y: String(q[0] === 't' ? -H : 0), w: String(H), h: String(H)});
    renderAreas(); update(); return;
  }
  if (b.dataset.junk !== undefined) {
    const cur = String(S.junkIgnore || '').split('\n').map(tr).filter(Boolean);
    if (!cur.includes(b.dataset.junk)) cur.push(b.dataset.junk);
    S.junkIgnore = cur.join('\n'); $('#f-junkIgnore').value = S.junkIgnore; update(); return;
  }
  if (b.dataset.fill !== undefined) {
    e.preventDefault();
    const gi = +b.dataset.fill;
    if (b.dataset.rle === '@pat') {
      const all = symExpand(patCellsAbs(), CHAIN[S.sym] ? S.sym : 'C1');
      if (!all.length) return;
      const bb = bbox(all);
      S.goals[gi].rle = encodeRle(all.map(([x, y]) => [x - bb.x0, y - bb.y0])); S.goals[gi].dx = String(bb.x0); S.goals[gi].dy = String(bb.y0);
    } else S.goals[gi].rle = b.dataset.rle;
    renderGoals(); update(); return;
  }
  switch (b.dataset.act || b.id) {
    case 'delCat': S.cats.splice(i, 1); renderCats(); break;
    case 'dupCat': S.cats.splice(i + 1, 0, JSON.parse(JSON.stringify(S.cats[i]))); renderCats(); break;
    case 'autoSym': S.cats[i].sym = 'auto'; renderCats(); break;
    case 'setPeriod': { const info = catInfo(cleanRle(S.cats[i].rle).rle); S.cats[i].period = String(info.cls.period); S.cats[i].isBlinker = true; renderCats(); break; }
    case 'fixAll': S.cats.forEach(c => { c.sym = 'auto'; }); renderCats(); break;
    case 'fixMissing': S.cats.forEach(c => { if (+c.maxActive >= 50) c.maxActive = '20'; }); renderCats(); break;
    case 'paintMode': paintMode.set(i, b.dataset.mode); renderCats(); break;
    case 'clearCells': setSubCells(S.cats[i], b.dataset.mode, []); renderCats(); break;
    case 'addForbid': S.cats[i].forbidden.push({rle: '', x: '0', y: '0'}); renderCats(); break;
    case 'delForbid': S.cats[i].forbidden.splice(+b.dataset.j, 1); renderCats(); break;
    case 'delBait': S.baits.splice(i, 1); renderBaits(); break;
    case 'addBait': S.baits.push(newBait()); renderBaits(); break;
    case 'addGroupZone': groupOf(S, b.dataset.group).zones.push({rle: '', x: '0', y: '0'}); groupsShown = null; renderGroups(); break;
    case 'delGroupZone': groupOf(S, b.dataset.group).zones.splice(+b.dataset.zi, 1); groupsShown = null; renderGroups(); break;
    case 'delGoal': S.goals.splice(i, 1); renderGoals(); break;
    case 'addMatch': S.goals.push(newGoal('match')); renderGoals(); break;
    case 'addAnd': S.goals.push(newGoal('andfilter')); renderGoals(); break;
    case 'addOr': S.goals.push(newGoal('orfilter')); renderGoals(); break;
    case 'delArea': S.areas.splice(i, 1); renderAreas(); break;
    case 'addFixed': S.fixed.push(newFixed()); renderFixed(); break;
    case 'delFixed': S.fixed.splice(i, 1); renderFixed(); break;
    case 'nudgeFixed': { const f = S.fixed[i]; f.x = String((parseInt(f.x, 10) || 0) + +b.dataset.dx); f.y = String((parseInt(f.y, 10) || 0) + +b.dataset.dy); renderFixed(); break; }
    case 'turnFixed': turnFixed(S.fixed[i], b.dataset.t); renderFixed(); break;
    case 'placeFixed':
      if (placing && placing.from === i) { stopPlacing(); return; }
      placing = {from: i, rle: cleanRle(S.cats[i].rle).rle, maxActive: tr(S.cats[i].maxActive) || '20'}; renderFixedPlace();
      $('#map').scrollIntoView({block: 'nearest', behavior: 'smooth'}); return;
    case 'joinObjs': {
      const ks = split.objs.map((o, k) => o.tick ? k : -1).filter(k => k >= 0), m = $('#pasteMsg');
      if (ks.length < 2) { m.className = 'msg err'; m.textContent = 'Tick at least two objects first.'; return; }
      joinObjs(ks); m.className = 'msg ok'; m.textContent = 'Joined ' + ks.length + ' objects.'; return;
    }
    case 'splitObj': splitObj(i); return;
    case 'joinFixed': case 'splitFixed': {
      const m = $('#fixedMsg');
      const e = b.id === 'joinFixed' ? joinFixed($$('#fixed .fixedrow').filter(r => $('.fixedTick', r).checked).map(r => +r.dataset.i)) : splitFixed(i);
      m.className = 'msg' + (e ? ' err' : ''); m.textContent = e;
      if (e) return;
      renderFixed(); break;
    }
    case 'stableRole':
      if (b.dataset.role === 'fixed') {   // cat lines may have been added since the paste
        const free = split.objs.filter(o => !o.apart), gs = catLineGroups(free.map(o => o.cells), ruleOk()).map(g => g.map(k => free[k]));
        const gone = new Set([].concat(...gs));
        split.objs = split.objs.filter(o => !gone.has(o)).concat(gs.map(g => makeObj([].concat(...g.map(o => o.isl))))).sort((a, b) => a.isl[0] - b.isl[0]);
      }
      split.objs.forEach(o => { if (o.info.type === 'still' || o.info.type === 'osc') o.role = b.dataset.role; });
      if (!split.objs.some(o => o.role === 'pattern')) { const o = split.objs.find(o => o.info.type !== 'still' && o.info.type !== 'osc'); if (o) o.role = 'pattern'; }
      recomputeSetups(true); return;
    case 'resultGo': {
      const m = $('#resultMsg'), txt = $('#resultPaste').value;
      if (!txt.trim()) { m.className = 'msg err'; m.textContent = 'Paste a result first.'; return; }
      const r = importResult(txt);
      if (r.error) { m.className = 'msg err'; m.textContent = r.error; return; }
      m.className = 'msg ok';
      m.textContent = 'Added ' + r.added + ' fixed catalyst' + (r.added > 1 ? 's' : '') + '. Lower "Catalysts per result" to the number still to find.';
      $('#resultPaste').value = ''; renderFixed(); break;
    }
    case 'copyLayout': case 'saveLayout': {
      const r = layoutFromState(), m = $('#copyMsg');
      if (!r.text) { m.className = 'msg err'; m.textContent = r.error; return; }
      const name = (tr($('#fname').value) || 'search.txt').replace(/\.[^.]*$/, '') + '.rle';
      if (b.id === 'copyLayout') await copyText(r.text, m, $('#out')); else await saveFiles([{name, text: r.text}], m);
      if (r.error) { m.className = 'msg warn'; m.textContent += ' ' + r.error; }
      return;
    }
    case 'addArea': S.areas.push(newArea('include')); renderAreas(); break;
    case 'addExclude': S.areas.push(newArea('exclude')); renderAreas(); break;
    case 'catPasteGo': pasteCatalysts(); return;
    case 'btnOpen': $('#openPanel').hidden = false; $('#importBox').focus(); return;
    case 'importClose': $('#openPanel').hidden = true; return;
    case 'importAll': {
      let r;
      try { r = parseIn($('#importBox').value); } catch (err) { $('#importMsg').className = 'msg err'; $('#importMsg').textContent = 'Could not read it: ' + err.message + '.'; return; }
      if (!r.st.patRaw && !r.st.cats.length) { $('#importMsg').className = 'msg err'; $('#importMsg').textContent = 'No pat or cat lines found in that text.'; return; }
      loadState(r.st);
      $('#importMsg').className = 'msg ' + (r.ignored.length ? 'warn' : 'ok');
      $('#importMsg').textContent = 'Loaded ' + r.st.cats.length + ' catalysts and ' + r.st.goals.length + ' goals.' + (r.ignored.length ? ' Skipped: ' + r.ignored.slice(0, 3).join('; ') + (r.ignored.length > 3 ? '…' : '') : '');
      return;
    }
    case 'importCats': {
      let r;
      try { r = parseIn(looksLikeLayout($('#importBox').value) ? layoutToLines($('#importBox').value).filter(l => /^cat\s/.test(l)).join('\n') : $('#importBox').value.split(/\r?\n/).filter(l => /^\s*cat\s/.test(l)).join('\n')); }
      catch (err) { $('#importMsg').className = 'msg err'; $('#importMsg').textContent = 'Could not read it: ' + err.message + '.'; return; }
      S.cats.push(...r.st.cats); renderCats(); update();
      $('#importMsg').className = 'msg ok'; $('#importMsg').textContent = 'Added ' + r.st.cats.length + ' catalysts.';
      return;
    }
    case 'btnExample':  // ask first unless the form is still empty
      if (JSON.stringify(S) === JSON.stringify(defaultState())) loadState(JSON.parse(JSON.stringify(EXAMPLE)), {example: true});
      else { $('#resetConfirm').hidden = true; $('#exampleConfirm').hidden = false; }
      return;
    case 'exampleYes': $('#exampleConfirm').hidden = true; loadState(JSON.parse(JSON.stringify(EXAMPLE)), {example: true}); return;
    case 'exampleNo': $('#exampleConfirm').hidden = true; return;
    case 'btnReset': $('#exampleConfirm').hidden = true; $('#resetConfirm').hidden = false; return;
    case 'resetNo': $('#resetConfirm').hidden = true; return;
    case 'resetYes': $('#resetConfirm').hidden = true; loadState(defaultState()); return;
    case 'copy': copyText($('#out').value, $('#copyMsg'), $('#out')); return;
    case 'save': saveFiles([{name: tr($('#fname').value) || 'search.txt', text: $('#out').value}], $('#copyMsg')); return;
    case 'copyAll': {
      const files = allSetupFiles();
      copyText(files.map(f => '# ===== ' + f.name + ' =====\n' + f.text).join('\n'), $('#allMsg'), $('#out'));
      return;
    }
    case 'saveAll': saveFiles(allSetupFiles(), $('#allMsg')); return;
    default: return;
  }
  update();
});
$('#importFile').addEventListener('change', e => {
  const f = e.target.files && e.target.files[0]; if (!f) return;
  const rd = new FileReader();
  rd.onload = () => { $('#importBox').value = String(rd.result); $('#importMsg').className = 'msg ok'; $('#importMsg').textContent = 'Read ' + f.name + '. Choose what to load.'; };
  rd.readAsText(f);
});

async function copyText(text, msgEl, fallbackEl) {
  msgEl.className = 'msg ok';
  try { await navigator.clipboard.writeText(text); msgEl.textContent = 'Copied.'; return; } catch (e) {}
  fallbackEl.value = text; fallbackEl.focus(); fallbackEl.select();
  msgEl.className = 'msg warn'; msgEl.textContent = 'Selected: press Ctrl+C or ⌘C to copy.';
}
let dl = null;
(async () => {
  try { if (window.claude && claude.use) dl = await claude.use('downloads'); } catch (e) { dl = null; }
  if (dl) { $('#save').hidden = false; $('#saveLayout').hidden = false; const sa = $('#saveAll'); if (sa) sa.hidden = false; }
})();
async function saveFiles(files, msgEl) {
  if (!dl) return;
  try {
    for (const f of files) await dl.save({filename: f.name.replace(/[^\w.\-]+/g, '_'), data: f.text});
    msgEl.className = 'msg ok'; msgEl.textContent = files.length > 1 ? 'Saved ' + files.length + ' files.' : 'Saved ' + files[0].name + '.';
  } catch (err) {
    if (!err || err.code !== 'declined') { msgEl.className = 'msg warn'; msgEl.textContent = 'Could not save; use Copy instead.'; }
  }
}

/* ---------- start ---------- */
initStatic();
(() => {
  let saved = null;
  try { saved = JSON.parse(localStorage.getItem('catforce-gen-v2') || 'null'); } catch (e) { saved = null; }
  if (saved && saved.S) { if (saved.fname) $('#fname').value = saved.fname; loadState(saved.S); }
  else loadState(defaultState());
})();
if (window.matchMedia) matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { renderObjs(); renderCats(); update(); });
