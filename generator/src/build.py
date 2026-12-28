# Rebuilds the generator page: python3 generator/src/build.py (from any folder).
# Writes generator/catforce_in_generator.html and the copy in CatForce/.
import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
old=open('old_generator_v8.html').read().split('\n')
core='\n'.join(old[356:357]+old[378:444]+old[667:854])
def patch(a, b):
    global core
    assert core.count(a) == 1, a
    core = core.replace(a, b)
# "Always present" role
a='''    for (const m of members.filter(m => m.role === 'bait')) {'''
patch(a,'''    const alsoCells = [].concat(...members.filter(m => m.role === 'also').map(m => m.cells));
    if (alsoCells.length) { const ab = bbox(alsoCells); setup.also = {rle: encodeRle(alsoCells.map(c => [c[0] - ab.x0, c[1] - ab.y0])), x: ab.x0 + ox, y: ab.y0 + oy}; }
'''+a)
# "Fixed catalyst" role: not clustered and not centred on; each goes with the nearest group
patch('''  const used = objects.map((o, i) => ({o, i})).filter(e => e.o.role !== 'skip');''',
'''  const used = objects.map((o, i) => ({o, i})).filter(e => e.o.role !== 'skip' && e.o.role !== 'fixed');''')
patch('''  return groups.map(g => {
    const members = g.map(k => used[k].o);''',
'''  const gBox = groups.map(g => bbox([].concat(...g.map(k => used[k].o.cells))));
  const boxGap = (a, b) => Math.max(a.x0 - b.x1, b.x0 - a.x1, a.y0 - b.y1, b.y0 - a.y1);
  const fixedOf = groups.map(() => []);
  for (const f of objects.filter(o => o.role === 'fixed')) {
    const fb = bbox(f.cells); let best = 0;
    gBox.forEach((b, j) => { if (boxGap(fb, b) < boxGap(fb, gBox[best])) best = j; });
    fixedOf[best].push(f);
  }
  return groups.map((g, gi) => {
    const members = g.map(k => used[k].o);''')
# with every object fixed there is no group: one search holding just the fixed catalysts
patch('''  if (!used.length) return [];
  const groups = merge ?''', '''  const fixedCells0 = [].concat(...objects.filter(o => o.role === 'fixed').map(o => o.cells));
  if (!used.length && !fixedCells0.length) return [];
  const groups = !used.length ? [[]] : merge ?''')
patch('''map(m => m.cells)), b = bbox(all);''', '''map(m => m.cells)), b = bbox(all.length ? all : fixedCells0);''')
patch('''    return setup;
  });''','''    setup.fixed = fixedOf[gi].map(m => { const mb = bbox(m.cells); return {src: m.isl[0], rle: encodeRle(m.cells.map(c => [c[0] - mb.x0, c[1] - mb.y0])), x: mb.x0 + ox, y: mb.y0 + oy}; });
    return setup;
  });''')
page=open('a_head.html').read()+'\n<script>\n/* ---------- rule tables, RLE and simulation helpers ---------- */\n'+core+'\n\n'+open('c_ui.js').read()+'</script>\n'
for out in ('../catforce_in_generator.html', '../../CatForce/catforce_in_generator.html'):
    open(out,'w').write(page)
