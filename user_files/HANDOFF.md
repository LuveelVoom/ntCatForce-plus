# ntCatForce+ — handoff for a new chat

Start a new chat in this folder and say: "Read user_files/HANDOFF.md first, then continue."
Everything needed to keep working is in this repo. Nothing depends on the old chat.

## 1. What this project is

A modified **CatForce** (catalyst/conduit search program for Conway's Life, by Michael Simkin)
extended to **isotropic non-totalistic (INT/Hensel) rules**, Life-like rules and Golly `MAP` rules.
The user runs searches mainly in rules such as `B3/S23-q4i`, `B3/S23-a5` and HighLife `B36/S23`.

Folder map:

| Path | What it is |
|---|---|
| `CatForce/` | Current source tree. Build with `make`, run `./CatForce file.in` |
| `CatForce/README.md` | Full input-file reference (every keyword) |
| `generator/catforce_in_generator.html` | Latest .in file generator (single HTML page, open in a browser) |
| `generator/src/` | Generator source pieces and the build script (see §5) |
| `user_files/` | The user's own .in files, results and attachments from the chat |
| `tests/` | Regression suite (`suite.sh`), its inputs and baseline results |
| `diag/` | Small Python helpers used to decode/simulate RLE results (`lib.py`) |
| `reference/` | Local only (git-ignored): saved forum post by the Lightcone author, used for speedup ideas |

## 2. User preferences (keep following these)

- Be concise; never repeat points; short answers even on long-thinking models.
- No deep-sounding unfounded generalisations.
- Don't agree for the sake of agreeing; evaluate corrections on evidence.
- Treat each chat fresh (no context from other chats) — this handoff is the deliberate exception.
- State confidence (high / moderate / low) and the type of source.
- Recently: **"use as little usage/tokens as possible"**, minimal code changes, stop and report
  when something gets expensive, minimal testing unless asked.
- Don't update the generator unless asked (or a major input-format rework requires it).

## 3. CatForce: features added in this chat (all in `CatForce/`)

Input-file keywords (all documented in README.md):

- `rule <rulestring>` — Hensel/INT, B/S numeric, or Golly `MAP…` (B0 rejected).
- `bait rle x y [survive n] [absent n]` — object that must be disturbed, reappear and survive (≤ 8).
- `search-area x y w h` (repeatable, union) and `exclude-area x y w h`.
- `also-required rle x y` — cells that must stay alive every generation.
  **Fixed late in the chat:** these cells are now automatically added to the starting pattern
  (before, a `pat` without them found nothing).
- `keep-duplicates`, `keep-interacting`, `output-gap`, `threads` (0 = all cores), `max-time`,
  `max-results`, `output-list`, `include`, `part K/N`, `verbose`.
- `unique-output file` — third output: one square per distinct outcome
  (default `<output>_unique.rle`). Each square is cropped to that outcome's starting pattern.
- `lightcone no` — disable lightcone pruning (on by default; measured roughly neutral to
  slightly slower on 2-catalyst tests, i.e. 7–30% overhead; meant for 3+ catalysts).
- `lightcone-tight yes` — UNSAFE faster variant: aim lightcone only at mismatched cells at failure time.
- `contact-filter yes` — automatic contact filter: skip a placement if the new catalyst, with no
  further catalysts, never comes back within its max-active. **Best measured speedup:**
  190 s → 10.5 s with identical 8 results (3q4i-3 cut to 2 catalysts, max-gen 120).
  Can lose results where a later catalyst rescues an earlier one.
- `resume-from n` — pause/resume. On Ctrl-C or max-time the program prints `resume-from n` and writes
  `<input>.resume`. A resumed run writes outputs with suffix `_from<n>`.
- `spaceship-cutoff n|off` (default 10) — no catalyst placements triggered by escaped spaceships
  more than n cells from the rest of the reaction; positions they pass are masked.
- `torus 64|128` — 128 re-executes `CatForce128` (built on demand, `-DCATFORCE_N=128`; rows are
  `unsigned __int128`, type `row_t` in LifeAPI.h). ~2.6-3.5x slower, identical suite results.
- Goal searches (any filter/match) also write `<output>_history.rle` in `[rule]History`
  (start pattern state 3, catalysts 1, goal cells 4).
- Layout files (`.rle`, multi-state, LifeHistory states; README "Layout files"): drawn roles
  1 pat, 2 catalyst-zone, 3 bait, 4 goal, 5 fixed-cat, 6 keep-empty, remappable with `legend`;
  `#C` keyword lines; `#CXRLE Pos` positions. `LayoutToLines` in CatForce.cpp turns a layout
  into keyword lines; the generator has a JS port (`layoutToLines`); both checked equal.
- `fixed-cat`, `catalyst-zone`, `no-catalyst-zone`, `keep-empty`, `torus-edge flag|drop|off`,
  filter ranges ending in `max`, `<<` RLE blocks, end-of-line `#` comments, `--show-input`.
- `split-level 2` — threads share second-level placements (helps many cores + few roots; slower on 2 cores).
- Catalyst options per `cat` line: `forbidden`, `required`, `antirequired`, `locus rle x y`,
  `mustinclude`, `transparent`, `check-recovery`, `sacrificial`, `period n`, `isblinker`
  (accept any phase of any oscillator).

Command line: `--check` (summary, no search), `--threads`, `--max-time`, `--max-results`, `--part`,
`--verbose`, `--compile-rule` (generates `rule_kernels.h` for the file's rule, rebuilds via `make`
or `$CATFORCE_MAKE`, restarts; keeps up to 8 rules), `--help`.

Engine changes (not visible in the input format):
- Compiled per-rule SIMD kernels (`RuleCompiler.h` → `rule_kernels.h`); table stepper fallback.
- Apple-silicon support via `sse2neon.h` and portable rotate macros.
- Mask caches `maskpack4-*` (was `maskpack3-*` before 2026-11-28) keyed by exact rule table + shapes + periods (safe to delete).
- Too-late placement pruning, duplicate removal by symmetry about any centre, envelope-sized output frames.
- Dynamic thread load balancing (threads claim the next top-level placement from a shared ticket).
- Lightcone pruning (§ above), contact filter, pause/resume.

## 4. Known facts and measurements worth keeping

- Profile of the user's 3-catalyst `3q4i-3` search: ~49% generation stepping (already SIMD and
  column-skipping), ~43% search bookkeeping/catalyst matching, ~6% candidate placement.
- Manual loci on 3q4i-3 (2-cat test): 190 s → 24 s but lost 4 of 8 results.
  `contact-filter yes` beat that (10.5 s, nothing lost).
- `max-active 100 → 20` gave ~40% time cut with identical results in an earlier test.
- Also added: `num-catalyst m-n` ranges (success at count >= minTotal; such a node keeps
  simulating but stops placing past latestPlacementGenAny), cat options `max-uses n` and
  `zone rle x y`, `sort-by`, `#C row ...` summaries in the results file, `<output>.cfdata` data
  file + `--merge`, first-placement counting pass (progress % and rough time left; `--check`
  prints it). Generator has fields for all of them and a merge-command hint for `part`.
  Not done (judged not worth it): embedding the Life catalyst lists in the generator (their
  forbidden patterns are Life-specific); a generator run-size estimate (the real count from
  CatForce is cheap); LifeViewer labels (unsure of its coordinate convention; #C row lines instead).
- Speed work (2026-10-17), results identical everywhere (suite, 2- and 3-catalyst checks):
  * Trajectories: each search node keeps its "no more catalysts" evolution; a child steps only
    the columns where it differs from its parent (narrowed every generation) and copies the rest
    in place. Falls back to full stepping when the difference covers >90% of live columns.
  * Too-late cutoff: a catalyst missing at a check generation g with g + ceil(S/p)*p > max-gen-1
    (S = stable-interval, p = period), or a missing bait with g + survive > max-gen-1, ends the
    branch (all descendants too).
  * Single-thread timings: HighLife max-active-20 search 10.2 s -> 5.7 s; 3q4i max-gen 100
    (max-active 100) 15.9 s -> ~12.7 s; 3q4i max-gen 35 15.9 s -> 6.3 s; 3-cat INT test 1.84 -> 0.78 s.
  * Profile before: ~60% of time was stepping leaf configurations (all catalysts placed).
  * Rejected: "board settled (period 1/2) with a catalyst missing" cutoff — fires often but the
    skipped generations were already nearly free under trajectories, and the per-gen hash cost
    more; skipping zero-init of temporaries / Move+Join scratch arrays — within noise.
  * Remaining profile (3q4i max-gen 100): ~37% full steps in leaves whose disturbance spread
    widely, 15% search bookkeeping, 12% column-limited steps, 6% each Convolve / MatchedBy.
- Speed work, round 2 (results identical, suite on 64 and 128):
  * Convolve visits only the non-empty columns of its second argument (a catalyst mask spans
    ~8-10 of 64) and applies each run of live cells with a log-step smear. It was 37% of a
    HighLife search.
  * Leaves without required/antirequired cells no longer step the catalysts-only state.
  * HighLife (B36/S23) kernel added to rule_kernels.h (2.2x the table stepper).
  * HighLife benchmark 5.8 s -> 3.2 s (10.2 s before round 1); 3q4i max-gen 100 12.8 s -> 11.8 s.
  * Threads: 10 P-cores 7x, 14 cores 8.7x on 3q4i; split-level 2 was 4.5x slower there.
  * The sampled 12% at the ShouldStop() line is a profiler artifact (stale return address).
- Things tried and rejected (no gain): passing masks by reference, PGO, break-after-success,
  dead-end pruning, incremental StepDirty, smaller lookup tables, memo caches,
  "remember single-catalyst outcomes" (no correct cheap version exists).
- Not done (expensive): full Lightcone-style approach signatures (5×5) per catalyst/orientation;
  resume that appends to the same output files (use `--merge` on the `.cfdata` files instead).
- Diagnosis of the user's early `search.txt` (B3/S23-a5, D2| symmetry): results looked bad because
  (a) no goal/filter, (b) every `cat` used symmetry `.` (one orientation only), (c) num-catalyst
  means exactly N, (d) max-active 100. Corrected file in `user_files/search_fixed.txt`.

- 2026-10-18, ideas taken from LocalForce (Lightcone author's oscillator searcher; zips
  LocalForce-main/periodic/spaceship in the parent folder). Its other speed ideas were already
  here (filters = lightcone, check-recovery = contact-filter, exact one-step interaction test).
  * `unique-recovery yes` (unsafe): per search node, a placement whose board-minus-catalyst
    history until the catalyst is back (or max-gen) equals an earlier placement's is skipped.
    Hash over the columns that differ from the node's own trajectory (probe Trajectory).
    Only for non-last catalysts (leaf skips saved nothing and lost results).
    intb 3-cat 65 s -> 1.3 s (857/1388 outcomes kept); 3q4i 2-cat same time, 350/350 outcomes.
  * `find-oscillators yes|max|min-max` -> `<output>_osc.rle`: board periodic at a non-failed
    node end (compared with the node's last oscMax states, kept in a ring), split into parts by
    distance-2 flood over the envelope from rotor cells; kept if it contains a catalyst intact in
    some phase, has a period in range, and the part minus all catalyst phases is not periodic.
    Deduped over phases/8 orientations/translation. +22% time on 3q4i; 15 found there,
    verified periodic in Python (`diag/lib.py`). Not in --merge/.cfdata. Generator: checkboxes
    for `unique-recovery yes` and `find-oscillators yes` (2026-10-20); a period range goes in "Extra lines".
  * Seen while testing (pre-existing, not changed): with many threads the number of output rows
    (categories) can vary by a few between runs; the solution lists are identical.

- 2026-10-26, faster cold initialization: `CollisionMask` simulated all N×N offsets of every
  catalyst pair. It now simulates only offsets where some phase of b comes within distance 2
  of some phase of a (the others can't interact under a range-1 rule without B0). Used only when
  both catalysts return to themselves after the lcm period, else all offsets as before.
  Mask packs byte-identical to the old build for 3q4i, HighLife, a5 (28 cats), intb, ex_p34,
  conway, two non-isotropic MAP rules and torus 128; suite matches. Cold init (1 thread):
  a5 16.0 s -> 0.81 s, HighLife 1.6 s -> 0.08 s, torus 128 2.5 s -> 0.17 s.
  Note: max-time counts from program start, so a cold init used to eat into it.
- 2026-10-26, tidy-up: the user's B3-qr4k5cek6c/S23-a4er56aek search that had been run inside
  `CatForce/` (conway.in, .resume, results*) moved to `../results/qr4k-a4er/` (was `../catforce-work/`), with the
  4-catalyst edit that had overwritten `tests/conway.in` (as `conway-4cat.in`);
  `tests/conway.in` restored from git so the suite matches again.
- 2026-11-10, B2n fix: `BigZOI()` (the "can interact next generation" area behind placement
  candidates, early-hit masks and locus masks) was the 5x5 square without its corners. A cell
  (+-2,+-2) from the pattern can interact when the dead middle cell's birth with both
  (2n) differs from its birth with one (1c), so B2n rules (without B1c) lost every reaction
  starting with such a birth. `SetRule` sets `cornerReach` for those rules and BigZOI is then the
  full 5x5. Other rules unchanged (suite identical). Test `tests/b2n.in` (B2-a/S12, c/6 ship +
  domino / 3-cell line): 0 -> 10 solutions, the same 10 placements as a casim brute force.

- 2026-11-18, from the user's draft guide (`README-new.md(3).md.md(1).md`, italic notes):
  `cat <rle> <max-active> auto <sym>` (centre -floor(w/2), -floor(h/2); option x y then count
  from the RLE top-left, like fixed-cat options); `any-phase` = new name of `isblinker` (both
  accepted); `lightcone-tight` prints a deprecation warning; a second Ctrl-C quits only if it comes
  >= 2 s after the first. Test `tests/auto.in` (locus with auto = explicit, 16; unshifted coords give 8).
  Not done: deprecating `output-list` (the generator imports its lines into fixed-cat, and the
  torus-edge mark is only written there).
  Generator bug fixed: locus cells clicked on the thumbnail were written relative to the RLE top-left
  while CatForce reads them relative to (dx, dy), so with the default auto-centre they were shifted.
  The generator now stores forbidden/required/antirequired/locus relative to the RLE top-left
  (`c.rel`), adds dx dy when writing and subtracts them on import; old drafts are migrated (explicit
  dx dy: converted; auto: kept). New cell editor (locus / required / antirequired, origin marked +,
  hover readout of both frames), checks for antirequired cells alive in any phase, map hover readout.

- 2026-11-25, catalyst groups: cat option `group <name>` (repeatable) and keyword
  `group-max <name> <n>`, a cap on searched catalysts per group, like `num-transparent` but for
  any number of named groups (up to 8). Fixed-cats don't count (like transparent and max-uses).
  Groups capped at 1 skip their member pairs' collision masks (in the mask-cache key).
  Checked single-threaded on conway and intb: `group-max r 1` gives the same list as
  `transparent` + `num-transparent 1`, and group-max 0/1/2 and two groups equal the ungrouped list
  filtered by hand. Test `tests/group.in` (4252).
  Generator (same day, on request): per-catalyst "Groups" field (space-separated names, writes
  `group <name>`), and under More limits a "Catalyst groups" list with one limit per name in use
  (writes `group-max`; missing limit or >8 groups is an error). Import reads both. Checked in
  jsdom: group.in imported and re-exported runs to the same 4252-result list single-threaded.

- 2026-11-25, more group keywords: `group-min name n` (results need >= n; a placement is skipped when
  a group's shortfall exceeds the catalysts still to place, and success requires every minimum),
  `group-lines name n` (at most n different cat lines), `group-zone name rle x y` (members must lie in
  the union of the group's zones; applied like cat `zone`, per group). Any group-* line declares a
  group. Checked single-threaded against the ungrouped list filtered in Python: conway, intb, sym
  (D2|), 2-cat and 3-cat (intb 3 lines, max-gen 20: group-min 2/3 and with num-catalyst 1-3), and
  group-zone == the same zone as a per-cat `zone`. Test `tests/group2.in` (4256).
  With find-oscillators, only arrangements that can still meet every group-min are searched (like
  mustinclude). Group-lines 1 does not skip collision masks (only group-max 1 does).
  Generator: Catalyst groups panel has at most / at least / different lines / zones per group;
  drafts with the old `groupMax` map are converted on load.

- 2026-11-27, goal-matching fixes (from the user's `CatForce/PDLL-biglist.in`, B3-ek4i5k/S23-n4cw5i,
  goal = `match 1-250` of the p56 ship itself; all 13 old 1-3-catalyst results were false, checked in casim):
  * `stop-after-cats-destroyed n` counted from the search's failure time, which is max-active gens
    after the catalyst vanished (100 here), so goals long after the catalyst died passed. Now
    ValidateFilters finds the start of the first missing stretch longer than max-active (per catalyst,
    with the search's TargetSets, simulating up to filterMaxGen + goal-survive + max-active) and counts from there.
  * Range/match goals passed if present for one generation. New `goal-survive n|auto`: the found cells,
    evolved alone, must stay (dead boundary) for n gens; auto = max(stable-interval, own period) for a
    periodic goal, 0 for a transient one (ex_match's U goal is transient: first tried for all goals, it
    killed both ex_match results because the U runs into its mirror image). Single-gen filters unchanged.
  * Goals the catalyst-free reaction also has at the same place, gen and as long (a ship flying past a
    spark-touched tub) no longer count; `trivial-goals yes` keeps them.
  * `goal-survive 0` + `trivial-goals yes` = old results (checked identical on ex_match, ex_orfilter).
    Suite: ex_orfilter 5 -> 2 (the 3 had a block for a single gen; casim agrees on one); new tests
    goal.in (0) and goal-trivial.in (3). Torus 128 gives the same on ex_orfilter.
  * Warning when stop-after-cats-destroyed is given without goals (it does nothing then).
  * stop-after-cats-destroyed / max-junk parse strictly (were atoi).
  * Not done: generator fields for goal-survive / trivial-goals (use "Extra lines").
  * Seen, not changed: `match` tries all 8 orientations even in non-isotropic MAP rules;
    `FilterForCurrentGenFail` is unused.

## 5. The generator (catforce_in_generator.html)

Built from three pieces in `generator/src/`:
- `a_head.html` — title, CSS (solid black, Arial, square corners, cool RGB-axis colours), markup.
- `c_ui.js` — all page logic (state, build/parse of .in, rendering, map, locus picker, drag regions).
- `old_generator_v8.html` — older page whose lines supply the shared helpers
  (cleanRle, decodeRle, checkRule, ruleTables, stepCells, classifyObject, splitComponents,
  clusterObjects, encodeRle, makeSetups).
- `build.py` — run `python3 generator/src/build.py` (from any folder) to rebuild
  `catforce_in_generator.html` (it also patches makeSetups to support the "Always present" role).

Generator features: six steps (rule, starting pattern with auto-split into active/bait/
always-present/leave-out objects, catalysts with stability check + orientation auto-detect +
locus picker on thumbnails, goals/filters, search size with drag-to-add regions on the map
(Shift = exclude), run/output options), warnings for under-oriented catalysts, long max-active,
no goal, etc. Draft is saved in browser storage. It was also published as a claude.ai artifact on
the old account; on a new account, publish `catforce_in_generator.html` again if wanted.

Generator now also has: torus size, spaceship-cutoff, torus-edge, contact-filter, lightcone,
unique-output, resume-from, split-level, fixed catalysts (+ import from an output-list line or a
result RLE), layout import/export, and an "Extra lines" box for keywords without a field.
`build.py` writes `generator/catforce_in_generator.html` and the copy in `CatForce/`.
Page logic can be tested headless with jsdom (stub canvas getContext and clipboard).

2026-11-25, generator layout regrouped by topic, with a sticky row of jump links (current section
highlighted): 1 Rule and board (rule, symmetry, torus, torus-edge), 2 Starting pattern (also-required
moved into its hand-edit panel), 3 Catalysts (num-catalyst, num-transparent and group limits now here),
4 Where catalysts go (areas, fit-in-width-height, spaceship-cutoff), 5 Generations (max-gen,
stable-interval, start/last-gen), 6 Results (goals, max-junk, stop-after, keep-dup/interacting,
find-oscillators), 7 Output files, 8 Running (threads, limits, part, resume, speed options),
9 Other lines. The "More limits" fold-out is gone. Field lists in c_ui.js are one array per container
(GEN_FIELDS, CAT_COUNT_FIELDS, ...); messages name sections instead of step numbers.
A fresh page now starts blank: rule, max-gen, num-catalyst, stable-interval and output are empty
(CatForce defaults shown as placeholders; the page simulates an empty rule as B3/S23). Cat and
fixed-cat max-active stay prefilled with 20 (required, CatForce has no default). The Herschel
example is only behind "Load example", which asks first unless the form is empty.
Checked in jsdom against the previous page: all 13 tests/*.in import to identical text; the example
is identical. Not checked visually (no browser here).

## 6. Where things stood at the end

- Last user tasks: HighLife searches with an active 6/7-cell object plus several always-present
  objects. Working tested files: `user_files/highlife_fixed.txt` and `user_files/highlife2.txt`
  (need the current CatForce build because of the also-required fix).
- Generator: "Same search if closer than" and "Keep everything as one search" controls are now
  always shown after a paste; objects must be set to "Always present" individually.
- No open bugs known. Possible next steps: test `contact-filter` on the full 3-catalyst search;
  `--find-catalysts` (enumerate
  small still lifes/oscillators of the rule and test them as catalysts).

## 7. How to verify a build quickly

```
cd CatForce && make
./CatForce ../user_files/highlife2.txt --max-time 12     # ~1 s, 7 results
bash ../tests/suite.sh ./CatForce check                   # ends with "all match tests/base.txt"
```

- 2026-11-28, user asked for a way to mark targets / earlier catalysts: already covered by layout files.
  Their LifeHistory drawing (A = earlier catalysts, C = active object, D = goal) runs with
  `#C legend 1=fixed 3=pat 4=goal`; saved as `user_files/highlife_completion.rle` (B36/S23, highlife2 cat list).
  1 cat / max-gen 200: 0 results (0.1 s); 2 cats: 0 results (20 s, 10 threads). No code changed.
  Follow-up: `user_files/highlife_completion3.rle` = 3 user cat lines, num-catalyst 3. With fixed max-active 20: 0 results
  (block is disturbed gens 60-113 in the bare reaction, so every branch died ~gen 81); without the goal: 358 outcomes.
  With `1=fixed:200` (only recovery at the end matters): 0 results, 101 s, 10 threads.

- 2026-11-28, faster cold init, round 2 (`LoadMasks`): pairs with the same cells, row bounds and lcm
  period share one `CollisionMask`; (b, a) is the point reflection of (a, b) (only when both states'
  min/max cover their live rows, see below); the distinct pairs run on `threads` (or `--threads`) threads.
  Packs byte-identical to the old build for every tests/*.in, a5 (search_fixed), highlife2, PDLL-biglist,
  MAP versions of conway/intb (B3/S23 + birth on NW+SE only), torus 128 conway and a5; suite matches.
  Cold `--check`: PDLL-biglist 44.3 s -> 12.2 s (1 thread) / 1.5 s (14); a5 0.9 -> 0.74 / 0.23 s;
  torus-128 a5 5.1 -> 4.0 / 1.0 s.
  * Step bounds fix (same day): `LifeState::Step()` without the B3/S23 fast path (compiled kernel /
    table stepper) did not reset min/max, so a catalyst phase made by stepping kept the first phase's
    row bounds; GetPop(), Copy(x, y), Contains/AreDisjoint(pat, dx, dy) then skipped rows (both too strict
    and too loose). Seen: a5's `o$o$o!` any-phase blinker, horizontal phase (rows 63,0,1) with bounds
    0..0 counted pop 1, its collision masks blocked every offset. Now reset like the fast path.
    a5 2-cat search_fixed (1 thread, keep-duplicates): 566 -> 592 solutions, old list a subset, all 26
    new ones use that blinker phase. PDLL-biglist masks unchanged; suite unchanged. New test
    `tests/blinker-phase.in` (a5, cat lines 1 + 22): 3 (2 before).
    New solutions not re-simulated in casim.
    Cache names bumped to `maskpack4-` / `masks/maskraw4-`, since old packs hold the wrong masks
    under the same key; old `maskpack3-*` files are ignored and can be deleted.

- 2026-11-28, generator: "Whole pattern as one catalyst" checkbox under the catalyst paste box (`#catPasteWhole`,
  not saved in the draft): all pieces of the paste become one cat line at their pasted offsets. Checked in jsdom
  with the user's 3-piece paste (B2cin3aceiy4cqr5k6eik78/S12-ck3cikqy4-knrtw5aknqr6ac7e8): off -> 3 cats, on -> 1.
  That paste's right piece (`bo$2o$bo!`) is a c/2 west ship in that rule (casim), so the whole is not stable.

- 2026-11-29, torus-edge check made exact: a solution whose extent touches the torus edge is re-run on the plane
  (`PlaneDiffGen`, dense grid N + 2(gens+2), rule `table`) up to max(successtime + 3, validateEnd if filters), folded
  onto the torus and compared every gen. Only a difference marks it ("DEPENDS ON THE TORUS WRAP (differs on the plane
  from gen g)", `info.edge`, summary "depends on the torus wrap"); `torus-edge drop` now drops only those.
  PDLL-biglist (B3/S023, 10 threads, 169 s): same 24 outcomes / 31 solutions; flagged 21 rows -> 2 rows (3 solutions,
  diverge at gens 125/129 before recovery at 147). casim check of the old unique file gave the same two squares
  (and the same gens). Suite unchanged. Not tested: MAP rules (table bit order), torus 128, filter runs.
  Same day, unwrapping: the user's wrapped-looking results (PDLL unique squares 22, 23) were real plane results cut open at
  the wrong place (bottom eater belongs 64 rows up). When the plain cut differs on the plane, ReportSolution tries cuts
  through the middle of every empty column/row gap (`CutOrigins`, `PlaneDiffGen(init, gens, ox, oy)`); the first that
  matches sets `info.ox/oy`, which Category::RLE (results + history), UniqueRLE and DescribeSolution use as the drawing
  window [o-32, o+32). PDLL rerun: 3 solutions unwrapped, 0 flagged, same 24 torus states; casim: all 24 squares as
  drawn equal the torus up to recovery (squares 1, 19 differ only at 241 / 212). Suite unchanged.
  Not done: cfdata / --merge don't store ox/oy (merged output draws the plain cut); a needed layout wider than 64
  can't be drawn this way and stays flagged.

- 2026-11-29, history file packed: `<output>_history.rle` now lays the per-outcome rows (`Category::Cells`, the old
  Category::RLE body) out left to right in lines of width max(widest row, sqrt(total area)) (`PackedRLE`), same order.
  results.rle unchanged (its `#C row ... at y` lines need one row per line). Hook search (B3/S023, 663 outcomes):
  4211x39905 -> 4219x2438, same cell counts per state; suite unchanged. A row with many results sets the line width.

- 2026-12-05, RLE line wrapping: Golly/LifeViewer sometimes refused results with "Illegal whitespace after count".
  Cause (Golly gollybase/readpattern.cpp): getline reads at most LINESIZE = 20000 chars and the rest of the line
  comes back as the next "line"; readrle rejects a count still open at a line end. CatForce wrote every RLE body as
  one line (tests/intb: 489,539 chars, 12 of the 20000-char cuts fall inside a count). `WrapRle` now splits the
  bodies of results, _history, _unique, _osc and the full report into lines of <= 70 chars, never inside a count or a
  two-letter state. Old vs new binary, threads 1, conway/baitA/intb/ex_match/ex_p34/goal: decoded cells identical in
  every file (history included). _osc not exercised (no test makes oscillators). LifeViewer's limit not checked.

- 2026-12-12, `match <gen> <rle> oriented`: only the orientation as written, any position (`filterOriented`,
  C1 instead of D8 in the MATCHFILTER loop of ValidateFilters). Anything else after the RLE is now an error
  (was ignored). Tests match-oriented (U transposed, 2 = same set as ex_match) and match-oriented0 (U as written,
  0): ex_match's goal is the U in the gen-98 debris, transposed (casim: at (24,13) and its 180-degree image only).
  Suite matches. Generator not updated (no field; use "Extra lines" or edit the match line). Not tested: MAP rules,
  torus 128.

- 2026-12-15, duplicate removal along a spaceship's path: if the whole starting pattern (pat + symmetry images +
  baits + also-required) satisfies step_p(P) == P moved by a nonzero (dx, dy) (smallest p <= min(max-gen, 1024)),
  `CategoryContainer::Canonical` maps each solution to its state at the last multiple of p before the pattern and
  the catalysts first interact (exact union check against both run alone), moved back by k*(dx, dy); that canonical
  state is what IsDuplicate compares (after the static symmetries). Equal canonical states = same evolution up to a
  shift in time and space, so it never merges different reactions (at worst misses one, e.g. a pattern wrapped
  across the torus edge is not detected as moving). Any rule (no isotropy needed). Search itself unchanged; off with
  keep-duplicates. Checked single-threaded against shift classes computed in Python from the keep-duplicates lists:
  glider B3/S23 72 -> 6; B2-a/S12 c/6 ship 16 -> 2, 2 catalysts 40 -> 8; non-isotropic MAP (B3/S23 + birth on
  NW+SE only, glider still (1,1)/4 in casim) 48 -> 4; glider + its transpose (shift + reflection) 114 -> 6.
  Test `tests/ship-dedup.in`; suite.sh also runs it with dedup on (`ship-dedup-on`, 2).
  Not done (would be unsafe): pruning placements whose first contact is >= p gens after an earlier possible one.

- 2026-12-15, escaped spaceships (on by default, `keep-ship-shifts yes` keeps them; `keep-duplicates yes` turns off
  everything): `ShipShiftKey` (Searcher) builds the dedup key (`SolutionInfo::key`, used by CategoryContainer::Add
  instead of init, then the whole-pattern Canonical and static symmetries as before). Catalysts are split into
  8-connected pieces (works for --merge too, which only has the catalyst cells). For piece j: first contact gen c;
  at s = c-1 the active cells near it (distance-2 flood, <= 150 cells, excluding all pieces run alone) must be a
  spaceship (`ShipMotion`, p <= min(tEnd, 1024)). Group G = {j}, grown by pieces near the first mismatch. Accepted
  step: until s, run == run-without-G | G alone; from s to tEnd (= max(container maxgen, validateEnd if filters)),
  run == (rest without ship, alone) | (ship + G, alone); G has the same phase at s-p and s; the run with G moved by
  -(dx,dy) is, until s-p, run-without-G | moved G alone and from s-p exactly (rest, whose state reaches the same one
  at s) | (ship + G part moved, p earlier). Repeated while accepted, so a key is the catch pushed back as far as
  exact steps go; equal keys = only the timing of independent catches differs. Off in symmetric searches.
  Computed outside the lock, lazily (not for solutions the filters reject). Cost ~70 us/solution (intb 2193
  solutions: 0.30 -> 0.45 s, 1 thread); highlife2 unchanged.
  Checked single-threaded, Python shift relation + casim: block+glider B3/S23 72 -> 6; Herschel 2 cats (cutoff off
  and 10) 341 -> 218, the 4 classes left with 2 members are second catalysts hit by the main reaction, not the glider
  (casim); B2-a/S12 ship+domino 2 cats 64 -> 8; non-isotropic MAP 48 -> 4. Every dropped solution: casim confirms its
  final non-ship cells = rest + kept partner's caught part moved by k*d (189+56+44). 8 threads and --merge of 3 parts
  give the same 218. Test `tests/ship-escape.in` (72; with dedup 6, `ship-escape-on` in suite.sh).
  Found while doing this: `LifeState::FirstOn()` without AVX2 (all Apple silicon) returns a cell of the last non-empty
  group of 4 columns, not the first live cell; not changed (callers only need some live cell). `ShipMotion` tries every
  live cell instead (a plain first cell is also not translation-consistent across the torus wrap); the whole-pattern
  ship detection now uses it too (before, it could miss a pattern straddling x = +-32).
  Same day, after testing: catalysts move as whole placed catalysts (search: from conf; --merge: parsed from the
  description's "as <rle> top-left (x,y)", leftover cells such as fixed-cats split into pieces). Before, an
  eater+blinker cat line (one catalyst, two parts) was never merged (96 -> 96); now 96 -> 8, casim confirms all 88.
  Also checked: torus 128 (72 -> 6, 341 -> 218), goal search (Herschel + `match 50 2o$2o!`, 195 -> 108, casim confirms
  all 87), --merge of the two-part catalyst (8 = single run). Not exercised: the phase check (catalyst period not
  dividing the ship period); ships with p > 1024 or > 150 cells are not detected (their shifts are kept).
  Generator: checkbox "Keep every position of an escaped-spaceship catch" (`keepShipShifts`, writes/imports
  `keep-ship-shifts yes`); jsdom: import/export/toggle work, all 21 tests/*.in export identically to the old page.

- 2026-12-15, fix after the user's PDLL-biglist run (B3/S23-a5, p24/p16/p20 any-phase catalysts, goal match): it barely
  deduplicated (14695 -> 14164 on re-merge). The pattern itself is not a ship; a c/4 orthogonal ship (5 cells, (0,1)/4)
  escapes after the first catalyst and the second catches it. Three problems in ShipShiftKey:
  1. First contact used "cells in the piece's ZOI differ" at gen g; an oscillator's ZOI moves, so touches were seen
     late (gen 60 instead of 34). Now exact: first g where run != (run without the piece) | (piece alone).
  2. A step back required the group's phase at s-p == at s (never for p24 vs ship p4). Now the moved-back group is
     also advanced p gens (`q.Step(p)`), which is the equivalent catch.
  3. Catches mirrored across the ship's axis (T(ship) == ship, isotropic rules only) were not merged. At a dead end
     the key tries each such T (checked exactly: until s, run-without-group | T(group alone); from s, rest |
     T(ship + group)); if the image can step back further it carries on from it (catch time strictly drops), else
     the smallest image key is kept. Needed because the rest (catalyst 1) is asymmetric: one twin can be pushed
     back further than the other (s 21 vs 17).
  Also: results flagged as depending on the torus wrap get no ship key (4 of them had been merged with plane
  results: a ship coming round the torus is "the same catch"; first-found-kept could then drop the plane one).
  The full-report container (reportAll) still uses the key without that check (edge isn't computed there).
  PDLL re-merge (`--merge` of its cfdata, 37 s): 14695 -> 6465 (763 -> 346 rows); all 1033 torus-flagged kept;
  all dropped ones checked in casim (Python: kept partner with the same other catalyst, rest = pattern + that
  catalyst minus the ship; from the catch on, run = rest | isometry of the partner's caught part, time-shifted).
  Test `tests/ship-osc.in` (fixed catalyst 1 + one p24 any-phase cat line): 146 (73 distinct starts) -> 9;
  the 64 merges verified in casim; no two of the 9 related (no missed merges). Suite matches (ship-osc-on 9).
  Earlier tests unchanged (e1 6, h1 218, n1 8, h1G 108, e1P 8, e1T 6, m1 4; whole-pattern g/s/m/n2 6/6/4/8).
  Not handled: glide-symmetric ships (mirror image = another phase), mirrors in non-isotropic MAP rules.

- 2026-12-15, generator: fixed catalysts made usable without hand-computed coordinates (on request).
  1. Starting pattern split has a "Fixed catalyst" role, plus a button that sets every still life/oscillator to
     Fixed catalyst (or Bait). Paste the whole partial. Fixed objects are not clustered or centred on: each one goes
     with the nearest search group by bounding-box gap (build.py patch of makeSetups, `setup.fixed`). They are stored
     with `fromPaste`; re-applying the split replaces only those (hand-added ones stay). Max-active comes from the cat line
     of the same shape in any orientation (`fixedMaxActive`), else 20.
  2. Section 3 has chips "Place one on the map" (one per cat line): click the map to put the catalyst's centre there
     (ghost preview, Esc cancels). (Dragging fixed catalysts was removed on 2026-12-16.)
     Shift-drag or a drag on empty cells still adds rectangles.
  3. Fixed rows: thumbnail, x/y, nudge arrows, Rotate (90° clockwise about its centre), Flip ↔/↕, max-active,
     and a fold-out with the RLE and a "Catalyst options" field (`opts`). `fixed-cat` lines with options now import
     into the row (they used to go to Extra lines). Rotate/flip are disabled when options are set, because cell options
     count from the top-left. A layout export draws fixed cats only when none has options (otherwise they are written as #C lines).
  jsdom (scratchpad harness, not saved): all 22 tests/*.in export identically to the previous page, except ship-osc.in, whose
  `fixed-cat ... period 24` line now comes from the fixed list instead of "# extra lines" (same line). Scenario test passed: paste
  partial (R-pentomino + block + eater + far boat) -> fixed offsets equal the pasted ones; place, drag, empty-drag area,
  nudge, 4 rotations = identity, flip, options round trip through import and layout. Both generated files pass `CatForce --check`.
  Not checked: real-browser look and pointer feel (no browser here), symmetric searches (only the original copy is draggable;
  the map draws the symmetric copies), torus 128 drag near the edge.

- 2026-12-15, `junk-ignore <rle> [oriented]` (repeatable; README table next to max-junk). `SetupJunkIgnore` builds LifeTargets
  (wanted + 1-cell dead ring) for every phase (OwnPeriod up to translation, cap 256; else only as written) x D8 (C1 with
  `oriented`), deduplicated by shape. `StripIgnoredJunk` removes every isolated occurrence from the junk LifeState right before
  the max-junk comparison in ValidateFilters (only when a goal matched and max-junk is set). Warns when max-junk is not set.
  Only max-junk is affected (sort-by junk still counts all non-catalyst cells). Search itself unchanged; can only add results.
  Checked single-threaded (keep-duplicates): ex_match, max-junk 10: 2 -> 4 with block/blinker/beehive/boat/glider/tub ignored;
  casim recount: both gained results have junk 20 = 2 blocks + 2 beehives at the goal gen 98. Results nest (max-junk ⊆ with
  ignore ⊆ no max-junk). B3/S23-a5 (user_files/search_fixed.txt, 1 cat, `match 30-99 3o! oriented`, trivial-goals yes): max-junk 0
  drops exactly the 2 solutions whose stray blinkers are out of phase; temporary debug print showed the strip removing both
  blinker phases (7 -> 4, 10 -> 4). The remaining 4 cells are a pre-existing quirk (below), so those 2 stay rejected.
  Test `tests/junk-ignore.in` (4) added to suite.sh and base.txt; suite matches.
  Pre-existing quirks found (not changed): (1) match goals remove only the goal copies of the first orientation found from junk;
  copies in other orientations count as junk (ex_match result 4: 18 extra cells). (2) junk is masked by the catalysts' solo
  evolution, so an oscillating catalyst back in another phase counts its off-phase cells as junk (a5 blinker catalyst: 4 cells).
  Generator: goal type "appears anywhere, only as drawn" (type 'matcho', writes `match ... oriented`, import reads it), tip for
  MAP rules; "Not counted as extra cells" textarea (one `rle [oriented]` per line) with Life debris chips, errors per bad line,
  warning without max-junk. jsdom: round trips of junk-ignore.in, match-oriented.in, ex_match.in; other tests/*.in unchanged.
  Not tested: torus 128, symmetric searches with junk-ignore, ships as ignored junk (phase code is shared with goal-survive's OwnPeriod).

- 2026-12-16, generator: dragging fixed catalysts on the map removed (user: almost never useful). Removed `fixedAt`, the
  move branch of the map pointer handlers, the grab cursor and the "drag to move" texts; drag on the map now only adds
  rectangles (Shift = exclude), and click-to-place still works. Fixed catalysts are moved with the row's x/y and nudge arrows.
  This supersedes the drag part of 2026-12-15 item 2. Checked: rebuild, `node --check` on the page script, no leftover
  references. Not checked: in a browser or jsdom (jsdom not installed).

- 2026-12-16, generator: the catalyst warning callout (`.callout.tip`: under-oriented / missing 50+ gens) toned down
  (muted text, grey border with a dim cyan left bar, bold in normal ink instead of bright cyan). Blank rule, max-gen,
  stable-interval, num-catalyst and output now write CatForce's defaults (`rule B3/S23`, 250, 15, 2, `results.rle`)
  into the output box, so a reset shows them. Checked in jsdom (scratchpad install): reset output has those 5 lines.
  Not re-run: the 13-file import round trip (files without these lines now gain them on export, by design).

- 2026-12-16, new `sweep/cfsweep.py` (+ README, `tests/kat.sh`): runs CatForce over the product of axes
  (`values`, `range`, `rle-file`, `collide`) filled into a template's `{NAME}` / `{NAME.field}` placeholders.
  Generalises the one-off `results/glider-bait-sweep/sweep.py`. Collide: A fixed, B over all phases and rule-symmetry
  orientations, candidates = offsets where A and B come within 2 cells at the same gen (exact necessary condition, no
  scan box), dedup by canonical state at gen t-1 under the rule's table symmetries (`dedup shift` = translation only).
  Rejected/fixed during build: allowing relatively-moving objects to start within 2 cells gave 46 block classes instead
  of 6 (unreachable "already touching" states), so such pairs must start separated; stationary pairs may touch.
  Checked: q4i glider vs block/beehive/loaf/boat = same 71 canonical collisions as the old sweep (independent key
  recomputation); block jobs rerun give 166/2 and 0s as before; Life as MAP = B3/S23 counts; non-isotropic MAP keeps
  only `id`; blinker-vs-block = block-vs-blinker (9). Not done: cross-job dedup (`--merge` rebuilds results from the
  input file's own `pat`, so it can't combine jobs with different pats/baits); resuming an interrupted job mid-search.

- 2026-12-16, range/`match` goal window (user report: PDLL-biglist, B2n3/S23-q, missed a D2| block-pair + eater solution
  whose bait doubles at gen 39). Cause, inherited from every CatForce version: ValidateFilters checked range goals only
  from `successtime` (all catalysts back for stable-interval = 15 gens, here ~47); the bottom catalysts recover at 33 and
  die at 55, so the window was 47..56. Fix: new `goal-from contact|success`, default contact: range goals are checked from
  `checkFrom` = the latest first-miss gen (TargetSet::MatchedBy at multiples of the period) over the configuration's
  catalysts, capped at successtime. In [checkFrom, successtime) a goal must pass the trivial-goal test even with
  survive 0 or trivial-goals yes (else the untouched bait at gen 0 would match); baseStates is now also built when
  trivial-goals yes. From successtime on, nothing changed, so results only get added. `goal-from success` = old rule.
  Checked (1 thread): reduced PDLL file 0 -> 7 (old rule still 0; = stable-interval 5 run); all 7 re-simulated in casim:
  each has a bait copy at gen 39/41 that the catalyst-free run lacks. Suite matches (2 threads). New test
  `tests/goal-early.in` (2/7). Not checked: full PDLL-biglist, filter/andfilter/orfilter ranges in the early window,
  oscillating catalysts (first miss only checked at multiples of the period), torus 128, the generator (no goal-from field).

- 2026-12-17, fixed-cat period (user report: PDLL-biglist, B35y/S23, 0 results). Cause: CatForce builds a fixed-cat as a
  `cat` line with period 1 unless `period n` is given (no autodetection, no warning), so a fixed blinker never counts as
  recovered. With `period 2`: 1 cat 0 -> 26, 1-2 cats 0 -> 376 (first result re-simulated in casim: goal at gen 175,
  absent without catalysts, all catalysts back from gen 50). CatForce left unchanged on purpose (user: a wrong
  autodetected period couldn't be overridden there). Generator: `fixedAutoPeriod` appends `period p` to an oscillating
  fixed cat's line unless its options already contain `period`; row label shows "pN, writes period N"; such cats go to
  `#C` lines in a layout export (a legend can't carry the period); `period n` alone in the options no longer disables
  Rotate/Flip. jsdom: PDLL file without period -> line gains `period 2`, explicit `period 4` kept, re-import round trip
  identical; all 24 tests/*.in export identically to the previous page. Not checked in a real browser.
  Seen, not changed: dedup symmetries (ConfigureDuplicateRemoval) come from pat only, ignoring fixed cats (PDLL: "4
  symmetries"); unknown whether solution comparison includes the fixed cats (if not, mirror images could be merged).

- 2026-12-18, filter/`match` range step: `a-b/p` (also `a-max/p`) checks the range only at gens a, a+p, ... (g ≡ a mod p);
  `filterGenStep`, one extra condition in ValidateFilters' `inRange`. Rejected at parse: step without a range (`40/4`),
  `/0`, trailing `/`, two steps. Pure restriction, so nothing else changes. Checked (1 thread, scratch build): goal-early
  7 = 1 at gen 39 (`3-250/4`) + 6 at gen 41 (`1-250/4`), md5s equal to `39-39` / `41-41`; even step finds 0;
  ex_match (Life, U at gen 98): `5-100/3` and `6-100/2` keep it, `6-100/3`, `7-100/3`, `97-100/2` don't. New tests
  `tests/goal-step.in` (1/1), `tests/match-step.in` (1/2); rest of the suite unchanged. Generator: gen field accepts
  `/p`, help text says so (and "checked once every catalyst has been hit", stale since goal-from contact).
  Not checked: MAP rules, torus 128, the generator in a real browser. Seen, not changed: `1-` (trailing dash) parses as
  single gen 1.

- 2026-12-18, generation lists: `a-b/p,c-d/q,...` = union (goal may be found in any listed range). `filterGenRange` +
  `filterGenStep` replaced by `filterGenRanges` (vector of {first, last, step} per filter; empty = single gen). A lone
  number in a list is the range n-n (range rules: checkFrom, goal-survive, trivial test); a lone number alone is still
  a single-gen filter. Checked (1 thread): goal-early `39,41`, `39-39,41-41`, `3-250/4,1-250/4` = base 7 (same md5);
  `41,2-250/2` = the 6 of `41-41`; ex_match `1-10,98` and `6-100/3,5-100/3` keep the U, `6-100/3,7-100/3` don't; bad
  commas rejected. New tests `goal-list` (2/7), `match-list` (1/2); suite matches. Generator regex/help updated.
  Not checked: MAP rules, torus 128, the generator in a browser.

- 2026-12-21, `complete-hasslers yes|only` (off by default; search unchanged, `only` filters results). In ReportSolution after the
  torus-edge check (skipped for wrap-dependent results), `FindHassler` runs on torus states cut at (cutX, cutY): initial object =
  board minus catalysts at gens s <= c0 (c0 = first step where object+catalysts != each alone), one s per shape up to translation;
  a return at t > c0 = isolated occurrence (LifeTarget match, dead boundary) of an image under a rule symmetry m != id
  (`RuleHasPlaneIso`, same bit order as PlaneDiffGen) with all catalysts intact, T = (m, v) of finite order (T^k = id).
  Completed pattern Q = A_s + T^i(catalysts at phase s - i d), i < k. Exact return: `PlaneRun` (dense plane) d gens == T(Q) ->
  kind 0 (period = least divisor p of k d with T^(p/d)(state p mod d) == Q), else kind 2. Return with junk -> kind 1 (junk marks =
  union of T^i(J) on dead cells). Priority: completed if any, else first return. Recorded only for kept (non-duplicate) results,
  deduped by shape key (rule symmetries; kind 0 over all phases). `_hassler.rle` LifeHistory: sections per kind, catalysts 1,
  object 5, junk 4; kind 1 sorted by junk count.
  Checked: ex_match (Life, C2even) gives a p196 completed hassler (y=x reflection, 2 copies), casim: oscillator p196 from gen 0;
  the same under MAP rule A (Life + neighbourhood 239 flipped: only transpose symmetry; only that image tried) -> same p196,
  casim-checked in rule A. Symmetry lists = casim's for 4 MAP rules (NW+SE birth, A, mirror-only, top-bottom-only). 4-copy and
  blinker-phase construction checked on pi-heptomino junk entries: |Q_d xor T(Q)| == junk count exactly in most, including blinker
  catalysts with odd d (61, 110). a5 R-pentomino: a kind-2 finding, casim Q_19 != T(Q). Suite matches; new `tests/hassler.in`
  (`hassler-on`, 2 results / 1+0+1). Overhead: pi search 24.1 -> 26.8 s (10 threads, one run each).
  Rejected during build: junk returns without isolation (any shape copy inside debris: pi search 388 findings for 226 results,
  "back after 1 gen" noise).
  Not tested: a completed 4-copy (90°) hassler (none found; Life ones tend to leave gliders = junk), period < k d, symmetric
  searches other than C2even, torus 128, B0 (rejected by CatForce anyway), --merge (not supported). Generator not updated
  (use "Extra lines").

- 2026-12-21, hassler overlap filter: completions whose catalyst copies overlap (a cell of one copy's 8-connected catalyst piece is
  live in another copy or in the object, unless the other copy has exactly that piece = shared catalyst) are skipped, and the
  result's other returns are tried; `hassler-overlap yes` keeps them. Count printed at the end. ex_match: its kind-2 finding was an
  eater partially overlapping its reflected copy (temporary debug print) -> dropped; suite hassler-on now 2/1+0+0. pi search
  (Life, only): 210 candidates skipped, kept results 185 -> 172. Not checked independently of the C++ code (casim) which cells overlap.

- 2026-12-21, input checks and generator fields: `max-category-size` (>= -1) and `output-gap` (>= 0) now go through
  ParseIntOrDie (a typo became 0); `fixed-cat` number errors show its field order. Suite matches. Generator: fields for
  `goal-from`, `goal-survive`, `trivial-goals`, `complete-hasslers` (section 6), read back on import; unknown values are
  errors; `hassler-overlap` is kept in Extra lines on import. jsdom: 27 of 29 tests/*.in export as before, the other two
  (goal-trivial, hassler) now keep the keyword the old page dropped. Not checked in a real browser.
- 2026-12-21, yes/no settings: `ParseYesNo` takes yes/true/on/1 and no/false/off/0 in any case, anything else is an error
  (any unknown word, also `No`, used to count as yes). The generator lists such lines as ignored on import.
- 2026-12-24, `complete-hasslers` reworked (user: "really bad"). PDLL-biglist run (B3-ck4e5k6i/S2-in35i6c8, 5165 results) gave 2796
  findings, 2789 "interrupted by junk", 0 completed; simulating all of them to gen 2400: none has a core that repeats beyond ash
  oscillators (p8, p24). Changes: (1) completions are decided by running them (`PlaneSim`, sparse, replaces `PlaneRun`;
  `CheckCompletion`), so junk at the return no longer matters; (2) returns are looked for up to max-gen, not successtime + 3 when
  there are no goals; catalysts may still be recovering at the return; (3) new kinds 0 completed / 1 emits / 2 clean return that
  doesn't close (`CleanReturn`; also shifts and glides, dropped silently before); junk returns are only counted; (4) `only` keeps
  results with one of the new kinds, so junk-only results are gone from it; (5) `--merge` redoes the completion from .cfdata.
  Result: 2796 -> 23 findings (all kind 2), same 6 return types as a separate prototype. Matching is a direct cell check with early
  exit (LifeState::Match cost ~50 ms per result, now ~12); output identical on a 207-result sample.
  Checked: 65 p30 completions (queen bee, 6 catalysts), p196 in Life, under MAP rule A and on torus 128: period confirmed by casim.
  The old code also completed 65 there (+ 57 junk), so the gain on that search is noise only. Pi search 31.0 -> 30.8 s. Suite
  matches except hassler-on (2/1+0+0 -> 2/1+0+1, the overlapping copy is now a kind 2); new `hassler-p30`, `hassler-emit`.
  Rejected: chaining reactions of different results (T1 T2 ... of finite order). 27 clean returns of the PDLL run, words up to
  length 4: 1307 non-overlapping completions run, 0 work (prototype only, control: the p196 chained with itself).
  Not tested: oscillating catalysts with the new check, period < k d for catalysts whose period doesn't divide k d (fails by
  construction), kind 1 in a non-totalistic rule, overhead of a full search with many results.
- 2026-12-27, generator: fixed catalysts made of several islands (user report: each island became its own fixed-cat). `groupIslands` (c_ui.js) turns islands into objects, for the starting-pattern paste and
  the pasted-result import: (a) the exact shape of a `cat` line in any orientation (redone when "Set every still life... Fixed catalyst" is pressed, as cat lines are often added later); (b) islands stable only
  together (`independentGroups`: finest grouping whose parts evolve separately as they do together). Not joined: an oscillator that contains an island that is a still life alone, because a pasted hassler looks
  like that (B36/S23 p32 test). Consequence: the 56-cell pulsar phase stays in pieces (4 beehives). Independent still lifes used as one catalyst need a cat line or a manual join.
  Manual: tick boxes + Join, and Split, in the object list and the fixed list. Joins and roles are saved in the draft (`splitObjs`; roles used to be lost on reload), edits to pasted fixed rows (x, y, max-active,
  options, turns) survive a role change (`src`, `rle0`, `x0`, `y0`, `m0`). Layout export draws baits/fixed cats only if each is one island and none touch, else `#C` lines (a several-island one used to come
  back split). All objects set to fixed: rows now appear (was: nothing happened). CatForce and the meaning of layout state 5 (every island its own fixed-cat) unchanged.
  Test: `node tests/generator.js [old page]`; all tests/*.in export as before. `CatForce --check` reads 1 fixed-cat from the joined .in and .rle, 4 from the split ones. Clicked through in headless Chromium.
- 2026-12-27, layout role `fixed-whole[:max-active[:cat options]]` (CatForce.cpp `LayoutToLines`, generator `layoutToLines`): all cells of the state are one fixed-cat; one state per such catalyst. `fixed` unchanged.
  Test `tests/layout-whole` (1/2, same solutions as the equivalent `fixed-cat` line; suite matches) and two checks in `tests/generator.js`. The generator's export still writes several-island catalysts as
  `#C fixed-cat` lines, which older builds read too. Not tested: torus 128, symmetry, MAP rules.
