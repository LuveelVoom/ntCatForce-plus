# cfsweep

Runs CatForce once per combination of parameter values: every distinct collision of
an object with a set of baits, every active region in a file, a range of `max-gen`
values, or a product of these.

    python3 cfsweep.py SPEC [--list] [--check] [--only GLOB ...] [--threads N]
                            [--catforce BIN] [--casim DIR]

Needs casim (found at `../../../casim`, or `--casim DIR`, or `$CASIM`) and numpy.

## Spec file

    template glider-bait.in      # relative to the spec file
    out runs                     # default <spec name>_runs
    catforce ../CatForce/CatForce   # optional; default is the CatForce next to this folder
    axis BAIT collide pat with block beehive loaf boat  prefer-t 12
    axis MG range 80 120 20

The template is an ordinary `.in` file with placeholders `{NAME}` or `{NAME.field}`,
for example `bait {BAIT}`, `pat {BAIT.all}`, `max-gen {MG}`. Jobs are the product of
all axes, named from the axis labels (`block03_mg100`).

In each job file:
- `output` is set to `<job>.rle`;
- `full-report`, `output-list`, `unique-output` and `resume-from` lines are dropped;
- relative `include` paths are made absolute.

## Axes

| Kind | Arguments | Fields |
|---|---|---|
| `values` | `v1 v2 ...`, or `v1 \| v2 \| ...` for values containing spaces | `{N}` |
| `range` | `LO HI [STEP]` (inclusive) | `{N}` |
| `rle-file` | `FILE [gap G] [at X,Y]` | `{N}` = `rle x y`; `.rle .x .y .name` |
| `collide` | `A with B1 B2 ... [options]` | `{N}` = B as `rle x y`; `.rle .x .y .all .t .name` |

`rle-file`: each RLE in the file is one object. A file holding a single RLE is split
into objects separated by at least `G` empty rows or columns (default 5). Each object
is placed centred on the origin, or with its top-left at `X,Y`.

`collide`: A is the template's `pat` or `bait` line, or `RLE@x,y` (a built-in name works
in place of the RLE). A stays as given. The B objects are built-in names (`block beehive
loaf boat ship tub pond blinker glider`), RLEs, or `name=RLE`. Each B is tried in every
phase, every orientation (`orient as-is` to keep it as given) and every offset at which
it comes within 2 cells of A during the first `max-t` generations.

Collision definition:
- **First interaction gen `t`:** the first generation where A and B together differ from
  A and B run separately.
- **When two placements count as the same collision:** their states at gen `t − 1` are
  equal up to translation and the rule's own symmetries (taken from its table, so a
  non-isotropic MAP rule keeps more). With `dedup shift`, translation and time only. Use
  that when the catalyst list is not tried in all orientations.
- **Objects moving relative to each other** (one is a spaceship) must start with no
  cell within 2 cells of both, so every collision is one an approaching ship can
  actually produce. Stationary pairs (spark sources) may start at any non-overlapping
  offset.

Fields: `.all` is A and B together at gen 0 as `rle x y` (for `pat {N.all}`), `.t` is
the first interaction gen, `.name` is the B object's name.

Options:

| Option | Default | Meaning |
|---|---|---|
| `max-t n` | from the periods and speeds | Collisions are searched up to this gen. A warning is printed when a collision first appears close to `max-t` |
| `min-t n` | 1 | Drop collisions whose first interaction is before `n` |
| `prefer-t n` | `min-t` | Each collision is written with the placement whose `t` is nearest `n` |
| `orient all\|as-is` | `all` | |
| `dedup sym\|shift` | `sym` | |

Also writes `<out>/<axis>_collisions.rle`, with A and B at gen 0 for every collision,
one row per B object, in label order.

Coordinates everywhere are CatForce's: `x y` is the RLE's top-left corner, x right, y down.

B0 rules are rejected, as in CatForce.

## Running and results

- `--list` writes the job files and overviews and runs nothing.
- `--check` runs `CatForce --check` on each job and sums the first placements.
- A finished job leaves `<job>.done`, which holds a hash of its `.in` text. Rerunning
  the spec skips finished jobs and reruns jobs whose text changed.
- A job interrupted with Ctrl-C restarts from scratch on the next run.
- `summary.tsv`: one row per job, with every field, solutions, outcomes and seconds.
- `all_results.rle`: every job's results file stacked top to bottom, with a `#C` line
  per job.

Duplicates across jobs are **not** removed. `--merge` can't be used here: it rebuilds
results from the catalysts plus the input file's own `pat`, so it only combines runs
of the same pattern.

`tests/kat.sh`: known-answer test for the collision enumerator, about 3 s.
