#!/usr/bin/env python3
"""cfsweep: run CatForce once per combination of parameter values.

usage: cfsweep.py SPEC [--list] [--check] [--only GLOB ...] [--threads N]
                       [--catforce BIN] [--casim DIR]

SPEC is a small text file (see README.md next to this script):

    template glider-bait.in        # .in file with {NAME} / {NAME.field} placeholders
    out runs                       # job folder (default <spec>_runs), relative to SPEC
    axis BAIT collide pat with block beehive loaf boat  prefer-t 12
    axis MG range 80 120 20

Jobs are the product of all axes. Each job gets <out>/<job>.in, a log, and its
own output files. A job counts as done when <job>.done holds the hash of its
.in text, so rerunning the same spec skips finished jobs and reruns changed ones.
"""
import argparse, fnmatch, hashlib, itertools, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))

# Shapes only: whether they are still lifes/oscillators/ships is checked in the rule.
BUILTIN = {"block": "2o$2o!", "beehive": "b2o$o2bo$b2o!", "loaf": "b2o$o2bo$bobo$2bo!",
           "boat": "2o$obo$bo!", "ship": "2o$obo$b2o!", "tub": "bo$obo$bo!",
           "pond": "b2o$o2bo$o2bo$b2o!", "blinker": "3o!", "glider": "bo$2bo$3o!"}
OUTPUT_KEYS = {"output", "full-report", "output-list", "unique-output", "resume-from"}
PH = re.compile(r"\{([A-Za-z_][A-Za-z0-9_]*)(?:\.([a-z]+))?\}")


def die(msg):
    sys.exit("cfsweep: " + msg)


# ---------------------------------------------------------------- spec + template

def read_spec(path):
    spec = {"template": None, "out": None, "catforce": None, "axes": []}
    for n, raw in enumerate(open(path), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        w = line.split()
        if w[0] in ("template", "out", "catforce") and len(w) == 2:
            spec[w[0]] = w[1]
        elif w[0] == "axis" and len(w) >= 3:
            if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", w[1]):
                die(f"{path}:{n}: axis name {w[1]!r} must be letters, digits, _")
            if any(a[0] == w[1] for a in spec["axes"]):
                die(f"{path}:{n}: axis {w[1]} defined twice")
            spec["axes"].append((w[1], w[2], line.split(None, 3)[3] if len(w) > 3 else "", n))
        else:
            die(f"{path}:{n}: expected template, out, catforce or axis: {line}")
    if not spec["template"]:
        die("the spec needs a template line")
    if not spec["axes"]:
        die("the spec needs at least one axis line")
    return spec


def template_keyword(lines, key):
    """(rle, x, y) of the first `key` line; handles `key << x y` blocks."""
    for i, l in enumerate(lines):
        w = l.split("#", 1)[0].split()
        if w[:1] != [key] or len(w) < 4:
            continue
        if PH.search(l):
            die(f"the template's {key} line contains a placeholder, so it can't be used as A")
        rle = w[1]
        if rle == "<<":
            body = ""
            for r in lines[i + 1:]:
                r = r.strip()
                if not r or r[0] == "#" or r[:1] in "xX" and "=" in r:
                    continue
                body += r
                if "!" in r:
                    break
            rle = body
        return rle, int(w[2]), int(w[3])
    die(f"the template has no {key} line")


# ---------------------------------------------------------------- patterns

class Geo:
    """Pattern helpers on casim, with explicit absolute positions.
    Convention (same as CatForce pat/bait/cat lines): x y = position of the RLE's
    own top-left corner, x right, y down."""

    def __init__(self, C, rule):
        import numpy as np
        self.C, self.np, self.R = C, np, C.Rule(rule)
        self.rule = rule

    def parse(self, rle, x=0, y=0):
        p = self.C.parse_rle(rle, self.R)
        return self.C.Pattern.from_coords([(u + x, v + y) for u, v in p.coords()], self.R)

    def rle(self, p):
        """(rle, x, y) of a pattern, RLE cropped to its live cells."""
        if not p:
            return "!", 0, 0
        body = self.C.to_rle(p.cells, self.rule).split("\n", 1)[1].replace("\n", "")
        return body, p.x0, p.y0

    def history(self, p, n):
        out, q = [], p.copy()
        for _ in range(n + 1):
            out.append((q.cells, q.x0, q.y0))
            q = q.advanced(1)
        return out

    def variants(self, p, orient):
        """Distinct (orientation, phase) versions of p, each at (0,0), plus info."""
        info = p.period(2000)
        if info is None or info["kind"] == "dies":
            return None, info
        q, out, seen = p.advanced(info["start"]), [], set()
        syms = list(self.C.TRANSFORMS) if orient == "all" else ["id"]
        for k in range(info["period"]):
            for s in syms:
                v = q.transformed(s)
                key = (v.cells.shape, v.cells.tobytes())
                if key in seen:
                    continue
                seen.add(key)
                vi = v.period(2000)
                if vi is None or vi["period"] != info["period"] or vi["kind"] != info["kind"]:
                    continue  # this orientation is not the same kind of object in the rule
                out.append((s, k, v))
            q = q.advanced(1)
        return out, info

    def canon(self, cells, syms):
        T = self.C.TRANSFORMS
        return min((a.shape, a.tobytes()) for a in
                   (self.np.ascontiguousarray(T[s](cells)) for s in syms))


# ---------------------------------------------------------------- axes

def axis_values(name, args):
    if "|" in args:
        vals = [v.strip() for v in args.split("|")]
    else:
        vals = args.split()
    if not vals or any(not v for v in vals):
        die(f"axis {name}: empty value")
    lab = lambda i, v: re.sub(r"[^A-Za-z0-9.+-]+", "", v)[:16] or f"{i + 1:02d}"
    return [{"": v, "label": f"{name.lower()}{lab(i, v)}"} for i, v in enumerate(vals)]


def axis_range(name, args):
    w = args.split()
    if len(w) not in (2, 3) or not all(re.fullmatch(r"-?\d+", x) for x in w):
        die(f"axis {name}: range needs LO HI [STEP]")
    lo, hi, st = int(w[0]), int(w[1]), int(w[2]) if len(w) == 3 else 1
    if st <= 0 or hi < lo:
        die(f"axis {name}: range needs LO <= HI and STEP > 0")
    return [{"": str(v), "label": f"{name.lower()}{v}"} for v in range(lo, hi + 1, st)]


def axis_rlefile(name, args, base, G):
    w = args.split()
    if not w:
        die(f"axis {name}: rle-file needs a file name")
    path = os.path.join(base, w[0])
    opt = dict(zip(w[1::2], w[2::2]))
    gap = int(opt.get("gap", 5))
    text = open(path).read()
    pats = [p for p, _ in G.C.parse_rle_all(text, G.R)]
    if len(pats) == 1:  # one RLE: split it into objects separated by >= gap empty cells
        p = pats[0]
        pieces = G.C._regroup([(p.cells, p.x0, p.y0)], gap) if p else []
        pieces.sort(key=lambda t: (t[2], t[1]))
        pats = [G.C.Pattern(G.R, a, x, y) for a, x, y in pieces]
    at = opt.get("at")
    items = []
    for i, p in enumerate(pats):
        if not p:
            continue
        rle, _, _ = G.rle(p)
        h, wd = p.cells.shape
        if at:
            x, y = (int(v) for v in at.split(","))
        else:
            x, y = -(wd // 2), -(h // 2)
        items.append({"": f"{rle} {x} {y}", "rle": rle, "x": str(x), "y": str(y),
                      "name": str(i + 1), "label": f"{name.lower()}{i + 1:03d}"})
    print(f"{name}: {len(items)} object(s) from {w[0]}")
    return items


def axis_collide(name, args, tmpl_lines, G, out_dir):
    w = args.split()
    if "with" not in w:
        die(f"axis {name}: collide needs  A with B1 [B2 ...] [options]")
    a_spec = w[:w.index("with")]
    rest = w[w.index("with") + 1:]
    opts, objs, i = {}, [], 0
    keys = {"max-t", "min-t", "prefer-t", "orient", "dedup"}
    while i < len(rest):
        if rest[i] in keys:
            if i + 1 >= len(rest):
                die(f"axis {name}: {rest[i]} needs a value")
            opts[rest[i]] = rest[i + 1]
            i += 2
        else:
            objs.append(rest[i])
            i += 1
    if len(a_spec) != 1 or not objs:
        die(f"axis {name}: collide needs exactly one A and at least one B")
    # A: the template's pat/bait line, or RLE@x,y / builtin@x,y
    a = a_spec[0]
    if a in ("pat", "bait"):
        A = G.parse(*template_keyword(tmpl_lines, a))
    else:
        m = re.fullmatch(r"(.+)@(-?\d+),(-?\d+)", a)
        if not m:
            die(f"axis {name}: A must be pat, bait, or RLE@x,y")
        A = G.parse(BUILTIN.get(m.group(1), m.group(1)), int(m.group(2)), int(m.group(3)))
    if not A:
        die(f"axis {name}: A is empty")
    Bs = []
    for o in objs:
        nm, _, rle = o.partition("=")
        if not rle:
            nm, rle = (o, BUILTIN[o]) if o in BUILTIN else (f"obj{len(Bs) + 1}", o)
        if not re.fullmatch(r"[A-Za-z0-9_]+", nm):
            die(f"axis {name}: object name {nm!r} must be letters, digits, _")
        Bs.append((nm, rle))
    orient = opts.get("orient", "all")
    if orient not in ("all", "as-is"):
        die(f"axis {name}: orient must be all or as-is")
    dedup = opts.get("dedup", "sym")
    if dedup not in ("sym", "shift"):
        die(f"axis {name}: dedup must be sym or shift")
    syms = G.R.symmetries() if dedup == "sym" else ["id"]
    from fractions import Fraction as Fr
    a_info = A.period(2000)
    if a_info is None or a_info["kind"] == "dies":
        die(f"axis {name}: A is not periodic in {G.rule} (dies or no period <= 2000)")
    vel = lambda i: (Fr(i["dx"], i["period"]), Fr(i["dy"], i["period"]))
    # generations a moving object needs to close a 4-cell gap, about
    approach = lambda i: (i["period"] * -(-4 // max(abs(i["dx"]), abs(i["dy"])))) if i["dx"] or i["dy"] else 0
    pmax, slow, vars_, moving = a_info["period"], approach(a_info), {}, {}
    for nm, rle in Bs:
        v, info = G.variants(G.parse(rle), orient)
        if not v:
            die(f"axis {name}: {nm} ({rle}) is not periodic in {G.rule} (dies or no period <= 2000)")
        vars_[nm] = v
        # Objects moving relative to each other must start apart; see the README.
        moving[nm] = vel(info) != vel(a_info)
        pmax, slow = max(pmax, info["period"]), max(slow, approach(info))
        print(f"{name}: {nm} is a {info['kind']}, p{info['period']}, {len(v)} orientation/phase version(s)")
    min_t = int(opts.get("min-t", 1))
    prefer = int(opts.get("prefer-t", min_t))
    max_t = int(opts.get("max-t", max(prefer, min_t) + 2 * pmax + 2 * slow + 10))
    if min_t < 1 or max_t < min_t:
        die(f"axis {name}: need 1 <= min-t <= max-t")

    np = G.np
    HA = G.history(A, max_t)
    A0 = set(A.coords())
    near0 = {(x + i, y + j) for x, y in A0 for i in range(-2, 3) for j in range(-2, 3)}
    D = np.array([(dx, dy) for dx in range(-2, 3) for dy in range(-2, 3)])
    items, t0 = [], time.time()
    for nm, rle in Bs:
        classes = {}
        for s, k, V in vars_[nm]:
            HB = G.history(V, max_t)
            # Interaction at gen t needs live cells of A and B within distance 2 at gen t-1.
            cand = set()
            for g in range(max_t):
                ya, xa = np.nonzero(HA[g][0])
                yb, xb = np.nonzero(HB[g][0])
                if not xa.size or not xb.size:
                    continue
                pa = np.stack([xa + HA[g][1], ya + HA[g][2]], 1)
                pb = np.stack([xb + HB[g][1], yb + HB[g][2]], 1)
                d = (pa[:, None, :] - pb[None, :, :]).reshape(-1, 2)
                d = np.unique(d, axis=0)
                d = (d[:, None, :] + D[None, :, :]).reshape(-1, 2)
                cand.update(map(tuple, np.unique(d, axis=0).tolist()))
            b0 = V.coords()
            for dx, dy in sorted(cand):
                bc = [(x + dx, y + dy) for x, y in b0]
                if (near0 if moving[nm] else A0).intersection(bc):
                    continue
                P = G.C.Pattern.from_coords(list(A0) + bc, G.R)
                prev = P.cells
                for t in range(1, max_t + 1):
                    P.step()
                    ea, eb = HA[t], HB[t]
                    exp, ex, ey = G.C._assemble([ea, (eb[0], eb[1] + dx, eb[2] + dy)])
                    if (P.cells.shape != exp.shape or (P.x0, P.y0) != (ex, ey)
                            or not np.array_equal(P.cells, exp)):
                        key = G.canon(prev, syms)
                        score = (abs(t - prefer) if t >= min_t else 10 ** 6, max(abs(dx), abs(dy)), dy, dx)
                        if key not in classes or score < classes[key][0]:
                            classes[key] = (score, t, V, dx, dy, min(t, classes[key][5]) if key in classes else t)
                        elif t < classes[key][5]:
                            classes[key] = classes[key][:5] + (t,)
                        break
                    prev = P.cells
        kept = sorted((c for c in classes.values() if c[0][0] < 10 ** 6), key=lambda c: (c[1], c[4], c[3]))
        dropped = len(classes) - len(kept)
        late = sum(c[5] > max_t - 2 * pmax for c in classes.values())
        if late and moving[nm]:
            print(f"{name}: warning: {late} {nm} collision(s) first appear within {2 * pmax} gens of max-t "
                  f"{max_t}; raise max-t and compare the counts")
        for j, (_, t, V, dx, dy, _t) in enumerate(kept):
            Bp = G.C.Pattern.from_coords([(x + dx, y + dy) for x, y in V.coords()], G.R)
            brle, bx, by = G.rle(Bp)
            allp = G.C.Pattern.from_coords(list(A0) + Bp.coords(), G.R)
            arle, ax, ay = G.rle(allp)
            items.append({"": f"{brle} {bx} {by}", "rle": brle, "x": str(bx), "y": str(by),
                          "all": f"{arle} {ax} {ay}", "t": str(t), "name": nm,
                          "label": f"{nm}{j + 1:02d}", "_all": allp})
        print(f"{name}: {nm}: {len(kept)} distinct collision(s)"
              + (f" ({dropped} more only with first interaction before min-t {min_t})" if dropped else ""))
    print(f"{name}: max-t {max_t}, dedup {dedup} ({', '.join(syms)}), {time.time() - t0:.1f} s")
    write_overview(G, items, os.path.join(out_dir, f"{name}_collisions.rle"), name)
    for it in items:
        del it["_all"]
    return items


def write_overview(G, items, path, name):
    """A and B at gen 0, one row per B object, in label order."""
    if not items:
        return
    size = max(max(it["_all"].cells.shape) for it in items) + 10
    cells, rows, y, last = [], [], -1, None
    for it in items:
        if it["name"] != last:
            y, x, last = y + 1, 0, it["name"]
            rows.append(f"#C row {y + 1}: {it['name']}, labels {it['label']}...")
        p = it["_all"]
        cells += [(u - p.x0 + x * size, v - p.y0 + y * size) for u, v in p.coords()]
        x += 1
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(f"#C {name}: collisions at gen 0 on a {size}-cell grid, left to right in label order\n")
        f.write("\n".join(rows) + "\n")
        f.write(G.C.Pattern.from_coords(cells, G.R).to_rle(G.rule) + "\n")


# ---------------------------------------------------------------- jobs

def fill(lines, job, tmpl_dir):
    """Substitute placeholders; drop output-file lines; make include paths absolute."""
    out = []
    for l in lines:
        def sub(m):
            ax, field = m.group(1), m.group(2) or ""
            if ax not in job:
                die(f"template uses {{{m.group(0)[1:-1]}}} but there is no axis {ax}")
            if field not in job[ax] or field == "label":
                die(f"axis {ax} has no field .{field} (has: "
                    + ", ".join("." + k if k else "{" + ax + "}" for k in job[ax] if k != "label") + ")")
            return job[ax][field]
        l = PH.sub(sub, l)
        w = l.split()
        if w[:1] and w[0] in OUTPUT_KEYS:
            continue
        if w[:1] == ["include"] and len(w) >= 2:
            p = l.strip()[7:].strip()
            if not os.path.isabs(p):
                l = "include " + os.path.normpath(os.path.join(tmpl_dir, p))
        out.append(l)
    return out


def result_counts(path):
    try:
        with open(path) as f:
            m = re.search(r"(\d+) solution\(s\) in (\d+) row", f.readline())
        return (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    except OSError:
        return None


def stack_results(G, jobs, out_dir, path):
    """All jobs' result RLEs one below the other (no deduplication across jobs)."""
    cells, notes, y = [], [], 0
    for name, _ in jobs:
        rp = os.path.join(out_dir, name + ".rle")
        if not os.path.exists(rp):
            continue
        try:
            ps = G.C.parse_rle_all(open(rp).read(), G.R)
        except ValueError:
            continue
        cs = [c for p, _ in ps for c in p.coords()]
        if not cs:
            continue
        mx, my = min(u for u, _ in cs), min(v for _, v in cs)
        h = max(v for _, v in cs) - my + 1
        notes.append(f"#C y = {y}: {name}")
        cells += [(u - mx, v - my + y) for u, v in cs]
        y += h + 30
    if cells:
        with open(path, "w") as f:
            f.write("#C cfsweep: each job's results file, top to bottom (duplicates across jobs not removed)\n")
            f.write("\n".join(notes) + "\n" + G.C.Pattern.from_coords(cells, G.R).to_rle(G.rule) + "\n")
    return len(notes)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("spec")
    ap.add_argument("--list", action="store_true", help="write the job .in files and overviews, run nothing")
    ap.add_argument("--check", action="store_true", help="run CatForce --check on every job, sum the placements")
    ap.add_argument("--only", nargs="+", metavar="GLOB", help="run only jobs whose name matches")
    ap.add_argument("--threads", type=int, help="passed to CatForce as --threads")
    ap.add_argument("--catforce", help="CatForce binary (default: spec's catforce line, else ../CatForce/CatForce)")
    ap.add_argument("--casim", help="casim folder (default: ../../../casim from this script)")
    a = ap.parse_args()

    spec_dir = os.path.dirname(os.path.abspath(a.spec))
    spec = read_spec(a.spec)
    for cand in [a.casim, os.environ.get("CASIM"), os.path.join(HERE, "../../../casim")]:
        if cand and os.path.exists(os.path.join(cand, "casim.py")):
            sys.path.insert(0, os.path.abspath(cand))
            break
    try:
        import casim as C
    except ImportError:
        die("casim.py not found: use --casim DIR or set CASIM")

    tpath = os.path.join(spec_dir, spec["template"])
    tmpl = open(tpath).read().splitlines()
    rule = next((l.split()[1] for l in tmpl if l.split()[:1] == ["rule"] and len(l.split()) > 1), "B3/S23")
    G = Geo(C, rule)
    if G.R.b0:
        die(f"rule {rule} has B0, which CatForce rejects")
    out_dir = os.path.join(spec_dir, spec["out"] or os.path.splitext(os.path.basename(a.spec))[0] + "_runs")
    os.makedirs(out_dir, exist_ok=True)
    cf = a.catforce or (os.path.join(spec_dir, spec["catforce"]) if spec["catforce"]
                        else os.path.join(HERE, "../CatForce/CatForce"))
    cf = os.path.abspath(cf)

    used = {m.group(1) for l in tmpl for m in PH.finditer(l)}
    axes = []
    for name, kind, args, n in spec["axes"]:
        if name not in used:
            print(f"note: axis {name} is not used in the template (jobs differ only in name)")
        if kind == "values":
            items = axis_values(name, args)
        elif kind == "range":
            items = axis_range(name, args)
        elif kind == "rle-file":
            items = axis_rlefile(name, args, spec_dir, G)
        elif kind == "collide":
            items = axis_collide(name, args, tmpl, G, out_dir)
        else:
            die(f"line {n}: unknown axis kind {kind!r} (values, range, rle-file, collide)")
        if not items:
            die(f"axis {name} has no values")
        axes.append((name, items))
    dropped = sorted({l.split()[0] for l in tmpl if l.split()[:1] and l.split()[0] in OUTPUT_KEYS})
    if dropped:
        print("note: template lines dropped, each job writes its own <job>.rle: " + ", ".join(dropped))

    jobs = []
    for combo in itertools.product(*(items for _, items in axes)):
        job = {name: it for (name, _), it in zip(axes, combo)}
        jname = "_".join(it["label"] for it in combo)
        lines = fill(tmpl, job, os.path.dirname(tpath))
        lines.insert(0, "# cfsweep job " + jname + ": " + "; ".join(
            f"{n}={job[n]['']}" for n, _ in axes))
        lines.append(f"output {jname}.rle")
        text = "\n".join(lines) + "\n"
        with open(os.path.join(out_dir, jname + ".in"), "w") as f:
            f.write(text)
        jobs.append((jname, job, hashlib.sha1(text.encode()).hexdigest()))
    fields = [(n, k) for n, items in axes for k in items[0] if k != "label"]
    with open(os.path.join(out_dir, "jobs.tsv"), "w") as f:
        f.write("job\t" + "\t".join(n + ("." + k if k else "") for n, k in fields) + "\n")
        for jname, job, _ in jobs:
            f.write(jname + "\t" + "\t".join(job[n][k] for n, k in fields) + "\n")
    print(f"{len(jobs)} job(s); .in files and jobs.tsv in {out_dir}")
    if a.list:
        return
    if not os.access(cf, os.X_OK):
        die(f"CatForce binary not found: {cf}")
    run = [(j, h) for j, _, h in jobs if not a.only or any(fnmatch.fnmatch(j, g) for g in a.only)]
    extra = ["--threads", str(a.threads)] if a.threads else []

    if a.check:
        total = 0
        for j, _ in run:
            r = subprocess.run([cf, j + ".in", "--check"] + extra, cwd=out_dir, capture_output=True, text=True)
            m = re.search(r"first placements: (\d+)", r.stdout)
            n = int(m.group(1)) if m else None
            total += n or 0
            print(f"{j}: " + (f"{n} first placements" if n is not None else
                              "exit %d: %s" % (r.returncode, (r.stdout + r.stderr).strip().splitlines()[-1:])))
        print(f"total {total} first placements over {len(run)} job(s)")
        return

    def done(j, h):
        p = os.path.join(out_dir, j + ".done")
        return os.path.exists(p) and open(p).read().split()[:1] == [h]

    todo = [(j, h) for j, h in run if not done(j, h)]
    print(f"{len(run) - len(todo)} already done, {len(todo)} to run")
    times = {}
    t_start = time.time()
    try:
        for k, (j, h) in enumerate(todo):
            print(f"[{k + 1}/{len(todo)}] {j} ...", end=" ", flush=True)
            t1 = time.time()
            with open(os.path.join(out_dir, j + ".log"), "w") as log:
                rc = subprocess.run([cf, j + ".in"] + extra, cwd=out_dir,
                                    stdout=log, stderr=subprocess.STDOUT).returncode
            if rc != 0:
                print(f"exit code {rc}, see {j}.log; stopping")
                break
            times[j] = time.time() - t1
            with open(os.path.join(out_dir, j + ".done"), "w") as f:
                f.write(f"{h} {times[j]:.1f}\n")
            s, r = result_counts(os.path.join(out_dir, j + ".rle")) or (0, 0)
            print(f"{s} solutions, {r} outcomes, {times[j]:.1f} s")
    except KeyboardInterrupt:
        print("\ninterrupted; the current job is not marked done and restarts from scratch next time")

    with open(os.path.join(out_dir, "summary.tsv"), "w") as f:
        f.write("job\t" + "\t".join(n + ("." + k if k else "") for n, k in fields)
                + "\tdone\tsolutions\toutcomes\tseconds\n")
        for jname, job, h in jobs:
            c = result_counts(os.path.join(out_dir, jname + ".rle")) if done(jname, h) else None
            sec = open(os.path.join(out_dir, jname + ".done")).read().split()[1:2] if c else []
            f.write(jname + "\t" + "\t".join(job[n][k] for n, k in fields) + "\t"
                    + ("yes\t%d\t%d\t%s" % (c + (sec[0] if sec else "",)) if c else "no\t\t\t") + "\n")
    finished = [(j, job) for j, job, h in jobs if done(j, h)]
    n = stack_results(G, finished, out_dir, os.path.join(out_dir, "all_results.rle"))
    print(f"{len(finished)}/{len(jobs)} jobs done, {time.time() - t_start:.0f} s this run; summary.tsv"
          + (f", all_results.rle ({n} job(s) with results)" if n else ""))


if __name__ == "__main__":
    main()
