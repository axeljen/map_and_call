#!/usr/bin/env python3
"""
Consolidate several map_and_call output folders into one.

Usage:
    consolidate_runs.py -o OUTDIR [--mode link|copy|move] [--prefer RUN ...] [--dry-run] RUN [RUN ...]

OUTDIR may be one of the input runs (it is then extended in place) or a new folder.

Rules
-----
* Per-sample outputs (bam/cram + indexes, downsampled bams, mapping depths, dedup
  metrics, qualimap pdfs, per-sample fastqc folders, damage profiles, clean reads,
  mask files) are grouped per (folder, sample). If more than one run has outputs for
  the same sample in the same folder and they are not byte-identical (same file
  names, same content), that is a clash -- e.g. X.dedup.cram in one run and
  X.dedup.bam in another.
* Rows in 01_reports/summary_statistics.tsv are keyed on sample_id: missing rows
  are added, identical duplicate rows are fine, differing duplicate rows clash.
* Run-level outputs (multiqc reports, variant stats, joint VCFs) that differ between
  runs are all kept side by side, renamed <run>_<original name>.
* Everything else (reference genome, pipeline_info, unknown files) is merged by
  file name; same name with different content clashes.
* Clashes abort (exit 2) before anything is written, unless --prefer names a run
  that has a version of the clashing item; the first matching --prefer wins.
  --prefer can be given several times as a priority order.

Modes: link (hard links; falls back to copy across filesystems), copy, move.
Input runs other than OUTDIR are never modified except in --mode move, where the
chosen files are moved out of them (files that lost a clash stay where they were).
Inside OUTDIR, files that lose a clash are deleted and run-level files that need
a run tag are renamed. Every action is logged to
OUTDIR/pipeline_info/consolidation_<timestamp>.tsv.
"""

import argparse
import csv
import datetime
import errno
import filecmp
import fnmatch
import os
import shutil
import sys

# Directory patterns (relative to a run root) and how their immediate entries are treated.
PER_SAMPLE = [
    "00_input_data/01_clean_reads",
    "01_reports/00_fastqc/*/sample_fastqc_reports",
    "01_reports/01_qualimap/*",
    "01_reports/03_damage_profiles",
    "02_bamfiles",
    "02_bamfiles/*",
    "03_genotypes/02_maskfiles",
]
RUN_LEVEL = [
    "01_reports/00_fastqc",
    "01_reports/00_fastqc/*",
    "01_reports/02_variantstats/*",
    "03_genotypes/00_raw_variants",
    "03_genotypes/01_filtered_variants",
]
SUMMARY = "01_reports/summary_statistics.tsv"


def pmatch(rel, pattern):
    """Glob match per path segment ('*' never crosses '/')."""
    a, b = rel.split("/"), pattern.split("/")
    return len(a) == len(b) and all(fnmatch.fnmatchcase(x, y) for x, y in zip(a, b))


def classify(reldir):
    for p in PER_SAMPLE:
        if pmatch(reldir, p):
            return "sample"
    for p in RUN_LEVEL:
        if pmatch(reldir, p):
            return "runlevel"
    return "generic"


def is_category_dir(rel):
    return any(pmatch(rel, p) for p in PER_SAMPLE + RUN_LEVEL)


def die(msg, code=1):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(code)


# ── identity checks ──────────────────────────────────────────────────────────────

def same_file(a, b):
    sa, sb = os.stat(a), os.stat(b)
    if (sa.st_dev, sa.st_ino) == (sb.st_dev, sb.st_ino):
        return True
    if sa.st_size != sb.st_size:
        return False
    return filecmp.cmp(a, b, shallow=False)


def tree_files(path):
    """Relative paths of all files below path (or [''] if path is a file)."""
    if not os.path.isdir(path):
        return [""]
    out = []
    for root, _, files in os.walk(path):
        for f in files:
            out.append(os.path.relpath(os.path.join(root, f), path))
    return sorted(out)


def same_entry(a, b):
    if os.path.isdir(a) != os.path.isdir(b):
        return False
    fa, fb = tree_files(a), tree_files(b)
    if fa != fb:
        return False
    if not os.path.isdir(a):
        return same_file(a, b)
    return all(same_file(os.path.join(a, f), os.path.join(b, f)) for f in fa)


def same_version(va, vb):
    """A version is {entry name: absolute path}."""
    if va.keys() != vb.keys():
        return False
    return all(same_entry(va[k], vb[k]) for k in va)


# ── scanning ─────────────────────────────────────────────────────────────────────

class Run:
    def __init__(self, path):
        self.path = os.path.realpath(path)
        self.name = os.path.basename(self.path.rstrip("/"))
        self.items = []  # (kind, reldir, entry_name, abs_path)
        self.summary = None

    def scan(self):
        self._walk("")

    def _walk(self, reldir):
        absdir = os.path.join(self.path, reldir)
        kind = classify(reldir) if reldir else "generic"
        for name in sorted(os.listdir(absdir)):
            rel = os.path.join(reldir, name) if reldir else name
            ap = os.path.join(absdir, name)
            if os.path.isdir(ap) and (kind == "generic" or is_category_dir(rel)):
                self._walk(rel)
            elif rel == SUMMARY:
                self.summary = ap
            else:
                self.items.append((kind, reldir, name, ap))


def collect_samples(runs):
    samples = set()
    for r in runs:
        for kind, reldir, name, ap in r.items:
            if reldir == "02_bamfiles" and (".bam" in name or ".cram" in name):
                samples.add(name.split(".")[0])
            elif reldir.endswith("sample_fastqc_reports") and os.path.isdir(ap):
                samples.add(name)
            elif reldir.startswith("01_reports/01_qualimap/") and name.endswith("_qualimap.pdf"):
                samples.add(name[: -len("_qualimap.pdf")])
        if r.summary:
            with open(r.summary) as fh:
                rd = csv.reader(fh, delimiter="\t")
                next(rd, None)
                samples.update(row[0] for row in rd if row)
    return samples


def sample_of(name, samples):
    best = None
    for s in samples:
        if name == s or name.startswith(s + ".") or name.startswith(s + "_"):
            if best is None or len(s) > len(best):
                best = s
    return best


# ── planning ─────────────────────────────────────────────────────────────────────

def pick(versions, prefer, label, conflicts, outrun):
    """versions: list of (run, version). Returns (winner_run, winner_version, losers)."""
    groups = []  # list of lists of (run, version) that are identical
    for rv in versions:
        for g in groups:
            if same_version(g[0][1], rv[1]):
                g.append(rv)
                break
        else:
            groups.append([rv])
    if len(groups) == 1:
        g = groups[0]
        # prefer the copy already in OUTDIR (no-op), else the first run
        for run, v in g:
            if run is outrun:
                return run, v, []
        return g[0][0], g[0][1], []
    for pref in prefer:
        for g in groups:
            for run, v in g:
                if run.name == pref:
                    losers = [rv for gg in groups if gg is not g for rv in gg]
                    return run, v, losers
    desc = "; ".join(
        "[" + ", ".join(r.name for r, _ in g) + "]: " + ", ".join(sorted(g[0][1])) for g in groups
    )
    conflicts.append(f"{label}: differs between runs -> {desc}")
    return None, None, []


def plan(runs, outdir, prefer):
    outrun = next((r for r in runs if r.path == outdir), None)
    samples = collect_samples(runs)
    conflicts = []
    place = []    # (src_abs, dest_rel, run) -- src may already be in OUTDIR
    remove = []   # abs paths inside OUTDIR to delete (lost a clash)
    notes = []

    per_sample, runlevel, generic = {}, {}, {}
    for r in runs:
        for kind, reldir, name, ap in r.items:
            if kind == "sample":
                s = sample_of(name, samples)
                if s is None:
                    generic.setdefault(os.path.join(reldir, name), {}).setdefault(r, {})[name] = ap
                else:
                    per_sample.setdefault((reldir, s), {}).setdefault(r, {})[name] = ap
            elif kind == "runlevel":
                runlevel.setdefault(os.path.join(reldir, name), {}).setdefault(r, {})[name] = ap
            else:
                generic.setdefault(os.path.join(reldir, name), {}).setdefault(r, {})[name] = ap

    def resolve(groups, labeller, destdir):
        for key in sorted(groups, key=str):
            versions = list(groups[key].items())
            win, v, losers = pick(versions, prefer, labeller(key), conflicts, outrun)
            if win is None:
                continue
            for name, ap in v.items():
                place.append((ap, os.path.join(destdir(key), name), win))
            for run, lv in losers:
                notes.append(f"{labeller(key)}: using {win.name}, ignoring {run.name}")
                if run is outrun:
                    remove.extend(lv.values())

    resolve(per_sample, lambda k: f"sample {k[1]} in {k[0]}", lambda k: k[0])
    resolve(generic, lambda k: k, lambda k: os.path.dirname(k))

    for key in sorted(runlevel):
        versions = list(runlevel[key].items())
        reldir, name = os.path.split(key)
        first = versions[0][1]
        if all(same_version(first, v) for _, v in versions[1:]):
            r = next((r for r, _ in versions if r is outrun), versions[0][0])
            place.append((runlevel[key][r][name], key, r))
        else:
            for r, v in versions:
                place.append((v[name], os.path.join(reldir, f"{r.name}_{name}"), r))
            notes.append(f"{key}: differs between runs, kept as <run>_{name}")

    # summary statistics
    summary = None
    srcs = [r for r in runs if r.summary]
    if srcs:
        header, rows = None, {}
        for r in srcs:
            with open(r.summary) as fh:
                rd = csv.reader(fh, delimiter="\t")
                h = next(rd, None)
                if h is None:
                    continue
                if header is None:
                    header = h
                elif h != header:
                    conflicts.append(f"{SUMMARY}: header in {r.name} differs from {srcs[0].name}")
                    continue
                for row in rd:
                    if row:
                        rows.setdefault(row[0], {}).setdefault(r, {"row": row})
        merged = []
        for sid, byrun in rows.items():
            groups = []
            for r, d in byrun.items():
                for g in groups:
                    if g[0][1]["row"] == d["row"]:
                        g.append((r, d))
                        break
                else:
                    groups.append([(r, d)])
            if len(groups) == 1:
                merged.append(groups[0][0][1]["row"])
                continue
            chosen = None
            for pref in prefer:
                for g in groups:
                    if any(r.name == pref for r, _ in g):
                        chosen = g[0][1]["row"]
                        notes.append(f"summary_statistics row {sid}: using {pref}")
                        break
                if chosen:
                    break
            if chosen is None:
                conflicts.append(
                    f"summary_statistics row {sid}: differs between runs "
                    + ", ".join(r.name for r in byrun)
                )
            else:
                merged.append(chosen)
        if header is not None:
            summary = (header, merged)

    # destination collisions
    seen = {}
    for src, dest, r in place:
        if dest in seen and not same_entry(seen[dest], src):
            conflicts.append(f"{dest}: two different sources map to the same output path")
        seen[dest] = src

    return outrun, place, remove, summary, conflicts, notes


# ── execution ────────────────────────────────────────────────────────────────────

class Executor:
    def __init__(self, outdir, mode, dry, log):
        self.outdir, self.mode, self.dry, self.log = outdir, mode, dry, log
        self.warned_xdev = False
        self.removed = set()

    def record(self, action, src, dest, note=""):
        self.log.append((action, src, dest, note))

    def _place_file(self, src, dest):
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        if self.mode == "move":
            shutil.move(src, dest)
        elif self.mode == "copy":
            shutil.copy2(src, dest)
        else:
            try:
                os.link(src, dest)
            except OSError as e:
                if e.errno != errno.EXDEV:
                    raise
                if not self.warned_xdev:
                    print("WARNING: hard links not possible across filesystems, copying", file=sys.stderr)
                    self.warned_xdev = True
                shutil.copy2(src, dest)

    def place(self, src, dest_rel, run, outrun):
        dest = os.path.join(self.outdir, dest_rel)
        if os.path.realpath(src) == os.path.realpath(dest):
            self.record("keep", src, dest)
            return
        if run is outrun:  # rename inside OUTDIR (run tag)
            self.record("rename", src, dest)
            if not self.dry:
                os.makedirs(os.path.dirname(dest), exist_ok=True)
                os.rename(src, dest)
            return
        if os.path.lexists(dest) and dest not in self.removed:
            if same_entry(src, dest):
                self.record("skip_identical", src, dest)
                return
            die(f"{dest} already exists with different content (should have been planned)")
        self.record(self.mode, src, dest)
        if self.dry:
            return
        if os.path.isdir(src):
            for f in tree_files(src):
                self._place_file(os.path.join(src, f), os.path.join(dest, f))
            if self.mode == "move":
                shutil.rmtree(src)
        else:
            self._place_file(src, dest)

    def remove(self, path):
        self.record("delete", path, "", "lost clash")
        self.removed.add(path)
        if self.dry:
            return
        if os.path.isdir(path) and not os.path.islink(path):
            shutil.rmtree(path)
        else:
            os.unlink(path)

    def write_summary(self, header, rows):
        dest = os.path.join(self.outdir, SUMMARY)
        self.record("write", "", dest, f"{len(rows)} rows")
        if self.dry:
            return
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        tmp = dest + ".tmp"
        with open(tmp, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(rows)
        os.replace(tmp, dest)  # replaces, never writes through an existing hard link


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="map_and_call output folders")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--mode", choices=["link", "copy", "move"], default="link")
    ap.add_argument("--prefer", action="append", default=[],
                    help="run (folder name or path) that wins clashes; repeat for a priority order")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("-v", "--verbose", action="store_true", help="print every action")
    a = ap.parse_args()

    outdir = os.path.realpath(a.outdir)
    runs = []
    for p in a.runs:
        if not os.path.isdir(p):
            die(f"input folder not found: {p}")
        r = Run(p)
        if any(x.path == r.path for x in runs):
            die(f"input given twice: {p}")
        runs.append(r)
    names = [r.name for r in runs]
    if len(set(names)) != len(names):
        die("input folders must have distinct names (used as run tags): " + ", ".join(names))
    for r in runs:
        if r.path != outdir and (outdir + "/").startswith(r.path + "/"):
            die(f"output folder is inside input {r.path}")
        if r.path != outdir and (r.path + "/").startswith(outdir + "/"):
            die(f"input {r.path} is inside the output folder")
    prefer = []
    for p in a.prefer:
        n = os.path.basename(os.path.realpath(p).rstrip("/")) if os.path.isdir(p) else p
        if n not in names:
            die(f"--prefer {p} is not one of the input runs ({', '.join(names)})")
        prefer.append(n)

    for r in runs:
        r.scan()
    outrun, place, remove, summary, conflicts, notes = plan(runs, outdir, prefer)

    for n in notes:
        print(f"NOTE: {n}")
    if conflicts:
        for c in conflicts:
            print(f"CLASH: {c}", file=sys.stderr)
        die(f"{len(conflicts)} unresolved clash(es); nothing written. Use --prefer RUN to resolve.", 2)

    log = []
    ex = Executor(outdir, a.mode, a.dry_run, log)
    for p in remove:
        ex.remove(p)
    # renames inside OUTDIR first so later placements never hit a stale name
    for src, dest, run in sorted(place, key=lambda x: x[2] is not outrun):
        ex.place(src, dest, run, outrun)
    if summary:
        ex.write_summary(*summary)

    counts = {}
    for action, *_ in log:
        counts[action] = counts.get(action, 0) + 1
    if a.verbose or a.dry_run:
        for action, src, dest, note in log:
            print(f"{action}\t{src}\t{dest}\t{note}")
    print(("DRY RUN: " if a.dry_run else "") + "summary: " +
          ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))

    if not a.dry_run:
        ts = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
        lp = os.path.join(outdir, "pipeline_info", f"consolidation_{ts}.tsv")
        os.makedirs(os.path.dirname(lp), exist_ok=True)
        with open(lp, "w") as fh:
            fh.write(f"# consolidate_runs.py mode={a.mode} prefer={','.join(prefer)} runs={' '.join(r.path for r in runs)}\n")
            fh.write("action\tsource\tdestination\tnote\n")
            for row in log:
                fh.write("\t".join(row) + "\n")
        print(f"log written to {lp}")


if __name__ == "__main__":
    main()
