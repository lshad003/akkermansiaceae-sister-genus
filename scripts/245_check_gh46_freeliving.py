#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Read-only (2026-12-07): GH46 prevalence in free-living Akkermansiaceae with the exact logic of
# repo scripts/60_cazy_by_freeliving_genus.py (census, dbCAN dirs, E <= 1e-10, coverage >= 0.30).
# Also prints the free-living genus list in repo scripts/59_* to pin the 280-genome set.
import csv, os, glob, re, collections
BASE = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
RUM = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent/results/dbcan_allphyla"
CEN = BASE + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"
DIRS = [BASE + "/results/" + d for d in ("dbcan_verru", "dbcan_bact_refs", "dbcan_ehi_amphibian",
        "dbcan_ehi_nonamph", "dbcan_endo_allphyla", "dbcan_flavo_refs", "dbcan_scaffold")] + [RUM]
E = 1e-10
COV = 0.30
FREE8 = ["Luteolibacter", "Haloferula", "Rubritalea", "Roseibacillus", "Roseibacillus_B",
         "SW10", "Oceaniferula", "UBA956"]
FREE10 = FREE8 + ["WTJZ01", "Persicirhabdus"]

print("== free-living genus list in repo scripts/59_*")
for p in sorted(glob.glob(REPO + "/scripts/59_*")):
    for i, l in enumerate(open(p, errors="replace"), 1):
        if re.search(r"Luteolibacter|Persicirhabdus|WTJZ01|FREE", l):
            print("  %s:%d: %s" % (os.path.basename(p), i, l.rstrip()[:170]))

rows = [r for r in csv.DictReader(open(CEN), delimiter="\t") if r["annotated"] == "1"]
def gen(r):
    return (r["genus"] or "").strip()
idx = {}
for d in DIRS:
    if not os.path.isdir(d):
        continue
    for fn in os.listdir(d):
        if fn.endswith(".tsv") and not fn.endswith(".cazyme.tsv"):
            idx.setdefault(fn[:-4], os.path.join(d, fn))
def res(a):
    if a in idx:
        return idx[a]
    if a[:3] in ("GB_", "RS_") and a[3:] in idx:
        return idx[a[3:]]
    return None
def fam_of(h):
    return h[:-4].split("_")[0] if h.endswith(".hmm") else h.split("_")[0]
def fams(a):
    p = res(a)
    if not p:
        return None
    s = set()
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) < 10:
            continue
        try:
            ev = float(f[4])
            cv = float(f[9])
        except ValueError:
            continue
        if cv < COV or ev > E:
            continue
        s.add(fam_of(f[0]))
    return s

sets = collections.OrderedDict()
sets["Amphibiicola"] = [r for r in rows if r["family"] == "Akkermansiaceae" and r["host_class"] == "amphibian" and gen(r) in ("", "unknown", "NO_GENUS")]
sets["Akkermansia"] = [r for r in rows if r["family"] == "Akkermansiaceae" and gen(r) == "Akkermansia"]
sets["free-living, 8 genera (script 60)"] = [r for r in rows if gen(r) in FREE8]
sets["free-living, 10 genera"] = [r for r in rows if gen(r) in FREE10]
sets["free-living, all other genera in the family"] = [r for r in rows if r["family"] == "Akkermansiaceae" and gen(r) not in ("", "unknown", "NO_GENUS", "Akkermansia")]
print("\n== GH46 prevalence (genomes with a dbCAN table)")
cache = {}
for k, v in sets.items():
    seen, n, pos, hits, gc = set(), 0, 0, [], collections.Counter()
    for r in v:
        a = r["accession"]
        if a in seen:
            continue
        seen.add(a)
        if a not in cache:
            cache[a] = fams(a)
        s = cache[a]
        if s is None:
            continue
        n += 1
        gc[gen(r) or "-"] += 1
        if "GH46" in s:
            pos += 1
            hits.append("%s (%s)" % (a, gen(r) or "-"))
    print("  %-46s GH46 %d of %d (%.1f%%)" % (k, pos, n, 100.0 * pos / n if n else float("nan")))
    if k.startswith("free"):
        print("     genera: %s" % dict(gc.most_common()))
        print("     GH46 genomes: %s" % (", ".join(hits) or "none"))
