#!/usr/bin/env python3
# Table S2 final: GUNC audit table with readable group and source labels (Amphibiicola, Akkermansia amphibian-derived; EHI, This study)
# Source: scripts/format_table_s2.py
# Output: results/tables_final/TableS2_chimerism.tsv
import os, sys, csv, hashlib

CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
IN = CH3 + "/results/gunc_199/gunc_audit_199.tsv"
REPO_T = REPO + "/tables/TableS2_chimerism.tsv"
OUT = CH3 + "/results/tables_final/TableS2_chimerism.tsv"

def stop(msg):
    print("REFUSED: " + msg)
    sys.exit(1)
def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()

for p in (IN, REPO_T):
    if not os.path.exists(p):
        stop("missing " + p)
if md5(IN) != md5(REPO_T):
    stop("repo Table S2 is not identical to %s; check which is current before formatting" % IN)
rows = list(csv.DictReader(open(IN), delimiter="\t"))
cols = list(rows[0].keys())
for c in ("genome", "arm", "from_dataset", "n_cazy_families", "pass_gunc", "strict_chimera"):
    if c not in cols:
        stop("input lacks column " + c)
GROUP = {"candidate": "Amphibiicola", "Akkermansia_amph": "Akkermansia (amphibian-derived)"}
SOURCE = {"EHI_2025": "EHI", "herptile_MAG": "This study"}
bad = sorted({r["arm"] for r in rows} - set(GROUP)) + sorted({r["from_dataset"] for r in rows} - set(SOURCE))
if bad or len(rows) != 199:
    stop("unexpected values %s or row count %d (expected 199)" % (bad, len(rows)))

def truthy(v):
    return v.strip().lower() in ("true", "1", "yes", "pass", "t")
print("rows:", len(rows), "| pass_gunc values:", sorted({r["pass_gunc"] for r in rows}),
      "| strict_chimera values:", sorted({r["strict_chimera"] for r in rows}))
for g in ("candidate", "Akkermansia_amph"):
    sub = [r for r in rows if r["arm"] == g]
    ps = [r for r in sub if truthy(r["pass_gunc"])]
    fl = [r for r in sub if not truthy(r["pass_gunc"])]
    mean = lambda x: sum(float(r["n_cazy_families"]) for r in x) / len(x) if x else float("nan")
    print("  %-32s n %3d | pass %3d | fail %2d | strict chimera %d | mean CAZyme families fail %.1f, pass %.1f"
          % (GROUP[g], len(sub), len(ps), len(fl), sum(1 for r in sub if truthy(r["strict_chimera"])),
             mean(fl), mean(ps)))

REN = {"arm": "group", "from_dataset": "source"}
newcols = [REN.get(c, c) for c in cols]
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("\t".join(newcols) + "\n")
    for r in rows:
        r = dict(r)
        r["arm"] = GROUP[r["arm"]]
        r["from_dataset"] = SOURCE[r["from_dataset"]]
        fh.write("\t".join("NA" if (r[c] or "").strip() == "" else r[c] for c in cols) + "\n")
print("wrote", OUT)
