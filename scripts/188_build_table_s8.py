#!/usr/bin/env python3
# Table S8: TBLASTN checks of the PPP absences, one row per genome; Akkermansia 154 (zwf, gnd, opcA job 116; SGL job 121) and Amphibiicola 105 (pgl job 129), each with the GH20 control
# Source: scripts/build_table_s8.py
# Output: results/tables_final/TableS8_ppp_tblastn_hits.tsv
"""Table S8: TBLASTN checks of the oxidative PPP absences, one row per genome searched.
Akkermansia (154 assemblies): zwf, gnd, opcA (job 116) and SGL (job 121), with the GH20 control.
Amphibiicola (105 assemblies): pgl (job 129), with the GH20 control.
Every count comes from the three hits files; a gene not searched in a genome is 'not searched'.
Output: results/tables_final/TableS8_ppp_tblastn_hits.tsv, copied to repo tables/ (old copy backed up)."""
import os, sys, shutil, datetime

W = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
A = W + "/results/ppp_tblastn/ppp_tblastn_hits.tsv"
A_GEN = W + "/results/ppp_tblastn/genomes.tsv"
A_Q = W + "/results/ppp_tblastn/queries.faa"
B = W + "/results/sgl_prevalence/sgl_tblastn_hits.tsv"
C = W + "/results/pgl_tblastn_candidate/pgl_tblastn_hits.tsv"
OUT = W + "/results/tables_final/TableS8_ppp_tblastn_hits.tsv"
REPO = R + "/tables/TableS8_ppp_tblastn_hits.tsv"
BK = W + "/results/repo_build/backups"
TS = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")
# query protein IDs, identified by Pfam (repo 155, 156) and eggNOG (pgl, OG0001762)
QMAP = {"UHM979.41089_R.bin.103_CDS_0654": "zwf", "UHM1210.23070_R.bin.101_CDS_0293": "gnd",
        "EHM058980_CDS_1432": "opcA", "GH20_control": "GH20", "SGL_query": "SGL",
        "zwf": "zwf", "gnd": "gnd", "opcA": "opcA", "g6pd_sub": "opcA"}
NS = "not searched"

def die(msg):
    print("REFUSED, nothing written: " + msg)
    sys.exit(1)

for p in (A, A_GEN, A_Q, B, C):
    if not os.path.exists(p):
        die("missing " + p)

def hits(path):
    rows = []
    for n, line in enumerate(open(path), 1):
        f = line.rstrip("\n").split("\t")
        if len(f) < 5:
            die("%s line %d has %d columns" % (path, n, len(f)))
        try:
            float(f[2]); int(float(f[3])); float(f[4])
        except ValueError:
            die("%s line %d is not a hit row: %s" % (path, n, line.strip()[:80]))
        rows.append((f[0], f[1].split("|")[0], float(f[2]), int(float(f[3])), float(f[4])))
    return rows

akk = []
for line in open(A_GEN):
    g = line.rstrip("\n").split("\t")[0].strip()
    if g and g.lower() not in ("genome", "genome_id", "id"):
        akk.append(g)
if len(akk) != 154 or len(set(akk)) != 154:
    die("genomes.tsv lists %d genomes (%d unique), expected 154" % (len(akk), len(set(akk))))
akk_set = set(akk)
qids = [l.strip()[1:].split()[0] for l in open(A_Q) if l.startswith(">")]
unk = [q for q in qids if q not in QMAP]
if unk:
    die("unrecognised query IDs in queries.faa: %s" % unk)
print("job 116 queries:", ", ".join("%s=%s" % (q, QMAP[q]) for q in qids))

ha, hb, hc = hits(A), hits(B), hits(C)
for name, rows, allowed in (("job 116", ha, set(qids)), ("job 121", hb, {"SGL_query", "GH20_control"})):
    bad = {q for q, _, _, _, _ in rows if q not in allowed}
    if bad:
        die("%s has hits for unexpected queries %s" % (name, sorted(bad)))
    out = {g for _, g, _, _, _ in rows if g not in akk_set}
    if out:
        die("%s has hits in genomes outside the 154: %s" % (name, sorted(out)[:5]))
cq = sorted({q for q, _, _, _, _ in hc})
print("job 129 queries with hits:", cq)
amph = sorted({g for _, g, _, _, _ in hc})
if len(amph) != 105:
    die("job 129 hits cover %d genomes, expected all 105 Amphibiicola" % len(amph))
if amph_overlap := set(amph) & akk_set:
    die("genomes in both sets: %s" % sorted(amph_overlap)[:5])

def tally(rows, genome):
    c = {}
    best = None
    for q, g, pid, ln, ev in rows:
        if g != genome:
            continue
        gene = QMAP.get(q, "pgl" if q != "GH20_control" else "GH20")
        c[gene] = c.get(gene, 0) + 1
        if gene == "GH20" and (best is None or (ev, -pid) < (best[2], -best[0])):
            best = (pid, ln, ev)
    return c, best

hdr = ["genome", "group", "zwf_hits", "gnd_hits", "opcA_hits", "SGL_hits", "pgl_hits",
       "GH20_hits", "GH20_best_identity_percent", "GH20_best_alignment_length", "GH20_best_evalue"]
out_rows = []
for g in sorted(akk):
    c116, best = tally(ha, g)
    c121, _ = tally(hb, g)
    if not best:
        die("no GH20 control hit in %s (job 116)" % g)
    out_rows.append([g, "Akkermansia", c116.get("zwf", 0), c116.get("gnd", 0), c116.get("opcA", 0),
                     c121.get("SGL", 0), NS, c116.get("GH20", 0),
                     "%.1f" % best[0], best[1], "%.2g" % best[2]])
for g in amph:
    c129, best = tally(hc, g)
    out_rows.append([g, "Amphibiicola", NS, NS, NS, NS, c129.get("pgl", 0), c129.get("GH20", 0),
                     "%.1f" % best[0], best[1], "%.2g" % best[2]])

def total(col, group):
    i = hdr.index(col)
    return sum(r[i] for r in out_rows if r[1] == group and r[i] != NS)
print("\nAkkermansia (n=%d): zwf %d, gnd %d, opcA %d, SGL %d hits; GH20 in %d genomes"
      % (len(akk), total("zwf_hits", "Akkermansia"), total("gnd_hits", "Akkermansia"),
         total("opcA_hits", "Akkermansia"), total("SGL_hits", "Akkermansia"),
         sum(1 for r in out_rows if r[1] == "Akkermansia" and r[7] > 0)))
print("Amphibiicola (n=%d): pgl %d hits; GH20 in %d genomes"
      % (len(amph), total("pgl_hits", "Amphibiicola"),
         sum(1 for r in out_rows if r[1] == "Amphibiicola" and r[7] > 0)))
print("repo S8 is a copy of the job 116 hits file:", os.path.exists(REPO) and open(REPO).read() == open(A).read())

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in out_rows:
        fh.write("\t".join(str(x) for x in r) + "\n")
os.makedirs(BK, exist_ok=True)
if os.path.exists(REPO):
    shutil.copy(REPO, "%s/TableS8_ppp_tblastn_hits.tsv.bak_%s" % (BK, TS))
shutil.copy(OUT, REPO)
print("wrote %s (%d rows) and copied to repo tables/" % (OUT, len(out_rows)))
for r in out_rows[:2] + out_rows[-2:]:
    print("  " + "\t".join(str(x) for x in r))
