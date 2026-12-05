#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Nitrogen TBLASTN report: genomes with hits by group at any hit, >=30% identity, and >=50% coverage; Akkermansia hits listed
# Source: scripts/nitrogen_tblastn_report.py
# Output: results/nitrogen_tblastn/nitrogen_tblastn.txt
# Report for scripts/nitrogen_tblastn.sh: per query (PII, GlnD, GlnII, GH20 control), genomes
# with any tblastn hit at E <= 1e-3 (the Table S8 criterion) and with >=30% identity, by group;
# best Akkermansia hits with identity, aligned length and query coverage.
# Writes results/nitrogen_tblastn/nitrogen_tblastn.txt and nitrogen_tblastn_akk_hits.tsv.
import os, sys
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = C + "/results/nitrogen_tblastn"
OUT = W + "/nitrogen_tblastn.txt"
PER = W + "/nitrogen_tblastn_akk_hits.tsv"
QS = ("PII", "GlnD", "GlnII", "GH20_control")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


for p in (W + "/genomes.tsv", W + "/nitrogen_tblastn_hits.tsv"):
    if not os.path.exists(p):
        print("REFUSED: missing " + p)
        sys.exit(1)
grp = {}
for l in open(W + "/genomes.tsv"):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 3:
        grp[f[0]] = f[1]
tot = Counter(grp.values())
say("genomes searched: %s" % dict(tot))
h = defaultdict(lambda: defaultdict(list))
for line in open(W + "/nitrogen_tblastn_hits.tsv"):
    c = line.rstrip("\n").split("\t")
    if len(c) < 7:
        continue
    g = c[1].split("|", 1)[0]
    if g in grp:
        h[c[0]][g].append((float(c[2]), int(c[3]), float(c[4]), int(c[6]), c[1]))
say("")
say("   %-13s %-22s %-14s %-14s" % ("query", "criterion", "candidate", "Akkermansia"))
for q in QS:
    for crit, f in (("any hit, E<=1e-3", lambda x: True), ("pident>=30", lambda x: x[0] >= 30),
                    ("pident>=30, qcov>=50", lambda x: x[0] >= 30 and 100.0 * x[1] / x[3] >= 50)):
        n = Counter(grp[g] for g, xs in h[q].items() if any(f(x) for x in xs))
        say("   %-13s %-22s %-14s %-14s" % (q, crit, "%d/%d" % (n["candidate"], tot["candidate"]),
                                            "%d/%d" % (n["Akkermansia"], tot["Akkermansia"])))
say("")
say("Akkermansia genomes with any hit: best hit per genome (identity, aligned aa, query coverage)")
rows = []
for q in QS:
    best = []
    for g, xs in h[q].items():
        if grp[g] != "Akkermansia":
            continue
        b = max(xs, key=lambda x: x[0] * x[1])
        best.append(b)
        rows.append([q, g, "%.1f" % b[0], str(b[1]), "%.1f" % (100.0 * b[1] / b[3]), "%.2g" % b[2], b[4]])
    if best:
        ids = sorted(b[0] for b in best)
        cov = sorted(100.0 * b[1] / b[3] for b in best)
        say("   %-13s %d genomes; identity %.1f to %.1f, query coverage %.1f to %.1f"
            % (q, len(best), ids[0], ids[-1], cov[0], cov[-1]))
    else:
        say("   %-13s 0 genomes" % q)
with open(PER, "w") as fh:
    fh.write("query\tgenome\tpident\taligned_aa\tqcov\tevalue\tsubject\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
say("")
say("written " + OUT)
say("written " + PER)
open(OUT, "w").write("\n".join(lines) + "\n")
