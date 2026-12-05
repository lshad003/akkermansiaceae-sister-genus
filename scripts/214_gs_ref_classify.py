#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Glutamine synthetase classification helper: extract GS proteins from the domain search; best-hit reference type by group and domain class
# Source: scripts/gs_ref_classify.py
# Output: results/gs_refs/gs_ref_best_hits.tsv
# Two modes. "extract": write the sequences of every glutamine synthetase protein in
# results/gs_domains/gs_domain_proteins.tsv (type III, type I/II, catalytic-only classes) to
# results/gs_refs/gs_proteins.faa, reading proteomes via results/ppp_unified/manifest_v2.tsv.
# "report": assign each protein the type of its best DIAMOND hit (bitscore) among the reviewed
# references (results/gs_refs/gs_refs_hits.tsv), and tally by group and domain class.
# Writes results/gs_refs/gs_ref_classification.txt and gs_ref_best_hits.tsv.
import csv, os, statistics, sys
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = C + "/results/gs_refs"
PT = C + "/results/gs_domains/gs_domain_proteins.tsv"
MAN = C + "/results/ppp_unified/manifest_v2.tsv"
GROUPS = ("candidate", "Akkermansia", "free-living")


def die(m):
    print("REFUSED: " + m)
    sys.exit(1)


gs = {}
for r in csv.DictReader(open(PT), delimiter="\t"):
    cl = [c for c in r["classes"].split("; ") if c.startswith("GS:")]
    if cl:
        gs[r["protein"]] = (r["genome"], r["group"], cl[0], int(r["length_aa"]))
mode = sys.argv[1] if len(sys.argv) > 1 else ""
if mode == "extract":
    want = defaultdict(set)
    for p, (g, x, c, L) in gs.items():
        want[g].add(p.split("|", 1)[1])
    path = {}
    for l in open(MAN):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 2 and f[0].strip() in want:
            path[f[0].strip()] = f[1].strip() + "/" + f[0].strip() + ".faa"
    if len(path) != len(want):
        die("%d genomes with GS proteins, %d found in manifest" % (len(want), len(path)))
    n = 0
    with open(W + "/gs_proteins.faa", "w") as out:
        for g in sorted(want):
            keep = False
            for l in open(path[g]):
                if l.startswith(">"):
                    keep = l[1:].split()[0] in want[g]
                    if keep:
                        out.write(">" + g + "|" + l[1:].split()[0] + "\n")
                        n += 1
                elif keep:
                    out.write(l)
    if n != len(gs):
        die("extracted %d of %d GS proteins" % (n, len(gs)))
    print("extracted %d GS proteins from %d genomes" % (n, len(want)))
elif mode == "report":
    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    best = {}
    for l in open(W + "/gs_refs_hits.tsv"):
        c = l.rstrip("\n").split("\t")
        if len(c) < 6:
            continue
        b = float(c[5])
        if c[0] not in best or b > best[c[0]][1]:
            best[c[0]] = (c[1].split("|")[0], b, float(c[2]))
    say("glutamine synthetase proteins: %d; with a reference hit (E <= 1e-5): %d"
        % (len(gs), sum(1 for p in gs if p in best)))
    say("best-hit reference type by group and domain class (no hit = none)")
    for x in GROUPS:
        for cl in sorted(set(v[2] for v in gs.values())):
            ps = [p for p, v in gs.items() if v[1] == x and v[2] == cl]
            if not ps:
                continue
            t = Counter(best[p][0] if p in best else "none" for p in ps)
            ids = [best[p][2] for p in ps if p in best]
            say("   %-12s %-44s n %4d  %s  best-hit identity median %s"
                % (x, cl[:44], len(ps), dict(sorted(t.items())),
                   "%.1f" % statistics.median(ids) if ids else "-"))
    with open(W + "/gs_ref_best_hits.tsv", "w") as fh:
        fh.write("protein\tgenome\tgroup\tdomain_class\tlength_aa\tbest_ref_type\tbitscore\tpident\n")
        for p, (g, x, cl, L) in sorted(gs.items()):
            b = best.get(p, ("none", 0, 0))
            fh.write("%s\t%s\t%s\t%s\t%d\t%s\t%.1f\t%.1f\n" % (p, g, x, cl, L, b[0], b[1], b[2]))
    say("written " + W + "/gs_ref_classification.txt")
    say("written " + W + "/gs_ref_best_hits.tsv")
    open(W + "/gs_ref_classification.txt", "w").write("\n".join(lines) + "\n")
else:
    die("usage: gs_ref_classify.py extract|report")
