#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Glutamine synthetase inspection: repertoire per genome by group, protein lengths by class, and the 11 Akkermansia catalytic-domain-only proteins
# Source: scripts/gs_inspect.py
# Output: results/ms_checks/gs_inspect.txt
# Read-only inspection of results/gs_domains/gs_domain_proteins.tsv (repo 209 output):
# 1) Akkermansia proteins classed "Gln-synt_C only": genome, length, domains, and whether the
#    same genome also carries a type III (GSIII_N) or type I/II protein.
# 2) Genomes by glutamine synthetase repertoire, per group.
# 3) GS protein length by class and group, with counts under 400 aa (possible fragments).
# Writes results/ms_checks/gs_inspect.txt.
import csv, statistics
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
PT = C + "/results/gs_domains/gs_domain_proteins.tsv"
GG = C + "/results/gs_domains/genome_groups.tsv"
OUT = C + "/results/ms_checks/gs_inspect.txt"
T3 = "GS: GSIII_N, with or without C (type III)"
T12 = "GS: Gln-synt_N + C (type I or II)"
CO = "GS: Gln-synt_C only"
GROUPS = ("candidate", "Akkermansia", "free-living")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


grp = {r["genome"]: r["group"] for r in csv.DictReader(open(GG), delimiter="\t")}
gs = []
for r in csv.DictReader(open(PT), delimiter="\t"):
    cl = [c for c in r["classes"].split("; ") if c.startswith("GS:")]
    if cl:
        gs.append((r["genome"], r["group"], r["protein"], int(r["length_aa"]), r["domains"], cl[0]))
per = defaultdict(set)
for g, x, p, L, d, c in gs:
    per[g].add(c)

say("1) Akkermansia proteins classed Gln-synt_C only")
co = [t for t in gs if t[1] == "Akkermansia" and t[5] == CO]
say("   proteins %d in %d genomes" % (len(co), len(set(t[0] for t in co))))
for g, x, p, L, d, c in sorted(co, key=lambda t: (t[0], t[3])):
    say("   %-28s %5d aa  %-24s same genome has type III: %s, type I/II: %s"
        % (p[:28], L, d, T3 in per[g], T12 in per[g]))

say("")
say("2) genomes by glutamine synthetase repertoire")
for x in GROUPS:
    lab = Counter()
    for g, gx in grp.items():
        if gx != x:
            continue
        s = per.get(g, set())
        if T3 in s and T12 in s:
            k = "type I/II and type III"
        elif T12 in s:
            k = "type I/II only" + (" (+ C-only)" if CO in s else "")
        elif T3 in s:
            k = "type III only" + (" (+ C-only)" if CO in s else "")
        elif CO in s:
            k = "C-only proteins only"
        else:
            k = "no GS domain"
        lab[k] += 1
    say("   %-12s %s" % (x, dict(sorted(lab.items()))))

say("")
say("3) GS protein length by class and group: n, min, median, max, n under 400 aa")
for c in (T3, T12, CO):
    for x in GROUPS:
        L = [t[3] for t in gs if t[1] == x and t[5] == c]
        if L:
            say("   %-44s %-12s n %4d  min %4d  median %6.1f  max %5d  <400 aa %d"
                % (c[:44], x, len(L), min(L), statistics.median(L), max(L), sum(1 for v in L if v < 400)))
say("")
say("written " + OUT)
open(OUT, "w").write("\n".join(lines) + "\n")
