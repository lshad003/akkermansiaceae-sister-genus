#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Diagnosis behind the relabel (run before it): GSIII_N-class proteins best-hit the only two typeI references of 600 aa or more, P15623 and Q05650
# Source: scripts/gs_ref_diagnose.py
# Output: results/ms_checks/gs_ref_diagnose.txt
# Read-only diagnosis of results/gs_refs (repo-pending gs_ref_classify): reference lengths by
# type (a ~700 aa "typeI" reference would be a type III enzyme named glnA); which references the
# GSIII_N-class proteins best-hit, with reference length; best-hit query span; best bitscore per
# reference type. Writes results/ms_checks/gs_ref_diagnose.txt.
import csv, statistics
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = C + "/results/gs_refs"
OUT = C + "/results/ms_checks/gs_ref_diagnose.txt"
lines = []


def say(s=""):
    print(s)
    lines.append(s)


rlen, cur = {}, None
for l in open(W + "/gs_refs.faa"):
    if l.startswith(">"):
        cur = l[1:].split()[0]
        rlen[cur] = 0
    elif cur:
        rlen[cur] += len(l.strip())
say("reference lengths by type")
for t in ("typeI", "typeII", "typeIII"):
    L = sorted(v for k, v in rlen.items() if k.split("|")[0] == t)
    say("   %-8s n %3d  min %4d  median %6.1f  max %4d  >=600 aa: %d"
        % (t, len(L), L[0], statistics.median(L), L[-1], sum(1 for v in L if v >= 600)))
say("   typeI references >=600 aa: %s"
    % ", ".join("%s (%d)" % (k.split("|")[1], v) for k, v in sorted(rlen.items())
                if k.startswith("typeI|") and v >= 600))

best, per = {}, defaultdict(dict)
for l in open(W + "/gs_refs_hits.tsv"):
    c = l.rstrip("\n").split("\t")
    if len(c) < 9:
        continue
    q, s, b = c[0], c[1], float(c[5])
    if q not in best or b > best[q][0]:
        best[q] = (b, s, float(c[2]), (int(c[8]) - int(c[7]) + 1) / float(c[6]))
    t = s.split("|")[0]
    per[q][t] = max(per[q].get(t, 0.0), b)
cls = {r["protein"]: r for r in csv.DictReader(open(W + "/gs_ref_best_hits.tsv"), delimiter="\t")}
for grp in ("candidate", "Akkermansia", "free-living"):
    for dc in sorted(set(r["domain_class"] for r in cls.values())):
        ps = [p for p, r in cls.items() if r["group"] == grp and r["domain_class"] == dc and p in best]
        if not ps:
            continue
        say("")
        say("%s | %s | n %d" % (grp, dc, len(ps)))
        ref = Counter(best[p][1] for p in ps)
        say("   best-hit references (top 6): %s"
            % ", ".join("%s %d aa x%d" % (k, rlen[k], n) for k, n in ref.most_common(6)))
        say("   best-hit reference length >=600 aa: %d of %d"
            % (sum(1 for p in ps if rlen[best[p][1]] >= 600), len(ps)))
        say("   best-hit query span median %.2f; protein length median %s"
            % (statistics.median(best[p][3] for p in ps),
               statistics.median(int(cls[p]["length_aa"]) for p in ps)))
        say("   proteins with any typeIII hit: %d; typeIII bits >= typeI bits: %d"
            % (sum(1 for p in ps if "typeIII" in per[p]),
               sum(1 for p in ps if per[p].get("typeIII", 0) >= per[p].get("typeI", 0))))
say("")
say("written " + OUT)
open(OUT, "w").write("\n".join(lines) + "\n")
