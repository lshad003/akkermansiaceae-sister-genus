#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Mirror of the Akkermansia-branch loss category: present in Akkermansia and free-living,
# absent from the candidate genus. Same thresholds, same file as the threshold sweep.
import sys, csv
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
GC = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk/Orthogroups/Orthogroups.GeneCount.tsv"
OUT = B + "/results/pangenome/candidate_branch_loss.tsv"

r = csv.reader(open(GC), delimiter="\t"); hdr = next(r)
sp = hdr[1:-1] if hdr[-1].lower().startswith("total") else hdr[1:]
def grp(s): return "NOVEL" if s.startswith("NOVEL") else ("AKK" if s.startswith("AKK") else "FREE")
def genus(s): return s.split("_rep")[0]
cols = {g: [i for i, s in enumerate(sp) if grp(s) == g] for g in ("NOVEL", "AKK", "FREE")}
fgen = sorted(set(genus(s) for s in sp if grp(s) == "FREE"))
gidx = {g: [i for i, s in enumerate(sp) if grp(s) == "FREE" and genus(s) == g] for g in fgen}

rows = []
for row in r:
    vals = [int(x) for x in row[1:1+len(sp)]]
    pres = [1 if v > 0 else 0 for v in vals]
    pn = 100.0*sum(pres[i] for i in cols["NOVEL"])/len(cols["NOVEL"])
    pa = 100.0*sum(pres[i] for i in cols["AKK"])/len(cols["AKK"])
    ng = sum(1 for g in fgen if any(pres[i] for i in gidx[g]))
    rows.append((row[0], pn, pa, ng))
print("orthogroups:", len(rows))
if len(rows) != 8812: sys.exit("REFUSED: expected 8812")

A  = [x for x in rows if x[1] >= 70 and x[2] <= 10 and x[3] >= 3]   # Akkermansia-branch loss
Ac = [x for x in rows if x[2] >= 70 and x[1] <= 10 and x[3] >= 3]   # candidate-branch loss, MIRROR
B2 = [x for x in rows if x[1] <= 5 and x[2] <= 5 and x[3] >= 5]     # shared ancestor
C  = [x for x in rows if x[2] >= 70 and x[1] <= 10]                 # Akkermansia-enriched, no free-living rule
if len(A) != 57 or len(B2) != 1047 or len(C) != 34:
    sys.exit("REFUSED: baseline A=%d B=%d C=%d, expected 57/1047/34" % (len(A), len(B2), len(C)))
print("baseline reproduced.")
print()
print("loss on the Akkermansia branch   (novel>=70, akk<=10, >=3 free genera): %4d" % len(A))
print("loss on the candidate branch     (akk>=70, novel<=10, >=3 free genera): %4d" % len(Ac))
print("ratio Akkermansia : candidate    %.2f" % (len(A)/len(Ac) if Ac else float('nan')))
print("Akkermansia-enriched, no free-living requirement (current category C): %4d" % len(C))
print("  of which have NO free-living genus (candidate-of-Akkermansia specific): %d"
      % sum(1 for x in C if x[3] == 0))
with open(OUT, "w") as o:
    o.write("orthogroup\tpct_novel\tpct_akk\tn_free_genera\tcategory\n")
    for x in A:  o.write("%s\t%.1f\t%.1f\t%d\takk_branch_loss\n" % x)
    for x in Ac: o.write("%s\t%.1f\t%.1f\t%d\tcandidate_branch_loss\n" % x)
print("\nwrote", OUT)
