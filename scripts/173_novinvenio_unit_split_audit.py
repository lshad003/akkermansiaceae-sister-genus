#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Does NovInvenio split one gene across several units?
# Maps all 244 units to OrthoFinder orthogroups and reports the ratio,
# separately for the 124 families and the 120 unclustered singletons.
import csv, sys
from collections import Counter, defaultdict

F = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/novinvenio_full/og_overlap/candidate_og_category.tsv"
rows = list(csv.DictReader(open(F), delimiter="\t"))
if not rows:
    sys.exit("REFUSED: %s is empty" % F)

units = defaultdict(list)
for r in rows:
    units[r["nvi_unit"]].append(r)
if len(units) != 244:
    sys.exit("REFUSED: expected 244 units, got %d" % len(units))

kind, uog, multi = {}, {}, 0
for u, m in units.items():
    kind[u] = "family" if m[0]["nvi_is_family"] == "1" else "singleton"
    ogs = Counter(x["orthogroup"] for x in m if x["orthogroup"])
    if len(ogs) > 1:
        multi += 1
    uog[u] = ogs.most_common(1)[0][0] if ogs else None

noog = [u for u in uog if uog[u] is None]
allog = set(v for v in uog.values() if v)
print("units                      %3d  (families %d, singletons %d)"
      % (len(units), sum(1 for k in kind.values() if k == "family"),
         sum(1 for k in kind.values() if k == "singleton")))
print("units with no orthogroup   %3d" % len(noog))
print("distinct orthogroups       %3d" % len(allog))
print("units per orthogroup       %.2f" % (len([u for u in uog if uog[u]]) / float(len(allog))))
print("units spanning >1 orthogroup %d" % multi)

print("")
for k in ("family", "singleton"):
    us = [u for u in uog if kind[u] == k and uog[u]]
    og = set(uog[u] for u in us)
    print("%-10s %3d units in %3d orthogroups   %.2f per orthogroup"
          % (k, len(us), len(og), len(us) / float(len(og))))

per = Counter()
for u in uog:
    if uog[u]:
        per[uog[u]] += 1
dist = Counter(per.values())
print("")
print("orthogroups holding 1 unit    %3d" % dist[1])
print("orthogroups holding 2 units   %3d" % dist[2])
print("orthogroups holding 3+ units  %3d" % sum(v for k, v in dist.items() if k >= 3))

mixed = 0
bykind = defaultdict(set)
for u in uog:
    if uog[u]:
        bykind[uog[u]].add(kind[u])
mixed = sum(1 for v in bykind.values() if len(v) > 1)
print("orthogroups holding both a family and a singleton  %3d" % mixed)

print("")
print("VERDICT: distinct-gene estimate = %d orthogroups across the 244 units" % len(allog))
