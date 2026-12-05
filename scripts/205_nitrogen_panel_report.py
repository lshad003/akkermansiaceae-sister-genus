#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Nitrogen panel report: genomes with hits by group at >=30% identity, with >=50% coverage, and any hit, denominators from searchable proteomes
# Source: scripts/nitrogen_panel_report.py
# Output: results/nitrogen_panel/nitrogen_panel.txt
# Report for scripts/nitrogen_panel.sh: E. coli K-12 glnA, glnK, glnE, amtB, glnB, glnD against
# the PPP 7,631-proteome manifest, DIAMOND 2.2.6 --more-sensitive, E <= 1e-5. Groups from the
# census as in scripts/ppp_unified_d3.sh. Denominators are the proteomes that exist and are
# non-empty (the job skips others). Per gene: genomes with a hit by group at >=30% identity,
# at >=30% with >=50% query coverage, and any hit; best identity in Akkermansia.
# Writes results/nitrogen_panel/nitrogen_panel.txt and nitrogen_panel_akkermansia_hits.tsv.
import csv, os, statistics, sys
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = C + "/results/nitrogen_panel"
CEN = C + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"
MAN = C + "/results/ppp_unified/manifest_v2.tsv"
OUT = W + "/nitrogen_panel.txt"
PER = W + "/nitrogen_panel_akkermansia_hits.tsv"
GROUPS = ("candidate", "Akkermansia", "free-living")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


for p in (W + "/panel_query_map.tsv", W + "/panel_hits.tsv", W + "/control_gh20.tsv", CEN, MAN):
    if not os.path.exists(p):
        print("REFUSED: missing " + p)
        sys.exit(1)
qgene = {r["query"]: r["gene"] for r in csv.DictReader(open(W + "/panel_query_map.tsv"), delimiter="\t")}
grp = {}
for r in csv.DictReader(open(CEN), delimiter="\t"):
    if r["family"] != "Akkermansiaceae":
        continue
    a = r["accession"]
    if r["genus"] == "Akkermansia":
        grp[a] = "Akkermansia"
    elif not r["genus"].strip() or r["genus"] in ("unknown", "NO_GENUS"):
        if r["host_class"] == "amphibian":
            grp[a] = "candidate"
    else:
        grp[a] = "free-living"
tot = Counter()
for line in open(MAN):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2 and f[0].strip() in grp:
        p = f[1].strip() + "/" + f[0].strip() + ".faa"
        if os.path.exists(p) and os.path.getsize(p) > 0:
            tot[grp[f[0].strip()]] += 1
say("searchable proteomes by group: %s" % dict(tot))
say("queries: %s" % ", ".join(sorted(qgene)))


def load(path, gene_of):
    h = defaultdict(lambda: defaultdict(list))
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if len(c) < 7:
            continue
        g = c[1].split("|", 1)[0].split("::")[-1]
        if g not in grp:
            continue
        h[gene_of(c[0])][g].append((float(c[2]), 100.0 * int(c[3]) / int(c[5]), c[0], c[1], c[4]))
    return h


def table(h, genes, label):
    say("")
    say(label)
    say("   %-8s %-22s %-14s %-14s %-14s" % (("gene", "criterion") + GROUPS))
    for gene in genes:
        for crit, f in (("pident>=30", lambda x: x[0] >= 30),
                        ("pident>=30, qcov>=50", lambda x: x[0] >= 30 and x[1] >= 50),
                        ("any hit, E<=1e-5", lambda x: True)):
            n = Counter(grp[g] for g, xs in h.get(gene, {}).items() if any(f(x) for x in xs))
            say("   %-8s %-22s %-14s %-14s %-14s"
                % ((gene, crit) + tuple("%d/%d" % (n[k], tot[k]) for k in GROUPS)))


hits = load(W + "/panel_hits.tsv", lambda q: qgene.get(q, q))
ctl = load(W + "/control_gh20.tsv", lambda q: "GH20")
genes = ["glnA", "glnK", "glnE", "amtB", "glnB", "glnD"]
table(hits, genes, "E. coli K-12 reference queries, genomes with a hit")
table(ctl, ["GH20"], "positive control")
say("")
say("Akkermansia genomes with any hit, best identity per genome")
out = []
for gene in genes:
    best = []
    for g, xs in hits.get(gene, {}).items():
        if grp[g] != "Akkermansia":
            continue
        b = max(xs, key=lambda x: x[0])
        best.append(b[0])
        out.append([gene, g, "%.1f" % b[0], "%.1f" % b[1], b[2], b[3], b[4]])
    if best:
        say("   %-6s %d/%d genomes, best identity median %.1f, min %.1f, max %.1f"
            % (gene, len(best), tot["Akkermansia"], statistics.median(best), min(best), max(best)))
    else:
        say("   %-6s 0/%d genomes" % (gene, tot["Akkermansia"]))
with open(PER, "w") as fh:
    fh.write("gene\tgenome\tbest_pident\tqcov\tquery\tsubject\tevalue\n")
    for r in out:
        fh.write("\t".join(r) + "\n")
say("")
say("written " + OUT)
say("written " + PER)
open(OUT, "w").write("\n".join(lines) + "\n")
