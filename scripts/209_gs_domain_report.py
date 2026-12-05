#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Nitrogen domain report: glutamine synthetase type I/II versus type III, GltB, glutamate dehydrogenase family by group; GlnII and PII cross-checks
# Source: scripts/gs_domain_report.py
# Output: results/gs_domains/gs_domains.txt
# Report for scripts/gs_domain_search.sh: Pfam domains (hmmsearch --cut_ga) in the 740
# Akkermansiaceae proteomes. Protein classes: glutamine synthetase with GSIII_N, with or
# without Gln-synt_C (type III-like); with Gln-synt_N + Gln-synt_C (type I or II); Gln-synt_C only;
# GltB-like (Glu_synthase + Glu_syn_central); ELFV dehydrogenase family (glutamate, also
# leucine, phenylalanine, valine dehydrogenases). Genomes with each class by group.
# Cross-checks: class of the DIAMOND hits of the Amphibiicola glnII queries (>=30%) and of the
# E. coli glnA query (any hit); whether E. coli glnB and glnK hit the same proteins.
# Writes results/gs_domains/gs_domains.txt and gs_domain_proteins.tsv.
import csv, os, statistics, sys
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = C + "/results/gs_domains"
DOM = W + "/gs_domains.domtbl"
GG = W + "/genome_groups.tsv"
NH = C + "/results/nitrogen_unified/nitrogen_hits.tsv"
QM = C + "/results/nitrogen_unified/query_map.tsv"
PH = C + "/results/nitrogen_panel/panel_hits.tsv"
OUT = W + "/gs_domains.txt"
PT = W + "/gs_domain_proteins.tsv"
GROUPS = ("candidate", "Akkermansia", "free-living")
CL = ["GS: GSIII_N, with or without C (type III)", "GS: Gln-synt_N + C (type I or II)",
      "GS: Gln-synt_C only", "GltB-like: Glu_synthase + Glu_syn_central",
      "Glu_synthase only", "ELFV dehydrogenase family"]
lines = []


def say(s=""):
    print(s)
    lines.append(s)


for p in (DOM, GG, NH, QM, PH):
    if not os.path.exists(p):
        print("REFUSED: missing " + p)
        sys.exit(1)
grp, tot = {}, Counter()
for r in csv.DictReader(open(GG), delimiter="\t"):
    grp[r["genome"]] = r["group"]
    tot[r["group"]] += 1
say("proteomes searched by group: %s" % dict(tot))

dom, plen = defaultdict(set), {}
for line in open(DOM):
    if line.startswith("#") or not line.strip():
        continue
    f = line.split(None, 22)
    dom[f[0]].add(f[3])
    plen[f[0]] = int(f[2])


def classes(ds):
    c = []
    if "GSIII_N" in ds:
        c.append(CL[0])
    elif "Gln-synt_C" in ds:
        if "Gln-synt_N" in ds:
            c.append(CL[1])
        else:
            c.append(CL[2])
    if "Glu_synthase" in ds and "Glu_syn_central" in ds:
        c.append(CL[3])
    elif "Glu_synthase" in ds:
        c.append(CL[4])
    if "ELFV_dehydrog" in ds:
        c.append(CL[5])
    return c


pcls = {p: classes(ds) for p, ds in dom.items()}


def gtable(label, keyfun):
    say("")
    say(label)
    say("   %-44s %-12s %-12s %-12s" % (("",) + GROUPS))
    for k in keyfun():
        name, prots = k
        gs = Counter(grp[g] for g in set(p.split("|", 1)[0] for p in prots) if g in grp)
        say("   %-44s %-12s %-12s %-12s"
            % ((name[:44],) + tuple("%d/%d" % (gs[x], tot[x]) for x in GROUPS)))


models = sorted(set(m for ds in dom.values() for m in ds))
gtable("genomes with >=1 protein carrying each Pfam domain (GA threshold)",
       lambda: [(m, [p for p, ds in dom.items() if m in ds]) for m in models])
gtable("genomes with >=1 protein in each class",
       lambda: [(c, [p for p, cs in pcls.items() if c in cs]) for c in CL] +
               [("any glutamine synthetase (Gln-synt_C or GSIII_N)", [p for p, ds in dom.items() if "Gln-synt_C" in ds or "GSIII_N" in ds])])

say("")
say("glutamine synthetase proteins per genome (Gln-synt_C or GSIII_N), median and length median")
for x in GROUPS:
    per = Counter(p.split("|", 1)[0] for p, ds in dom.items() if ("Gln-synt_C" in ds or "GSIII_N" in ds) and grp.get(p.split("|", 1)[0]) == x)
    ls = [plen[p] for p, ds in dom.items() if ("Gln-synt_C" in ds or "GSIII_N" in ds) and grp.get(p.split("|", 1)[0]) == x]
    say("   %-12s genomes %d, proteins per genome median %s, length median %s"
        % (x, len(per), statistics.median(per.values()) if per else "-", statistics.median(ls) if ls else "-"))

qgene = {r["query"]: r["gene"] for r in csv.DictReader(open(QM), delimiter="\t")}


def subjects(path, keep):
    s = set()
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 7 and keep(c):
            s.add(c[1])
    return s


say("")
say("cross-check: domain class of earlier DIAMOND hits")
for label, S in (("Amphibiicola glnII queries, >=30% identity",
                  subjects(NH, lambda c: qgene.get(c[0]) == "glnII" and float(c[2]) >= 30)),
                 ("E. coli glnA, any hit",
                  subjects(PH, lambda c: c[0] == "ecoli_glnA"))):
    cnt = Counter(" + ".join(pcls.get(s, [])) or "no domain at GA" for s in S
                  if s.split("|", 1)[0] in grp)
    say("   %s: %d proteins %s" % (label, sum(cnt.values()), dict(cnt)))

say("")
say("PII: do E. coli glnB and glnK hit the same proteins? (genomes with any PII hit)")
pii = defaultdict(lambda: {"ecoli_glnB": set(), "ecoli_glnK": set()})
for line in open(PH):
    c = line.rstrip("\n").split("\t")
    if len(c) >= 7 and c[0] in ("ecoli_glnB", "ecoli_glnK"):
        g = c[1].split("|", 1)[0]
        if g in grp:
            pii[g][c[0]].add(c[1])
res, nprot = Counter(), defaultdict(list)
for g, d in pii.items():
    b, k = d["ecoli_glnB"], d["ecoli_glnK"]
    if b == k:
        key = "same proteins"
    elif k < b:
        key = "glnK hits a subset of glnB hits"
    elif b < k:
        key = "glnB hits a subset of glnK hits"
    elif b & k:
        key = "overlapping"
    else:
        key = "different proteins"
    res[(grp[g], key)] += 1
    nprot[grp[g]].append(len(b | k))
for x in GROUPS:
    say("   %-12s %s; PII proteins per genome median %s, max %s"
        % (x, {k: v for (gg, k), v in res.items() if gg == x},
           statistics.median(nprot[x]) if nprot[x] else "-", max(nprot[x]) if nprot[x] else "-"))

with open(PT, "w") as fh:
    fh.write("genome\tgroup\tprotein\tlength_aa\tdomains\tclasses\n")
    for p in sorted(pcls):
        if pcls[p]:
            g = p.split("|", 1)[0]
            fh.write("%s\t%s\t%s\t%d\t%s\t%s\n" % (g, grp.get(g, ""), p, plen[p],
                                                   ",".join(sorted(dom[p])), "; ".join(pcls[p])))
say("")
say("written " + OUT)
say("written " + PT)
open(OUT, "w").write("\n".join(lines) + "\n")
