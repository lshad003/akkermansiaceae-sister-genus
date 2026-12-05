#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Table S10: PII, GlnD, glutamine synthetase type II, type III and catalytic-only, E. coli panel and TBLASTN results, one row per Akkermansiaceae genome (740), from existing outputs
# Source: scripts/build_table_s10.py
# Output: results/tables_final/TableS10_nitrogen_genes.tsv
# Table S10: nitrogen regulatory and glutamine synthetase genes, one row per Akkermansiaceae
# genome (740: Amphibiicola 105, Akkermansia 346, free-living 289). No new searches. Sources:
#   results/gs_domains/genome_groups.tsv: genome set and group
#   results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv: genus
#   results/nitrogen_unified/nitrogen_hits.tsv + query_map.tsv: Amphibiicola PII (glnB) and GlnD
#     queries, DIAMOND --more-sensitive, E <= 1e-5, counted at >= 30% identity (Fig. 4B rule)
#   results/nitrogen_panel/panel_hits.tsv: E. coli GlnB, GlnK and GlnD, any hit at E <= 1e-5
#   results/gs_domains/gs_domain_proteins.tsv: glutamine synthetase type II (Gln-synt_N with
#     Gln-synt_C), type III (GSIII_N), catalytic domain only (Pfam GA thresholds)
#   results/gs_refs/gs_ref_best_hits.tsv: best reviewed-reference type per GS protein
#   results/nitrogen_tblastn/genomes.tsv + nitrogen_tblastn_hits.tsv: TBLASTN, E <= 1e-3,
#     154 Akkermansia and 105 Amphibiicola assemblies
#   results/ms_checks/akk_complete_check.txt (repo 189): the nine Akkermansia isolate genomes
# Guarded: refuses and writes nothing if an input is missing, the genome set or groups differ,
# or any count cited in the manuscript differs from its verified value.
# Writes results/tables_final/TableS10_nitrogen_genes.tsv.
import csv, os, sys
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
GG = C + "/results/gs_domains/genome_groups.tsv"
CEN = C + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"
NH = C + "/results/nitrogen_unified/nitrogen_hits.tsv"
QM = C + "/results/nitrogen_unified/query_map.tsv"
PH = C + "/results/nitrogen_panel/panel_hits.tsv"
GP = C + "/results/gs_domains/gs_domain_proteins.tsv"
RB = C + "/results/gs_refs/gs_ref_best_hits.tsv"
TG = C + "/results/nitrogen_tblastn/genomes.tsv"
TH = C + "/results/nitrogen_tblastn/nitrogen_tblastn_hits.tsv"
ISO = C + "/results/ms_checks/akk_complete_check.txt"
OUT = C + "/results/tables_final/TableS10_nitrogen_genes.tsv"
LAB = {"candidate": "Amphibiicola", "Akkermansia": "Akkermansia", "free-living": "free-living"}
ORDER = ("Amphibiicola", "Akkermansia", "free-living")
ISOLATES = ("RS_GCF_040616545.1", "RS_GCF_000020225.1", "RS_GCF_002884975.1",
            "RS_GCF_026072915.1", "RS_GCF_036417355.1", "RS_GCF_001683795.1",
            "RS_GCF_030848305.1", "RS_GCF_029854705.2", "RS_GCF_023516715.1")
T2 = "GS: Gln-synt_N + C (type I or II)"
T3 = "GS: GSIII_N"
CO = "GS: Gln-synt_C only"
TQ = (("PII", "PII_tblastn_hits"), ("GlnD", "GlnD_tblastn_hits"),
      ("GlnII", "GS_typeII_tblastn_hits"), ("GH20_control", "GH20_tblastn_hits"))


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


def rows7(path):
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 7:
            yield c


for p in (GG, CEN, NH, QM, PH, GP, RB, TG, TH, ISO):
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        die("missing or empty " + p)

# genome set and groups
grp = {}
for r in csv.DictReader(open(GG), delimiter="\t"):
    if r["group"] not in LAB:
        die("unexpected group '%s' in %s" % (r["group"], GG))
    grp[r["genome"]] = LAB[r["group"]]
tot = Counter(grp.values())
if len(grp) != 740 or dict(tot) != {"Amphibiicola": 105, "Akkermansia": 346, "free-living": 289}:
    die("genome set is %d %s, expected 740 (105, 346, 289)" % (len(grp), dict(tot)))
strip = lambda v: v[3:] if v[:3] in ("f__", "g__") else v
genus = {}
for r in csv.DictReader(open(CEN), delimiter="\t"):
    if r["accession"] in grp:
        genus[r["accession"]] = strip(r["genus"].strip())
miss = [g for g in grp if g not in genus]
if miss:
    die("%d genomes not in the census, e.g. %s" % (len(miss), miss[:3]))


def gname(g):
    return grp[g] if grp[g] != "free-living" else (genus[g] or "unassigned")


# isolates
itxt = open(ISO).read()
for a in ISOLATES:
    if grp.get(a) != "Akkermansia":
        die("isolate %s is not an Akkermansia genome in the search" % a)
    if a.split("_", 1)[1].split(".")[0] not in itxt:
        die("isolate %s not found in %s" % (a, ISO))

# protein search, Amphibiicola queries, >= 30% identity
qgene = {r["query"]: r["gene"] for r in csv.DictReader(open(QM), delimiter="\t")}
for need in ("glnB", "glnD"):
    if need not in qgene.values():
        die("no %s query in %s" % (need, QM))
NAME = {"glnB": "PII", "glnD": "GlnD"}
prots, best = defaultdict(dict), defaultdict(dict)
for c in rows7(NH):
    gene = NAME.get(qgene.get(c[0], ""))
    g = c[1].split("|", 1)[0]
    if not gene or g not in grp or float(c[2]) < 30.0:
        continue
    prots[gene].setdefault(g, set()).add(c[1])
    x = (float(c[2]), int(c[3]))
    if g not in best[gene] or x > best[gene][g]:
        best[gene][g] = x

# E. coli panel, any hit
EN = {"ecoli_glnB": "PII", "ecoli_glnK": "PII", "ecoli_glnD": "GlnD"}
epan, seenq = defaultdict(dict), set()
for c in rows7(PH):
    gene = EN.get(c[0])
    g = c[1].split("|", 1)[0]
    if gene:
        seenq.add(c[0])
    if gene and g in grp:
        epan[gene].setdefault(g, set()).add(c[1])
if seenq != set(EN):
    die("E. coli queries found in %s: %s, expected %s" % (PH, sorted(seenq), sorted(EN)))

# glutamine synthetase domain classes and reference support
gs, ptype = defaultdict(dict), {}
for r in csv.DictReader(open(GP), delimiter="\t"):
    g = r["genome"]
    if g not in grp:
        die("genome %s in %s is not in the genome set" % (g, GP))
    cl = r["classes"].split("; ")
    t = None
    if any(x.startswith(T3) for x in cl):
        t = "typeIII"
    elif T2 in cl:
        t = "typeII"
    elif CO in cl:
        t = "catalytic_only"
    if t:
        gs[t].setdefault(g, set()).add(r["protein"])
        ptype[r["protein"]] = t
refm = {r["protein"]: r["best_ref_type"] for r in csv.DictReader(open(RB), delimiter="\t")}
typed = [p for p, t in ptype.items() if t in ("typeII", "typeIII")]
nomap = [p for p in typed if p not in refm]
if nomap:
    die("%d typed GS proteins missing from %s, e.g. %s" % (len(nomap), RB, nomap[:3]))
supp = defaultdict(int)
other = Counter()
for p in typed:
    if refm[p] == ptype[p]:
        supp[p.split("|", 1)[0]] += 1
    else:
        other[refm[p]] += 1

# TBLASTN
tg = {}
for line in open(TG):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 3:
        tg[f[0]] = f[1]
if dict(Counter(tg.values())) != {"Akkermansia": 154, "candidate": 105}:
    die("TBLASTN genome set is %s, expected Akkermansia 154, candidate 105" % dict(Counter(tg.values())))
for g, x in tg.items():
    if grp.get(g) != LAB.get(x):
        die("TBLASTN genome %s is %s there but %s in the genome set" % (g, x, grp.get(g)))
th = defaultdict(Counter)
for c in rows7(TH):
    g = c[1].split("|", 1)[0]
    if g in tg:
        th[c[0]][g] += 1

# guards on every count cited in the manuscript
bad = []


def say(s=""):
    print(s)


def by_group(d):
    return tuple(sum(1 for g in d if grp[g] == x) for x in ORDER)


say("genomes: %s" % ", ".join("%s %d" % (x, tot[x]) for x in ORDER))
say("")
say("genomes with the gene               Amphibiicola  Akkermansia  free-living  expected")
for label, d, exp in (("PII, >=30% identity", prots["PII"], (95, 1, 264)),
                      ("GlnD, >=30% identity", prots["GlnD"], (98, 0, 277)),
                      ("GS type II", gs["typeII"], (82, 0, 253)),
                      ("GS type III", gs["typeIII"], (55, 332, 1)),
                      ("GS catalytic domain only", gs["catalytic_only"], None),
                      ("E. coli PII (GlnB or GlnK), any", epan["PII"], None),
                      ("E. coli GlnD, any", epan["GlnD"], None)):
    got = by_group(d)
    say("   %-32s %-13d %-12d %-12d %s" % ((label,) + got + ("%d/%d/%d" % exp if exp else "-",)))
    if exp and got != exp:
        bad.append("%s is %s, expected %s" % (label, got, exp))
for label, got, exp in (
        ("Amphibiicola with both GS types",
         sum(1 for g in gs["typeII"] if g in gs["typeIII"] and grp[g] == "Amphibiicola"), 41),
        ("Akkermansia with E. coli PII hit", by_group(epan["PII"])[1], 1),
        ("Akkermansia with E. coli GlnD hit", by_group(epan["GlnD"])[1], 0),
        ("typed GS proteins (type II + III)", len(typed), 900),
        ("typed GS proteins matching reference type", len(typed) - sum(other.values()), 898)):
    say("   %-45s %d (expected %d)" % (label, got, exp))
    if got != exp:
        bad.append("%s is %d, expected %d" % (label, got, exp))
if set(other) - {"none"}:
    bad.append("typed GS proteins best-matching another type: %s" % dict(other))
akk_pii = sorted(g for g in prots["PII"] if grp[g] == "Akkermansia")
say("   Akkermansia genome with a PII match: %s, best identity %s, alignment %s aa"
    % (akk_pii, [best["PII"][g][0] for g in akk_pii], [best["PII"][g][1] for g in akk_pii]))
if set(akk_pii) & set(ISOLATES):
    bad.append("the Akkermansia PII match is in an isolate genome")
iso_hit = [g for g in ISOLATES if g in prots["PII"] or g in prots["GlnD"] or g in gs["typeII"]
           or g in epan["PII"] or g in epan["GlnD"]]
say("   isolates with PII, GlnD or type II: %d of 9" % len(iso_hit))
if iso_hit:
    bad.append("isolates with PII, GlnD or type II: %s" % iso_hit)
say("")
say("TBLASTN, genomes with any hit       Amphibiicola  Akkermansia  expected")
for q, exp in (("PII", (95, 0)), ("GlnD", (98, 0)), ("GlnII", (94, 0)), ("GH20_control", (105, 154))):
    got = (sum(1 for g in th[q] if tg[g] == "candidate"), sum(1 for g in th[q] if tg[g] == "Akkermansia"))
    say("   %-32s %-13d %-12d %d/%d" % ((q,) + got + exp))
    if got != exp:
        bad.append("TBLASTN %s is %s, expected %s" % (q, got, exp))
say("")
say("genomes with >=1 typed GS protein supported by its reference type (not guarded)")
for t in ("typeII", "typeIII"):
    sg = [g for g, ps in gs[t].items() if any(refm[p] == t for p in ps)]
    say("   %-8s %s" % (t, "  ".join("%s %d" % (x, n) for x, n in zip(ORDER, by_group(sg)))))
if bad:
    print("")
    for b in bad:
        print("   " + b)
    die("%d check(s) failed" % len(bad))

# write
cols = ["genome", "group", "genus", "Akkermansia_isolate",
        "PII_proteins", "PII_best_identity_percent", "PII_best_alignment_length_aa",
        "GlnD_proteins", "GlnD_best_identity_percent", "GlnD_best_alignment_length_aa",
        "Ecoli_PII_proteins", "Ecoli_GlnD_proteins",
        "GS_typeII_proteins", "GS_typeIII_proteins", "GS_catalytic_domain_only_proteins",
        "GS_proteins_supported_by_reference"] + [c for _, c in TQ]
out = []
for g in sorted(grp, key=lambda g: (ORDER.index(grp[g]), gname(g), g)):
    r = [g, grp[g], gname(g),
         ("yes" if g in ISOLATES else "no") if grp[g] == "Akkermansia" else "NA"]
    for gene in ("PII", "GlnD"):
        b = best[gene].get(g)
        r += [str(len(prots[gene].get(g, ()))), "%.1f" % b[0] if b else "NA", str(b[1]) if b else "NA"]
    r += [str(len(epan[x].get(g, ()))) for x in ("PII", "GlnD")]
    r += [str(len(gs[t].get(g, ()))) for t in ("typeII", "typeIII", "catalytic_only")]
    r.append(str(supp.get(g, 0)))
    r += [str(th[q][g]) if g in tg else "not searched" for q, _ in TQ]
    out.append(r)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT + ".tmp", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in out:
        fh.write("\t".join(r) + "\n")
os.replace(OUT + ".tmp", OUT)
say("")
say("written %s (%d genomes, %d columns)" % (OUT, len(out), len(cols)))
