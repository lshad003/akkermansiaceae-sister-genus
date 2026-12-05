#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# NovInvenio candidates by OrthoFinder orthogroup: 118 orthogroups with best name, OrthoFinder occupancy, TBLASTN flags and status (supported, conflict, unpolarized)
# Source: scripts/novinvenio_orthogroup_table.py
# Output: results/novinvenio_full/candidate_orthogroups.tsv
# NovInvenio 17v24 audit step 1: consolidate the 244 candidate units into their OrthoFinder
# orthogroups (expected 118 containing any candidate protein; repo 173's 117 assigns each
# unit to its majority orthogroup, one unit tied 2-2). Per orthogroup: units, proteins, best name, TBLASTN-flagged
# proteins, candidate-file polarity category, and pct_novel / pct_akk / n_free_genera from
# results/pangenome/orthogroup_polarity.tsv (blank when the orthogroup is not in that table).
# Status: "conflict: Akkermansia in orthogroup" if pct_akk > 0 or category shared_gut;
# else "conflict: TBLASTN" if any member protein has TBLASTN signal in Akkermansia genomes;
# else "unpolarized" if the orthogroup is not in the polarity table; else "supported".
# Read-only on inputs. Writes results/novinvenio_full/candidate_orthogroups.tsv and
# results/ms_checks/novinvenio_orthogroup_summary.txt. Refuses before writing if counts differ.
import csv, sys
from collections import Counter, defaultdict
csv.field_size_limit(10**9)

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
GL = C + "/results/novinvenio_full/candidate_gene_list.tsv"
OGC = C + "/results/novinvenio_full/og_overlap/candidate_og_category.tsv"
POL = C + "/results/pangenome/orthogroup_polarity.tsv"
OUT = C + "/results/novinvenio_full/candidate_orthogroups.tsv"
SUM = C + "/results/ms_checks/novinvenio_orthogroup_summary.txt"
RANK = {"Swiss-Prot gene": 0, "Swiss-Prot product": 1, "Pfam only": 2,
        "Pfam only, DUF/UPF": 3, "weak Pfam only": 4, "none": 5}
STATUS = ["supported", "conflict: Akkermansia in orthogroup", "conflict: TBLASTN", "unpolarized"]
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ---- inputs ----
units = list(csv.DictReader(open(GL), delimiter="\t"))
if len(units) != 244:
    die("%s holds %d units, expected 244" % (GL, len(units)))
p2u = {}
for u in units:
    if u["name_source"] not in RANK:
        die("unknown name_source '%s'" % u["name_source"])
    for p in u["member_protein_ids"].split(","):
        p2u[p.strip()] = u
if len(p2u) != 1185:
    die("gene list members %d, expected 1185" % len(p2u))

ogc = list(csv.DictReader(open(OGC), delimiter="\t"))
need = ["protein_id", "nvi_unit", "tblastn_flagged", "orthogroup", "polarity_category"]
miss = [c for c in need if c not in ogc[0]]
if miss:
    die("candidate_og_category.tsv columns missing: %s" % miss)
if len(ogc) != 1185:
    die("candidate_og_category.tsv holds %d rows, expected 1185" % len(ogc))
notin = [r["protein_id"] for r in ogc if r["protein_id"].strip() not in p2u]
if notin:
    die("%d proteins not in the gene list, e.g. %s" % (len(notin), notin[:3]))
if any(not r["orthogroup"].strip() for r in ogc):
    die("some candidate proteins have no orthogroup")
unit_mismatch = sum(1 for r in ogc
                    if r["nvi_unit"].strip() != p2u[r["protein_id"].strip()]["unit_id"])

prow = list(csv.DictReader(open(POL), delimiter="\t"))
need = ["orthogroup", "pct_novel", "pct_akk", "n_free_genera", "category"]
miss = [c for c in need if c not in prow[0]]
if miss:
    die("orthogroup_polarity.tsv columns missing: %s" % miss)
pol = {r["orthogroup"].strip(): r for r in prow}

og = defaultdict(list)
for r in ogc:
    og[r["orthogroup"].strip()].append(r)
if len(og) != 118:
    die("%d distinct orthogroups, expected 118" % len(og))
u2og = defaultdict(set)
for r in ogc:
    u2og[p2u[r["protein_id"].strip()]["unit_id"]].add(r["orthogroup"].strip())

# ---- per orthogroup ----
out = []
for o, rs in og.items():
    us = {}
    for r in rs:
        u = p2u[r["protein_id"].strip()]
        us[u["unit_id"]] = u
    us = list(us.values())
    cats = sorted(set(r["polarity_category"].strip() for r in rs))
    cat = ";".join(cats)
    p = pol.get(o)
    pa = num(p["pct_akk"]) if p else None
    nflag = sum(1 for r in rs if r["tblastn_flagged"].strip() not in ("", "0"))
    best = min(RANK[u["name_source"]] for u in us)
    bsrc = [k for k, v in RANK.items() if v == best][0]
    names = sorted(set(u["name"] for u in us if RANK[u["name_source"]] == best))
    genes = sorted(set(u["swissprot_gene"] for u in us if u["swissprot_gene"]))
    caution = []
    if (pa is not None and pa > 0) or "shared_gut" in cat or (p and p["category"].strip() == "shared_gut"):
        caution.append("Akkermansia proteins in orthogroup (pct_akk %s)" % (p["pct_akk"] if p else "?"))
    if nflag:
        caution.append("TBLASTN signal in Akkermansia genomes (%d proteins)" % nflag)
    if not p:
        caution.append("orthogroup not in polarity table")
    if caution and caution[0].startswith("Akkermansia"):
        status = STATUS[1]
    elif nflag:
        status = STATUS[2]
    elif not p:
        status = STATUS[3]
    else:
        status = STATUS[0]
    out.append({
        "orthogroup": o, "status": status, "caution": "; ".join(caution),
        "best_name_source": bsrc, "best_name": " | ".join(names),
        "swissprot_genes": ",".join(genes),
        "n_units": len(us),
        "n_families": sum(1 for u in us if u["unit_type"] == "family"),
        "n_unclustered": sum(1 for u in us if u["unit_type"] == "unclustered"),
        "n_proteins": len(rs),
        "max_Amphibiicola_genomes_of_17": max(int(u["n_Amphibiicola_genomes_of_17"]) for u in us),
        "tblastn_flagged_proteins": nflag,
        "candidate_polarity_category": cat,
        "pct_novel": p["pct_novel"] if p else "", "pct_akk": p["pct_akk"] if p else "",
        "n_free_genera": p["n_free_genera"] if p else "",
        "polarity_table_category": p["category"] if p else "",
        "unit_ids": ",".join(sorted(u["unit_id"] for u in us))})

out.sort(key=lambda d: (STATUS.index(d["status"]), RANK[d["best_name_source"]],
                        d["best_name"].lower()))

# ---- summary ----
say("NovInvenio 17v24 candidates by OrthoFinder orthogroup")
say("criterion: candidate protein in >=13 of 17 Amphibiicola genomes and 0 of 24 "
    "Akkermansia proteomes (NovInvenio call)")
say("")
ucount = defaultdict(Counter)
for r in ogc:
    ucount[p2u[r["protein_id"].strip()]["unit_id"]][r["orthogroup"].strip()] += 1
n_maj = len(set(c.most_common(1)[0][0] for c in ucount.values()))
n_tie = sum(1 for c in ucount.values()
            if len(c) > 1 and c.most_common(2)[0][1] == c.most_common(2)[1][1])
say("proteins %d, units %d" % (len(ogc), len(units)))
say("orthogroups containing any candidate protein: %d" % len(og))
say("orthogroups by unit majority (repo 173 rule): %d; units tied between orthogroups: %d"
    % (n_maj, n_tie))
say("proteins whose nvi_unit differs from the gene-list unit: %d" % unit_mismatch)
say("units spanning more than one orthogroup: %d" % sum(1 for v in u2og.values() if len(v) > 1))
say("units per orthogroup: %s" % dict(sorted(Counter(d["n_units"] for d in out).items())))
say("orthogroups in polarity table: %d of %d" % (sum(1 for d in out if d["pct_akk"] != ""), len(out)))
say("candidate polarity category, orthogroups: %s"
    % dict(Counter(d["candidate_polarity_category"] for d in out)))
say("")
say("orthogroups by status x best name source")
hdr = "   %-38s" % "status" + "".join("%9s" % k.split(",")[0].replace("Swiss-Prot ", "SP ")[:9] for k in RANK) + "  total"
say(hdr)
for s in STATUS:
    row = [sum(1 for d in out if d["status"] == s and d["best_name_source"] == k) for k in RANK]
    say("   %-38s" % s + "".join("%9d" % x for x in row) + "  %5d" % sum(row))
say("   (columns: SP gene, SP product, Pfam only, Pfam DUF/UPF, weak Pfam, none)")
say("")
say("named orthogroups (Swiss-Prot or Pfam at E <= 1e-5)")
say("   %-10s %-34s %-28s %5s %6s %6s %7s  %s"
    % ("orthogroup", "status", "name", "units", "genomes", "%novel", "%akk", "category"))
for d in out:
    if RANK[d["best_name_source"]] <= 3:
        say("   %-10s %-34s %-28s %5d %4d/17 %6s %7s  %s"
            % (d["orthogroup"], d["status"][:34], d["best_name"][:28], d["n_units"],
               d["max_Amphibiicola_genomes_of_17"], d["pct_novel"] or "-", d["pct_akk"] or "-",
               d["candidate_polarity_category"]))

cols = list(out[0].keys())
with open(OUT, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for d in out:
        fh.write("\t".join(str(d[c]) for c in cols) + "\n")
say("")
say("written " + OUT)
say("written " + SUM)
open(SUM, "w").write("\n".join(lines) + "\n")
