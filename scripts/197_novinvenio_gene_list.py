#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# NovInvenio 17v24 candidate gene list: 244 units with Swiss-Prot and Pfam (E <= 1e-5) names, Amphibiicola genome count, TBLASTN flag
# Source: scripts/novinvenio_gene_list.py
# Output: results/novinvenio_full/candidate_gene_list.tsv
# NovInvenio 17v24: the candidate genes Amphibiicola has and Akkermansia lacks, with names.
# Criterion (NovInvenio's own call): a candidate protein is present in at least 13 of 17
# Amphibiicola genomes and 0 of 24 Akkermansia proteomes. Unit = family_id (families) or the
# protein itself when family_id is empty (unclustered); expected 244 units from 1,185 proteins.
# TBLASTN signal in Akkermansia genomes (other_signal_class not "none") is flagged, not removed.
# Names: Swiss-Prot best hit per protein from candidates.swissprot.tsv (gene from GN=, product
# before OS=); Pfam names only from candidates.pfam.tblout hits at full-sequence E <= 1e-5;
# units whose only Pfam support is weaker (NovInvenio's Pfam_Names column) are "weak Pfam only".
# No gain-versus-loss call is made here.
# Writes results/novinvenio_full/candidate_gene_list.tsv and
# results/ms_checks/novinvenio_gene_list_summary.txt. Refuses before writing if counts differ.
import csv, glob, re, statistics, sys
from collections import Counter, defaultdict
csv.field_size_limit(10**9)

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = C + "/results/novinvenio_full/nf_results/novinvenio_full"
OUT = C + "/results/novinvenio_full/candidate_gene_list.tsv"
SUM = C + "/results/ms_checks/novinvenio_gene_list_summary.txt"
PFAM_E = 1e-5
NOV = ["Nov%02d" % i for i in range(1, 18)]
AKK = ["Akk%02d" % i for i in range(1, 25)]
EMPTY = ("", "-", "NA", "na", "None", "nan", ".")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


def norm(x):
    return x.strip().split("::")[-1]


def val(x):
    x = (x or "").strip()
    return "" if x in EMPTY else x


def unknown_only(txt):
    parts = [p for p in re.split(r"[,;\s]+", txt) if p]
    return bool(parts) and all(p.startswith(("DUF", "UPF")) for p in parts)


# ---- candidate rows ----
files = sorted(glob.glob(R + "/novelties.Nov*.tsv"))
if len(files) != 17:
    die("found %d novelties.NovNN.tsv files, expected 17" % len(files))
rows = []
for f in files:
    rows.extend(csv.DictReader(open(f), delimiter="\t"))
need = ["protein_id", "family_id", "protein_sequence", "novelty_category", "gene_name",
        "product_description", "Pfam_Names", "other_signal_class"] + NOV + AKK
miss = [c for c in need if c not in rows[0]]
if miss:
    die("novelties columns missing: %s" % miss)
if len(rows) != 1185:
    die("%d candidate rows, expected 1185" % len(rows))
pset = set(norm(r["protein_id"]) for r in rows)
if len(pset) != 1185:
    die("%d distinct protein_id, expected 1185" % len(pset))

# ---- Swiss-Prot best hit per protein ----
sp = {}
sp_lines = 0
for line in open(R + "/candidates.swissprot.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 4:
        continue
    try:
        ev = float(f[3])
    except ValueError:
        continue
    sp_lines += 1
    q = norm(f[0])
    if q in sp and sp[q][2] <= ev:
        continue
    desc = re.sub(r"^sp\|\S+\s+", "", f[2].strip())
    m = re.search(r"\bGN=(\S+)", desc)
    sp[q] = (m.group(1) if m else "", desc.split(" OS=")[0].strip(), ev, f[1].strip())
sp_matched = sum(1 for q in sp if q in pset)

# ---- Pfam from the tblout ----
tl = [l.rstrip("\n").split(None, 18) for l in open(R + "/candidates.pfam.tblout")
      if l.strip() and not l.startswith("#")]
tl = [f for f in tl if len(f) >= 5]
in3 = sum(1 for f in tl if norm(f[2]) in pset)
in1 = sum(1 for f in tl if norm(f[0]) in pset)
if in3 == 0 and in1 == 0:
    die("candidates.pfam.tblout: no candidate protein IDs in column 1 or 3")
qi, mi = (2, 0) if in3 >= in1 else (0, 2)
pf_any, pf = set(), defaultdict(dict)
for f in tl:
    q = norm(f[qi])
    if q not in pset:
        continue
    try:
        ev = float(f[4])
    except ValueError:
        continue
    pf_any.add(q)
    if ev <= PFAM_E and (f[mi] not in pf[q] or ev < pf[q][f[mi]]):
        pf[q][f[mi]] = ev
pf_pass = sum(1 for q in pf if pf[q])

# ---- units ----
units = defaultdict(list)
for r in rows:
    fid = val(r["family_id"])
    units[("family", norm(fid)) if fid else ("unclustered", norm(r["protein_id"]))].append(r)
nfam = sum(1 for k in units if k[0] == "family")
nunc = len(units) - nfam
if (len(units), nfam, nunc) != (244, 124, 120):
    die("units %d (families %d, unclustered %d), expected 244 (124, 120)" % (len(units), nfam, nunc))

out = []
for (utype, uid), mem in units.items():
    ids = [norm(r["protein_id"]) for r in mem]
    n_nov = sum(1 for c in NOV if any(r[c].strip() == "1" for r in mem))
    n_akk = sum(1 for c in AKK if any(r[c].strip() == "1" for r in mem))
    sig = Counter(val(r["other_signal_class"]) or "none" for r in mem)
    flagged = sum(v for k, v in sig.items() if k != "none")
    sig_txt = "none" if flagged == 0 else ";".join(
        "%s:%d" % (k, v) for k, v in sorted(sig.items()) if k != "none")
    hits = [sp[i] for i in ids if i in sp]
    genes = Counter(h[0] for h in hits if h[0])
    gene = genes.most_common(1)[0][0] if genes else ""
    pool = [h for h in hits if h[0] == gene] if gene else hits
    prods = Counter(h[1] for h in pool if h[1])
    prod = prods.most_common(1)[0][0] if prods else ""
    best = min(h[2] for h in hits) if hits else None
    pfn = Counter(val(r["Pfam_Names"]) for r in mem if val(r["Pfam_Names"]))
    pf_nov = pfn.most_common(1)[0][0] if pfn else ""
    pft = Counter(",".join(sorted(pf[i], key=pf[i].get)) for i in ids if pf.get(i))
    pf_tb = pft.most_common(1)[0][0] if pft else ""
    if gene:
        name, src = gene, "Swiss-Prot gene"
    elif prod:
        name, src = prod, "Swiss-Prot product"
    elif pf_tb:
        name = pf_tb
        src = "Pfam only, DUF/UPF" if unknown_only(name) else "Pfam only"
    elif pf_nov:
        name, src = pf_nov, "weak Pfam only"
    else:
        name, src = "no Swiss-Prot or Pfam hit", "none"
    L = [len(r["protein_sequence"].strip()) for r in mem if r["protein_sequence"].strip()]
    out.append({
        "unit_id": uid, "unit_type": utype, "n_candidate_proteins": len(mem),
        "n_Amphibiicola_genomes_of_17": n_nov, "n_Akkermansia_proteomes_of_24": n_akk,
        "tblastn_signal_in_Akkermansia_genomes": sig_txt,
        "name": name, "name_source": src,
        "swissprot_gene": gene, "swissprot_product": prod,
        "swissprot_best_evalue": ("%.2e" % best) if best is not None else "",
        "swissprot_hits": "%d/%d" % (len(hits), len(mem)),
        "pfam_novinvenio": pf_nov, "pfam_tblout_E1e-5": pf_tb,
        "median_length_aa": ("%.0f" % statistics.median(L)) if L else "",
        "member_protein_ids": ",".join(ids)})

ORDER = {"Swiss-Prot gene": 0, "Swiss-Prot product": 1, "Pfam only": 2,
         "Pfam only, DUF/UPF": 3, "weak Pfam only": 4, "none": 5}
out.sort(key=lambda d: (ORDER[d["name_source"]], -d["n_Amphibiicola_genomes_of_17"],
                        d["name"].lower()))
clean = [d for d in out if d["tblastn_signal_in_Akkermansia_genomes"] == "none"]

# ---- summary ----
say("NovInvenio 17v24 candidate gene list")
say("criterion: candidate protein in >=13 of 17 Amphibiicola genomes and 0 of 24 "
    "Akkermansia proteomes (NovInvenio call)")
say("")
say("candidate proteins %d, distinct %d" % (len(rows), len(pset)))
say("units %d: families %d, unclustered %d" % (len(out), nfam, nunc))
say("novelty_category: %s" % dict(Counter(r["novelty_category"] for r in rows)))
say("proteins called present in any Akkermansia proteome: %d"
    % sum(1 for r in rows if any(r[c].strip() == "1" for c in AKK)))
say("protein other_signal_class: %s"
    % dict(Counter(val(r["other_signal_class"]) or "none" for r in rows)))
say("units with any TBLASTN-flagged member: %d   clean units: %d"
    % (len(out) - len(clean), len(clean)))
say("")
say("annotation coverage, proteins (of 1185)")
say("   candidates.swissprot.tsv: %d hit lines, %d candidate proteins matched"
    % (sp_lines, sp_matched))
say("   novelties gene_name non-empty %d, product_description non-empty %d, Pfam_Names non-empty %d"
    % (sum(1 for r in rows if val(r["gene_name"])),
       sum(1 for r in rows if val(r["product_description"])),
       sum(1 for r in rows if val(r["Pfam_Names"]))))
say("   candidates.pfam.tblout (%s layout): proteins with any hit %d, with a hit at E <= %g: %d"
    % ("hmmscan" if qi == 2 else "hmmsearch", len(pf_any), PFAM_E, pf_pass))
say("")
say("units by name source            all   clean")
for s in ORDER:
    say("   %-26s %5d %7d" % (s, sum(1 for d in out if d["name_source"] == s),
                              sum(1 for d in clean if d["name_source"] == s)))
say("")
say("units by number of Amphibiicola genomes (union over members)")
for k, v in sorted(Counter(d["n_Amphibiicola_genomes_of_17"] for d in out).items()):
    say("   %2d of 17: %d" % (k, v))
say("")
say("units named by Swiss-Prot, sorted by genomes")
say("   %-17s %-50s %7s %8s %9s  %s" % ("gene", "product", "genomes", "sp_hits", "best_E", "tblastn"))
for d in out:
    if d["name_source"].startswith("Swiss-Prot"):
        say("   %-17s %-50s %4d/17 %8s %9s  %s"
            % (d["swissprot_gene"] or "-", d["swissprot_product"][:50],
               d["n_Amphibiicola_genomes_of_17"], d["swissprot_hits"],
               d["swissprot_best_evalue"], d["tblastn_signal_in_Akkermansia_genomes"]))
say("")
pc = Counter()
for d in out:
    if d["name_source"].startswith("Pfam only"):
        for p in set(x for x in re.split(r"[,;\s]+", d["name"]) if x):
            pc[p] += 1
say("most common Pfam domains among Pfam-only units (number of units carrying it)")
for p, n in pc.most_common(25):
    say("   %-30s %d" % (p, n))

cols = list(out[0].keys())
with open(OUT, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for d in out:
        fh.write("\t".join(str(d[c]) for c in cols) + "\n")
say("")
say("written " + OUT)
say("written " + SUM)
open(SUM, "w").write("\n".join(lines) + "\n")
