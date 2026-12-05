#!/usr/bin/env python3
# Supplementary workbook, Tables S1 to S17 from the repo TSVs (TSVs unchanged), with guarded workbook-only display fixes: S2 three columns dropped, 16S provenance relabelled, GTDB r232 genus and placement RED added, source labels; S4 source label; S5 header; S6 summary-row text; S7 column name. Final version after patch_workbook_s4_s6.py and patch_workbook_s2_red.py
# Source: scripts/build_supplementary_workbook.py
# Output: results/supplement/Supplementary_Tables.xlsx
# Builds Supplementary_Tables.xlsx from the repo TSVs (Tables S1 to S17). The TSVs are only read,
# never changed. Display fixes agreed 2026-12-04 are applied in the workbook only, each guarded:
# if any target is missing or not as expected, the script refuses and writes nothing.
# File properties: no author, no library name.
import os, re, sys, zipfile, statistics
try:
    import openpyxl
    from openpyxl.styles import Font
except ImportError:
    sys.exit("REFUSED: openpyxl is not installed in rf_py39. Install it with:\n"
             "/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3 -m pip install openpyxl")
try:
    from openpyxl.cell.rich_text import CellRichText, TextBlock
    from openpyxl.cell.text import InlineFont
    RICH = True
except ImportError:
    RICH = False

T = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus/tables"
OUTD = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/supplement"
OUT = OUTD + "/Supplementary_Tables.xlsx"
TMP = OUT + ".tmp.xlsx"

FILES = {
    1: "TableS1_host_metadata.tsv", 2: "TableS2_genome_quality.tsv", 3: "TableS3_chimerism.tsv",
    4: "TableS4_caznvw01_ani_vs_105.tsv", 5: "TableS5_16S_identity_vs_Amuciniphila.tsv",
    6: "TableS6_genus_boundary_metrics.tsv", 7: "TableS7_polarity_threshold_sweep.tsv",
    8: "TableS8_count_single_gain.tsv", 9: "TableS9_gh16_3_prevalence.tsv",
    10: "TableS10_mucin_pfam.tsv", 11: "TableS11_ppp_tblastn_hits.tsv",
    12: "TableS12_novinvenio_orthogroups.tsv", 13: "TableS13_nitrogen_genes.tsv",
    14: "TableS14_cazy_by_genus.tsv", 15: "TableS15_amplicon_positive_samples.tsv",
    16: "TableS16_amphibian_akk_vs_dali_refs.tsv", 17: "TableS17_tortoise_aai_vs_type.tsv",
}
TITLES = {
    1: "Host animals from which *Amphibiicola* genomes were recovered",
    2: "Quality and assembly statistics of the 105 *Amphibiicola* genomes",
    3: "GUNC chimerism assessment of 199 genomes",
    4: "ANI between CAZNVW01 and the 105 *Amphibiicola* genomes",
    5: "Identity of the five selected *Amphibiicola* 16S rRNA gene sequences to *A. muciniphila*",
    6: "Genus-boundary metrics relative to the proposed *Amphibiicola* type genome",
    7: "Sensitivity of orthogroup polarity categories to classification thresholds",
    8: "Orthogroups gained once on the *Akkermansia* stem when *Amphibiicola* is excluded",
    9: "Prevalence of GH16_3 and of any GH16 subfamily",
    10: "Prevalence of mucin-associated Pfam domain families",
    11: "TBLASTN searches for oxidative pentose phosphate pathway genes",
    12: "Orthogroups containing *Amphibiicola* proteins flagged by NovInvenio",
    13: "Nitrogen-regulation and glutamine synthetase genes",
    14: "Prevalence of 17 CAZy families by genus",
    15: "Amplicon samples with *Amphibiicola*-matching reads",
    16: "AAI between amphibian-derived *Akkermansia* genomes and the Dali et al. reference genomes",
    17: "AAI between the tortoise UHM893 genomes and the proposed *Amphibiicola* type genome",
}


def fail(msg):
    sys.exit("REFUSED, nothing written: " + msg)


def read(n):
    p = T + "/" + FILES[n]
    if not os.path.exists(p):
        fail("missing " + p)
    return [l.rstrip("\r\n").split("\t") for l in open(p, errors="replace") if l.strip()]


def col(h, name, n):
    if h.count(name) != 1:
        fail("Table S%d: column %s found %d times" % (n, name, h.count(name)))
    return h.index(name)


def counts(rows, i):
    c = {}
    for r in rows:
        c[r[i]] = c.get(r[i], 0) + 1
    return c


d = {n: read(n) for n in FILES}

# ---- S2: 16S provenance relabel, source label, drop three columns ----
h = d[2][0]
gi, vi, si = col(h, "genome", 2), col(h, "rRNA_16S_validated", 2), col(h, "source", 2)
body = d[2][1:]
REF = {"EHM060011", "EHM060058", "UHM1327.23073_R.bin.116", "UHM973.23044_R.bin.53"}
before = counts(body, vi)
if before != {"yes": 3, "no": 2, "not_assessed": 17, "not_applicable": 83}:
    fail("Table S2 rRNA_16S_validated counts are %s" % before)
if not REF <= {r[gi] for r in body}:
    fail("Table S2 is missing a reference genome")
for r in body:
    g, v = r[gi], r[vi]
    if g in REF:
        if v not in ("yes", "not_assessed"):
            fail("reference genome %s has value %s" % (g, v))
        r[vi] = "reference"
    elif v == "yes":
        if g != "EHM058340":
            fail("unexpected 'yes' for %s" % g)
        r[vi] = "consistent"
    elif v == "no":
        r[vi] = "inconsistent"
after = counts(body, vi)
if after != {"reference": 4, "consistent": 1, "inconsistent": 2, "not_assessed": 15, "not_applicable": 83}:
    fail("Table S2 relabel gave %s" % after)
h[vi] = "rRNA_16S_provenance"
src = counts(body, si)
if set(src) - {"EHI", "UHM"}:
    fail("Table S2 source has values %s" % src)
for r in body:
    if r[si] == "UHM":
        r[si] = "This study"
drop = [col(h, c, 2) for c in ("in_reduced_C286", "dist_to_genus_median", "meets_type_genome_criteria")]
d[2] = [[v for j, v in enumerate(r) if j not in drop] for r in d[2]]
print("S2: 16S provenance %s; source %s -> UHM relabelled 'This study'; dropped 3 columns" % (after, src))

# ---- S2: GTDB r232 genus and per-genome placement RED (repo tables/r232_genus_calls.tsv) ----
RC = T + "/r232_genus_calls.tsv"
if not os.path.exists(RC):
    fail("missing " + RC)
rc = [l.rstrip("\r\n").split("\t") for l in open(RC, errors="replace") if l.strip()]
rh = rc[0]
for c in ("genome", "genus", "classification_method", "red_value"):
    if rh.count(c) != 1:
        fail("r232_genus_calls.tsv: column %s found %d times" % (c, rh.count(c)))
RG, RGEN, RMETH, RRED = (rh.index(c) for c in ("genome", "genus", "classification_method", "red_value"))
rmap = {r[RG]: r for r in rc[1:]}
h2 = d[2][0]
g2, sc2 = col(h2, "genome", 2), col(h2, "species_cluster", 2)
genomes2 = [r[g2] for r in d[2][1:]]
missing = [g for g in genomes2 if g not in rmap]
if missing or len(genomes2) != 105 or len(rmap) != 105:
    fail("r232 join: %d of %d S2 genomes missing (first %s); r232 table has %d rows"
         % (len(missing), len(genomes2), missing[:3], len(rmap)))
gen = {rmap[g][RGEN] for g in genomes2}
meth = {rmap[g][RMETH] for g in genomes2}
if gen != {"g__CAZNVW01"} or meth != {"taxonomic novelty determined using RED"}:
    fail("r232 genus %s, method %s" % (gen, meth))
reds = [float(rmap[g][RRED]) for g in genomes2]
chk = ("%.4f" % min(reds), "%.4f" % max(reds), "%.4f" % statistics.median(reds))
if chk != ("0.9084", "0.9821", "0.9372"):
    fail("RED min/max/median %s differ from section33_checks.txt (0.9084, 0.9821, 0.9372)" % (chk,))
for k, r in enumerate(d[2]):
    if k == 0:
        r[sc2 + 1:sc2 + 1] = ["GTDB_r232_genus", "GTDB_r232_placement_RED"]
    else:
        x = rmap[r[g2]]
        r[sc2 + 1:sc2 + 1] = [x[RGEN].replace("g__", ""), x[RRED]]
print("S2: added GTDB_r232_genus (CAZNVW01 x 105) and GTDB_r232_placement_RED (min %s, max %s, median %s)" % chk)

# ---- S5: add header ----
if len(d[5]) != 5 or any(len(r) != 6 or "_16S_" not in r[0] for r in d[5]):
    fail("Table S5 is not the expected 5 headerless rows of 6 fields")
d[5].insert(0, ["query_sequence", "identity_percent", "alignment_length", "query_length",
                "subject_length", "evalue"])
print("S5: header added, 5 rows")

# ---- S6: replace the file reference with a self-contained description ----
hits = [(i, j) for i, r in enumerate(d[6]) for j, v in enumerate(r) if "see members.tsv" in v]
if len(hits) != 1:
    fail("Table S6: 'see members.tsv' found in %d cells" % len(hits))
i, j = hits[0]
if "Akkermansia" not in d[6][i][col(d[6][0], "genus", 6)]:
    fail("Table S6: 'see members.tsv' is not in an Akkermansia row: %s" % d[6][i])
old = list(d[6][i])
d[6][i][j] = d[6][i][j].replace("see members.tsv", "median and range across the 24 representatives (Fig. 1B, C)")
print("S6 before: " + " | ".join(old))
print("S6 after:  " + " | ".join(d[6][i]))

# ---- S7: rename column ----
d[7][0][col(d[7][0], "D_cand_specific", 7)] = "D_Amphibiicola_specific"
print("S7: D_cand_specific -> D_Amphibiicola_specific")

# ---- S4: capitalize the source label to match S1 to S3 ----
s4 = col(d[4][0], "source", 4)
c4 = counts(d[4][1:], s4)
if set(c4) - {"EHI", "this study"}:
    fail("Table S4 source has values %s" % c4)
for r in d[4][1:]:
    if r[s4] == "this study":
        r[s4] = "This study"
print("S4: source 'this study' -> 'This study' (%d rows)" % c4.get("this study", 0))

# ---- reports only, no changes ----
print("\n== cells that still name a file (.tsv), first 10 ==")
left = [(n, v) for n in FILES for r in d[n] for v in r if ".tsv" in v]
print("\n".join("S%d: %s" % x for x in left[:10]) if left else "none")
print("\n== source / dataset labels per table ==")
for n in FILES:
    for name in ("source", "dataset"):
        if name in d[n][0]:
            print("S%d %s: %s" % (n, name, counts(d[n][1:], d[n][0].index(name))))
print("\n== cells containing 'candidate' per table (not changed) ==")
for n in FILES:
    k = sum(1 for r in d[n] for v in r if "candidate" in v.lower())
    if k:
        print("S%d: %d" % (n, k))

# ---- write the workbook ----
NUM = re.compile(r"-?(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?")


def conv(v):
    if NUM.fullmatch(v) and not re.match(r"-?0\d", v):
        return int(v) if re.fullmatch(r"-?\d+", v) else float(v)
    return v


def rich(s):
    parts = [p for p in re.split(r"(\*[^*]+\*)", s) if p]
    if not RICH:
        return "".join(p.strip("*") for p in parts)
    return CellRichText([TextBlock(InlineFont(i=True), p[1:-1]) if p.startswith("*") else p for p in parts])


bold = Font(bold=True)
wb = openpyxl.Workbook()
ws = wb.active
ws.title = "Contents"
ws.append(["Table", "Sheet", "Title"])
for n in FILES:
    ws.append(["Table S%d" % n, "Table S%d" % n, None])
    ws.cell(row=n + 1, column=3).value = rich(TITLES[n])
for c in ws[1]:
    c.font = bold
ws.column_dimensions["A"].width = 11
ws.column_dimensions["B"].width = 11
ws.column_dimensions["C"].width = 95
for n in FILES:
    s = wb.create_sheet("Table S%d" % n)
    s.append(d[n][0])
    for r in d[n][1:]:
        s.append([conv(v) for v in r])
        for j, v in enumerate(r):
            m = re.fullmatch(r"-?\d+\.(\d+)", v)
            if m and not re.match(r"-?0\d", v):
                s.cell(row=s.max_row, column=j + 1).number_format = "0." + "0" * min(len(m.group(1)), 10)
    for c in s[1]:
        c.font = bold
    s.freeze_panes = "A2"
    for j in range(len(d[n][0])):
        w = max(len(r[j]) if j < len(r) else 0 for r in d[n][:300])
        s.column_dimensions[openpyxl.utils.get_column_letter(j + 1)].width = max(8, min(60, w + 2))
p = wb.properties
p.creator = ""
p.lastModifiedBy = ""
p.title = None
p.description = None
p.subject = None
p.keywords = None
os.makedirs(OUTD, exist_ok=True)
wb.save(TMP + ".raw")
# openpyxl writes its own name into docProps/app.xml; rewrite that part without it
APP = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
       '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"/>')
zin = zipfile.ZipFile(TMP + ".raw")
zout = zipfile.ZipFile(TMP, "w", zipfile.ZIP_DEFLATED)
for item in zin.infolist():
    data = APP.encode() if item.filename == "docProps/app.xml" else zin.read(item.filename)
    zout.writestr(item, data)
zout.close()
zin.close()
os.remove(TMP + ".raw")
z = zipfile.ZipFile(TMP)
props = "".join(z.read(f).decode("utf-8", "replace") for f in z.namelist() if f.startswith("docProps/"))
z.close()
bad = [w for w in ("openpyxl", "python") if w.lower() in props.lower()]
bad += ["author field filled"] if re.search(r"<(dc:creator|cp:lastModifiedBy)[^>]*>[^<]+<", props) else []
if bad:
    os.remove(TMP)
    fail("file properties contain %s" % bad)
os.replace(TMP, OUT)
print("\nWROTE " + OUT)
print("italic titles: " + ("yes" if RICH else "no (openpyxl too old for rich text)"))
for n in FILES:
    print("Table S%d: %d rows x %d columns" % (n, len(d[n]) - 1, len(d[n][0])))
