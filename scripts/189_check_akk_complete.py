#!/usr/bin/env python3
# Assembly level and contig count of the Akkermansia genomes in the PPP search; the nine isolate genomes, six of them complete single-contig assemblies
# Source: scripts/check_akk_complete.py
# Output: results/ms_checks/akk_complete_check.txt
"""Read-only: assembly level and contig count of Akkermansia genomes in the PPP search set,
flagging the nine isolate genomes recorded on 2026-09-21."""
import glob, gzip, os, sys
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
MAN = C + "/results/ppp_unified/manifest_v2.tsv"
NINE = ["GCF_040616545", "GCF_000020225", "GCF_002884975", "GCF_026072915", "GCF_036417355",
        "GCF_001683795", "GCF_030848305", "GCF_029854705", "GCF_023516715"]
metas = sorted(glob.glob(C + "/data/gtdb_r226/*bac120*metadata*"))
if not metas or not os.path.exists(MAN):
    print("REFUSED: metadata %s or manifest %s missing" % (metas, MAN))
    print(os.listdir(C + "/data/gtdb_r226") if os.path.isdir(C + "/data/gtdb_r226") else "no data/gtdb_r226")
    sys.exit(1)
op = gzip.open if metas[0].endswith(".gz") else open
mantext = open(MAN).read()
def base(acc):
    return acc.replace("RS_", "").replace("GB_", "").split(".")[0]
rows = []
with op(metas[0], "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    need = ["accession", "gtdb_taxonomy", "ncbi_assembly_level", "contig_count"]
    if any(n not in hdr for n in need):
        print("REFUSED: columns missing from %s: %s" % (metas[0], [n for n in need if n not in hdr]))
        sys.exit(1)
    ix = {n: hdr.index(n) for n in need}
    cat = hdr.index("ncbi_genome_category") if "ncbi_genome_category" in hdr else None
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if ";g__Akkermansia;" not in f[ix["gtdb_taxonomy"]]:
            continue
        b = base(f[ix["accession"]])
        if b not in mantext:
            continue
        rows.append((f[ix["accession"]], f[ix["ncbi_assembly_level"]], f[ix["contig_count"]],
                     f[cat] if cat is not None else "NA", "ISOLATE9" if b in NINE else ""))
print("metadata file:", metas[0])
print("GTDB-listed Akkermansia genomes found in the PPP search manifest:", len(rows))
comp = [r for r in rows if r[1] == "Complete Genome" or r[2] == "1"]
print("complete assembly level or single contig: %d" % len(comp))
for r in comp:
    print("  " + "\t".join(r))
print("the nine isolates:")
for r in rows:
    if r[4]:
        print("  " + "\t".join(r))
print("isolates found: %d of 9" % sum(1 for r in rows if r[4]))
