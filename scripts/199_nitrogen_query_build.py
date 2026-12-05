#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Nitrogen-regulation search queries: representatives of the 11 NovInvenio units in the supported glnB, glnD and glnII orthogroups
# Source: scripts/nitrogen_query_build.py
# Output: results/nitrogen_unified/query_map.tsv
# Build the query set for the nitrogen-regulation search: the representative sequence of every
# NovInvenio unit in the three supported orthogroups glnB OG0001443, glnD OG0001339 and glnII
# OG0001381 (from results/novinvenio_full/candidate_orthogroups.tsv, repo 198). Sequences from
# candidate_family_reps.fasta. Writes results/nitrogen_unified/nitrogen_query.faa and
# query_map.tsv. Guarded: refuses unless each orthogroup is supported, carries its gene name,
# holds the expected number of units, and every representative sequence is found.
import csv, os, sys
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
OGT = C + "/results/novinvenio_full/candidate_orthogroups.tsv"
REPS = C + "/results/novinvenio_full/nf_results/novinvenio_full/candidate_family_reps.fasta"
W = C + "/results/nitrogen_unified"
GENES = [("OG0001443", "glnB", 2), ("OG0001339", "glnD", 6), ("OG0001381", "glnII", 3)]


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


rows = {r["orthogroup"]: r for r in csv.DictReader(open(OGT), delimiter="\t")}
seqs, name = {}, None
for line in open(REPS):
    if line.startswith(">"):
        name = line[1:].split()[0].split("::")[-1]
        seqs[name] = []
    elif name:
        seqs[name].append(line.strip())
q = []
for og, gene, n in GENES:
    r = rows.get(og)
    if r is None:
        die(og + " not in " + OGT)
    if r["status"] != "supported":
        die("%s status is '%s', expected supported" % (og, r["status"]))
    if gene not in r["swissprot_genes"].split(","):
        die("%s swissprot_genes '%s' lacks %s" % (og, r["swissprot_genes"], gene))
    units = [u for u in r["unit_ids"].split(",") if u]
    if len(units) != n:
        die("%s holds %d units, expected %d" % (og, len(units), n))
    for i, u in enumerate(units, 1):
        if u not in seqs or not "".join(seqs[u]):
            die("no representative sequence for unit " + u)
        q.append(("%s_%d" % (gene, i), gene, og, u, "".join(seqs[u])))
os.makedirs(W, exist_ok=True)
with open(W + "/nitrogen_query.faa", "w") as fh:
    for qid, gene, og, u, s in q:
        fh.write(">%s\n%s\n" % (qid, s))
with open(W + "/query_map.tsv", "w") as fh:
    fh.write("query\tgene\torthogroup\tunit_id\tlength_aa\n")
    for qid, gene, og, u, s in q:
        fh.write("%s\t%s\t%s\t%s\t%d\n" % (qid, gene, og, u, len(s)))
for qid, gene, og, u, s in q:
    print("%-8s %-10s %4d aa  %s" % (qid, og, len(s), u))
print("written %s/nitrogen_query.faa (%d queries) and query_map.tsv" % (W, len(q)))
