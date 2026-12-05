#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# NovInvenio 17v24 candidate units: protein rows, distinct proteins, families, unclustered candidates, units, and protein length distributions
# Source: scripts/novinvenio_candidate_units.py
# Output: results/ms_checks/novinvenio_candidate_units.txt (stdout of this script)
# Report-only: count the units in the novinvenio_full novelty output.
# One novelties.NovNN.tsv row = one candidate protein in one target genome. Proteins are
# grouped by family_id; rows with an empty family_id are unclustered (singleton) candidates.
# Also prints protein length distributions for the unclustered candidates and the family
# representatives (family_id is the representative's protein_id). Writes nothing.
import csv, glob, os, statistics, sys
R = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/novinvenio_full/nf_results/novinvenio_full"

files = sorted(glob.glob(R + "/novelties.Nov*.tsv"))
if len(files) != 17:
    print("REFUSED: found %d novelties.NovNN.tsv files, expected 17" % len(files)); sys.exit(1)

rows = []
print("rows per file")
for f in files:
    fr = list(csv.DictReader(open(f), delimiter="\t"))
    rows.extend(fr)
    print("   %-20s %5d" % (os.path.basename(f), len(fr)))
pids = {r["protein_id"] for r in rows}
fams = {r["family_id"] for r in rows if r["family_id"].strip()}
empty = [r for r in rows if not r["family_id"].strip()]

reps = {}
name = None
for line in open(R + "/candidate_family_reps.fasta"):
    if line.startswith(">"):
        name = line[1:].split()[0]; reps[name] = []
    elif name:
        reps[name].append(line.strip())
reps = {k: "".join(v) for k, v in reps.items()}

print()
print("protein rows (sum over 17 files)      %5d" % len(rows))
print("distinct protein_id                   %5d" % len(pids))
print("distinct non-empty family_id          %5d" % len(fams))
print("rows with empty family_id (unclust.)  %5d" % len(empty))
print("candidate units (families + unclust.) %5d" % (len(fams) + len(empty)))
print("candidate_family_reps.fasta sequences %5d" % len(reps))

# lengths: unclustered candidates from their own rows; family reps from the rep's row,
# falling back to candidate_family_reps.fasta if the rep protein has no row
seq = {r["protein_id"]: r["protein_sequence"].strip().rstrip("*") for r in rows}
rep_len, src_fa = [], 0
for f in sorted(fams):
    s = seq.get(f)
    if not s:
        s = reps.get(f, "").rstrip("*"); src_fa += 1
    if not s:
        print("WARNING: no sequence for family representative " + f); continue
    rep_len.append(len(s))
un_len = [len(r["protein_sequence"].strip().rstrip("*")) for r in empty if r["protein_sequence"].strip()]

print()
print("protein length (aa)          n     min  median    mean     max  n<100")
for lab, L in (("unclustered candidates", un_len), ("family representatives", rep_len)):
    print("%-24s %5d %7d %7.1f %7.1f %7d %6d" % (lab, len(L), min(L), statistics.median(L),
          statistics.mean(L), max(L), sum(x < 100 for x in L)))
if src_fa:
    print("(%d family representative lengths taken from candidate_family_reps.fasta)" % src_fa)
if len(un_len) != len(empty):
    print("WARNING: %d unclustered rows have no protein_sequence" % (len(empty) - len(un_len)))
