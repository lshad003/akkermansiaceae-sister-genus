#!/usr/bin/env python3
# Option A: are the 1,047 shared-ancestor orthogroups present in the two outgroup families?
# mode prep:    ref_60.faa  = every OrthoFinder sequence, tagged with its orthogroup
#               outgroup.faa = proteomes of the tree785 outgroup genomes found on the cluster
# mode summary: each outgroup protein is assigned to the orthogroup of its best DIAMOND hit
#               among the 60 proteomes (E <= 1e-10, identity >= 25%, alignment >= 50% of both
#               lengths); outgroup genomes are then counted per orthogroup and per category.
import os, sys, re, glob, csv
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
if len(sys.argv) > 2:
    C = sys.argv[2]
OF = C + "/results/pangenome/orthofinder_out/run1/Results_novelakk"
SEQ = OF + "/Orthogroup_Sequences"
POL = C + "/results/pangenome/orthogroup_polarity.tsv"
TREE = C + "/results/caznvw_tree/iqtree785/tree785.treefile"
FAA = [C + "/results/ref_faa_all", C + "/results/gh75_verru_evolution/ref_faa"]
W = C + "/results/optionA_outgroup"
FAMS = ["Verrucomicrobiaceae", "Chthoniobacteraceae"]

def die(m):
    print("STOP: " + m); sys.exit(1)

def prep():
    for p in (SEQ, POL, TREE):
        if not os.path.exists(p):
            die("missing " + p)
    os.makedirs(W, exist_ok=True)
    out = {}
    for l in re.findall(r"[(,]([^(),:;]+):", open(TREE).read()):
        if l.startswith("OUTGROUP_"):
            m = re.search(r"(GC[AF]_\d{9}\.\d+)", l)
            if m:
                out[m.group(1)] = (l.split("|")[0].replace("OUTGROUP_", ""), l.split("|")[1])
    if len(out) != 202:
        die("expected 202 outgroup accessions in tree785, found %d" % len(out))
    files = sorted(glob.glob(SEQ + "/OG*.fa"))
    n = 0
    with open(W + "/ref_60.faa", "w") as o:
        for fp in files:
            og = os.path.basename(fp)[:-3]
            with open(fp) as f:
                for ln in f:
                    if ln.startswith(">"):
                        o.write(">%s|%s\n" % (og, ln[1:].split()[0])); n += 1
                    else:
                        o.write(ln.replace("*", ""))
    print("ref_60.faa: %d orthogroup files, %d sequences" % (len(files), n))
    man, fam_n, tot = [], Counter(), 0
    with open(W + "/outgroup.faa", "w") as o:
        for acc, (fam, gen) in sorted(out.items()):
            src = next((d + "/" + acc + ".faa" for d in FAA if os.path.isfile(d + "/" + acc + ".faa")), None)
            if src is None:
                man.append((acc, fam, gen, 0, "none")); continue
            k = 0
            with open(src) as f:
                for ln in f:
                    if ln.startswith(">"):
                        k += 1; o.write(">%s|%s|%d\n" % (acc, fam, k))
                    else:
                        o.write(ln.replace("*", ""))
            man.append((acc, fam, gen, k, src)); fam_n[fam] += 1; tot += k
    with open(W + "/outgroup_manifest.tsv", "w") as o:
        o.write("accession\tfamily\tgenus\tn_proteins\tsource\n")
        for r in man:
            o.write("\t".join(map(str, r)) + "\n")
    print("outgroup proteomes used: %s; proteins %d" % (dict(fam_n), tot))
    print("outgroup genomes in tree785 without a proteome: %s" % dict(Counter(r[1] for r in man if r[3] == 0)))
    print("genera with a proteome: %s" % Counter((r[1], r[2]) for r in man if r[3] > 0).most_common(12))
    if max(fam_n.get(f, 0) for f in FAMS) < 5:
        die("fewer than 5 proteomes in every outgroup family")
    for f in FAMS:
        if fam_n.get(f, 0) < 5:
            print("NOTE: %s has %d proteomes, so the summary uses the other family only" % (f, fam_n.get(f, 0)))

def summary():
    H = W + "/outgroup_vs_ref60.tsv"
    for p in (H, W + "/outgroup_manifest.tsv", POL):
        if not os.path.isfile(p):
            die("missing " + p)
    with open(W + "/outgroup_manifest.tsv") as f:
        man = {r["accession"]: (r["family"], r["genus"]) for r in csv.DictReader(f, delimiter="\t") if int(r["n_proteins"]) > 0}
    nfam = Counter(v[0] for v in man.values())
    use = [f for f in FAMS if nfam[f] >= 5]
    print("outgroup genera with a proteome: %d" % len(set(man.values())))
    pres = defaultdict(lambda: defaultdict(set))
    seen, kept = set(), 0
    with open(H) as f:
        for ln in f:
            q, s, pid, alen, qlen, slen, ev, bits = ln.rstrip("\n").split("\t")[:8]
            if q in seen:
                continue
            seen.add(q)
            if float(ev) > 1e-10 or float(pid) < 25 or int(alen) < 0.5 * int(qlen) or int(alen) < 0.5 * int(slen):
                continue
            acc, fam, _ = q.split("|")
            pres[s.split("|")[0]][fam].add(acc); kept += 1
    print("outgroup proteomes: %s" % dict(nfam))
    print("outgroup proteins with a best hit: %d; passing filters: %d" % (len(seen), kept))
    with open(POL) as f:
        pol = list(csv.DictReader(f, delimiter="\t"))
    rows = []
    for r in pol:
        og = r["orthogroup"]
        nv = len(pres[og]["Verrucomicrobiaceae"]); nc = len(pres[og]["Chthoniobacteraceae"])
        ng = len(set(man[a] for fm in FAMS for a in pres[og][fm]))
        rows.append((og, r["category"], r["n_free_genera"], nv, nc, nv + nc, ng))
    with open(W + "/og_outgroup_presence.tsv", "w") as o:
        o.write("orthogroup\tcategory\tn_free_genera\tn_Verrucomicrobiaceae_genomes\tn_Chthoniobacteraceae_genomes\tn_outgroup_genomes\tn_outgroup_genera\n")
        for x in rows:
            o.write("\t".join(map(str, x)) + "\n")
    print("\nOrthogroups with an assigned protein in the outgroup proteomes, by category")
    print("criteria: >=1 outgroup genome; >=2 outgroup genera; >=10%% of the genomes of a family with >=5 proteomes (%s); >=1 genome in each family" % ", ".join(use))
    for cat in ["B_lost_at_gut_ancestor", "shared_gut", "A_lost_in_Akkermansia", "C_Akkermansia_enriched", "D_novel_specific"]:
        sub = [x for x in rows if x[1] == cat]
        if not sub:
            continue
        a = sum(1 for x in sub if x[5] >= 1)
        b = sum(1 for x in sub if x[6] >= 2)
        d = sum(1 for x in sub if any(x[3 + FAMS.index(fm)] >= 0.1 * nfam[fm] for fm in use))
        c = sum(1 for x in sub if x[3] >= 1 and x[4] >= 1)
        print("  %-24s n=%-5d  >=1 genome: %4d (%.1f%%)  >=2 genera: %4d (%.1f%%)  >=10%%: %4d (%.1f%%)  both families: %4d" % (
            cat, len(sub), a, 100.0 * a / len(sub), b, 100.0 * b / len(sub), d, 100.0 * d / len(sub), c))
    pg = [x for x in rows if x[0] == "OG0001762"]
    if pg:
        print("\npgl OG0001762: Verrucomicrobiaceae %d of %d genomes, Chthoniobacteraceae %d of %d" % (
            pg[0][3], nfam["Verrucomicrobiaceae"], pg[0][4], nfam["Chthoniobacteraceae"]))
    print("\nwrote", W + "/og_outgroup_presence.tsv")
    print("DONE")

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "prep":
        prep()
    elif mode == "summary":
        summary()
    else:
        die("usage: optionA_outgroup.py prep|summary")
