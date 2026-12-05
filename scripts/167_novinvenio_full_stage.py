#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Phase 1 NovInvenio staging: 17 NOVEL targets + 24 AKK discovery out-group.
# Resolves each proteome to its source genome (logic from novinvenio_genome_map.py,
# with GB_/RS_ prefixes stripped when matching genome names). Genomes absent from the
# project directories come from the GTDB r226 skani database (decompressed), after a
# tblastn self-check that the proteome was predicted from that same assembly.
# Usage: novinvenio_full_stage.py resolve   (report only, writes nothing)
#        novinvenio_full_stage.py stage     (check + copy + prefix + genome_map.tsv + samples.csv)
import csv, gzip, os, re, shutil, subprocess, sys
B     = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
SRC   = B + "/results/pangenome/orthofinder_in"
OUT   = B + "/results/novinvenio_full"
SKANI = "/srv/projects/db/gtdbtk/226/skani/database"
BLAST = "/opt/linux/rocky/8.x/x86_64/pkgs/ncbi-blast/2.17.0+/bin"
FAAD = [B + "/results/pangenome/gff199", B + "/results/pangenome/gtdb_akk",
        B + "/results/pangenome/outgroups", B + "/results/pangenome/akkfam",
        B + "/results/dbcan_ehi_nonamph", B + "/results/dbcan_ehi_amphibian",
        B + "/results/ref_faa_all"]
FNAD = [B + "/data/amphibia_gtdbtk_input", B + "/results/novel_akk_ani/ref_fna",
        B + "/data/ehi_2025", B + "/data/gtdb_r226", B + "/data/gtdb_r226_verru_extra",
        B + "/data/gtdb_scaffold", B + "/data/endotherm_refs",
        B + "/results/caznvw_tree/genome", B + "/results/phase_gtdbtk/bins"]
MIN_PID = 95.0
mode = sys.argv[1] if len(sys.argv) > 1 else "resolve"

def norm(g):
    for p in ("GB_", "RS_"):
        if g.startswith(p): return g[len(p):]
    return g

def skani_path(acc):
    m = re.match(r"^(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$", acc)
    if not m: return None
    p = "%s/%s/%s/%s/%s/%s_genomic.fna.gz" % (SKANI, m.group(1), m.group(2), m.group(3), m.group(4), acc)
    return p if os.path.isfile(p) and os.path.getsize(p) > 0 else None

# index: first protein header -> normalised source genome name(s)
idx = {}
for d in FAAD:
    if not os.path.isdir(d):
        print("note: no such directory, skipped: " + d); continue
    for f in os.listdir(d):
        if not f.endswith(".faa"): continue
        with open(os.path.join(d, f)) as fh:
            for line in fh:
                if line.startswith(">"):
                    idx.setdefault(line[1:].split()[0], set()).add(norm(f[:-4])); break

# index: normalised genome name -> nucleotide fasta (first directory wins)
fna = {}
for d in FNAD:
    if not os.path.isdir(d):
        print("note: no such directory, skipped: " + d); continue
    for f in os.listdir(d):
        for e in (".fa", ".fna", ".fasta"):
            if f.endswith(e):
                fna.setdefault(norm(f[:-len(e)]), os.path.join(d, f)); break

sets = [("target", sorted(f for f in os.listdir(SRC) if f.startswith("NOVEL_") and f.endswith(".faa"))),
        ("discovery_out", sorted(f for f in os.listdir(SRC) if f.startswith("AKK_clade") and f.endswith(".faa")))]
if len(sets[0][1]) != 17 or len(sets[1][1]) != 24:
    print("REFUSED: target=%d (expect 17), discovery_out=%d (expect 24)" % (len(sets[0][1]), len(sets[1][1])))
    sys.exit(1)

rows, bad = [], []
for role, files in sets:
    for f in files:
        num = re.match(r"^(?:NOVEL_sp|AKK_clade)(\d+)_", f).group(1)
        short = ("Nov" if role == "target" else "Akk") + "%02d" % int(num)
        h = open(os.path.join(SRC, f)).readline()[1:].split()[0]
        g = sorted(idx.get(h, []))
        if len(g) != 1:
            bad.append((f, h, "AMBIGUOUS/UNRESOLVED genome: %s" % g))
            rows.append(dict(f=f, role=role, short=short, g="?", h=h, src="MISSING", how="none")); continue
        g = g[0]
        p, how = fna.get(g), "project"
        if not p:
            p, how = skani_path(g), "skani"
        # keep the GB_/RS_ form if the proteome directory used it, so names match the old map
        gname = None
        for d in FAAD:
            for c in ("GB_" + g, "RS_" + g, g):
                if gname is None and os.path.isfile(os.path.join(d, c + ".faa")): gname = c
        gname = gname or g
        if not p: bad.append((f, h, "no nucleotide FASTA for " + gname)); how = "none"
        rows.append(dict(f=f, role=role, short=short, g=gname, h=h, src=p or "MISSING", how=how))

for r in rows:
    print("%-42s %-13s %-5s %-26s %-7s %s" % (r["f"], r["role"], r["short"], r["g"], r["how"], r["src"]))
print()
print("resolved %d of %d (%d from skani database)" % (len(rows) - len(bad), len(rows),
      sum(r["how"] == "skani" for r in rows)))
for b in bad: print("FAIL  %s  (%s)  %s" % b)
if len(set(r["short"] for r in rows)) != len(rows):
    print("REFUSED: Short codes not unique"); sys.exit(1)

if mode != "stage": sys.exit(0)
if bad:
    print("REFUSED: not staging while any proteome lacks a genome"); sys.exit(1)
if os.path.exists(OUT + "/genome_map.tsv"):
    print("REFUSED: %s/genome_map.tsv already exists; move it aside to re-stage" % OUT); sys.exit(1)

# assembly check: first 3 proteins of each skani-sourced proteome vs its own decompressed genome
CHK = OUT + "/assembly_check"
os.makedirs(CHK, exist_ok=True)
fails = []
print("\nassembly check (tblastn, first 3 proteins, need >= %.0f%% identity each)" % MIN_PID)
for r in rows:
    if r["how"] != "skani": continue
    gf = CHK + "/" + r["g"] + ".fna"
    with gzip.open(r["src"], "rt") as fi, open(gf, "w") as fo:
        shutil.copyfileobj(fi, fo)
    q, recs, cur = CHK + "/" + r["g"] + ".first3.faa", [], None
    for line in open(os.path.join(SRC, r["f"])):
        if line.startswith(">"):
            if len(recs) == 3: break
            cur = [line.split()[0] + "\n"]; recs.append(cur)
        elif cur is not None:
            cur.append(line)
    open(q, "w").write("".join("".join(x) for x in recs))
    subprocess.run([BLAST + "/makeblastdb", "-in", gf, "-dbtype", "nucl", "-out", gf],
                   check=True, stdout=subprocess.DEVNULL)
    res = subprocess.run([BLAST + "/tblastn", "-query", q, "-db", gf, "-evalue", "1e-5",
                          "-max_target_seqs", "5", "-outfmt", "6 qseqid sseqid pident length qlen qcovs evalue"],
                         check=True, capture_output=True, text=True).stdout
    best = {}
    for line in res.splitlines():
        c = line.split("\t")
        if c[0] not in best or float(c[2]) > float(best[c[0]][2]): best[c[0]] = c
    ok = True
    for x in recs:
        pid = x[0][1:].strip()
        b = best.get(pid)
        if b and float(b[2]) >= MIN_PID:
            print("   %-5s %-22s %-24s pident %6.2f  qcov %3s  %s" % (r["short"], r["g"], pid, float(b[2]), b[5], b[1]))
        else:
            ok = False
            print("   %-5s %-22s %-24s FAIL (%s)" % (r["short"], r["g"], pid,
                  "best pident %.2f" % float(b[2]) if b else "no hit"))
    if not ok: fails.append(r["short"] + " " + r["g"])
if fails:
    print("REFUSED: assembly check failed for: " + ", ".join(fails))
    print("nothing staged; decompressed test genomes left in " + CHK); sys.exit(1)

os.makedirs(OUT + "/proteomes", exist_ok=True)
os.makedirs(OUT + "/genomes", exist_ok=True)
print()
seen = set()
for r in rows:
    dst = OUT + "/genomes/" + r["g"] + ".fna"
    if r["how"] == "skani":
        shutil.move(CHK + "/" + r["g"] + ".fna", dst)
    else:
        shutil.copy(r["src"], dst)
    n = 0
    with open(os.path.join(SRC, r["f"])) as fi, open(OUT + "/proteomes/" + r["f"], "w") as fo:
        for line in fi:
            if line.startswith(">"):
                n += 1
                pid = r["g"] + "|" + line[1:].split()[0]
                if pid in seen:
                    print("REFUSED: duplicate protein ID " + pid); sys.exit(1)
                seen.add(pid)
                fo.write(">" + pid + "\n")
            else:
                fo.write(line)
    r["n"], r["dst"] = n, dst
    print("%-42s %-5s %-26s %5d proteins" % (r["f"], r["short"], r["g"], n))

with open(OUT + "/genome_map.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["proteome", "role", "source_genome", "first_protein_header", "nucleotide_fasta",
                "short", "genome_source", "original_nucleotide_fasta"])
    for r in rows:
        w.writerow([r["f"], r["role"], r["g"], r["h"], r["dst"], r["short"], r["how"], r["src"]])

with open(OUT + "/samples.csv", "w") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["GROUP", "Species", "Strain", "Protein", "DNA", "Short", "TaxonGroup"])
    for r in rows:
        tgt = r["role"] == "target"
        w.writerow(["DISCOVERY_TARGET" if tgt else "DISCOVERY_OUT", r["f"][:-4], r["g"],
                    "proteomes/" + r["f"], "genomes/" + r["g"] + ".fna", r["short"], "NOVEL_target" if tgt else "AKK_clade"])
print("\nstaged %d proteomes (%d proteins) and %d genomes in %s" % (len(rows), len(seen), len(rows), OUT))
print("wrote genome_map.tsv and samples.csv")
