#!/usr/bin/env python3
# Table S6 CAZy family prevalence by genus, publication column names
# Source: scripts/format_table_s6.py
# Output: results/tables_final/TableS6_cazy_by_genus.tsv
# Table S6: CAZy family prevalence (percent of genomes) by genus, with publication column
# names (NOVEL -> Amphibiicola, AKK_all -> Akkermansia). Values are copied unchanged.
# Source: results/novel_akk_tree/cazy_by_genus.tsv
# Output: results/tables_final/TableS6_cazy_by_genus.tsv (copied to repo tables/)
import os, sys, shutil, time

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
SRC = C + "/results/novel_akk_tree/cazy_by_genus.tsv"
OUT = C + "/results/tables_final/TableS6_cazy_by_genus.tsv"
REPO = R + "/tables/TableS6_cazy_by_genus.tsv"
BAK = C + "/results/repo_build"
STAMP = time.strftime("%Y%m%d_%H%M%S")

EXPECT = ["family", "NOVEL", "AKK_all", "Luteolibacter", "Haloferula", "Rubritalea",
          "Roseibacillus", "Roseibacillus_B", "SW10", "Oceaniferula", "UBA956"]
RENAME = {"NOVEL": "Amphibiicola", "AKK_all": "Akkermansia"}


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


for p in (SRC, os.path.dirname(OUT), os.path.dirname(REPO)):
    if not os.path.exists(p):
        die("missing " + p)

src_txt = open(SRC).read()
lines = src_txt.splitlines()
hdr = lines[0].split("\t")
if hdr != EXPECT:
    die("source header is %s" % hdr)
rows = [l for l in lines[1:] if l.strip()]
if len(rows) != 17:
    die("expected 17 family rows, found %d" % len(rows))
for l in rows:
    if len(l.split("\t")) != len(EXPECT):
        die("ragged row: " + l)

new_hdr = [RENAME.get(h, h) for h in hdr]
out_txt = "\t".join(new_hdr) + "\n" + "\n".join(rows) + "\n"

if os.path.exists(REPO):
    cur = open(REPO).read()
    if cur == out_txt:
        print("Repo Table S6 already current. No change.")
        sys.exit(0)
    if cur.splitlines() != lines:
        a, b = cur.splitlines(), lines
        for i in range(max(len(a), len(b))):
            x = a[i] if i < len(a) else "<none>"
            y = b[i] if i < len(b) else "<none>"
            if x != y:
                print("first difference at line %d" % (i + 1))
                print("  repo:   " + x)
                print("  source: " + y)
                break
        die("repo Table S6 is not a copy of cazy_by_genus.tsv; source unclear")

open(OUT, "w").write(out_txt)
print("wrote " + OUT)
if os.path.exists(REPO):
    b = BAK + "/bak_" + STAMP + "_" + os.path.basename(REPO)
    shutil.copy2(REPO, b)
    print("backup " + b)
shutil.copy2(OUT, REPO)
print("copied -> " + REPO)
print("header: " + " | ".join(new_hdr))
print("rows: %d" % len(rows))
