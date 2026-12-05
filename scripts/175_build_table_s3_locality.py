#!/usr/bin/env python3
# Table S3 v2: adds country, state_or_region, county and locality_source per animal; host_order Caudata for the 46 EHI rows
# Source: scripts/build_table_s3_locality.py
# Output: results/table_s3_v2/TableS3_host_metadata.tsv
# Table S3 v2: add sampling locality (country, state/region, county) and fill host_order for EHI rows.
# This study: state/county from data/251027_16S_metadata_final.xlsx joined on animal_number.
# EHI: locality from each animal's sample record (animal_id = biosample), ENA first, NCBI BioSample fallback.
import os, re, time, urllib.request, xml.etree.ElementTree as ET
import pandas as pd
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
S3 = CH3 + "/results/tables/TableS3_host_metadata.tsv"
XL = CH3 + "/data/251027_16S_metadata_final.xlsx"
OUTDIR = CH3 + "/results/table_s3_v2"
OUT = OUTDIR + "/TableS3_host_metadata.tsv"
RAW = OUTDIR + "/ehi_locality_raw.tsv"
GEO = ("geo", "country", "region", "locality")
NEWTS = {"Lissotriton helveticus", "Calotriton asper"}

def norm(x):
    m = re.match(r"([A-Za-z]+)0*(\d+)", str(x).strip())
    return (m.group(1).upper() + m.group(2)) if m else str(x).strip().upper()
def get(url):
    with urllib.request.urlopen(url, timeout=30) as r:
        return r.read().decode("utf-8", "ignore")
def ena_attrs(acc):
    root = ET.fromstring(get("https://www.ebi.ac.uk/ena/browser/api/xml/%s" % acc))
    out = {}
    for a in root.iter("SAMPLE_ATTRIBUTE"):
        t, v = (a.findtext("TAG") or "").strip(), (a.findtext("VALUE") or "").strip()
        if any(k in t.lower() for k in GEO):
            out[t] = v
    return out
def ncbi_attrs(acc):
    ids = re.findall(r"<Id>(\d+)</Id>", get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=biosample&term=%s" % acc))
    if not ids:
        return {}
    time.sleep(0.4)
    root = ET.fromstring(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=%s" % ids[0]))
    out = {}
    for a in root.iter("Attribute"):
        t = a.get("attribute_name") or a.get("harmonized_name") or ""
        if any(k in t.lower() for k in GEO):
            out[t] = (a.text or "").strip()
    return out
def blank(v):
    return v is None or str(v).strip() in ("", "nan", "NA", "None")

if os.path.exists(OUT):
    raise SystemExit("STOP: %s already exists; nothing written" % OUT)
os.makedirs(OUTDIR, exist_ok=True)
s3 = pd.read_csv(S3, sep="\t", dtype=str)
md = pd.read_excel(XL, dtype=str)
md["_a"] = md["animal_number"].map(norm)
md = md.drop_duplicates("_a").set_index("_a")

country, region, county, src, raw = [], [], [], [], []
for _, r in s3.iterrows():
    if r["dataset"] != "EHI_2025":
        a = norm(r["animal_id"])
        if a not in md.index:
            country.append(""); region.append(""); county.append(""); src.append("NOT FOUND in 16S metadata")
            continue
        m = md.loc[a]
        st, co, site = m["state"], m["county"], str(m["site"])
        s = "16S metadata"
        if blank(st) and "zoo" in site.lower():
            st, co, s = "TN", "Knox", "16S metadata site '%s'; state and county from the zoo location" % site
        country.append("USA"); region.append(st); county.append(co); src.append(s)
    else:
        acc, attrs, via = r["animal_id"], {}, ""
        try:
            attrs, via = ena_attrs(acc), "ENA"
        except Exception:
            attrs = {}
        if not attrs:
            try:
                attrs, via = ncbi_attrs(acc), "NCBI BioSample"
            except Exception:
                attrs = {}
        time.sleep(0.4)
        raw.append(dict({"animal_id": acc, "via": via}, **attrs))
        c = next((v for t, v in attrs.items() if "country" in t.lower()), "")
        reg = next((v for t, v in attrs.items() if "region" in t.lower() or "locality" in t.lower()), "")
        gl = next((v for t, v in attrs.items() if t.lower() == "geo_loc_name"), "")
        if not c and gl:
            c = gl.split(":")[0].strip()
            reg = reg or (gl.split(":", 1)[1].strip() if ":" in gl else "")
        country.append(c); region.append(reg); county.append(""); src.append(via or "NOT FOUND")

s3["country"], s3["state_or_region"], s3["county"], s3["locality_source"] = country, region, county, src
fix = (s3["dataset"] == "EHI_2025") & s3["host_order"].map(blank)
if not s3.loc[fix, "host_species"].isin(NEWTS).all():
    raise SystemExit("STOP: an EHI row with blank host_order is not one of the two newt species; nothing written")
s3.loc[fix, "host_order"] = "Caudata"
s3.to_csv(OUT, sep="\t", index=False)
pd.DataFrame(raw).to_csv(RAW, sep="\t", index=False)

print("host_order filled for %d EHI rows" % fix.sum())
print("\nthis study (20):")
print(s3[s3["dataset"] != "EHI_2025"].groupby(["country", "state_or_region", "county"]).size().to_string())
print("\nEHI (46):")
e = s3[s3["dataset"] == "EHI_2025"]
print(e.groupby(["host_species", "country", "state_or_region"], dropna=False).size().to_string())
print("\nEHI attribute tags seen:", sorted(set(k for d in raw for k in d if k not in ("animal_id", "via"))))
print("rows with no locality:", list(s3.loc[s3["country"].map(blank), "animal_id"]))
print("wrote", OUT, "and", RAW)
