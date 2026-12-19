"""Phase 2, step 13: fetch GLP-1 RA adverse event literature from PubMed (E-utilities).

Query: any GLP-1 RA ingredient or brand name AND adverse event / case report terms,
publication date 2015 to present. Stores PMID, title, abstract, year, publication types,
MeSH terms in data/pubmed/glp1_abstracts.jsonl (+ a CSV copy in outputs/nlp/).

Rate limit: NCBI allows 3 requests/second without an API key; we sleep 0.4 s between calls.
Run:  python scripts/nlp/13_fetch_pubmed.py
"""
import json
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "pubmed"
OUT = ROOT / "outputs" / "nlp"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "faers_glp1_lit_surveillance"

DRUGS = ["semaglutide", "tirzepatide", "liraglutide", "dulaglutide", "exenatide",
         "lixisenatide", "Ozempic", "Wegovy", "Rybelsus", "Mounjaro", "Zepbound", "Victoza",
         "Saxenda", "Trulicity", "Byetta", "Bydureon", "Adlyxin", "Soliqua", "Xultophy"]
AE_TERMS = ['"adverse effects"[Subheading]', '"Drug-Related Side Effects and Adverse Reactions"[MeSH]',
            '"case reports"[Publication Type]', '"adverse event"[tiab]', '"adverse events"[tiab]',
            '"adverse reaction"[tiab]', '"adverse reactions"[tiab]', '"side effect"[tiab]',
            '"side effects"[tiab]', 'toxicity[tiab]', '"case report"[tiab]']
QUERY = (f"({' OR '.join(f'{d}[tiab]' for d in DRUGS)}) AND ({' OR '.join(AE_TERMS)}) "
         f'AND ("2015/01/01"[dp] : "3000"[dp]) AND hasabstract AND english[lang]')


def get(endpoint, **params):
    params.update(tool=TOOL)
    for attempt in range(5):
        time.sleep(0.4)
        try:
            r = requests.post(EUTILS + endpoint, data=params, timeout=120)
            if r.status_code == 429:
                time.sleep(5 * (attempt + 1))
                continue
            r.raise_for_status()
            return r
        except requests.RequestException as e:
            print("  retry:", e)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"{endpoint} failed")


def parse(xml_text):
    out = []
    for art in ET.fromstring(xml_text).findall(".//PubmedArticle"):
        mc = art.find("MedlineCitation")
        pmid = mc.findtext("PMID")
        a = mc.find("Article")
        title = "".join(a.find("ArticleTitle").itertext()) if a.find("ArticleTitle") is not None else ""
        parts = []
        for t in a.findall("Abstract/AbstractText"):
            txt = "".join(t.itertext()).strip()
            if txt:
                lab = t.get("Label")
                parts.append(f"{lab}: {txt}" if lab else txt)
        year = (a.findtext("Journal/JournalIssue/PubDate/Year")
                or (a.findtext("Journal/JournalIssue/PubDate/MedlineDate") or "")[:4])
        ptypes = [p.text for p in a.findall("PublicationTypeList/PublicationType")]
        mesh = [m.findtext("DescriptorName") for m in mc.findall("MeshHeadingList/MeshHeading")]
        out.append({"pmid": pmid, "title": title, "abstract": " ".join(parts),
                    "year": int(year) if year and year.isdigit() else None,
                    "pub_types": ptypes, "mesh": mesh,
                    "journal": a.findtext("Journal/Title")})
    return out


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    r = get("esearch.fcgi", db="pubmed", term=QUERY, usehistory="y", retmax=0, retmode="json")
    res = r.json()["esearchresult"]
    count, webenv, qk = int(res["count"]), res["webenv"], res["querykey"]
    print(f"PubMed hits: {count:,}")
    recs, batch = [], 200
    for start in range(0, count, batch):
        x = get("efetch.fcgi", db="pubmed", query_key=qk, WebEnv=webenv, retstart=start,
                retmax=batch, retmode="xml")
        recs.extend(parse(x.text))
        print(f"  fetched {len(recs):,}/{count:,}", flush=True)
    df = pd.DataFrame(recs).drop_duplicates("pmid")
    df = df[df.abstract.str.len() > 0]
    with open(DATA / "glp1_abstracts.jsonl", "w", encoding="utf-8") as fh:
        for rec in df.to_dict("records"):
            fh.write(json.dumps(rec) + "\n")
    df.assign(pub_types=df.pub_types.str.join("; "), mesh=df.mesh.str.join("; ")) \
      .drop(columns=["abstract"]).to_csv(OUT / "pubmed_corpus_index.csv", index=False)
    (OUT / "pubmed_query.txt").write_text(f"{QUERY}\n\nhits: {count}\nwith abstract: {len(df)}\n")
    print(f"saved {len(df):,} abstracts; case reports: "
          f"{df.pub_types.apply(lambda p: 'Case Reports' in p).sum():,}")


if __name__ == "__main__":
    main()
