"""Run the two searches fixed in the released protocol and write the screening files -> update_review/records/ (gitignored).
Fails closed on a short or incomplete download. Usage: python update_review/run_search.py"""
import datetime
import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "records"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
STATUSES = "COMPLETED|ACTIVE_NOT_RECRUITING|TERMINATED|UNKNOWN"


def get(url, data=None):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, data, timeout=90) as r:
                return r.read()
        except OSError:
            if attempt == 3:
                raise
            time.sleep(3 * (attempt + 1))


def text(node):
    return "".join(node.itertext()).strip() if node is not None else ""


def pubmed(query, today):
    form = {"db": "pubmed", "term": query, "retmax": 5000, "retmode": "json", "datetype": "edat", "mindate": "2025/08/01", "maxdate": today.replace("-", "/")}
    found = json.loads(get(EUTILS + "esearch.fcgi", urllib.parse.urlencode(form).encode()))["esearchresult"]
    ids, count = found["idlist"], int(found["count"])
    if not count or len(ids) != count:
        raise SystemExit(f"FAIL: PubMed returned {len(ids)} of {count} ids")
    records = {}
    for k in range(0, len(ids), 100):
        root = ET.fromstring(get(EUTILS + "efetch.fcgi", urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids[k:k + 100]), "retmode": "xml"}).encode()))
        for art in root:
            pmid = text(art.find(".//PMID"))
            parts = [(f"{a.get('Label')}: " if a.get("Label") else "") + text(a) for a in art.findall(".//Abstract/AbstractText")]
            doi = next((text(i) for i in art.findall("./PubmedData/ArticleIdList/ArticleId") if i.get("IdType") == "doi"), "")
            year = text(art.find(".//JournalIssue/PubDate/Year")) or text(art.find(".//JournalIssue/PubDate/MedlineDate"))[:4]
            records[pmid] = {"pmid": pmid, "title": text(art.find(".//ArticleTitle")) or text(art.find(".//BookTitle")),
                             "abstract": " ".join(parts), "journal": text(art.find(".//ISOAbbreviation")), "year": year, "doi": doi}
        time.sleep(0.4)
    if set(records) != set(ids):
        raise SystemExit(f"FAIL: details downloaded for {len(records)} of {len(ids)} PubMed records")
    return [records[i] for i in ids]


def agents(query):
    """The names in the first OR group of the released query."""
    first = query[:query.index("MACE[all]")]
    names = [n for n in re.findall(r"([A-Za-z0-9-]+)\*?\[all\]", first)]
    drop = {"glucagon-like", "peptide", "ITCA", "650"}
    return [n for n in dict.fromkeys(names) if n not in drop] + ["glucagon-like peptide", "ITCA 650"]


def registry(names):
    studies, per_agent = {}, {}
    for name in names:
        token, seen = None, 0
        while True:
            params = {"query.intr": name, "filter.overallStatus": STATUSES, "pageSize": 1000, "countTotal": "true"}
            if token:
                params["pageToken"] = token
            page = json.loads(get("https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(params)))
            if not token:
                total = page["totalCount"]
            for s in page["studies"]:
                seen += 1
                p = s["protocolSection"]
                if (p.get("designModule", {}).get("enrollmentInfo", {}).get("count") or 0) >= 1000:
                    studies[p["identificationModule"]["nctId"]] = p
            token = page.get("nextPageToken")
            if not token:
                break
        if seen != total:
            raise SystemExit(f"FAIL: ClinicalTrials.gov gave {seen} of {total} studies for {name}")
        per_agent[name] = total
        time.sleep(0.3)
    records = []
    for nct, p in sorted(studies.items()):
        design = p.get("designModule", {})
        arms = "; ".join(f"{i.get('type')}: {i.get('name')}" for i in p.get("armsInterventionsModule", {}).get("interventions", []))
        outcomes = "; ".join(o["measure"] for o in p.get("outcomesModule", {}).get("primaryOutcomes", []))
        body = " | ".join([
            f"Registry record, {p['statusModule']['overallStatus']}, {design.get('studyType', '')}, "
            f"{design.get('designInfo', {}).get('allocation', 'allocation not stated')}, enrolment {design['enrollmentInfo']['count']}",
            "Conditions: " + "; ".join(p.get("conditionsModule", {}).get("conditions", [])), "Interventions: " + arms,
            "Primary outcomes: " + outcomes, p.get("descriptionModule", {}).get("briefSummary", "")])
        records.append({"nct": nct, "title": f"{nct}: {p['identificationModule'].get('briefTitle', '')}", "abstract": body, "journal": "ClinicalTrials.gov", "year": "", "doi": ""})
    return records, per_agent


def main():
    today = datetime.date.today().isoformat()
    query = (HERE / "public" / "search_pubmed.txt").read_text(encoding="utf-8").strip()
    OUT.mkdir(exist_ok=True)
    papers = pubmed(query, today)
    trials, per_agent = registry(agents(query))
    if not trials:
        raise SystemExit("FAIL: no registry studies")
    log = {"searched": today, "protocol": "https://github.com/mahmood726-cyber/glp1-mace-update-protocol/releases/tag/v1.0"}
    for name, rows in (("pubmed", papers), ("ctgov", trials)):
        path = OUT / f"{name}_{today}.json"
        if path.exists():
            raise SystemExit(f"FAIL: {path.name} exists; the search of record is not overwritten")
        path.write_text(json.dumps(rows, ensure_ascii=False, indent=1), encoding="utf-8")
        log[name] = {"records": len(rows), "file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    log["ctgov"]["studies_per_agent_before_size_limit"] = per_agent
    (HERE / "search_log.json").write_text(json.dumps(log, indent=1), encoding="utf-8")
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
