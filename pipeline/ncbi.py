#!/usr/bin/env python3
"""Small, polite NCBI helpers (E-utilities and Datasets v2).

No API key and no personal details are sent: the client identifies itself as
research-client/1.0, and calls are spaced to stay under 3 requests per second.
"""
import json
import time
import urllib.parse
import urllib.request

UA = "research-client/1.0"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/"
_last = [0.0]


def _wait(gap=0.4):
    dt = time.time() - _last[0]
    if dt < gap:
        time.sleep(gap - dt)
    _last[0] = time.time()


def get(url, timeout=120, tries=4, data=None, headers=None):
    hdrs = {"User-Agent": UA}
    if headers:
        hdrs.update(headers)
    for i in range(tries):
        _wait()
        try:
            req = urllib.request.Request(url, data=data, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001 - retry any transport error
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))
            last = e
    raise RuntimeError(last)


def eutil(name, **params):
    params.setdefault("tool", "research-client")
    return get(EUTILS + name + ".fcgi?" + urllib.parse.urlencode(params, doseq=True))


def nuccore_to_assembly(acc):
    """Return (assembly accession, assembly name) for a nuccore accession."""
    x = json.loads(eutil("elink", dbfrom="nuccore", db="assembly", id=acc,
                         retmode="json"))
    uids = []
    for ls in x.get("linksets", []):
        for db in ls.get("linksetdbs", []):
            uids += db.get("links", [])
    if not uids:
        return None, None
    s = json.loads(eutil("esummary", db="assembly", id=",".join(uids), retmode="json"))
    best = None
    for uid in s["result"].get("uids", []):
        r = s["result"][uid]
        a = r.get("assemblyaccession", "")
        # prefer the RefSeq (GCF) record, then the newest version
        key = (a.startswith("GCF_"), a)
        if best is None or key > best[0]:
            best = (key, a, r.get("assemblyname", ""))
    return best[1], best[2]


def datasets_download(accessions, out_zip, include=("GENOME_FASTA",)):
    """Download a Datasets genome package (zip) for up to ~100 accessions."""
    body = json.dumps({"accessions": list(accessions),
                       "include_annotation_type": list(include)}).encode()
    blob = get(DATASETS + "genome/download?filename=ncbi_dataset.zip", timeout=900,
               data=body, headers={"Content-Type": "application/json",
                                   "Accept": "application/zip"})
    with open(out_zip, "wb") as fh:
        fh.write(blob)
    return len(blob)
