"""Build the P*.var variation snapshots used by study.py, extended.py and review_extras.py.

The EMBL-EBI Proteins API variation service returns, for each UniProt accession, every variant
it holds with cross-references to many upstream databases. Those databases have their own terms
of use, so this repository does not carry the full responses. Each P*.var file here keeps only
the fields the analysis reads:

  top level   accession, sequence, sequenceVersion
  feature     type, begin, end, wildType, alternativeSequence, consequenceType,
              clinicalSignificances (type, sources, reviewStatus),
              association (name, disease)

The analysis gives the same tables from the reduced files as from the full responses.
variation_sha256.txt records the SHA-256 of each full response retrieved on 20 December 2026.

Usage
  python fetch_variation.py                 download the three records and write reduced P*.var
  python fetch_variation.py FULL.json ...   reduce full responses already saved on disk

Downloading needs network access to www.ebi.ac.uk. A record downloaded later may differ from the
20 December 2026 snapshot, because ClinVar assertions change; the script prints the SHA-256 of
each full response so that this can be checked against variation_sha256.txt.
"""
import hashlib, json, sys, urllib.request

ACCESSIONS = ('P00451', 'P00740', 'P04275')
URL = 'https://www.ebi.ac.uk/proteins/api/variation/'
FEATURE_KEYS = ('type', 'begin', 'end', 'wildType', 'alternativeSequence', 'consequenceType')
SIGNIFICANCE_KEYS = ('type', 'sources', 'reviewStatus')
ASSOCIATION_KEYS = ('name', 'disease')


def reduce(record):
    """Keep only the fields the analysis reads."""
    out = {k: record[k] for k in ('accession', 'sequence', 'sequenceVersion') if k in record}
    out['features'] = []
    for f in record['features']:
        g = {k: f[k] for k in FEATURE_KEYS if k in f}
        if 'association' in f:
            g['association'] = [{k: a[k] for k in ASSOCIATION_KEYS if k in a} for a in f['association']]
        if 'clinicalSignificances' in f:
            g['clinicalSignificances'] = [{k: t[k] for k in SIGNIFICANCE_KEYS if k in t}
                                          for t in f['clinicalSignificances']]
        out['features'].append(g)
    return out


def write(raw):
    record = json.loads(raw)
    name = record['accession'] + '.var'
    with open(name, 'w') as h:
        json.dump(reduce(record), h, separators=(',', ':'))
    print(name, len(record['features']), 'features; full response SHA-256', hashlib.sha256(raw).hexdigest())


if __name__ == '__main__':
    if len(sys.argv) > 1:
        for path in sys.argv[1:]:
            with open(path, 'rb') as h:
                write(h.read())
    else:
        for acc in ACCESSIONS:
            req = urllib.request.Request(URL + acc, headers={'Accept': 'application/json'})
            write(urllib.request.urlopen(req, timeout=120).read())
