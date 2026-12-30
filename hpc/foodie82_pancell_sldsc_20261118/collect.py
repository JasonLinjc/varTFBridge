"""Collect the frozen 82-trait panel without altering historical q or QC."""
import hashlib
import json
import sys
from collections import Counter,defaultdict
from pathlib import Path

sys.path.insert(0,str(Path(__file__).parent))
from prepare import OLD,load,write,validated_result
import importlib.util
spec=importlib.util.spec_from_file_location('previous_collection',OLD/'collect.py')
old=importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)


def bh(rows,field):
    ranked=sorted((r for r in rows if r['Enrichment_p'] is not None),key=lambda r:r['Enrichment_p'])
    last=1.0
    for rank,r in reversed(list(enumerate(ranked,1))):
        last=min(last,r['Enrichment_p']*len(ranked)/rank)
        r[field]=last
    for r in rows:r.setdefault(field,None)


def main(root):
    for r in load(root/'preservation.tsv'):
        assert hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256']
    out=root/'collection'
    out.mkdir()
    rows,missing=[],[]
    for t in load(root/'tasks_all.tsv'):
        p=Path(t['prior_result'] or t['expected_result'])
        if not validated_result(p,t):
            missing.append(dict(t,reason='missing_or_provenance_validation_failed'))
        else:rows.append(old.describe(t,p))
    if missing:write(out/'missing.tsv',missing)
    if len(rows)==3444:
        bh(rows,'enrichment_q_global_3444')
        grouped=defaultdict(list)
        for r in rows:grouped[r['trait']].append(r)
        for group in grouped.values():
            assert len(group)==42
            bh(group,'enrichment_q_within_trait_42')
    if rows:write(out/'sldsc_results.tsv',rows)
    summary=dict(expected=3444,validated=len(rows),missing=len(missing),
                 by_panel=dict(Counter(r['panel'] for r in rows)),
                 qc_counts=dict(Counter(x for r in rows for x in r['qc_flags'].split(';') if x)),
                 global_q_available=len(rows)==3444,
                 comparison='separate baselineLD+FPraw and baselineLD+NDRraw fits; point estimates alone do not test their difference')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary),flush=True)
    if missing:raise SystemExit(1)


if __name__=='__main__':main(Path(sys.argv[1]))
