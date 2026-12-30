"""Collect FP10 and append a three-annotation comparison without replacing history."""
import hashlib
import importlib.util
import json
import sys
import subprocess
from collections import Counter,defaultdict
from pathlib import Path
from prepare import ORIGINAL,LEGACY,load,write,validated_result,METRICS,log_for

spec=importlib.util.spec_from_file_location('legacy_collection',LEGACY/'collect.py')
legacy=importlib.util.module_from_spec(spec);spec.loader.exec_module(legacy)


def bh(rows,field):
    ranked=sorted([r for r in rows if r['Enrichment_p'] is not None],key=lambda r:r['Enrichment_p'])
    last=1.
    for rank,r in reversed(list(enumerate(ranked,1))):
        last=min(last,r['Enrichment_p']*len(ranked)/rank);r[field]=last
    for r in rows:r.setdefault(field,None)


def main(root):
    for x in load(root/'preservation.tsv'):assert hashlib.sha256(Path(x['path']).read_bytes()).hexdigest()==x['sha256']
    out=root/'collection';out.mkdir()
    new=[];missing=[]
    for t in load(root/'tasks_all.tsv'):
        p=Path(t['prior_result'] or t['expected_result'])
        if validated_result(p,t):new.append(legacy.describe(t,p))
        else:missing.append(dict(t,reason='missing_or_invalid_provenance'))
    if missing:write(out/'missing.tsv',missing)
    if new:write(out/'FP10_collected.tsv',new)
    receipt=dict(expected_FP10=1722,validated_FP10=len(new),missing=len(missing),
                 QC_counts=dict(Counter(x for r in new for x in r['qc_flags'].split(';') if x)))
    if len(new)==1722:
        old=load(ORIGINAL/'collection/sldsc_results.tsv');assert len(old)==3444
        for r in old:
            for field in METRICS:
                r[field]=legacy.numeric(r[field])
        keys={(r['trait'],r['cell'],r['annotation']) for r in old+new}
        assert len(keys)==5166
        bh(new,'q_FP10_only_1722')
        for r in old:r['q_FP10_only_1722']=None
        all_rows=old+new
        bh(all_rows,'q_three_annotations_5166')
        paired=[r for r in all_rows if r['annotation'] in ['FP10','NDRraw']]
        assert len(paired)==3444
        bh(paired,'q_FP10_NDR_3444')
        for r in all_rows:r.setdefault('q_FP10_NDR_3444',None)
        groups=defaultdict(list)
        for r in all_rows:groups[r['trait']].append(r)
        for group in groups.values():assert len(group)==63;bh(group,'q_within_trait_63')
        # Union fields: all original q, source and QC fields are retained.
        fields=list(dict.fromkeys(k for r in all_rows for k in r))
        import csv
        with (out/'three_annotation_results.tsv').open('x') as f:
            w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(all_rows)
        subprocess.run([str(ORIGINAL.parent.parent/'software/susieR_0.14.2/bin/Rscript'),
                        str(root/'validate_fdr.R'),str(out/'three_annotation_results.tsv'),
                        str(out/'fdr_validation.tsv')],check=True)
        significant=[]
        for r in all_rows:
            if r['q_three_annotations_5166'] is not None and r['q_three_annotations_5166']<=.05:
                significant.append({k:r.get(k) for k in ['panel','trait','cell','annotation','Enrichment','Enrichment_std_error','Enrichment_p','q_three_annotations_5166','q_FP10_only_1722','q_FP10_NDR_3444','q_within_trait_63','qc_flags']})
        if significant:write(out/'significant_three_annotations.tsv',significant)
        receipt.update(total_comparison_rows=5166,primary_BH_tests=5166,
                       globally_positive_unflagged=dict(Counter(r['annotation'] for r in significant if not r['qc_flags'] and r['Enrichment'] is not None and r['Enrichment']>1)),
                       negative_estimate_significant=sum(r['Enrichment'] is not None and r['Enrichment']<0 for r in significant),
                       previous_result_fields_preserved=True)
    (out/'summary.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)
    if missing:raise SystemExit(1)


if __name__=='__main__':main(Path(sys.argv[1]))
