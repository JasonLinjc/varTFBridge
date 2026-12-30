#!/usr/bin/env python3
"""Audit all 210 variants against current OT, preserving paginated raw responses."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import fcntl
import json
from pathlib import Path
import re
import sys
import time

import pandas as pd

BASE = Path('/__vartfbridge__/work/varTFBridge')
ROOT = BASE/'cs210_opentargets_20261105'
sys.path.insert(0, str(ROOT/'skill/skills/opentargets-skill/scripts'))
from opentargets_graphql import execute

Q_META = '''query { meta { name dataVersion { year month iteration }
 apiVersion { x y z suffix } dataPrefix } }'''
Q_VARIANT = '''query($id:String!,$page:Int!){variant(variantId:$id){
 id rsIds chromosome position referenceAllele alternateAllele mostSevereConsequence{id label}
 credibleSets(studyTypes:[gwas],page:{index:$page,size:50}){count rows{
 studyLocusId finemappingMethod qualityControls
 study{id traitFromSource traitFromSourceMappedIds publicationFirstAuthor pubmedId
 publicationTitle cohorts nSamples qualityControls analysisFlags hasSumstats}
 locus(variantIds:[$id],page:{index:0,size:2}){count rows{variant{id} posteriorProbability}}
 l2GPredictions(page:{index:0,size:5}){count rows{score target{id approvedSymbol}}}
 }}}}'''
Q_L2G = '''query($id:String!,$page:Int!){credibleSet(studyLocusId:$id){studyLocusId
 l2GPredictions(page:{index:$page,size:50}){count rows{score target{id approvedSymbol}}}}}'''
Q_COLOC = '''query($id:String!,$page:Int!){credibleSet(studyLocusId:$id){studyLocusId
 colocalisation(studyTypes:[eqtl,sqtl,sceqtl,scsqtl],page:{index:$page,size:50}){
 count rows{colocalisationMethod h4 h3 clpp numberColocalisingVariants
 otherStudyLocus{studyLocusId qtlGeneId qualityControls
 study{id studyType qualityControls target{id approvedSymbol} biosample{biosampleName}}}}}}}'''


def save(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x') as handle:
        json.dump(obj, handle, indent=2, allow_nan=False)
        handle.write('\n')


def call(label, query, variables=None):
    lock = ROOT/'locks'/f'{label}.lock'
    lock.parent.mkdir(parents=True, exist_ok=True)
    with lock.open('a') as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        return call_locked(label, query, variables)


def call_locked(label, query, variables=None):
    for attempt in range(3):
        raw = ROOT/'raw'/f'{label}.attempt{attempt}.json'
        receipt = raw.with_suffix('.receipt.json')
        if receipt.exists():
            result = json.loads(receipt.read_text())
        else:
            if raw.exists():
                continue  # Interrupted response preserved; retry in a new slot.
            result = execute(dict(query=query, variables=variables or {}, max_items=4,
                                  max_depth=5, timeout_sec=45, save_raw=True,
                                  raw_output_path=str(raw)))
            save(receipt, result)
        if result.get('ok'):
            return json.loads(raw.read_text())['data']
        time.sleep(1 + attempt)
    raise RuntimeError(f'Query failed after preserved attempts: {label}')


def classify_trait(text):
    """Conservative label match; transformed/stratified variants remain flagged."""
    t = (text or '').lower().replace('haem', 'hem')
    patterns = [
        ('MCHC', r'mean (corpuscular|cell) hemoglobin concentration'),
        ('MCH', r'mean (corpuscular|cell) hemoglobin(?! concentration)'),
        ('MCV', r'mean (corpuscular|cell) volume'),
        ('RBCDW', r'(red (blood )?cell|erythrocyte).*(distribution|diameter) width'),
        ('MSCV', r'mean (sphered cell|spheric corpuscular) volume'),
        ('MRV', r'mean reticulocyte volume'),
        ('IRF', r'immature reticulocyte fraction|immature fraction of reticulocytes'),
        ('HLDRC', r'high light scatter reticulocyte count'),
        ('HLSRP', r'high light scatter reticulocyte (percentage|fraction)'),
        ('RC', r'^reticulocyte count'),
        ('RP', r'^reticulocyte (percentage|fraction of red cells)'),
        ('RBC', r'^(red blood cell(?: \(erythrocyte\)| erythrocyte)?|erythrocyte) count'),
        ('HC', r'^hemoglobin(?:$| (?:concentration|level|measurement|\())'),
        ('HP', r'^hematocrit'),
    ]
    hits = [trait for trait, pattern in patterns if re.search(pattern, t)]
    # Do not claim the project's historical HC/HP abbreviation mapping confirmed.
    provisional = any(x in ('HC', 'HP') for x in hits)
    transformed = bool(re.search(r'inv.norm|inverse|adjusted|\b(?:female|male|women|men)\b', t))
    related = bool(hits) or bool(re.search(r'erythro|red blood|red cell|reticul|hemoglobin|hematocrit|anemia', t))
    return hits, provisional, transformed, related


def fetch_variant(row):
    rs, key = row['rsid'], row['variant_key']
    vid = key.replace(':', '_').replace('>', '_')
    dest = ROOT/'variants'/f'{rs}.json'
    if dest.exists():
        return json.loads(dest.read_text())
    rows, seen, page, expected = [], set(), 0, None
    while True:
        obj = call(f'variant_{rs}_p{page}', Q_VARIANT, dict(id=vid, page=page))['variant']
        if obj is None:
            assert page == 0
            result = dict(rsid=rs, variant_key=key, variant_id=vid, status='not_found_exact_hg38_alleles', rows=[])
            save(dest, result)
            return result
        assert obj['id'] == vid
        assert obj['chromosome']+'_'+str(obj['position'])+'_'+obj['referenceAllele']+'_'+obj['alternateAllele'] == vid
        group = obj['credibleSets']
        if expected is None:
            expected = group['count']
        assert expected == group['count']
        for r in group['rows']:
            assert r['studyLocusId'] not in seen
            seen.add(r['studyLocusId'])
            locus = r['locus']
            assert locus['count'] == len(locus['rows']) == 1
            assert locus['rows'][0]['variant']['id'] == vid
            pip = locus['rows'][0]['posteriorProbability']
            assert pip is None or 0 <= pip <= 1
            matches, provisional, transformed, related = classify_trait(r['study']['traitFromSource'])
            r.update(OT_PIP=pip, trait_matches=matches, trait_mapping_provisional=provisional,
                     transformed_or_stratified=transformed, erythroid_related=related)
            rows.append(r)
        if len(rows) == expected:
            break
        assert group['rows'] and len(rows) < expected
        page += 1
    result = dict(rsid=rs, variant_key=key, variant_id=vid,
                  status='found_with_GWAS_memberships' if rows else 'found_no_GWAS_memberships',
                  rsid_confirmed=rs in obj['rsIds'], returned_rsids=obj['rsIds'],
                  consequence=obj['mostSevereConsequence'], count=expected, pages=page+1, rows=rows)
    save(dest, result)
    return result


def fetch_signal(sid):
    dest = ROOT/'signals'/f'{sid}.json'
    if dest.exists():
        return json.loads(dest.read_text())
    result = dict(studyLocusId=sid)
    for kind, query, field in [('l2g', Q_L2G, 'l2GPredictions'), ('coloc', Q_COLOC, 'colocalisation')]:
        rows, page, expected = [], 0, None
        while True:
            seed = ROOT/'signal_seeds'/f'{sid}.json'
            cached_page = ROOT/'signal_pages'/f'{sid}_{kind}_p{page}.json'
            if page == 0 and seed.exists():
                obj = json.loads(seed.read_text())
            elif cached_page.exists():
                obj = json.loads(cached_page.read_text())
            else:
                obj = call(f'signal_{sid}_{kind}_p{page}', query, dict(id=sid, page=page))['credibleSet']
            assert obj and obj['studyLocusId'] == sid
            group = obj[field]
            if expected is None:
                expected = group['count']
            assert expected == group['count']
            rows.extend(group['rows'])
            if len(rows) == expected:
                break
            assert group['rows'] and len(rows) < expected
            page += 1
        if kind == 'l2g':
            assert len({r['target']['id'] for r in rows}) == len(rows)
        result[kind] = rows
        result[kind+'_count'] = expected
    save(dest, result)
    return result


def fetch_signal_batch(ids):
    pending = [sid for sid in ids if not (ROOT/'signals'/f'{sid}.json').exists()]
    unseeded = [sid for sid in pending if not (ROOT/'signal_seeds'/f'{sid}.json').exists()]
    if unseeded:
        declarations = ','.join(f'$v{i}:String!' for i in range(len(unseeded)))
        variables = {f'v{i}': sid for i, sid in enumerate(unseeded)}
        fields = []
        for i in range(len(unseeded)):
            fields.append('s'+str(i)+':credibleSet(studyLocusId:$v'+str(i)+'''){
              studyLocusId
              l2GPredictions(page:{index:0,size:50}){count rows{score target{id approvedSymbol}}}
              colocalisation(studyTypes:[eqtl,sqtl,sceqtl,scsqtl],page:{index:0,size:50}){
                count rows{colocalisationMethod h4 h3 clpp numberColocalisingVariants
                otherStudyLocus{studyLocusId qtlGeneId qualityControls study{id studyType
                qualityControls target{id approvedSymbol} biosample{biosampleName}}}}}
              }''')
        query = 'query('+declarations+'){'+''.join(fields)+'}'
        label = 'signal_batch_'+hashlib.sha256('|'.join(unseeded).encode()).hexdigest()[:20]
        response = call(label, query, variables)
        for i, sid in enumerate(unseeded):
            obj = response['s'+str(i)]
            assert obj and obj['studyLocusId'] == sid
            save(ROOT/'signal_seeds'/f'{sid}.json', obj)
    page_tasks = []
    for sid in pending:
        seed = json.loads((ROOT/'signal_seeds'/f'{sid}.json').read_text())
        for kind, field in [('l2g', 'l2GPredictions'), ('coloc', 'colocalisation')]:
            for page in range(1, (seed[field]['count']+49)//50):
                path = ROOT/'signal_pages'/f'{sid}_{kind}_p{page}.json'
                if not path.exists():
                    page_tasks.append((sid, kind, field, page))
    for offset in range(0, len(page_tasks), 10):
        group = page_tasks[offset:offset+10]
        variables, fields = {}, []
        declarations = ','.join(f'$v{i}:String!' for i in range(len(group)))
        for i, (sid, kind, field, page) in enumerate(group):
            variables[f'v{i}'] = sid
            if kind == 'l2g':
                selection = 'l2GPredictions(page:{index:'+str(page)+',size:50}){count rows{score target{id approvedSymbol}}}'
            else:
                selection = 'colocalisation(studyTypes:[eqtl,sqtl,sceqtl,scsqtl],page:{index:'+str(page)+''',size:50}){
                 count rows{colocalisationMethod h4 h3 clpp numberColocalisingVariants
                 otherStudyLocus{studyLocusId qtlGeneId qualityControls study{id studyType
                 qualityControls target{id approvedSymbol} biosample{biosampleName}}}}}'''
            fields.append('s'+str(i)+':credibleSet(studyLocusId:$v'+str(i)+'){studyLocusId '+selection+'}')
        label = 'signal_pages_batch_'+hashlib.sha256(json.dumps(group).encode()).hexdigest()[:20]
        response = call(label, 'query('+declarations+'){'+''.join(fields)+'}', variables)
        for i, (sid, kind, field, page) in enumerate(group):
            obj = response['s'+str(i)]
            assert obj and obj['studyLocusId'] == sid
            save(ROOT/'signal_pages'/f'{sid}_{kind}_p{page}.json', obj)
    for sid in pending:
        fetch_signal(sid)
    return len(ids)


def main(stage, workers):
    source = BASE/'cs210_perturbseq_joint_20261105/reports/all210_review.tsv'
    rows = pd.read_csv(source, sep='\t').to_dict('records')
    assert len(rows) == 210 and len({r['rsid'] for r in rows}) == 210
    if stage == 'smoke':
        meta = call('metadata_start', Q_META)
        print(meta, flush=True)
        result = fetch_variant(next(r for r in rows if r['rsid'] == 'rs187500777'))
        print(result['rsid'], result['status'], len(result['rows']), flush=True)
        related = [r for r in result['rows'] if r['erythroid_related']]
        if related:
            s = fetch_signal(related[0]['studyLocusId'])
            print('signal', s['studyLocusId'], s['l2g_count'], s['coloc_count'], flush=True)
        return
    errors = []
    if stage == 'variants':
        call('metadata_start', Q_META)
        work = rows
        function = fetch_variant
    else:
        files = list((ROOT/'variants').glob('*.json'))
        assert len(files) == 210
        work = sorted({r['studyLocusId'] for f in files for r in json.loads(f.read_text())['rows'] if classify_trait(r['study']['traitFromSource'])[3]})
        if stage == 'signals_batch':
            work = [work[i:i+10] for i in range(0, len(work), 10)]
            function = fetch_signal_batch
        else:
            function = fetch_signal
    print('START', stage, len(work), flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(function, item): item for item in work}
        for index, future in enumerate(as_completed(futures), 1):
            try:
                future.result()
            except Exception as exc:
                errors.append(dict(item=futures[future], error=str(exc)))
                print('ERROR', str(exc), flush=True)
            if index % 10 == 0 or index == len(work):
                print('PROGRESS', stage, index, len(work), 'errors', len(errors), flush=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    save(ROOT/'receipts'/f'{stage}_{stamp}.json', dict(stage=stage, expected=len(work), failures=errors,
         source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), query_count_note='Paginated; same-run successful responses cached. Historical responses not substituted.'))
    if errors:
        raise SystemExit('Incomplete lookups retained as errors, not absent evidence.')
    if stage in ('signals', 'signals_batch'):
        start = call('metadata_start', Q_META)
        end = call('metadata_end', Q_META)
        assert start == end, 'Data release changed during query run'
    print('COMPLETE', stage, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['smoke', 'variants', 'signals', 'signals_batch'])
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    main(args.stage, args.workers)
