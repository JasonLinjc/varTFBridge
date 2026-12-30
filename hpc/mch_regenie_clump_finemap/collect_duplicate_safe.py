#!/usr/bin/env python3
"""Collect one trait with conservative, explicitly audited duplicate-key handling."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys


def add_record(records, ambiguous, audit, key, record):
    """Never choose between conflicting rows or distinct source IDs."""
    if key in ambiguous:
        audit.append((key, *record, 'ambiguous_excluded'))
    elif key not in records:
        records[key] = record
    elif records[key] == record:
        audit.append((key, *record, 'identical_join_record_collapsed'))
    else:
        audit.append((key, *records.pop(key), 'ambiguous_excluded'))
        audit.append((key, *record, 'ambiguous_excluded'))
        ambiguous.add(key)


def patched_source(source):
    old = """            if item.key in gctb:
                raise ValueError('Duplicate canonical GCTB output key')
            gctb[item.key]=(item.Name,item.PIP,item.GelmanRubin_R)"""
    new = """            add_record(gctb, ambiguous, duplicate_audit, item.key,
                       (item.Name,item.PIP,item.GelmanRubin_R))"""
    if source.count(old) != 1:
        raise ValueError('Unexpected collector version')
    source = source.replace(old, new)
    source = source.replace('    gctb = {}', '    gctb = {}\n    ambiguous = set()\n    duplicate_audit = []')
    source = source.replace('    gsets=defaultdict(list)', """    pd.DataFrame(duplicate_audit, columns=['key','Name','PIP','GelmanRubin_R','resolution']).to_csv(
        root/'collected/gctb_duplicate_join_audit.tsv', sep='\\t', index=False)
    (root/'collected/gctb_duplicate_join_summary.json').write_text(json.dumps(dict(
        ambiguous_keys_excluded=len(ambiguous), audit_rows=len(duplicate_audit),
        policy='Collapse only identical Name/PIP/Rhat join records; distinct IDs or conflicting statistics are excluded from GCTB comparison, not from local fine-mapping. No PIP averaging or maximum selection.'), indent=2)+'\\n')
    gsets=defaultdict(list)""")
    source = source.replace("            data['gctb_name']=", "            data['gctb_join_ambiguous']=data.key.isin(ambiguous)\n            data['gctb_name']=")
    source = source.replace("            data['locus_qc_flags']=';'.join(flags)", """            if data.gctb_join_ambiguous.any(): flags.append('ambiguous_GCTB_keys_excluded_from_comparison')
            data['locus_qc_flags']=';'.join(flags)""")
    source = source.replace("root/'collected/", "root/'collected_duplicate_safe_20260924/")
    compile(source, 'duplicate_safe_collector', 'exec')
    return source


def main(root):
    sys.path.insert(0, str(root/'workflow'))
    target=root/'collected_duplicate_safe_20260924'
    target.mkdir(exist_ok=False)
    source=patched_source((root/'workflow/collect_mch.py').read_text())
    (target/'collector_used.py').write_text(source)
    namespace=dict(__name__='duplicate_safe_collector', add_record=add_record)
    exec(compile(source, str(target/'collector_used.py'), 'exec'), namespace)
    namespace['main'](root)
    print((target/'summary.json').read_text(),flush=True)
    print((target/'gctb_duplicate_join_summary.json').read_text(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
