#!/usr/bin/env python3
"""Read existing FINEMAP QC reasons for strictly matched background SNPs."""
import argparse
import json
from pathlib import Path

import pandas as pd

from assess_mch_cre_ld_feasibility import read, save, sha, write_json


def main(root):
    out = root/'source_qc_review'
    out.mkdir(exist_ok=False)
    detail = read(root/'results/fully_matched_status_detail.tsv.gz')
    requested = set(detail.loc[detail.method.eq('FINEMAP'), 'control'])
    annotation = Path('/__vartfbridge__/work/varTFBridge/foodie_genomewide_background_20261021/annotations/MCH/inputs.json')
    sources = json.loads(annotation.read_text())
    panel = next(Path(p) for p in sources if p.endswith('/MCH/finemap_gctb_all.tsv.gz'))
    qc_path = panel.parent/'locus_qc.tsv'
    cols = ['variant_key', 'rsid', 'locus_id', 'reference_status', 'finemap_pip',
            'normalized_duplicate_key', 'finemap_duplicate_key', 'low_ld_mac_lt20', 'oversized']
    parts = []
    for chunk in read(panel, usecols=cols, dtype=str, chunksize=150000):
        parts.append(chunk.loc[chunk.variant_key.isin(requested)])
    data = pd.concat(parts, ignore_index=True)
    qc = read(qc_path, dtype=str).set_index('locus_id')
    data['kmax10_saturation_screen'] = data.locus_id.map(qc.kmax10_saturation_screen)
    def reasons(r):
        failures = [c for c in ['normalized_duplicate_key', 'finemap_duplicate_key',
                               'low_ld_mac_lt20', 'oversized', 'kmax10_saturation_screen'] if r[c] == 'True']
        if r.reference_status != 'reference_validated_normalized': failures.append('reference_not_validated')
        return ';'.join(failures) or 'no_listed_failure'
    data['recorded_qc_reasons'] = data.apply(reasons, axis=1)
    save(data, out/'finemap_strict_control_qc.tsv')
    save(pd.DataFrame({'variant_key': sorted(requested-set(data.variant_key)),
                       'status': 'not_in_existing_finemap_panel'}), out/'finemap_unmatched_controls.tsv')
    assert sha(panel) == sources[str(panel)] and sha(qc_path) == sources[str(qc_path)]
    write_json(out/'COMPLETE.json', dict(source_panel_hash_verified=True,
        requested=len(requested), panel_matched=len(data),
        outputs={p.name: sha(p) for p in out.iterdir() if p.is_file()}))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    main(p.parse_args().root)
