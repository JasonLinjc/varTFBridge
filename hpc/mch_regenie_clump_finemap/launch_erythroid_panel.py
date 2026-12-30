#!/usr/bin/env python3
"""Freeze trait-specific copies of the tested clumping workflow and submit them."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

GWFM = Path('/__vartfbridge__/work/erythroid14_regenie_gwfm_hg38_20260915')
MCH = Path('/__vartfbridge__/work/mch_regenie_clump_susie_finemap_hg38_20260918')
EXPECTED = {'HC','HP','RBC','MCHC','MCV','RBCDW','MSCV','MRV','IRF','RC','RP','HLDRC','HLSRP'}


def render(name, content, trait, source_hash):
    # Module filenames stay fixed; only uppercase trait labels change.
    text = content.replace('MCH', trait)
    if name == 'prepare_mch.py':
        replacements = {
            'PILOT': f"PILOT = Path({str(GWFM/'traits'/trait)!r})",
            'SOURCE': f"SOURCE = Path({str(GWFM/'source'/f'{trait}.site_all_site_all_var_result.2025-08-06.txt')!r})",
            'SOURCE_SHA': f"SOURCE_SHA = {source_hash!r}",
        }
        for key, replacement in replacements.items():
            text, count = re.subn(r'^'+key+r' = .*$', replacement, text, flags=re.M)
            if count != 1:
                raise ValueError(f'Expected one assignment: {key}')
    if name == 'submit_mch.py':
        text = text.replace("'--cpus-per-task=8','--mem=96G'", "'--cpus-per-task=16','--mem=128G'")
        text = text.replace("'--cpus-per-task=16','--mem=384G'", "'--cpus-per-task=32','--mem=384G'")
        text = text.replace("'--partition=cpu1,cpu2','--cpus-per-task=16'", "'--partition=cpu1,cpu2,sugon','--cpus-per-task=16'")
        text = text.replace("limit=8 if label=='standard' else 2", "limit=2 if label=='standard' else 1")
        text = text.replace('--array=1-22%4', '--array=1-22%2')
    if name == 'launch_clump.py':
        text = text.replace('import argparse', 'import argparse\nimport os')
        text = text.replace('    result = subprocess.check_output(',
            "    if name == 'select' and os.environ.get('PANEL_SOURCE_DEPENDENCY'):\n"
            "        args = [*args, '--dependency=afterok:'+os.environ['PANEL_SOURCE_DEPENDENCY']]\n"
            '    result = subprocess.check_output(')
        text = text.replace('mchclump_{name}', 'eryclump_'+trait+'_{name}')
    return text


def main(panel, manifest):
    with manifest.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if len(rows) != 13 or {r['trait'] for r in rows} != EXPECTED:
        raise ValueError('Expected exactly the 13 new traits; MCH reused')
    if (panel/'submission.json').exists():
        raise FileExistsError('Do not duplicate panel submission')
    templates = {p.name:p.read_text() for p in (MCH/'workflow').iterdir()
                 if p.is_file() and p.suffix in ['.py','.sh','.R']}
    (panel/'traits').mkdir()
    (panel/'traits/MCH').symlink_to(MCH)
    state = dict(reused_mch=str(MCH), traits={}, status='PREPARING',
        standard_cpus=16, large_cpus=32, max_standard_per_trait=2, max_large_per_trait=1,
        new_trait_fit_cpu_ceiling=832,
        source='REGENIE 2025-08-06', ld='native hg38 UKB25K EUR, 24986 individuals',
        policy='GWAS-only clumping; same MCH settings; no blanket MAF/INFO/MHC filter; >50000 variants deferred, not truncated')
    def save():
        (panel/'submission.json').write_text(json.dumps(state, indent=2)+'\n')
    save()
    # Prepare and syntax-check every workflow before submitting any job.
    for row in rows:
        trait = row['trait']
        source = GWFM/'source'/row['source']
        if source.stat().st_size != int(row['bytes']):
            raise ValueError(f'Source size mismatch: {trait}')
        workflow = panel/'traits'/trait/'workflow'
        workflow.mkdir(parents=True)
        for name, content in templates.items():
            rendered = render(name, content, trait, row['sha256'])
            if name.endswith('.py'):
                compile(rendered, name, 'exec')
            (workflow/name).write_text(rendered)
        for name in ['stage.sh','stage_clump.sh','locus.sh']:
            subprocess.run(['bash','-n',str(workflow/name)], check=True)
        if 'MCH_hg38' in (workflow/'collect_mch.py').read_text():
            raise ValueError('Collector refers to the wrong trait')
    state['status'] = 'SUBMITTING'
    save()
    for index, row in enumerate(rows):
        trait = row['trait']
        root = panel/'traits'/trait
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
        # At most three full-source verification/split jobs at once.
        if index >= 3:
            env['PANEL_SOURCE_DEPENDENCY'] = state['traits'][rows[index-3]['trait']]['jobs']['select']
        result = subprocess.run([sys.executable, str(root/'workflow/launch_clump.py'),
            '--root', str(root)], env=env, text=True, capture_output=True)
        (root/'launch.stdout').write_text(result.stdout)
        (root/'launch.stderr').write_text(result.stderr)
        if result.returncode:
            state['status'] = 'SUBMISSION_INTERRUPTED_INSPECT_PER_TRAIT_METADATA'
            save()
            raise RuntimeError(f'{trait}: see launch logs; do not resubmit blindly')
        info = json.loads((root/'run_metadata/submission.json').read_text())
        state['traits'][trait] = info
        save()
        print(trait, info['jobs'], flush=True)
    state['status'] = 'SUBMITTED'
    save()


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--panel', type=Path, required=True)
    p.add_argument('--manifest', type=Path, required=True)
    a = p.parse_args()
    main(a.panel, a.manifest)
