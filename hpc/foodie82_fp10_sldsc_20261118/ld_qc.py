"""Validate all 21 exact-extension LD-score bundles before new-cell regressions."""
import json
import math
import sys
from pathlib import Path
from prepare import RUNS,load,ld_ready


def main(root):
    rows=load(root/'annotations.tsv');assert len(rows)==21
    baseline_stem='FOODIE260818EXT1020.K562.FOODIE.FP10.hg38'
    signed_baseline_columns=set()
    for r in rows:
        assert ld_ready(r['stem'],r['sha256']),r['cell']
        for chrom in range(1,23):
            prefix=RUNS/'split_annot'/r['stem']/(r['stem']+f'.{chrom}')
            for suffix in ['.l2.M','.l2.M_5_50']:
                values=[float(x) for x in Path(str(prefix)+suffix).read_text().split()]
                refprefix=RUNS/'split_annot'/baseline_stem/(baseline_stem+f'.{chrom}')
                reference=[float(x) for x in Path(str(refprefix)+suffix).read_text().split()]
                assert len(values)==len(reference)==98 and all(math.isfinite(x) for x in values),(r['cell'],chrom,suffix)
                # baselineLD contains signed continuous, MAF-adjusted annotations.
                # Compare those columns to the frozen compatible reference.
                assert all(math.isclose(a,b,rel_tol=1e-12,abs_tol=1e-8) for a,b in zip(values[:-1],reference[:-1])),(r['cell'],chrom,suffix,'baseline_mismatch')
                assert 0<=values[-1]<=values[0],(r['cell'],chrom,suffix,'footprint_count_out_of_range')
                signed_baseline_columns.update(i for i,x in enumerate(values[:-1]) if x<0)
    result=dict(cells_validated=21,chromosomes_per_cell=22,LD_bundles_validated=462,
                chromosome_reference='native hg38 1000G EUR used by previous S-LDSC',
                extension_each_side_bp=10,checks='staged BED SHA256, 98 annotation columns, completed log, reference path, 1 cM window, finite M values, exact-compatible 97 baseline values, nonnegative footprint counts',
                signed_baseline_columns_observed=sorted(signed_baseline_columns),
                qc_revision='v2: signed continuous baseline annotations permitted only when matching the frozen compatible baseline; original preflight rule preserved')
    (root/'ld_qc.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
