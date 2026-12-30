#!/usr/bin/env python3
"""Exercise duplicate, REF-mismatch and indel handling against HPC hg38."""
import argparse
import json
import tempfile
from pathlib import Path

import pandas as pd

from prepare import normalize


def main(root):
    base = dict(chrom=17, pos=78187152, ref='C', alt='T', beta=.2,
                se=.1, n=100, maf=.2)
    rows = [base.copy(), base.copy(), dict(base, alt='G', beta=.3),
            dict(base, alt='G', beta=.4), dict(base, ref='A'),
            dict(base, alt='CC', beta=.5)]
    with tempfile.TemporaryDirectory(prefix='normalization_test_', dir=root) as d:
        d = Path(d)
        (d/'normalized').mkdir()
        result, qc = normalize(pd.DataFrame(rows), d, 'fixture')
        assert qc['reference_valid_rows'] == 5, qc
        assert qc['conflicting_duplicate_keys'] == 1, qc
        assert len(result) == 2, result
        assert result.key.eq('17:78187152:C>T').sum() == 1
        assert sorted(result.beta.tolist()) == [.2, .5]
        assert not result.key.duplicated().any()
        report = dict(status='passed', tests=[
            'identical duplicate collapsed', 'conflicting statistics excluded',
            'wrong REF excluded', 'indel retained and normalized',
            'effect sizes preserved'], counts=qc)
        (root/'qc/normalization_validation.json').write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(report))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
