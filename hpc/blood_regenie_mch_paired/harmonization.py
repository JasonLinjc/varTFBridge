"""Explicit hg38-forward to fixed hg19-LD allele coding; no strand guessing."""
from collections import defaultdict
import gzip

import numpy as np
import pandas as pd

COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def reverse_complement(allele):
    return allele.translate(COMPLEMENT)[::-1]


def load_chain(path):
    """Read zero-based aligned segments, including reverse query orientation."""
    result = defaultdict(list)
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == 'chain':
                _, score, tc, ts, strand, start, end, qc, qs, qstrand, qstart, qend, cid = fields
                t, q = int(start), int(qstart)
                active = tc.startswith('chr') and tc[3:].isdigit() and tc == qc
                if active and strand != '+':
                    raise ValueError('Unsupported target strand in chain')
            else:
                size = int(fields[0])
                if active:
                    result[int(tc[3:])].append((t, t+size, int(qs), q, qstrand))
                if len(fields) == 3:
                    t += size + int(fields[1])
                    q += size + int(fields[2])
    return result


def orient_reference(old, new, chain):
    """Require exactly one aligned segment reproducing the stored new position.

    Negative-strand indels require reference-aware reanchoring/normalization;
    they are explicitly unresolved here. Forward indels must fit in one aligned
    segment. Numerical LD and its allele labels remain untouched.
    """
    n = len(old)
    pos = old.PhysPos.to_numpy(dtype=np.int64)-1
    newpos = new.PhysPos.to_numpy(dtype=np.int64)-1
    chrom = old.Chrom.to_numpy(dtype=np.int64)
    span = np.maximum(old.A1.str.len(), old.A2.str.len()).to_numpy()
    matches = np.zeros(n, dtype=np.int32)
    direction = np.zeros(n, dtype=np.int8)
    safe_span = np.zeros(n, dtype=bool)
    for c in np.unique(chrom):
        rows = np.flatnonzero(chrom == c)
        positions = pos[rows]
        if np.any(np.diff(positions) < 0):
            raise ValueError('Reference must be position-sorted within chromosome')
        for start, end, qsize, qstart, strand in chain.get(int(c), []):
            left, right = np.searchsorted(positions, [start, end])
            hit = rows[left:right]
            if not len(hit):
                continue
            projected = qstart + pos[hit] - start
            if strand == '-':
                projected = qsize - 1 - projected
            hit = hit[(projected == newpos[hit]) & (newpos[hit] >= 0)]
            matches[hit] += 1
            direction[hit] = -1 if strand == '-' else 1
            safe_span[hit] = pos[hit]+span[hit] <= end
    snv = span == 1
    unique = matches == 1
    valid = unique & (snv | ((direction == 1) & safe_span))
    status = np.full(n, 'unresolved_chain', dtype=object)
    status[unique & ~snv & (direction == -1)] = 'reverse_indel_requires_normalization'
    status[unique & ~snv & (direction == 1) & ~safe_span] = 'indel_crosses_chain_gap'
    status[valid] = 'resolved'
    a1, a2 = old.A1.copy(), old.A2.copy()
    minus = pd.Series(valid & (direction == -1), index=old.index)
    a1.loc[minus] = a1.loc[minus].map(reverse_complement)
    a2.loc[minus] = a2.loc[minus].map(reverse_complement)
    return pd.DataFrame(dict(strand=direction, mapping_status=status,
                             hg38_A1=a1, hg38_A2=a2), index=old.index)


def recode_effect_alleles(frame, strand):
    """Complement labels only: beta/frequency remain attached to the same allele.

    GCTB will subsequently align these LD-coded labels to its reference A1.
    Negating beta here as well would cause a double flip.
    """
    frame = frame.copy()
    minus = strand.eq(-1)
    for col in ['ALLELE0', 'ALLELE1']:
        frame[col] = frame[col].str.upper()
        frame.loc[minus, col] = frame.loc[minus, col].map(reverse_complement)
    return frame
