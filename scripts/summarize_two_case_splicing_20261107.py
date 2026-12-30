"""Create a bounded, additive report from completed splice/transcript audits."""
import hashlib
import json
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/foodie_matplotlib_config')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / 'reports/two_case_splicing_20261107'
OUT = RUN / 'review_v3'
OUT.mkdir(exist_ok=False)
AN = RUN / 'analysis'
e = pd.read_csv(AN / 'expression.tsv.gz', sep='\t')
j = pd.read_csv(AN / 'junctions_common_basis.tsv.gz', sep='\t')
s = pd.read_csv(AN / 'sites.tsv.gz', sep='\t')
t = pd.read_csv(AN / 'transcripts.tsv.gz', sep='\t')
poly = 'EFO:0002067 polyA plus RNA-seq'
records = []
configs = [('rs144204502', 'TK1', 'ENST00000301634.12', 78186818, 78186928, 78187147),
           ('rs187500777', 'HK1', 'ENST00000298649.8', 69316014, 69343826, 69316013)]
for rs, gene, tx, lo, hi, site in configs:
    selections = [
        ('TSS CAGE', e[e.rsid.eq(rs) & e.endpoint.eq(tx) & e['head'].eq('CAGE')]),
        ('First-exon RNA', e[e.rsid.eq(rs) & e.endpoint.eq(tx) & e.endpoint_type.eq('first_exon') & e.track.eq(poly)]),
        ('First junction', j[j.rsid.eq(rs) & j.gene.eq(gene) & j.start0.eq(lo) & j.end0.eq(hi) & j.track.eq('junction_' + poly)]),
        ('Gene exon-union RNA', e[e.rsid.eq(rs) & e.gene.eq(gene) & e.endpoint_type.eq('v46_exon_union') & e.track.eq(poly)]),
    ]
    for label, q in selections:
        assert len(q) == 3 and set(q['shift']) == {-128, 0, 128}, (rs, label)
        for row in q.to_dict('records'):
            records.append(dict(rsid=rs, gene=gene, transcript=tx, endpoint=label,
                                shift=row['shift'], REF=row['REF'], ALT=row['ALT'],
                                ratio_ALT_REF=row['ratio_ALT_REF'], track=row['track']))
source = pd.DataFrame(records)
source.to_csv(OUT / 'figure_source_data.tsv', sep='\t', index=False)
summary = source.groupby(['rsid', 'gene', 'endpoint'], sort=False).agg(
    ratio_min=('ratio_ALT_REF', 'min'), ratio_max=('ratio_ALT_REF', 'max'),
    ratio_median=('ratio_ALT_REF', 'median')).reset_index()
summary.to_csv(OUT / 'key_findings.tsv', sep='\t', index=False)
selected_sites = s[((s.gene.eq('TK1') & s.position0.eq(78187147)) |
                    (s.gene.eq('HK1') & s.position0.eq(69316013)))]
selected_sites.to_csv(OUT / 'key_sites.tsv', sep='\t', index=False)
chosen_tx = ['ENST00000301634.12', 'ENST00000588734.5', 'ENST00000298649.8', 'ENST00000359426.7']
t[t.transcript_id.isin(chosen_tx)].to_csv(OUT / 'key_transcripts.tsv', sep='\t', index=False)

fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.0), gridspec_kw={'width_ratios': [1.5, 1]})
colors = ['#25659d', '#c76b29']
for i, (rs, gene, tx, lo, hi, site) in enumerate(configs):
    ax = axes[i, 0]
    q = summary[summary.rsid.eq(rs)]
    for y, row in enumerate(q.to_dict('records')):
        x = np.log2(row['ratio_median'])
        xmin, xmax = np.log2(row['ratio_min']), np.log2(row['ratio_max'])
        ax.errorbar(x, y, xerr=[[x-xmin], [xmax-x]], fmt='o', color=colors[i], capsize=4, ms=7)
        ax.text(0.22, y, f"{row['ratio_min']:.3f}–{row['ratio_max']:.3f}", va='center', fontsize=9)
    ax.set_yticks(range(len(q)), q.endpoint)
    ax.invert_yaxis()
    ax.set_xlim(-6.1, 1.8)
    ax.set_xticks([-6, -4, -2, 0])
    ax.axvline(0, color='#888888', ls='--', lw=1)
    ax.set_xlabel('Predicted signal log2(ALT / REF)')
    ax.set_title(f'{rs} · {gene}', loc='left', fontweight='bold')
    ax.text(.98, 1.02, 'ALT / REF range', transform=ax.transAxes, ha='right', fontsize=9)
    ax.grid(axis='x', alpha=.15)
    ax = axes[i, 1]
    z = selected_sites[selected_sites.rsid.eq(rs) & selected_sites['head'].eq('SPLICE_SITE_USAGE') & selected_sites.track.eq('usage_' + poly)]
    for _, row in z.iterrows():
        ax.plot([0, 1], [row.REF*100, row.ALT*100], '-o', color=colors[i], alpha=.65, ms=5)
    ax.set_xticks([0, 1], ['REF', 'ALT'])
    ax.set_xlim(-.3, 1.3)
    ax.set_ylabel('Predicted donor-site usage (%)')
    ax.set_title('Nearby unannotated donor' if i == 0 else 'Alternative first-exon donor', loc='left', fontsize=11)
    delta = z.delta_percentage_points
    ax.text(.03, .03, f'ALT − REF: {delta.min():.3f} to {delta.max():.3f} pp', transform=ax.transAxes, fontsize=10)
    ax.set_ylim(0, .21 if i == 0 else 25)
    ax.grid(axis='y', alpha=.15)
for ax in axes.flat:
    ax.spines[['top', 'right']].set_visible(False)
fig.suptitle('K562 splice signals in transcript and promoter context', fontsize=16, y=.98)
fig.text(.02, .02, 'AlphaGenome ALL_FOLDS API · 1 Mb context, shifts −128 / 0 / +128 bp · RNA and junction: poly(A)+ track\nRanges show input-shift sensitivity, not confidence intervals. All effect estimates are predictions. Right panels use different y-scales.', fontsize=10)
fig.tight_layout(rect=(0, .08, 1, .95), h_pad=2)
for ext in ['png', 'pdf', 'svg']:
    fig.savefig(OUT / f'splicing_context.{ext}', dpi=180)
plt.close(fig)

# Verify real task receipts, array contents, unique event keys, and frozen evidence hashes.
manifest = json.loads((RUN / 'predictions_api_v2/manifest.json').read_text())
checked_arrays = 0
checksums = {}
for case in manifest['cases']:
    for shift in manifest['shifts']:
        folder = RUN / 'predictions_api_v2' / f"{case['rsid']}_{shift:+d}"
        receipt = json.loads((folder / 'receipt.json').read_text())
        assert receipt['status'] == 'complete' and len(receipt['outputs']) == 10
        for output in receipt['outputs']:
            f = folder / f"{output['background']}_{output['head']}.npz"
            a = np.load(f)
            assert list(a['values'].shape) == output['shape']
            assert np.isfinite(a['values']).all() and (a['values'] >= 0).all()
            if output['head'] in ['SPLICE_SITES', 'SPLICE_SITE_USAGE']:
                assert (a['values'] <= 1).all()
            checksums[str(f.relative_to(RUN))] = hashlib.sha256(f.read_bytes()).hexdigest()
            checked_arrays += 1
assert not j.duplicated(['rsid', 'gene', 'shift', 'track', 'start0', 'end0', 'strand']).any()
old = json.loads((ROOT / 'reports/three_case_evidence_figures_20261106/v2/VALIDATION.json').read_text())
for path, expected in old['source_sha256'].items():
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == expected, path
validation = dict(status='passed', complete_tasks=6, checked_prediction_arrays=checked_arrays,
                  duplicate_junction_keys=0, historical_source_hashes_unchanged=len(old['source_sha256']),
                  historical_QC_modified=False, new_effects='predicted, not experimental or independent model evidence',
                  local_pytorch_job='redacted; last checked PENDING; not included in conclusions',
                  unchecked_controls=['API identical-allele repeat', 'reverse-complement inference'],
                  probability_finite_and_range_checks=True, source_sha256=checksums)
(OUT / 'VALIDATION.json').write_text(json.dumps(validation, indent=2) + '\n')
print(summary.to_string(index=False))
print(json.dumps({k: v for k, v in validation.items() if k != 'source_sha256'}))
