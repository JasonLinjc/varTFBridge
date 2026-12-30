"""Use the audited MAC20/50 MCV GWAS input for the missing target Z only."""
import json
import numpy as np
import pandas as pd
from scipy.special import log_ndtr
from genomewide_background_common import BASE, ROOT, read, sha

run = BASE/'three_case_pwm_background_20261110'
target_key = '17:78187152:C>T'
branch_root = BASE/'rs144204502_mac_sensitivity_20261103/branches'
z_values = []
hashes = {}
for branch in ('mac20', 'mac50'):
    source = branch_root/branch/'input.z'
    hashes[branch] = sha(source)
    assert hashes[branch] == json.loads((source.parent/'INPUTS_READY.json').read_text())['files_sha256']['input.z']
    rows = pd.read_csv(source, sep=r'\s+')
    rows = rows.loc[rows.rsid.eq('rs144204502')]
    assert len(rows) == 1
    row = rows.iloc[0]
    assert (row.chromosome, row.position, row.allele1, row.allele2) == (17, 78187152, 'T', 'C')
    z_values.append(abs(row.beta/row.se))
assert z_values[0] == z_values[1]
freq = read(ROOT/'prepared/chr17/variants.tsv.gz', usecols=['variant_key','ld_a1_frequency_actual'])
freq = freq.set_index('variant_key').loc[target_key, 'ld_a1_frequency_actual']
controls = read(run/'results/eligible_controls.tsv.gz')
controls = controls.loc[controls.rsid_target.eq('rs144204502') & controls.pip.notna()].copy()


def strength(z):
    return np.log1p((-np.log(2)-log_ndtr(-z))/np.log(10))


maf = np.minimum(controls.ld_a1_frequency_actual, 1-controls.ld_a1_frequency_actual)
controls['maf_ok'] = (np.log10(maf)-np.log10(min(freq, 1-freq))).abs().le(.3)
controls['gwas_ok'] = (strength(controls.genetic_z)-strength(z_values[0])).abs().le(.5)
counts = []
for motif_id in ('MA0865.3','MA0471.3','MA1122.2'):
    d = controls.loc[controls.motif_id.eq(motif_id)]
    q = d.loc[d.maf_ok & d.gwas_ok]
    counts.append(dict(motif_id=motif_id, same_trait_measured=len(d), MAF_pass=int(d.maf_ok.sum()),
                       GWAS_pass=int(d.gwas_ok.sum()), matched_SNPs=len(q),
                       LD_r2_01=q['unit_r2_0.1'].nunique(), LD_r2_02=q['unit_r2_0.2'].nunique()))
out = run/'mcv_sensitivity'
out.mkdir(exist_ok=False)
pd.DataFrame(counts).to_csv(out/'counts.tsv', sep='\t', index=False)
(out/'VALIDATION.json').write_text(json.dumps(dict(target_key=target_key, abs_z=z_values[0],
    MAC_input_sha256=hashes, original_PIP_modified=False, only_target_Z_bridged=True), indent=2)+'\n')
print(pd.DataFrame(counts).to_string(index=False))
