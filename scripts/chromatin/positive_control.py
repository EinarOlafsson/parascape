"""Positive control: is promoter signal biological, not noise?

For every sample column of promoter_log2cpm.tsv:
  * Spearman rho between promoter log2(CPM+1) and tachyzoite RNA (nodes.parquet `expr_tachy`,
    log2 of mean FPKM + 1, GSE108740);
  * null 1, label shuffle: rho after permuting expression across genes (1000 permutations);
  * null 2, shuffled windows: the same reads counted in windows of the same width placed at random on
    the same contig (shuffled_window_log2cpm.tsv), correlated with the same expression;
  * gene groups: cytosolic ribosomal proteins (highly expressed housekeeping) against genes silent in
    tachyzoites (FPKM < 1) and the stage-specific subset of those (silent in tachyzoites, cyst
    log2 FPKM > 5): median signal and fraction with a promoter peak, Mann-Whitney U.

Writes positive_control.tsv and positive_control.json into the study scratch folder.
Usage: python positive_control.py STUDY_SCRATCH_DIR [NODES_PARQUET]
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy import stats

sd = pathlib.Path(sys.argv[1])
nodes = sys.argv[2] if len(sys.argv) > 2 else '/media/carruthers/mnt2/parascape/wt-ui/parascape/data/nodes.parquet'
N_PERM = 1000

n = pd.read_parquet(nodes, columns=['gene_id', 'product', 'expr_tachy', 'expr_cyst']).set_index('gene_id')
sig = pd.read_csv(sd / 'promoter_log2cpm.tsv', sep='\t', index_col=0)
shuf = pd.read_csv(sd / 'shuffled_window_log2cpm.tsv', sep='\t', index_col=0)
peak = pd.read_csv(sd / 'promoter_peak.tsv', sep='\t', index_col=0) if (sd / 'promoter_peak.tsv').exists() else None
genes = sig.index.intersection(n.index[n.expr_tachy.notna()])
e = n.loc[genes, 'expr_tachy'].to_numpy()

prod = n['product'].fillna('')
rp = prod.str.contains(r'\bribosomal protein\b', case=False) & ~prod.str.contains('mitochondri|apicoplast|kinase|methyl|biogenesis|assembly', case=False)
groups = {
    'ribosomal_protein': genes[rp.loc[genes].to_numpy()],
    'silent_tachy_fpkm_lt1': genes[(n.loc[genes, 'expr_tachy'] < 1).to_numpy()],
    'silent_tachy_cyst_specific': genes[((n.loc[genes, 'expr_tachy'] < 1) & (n.loc[genes, 'expr_cyst'] > 5)).to_numpy()],
    'all_genes': genes,
}

rng = np.random.default_rng(1)
rows = []
for col in sig.columns:
    x = sig.loc[genes, col].to_numpy()
    rho = stats.spearmanr(x, e).statistic
    rx = stats.rankdata(x); re_ = stats.rankdata(e)
    null = np.array([np.corrcoef(rx, rng.permutation(re_))[0, 1] for _ in range(N_PERM)])
    rho_shuf = stats.spearmanr(shuf.loc[genes, col].to_numpy(), e).statistic
    r = {'sample': col, 'n_genes': len(genes), 'spearman_rho': round(rho, 4),
         'label_shuffle_mean': round(null.mean(), 4), 'label_shuffle_sd': round(null.std(), 4),
         'label_shuffle_max_abs': round(np.abs(null).max(), 4),
         'label_shuffle_empirical_p': (1 + (np.abs(null) >= abs(rho)).sum()) / (N_PERM + 1),
         'z_vs_label_shuffle': round((rho - null.mean()) / null.std(), 1),
         'shuffled_window_rho': round(rho_shuf, 4)}
    for g, ids in groups.items():
        r[f'{g}_n'] = len(ids)
        r[f'{g}_median_log2cpm'] = round(float(sig.loc[ids, col].median()), 3)
        if peak is not None and col in peak:
            r[f'{g}_frac_peak'] = round(float(peak.loc[ids, col].mean()), 3)
    a, b = sig.loc[groups['ribosomal_protein'], col], sig.loc[groups['silent_tachy_fpkm_lt1'], col]
    r['rp_vs_silent_mwu_p'] = float(stats.mannwhitneyu(a, b, alternative='greater').pvalue)
    a2 = sig.loc[groups['silent_tachy_cyst_specific'], col]
    r['rp_vs_cyst_specific_mwu_p'] = float(stats.mannwhitneyu(a, a2, alternative='greater').pvalue) if len(a2) else None
    rows.append(r)

t = pd.DataFrame(rows)
t.to_csv(sd / 'positive_control.tsv', sep='\t', index=False)
json.dump({'expression': 'nodes.parquet expr_tachy (log2 mean FPKM+1, GSE108740 tachyzoites)',
           'n_perm': N_PERM, 'rows': rows}, open(sd / 'positive_control.json', 'w'), indent=1)
with pd.option_context('display.width', 250, 'display.max_columns', 40):
    print(t[['sample', 'spearman_rho', 'label_shuffle_mean', 'label_shuffle_sd', 'label_shuffle_max_abs',
             'shuffled_window_rho', 'ribosomal_protein_median_log2cpm', 'silent_tachy_fpkm_lt1_median_log2cpm',
             'silent_tachy_cyst_specific_median_log2cpm'] + [c for c in t if c.endswith('frac_peak')] +
            ['rp_vs_silent_mwu_p']].to_string(index=False))
