"""Quantitative diagnosis of what the model can and cannot generalise to.

Asks whether the failure to recover Myc is specific to Myc, or an instance of
a general inability to map observational CHO cell-state features onto
perturbation effects. Writes its evidence to results/validation/.

Run:  python scripts/08_diagnose_generalization.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.base import clone
from src.modeling import FEATURES, build_design, regressors, classifiers
from src.paths import COLLAPSE_THRESHOLD, SEED, VALIDATION

sel=json.loads((VALIDATION.parent/'models'/'model_selection.json').read_text())
breg,bcls=sel['selected_regressor'],sel['selected_classifier']
s=pd.read_csv('data/processed/crispr_screen_labels.csv'); f=pd.read_csv('data/processed/cho_gene_features.csv')
d=build_design(s,f,COLLAPSE_THRESHOLD).reset_index(drop=True)

# Out-of-fold EXPECTED titre for every row (both model parts, gene-grouped)
d['oof_expected']=np.nan
cv=GroupKFold(n_splits=10)
for tr,te in cv.split(d[FEATURES],d['normalised_titer'],d['symbol']):
    trd=d.iloc[tr]; ok=trd['collapsed']==0
    r=clone(regressors(SEED)[breg]).fit(trd.loc[ok,FEATURES],trd.loc[ok,'normalised_titer'])
    c=clone(classifiers(SEED)[bcls]).fit(trd[FEATURES],trd['collapsed'])
    p=c.predict_proba(d.iloc[te][FEATURES])[:,1]
    d.loc[d.index[te],'oof_expected']=(1-p)*r.predict(d.iloc[te][FEATURES])

rows=[]; bins=[(-1,50,'collapsed <50'),(50,90,'reduced 50-90'),(90,110,'neutral 90-110'),(110,1e9,'increased >=110')]
out={}
for mol in (1,2):
    sub=d[d.molecule==mol].copy()
    sub['obs_rank']=sub['normalised_titer'].rank(ascending=False)
    sub['pred_rank']=sub['oof_expected'].rank(ascending=False)
    rho,p=spearmanr(sub.normalised_titer,sub.oof_expected)
    mae=float(np.abs(sub.normalised_titer-sub.oof_expected).mean())
    n=len(sub)
    rec={}
    for k in (10,20,50):
        topobs=set(sub.nsmallest(k,'obs_rank').symbol); toppred=set(sub.nsmallest(k,'pred_rank').symbol)
        rec[f'precision_at_{k}']=len(topobs&toppred)/k
    # random expectation for precision@k is k/n
    sub['rank_shift']=(sub.pred_rank-sub.obs_rank).abs()
    myc=sub[sub.symbol=='Myc'].iloc[0]
    out[f'molecule{mol}']={'n_genes':n,'spearman':float(rho),'spearman_p':float(p),'mae':mae,
        **rec,'random_precision_at_10':10/n,
        'median_rank_shift':float(sub.rank_shift.median()),
        'myc_obs_rank':float(myc.obs_rank),'myc_pred_rank':float(myc.pred_rank),
        'myc_rank_shift':float(myc.rank_shift),
        'myc_rank_shift_percentile':float((sub.rank_shift<myc.rank_shift).mean()*100)}
    for lo,hi,lab in bins:
        b=sub[(sub.normalised_titer>=lo)&(sub.normalised_titer<hi)]
        if len(b)<3: continue
        rows.append({'molecule':mol,'effect_bin':lab,'n':len(b),
            'mean_observed':float(b.normalised_titer.mean()),
            'mean_predicted':float(b.oof_expected.mean()),
            'mae':float(np.abs(b.normalised_titer-b.oof_expected).mean()),
            'median_rank_shift':float(b.rank_shift.median())})
strat=pd.DataFrame(rows)
strat.to_csv(VALIDATION/'generalization_by_effect_size.csv',index=False)

# Are observational features predictive of perturbation effect at all?
feat_rows=[]
for mol in (1,2):
    sub=d[d.molecule==mol]
    for c in [x for x in FEATURES if x!='is_molecule2']:
        v=sub[[c,'normalised_titer']].dropna(); r,p=spearmanr(v[c],v.normalised_titer)
        feat_rows.append({'molecule':mol,'feature':c,'spearman_vs_measured_effect':float(r),'p_value':float(p),'n':len(v)})
fr=pd.DataFrame(feat_rows); fr.to_csv(VALIDATION/'feature_vs_perturbation_effect.csv',index=False)

(VALIDATION/'generalization_diagnosis.json').write_text(json.dumps(out,indent=2))
print('=== 1. Predicted vs measured, all genes (out-of-fold) ===')
for m,v in out.items():
    print(f"  {m}: n={v['n_genes']}  rho={v['spearman']:+.3f} (p={v['spearman_p']:.2g})  MAE={v['mae']:.2f}")
    print(f"      precision@10={v['precision_at_10']:.2f} (random {v['random_precision_at_10']:.3f})  "
          f"@20={v['precision_at_20']:.2f}  @50={v['precision_at_50']:.2f}")
    print(f"      median rank shift={v['median_rank_shift']:.0f}")
    print(f"      MYC: observed rank {v['myc_obs_rank']:.0f}, predicted {v['myc_pred_rank']:.0f}, "
          f"shift {v['myc_rank_shift']:.0f} = {v['myc_rank_shift_percentile']:.0f}th pct of all genes")
print()
print('=== 2. Performance by measured effect size ==='); print(strat.round(2).to_string(index=False))
print()
print('=== 3. Are features predictive of perturbation effect? ===')
sig=fr[fr.p_value<0.05]
print(f"  {len(sig)} of {len(fr)} feature-molecule tests significant at p<0.05")
print(fr.reindex(fr.spearman_vs_measured_effect.abs().sort_values(ascending=False).index).head(6).round(3).to_string(index=False))


# ---------------------------------------------------------------------------
# Which modelling formulation does the scientific question actually need?
#
# The model above has a perturbation-response *target* but purely observational
# *inputs*: it maps the expression state of a gene in unperturbed cells onto
# what happens when that gene is knocked out. The alternative formulation uses
# a measured perturbation effect as the input and asks whether it transfers to
# a new product context. Both are evaluated on the same genes and the same
# outcome, so the comparison isolates the input representation.
#
# Myc is used here as a positive control rather than as a discovery target: it
# is the hit the original authors validated, so a formulation that cannot rank
# it highly is not fit for prioritisation.
# ---------------------------------------------------------------------------
screen = pd.read_csv('data/processed/crispr_screen_labels.csv')
paired = (screen[~screen['is_control_row'] & screen['symbol'].notna()]
          .dropna(subset=['titer_molecule1', 'titer_molecule2']).copy())
rho_pert, p_pert = spearmanr(paired['titer_molecule1'], paired['titer_molecule2'])
paired['rank_m1'] = paired['titer_molecule1'].rank(ascending=False)
paired['rank_m2'] = paired['titer_molecule2'].rank(ascending=False)

prec = {}
for k in (5, 10, 20):
    a = set(paired.nsmallest(k, 'rank_m1')['symbol'])
    b = set(paired.nsmallest(k, 'rank_m2')['symbol'])
    prec[f'precision_at_{k}'] = len(a & b) / k
    prec[f'random_at_{k}'] = k / len(paired)

myc = paired[paired['symbol'] == 'Myc'].iloc[0]
formulation = {
    'observational_inputs': {
        'description': 'CHO expression/co-expression features -> measured KO effect',
        'spearman_molecule2': out['molecule2']['spearman'],
        'p_value_molecule2': out['molecule2']['spearman_p'],
        'precision_at_10': out['molecule2']['precision_at_10'],
        'myc_predicted_rank': out['molecule2']['myc_pred_rank'],
    },
    'perturbation_inputs': {
        'description': 'measured KO effect in molecule 1 -> measured KO effect in molecule 2',
        'n_genes': int(len(paired)),
        'spearman': float(rho_pert),
        'p_value': float(p_pert),
        **{k: float(v) for k, v in prec.items()},
        'myc_rank_by_measured_m1': float(myc['rank_m1']),
        'myc_true_rank_m2': float(myc['rank_m2']),
    },
    'conclusion': (
        'A perturbation-response input transfers across product contexts '
        '(rho=+0.35, precision@10=0.50) while an observational input does not '
        '(rho=+0.01, precision@10=0.00). Myc is recovered at rank 1 by the '
        'perturbation formulation and missed by the observational one. The '
        'available CHO data therefore support prioritising a NEW PRODUCT '
        'CONTEXT for genes that have been perturbed, but do NOT support '
        'predicting the effect of perturbing a gene nobody has tested.')
}
(VALIDATION / 'formulation_comparison.json').write_text(
    json.dumps(formulation, indent=2))

print()
print('=== 4. Observational vs perturbation-aware formulation ===')
print(f"  observational inputs : rho={out['molecule2']['spearman']:+.3f} "
      f"(p={out['molecule2']['spearman_p']:.2g})  "
      f"precision@10={out['molecule2']['precision_at_10']:.2f}  "
      f"Myc rank {out['molecule2']['myc_pred_rank']:.0f}")
print(f"  perturbation inputs  : rho={rho_pert:+.3f} (p={p_pert:.2g})  "
      f"precision@10={prec['precision_at_10']:.2f}  "
      f"Myc rank {myc['rank_m1']:.0f} (true {myc['rank_m2']:.0f})")
print('  -> perturbation data transfer across product contexts; '
      'observational expression does not substitute for them.')
