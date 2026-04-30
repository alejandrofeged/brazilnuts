"""
Brazil Nut Resilience & Governance — Full statistical analysis
Richardson P-A, shape index regression, PSM, variance tests, post-hoc.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import NearestNeighbors
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# 1. LOAD & COMBINE FRACTAL CSVS
# ============================================================
print("="*70)
print("1. LOADING FRACTAL POLYGON DATA")
print("="*70)

fractal_files = {
    'PA_Nat':      'FractalCRI_PA_Nat.csv',
    'PA_Dept':     'FractalCRI_PA_Dept.csv',
    'PA_Reserve':  'FractalCRI_PA_Reserve.csv',
    'IT_Bolivia':  'FractalCRI_IT_Bolivia.csv',
    'IT_Brasil':   'FractalCRI_IT_Brasil.csv',
    'IT_Colombia': 'FractalCRI_IT_Colombia.csv',
    'IT_Ecuador':  'FractalCRI_IT_Ecuador.csv',
    'IT_Guyana':   'FractalCRI_IT_Guyana.csv',
}

frames = []
for name, f in fractal_files.items():
    try:
        df = pd.read_csv(f)
        if len(df) == 0:
            print(f"  {name}: empty — skipping")
            continue
        frames.append(df)
        print(f"  {name}: n={len(df)}")
    except Exception as e:
        print(f"  {name}: ERROR {e}")

fractal = pd.concat(frames, ignore_index=True)
fractal = fractal.rename(columns={'mean': 'cri_mean', 'stdDev': 'cri_sd'})
fractal = fractal.dropna(subset=['cri_mean', 'cri_sd', 'area_km2', 'perimeter_km',
                                 'shape_index'])
fractal = fractal[fractal['area_km2'] >= 1].copy()

print(f"\nTotal polygons: {len(fractal)}")
print(fractal.groupby('gov_type').size().to_string())

# ============================================================
# 2. RICHARDSON PERIMETER-AREA REGRESSION
#    log(P) = (D/2) * log(A) + const   →  slope = D/2
# ============================================================
print("\n" + "="*70)
print("2. RICHARDSON REGRESSION: log(P) ~ log(A)")
print("="*70)

fractal['log_A'] = np.log(fractal['area_km2'])
fractal['log_P'] = np.log(fractal['perimeter_km'])

# Per-governance-type slopes
print(f"\n{'Gov Type':<12} {'n':>5} {'slope b':>9} {'SE':>8} {'D=2b':>7} {'CI_low':>8} {'CI_hi':>8} {'p_vs_0.5':>10} {'R²':>7}")
print("-"*80)

richardson_rows = []
for gov in fractal['gov_type'].unique():
    sub = fractal[fractal['gov_type'] == gov]
    if len(sub) < 10:
        print(f"{gov:<12} {len(sub):>5}  (too few for regression)")
        continue
    X = sm.add_constant(sub['log_A'])
    m = sm.OLS(sub['log_P'], X).fit()
    b = m.params['log_A']
    se = m.bse['log_A']
    D = 2 * b
    ci = m.conf_int().loc['log_A']
    # Test H0: b = 0.5 (Euclidean)
    t = (b - 0.5) / se
    p_vs_05 = 2 * (1 - stats.t.cdf(abs(t), df=len(sub)-2))
    richardson_rows.append({
        'gov_type': gov, 'n': len(sub), 'slope': b, 'se': se,
        'D': D, 'ci_low': ci[0], 'ci_hi': ci[1],
        'p_vs_euclidean': p_vs_05, 'r2': m.rsquared
    })
    print(f"{gov:<12} {len(sub):>5} {b:>9.4f} {se:>8.4f} {D:>7.3f} "
          f"{ci[0]:>8.3f} {ci[1]:>8.3f} {p_vs_05:>10.2e} {m.rsquared:>7.3f}")

# Pooled test with governance interaction
print("\n--- Interaction test: log(P) ~ log(A) * gov_type ---")
fractal_big = fractal[fractal['gov_type'].isin(
    ['IT','PA_Nat','PA_Dept']
)].copy()
m_int = smf.ols('log_P ~ log_A * C(gov_type, Treatment("IT"))', data=fractal_big).fit()
print(m_int.summary().tables[1])

richardson_df = pd.DataFrame(richardson_rows)
richardson_df.to_csv('richardson_results.csv', index=False)

# ============================================================
# 3. SHAPE-INDEX REGRESSIONS ON CRI MEAN AND SD
#    Test edge-spillover hypothesis:
#      - More irregular boundary → lower CRI mean
#      - More irregular boundary → higher CRI sd (internal heterogeneity)
# ============================================================
print("\n" + "="*70)
print("3. SHAPE-INDEX → CRI REGRESSIONS")
print("="*70)

fractal['log_SI'] = np.log(fractal['shape_index'])

print("\n--- Model A: CRI mean ~ log(SI) + log(area) + gov_type ---")
m_mean = smf.ols(
    'cri_mean ~ log_SI + log_A + C(gov_type, Treatment("IT"))',
    data=fractal
).fit()
print(m_mean.summary().tables[1])

print("\n--- Model B: CRI sd ~ log(SI) + log(area) + gov_type ---")
m_sd = smf.ols(
    'cri_sd ~ log_SI + log_A + C(gov_type, Treatment("IT"))',
    data=fractal
).fit()
print(m_sd.summary().tables[1])

# Save
with open('shape_index_regressions.txt', 'w') as f:
    f.write("Model A: CRI mean\n")
    f.write(str(m_mean.summary()))
    f.write("\n\nModel B: CRI sd\n")
    f.write(str(m_sd.summary()))

# ============================================================
# 4. PSM ON ENRICHED BRAZIL NUT DATASET
# ============================================================
print("\n" + "="*70)
print("4. PROPENSITY SCORE MATCHING — brazil nut points")
print("="*70)

psm = pd.read_csv('BrazilNuts_Enriched_PSM.csv')
psm['in_RA_any'] = psm['in_RA_any'].astype(int)
print(f"n = {len(psm)}")
print("\nGovernance distribution:")
print(psm['governance_type'].value_counts().to_string())

# Covariates for matching
cov_cols = ['elevation_m', 'slope_deg', 'precip_mm_yr', 'dist_to_built_m']

# Log-transform distance (heavy-tailed)
psm['log_dist'] = np.log1p(psm['dist_to_built_m'])
cov_cols_model = ['elevation_m', 'slope_deg', 'precip_mm_yr', 'log_dist']

# Fit propensity: P(inside RA | covariates)
X = psm[cov_cols_model].values
y = psm['in_RA_any'].values
scaler = StandardScaler()
Xs = scaler.fit_transform(X)
lr = LogisticRegression(max_iter=1000)
lr.fit(Xs, y)
psm['pscore'] = lr.predict_proba(Xs)[:, 1]

print(f"\nPropensity score range: {psm['pscore'].min():.3f} – {psm['pscore'].max():.3f}")

# Pre-matching balance
print("\n--- Pre-matching balance ---")
print(f"{'Covariate':<20} {'Inside':>10} {'Outside':>10} {'Std. diff':>10}")
for c in cov_cols_model:
    inside = psm.loc[psm['in_RA_any']==1, c]
    outside = psm.loc[psm['in_RA_any']==0, c]
    sd_pool = np.sqrt((inside.var() + outside.var()) / 2)
    std_diff = (inside.mean() - outside.mean()) / sd_pool if sd_pool > 0 else 0
    print(f"{c:<20} {inside.mean():>10.2f} {outside.mean():>10.2f} {std_diff:>10.3f}")

# Nearest-neighbor matching on pscore, caliper 0.2 SD of logit(pscore)
# Each inside → nearest outside (without replacement)
def logit(p):
    p = np.clip(p, 1e-6, 1-1e-6)
    return np.log(p/(1-p))

psm['logit_p'] = logit(psm['pscore'])
caliper = 0.2 * psm['logit_p'].std()
print(f"\nCaliper (0.2 × SD of logit pscore): {caliper:.3f}")

inside_idx = psm.index[psm['in_RA_any']==1].tolist()
outside_pool = psm[psm['in_RA_any']==0].copy()
matches = []
used = set()
for i in inside_idx:
    pi = psm.loc[i, 'logit_p']
    candidates = outside_pool[~outside_pool.index.isin(used)]
    if len(candidates) == 0:
        break
    dists = (candidates['logit_p'] - pi).abs()
    nearest = dists.idxmin()
    if dists[nearest] <= caliper:
        matches.append((i, nearest))
        used.add(nearest)

print(f"Matched pairs: {len(matches)} (of {len(inside_idx)} inside)")

matched = pd.concat([psm.loc[[i for i,_ in matches]],
                     psm.loc[[j for _,j in matches]]]).reset_index(drop=True)

# Post-matching balance
print("\n--- Post-matching balance ---")
print(f"{'Covariate':<20} {'Inside':>10} {'Outside':>10} {'Std. diff':>10}")
for c in cov_cols_model:
    inside = matched.loc[matched['in_RA_any']==1, c]
    outside = matched.loc[matched['in_RA_any']==0, c]
    sd_pool = np.sqrt((inside.var() + outside.var()) / 2)
    std_diff = (inside.mean() - outside.mean()) / sd_pool if sd_pool > 0 else 0
    print(f"{c:<20} {inside.mean():>10.2f} {outside.mean():>10.2f} {std_diff:>10.3f}")

# Matched inside vs outside CRI
mi = matched.loc[matched['in_RA_any']==1, 'CompositeResilience']
mo = matched.loc[matched['in_RA_any']==0, 'CompositeResilience']
print(f"\nMatched CRI — Inside:  mean={mi.mean():.3f}, sd={mi.std():.3f}, n={len(mi)}")
print(f"Matched CRI — Outside: mean={mo.mean():.3f}, sd={mo.std():.3f}, n={len(mo)}")
w = stats.mannwhitneyu(mi, mo, alternative='two-sided')
print(f"Wilcoxon rank-sum on matched pairs: U={w.statistic:.1f}, p={w.pvalue:.4f}")

# ============================================================
# 5. QUINTILE-STRATIFIED LEVENE'S TEST (variance claim)
# ============================================================
print("\n" + "="*70)
print("5. LEVENE'S TEST BY QUINTILE  (the insurance/variance claim)")
print("="*70)

psm['quintile'] = pd.qcut(psm['CompositeResilience'], 5, labels=[1,2,3,4,5])

print(f"{'Quintile':<10} {'n_in':>6} {'n_out':>6} {'sd_in':>8} {'sd_out':>8} "
      f"{'Levene W':>10} {'p-value':>10} {'ratio out/in':>14}")
print("-"*80)
levene_rows = []
for q in [1,2,3,4,5]:
    sub = psm[psm['quintile']==q]
    inside  = sub.loc[sub['in_RA_any']==1, 'CompositeResilience']
    outside = sub.loc[sub['in_RA_any']==0, 'CompositeResilience']
    if len(inside) < 2 or len(outside) < 2:
        print(f"Q{q:<9} {len(inside):>6} {len(outside):>6}  — insufficient n")
        continue
    lev = stats.levene(inside, outside, center='median')  # Brown-Forsythe
    ratio = outside.std()/inside.std() if inside.std() > 0 else np.nan
    print(f"Q{q:<9} {len(inside):>6} {len(outside):>6} {inside.std():>8.3f} "
          f"{outside.std():>8.3f} {lev.statistic:>10.3f} {lev.pvalue:>10.4f} "
          f"{ratio:>14.2f}")
    levene_rows.append({
        'quintile': q, 'n_in': len(inside), 'n_out': len(outside),
        'sd_in': inside.std(), 'sd_out': outside.std(),
        'levene_W': lev.statistic, 'p_value': lev.pvalue,
        'ratio_out_over_in': ratio
    })
pd.DataFrame(levene_rows).to_csv('levene_results.csv', index=False)

# ============================================================
# 6. KRUSKAL-WALLIS + DUNN'S POST-HOC BY GOVERNANCE TYPE
# ============================================================
print("\n" + "="*70)
print("6. KRUSKAL-WALLIS ACROSS GOVERNANCE TYPES")
print("="*70)

groups = [psm.loc[psm['governance_type']==g, 'CompositeResilience'].values
          for g in ['IT','PA_Nat','PA_Dept','Unprotected']
          if (psm['governance_type']==g).sum() >= 3]
labels = [g for g in ['IT','PA_Nat','PA_Dept','Unprotected']
          if (psm['governance_type']==g).sum() >= 3]
kw = stats.kruskal(*groups)
print(f"Kruskal-Wallis H = {kw.statistic:.3f}, p = {kw.pvalue:.4f}")

# Simple post-hoc pairwise Wilcoxon with Bonferroni
print("\nPairwise Wilcoxon (Bonferroni-corrected):")
from itertools import combinations
n_comp = len(list(combinations(range(len(labels)), 2)))
print(f"{'Group A':<12} {'Group B':<12} {'U':>8} {'p_raw':>8} {'p_adj':>8}")
for i, j in combinations(range(len(labels)), 2):
    u = stats.mannwhitneyu(groups[i], groups[j], alternative='two-sided')
    p_adj = min(u.pvalue * n_comp, 1.0)
    print(f"{labels[i]:<12} {labels[j]:<12} {u.statistic:>8.1f} {u.pvalue:>8.4f} {p_adj:>8.4f}")

# ============================================================
# 7. MORAN'S I on CRI residuals
# ============================================================
print("\n" + "="*70)
print("7. MORAN'S I — spatial autocorrelation of CRI residuals")
print("="*70)

# Residuals after governance+covariates
m_psm = smf.ols(
    'CompositeResilience ~ C(governance_type) + elevation_m + slope_deg + precip_mm_yr + log_dist',
    data=psm
).fit()
psm['resid'] = m_psm.resid

# Distance matrix in km (haversine approximation, good enough at this scale)
coords = psm[['longitude','latitude']].values
from scipy.spatial.distance import squareform, pdist
D = squareform(pdist(coords)) * 111.0   # deg → km rough
# Fix duplicates: set D<1 km to 1 km so inverse weight is finite
D[D < 1] = 1.0
np.fill_diagonal(D, np.inf)
W = 1/D
np.fill_diagonal(W, 0)
# Row-standardize
row_sums = W.sum(axis=1, keepdims=True)
row_sums[row_sums == 0] = 1
Wn = W / row_sums

r = psm['resid'].values
rbar = r.mean()
n = len(r)
num = np.sum(Wn * np.outer(r-rbar, r-rbar))
den = np.sum((r-rbar)**2)
I = (n/Wn.sum()) * num/den
E_I = -1/(n-1)
n_perm = 999
perm_I = []
rng = np.random.default_rng(42)
for _ in range(n_perm):
    rperm = rng.permutation(r)
    num_p = np.sum(Wn * np.outer(rperm-rperm.mean(), rperm-rperm.mean()))
    den_p = np.sum((rperm-rperm.mean())**2)
    perm_I.append((n/Wn.sum()) * num_p/den_p)
perm_I = np.array(perm_I)
p_moran = (np.sum(np.abs(perm_I-E_I) >= np.abs(I-E_I)) + 1) / (n_perm + 1)
print(f"Moran's I = {I:.4f}   E[I] = {E_I:.4f}   permutation p = {p_moran:.4f}")
if p_moran < 0.05:
    print("→ Significant spatial autocorrelation detected. Report cluster-robust SEs or spatial model.")
else:
    print("→ No significant spatial autocorrelation after controlling for covariates.")

# ============================================================
# 8. PLOTS
# ============================================================
print("\n" + "="*70)
print("8. GENERATING FIGURES")
print("="*70)

sns.set_style("whitegrid")

# Figure: Richardson log-log with fitted slopes by gov type
fig, ax = plt.subplots(figsize=(8,6))
colors = {'IT':'#2ca02c', 'PA_Nat':'#9467bd', 'PA_Dept':'#ff7f0e', 'PA_Reserve':'#17becf'}
for gov in ['IT','PA_Nat','PA_Dept','PA_Reserve']:
    sub = fractal[fractal['gov_type']==gov]
    if len(sub) < 5: continue
    ax.scatter(sub['log_A'], sub['log_P'], s=8, alpha=0.4,
               color=colors.get(gov), label=f"{gov} (n={len(sub)})")
    X = sm.add_constant(sub['log_A'])
    m = sm.OLS(sub['log_P'], X).fit()
    xx = np.linspace(sub['log_A'].min(), sub['log_A'].max(), 100)
    yy = m.params['const'] + m.params['log_A']*xx
    ax.plot(xx, yy, color=colors.get(gov), linewidth=2,
            label=f"  D={2*m.params['log_A']:.3f}")
# Euclidean reference
xx = np.linspace(fractal['log_A'].min(), fractal['log_A'].max(), 50)
ax.plot(xx, 0.5*xx + np.log(2*np.sqrt(np.pi)), 'k--', linewidth=1,
        label='Euclidean (D=1)')
ax.set_xlabel('log(area, km²)'); ax.set_ylabel('log(perimeter, km)')
ax.set_title('Richardson perimeter-area regression by governance type\n'
             'Amazon basin governance polygons')
ax.legend(fontsize=8, loc='lower right')
plt.tight_layout()
plt.savefig('fig_richardson.png', dpi=200, bbox_inches='tight')
plt.close()
print("  → fig_richardson.png")

# Figure: quintile boxplot with PSM matched sample
fig, axes = plt.subplots(1, 2, figsize=(13,5))
sns.boxplot(data=psm, x='quintile', y='CompositeResilience', hue='in_RA_any',
            ax=axes[0], palette={0:'#f4a261', 1:'#2a9d8f'})
axes[0].set_title(f'Full sample (n={len(psm)})')
axes[0].set_xlabel('CRI quintile'); axes[0].set_ylabel('Composite Resilience')
handles, _ = axes[0].get_legend_handles_labels()
axes[0].legend(handles, ['Outside RA','Inside RA'], title='')

matched['quintile'] = pd.qcut(matched['CompositeResilience'], 5, labels=[1,2,3,4,5])
sns.boxplot(data=matched, x='quintile', y='CompositeResilience', hue='in_RA_any',
            ax=axes[1], palette={0:'#f4a261', 1:'#2a9d8f'})
axes[1].set_title(f'Matched sample (n={len(matched)})')
axes[1].set_xlabel('CRI quintile'); axes[1].set_ylabel('Composite Resilience')
handles, _ = axes[1].get_legend_handles_labels()
axes[1].legend(handles, ['Outside RA','Inside RA'], title='')
plt.tight_layout()
plt.savefig('fig_psm_quintiles.png', dpi=200, bbox_inches='tight')
plt.close()
print("  → fig_psm_quintiles.png")

# Figure: shape index vs CRI
fig, axes = plt.subplots(1, 2, figsize=(13,5))
for gov in fractal['gov_type'].unique():
    sub = fractal[fractal['gov_type']==gov]
    if len(sub) < 5: continue
    axes[0].scatter(sub['log_SI'], sub['cri_mean'], s=10, alpha=0.4,
                    color=colors.get(gov), label=f"{gov}")
    axes[1].scatter(sub['log_SI'], sub['cri_sd'], s=10, alpha=0.4,
                    color=colors.get(gov), label=f"{gov}")
axes[0].set_xlabel('log(shape index)'); axes[0].set_ylabel('within-polygon CRI mean')
axes[0].set_title('Shape index vs CRI mean')
axes[1].set_xlabel('log(shape index)'); axes[1].set_ylabel('within-polygon CRI sd')
axes[1].set_title('Shape index vs CRI variance (edge spillover)')
for ax in axes: ax.legend(fontsize=8)
plt.tight_layout()
plt.savefig('fig_shapeindex_cri.png', dpi=200, bbox_inches='tight')
plt.close()
print("  → fig_shapeindex_cri.png")

# Save cleaned fractal dataset
fractal.to_csv('fractal_combined.csv', index=False)
matched.to_csv('psm_matched.csv', index=False)

print("\n" + "="*70)
print("DONE. Output files:")
print("  richardson_results.csv, levene_results.csv")
print("  shape_index_regressions.txt")
print("  fractal_combined.csv, psm_matched.csv")
print("  fig_richardson.png, fig_psm_quintiles.png, fig_shapeindex_cri.png")
print("="*70)
