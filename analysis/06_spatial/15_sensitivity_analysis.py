# Analysis: 06_spatial
# Purpose: 15 sensitivity analysis
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
ROOT = Path('data/server/BPD_HUAIAN/ST/ST_analysis')
MS = ROOT / 'multizone_programs'
TAB = MS / 'tables'
FIG = MS / 'figures'
d = pd.read_csv(TAB / 'sample_program_burden.csv')
rows = []
for p, z in d.groupby('program'):
    a = z[z.condition == 'Air']
    h = z[z.condition == 'Hyperoxia']
    outlier = h.loc[h.positive_fraction.idxmax()]
    h2 = h[h.sample_id != outlier.sample_id]
    rows.append({'program': p, 'mean_difference': h.positive_fraction.mean() - a.positive_fraction.mean(), 'median_difference': h.positive_fraction.median() - a.positive_fraction.median(), 'largest_hyperoxia_sample': outlier.sample_id, 'largest_hyperoxia_fraction': outlier.positive_fraction, 'mean_difference_excluding_largest_hyperoxia_sample': h2.positive_fraction.mean() - a.positive_fraction.mean()})
s = pd.DataFrame(rows).sort_values('mean_difference', ascending=False)
s.to_csv(TAB / 'program_outlier_sensitivity.csv', index=False)
top = s.head(8).program.tolist()
z = d[d.program.isin(top)].copy()
z['program'] = pd.Categorical(z.program, categories=top[::-1], ordered=True)
fig, ax = plt.subplots(figsize=(10, 7))
sns.stripplot(data=z, y='program', x='positive_fraction', hue='condition', palette={'Air': '#4C78A8', 'Hyperoxia': '#E45756'}, dodge=True, size=6, ax=ax)
for r in z.itertuples():
    if r.sample_id == 'gxz12':
        ax.text(r.positive_fraction + 0.008, r.program, 'gxz12', fontsize=7, va='center')
ax.set_xlabel('Program-positive cell fraction')
ax.set_ylabel('')
ax.set_title('Top spatial programs: sample-level values')
ax.legend(title='', loc='upper right')
fig.tight_layout()
fig.savefig(FIG / '08_program_sample_dotplot.png', dpi=300)
plt.close(fig)
rp = ROOT / 'NICHESCOPE_MULTIZONE_REPORT.md'
txt = rp.read_text(encoding='utf-8')
marker = '## 数据解释限制'
note = '### 离群值敏感性\n\n- 多数高氧升高趋势由gxz12明显推动；例如Senescence_SASP阳性比例在gxz12为0.728，其他高氧样本为0.024–0.173。完整的均值差、中央値差及排除最高高氧样本后的敏感性结果见`multizone_programs/tables/program_outlier_sensitivity.csv`。\n\n'
if note not in txt:
    txt = txt.replace(marker, note + marker)
rp.write_text(txt, encoding='utf-8')
print(s.head(8).to_string(index=False))
