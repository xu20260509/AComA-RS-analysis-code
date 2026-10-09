# AComA-RS 六步统计分析 Python 代码（完整可复现）

**数据：** `acom_data.xlsx`（列：id, rupture, HTN, AR, LSA, SR, TAWSS…；LSA 为 0–100 百分数）
**依赖：** 仅 `numpy`、`pandas`、`matplotlib`、`openpyxl`（无需 statsmodels/scipy——logistic IRLS、Firth、卡方分布、AUC 均为自实现）
**验证：** 连续变量模型（HTN+AR+SR+TAWSS+LSA）输出与论文已发表的 SPSS 结果一致（HTN OR 8.523 vs 8.502；AR 6.741 vs 6.758；LSA 1.114 vs 1.114），证明实现正确。
**随机种子：** 2026（bootstrap B=2000）。适合上传至论文声明的 GitHub 仓库（github.com/xu20260509/AComA-RS-analysis-code）。

---

## 文件一：`analysis_lib.py`（统计工具库）

```python
# -*- coding: utf-8 -*-
"""numpy-only 统计工具库: logistic IRLS / Firth / chi2 / AUC / Hosmer-Lemeshow"""
import numpy as np, math

def norm_sf(z):
    """标准正态上侧概率(双侧P值用 2*norm_sf(|z|))"""
    return 0.5 * math.erfc(abs(z) / math.sqrt(2))

def _gser(a, x, itmax=300, eps=3e-12):
    gln = math.lgamma(a); ap = a; s = 1.0 / a; delt = s
    for _ in range(itmax):
        ap += 1; delt *= x / ap; s += delt
        if abs(delt) < abs(s) * eps: break
    return s * math.exp(-x + a * math.log(x) - gln)

def _gcf(a, x, itmax=300, eps=3e-12):
    gln = math.lgamma(a); b = x + 1 - a; c = 1e300; d = 1 / b; h = d
    for i in range(1, itmax):
        an = -i * (i - a); b += 2
        d = an * d + b
        if abs(d) < 1e-300: d = 1e-300
        c = b + an / c
        if abs(c) < 1e-300: c = 1e-300
        d = 1 / d; delt = d * c; h *= delt
        if abs(delt - 1) < eps: break
    return math.exp(-x + a * math.log(x) - gln) * h

def chi2_sf(x, k):
    """卡方分布上侧概率 P(Chi2_k > x)  (正则化不完全伽马函数实现)"""
    if x <= 0: return 1.0
    a = k / 2.0; xx = x / 2.0
    return 1 - _gser(a, xx) if xx < a + 1 else _gcf(a, xx)

def logit_fit(X, y, maxit=100, tol=1e-10):
    """标准logistic回归(IRLS/Newton). 返回 beta, cov(Wald), fitted, converged, loglik"""
    n, p = X.shape
    beta = np.zeros(p); conv = False
    for _ in range(maxit):
        eta = np.clip(X @ beta, -30, 30)
        pr = 1 / (1 + np.exp(-eta))
        W = np.clip(pr * (1 - pr), 1e-10, None)
        XtWX = X.T @ (X * W[:, None])
        grad = X.T @ (y - pr)
        try:
            delta = np.linalg.solve(XtWX, grad)
        except np.linalg.LinAlgError:
            return beta, None, pr, False, np.nan
        beta = beta + delta
        if np.max(np.abs(delta)) < tol:
            conv = True; break
    eta = np.clip(X @ beta, -30, 30)
    pr = 1 / (1 + np.exp(-eta))
    ll = float(np.sum(y * np.log(np.clip(pr, 1e-12, None)) +
                      (1 - y) * np.log(np.clip(1 - pr, 1e-12, None))))
    W = np.clip(pr * (1 - pr), 1e-10, None)
    XtWX = X.T @ (X * W[:, None])
    try:
        cov = np.linalg.inv(XtWX)
    except np.linalg.LinAlgError:
        cov = None
    if np.max(np.abs(beta)) > 15: conv = False   # 视为分离/发散
    return beta, cov, pr, conv, ll

def firth_fit(X, y, maxit=500, tol=1e-10):
    """Firth惩罚logistic(带步长减半). 返回 beta, cov(Wald), fitted, converged, 惩罚似然
    注: CI为Wald型; R logistf 默认为profile penalized likelihood CI, 数值略有差异"""
    n, p = X.shape
    beta = np.zeros(p)
    def pll_of(b):
        eta = np.clip(X @ b, -30, 30); pr = 1 / (1 + np.exp(-eta))
        ll = np.sum(y * np.log(np.clip(pr, 1e-12, None)) +
                    (1 - y) * np.log(np.clip(1 - pr, 1e-12, None)))
        W = np.clip(pr * (1 - pr), 1e-12, None)
        s, logdet = np.linalg.slogdet(X.T @ (X * W[:, None]))
        return ll + 0.5 * logdet
    conv = False
    for _ in range(maxit):
        eta = np.clip(X @ beta, -30, 30)
        pr = 1 / (1 + np.exp(-eta))
        W = np.clip(pr * (1 - pr), 1e-12, None)
        XtWX = X.T @ (X * W[:, None])
        try:
            XtWX_inv = np.linalg.inv(XtWX)
        except np.linalg.LinAlgError:
            return beta, None, pr, False, np.nan
        h = np.einsum('ij,jk,ik->i', X, XtWX_inv, X) * W   # hat矩阵对角元
        U = X.T @ (y - pr + h * (0.5 - pr))                # Firth修正得分
        delta = XtWX_inv @ U
        step, old = 1.0, pll_of(beta)
        for _h in range(12):                               # 步长减半
            cand = beta + step * delta
            if pll_of(cand) >= old - 1e-12: break
            step /= 2
        beta = beta + step * delta
        if np.max(np.abs(step * delta)) < tol:
            conv = True; break
    eta = np.clip(X @ beta, -30, 30)
    pr = 1 / (1 + np.exp(-eta))
    W = np.clip(pr * (1 - pr), 1e-12, None)
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    return beta, cov, pr, conv, pll_of(beta)

def auc_of(y, s):
    """Mann-Whitney AUC(含ties处理)"""
    y = np.asarray(y); s = np.asarray(s, dtype=float)
    pos = s[y == 1]; neg = s[y == 0]
    gt = np.sum(pos[:, None] > neg[None, :])
    eq = np.sum(pos[:, None] == neg[None, :])
    return (gt + 0.5 * eq) / (len(pos) * len(neg))

def wald_table(beta, cov, names):
    """返回 [(name, beta, se, OR, ci_lo, ci_hi, p), ...]"""
    out = []
    for i, nm in enumerate(names):
        b = beta[i]; se = math.sqrt(cov[i, i])
        z = b / se
        out.append((nm, b, se, math.exp(b),
                    math.exp(b - 1.959963985 * se), math.exp(b + 1.959963985 * se),
                    2 * norm_sf(z)))
    return out

def hosmer_lemeshow(y, p, g=10):
    """Hosmer-Lemeshow拟合优度检验. 返回 chi2, df, pval, 分组表"""
    import pandas as pd
    df_ = pd.DataFrame({'y': y, 'p': p}).sort_values('p').reset_index(drop=True)
    try:
        df_['grp'] = pd.qcut(df_['p'], g, labels=False, duplicates='drop')
    except ValueError:
        df_['grp'] = pd.qcut(df_['p'].rank(method='first'), g, labels=False)
    tab = df_.groupby('grp').agg(n=('y', 'size'), obs=('y', 'sum'), exp=('p', 'sum'))
    ngrp = len(tab)
    chi2 = 0.0
    for _, r in tab.iterrows():
        e1 = r['exp']; e0 = r['n'] - r['exp']
        chi2 += (r['obs'] - e1) ** 2 / max(e1, 1e-10) + \
                ((r['n'] - r['obs']) - e0) ** 2 / max(e0, 1e-10)
    dfree = ngrp - 2
    return chi2, dfree, chi2_sf(chi2, dfree), tab
```

---

## 文件二：`run_six_steps.py`（六步驱动脚本）

```python
# -*- coding: utf-8 -*-
"""AComA-RS 六步统计重分析 (对应PLOS ONE审稿人4意见)  seed=2026, B=2000"""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analysis_lib import (logit_fit, firth_fit, wald_table, auc_of,
                          hosmer_lemeshow, norm_sf)

dat = pd.read_excel('acom_data.xlsx', sheet_name='acom_data')
y = dat['rupture'].values.astype(float)
n = len(dat)

# ========== 第0步: 实现验证(复现论文连续变量模型) ==========
Xc = np.column_stack([np.ones(n), dat['HTN'], dat['AR'], dat['SR'],
                      dat['TAWSS'], dat['LSA']])
bc, cc, _, _, _ = logit_fit(Xc, y)
print('== 验证: 连续模型(应≈论文 HTN 8.502/AR 6.758/LSA 1.114) ==')
for row in wald_table(bc, cc, ['Int','HTN','AR','SR','TAWSS','LSA']):
    print(f'{row[0]:6s} OR={row[3]:7.3f} CI=({row[4]:.3f},{row[5]:.3f}) P={row[6]:.4f}')

# ========== 第1步: 二分类编码重跑logistic ==========
dat['AR_bin']  = (dat['AR']  > 1.6).astype(int)
dat['LSA_bin'] = (dat['LSA'] > 20).astype(int)
X = np.column_stack([np.ones(n), dat['HTN'], dat['AR_bin'], dat['LSA_bin']])
beta, cov, pr0, conv, _ = logit_fit(X, y)
rows = wald_table(beta, cov, ['Intercept', 'HTN', 'AR>1.6', 'LSA>20%'])
print('\n== 第1步 评分模型 ==  EPV =', round(y.sum() / 3, 1))
for nm, b, se, orr, lo, hi, p in rows:
    print(f'{nm:10s} beta={b:7.3f} SE={se:6.3f} OR={orr:7.3f} '
          f'CI=({lo:.3f},{hi:.3f}) P={p:.4f}')
lp0 = X @ beta
print('表观AUC =', round(auc_of(y, lp0), 4))

# ========== 第2步: 系数表+标准化beta+取整分值 ==========
sds = dat[['HTN', 'AR_bin', 'LSA_bin']].std(ddof=1).values
b3 = beta[1:]; std_beta = b3 * sds
points = np.round(b3 / b3.min()).astype(int)      # 取整规则 round(beta_i/beta_min)
tab4 = pd.DataFrame({
    'Variable': ['HTN', 'AR>1.6', 'LSA>20%'],
    'raw_beta': [r[1] for r in rows[1:]], 'SE': [r[2] for r in rows[1:]],
    'OR': [r[3] for r in rows[1:]], 'CI_low': [r[4] for r in rows[1:]],
    'CI_up': [r[5] for r in rows[1:]], 'P': [r[6] for r in rows[1:]],
    'SD': sds, 'std_beta': std_beta, 'Points': points})
print('\n== 第2步 Table 4 ==\n', tab4.round(4).to_string(index=False))
tab4.round(4).to_csv('table4_coefficients.csv', index=False)

# ========== 第3步: bootstrap校准(斜率/截距/校正AUC)+H-L+校准图 ==========
rng = np.random.default_rng(2026)
B = 2000
auc_app = auc_of(y, lp0)
opt_auc, slopes, intercepts, skipped = [], [], [], 0
for _ in range(B):
    idx = rng.integers(0, n, n)
    Xb, yb = X[idx], y[idx]
    if yb.sum() in (0, n): skipped += 1; continue
    bb, _, _, convb, _ = logit_fit(Xb, yb)
    if not convb: skipped += 1; continue
    opt_auc.append(auc_of(yb, Xb @ bb) - auc_of(y, X @ bb))
    lp_test = X @ bb
    bcal, _, _, convc, _ = logit_fit(np.column_stack([np.ones(n), lp_test]), y)
    if not convc: skipped += 1; opt_auc.pop(); continue
    intercepts.append(bcal[0]); slopes.append(bcal[1])
auc_corr = auc_app - np.mean(opt_auc)
slope_corr, int_corr = np.mean(slopes), np.mean(intercepts)
print(f'\n== 第3步 ==  有效重抽样 {len(slopes)}/{B} (跳过{skipped})')
print(f'表观AUC={auc_app:.4f}  校正后AUC={auc_corr:.4f}  '
      f'校准斜率={slope_corr:.4f}  截距={int_corr:.4f}')
chi2, dfree, pv, _ = hosmer_lemeshow(y, pr0, g=10)
print(f'Hosmer-Lemeshow: chi2={chi2:.3f}, df={dfree}, P={pv:.3f}')
# 校准曲线图(按协变量模式观察比例 + 校正后校准线)
grp = pd.DataFrame({'y': y, 'p': pr0}).groupby('p').agg(
    n=('y', 'size'), obs=('y', 'mean')).reset_index()
fig, ax = plt.subplots(figsize=(6, 6))
ax.plot([0, 1], [0, 1], '--', color='gray', label='Ideal')
xx = np.linspace(0.01, 0.99, 100); lpx = np.log(xx / (1 - xx))
ax.plot(xx, 1 / (1 + np.exp(-(int_corr + slope_corr * lpx))), '-',
        color='tab:blue', label=f'Optimism-corrected (slope={slope_corr:.2f})')
ax.scatter(grp['p'], grp['obs'], s=grp['n'] * 12, color='tab:red', zorder=3,
           label='Observed by covariate pattern (size ∝ n)')
ax.set_xlabel('Predicted probability of rupture')
ax.set_ylabel('Observed proportion')
ax.legend(loc='upper left', fontsize=9); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
plt.tight_layout()
plt.savefig('calibration_plot.tiff', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})

# ========== 第4步: Firth惩罚回归 + Firth-bootstrap稳健性 ==========
bf, cf, _, convf, _ = firth_fit(X, y)
print('\n== 第4步 Firth ==')
for nm, b, se, orr, lo, hi, p in wald_table(bf, cf, ['Int', 'HTN', 'AR>1.6', 'LSA>20%']):
    print(f'{nm:8s} beta={b:7.3f} OR={orr:7.3f} CI=({lo:.3f},{hi:.3f}) P={p:.4f}')
print('Firth分值:', list(np.round(bf[1:] / bf[1:].min()).astype(int)))
rng = np.random.default_rng(2026)
opt_auc2, slopes2, ints2 = [], [], []
for _ in range(B):
    idx = rng.integers(0, n, n)
    Xb, yb = X[idx], y[idx]
    if yb.sum() in (0, n): continue
    bb, _, _, convb, _ = firth_fit(Xb, yb, maxit=100)
    if not convb: continue
    opt_auc2.append(auc_of(yb, Xb @ bb) - auc_of(y, X @ bb))
    bcal, _, _, convc, _ = firth_fit(
        np.column_stack([np.ones(n), X @ bb]), y, maxit=100)
    if convc: slopes2.append(bcal[1]); ints2.append(bcal[0])
print(f'Firth-bootstrap: 校正AUC={auc_app - np.mean(opt_auc2):.4f} '
      f'斜率={np.mean(slopes2):.4f} 截距={np.mean(ints2):.4f}')

# ========== 第5步: 约登切点 + 5x5阈值敏感性 ==========
print('\n== 第5步 ==')
for var in ['LSA', 'AR']:
    v = dat[var].values.astype(float)
    cuts = np.unique(v); best = None
    for c in (cuts[:-1] + cuts[1:]) / 2:
        sens = np.mean(v[y == 1] > c); spec = np.mean(v[y == 0] <= c)
        j = sens + spec - 1
        if best is None or j > best[1]: best = (c, j, sens, spec)
    print(f'{var}: 单变量AUC={auc_of(y, v):.3f}  约登切点={best[0]:.3f} '
          f'(J={best[1]:.3f}, Se={best[2]:.3f}, Sp={best[3]:.3f})')
res = []
for ar_c in [1.4, 1.5, 1.6, 1.7, 1.8]:
    for lsa_c in [15, 17.5, 20, 22.5, 25]:
        a = (dat['AR'] > ar_c).astype(int).values
        l = (dat['LSA'] > lsa_c).astype(int).values
        Xs = np.column_stack([np.ones(n), dat['HTN'].values, a, l])
        b, c_, _, _, _ = logit_fit(Xs, y)
        se = np.sqrt(np.diag(c_))
        res.append(dict(AR_cut=ar_c, LSA_cut=lsa_c,
            OR_HTN=round(np.exp(b[1]), 2), P_HTN=round(2 * norm_sf(b[1] / se[1]), 3),
            OR_AR=round(np.exp(b[2]), 2),  P_AR=round(2 * norm_sf(b[2] / se[2]), 3),
            OR_LSA=round(np.exp(b[3]), 2), P_LSA=round(2 * norm_sf(b[3] / se[3]), 3),
            AUC=round(auc_of(y, Xs @ b), 3)))
sens_tab = pd.DataFrame(res)
sens_tab.to_csv('sensitivity_table.csv', index=False)
print('敏感性AUC范围:', sens_tab.AUC.min(), '-', sens_tab.AUC.max(),
      '; OR全部>1:', bool((sens_tab[['OR_HTN','OR_AR','OR_LSA']] > 1).all().all()))

# ========== 第6步: 分值→实际比例与预测概率 ==========
pts = points          # 来自第2步 = [1, 2, 1]
score = pts[0]*dat['HTN'] + pts[1]*dat['AR_bin'] + pts[2]*dat['LSA_bin']
bs, cs, _, _, _ = logit_fit(
    np.column_stack([np.ones(n), score.values.astype(float)]), y)
a_, b_ = bs[0], bs[1]
print(f'\n== 第6步 ==  P = 1/(1+exp(-({a_:.3f} + {b_:.3f} x score)))'
      f'  每分OR={np.exp(b_):.2f}  总分AUC={auc_of(y, score.values):.4f}')
mp = []
for s in range(sum(pts) + 1):
    m = score == s
    mp.append(dict(score=s, n=int(m.sum()), n_rupt=int(y[m].sum()),
        obs_prop=round(float(y[m].mean()), 3) if m.sum() else None,
        pred_prob=round(float(1 / (1 + np.exp(-(a_ + b_ * s)))), 3)))
tab5 = pd.DataFrame(mp)
print(tab5.to_string(index=False))
tab5.to_csv('table5_score_mapping.csv', index=False)
for grp_scores, gname in [([0, 1], 'Low 0-1'), ([2], 'Int 2'), ([3, 4], 'High 3-4')]:
    m = score.isin(grp_scores)
    print(f'{gname}: n={int(m.sum())}, ruptured={int(y[m].sum())}, '
          f'prop={y[m].mean():.3f}')
```

---

## 主要输出结果备忘

| 项目 | 数值 |
|---|---|
| 评分模型 OR | HTN 6.98 (1.02–47.95)；AR>1.6 11.43 (2.61–50.11)；LSA>20% 4.84 (1.01–23.31) |
| 分值（round(β/βmin)） | HTN=1，AR>1.6=2，LSA>20%=1（总分0–4） |
| 表观 / 校正后 AUC | 0.868 / 0.855（乐观度0.013） |
| 校准斜率 / 截距（校正后） | 0.903 / −0.013 |
| Hosmer–Lemeshow | χ²=1.742，df=3，P=0.628 |
| Firth OR | HTN 5.29 (P=0.068)；AR 9.00 (P=0.002)；LSA 4.07 (P=0.066)；分值不变 |
| 约登切点 | AR 1.583；LSA 18.5% |
| 敏感性（25组） | OR 全部>1；AUC 0.784–0.875 |
| 分值→概率 | P=1/(1+exp(−(−2.737+1.337×score)))；每分 OR=3.81；总分 AUC=0.864 |

> 注：Firth 的 95%CI 为 Wald 型；若需与 R `logistf`（profile penalized likelihood CI）完全对齐，建议在 R 中复算，方向与量级一致。

---

## 文件三：`make_figures.py`（重绘 Figure 3 与 Figure 4）

复现 Prism 风格：Figure 3 为 2×2 ROC（d 面板 = 新评分模型，AUC 0.868）；Figure 4 为小提琴图（0–4 分，Mann–Whitney U 检验 P=3.2×10⁻⁶ → ****）+ 按分值层的表观校准曲线 + 决策曲线分析（DCA）。输出 600 dpi TIFF/PNG。

```python
# -*- coding: utf-8 -*-
"""用新二分类评分模型重绘 Figure 3 (2x2 ROC) 与 Figure 4 (小提琴+校准+DCA)"""
import numpy as np, pandas as pd, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from analysis_lib import logit_fit, auc_of, norm_sf

OUT = './'
dat = pd.read_excel(OUT + 'acom_data.xlsx', sheet_name='acom_data')
y = dat['rupture'].values.astype(float)
n = len(dat)
dat['AR_bin'] = (dat['AR'] > 1.6).astype(int)
dat['LSA_bin'] = (dat['LSA'] > 20).astype(int)

# 评分模型与新评分(1/2/1)
X = np.column_stack([np.ones(n), dat['HTN'], dat['AR_bin'], dat['LSA_bin']])
beta, cov, pr_model, _, _ = logit_fit(X, y)
lp = X @ beta
score = (1*dat['HTN'] + 2*dat['AR_bin'] + 1*dat['LSA_bin']).values.astype(float)
bs, cs, _, _, _ = logit_fit(np.column_stack([np.ones(n), score]), y)
a_, b_ = bs[0], bs[1]
pred_by_score = {s: 1/(1+np.exp(-(a_ + b_*s))) for s in range(5)}
p_score = np.array([pred_by_score[s] for s in score])

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['DejaVu Serif'],
    'axes.linewidth': 1.8, 'xtick.major.width': 1.8, 'ytick.major.width': 1.8,
    'xtick.major.size': 5, 'ytick.major.size': 5, 'font.size': 13})

def roc_points(yv, sv):
    order = np.argsort(-sv, kind='stable')
    ys = yv[order]; ss = sv[order]
    P, N = ys.sum(), len(ys) - ys.sum()
    tpr, fpr = [0.0], [0.0]
    tp = fp = 0
    i = 0
    while i < len(ys):
        j = i
        while j < len(ys) and ss[j] == ss[i]: j += 1
        tp += ys[i:j].sum(); fp += (j - i) - ys[i:j].sum()
        tpr.append(tp / P); fpr.append(fp / N)
        i = j
    return np.array(fpr), np.array(tpr)

def style_ax(ax):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(0, 1.02)
    ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_xticklabels(['0.0', '0.5', '1.0'], fontweight='bold')
    ax.set_yticklabels(['0.0', '0.5', '1.0'], fontweight='bold')
    ax.set_xlabel('1 - Specificity', fontweight='bold', fontsize=15)
    ax.set_ylabel('Sensitivity', fontweight='bold', fontsize=15)

# ============ Figure 3: 2x2 ROC ============
panels = [
    ('a', dat['LSA'].values.astype(float), '#e8000d', 'AUC=0.734'),
    ('b', dat['HTN'].values.astype(float), '#69a7e8', 'AUC=0.674'),
    ('c', dat['AR'].values.astype(float),  '#f5a54a', 'AUC=0.743'),
    ('d', lp,                              '#0f7a1d', 'AUC=0.868'),
]
fig = plt.figure(figsize=(11.0, 10.23))
for k, (lab, s, color, auctxt) in enumerate(panels):
    ax = fig.add_subplot(2, 2, k + 1)
    fpr, tpr = roc_points(y, s)
    print(f'panel {lab}: AUC check = {auc_of(y, s):.3f}  ({auctxt})')
    ax.plot([0, 1], [0, 1], linestyle=(0, (2, 2)), color='black', lw=0.9)
    ax.plot(fpr, tpr, color=color, lw=2.6, drawstyle='steps-post')
    style_ax(ax)
    ax.text(0.60, 0.47, auctxt, fontsize=13)
    ax.text(-0.18, 1.10, lab, transform=ax.transAxes,
            fontsize=26, fontweight='bold')
plt.tight_layout(pad=2.5)
plt.savefig(OUT + 'Figure3_new.png', dpi=600)
plt.savefig(OUT + 'Figure3_new.tiff', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
plt.close()

# ============ Figure 4: violin + calibration + DCA ============
# Mann-Whitney U (正态近似+结点校正)
g1 = score[y == 1]; g0 = score[y == 0]
n1, n0 = len(g1), len(g0)
allv = np.concatenate([g1, g0])
ranks = pd.Series(allv).rank().values
R1 = ranks[:n1].sum()
U1 = R1 - n1 * (n1 + 1) / 2
mu = n1 * n0 / 2
tie_counts = pd.Series(allv).value_counts().values
tie_term = np.sum(tie_counts ** 3 - tie_counts) / ((n1 + n0) * (n1 + n0 - 1))
sd = math.sqrt(n1 * n0 / 12 * ((n1 + n0 + 1) - tie_term))
z = (U1 - mu) / sd
p_mwu = 2 * norm_sf(z)
stars = '****' if p_mwu < 1e-4 else ('***' if p_mwu < 1e-3 else ('**' if p_mwu < 0.01 else ('*' if p_mwu < 0.05 else 'ns')))
print(f'Mann-Whitney: U={U1:.1f}, z={z:.3f}, P={p_mwu:.2e} -> {stars}')

fig = plt.figure(figsize=(14.1, 8.0))
gs = GridSpec(2, 2, width_ratios=[1, 1.15], hspace=0.55, wspace=0.28,
              left=0.07, right=0.97, top=0.93, bottom=0.09)

# --- (a) violin ---
axa = fig.add_subplot(gs[:, 0])
data_v = [g0, g1]
vp = axa.violinplot(data_v, positions=[0, 1], widths=0.7, showextrema=False, bw_method=0.45)
for body, color in zip(vp['bodies'], ['#E8A33D', '#3D4E8A']):
    body.set_facecolor(color); body.set_edgecolor('black')
    body.set_linewidth(1.8); body.set_alpha(1.0)
rng = np.random.default_rng(7)
for pos, g in [(0, g0), (1, g1)]:
    for val in sorted(set(g)):
        cnt = int(np.sum(g == val))
        xs = pos + (np.arange(cnt) - (cnt - 1) / 2) * 0.055
        axa.plot(xs, [val] * cnt, 'o', color='black', ms=5)
axa.set_xlim(-0.7, 1.7); axa.set_ylim(-1.2, 6.4)
axa.set_yticks(range(0, 6))
axa.set_yticklabels([str(i) for i in range(0, 6)], fontweight='bold', fontsize=15)
axa.set_xticks([0, 1])
axa.set_xticklabels(['Unruptured', 'Ruptured'], fontweight='bold', fontsize=19)
axa.set_ylabel('point', fontweight='bold', fontsize=21)
axa.spines['top'].set_visible(False); axa.spines['right'].set_visible(False)
axa.spines['left'].set_linewidth(2.4); axa.spines['bottom'].set_linewidth(2.4)
yb = 4.9
axa.plot([0, 0, 1, 1], [yb, yb + 0.25, yb + 0.25, yb], color='black', lw=2.2)
axa.text(0.5, yb + 0.35, stars, ha='center', fontsize=26, fontweight='bold')
axa.text(-0.16, 1.02, 'a', transform=axa.transAxes, fontsize=26, fontweight='bold')

# --- (b) calibration (apparent, by score level) ---
axb = fig.add_subplot(gs[0, 1])
lv = sorted(set(score))
pred_lv = [pred_by_score[s] for s in lv]
obs_lv = [y[score == s].mean() for s in lv]
axb.plot([0, 1], [0, 1], '--', color='black', lw=1.0)
axb.plot(pred_lv, obs_lv, '-', color='black', lw=1.6)
axb.plot(pred_lv, obs_lv, 'o', color='black', ms=5)
axb.set_xlim(0, 1.0); axb.set_ylim(0, 1.0)
axb.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axb.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
axb.set_xticklabels(['0%', '25%', '50%', '75%', '100%'])
axb.set_yticklabels(['0%', '25%', '50%', '75%', '100%'])
axb.set_xlabel('Predicted probability of rupture (%)', fontsize=12)
axb.set_ylabel('Observed rupture rate (%)', fontsize=12)
axb.set_title('Calibration curve for rupture status', fontsize=13)
axb.spines['top'].set_visible(False); axb.spines['right'].set_visible(False)
axb.text(-0.14, 1.12, 'b', transform=axb.transAxes, fontsize=26, fontweight='bold')

# --- (c) DCA ---
axc = fig.add_subplot(gs[1, 1])
pts_grid = np.linspace(0.01, 0.99, 197)
prev = y.mean()
nb_model, nb_all = [], []
for pt in pts_grid:
    pos = p_score >= pt
    tp = np.sum(y[pos] == 1) / n
    fp = np.sum(y[pos] == 0) / n
    nb_model.append(tp - fp * pt / (1 - pt))
    nb_all.append(prev - (1 - prev) * pt / (1 - pt))
axc.plot(pts_grid, nb_model, color='#d62728', lw=1.8, label='Predicted rupture probability')
axc.plot(pts_grid, nb_all, linestyle=':', color='#1f77b4', lw=1.8, label='Treat All')
axc.axhline(0, linestyle='--', color='#2ca02c', lw=1.6, label='Treat None')
axc.set_xlim(0, 1); axc.set_ylim(-0.1, 0.55)
axc.set_yticks([-0.1, 0, 0.1, 0.2, 0.3, 0.4, 0.5])
axc.set_xlabel('Threshold probability', fontsize=12)
axc.set_ylabel('Net Benefit', fontsize=12)
axc.set_title('Decision Curve Analysis (DCA): Net benefit across threshold probabilities', fontsize=12)
axc.legend(loc='upper right', fontsize=9, frameon=False)
axc.spines['top'].set_visible(False); axc.spines['right'].set_visible(False)
axc.text(-0.14, 1.12, 'c', transform=axc.transAxes, fontsize=26, fontweight='bold')

plt.savefig(OUT + 'Figure4_new.png', dpi=600)
plt.savefig(OUT + 'Figure4_new.tiff', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
plt.close()
print('saved Figure3_new / Figure4_new (png+tiff)')

```
