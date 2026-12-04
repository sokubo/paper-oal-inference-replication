#!/usr/bin/env python3
"""make_paper_tables5.py -- Paper 3, version 1.6 (2026-11-27; tables tbl-widened, tbl-arm and tbl-units-std and the
standardized arms of tbl-units-rhc added on 2026-11-29; the two columns of tbl-battery for the published rule with
its selection on standardized Y added on 2026-11-30; tbl-battery transposed with two least-squares rows, and tbl-ks
without the bold row and with two least-squares rows, on 2026-11-30 after the mock review): the tables of the paper and the numbers of its text,
computed from the output files of the Mac runs. Nothing is typed by hand: every table cell and every number in a
templated sentence comes from these files.

Sources (searched in the directories listed in the environment variable P3_OUT, separated by ':'; default:
output_mac1129, output_mac1127, output_mac1125 and output, relative to the folder of this script):
  battery5_table.csv, battery5_selection.csv   sim_battery5.R (main cells, boundary sequence)
  units5_table.csv, units5_selection.csv       units_check5.R (the units check; its c = 1 rows are the battery's
                                               replications, so the published-rule arms at c = 1 enter the battery tables)
  units3_rhc_table.csv                         apply_units3.R
  convergence5_table.md                        convergence_table5.R

Placeholders in text: ⟦fmt|src|cells|arm|measure⟧ or ⟦fmt|src|cells|arm|measure|range⟧.
  fmt      pct (x 100, one decimal), pct0 (x 100, no decimal), f1, f2, f3, int, sgn3 (signed, three decimals),
           sci (LaTeX m x 10^e)
  src      b   battery5_table.csv (measure = a row of its measure column)
           bs  battery5_selection.csv (measure = a column)
           u   units5_table.csv, cell written cell@scale (e.g. I@0.1); u1 = the same at scale 1
           us  units5_selection.csv, cell written cell@scale
           rhc units3_rhc_table.csv, cell = unit (hours, days, weeks), measure = a column
           app applications3_table.csv, tr01 applications3_trim01.csv: cell = s (30-day survival) or l (length of
               stay), measure = a column
  cells    one cell, or several separated by commas (then |range gives "lo to hi" and |min, |max one end)
  arm      one arm, arm1/arm2 for the ratio of the two arms' values, or several separated by commas (then the
           aggregate runs over all cells and arms)
  A minus sign is written as U+2212. An unknown placeholder, a missing value or a non-finite value stops the build.
Command line: python3 -I make_paper_tables5.py [table id ...]   prints the tables (all when no id is given).
"""
import math, os, re, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
# the output folders, relative to this script: output/ on the author's machine (analysis/output), the copies
# output_mac1129/, output_mac1127/ and output_mac1125/ in the working environment (the first folder that has a
# file wins); P3_OUT overrides
DIRS = [d if os.path.isabs(d) else os.path.join(HERE, d) for d in
        os.environ.get('P3_OUT', 'output_mac1129:output_mac1127:output_mac1125:output').split(':')]


def path(name):
    for d in DIRS:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f'{name} not found in {DIRS}')


def csv(name):
    return pd.read_csv(path(name), comment='#')


BT, BS = csv('battery5_table.csv'), csv('battery5_selection.csv')
UT, US = csv('units5_table.csv'), csv('units5_selection.csv')
RHC = csv('units3_rhc_table.csv')
APP, TR01 = csv('applications3_table.csv'), csv('applications3_trim01.csv')
APP_OUT = {'s': '30-day survival (risk difference)', 'l': 'length of stay (days)'}
BTW = BT.pivot_table(index=['cell', 'arm'], columns='measure', values='value', aggfunc='first')
BSI = BS.set_index(['cell', 'arm'])
UTW = UT.pivot_table(index=['cell', 'scale', 'arm'], columns='measure', values='value', aggfunc='first')
USI = US.set_index(['cell', 'scale', 'arm'])
RHCI = RHC.set_index(['unit', 'arm'])

MAIN = ['I', 'II', 'III', 'M', 'P1', 'P2', 'C', 'Bd', 'H', 'IV6', 'HE']
SCALES = [1e-3, 1e-2, 1e-1, 1.0, 1e1, 1e2, 1e3]
SCALE_LAB = ['$10^{-3}$', '$10^{-2}$', '$10^{-1}$', '1', '10', '$10^{2}$', '$10^{3}$']
CELL_LAB = {'I': 'I ($n{=}500, p{=}20$)', 'II': 'II ($n{=}200, p{=}50$)', 'III': 'III (local boundary)',
            'M': 'M (misspecified OM)', 'P1': 'P1 ($n{=}500, p{=}100$)', 'P2': 'P2 ($n{=}500, p{=}200$)',
            'C': 'C (AR(1) $\\rho{=}.5$)', 'Bd': 'Bd (bounded)', 'H': 'H (heteroscedastic)',
            'IV6': 'IV6 (six instruments)', 'HE': 'HE (effect heterogeneity)'}
ARM_LAB = {'oracle': 'oracle set', 'out_thr': 'OBS-thr', 'out_bic': 'OBS-bic', 'bch': 'BCH-DS',
           'trt_bic': 'treatment-only BIC', 'full': 'full set', 'oal_wamd': 'naive OAL selection',
           'oal_se': 'OAL selection, S&E rule', 'oal_ipw': 'naive OAL-IPW', 'oal_se_ipw': 'OAL-IPW, S&E rule',
           'goal_ipw': 'OAL-EN-IPW', 'ctmle': 'C-TMLE', 'oracle_ols': 'OLS, oracle set', 'ols_full': 'OLS, full set',
           'ols_pds': 'OLS, post-double-selection', 'ols_obs': 'OLS, OBS-thr set', 'oal_fix': 'fixed-tuning OAL arm',
           'out_thr_arm': 'arm-specific pilots', 'oal_ipw_std': 'naive OAL-IPW, standardized $Y$',
           'oal_se_ipw_std': 'OAL-IPW, S&E rule, standardized $Y$', 'oal_wamd_std': 'naive OAL selection, standardized $Y$',
           'oal_se_std': 'OAL selection, S&E rule, standardized $Y$'}
STD_ARMS = ['oal_ipw_std', 'oal_se_ipw_std', 'oal_wamd_std', 'oal_se_std']   # 2026-11-29: Y standardized before selection
UNITS_ARMS = ['oal_ipw', 'goal_ipw', 'oal_se_ipw', 'oal_wamd', 'oal_se']
FROM_UNITS = {'oal_se', 'oal_se_ipw', 'oal_se_std', 'oal_se_ipw_std'}   # arms that the battery did not run: taken from
                                        # the units check at c = 1 (the standardized arms are the same at every c)
NATIVE = {'oal_ipw', 'oal_se_ipw', 'goal_ipw', 'ctmle', 'oal_ipw_std', 'oal_se_ipw_std'}   # native (single) variance,
                                                                                       # reported in the emp slot
OLS = {'oracle_ols', 'ols_full', 'ols_pds', 'ols_obs'}             # classical SE in the emp slot, HC3 in the stk slot


def _num(x):
    if x is None or not isinstance(x, (int, float)) or not math.isfinite(float(x)):
        raise ValueError(f'non-finite value {x!r}')
    return float(x)


def bt(cell, arm, m):
    """battery table, or the units check at c = 1 for the arms the battery did not run"""
    if arm in FROM_UNITS:
        return UTW.loc[(cell, 1.0, arm), m]
    return BTW.loc[(cell, arm), m]


def bs(cell, arm, col):
    if arm in FROM_UNITS:
        r = USI.loc[(cell, 1.0, arm)]
        return r[col + '_ok'] if col + '_ok' in r.index else r[col]
    return BSI.loc[(cell, arm), col]


def flagged(cell, scale, arm):
    r = USI.loc[(cell, scale, arm)]
    return bool(r['flag_fails']) or bool(r['flag_degenerate'])


def _sci(v):
    """a positive number as LaTeX m x 10^e with one decimal in m"""
    e = math.floor(math.log10(abs(v))); m = v / 10 ** e
    if round(m, 1) >= 10:
        m, e = m / 10, e + 1
    return f'${m:.1f} \\times 10^{{{e}}}$'


def fmt(x, f):
    x = _num(x)
    if f == 'sci':
        return _sci(x)                                   # LaTeX math: keeps the ASCII minus of the exponent
    s = {'pct': lambda v: f'{100 * v:.1f}', 'pct0': lambda v: f'{100 * v:.0f}', 'f1': lambda v: f'{v:.1f}',
         'f2': lambda v: f'{v:.2f}', 'f3': lambda v: f'{v:.3f}', 'int': lambda v: f'{v:,.0f}',
         'sgn3': lambda v: f'{v:+.3f}', 'sci': lambda v: _sci(v), 'f4': lambda v: f'{v:.4f}'}[f](x)
    if s in ('-0.0', '-0.00', '-0.000', '-0.0000'):
        s = s[1:]
    return s.replace('-', '−')


def cell_value(src, cell, arm, m):
    def one(a):
        if src == 'b':
            return bt(cell, a, m)
        if src == 'bs':
            return bs(cell, a, m)
        if src in ('u', 'us', 'u1'):
            c, sc = (cell, 1.0) if src == 'u1' else (cell.split('@')[0], float(cell.split('@')[1]))
            return UTW.loc[(c, sc, a), m] if src in ('u', 'u1') else USI.loc[(c, sc, a)][m]
        if src == 'rhc':
            return RHCI.loc[(cell, a), m]
        if src in ('app', 'tr01'):
            d = APP if src == 'app' else TR01
            r = d[(d.outcome == APP_OUT[cell]) & (d.arm == a)]
            if len(r) != 1:
                raise KeyError((src, cell, a))
            return r.iloc[0][m]
        raise KeyError(src)
    if '/' in arm:
        a1, a2 = arm.split('/')
        return _num(one(a1)) / _num(one(a2))
    return one(arm)


PH = re.compile('⟦([^⟧]+)⟧')


def placeholder(spec):
    parts = spec.split('|')
    if len(parts) not in (5, 6):
        raise ValueError(f'bad placeholder {spec!r}')
    f, src, cells, arm, m = parts[:5]
    agg = parts[5] if len(parts) == 6 else None
    vals = [_num(cell_value(src, c, a, m)) for c in cells.split(',') for a in arm.split(',')]
    if agg is None:
        if len(vals) != 1:
            raise ValueError(f'several cells without an aggregate: {spec!r}')
        return fmt(vals[0], f)
    if agg == 'range':
        lo, hi = fmt(min(vals), f), fmt(max(vals), f)
        return lo if lo == hi else f'{lo} to {hi}'
    if agg in ('min', 'max'):
        return fmt(min(vals) if agg == 'min' else max(vals), f)
    raise ValueError(f'bad aggregate in {spec!r}')


def fill(text):
    out = PH.sub(lambda mt: placeholder(mt.group(1)), text)
    if '⟦' in out or '⟧' in out:
        raise ValueError('unmatched placeholder bracket')
    return out


# ----------------------------------------------------------------------------------------------------- tables
def row(cells):
    return '| ' + ' | '.join(cells) + ' |'


def dash_or(f, x):
    try:
        return fmt(x, f)
    except (ValueError, KeyError, TypeError):
        return '–'


# 2026-11-30 (SO's decision on point 1 of the mock review, V16_PLAN.md sections 10.12-10.13): tbl-battery transposed --
# one row per arm, one column per cell, the cells grouped by their relation to the theory (the separation cells, the two
# cells that violate (A0), the weak-signal stress tests, the local sequence III) -- with least squares on all covariates
# and after double selection added (their HC3 intervals: the stk slot of the least-squares arms)
BAT_CELLS = ['I', 'C', 'Bd', 'H', 'IV6', 'M', 'HE', 'II', 'P1', 'P2', 'III']
BAT_ROWS = [('out_thr', 'cov_stk', 'OBS-thr'), ('out_bic', 'cov_stk', 'OBS-bic'), ('bch', 'cov_stk', 'BCH-DS'),
            ('oal_se_std', 'cov_stk', 'S&E-rule selection, std. $Y$'),
            ('ols_full', 'cov_stk', 'OLS, full set'), ('ols_pds', 'cov_stk', 'OLS, post-double-selection'),
            ('oal_ipw', 'cov_emp', 'naive OAL-IPW'), ('oal_se_ipw', 'cov_emp', 'OAL-IPW, S&E rule'),
            ('oal_se_ipw_std', 'cov_emp', 'OAL-IPW, S&E rule, std. $Y$'), ('goal_ipw', 'cov_emp', 'OAL-EN-IPW'),
            ('ctmle', 'cov_emp', 'C-TMLE')]


def t_battery():
    if sorted(BAT_CELLS) != sorted(MAIN) or len(set(BAT_CELLS)) != len(MAIN):
        raise SystemExit('tbl-battery: the columns are not the main cells')
    for a, m, _ in BAT_ROWS:       # native pipelines: their single variance (emp slot); AIPW and least squares: stk slot
        if m != ('cov_emp' if a in NATIVE else 'cov_stk'):
            raise SystemExit(f'tbl-battery: {a} reads the wrong coverage column')
    L = ['| Arm | ' + ' | '.join(BAT_CELLS) + ' |', '|' + '---|' * (len(BAT_CELLS) + 1)]
    for a, m, lab in BAT_ROWS:
        v = []
        for c in BAT_CELLS:
            if a in FROM_UNITS and flagged(c, 1.0, a):
                raise SystemExit(f'{c}/{a}: flagged in the units check at c = 1')
            v.append(fmt(bt(c, a, m), 'pct'))
        if a == 'out_thr':
            lab, v = f'**{lab}**', [f'**{x}**' for x in v]
        L.append(row([lab] + v))
    return L


C1_ARMS = ['oracle', 'out_thr', 'out_bic', 'bch', 'trt_bic', 'full', 'oal_wamd', 'oal_se', 'oal_ipw', 'oal_se_ipw',
           'goal_ipw', 'ctmle', 'oracle_ols', 'ols_full', 'ols_pds', 'ols_obs']


def t_appC1():
    L = ['| Cell | Arm | bias | SD | RMSE | SE/SD emp | SE/SD stk | cov emp | cov stk | width stk |',
         '|---|---|---|---|---|---|---|---|---|---|']
    for c in MAIN:
        for a in C1_ARMS:
            if a == 'full' and c == 'P2':
                continue                                     # not run in P2 (a 201-parameter logistic refit on 400 obs.)
            two = a not in NATIVE                             # AIPW arms: emp and stk; OLS arms: classical and HC3
            L.append(row([c, ARM_LAB[a], fmt(bt(c, a, 'bias'), 'f3'), fmt(bt(c, a, 'emp_sd'), 'f3'),
                           fmt(bt(c, a, 'rmse'), 'f3'), fmt(bt(c, a, 'se_ratio_emp'), 'f2'),
                           fmt(bt(c, a, 'se_ratio_stk'), 'f2') if two else '–', fmt(bt(c, a, 'cov_emp'), 'pct'),
                           fmt(bt(c, a, 'cov_stk'), 'pct') if two else '–',
                           fmt(bt(c, a, 'width_stk'), 'f2') if two else '–']))
    return L


def t_appC1b():
    L = ['| Cell | Arm | mean size | P(superset of oracle) | P(boundary retained) | P(instruments excluded) | P(OAL arm would add) |',
         '|---|---|---|---|---|---|---|']
    for c in MAIN:
        for a in ['out_thr', 'out_bic', 'bch', 'trt_bic', 'oal_wamd', 'oal_se']:
            add = {'out_thr': ('oads_thr', 'p_oal_extra'), 'out_bic': ('oads_bic', 'p_oal_extra')}.get(a)
            L.append(row([c, ARM_LAB[a], fmt(bs(c, a, 'mean_size'), 'f1'),
                          fmt(bs(c, a, 'p_superset_oracle' if a not in FROM_UNITS else 'p_superset'), 'pct'),
                          fmt(bs(c, a, 'p_bdry_retained'), 'pct'), fmt(bs(c, a, 'p_iv_excluded'), 'pct'),
                          fmt(bs(c, add[0], add[1]), 'pct') if add else '–']))
    return L


def bcells():
    out = []
    for n in [500, 2000, 8000, 32000]:
        for k in ['1.50', '1.00', '0.50', '0.25']:
            out.append((n, k, f'B{n}_k{k}'))
    return out


def t_appC2():
    L = ['| $n$ | $\\kappa$ | $b_n$ | $b_n/\\bar t_n\\widehat{\\mathrm{se}}$ | ret. | bias | bias/SD | cov OR | cov OBS-thr | cov OBS-bic | cov BCH | cov OLS-PDS |',
         '|---|---|---|---|---|---|---|---|---|---|---|---|']
    for n, k, c in bcells():
        d = BT[BT.cell == c].design.iloc[0]
        bn = float(re.search(r'b_n=([0-9.]+)', d).group(1))
        thr = BSI.loc[(c, 'out_thr'), 'mean_thr_bdry']
        bias, sd = bt(c, 'out_thr', 'bias'), bt(c, 'out_thr', 'emp_sd')
        L.append(row([f'{n:,}', k.rstrip('0').rstrip('.') if k != '1.50' else '1.5', f'{bn:.3f}', fmt(bn / thr, 'f2'),
                      fmt(bs(c, 'out_thr', 'p_bdry_retained'), 'pct'), fmt(bias, 'f3'), fmt(bias / sd, 'f2'),
                      fmt(bt(c, 'oracle', 'cov_stk'), 'pct'), fmt(bt(c, 'out_thr', 'cov_stk'), 'pct'),
                      fmt(bt(c, 'out_bic', 'cov_stk'), 'pct'), fmt(bt(c, 'bch', 'cov_stk'), 'pct'),
                      fmt(bt(c, 'ols_pds', 'cov_emp'), 'pct')]))
    return L


def t_conv():
    lines = open(path('convergence5_table.md'), encoding='utf-8').read().splitlines()
    tab = [l for l in lines if l.startswith('|')]
    if len(tab) < 3:
        raise ValueError('convergence5_table.md: no table')
    return tab


def units_mark(cell, sc, arm):
    r = USI.loc[(cell, sc, arm)]
    return '^a^' if bool(r['flag_fails']) else ('^b^' if bool(r['flag_degenerate']) else '')


def t_units(measure, kind):
    """kind = 'table' (units5_table.csv measure) or 'sel' (units5_selection.csv column); 'sel' leaves out c = 1"""
    scs = SCALES if kind == 'table' else [s for s in SCALES if s != 1.0]
    labs = [SCALE_LAB[SCALES.index(s)] for s in scs]
    L = [row(['Cell', 'Arm'] + labs), '|' + '---|' * (2 + len(scs))]
    f = 'f3' if measure == 'rmse' else 'pct'
    for c in MAIN:
        for a in UNITS_ARMS:
            vals = []
            m = ('cov_emp' if a in NATIVE else 'cov_stk') if measure == 'cov' else measure   # as in the main table
            for s in scs:
                v = UTW.loc[(c, s, a), m] if kind == 'table' else USI.loc[(c, s, a)][m]
                vals.append(fmt(v, f) + units_mark(c, s, a))
            L.append(row([c, ARM_LAB[a]] + vals))
    return L


def t_units_rhc():
    L = ['| Unit | Arm | estimate (days) | SE emp | SE stk | 95% interval (stk) | mean size | $a$ chosen |',
         '|---|---|---|---|---|---|---|---|']
    for a in ['out_thr', 'out_bic', 'oal_ipw', 'oal_se_ipw', 'oal_wamd', 'oal_se']:
        for u in ['hours', 'days', 'weeks']:
            r = RHCI.loc[(u, a)]
            ipw = a in ('oal_ipw', 'oal_se_ipw')
            lo, hi = (r['lo_emp'], r['hi_emp']) if ipw else (r['lo_stk'], r['hi_stk'])
            L.append(row([u, ARM_LAB[a], fmt(r['estimate'], 'f3'), fmt(r['se_emp'], 'f3'),
                          '–' if ipw else fmt(r['se_stk'], 'f3'), f'[{fmt(lo, "f2")}, {fmt(hi, "f2")}]',
                          fmt(r['mean_size'], 'f1'), dash_or('f2', r['a_chosen'])]))
    for a in STD_ARMS:                     # 2026-11-29: the same in hours, days and weeks, so one row each
        rs = [RHCI.loc[(u, a)] for u in ['hours', 'days', 'weeks']]
        for x in ['estimate', 'se_emp', 'se_stk', 'lo_emp', 'hi_emp', 'lo_stk', 'hi_stk', 'mean_size', 'a_chosen']:
            v = [r[x] for r in rs]
            same = all(pd.isna(w) for w in v) or (not any(pd.isna(w) for w in v) and
                                                   max(v) - min(v) <= 1e-9 * max(1.0, abs(v[0])))
            if not same:
                raise SystemExit(f'{a}: {x} differs across the units of length of stay: {v}')
        r = rs[1]
        ipw = a in ('oal_ipw_std', 'oal_se_ipw_std')
        lo, hi = (r['lo_emp'], r['hi_emp']) if ipw else (r['lo_stk'], r['hi_stk'])
        L.append(row(['all', ARM_LAB[a], fmt(r['estimate'], 'f3'), fmt(r['se_emp'], 'f3'),
                      '–' if ipw else fmt(r['se_stk'], 'f3'), f'[{fmt(lo, "f2")}, {fmt(hi, "f2")}]',
                      fmt(r['mean_size'], 'f1'), dash_or('f2', r['a_chosen'])]))
    return L


def t_apps():
    # 9 columns: one row per pipeline; SE_1/SE_2 meaning by arm type is given in the caption.
    L = ['| Pipeline | Survival RD | SE~1~ | SE~2~ | $|\\hat S|$ | LOS (days) | SE~1~ | SE~2~ | $|\\hat S|$ |',
         '|---|---|---|---|---|---|---|---|---|']
    lab = [('full', 'Full set + AIPW'), ('oal_ipw', 'Naive OAL + Hajek IPW'), ('oal_wamd', 'Naive OAL selection + AIPW'),
           ('out_thr', 'OBS-thr + AIPW'), ('out_bic', 'OBS-bic + AIPW'), ('trt_bic', 'Treatment-only BIC + AIPW'),
           ('bch', 'BCH double selection + AIPW'), ('ols_full', 'OLS, full set'), ('ols_pds', 'OLS, post-double-selection'),
           ('ols_obs', 'OLS, OBS-thr set')]
    FOLD = {'oal_wamd', 'out_thr', 'out_bic', 'trt_bic', 'bch'}   # fold-mean set sizes (one decimal); others: one full-sample set
    for a, name in lab:
        cells = [name]
        for o, f in (('s', 'f4'), ('l', 'f3')):
            r = APP[(APP.outcome == APP_OUT[o]) & (APP.arm == a)].iloc[0]
            stk = '–' if a == 'oal_ipw' else fmt(r['se_stk'], f)
            ms = float(r['mean_size'])
            if a in FOLD:
                size = fmt(ms, 'f1')
            else:
                if not ms.is_integer():
                    raise SystemExit(f'non-integer full-sample set size for {a}/{o}: {ms}')
                size = fmt(ms, 'int')
            cells += [fmt(r['estimate'], f), fmt(r['se_emp'], f), stk, size]
        if a == 'out_thr':
            cells = [f'**{c}**' for c in cells]
        L.append(row(cells))
    return L


def t_ks():
    # 2026-11-30 (SO's decision on point 4 of the mock review): OBS-thr is no longer set in bold or labelled as proposed,
    # and least squares on all covariates and after double selection are added (HC3 intervals: the stk slot)
    g = lambda a, c: APP[(APP.outcome == APP_OUT['l']) & (APP.arm == a)].iloc[0][c]
    iv = lambda lo, hi: f'[{fmt(lo, "f2")}, {fmt(hi, "f2")}]'
    return ['| Pipeline | LOS effect (days) | 95% CI | Interval status |', '|---|---|---|---|',
            '| Outcome-adaptive DML as published [@kabata2023, Table 3] | 3.93 | [0.63, 7.24] | no established uniform post-selection coverage guarantee |',
            f"| Naive OAL + Hajek IPW (our run) | {fmt(g('oal_ipw', 'estimate'), 'f2')} | {iv(g('oal_ipw', 'lo_emp'), g('oal_ipw', 'hi_emp'))} | naive |",
            f"| OBS-thr + AIPW | {fmt(g('out_thr', 'estimate'), 'f2')} | {iv(g('out_thr', 'lo_stk'), g('out_thr', 'hi_stk'))} | stacked sandwich; the form of Theorem 2, whose separation and design conditions are assumed, not verified |",
            f"| OBS-thr, widened, $c_B = 1$ (Thm. 3) | {fmt(g('out_thr', 'estimate'), 'f2')} | {iv(g('out_thr', 'lo_w1'), g('out_thr', 'hi_w1'))} | sensitivity interval; the stability condition of Theorem 3 is not verified |",
            f"| BCH double selection + AIPW | {fmt(g('bch', 'estimate'), 'f2')} | {iv(g('bch', 'lo_stk'), g('bch', 'hi_stk'))} | stacked sandwich; treatment-driven union, no separation condition, its own identification and estimation assumptions |",
            f"| OLS, full set | {fmt(g('ols_full', 'estimate'), 'f2')} | {iv(g('ols_full', 'lo_stk'), g('ols_full', 'hi_stk'))} | HC3; no selection; requires the linear, constant-effect outcome model |",
            f"| OLS, post-double-selection | {fmt(g('ols_pds', 'estimate'), 'f2')} | {iv(g('ols_pds', 'lo_stk'), g('ols_pds', 'hi_stk'))} | HC3; the estimator of @bch2014, which requires a constant effect in a partially linear model |"]


# ----------------------------------------------------------------------------- tables added on 2026-11-29
WID_CELLS = MAIN + ['EM']                       # EM: effect modification that the pooled pilot misses (Web Appendix C)
ARM_CELLS = [c for c in MAIN if c != 'P2']      # the arm-specific pilots are not run in P2


def t_widened():
    """OBS-thr: widened intervals with the critical values 1.96 + c_B (Theorem 3) and cv(c_B) (Corollary 3'')"""
    L = ['| Cell | bias/SE | $z{+}1$ | cv(1) | $z{+}2$ | cv(2) | width, $z{+}1$ / oracle |',
         '|---|---|---|---|---|---|---|']
    for c in WID_CELLS:
        L.append(row([c, fmt(abs(bt(c, 'out_thr', 'bias')) / bt(c, 'out_thr', 'mean_se_stk'), 'f2')] +
                     [fmt(bt(c, 'out_thr', m), 'pct') for m in ['cov_w1_stk', 'cov_w1cv_stk', 'cov_w2_stk', 'cov_w2cv_stk']] +
                     [fmt(bt(c, 'out_thr', 'width_w1_stk') / bt(c, 'oracle', 'width_stk'), 'f2')]))
    return L


def t_arm():
    """the thresholded rule with the pooled pilot (OBS-thr) and with arm-specific pilots; the oracle set and BCH in EM"""
    L = ['| Cell | Arm | bias | RMSE | cov stk | mean size | P(superset of oracle) | P(boundary retained) | P(instruments excluded) |',
         '|---|---|---|---|---|---|---|---|---|']
    lab = {'out_thr': 'OBS-thr (pooled)', 'out_thr_arm': 'arm-specific pilots', 'oracle': 'oracle set', 'bch': 'BCH-DS'}
    for c in ARM_CELLS + ['EM']:
        for a in (['out_thr', 'out_thr_arm'] + (['oracle', 'bch'] if c == 'EM' else [])):
            L.append(row([c, lab[a], fmt(bt(c, a, 'bias'), 'f3'), fmt(bt(c, a, 'rmse'), 'f3'), fmt(bt(c, a, 'cov_stk'), 'pct'),
                          fmt(bs(c, a, 'mean_size'), 'f1'), fmt(bs(c, a, 'p_superset_oracle'), 'pct'),
                          fmt(bs(c, a, 'p_bdry_retained'), 'pct'), fmt(bs(c, a, 'p_iv_excluded'), 'pct')]))
    return L


def t_units_std():
    """the practitioner arms with Y standardized before the selection (their coverage is the same at every factor c)"""
    L = ['| Cell | naive OAL-IPW | OAL-IPW, S&E rule | naive OAL selection | OAL selection, S&E rule | OBS-thr | S&E selection: mean size | S&E selection: P(boundary retained) | S&E selection: RMSE / OBS-thr |',
         '|---|---|---|---|---|---|---|---|---|']
    for c in MAIN:
        v = []
        for a in STD_ARMS:
            m = 'cov_emp' if a in ('oal_ipw_std', 'oal_se_ipw_std') else 'cov_stk'
            if len({round(float(UTW.loc[(c, s, a), m]), 12) for s in SCALES}) != 1:
                raise SystemExit(f'{c}/{a}: coverage differs across the factors c')
            if flagged(c, 1.0, a):
                raise SystemExit(f'{c}/{a}: flagged')
            v.append(fmt(UTW.loc[(c, 1.0, a), m], 'pct'))
        r = USI.loc[(c, 1.0, 'oal_se_std')]
        v += [fmt(bt(c, 'out_thr', 'cov_stk'), 'pct'), fmt(r['mean_size_ok'], 'f1'), fmt(r['p_bdry_retained_ok'], 'pct'),
              fmt(UTW.loc[(c, 1.0, 'oal_se_std'), 'rmse'] / bt(c, 'out_thr', 'rmse'), 'f2')]
        L.append(row([c] + v))
    return L


def tables():
    return {'tbl-battery': t_battery(), 'tbl-appC1': t_appC1(), 'tbl-appC1b': t_appC1b(), 'tbl-appC2': t_appC2(),
            'tbl-conv': t_conv(), 'tbl-units-cov': t_units('cov', 'table'), 'tbl-units-set': t_units('p_set_differs', 'sel'),
            'tbl-units-rmse': t_units('rmse', 'table'), 'tbl-units-rhc': t_units_rhc(), 'tbl-apps': t_apps(), 'tbl-ks': t_ks(),
            'tbl-widened': t_widened(), 'tbl-arm': t_arm(), 'tbl-units-std': t_units_std()}


if __name__ == '__main__':
    T = tables()
    for k in (sys.argv[1:] or list(T)):
        print(f'\n### {k}\n' + '\n'.join(T[k]))
