"""Select candidate elements at the FGFR4 and PTH1R loci and write ``element_criteria.tsv``.

Four criteria, independent of methylation and H3K27ac:

  c1  ENCODE cCRE registry class is enhancer-like
  c2  accessible in adult left ventricle DNase in >= 5 biosamples
  c3  H3K4me1 >= 1.0 in adult left ventricle (window median ~0.16)
  c4  linked to the focal gene by scE2G (>= 4 of 89 cell types) or by
      ENCODE-rE2G / the ENCODE E2G heart sets

Conservation is not a criterion. H3K27ac, the H3K4me1/H3K27ac ratio and per-CpG
methylation in sorted cardiomyocytes and heart fibroblasts are measured on the
selected set, not used to select it.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import pandas as pd, numpy as np, re

C = str(DERIVED)
K4_MIN, DNASE_MIN, SCE2G_NCT_MIN = 1.0, 5, 4


def frac(v):
    m = re.match(r'\s*(\d+)\s*/\s*(\d+)', str(v))
    return (int(m.group(1)), int(m.group(2))) if m else (0, 0)


def re2g(v):
    """'23/23 max0.99' or '16/23' -> (n, total, max_or_nan)."""
    s = str(v)
    m = re.match(r'\s*(\d+)\s*/\s*(\d+)(?:\s*max\s*([0-9.]+))?', s)
    if not m:
        return 0, 0, np.nan
    return int(m.group(1)), int(m.group(2)), float(m.group(3)) if m.group(3) else np.nan


def signal_reader(npz):
    d = np.load(npz, allow_pickle=True)
    lab = [str(x) for x in d['labels']]
    sig = d['signal']
    x = np.linspace(int(d['start']), int(d['end']), int(d['nbins']))

    def at(track, a, b):
        m = (x >= a) & (x <= b)
        return float(np.nanmean(np.nan_to_num(sig[lab.index(track)])[m])) if m.sum() else np.nan
    return at, int(d['start']), int(d['end'])


M = np.load(f'{DERIVED}/methylation_sorted.npz', allow_pickle=True)


def meth(locus, a, b, cell):
    pos, val = M[f'{locus}|{cell}|pos'], M[f'{locus}|{cell}|val']
    k = (pos >= a) & (pos <= b)
    return (float(val[k].mean()) if k.sum() else np.nan), int(k.sum())


rows = []

# ------------------------------- FGFR4 -------------------------------
at, LO, HI = signal_reader(f'{DERIVED}/tracks_fgfr4.npz')
E = pd.read_csv(str(CONFIG / 'elements_fgfr4_annotated.tsv'), sep='\t')
for _, r in E.iterrows():
    a, b = int(r.start), int(r.end)
    if b <= LO or a >= HI:
        continue
    dn, _ = frac(r.ventricle_adult_DNase)
    rf, rfT, _ = re2g(r.rE2G_fetal_heart)
    ra, raT, _ = re2g(r.rE2G_adult_heart)
    sc = str(r['scE2G_fetal_FGFR4(max,n_celltypes/89)']).split(',')
    try:
        sc_s, sc_n = float(sc[0]), int(float(sc[1]))
    except Exception:
        sc_s, sc_n = np.nan, 0
    ccre = str(r.cCRE_combined)
    k4, ac = at('H3K4me1  left ventricle', a, b), at('H3K27ac  left ventricle', a, b)
    mc, nc = meth('FGFR4', a, b, 'Cardiomyocyte')
    mf, _n = meth('FGFR4', a, b, 'Heart fibroblast')
    rows.append(dict(
        locus='FGFR4', element=r.element, start=a, end=b,
        cCRE=ccre if ccre != 'nan' else 'none',
        DNase_n=dn, DNase_total=24, H3K4me1=k4, H3K27ac=ac,
        scE2G_nct=sc_n, link_other_n=max(ra, rf), link_other_total=raT or rfT,
        link_other_label='ENCODE-rE2G heart',
        TF_n=0 if str(r.TF_ChIP_heart_relevant_cells) == 'nan'
             else len([t for t in str(r.TF_ChIP_heart_relevant_cells).split(';') if t.strip()]),
        mCpG_CM=mc, mCpG_FB=mf, nCpG=nc))

# ------------------------------- PTH1R -------------------------------
at, LO, HI = signal_reader(f'{DERIVED}/tracks_pth1r.npz')
Q = pd.read_csv(str(CONFIG / 'elements_pth1r_annotated.tsv'), sep='\t')
for _, r in Q.iterrows():
    a, b = int(r.start), int(r.end)
    if b <= LO or a >= HI:
        continue
    dn, dnT = frac(r.ventricle_DNase)
    ccre = str(r.cCRE4_classes)
    try:
        sc_n = int(float(r.n_celltypes_of_89))
    except Exception:
        sc_n = 0
    try:
        e1n = int(float(r.e1_n_sets_support))
    except Exception:
        e1n = 0
    k4, ac = at('H3K4me1  left ventricle', a, b), at('H3K27ac  left ventricle', a, b)
    mc, nc = meth('PTH1R', a, b, 'Cardiomyocyte')
    mf, _n = meth('PTH1R', a, b, 'Heart fibroblast')
    rows.append(dict(
        locus='PTH1R', element=r.element, start=a, end=b,
        cCRE=ccre if ccre != 'nan' else 'none',
        DNase_n=dn, DNase_total=dnT or 21, H3K4me1=k4, H3K27ac=ac,
        scE2G_nct=sc_n, link_other_n=e1n, link_other_total=3,
        link_other_label='ENCODE E2G heart sets',
        TF_n=int(r.n_TF_factors) if pd.notna(r.n_TF_factors) else 0,
        mCpG_CM=mc, mCpG_FB=mf, nCpG=nc))

K = pd.DataFrame(rows)
K['mCpG_diff'] = K.mCpG_CM - K.mCpG_FB
K['me1_over_ac'] = K.H3K4me1 / K.H3K27ac.clip(lower=1e-6)
K['c1_cCRE_enhancer'] = K.cCRE.str.contains(r'enh|ELS', case=False, regex=True)
K['c2_accessible'] = K.DNase_n >= DNASE_MIN
K['c3_H3K4me1'] = K.H3K4me1 >= K4_MIN
K['c4_linked'] = (K.scE2G_nct >= SCE2G_NCT_MIN) | (K.link_other_n >= 1)
CRIT = ['c1_cCRE_enhancer', 'c2_accessible', 'c3_H3K4me1', 'c4_linked']
K['n_criteria'] = K[CRIT].sum(axis=1)
K['candidate'] = K.n_criteria == 4
K['primed'] = K.candidate & (K.me1_over_ac >= 1.0)
K.to_csv(f'{DERIVED}/element_criteria.tsv', sep='\t', index=False)

if __name__ == '__main__':
    for loc in ['FGFR4', 'PTH1R']:
        s = K[K.locus == loc]
        print(f"=== {loc}: {len(s)} elements in window, {int(s.candidate.sum())} candidates ===")
        print(s[['element', 'cCRE', 'DNase_n', 'H3K4me1', 'scE2G_nct', 'link_other_n']
                + CRIT + ['n_criteria', 'candidate', 'H3K27ac', 'me1_over_ac', 'mCpG_diff', 'nCpG']]
              .round(3).to_string(index=False, max_colwidth=26))
        c = s[s.candidate]
        print(f"  candidates: {list(c.element)}")
        print(f"  of those, primed (H3K4me1 > H3K27ac): {list(c[c.primed].element)}")
        print(f"  of those, mCpG_diff >= 0.5: {list(c[c.mCpG_diff >= 0.5].element)}\n")
