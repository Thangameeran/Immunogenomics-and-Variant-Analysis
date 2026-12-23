"""Exploratory diploid biallelic dosage QC and carrier association."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


def bh(p):
    p = np.asarray(p, dtype=float)
    if p.ndim != 1 or not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError('Invalid p-values')
    order = np.argsort(p)
    out = np.empty(len(p))
    if len(p):
        out[order] = np.minimum(1, np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p)+1))[::-1])[::-1])
    return out


def indexed(df, key):
    if key not in df or df[key].isna().any() or df[key].astype(str).str.strip().eq('').any() or df[key].duplicated().any():
        raise ValueError(f'Missing or duplicate {key}')
    return df.set_index(key)


def validate(genotypes, metadata, annotations):
    g = indexed(genotypes, 'sample_id')
    m = indexed(metadata, 'sample_id')
    a = indexed(annotations, 'variant_id')
    if not g.shape[1] or g.columns.duplicated().any() or set(g.index) != set(m.index):
        raise ValueError('Genotype/metadata mismatch')
    if set(g.columns) != set(a.index):
        raise ValueError('Annotation mismatch')
    if 'group' not in m or m.group.isna().any() or set(m.group) != {'A','B'}:
        raise ValueError('Exactly two groups A and B required')
    if not {'gene','annotation'}.issubset(a.columns) or a[['gene','annotation']].isna().any().any():
        raise ValueError('Missing annotation')
    g = g.apply(pd.to_numeric, errors='raise')
    if not (g.isna() | g.isin([0,1,2])).all().all():
        raise ValueError('Dosage must be 0, 1, 2 or missing')
    return g, m.loc[g.index], a.loc[g.columns].rename_axis("variant_id")


def frequency(x):
    x = x.dropna()
    n = len(x)
    alt = int(x.sum())
    return dict(called=n, alt_alleles=alt, ref_alleles=2*n-alt,
                alt_frequency=alt/(2*n) if n else np.nan,
                carriers=int((x>0).sum()))


def analyze(g, m, a, min_call_rate=.9, min_maf=.05, min_called=10):
    if not (0 <= min_call_rate <= 1 and 0 <= min_maf <= .5 and min_called >= 1):
        raise ValueError('Invalid QC thresholds')
    qc, frequencies, assoc = [], [], []
    for variant in g.columns:
        x = g[variant]
        f = frequency(x)
        rate = f['called']/len(x)
        af = f['alt_frequency']
        maf = min(af, 1-af) if np.isfinite(af) else np.nan
        per = {k:frequency(x[m.group.eq(k)]) for k in ['A','B']}
        passed = bool(rate >= min_call_rate and np.isfinite(maf) and maf >= min_maf and all(per[k]['called'] >= min_called for k in per))
        qc.append(dict(variant_id=variant, call_rate=rate, maf=maf, passed=passed, **f))
        for k, v in per.items():
            frequencies.append(dict(variant_id=variant, group=k, **v))
        if passed:
            aa, bb = per['A'], per['B']
            table = [[aa['carriers'], aa['called']-aa['carriers']], [bb['carriers'], bb['called']-bb['carriers']]]
            odds, p = fisher_exact(table, alternative='two-sided')
            assoc.append(dict(variant_id=variant, carriers_A=table[0][0], noncarriers_A=table[0][1], carriers_B=table[1][0], noncarriers_B=table[1][1], odds_ratio=odds, p_value=p))
    q = pd.DataFrame(qc).merge(a.reset_index(), on='variant_id', validate='one_to_one')
    f = pd.DataFrame(frequencies)
    r = pd.DataFrame(assoc, columns=['variant_id','carriers_A','noncarriers_A','carriers_B','noncarriers_B','odds_ratio','p_value'])
    r['q_value'] = bh(r.p_value)
    return q, f, r


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ['genotypes','metadata','annotations','out']:
        p.add_argument('--'+name, required=True)
    p.add_argument('--synthetic', action='store_true')
    p.add_argument('--min-call-rate', type=float, default=.9)
    p.add_argument('--min-maf', type=float, default=.05)
    p.add_argument('--min-called', type=int, default=10)
    args = p.parse_args()
    g,m,a = validate(*(pd.read_csv(getattr(args,n)) for n in ['genotypes','metadata','annotations']))
    q,f,r = analyze(g,m,a,args.min_call_rate,args.min_maf,args.min_called)
    out = Path(args.out); out.mkdir(parents=True,exist_ok=True)
    for name,table in [('variant_qc',q),('allele_frequencies',f),('carrier_associations',r)]:
        table.to_csv(out/(name+'.csv'),index=False,lineterminator='\n')
    summary = dict(samples=len(g), variants=len(q), variants_passing=int(q.passed.sum()), tested=len(r), fdr_below_0_05=int((r.q_value<.05).sum()), synthetic=args.synthetic)
    pd.DataFrame([summary]).to_csv(out/'summary.csv',index=False,lineterminator='\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
    pivot = f.pivot(index='variant_id',columns='group',values='alt_frequency')
    pivot.plot.bar(ax=axes[0],rot=45)
    axes[0].set(ylabel='Alternate allele frequency',xlabel='',ylim=(0,1),title='Frequency by group')
    if len(r):
        axes[1].bar(r.variant_id,-np.log10(np.maximum(r.q_value,1e-300)))
        axes[1].axhline(-np.log10(.05),ls='--',color='gray')
        axes[1].tick_params(axis='x',rotation=45)
    axes[1].set(ylabel='−log10(FDR)',title='Carrier association (Fisher test)')
    fig.suptitle('Synthetic genotype demonstration' if args.synthetic else 'Exploratory genotype summary')
    fig.savefig(out/'preview.png',dpi=160); plt.close(fig)
    print(summary)

if __name__ == '__main__':
    main()
