from pathlib import Path
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
rng=np.random.default_rng(42)
n=40
ids=[f'SYN_{i+1:03d}' for i in range(2*n)]
groups=['A']*n+['B']*n
variants=[f'VAR_{i:02d}' for i in range(1,9)]
g=pd.DataFrame({'sample_id':ids})
for v in variants:
    g[v]=rng.binomial(2,.3,2*n).astype(float)
g[variants[0]]=np.r_[rng.binomial(2,.75,n),rng.binomial(2,.1,n)]
g[variants[6]]=0
g.loc[:30,variants[7]]=np.nan
g.loc[0,variants[2]]=np.nan
m=pd.DataFrame({'sample_id':ids,'group':groups})
a=pd.DataFrame({'variant_id':variants,'gene':[f'GENE_{i:02d}' for i in range(1,9)],'annotation':['synthetic_example']*8})
for name,table in [('genotypes',g),('metadata',m),('annotations',a)]:
    table.to_csv(out/f'synthetic_{name}.csv',index=False,lineterminator='\n')
