"""Round-number grid search on the Figure 4 columns: uniform/normal numpy_legacy streams, seeds 0-59,
offsets 0-199, a in steps of 0.05, b in a short list; counts cells with round(a + b*draw, 3) == published.
Usage: python search_uniform_grid.py ../sources/mmc2.xlsx > search_uniform_grid.txt"""
import sys
import openpyxl, numpy as np
wb=openpyxl.load_workbook(sys.argv[1],data_only=True)
ws=wb['Figure 4']
cols={}
for L in 'DEFGHI':
    cols[f'4B_{L}']=np.array([ws[f'{L}{r}'].value for r in range(6,36)],float)
    cols[f'4G_{L}']=np.array([ws[f'{L}{r}'].value for r in range(61,81)],float)
A=np.round(np.arange(0.0,3.5,0.05),2); B=np.array([0.1,0.2,0.25,0.3,0.4,0.5,0.6,0.7,0.8,1.0,1.2,1.5,2.0])
res=[]
for kind in ('uniform','normal'):
  for s in range(0,60):
    rs=np.random.RandomState(s)
    st=rs.random_sample(300) if kind=='uniform' else rs.standard_normal(300)
    for h,v in cols.items():
        n=len(v)
        W=np.lib.stride_tricks.sliding_window_view(st,n)[:200]   # (200,n)
        if kind=='normal':
            Bn=np.array([0.05,0.1,0.2,0.3,0.5,1,2,5])
        else: Bn=B
        # val = a + b*W ; compare rounded
        for b in Bn:
            for a in (A if kind=='uniform' else np.round(np.arange(0.1,3.0,0.05),2)):
                g=np.round(a+b*W,3)
                m=(np.abs(g-v)<1e-9).sum(1)
                i=int(m.argmax())
                if m[i]>=8: res.append((int(m[i]),h,kind,s,i,a,b,n))
res.sort(reverse=True)
for r in res[:30]: print(r)
