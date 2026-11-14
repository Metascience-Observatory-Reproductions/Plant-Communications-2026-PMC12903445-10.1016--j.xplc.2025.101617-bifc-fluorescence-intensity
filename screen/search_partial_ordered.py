"""Partial-match scan of screen/columns.csv: for every column run and each seed 0-1200, test the
numpy_legacy normal and uniform streams at every offset, keep windows where an outlier-robust affine
fit makes >= 10 cells (and >= 30 %) equal to a + b*draw at their printed precision.
Usage: python search_partial_ordered.py columns.csv > search_partial_ordered.txt"""
import csv, numpy as np, sys
rows=list(csv.reader(open(sys.argv[1],encoding='utf-8')))
hdr=rows[0]; data=rows[1:]
cols={}
for j,h in enumerate(hdr):
    v=[float(r[j]) for r in data if r[j]!='']
    cols[h]=np.array(v)
SEEDS=range(0,1201); N=360
def tolv(v):
    t=[]
    for x in v:
        r=repr(float(x)); d=len(r.split('.')[1]) if '.' in r and 'e' not in r else 0
        t.append(0.5*10**-min(d,4)*1.02+1e-9)
    return np.array(t)
TOL={h:tolv(v) for h,v in cols.items()}
def robust(x,v):
    # trimmed iterative LS
    keep=np.ones(len(v),bool)
    for _ in range(6):
        if keep.sum()<6: return None
        b,a=np.polyfit(x[keep],v[keep],1)
        r=np.abs(a+b*x-v)
        thr=max(0.0011*max(1,np.abs(v).max()/10)*0+0.0006, 0)
        new=r<np.sort(r)[max(5,int(0.6*len(v)))-1]*1.0+1e-12
        if (new==keep).all(): break
        keep=new
    return a,b,r
out=[]
for kind in ('normal','uniform'):
    for s in SEEDS:
        rs=np.random.RandomState(s)
        st=rs.standard_normal(N) if kind=='normal' else rs.random_sample(N)
        for h,v in cols.items():
            if h.endswith('_skip1'): continue
            n=len(v)
            if n<8 or np.ptp(v)==0: continue
            w=np.lib.stride_tricks.sliding_window_view(st,n)
            wc=w-w.mean(1,keepdims=True); vc=v-v.mean()
            c=(wc@vc)/np.sqrt((wc**2).sum(1)*(vc**2).sum()+1e-300)
            for i in np.where(np.abs(c)>0.55)[0]:
                x=w[i]
                res=robust(x,v)
                if res is None: continue
                a,b,r=res
                nm=int((r<TOL[h]).sum())
                if nm>=10 and nm>=0.3*n:
                    out.append((nm,h,kind,s,int(i),round(a,4),round(b,4),n))
out.sort(reverse=True)
for o in out[:60]: print(o)
