"""Search for 'one of the first rows' values + b * draw' in the Figure 1 / Supplemental Figure 10 / Figure 4
columns: numpy_legacy normal and uniform streams, seeds 0-299, every offset, a list of scales b; reports
windows where >= 6 (and >= 50 %) of the later rows equal base + b*draw within 6e-5 (first 6 rows as bases).
Usage: python search_base_noise.py ../sources/mmc2.xlsx > search_base_noise.txt"""
import sys
import openpyxl, numpy as np
wb=openpyxl.load_workbook(sys.argv[1],data_only=True)
specs={}
ws=wb['Figure 1']
for L in 'DEJKPQ': specs[f'F1_{L}']=[ws[f'{L}{r}'].value for r in range(15,45)]
ws=wb['Supplemental Figure 10']
for L in 'GH': specs[f'S10_{L}']=[ws[f'{L}{r}'].value for r in range(15,45)]
ws=wb['Figure 4']
for L in 'DG': specs[f'4B_{L}']=[ws[f'{L}{r}'].value for r in range(6,36)]; specs[f'4G_{L}']=[ws[f'{L}{r}'].value for r in range(61,81)]
BS=[0.01,0.02,0.025,0.03,0.04,0.05,0.06,0.07,0.075,0.08,0.1,0.12,0.15,0.2,0.25,0.3,0.4,0.5,0.6,0.7,0.75,0.8,1.0,1.2,1.25,1.5,2.0,2.5,3.0,4.0,5.0,6.0,8.0,10.0]
def run(name,v,nbase):
    v=np.array(v,float); n=len(v)
    bases=np.unique(v[:nbase]); tail=v[nbase:]
    m=len(tail)
    for kind in ('normal','uniform'):
        for s in range(0,300):
            rs=np.random.RandomState(s)
            st=rs.standard_normal(330) if kind=='normal' else rs.random_sample(330)
            W=np.lib.stride_tricks.sliding_window_view(st,m)
            for b in BS:
                BW=b*W
                cnt=np.zeros(len(W),int)
                hit=np.zeros(W.shape,bool)
                for base in bases:
                    hit|=np.abs(base+BW-tail)<6e-5
                cnt=hit.sum(1)
                k=int(cnt.argmax())
                if cnt[k]>=max(6,0.5*m): print(name,kind,s,k,b,cnt[k],m,flush=True)
for name,v in specs.items():
    for nb in (6,):
        run(name,v,nb)
