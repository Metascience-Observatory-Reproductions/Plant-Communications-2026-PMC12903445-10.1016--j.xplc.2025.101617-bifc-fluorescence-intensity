"""Same base + b*draw search for Figure 4 columns D and G (the columns the uniform search did not explain),
with 1-8 base rows, seeds 0-59, tolerance 6e-4.
Usage: python search_base_noise_fig4.py ../sources/mmc2.xlsx > search_base_noise_fig4.txt"""
import sys
import openpyxl, numpy as np
wb=openpyxl.load_workbook(sys.argv[1],data_only=True)
ws=wb['Figure 4']
specs={}
for L in 'DG':
    specs[f'4B_{L}']=[ws[f'{L}{r}'].value for r in range(6,36)]; specs[f'4G_{L}']=[ws[f'{L}{r}'].value for r in range(61,81)]
BS=[0.01,0.02,0.025,0.03,0.04,0.05,0.06,0.07,0.075,0.08,0.1,0.12,0.15,0.2,0.25,0.3,0.4,0.5,0.6,0.8,1.0]
for name,v in specs.items():
  v=np.array(v,float)
  for nb in range(1,9):
    bases=np.unique(v[:nb]); tail=v[nb:]; m=len(tail)
    for kind in ('normal','uniform'):
      for s in range(0,60):
        rs=np.random.RandomState(s); st=rs.standard_normal(200) if kind=='normal' else rs.random_sample(200)
        W=np.lib.stride_tricks.sliding_window_view(st,m)
        for b in BS:
            hit=np.zeros(W.shape,bool)
            for base in bases: hit|=np.abs(base+b*W-tail)<6e-4
            c=hit.sum(1); k=int(c.argmax())
            if c[k]>=0.6*m and c[k]>=8: print(name,nb,kind,s,k,b,c[k],m,flush=True)
