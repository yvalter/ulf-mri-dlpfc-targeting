"""Summary statistics for the MNI-coordinate targets (T1-T15). Usage: python3 analyze_results.py <results_dir/>"""
import pandas as pd, numpy as np
from scipy import stats
import sys; U=sys.argv[1] if len(sys.argv)>1 else 'results/'
ef=pd.read_csv(U+'efield_rigid-robust.csv'); tr=pd.read_csv(U+'targets_and_errors_rigid-robust.csv')
print('rows', len(ef), 'NaN any', ef.isna().any().any(), 'dup', ef.duplicated(['subject','target']).sum())
m=ef.merge(tr[['subject','target','error_mm']],on=['subject','target'],suffixes=('','_t'))
print('error_mm match max diff', (m.error_mm-m.error_mm_t).abs().max())
# recompute error from coords
tr['err_re']=np.linalg.norm(tr[['lf_x','lf_y','lf_z']].values-tr[['t3_x','t3_y','t3_z']].values,axis=1); print('recomputed err max diff',(tr.err_re-tr.error_mm).abs().max())
e=tr.error_mm
def d(x): return f"mean {x.mean():.2f} SD {x.std(ddof=1):.2f} median {x.median():.2f} IQR {x.quantile(.25):.2f}-{x.quantile(.75):.2f} P95 {x.quantile(.95):.2f} max {x.max():.2f}"
print('ERR', d(e))
print('frac >3mm %.3f >4mm %.3f >5mm %.3f'%((e>3).mean(),(e>4).mean(),(e>5).mean()))
sub=tr.groupby('subject').error_mm.agg(['mean','max']); print('per-subject mean range %.2f-%.2f, mean of means %.2f SD %.2f'%(sub['mean'].min(),sub['mean'].max(),sub['mean'].mean(),sub['mean'].std()))
print(sub.sort_values('mean').round(2).to_string())
# per target table
tt=tr.groupby('target').agg(x=('mni_x','first'),y=('mni_y','first'),z=('mni_z','first'),mean=('error_mm','mean'),sd=('error_mm','std'),median=('error_mm','median'),mx=('error_mm','max'))
ef['absd']=ef.E_diff_pct.abs()
te=ef.groupby('target').agg(E3=('E_3T_mean','mean'),E3sd=('E_3T_mean','std'),dpct=('E_diff_pct','mean'),dpsd=('E_diff_pct','std'),absd=('absd','mean'),absmax=('absd','max'),shift=('coil_centre_shift_mm','mean'))
T=tt.join(te); print(T.round(2).to_string())
print('E3T', d(ef.E_3T_mean), 'ELF', d(ef.E_LF_mean))
print('dE%', d(ef.E_diff_pct), 'P5 %.2f P95 %.2f'%(ef.E_diff_pct.quantile(.05),ef.E_diff_pct.quantile(.95)))
print('|dE%|', d(ef.absd), 'frac>1%% %.3f >2%% %.3f >5%% %.3f'%((ef.absd>1).mean(),(ef.absd>2).mean(),(ef.absd>5).mean()))
print('dE V/m', d(ef.E_diff), 'abs', d(ef.E_diff.abs()))
print('worst |dE%|'); print(ef.sort_values('absd',ascending=False).head(6)[['subject','target','error_mm','coil_centre_shift_mm','coil_angle_diff_deg','E_3T_mean','E_LF_mean','E_diff_pct']].to_string())
ps=ef.groupby('subject').agg(E3=('E_3T_mean','mean'),EL=('E_LF_mean','mean'),absd=('absd','mean'),dpct=('E_diff_pct','mean'),err=('error_mm','mean'))
w=stats.wilcoxon(ps.EL,ps.E3); print('Wilcoxon subj means EL vs E3', w, 'median diff %.4f'%(ps.EL-ps.E3).median(), 'mean pct %.3f'%ps.dpct.mean())
print('per-subject mean |dE%%| range %.2f-%.2f'%(ps.absd.min(),ps.absd.max()))
print('subject-level spearman err vs |dE%|', stats.spearmanr(ps.err,ps.absd))
for a,b in [('error_mm','absd'),('error_mm','coil_centre_shift_mm'),('coil_centre_shift_mm','absd'),('coil_angle_diff_deg','absd')]:
    print('spearman',a,b,stats.spearmanr(ef[a],ef[b]))
print('coil shift', d(ef.coil_centre_shift_mm), 'frac zero %.3f'%(ef.coil_centre_shift_mm==0).mean())
print('angle diff', d(ef.coil_angle_diff_deg))
print('snap dist', d(ef.snap_dist_mm), 'roi elements', d(ef.roi_n_elements.astype(float)), 'roi vol', d(ef.roi_volume_mm3))
print('ratio E_LF/E_3T min %.4f max %.4f'%((ef.E_LF_mean/ef.E_3T_mean).min(),(ef.E_LF_mean/ef.E_3T_mean).max()))
T.to_csv('per_target.csv'); ps.to_csv('per_subject.csv')
