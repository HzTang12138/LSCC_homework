"""V4 数值复现与教学版绘图。python run_analysis.py --step 1 ... 6，默认全部。"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'output'; OUT.mkdir(exist_ok=True)
SAMPLES=['10084','15041','12030','71061']
BANDS={415:40,750:10,900:20,950:30,1000:30}
REF=dict(zip(SAMPLES,[(15.5,8.3,67),(15.2,2.03,66),(17.6,3.74,12),(18.5,9.48,9)]))
METHODS=['point','Gaussian','rectangular']; METRICS=['FeO','TiO2','OMAT','IsFeO']; LABELS=['FeO','TiO₂','OMAT','Iₛ/FeO']
R_COLS=[f'R{b}' for b in BANDS]
# 兼容 NumPy 1.x 与 2.x
integrate=np.trapezoid if hasattr(np,'trapezoid') else np.trapz

def save(fig,name):
    fig.tight_layout(); fig.savefig(OUT/f'{name}.png',dpi=180,bbox_inches='tight'); plt.close(fig)

def step1():
    """读取数据：Tab 分隔，统一选择 20–45 µm 粒径。"""
    spectra={}; qc=[]
    for s in SAMPLES:
        d=pd.read_csv(ROOT/'data'/f'{s}Kdata.txt',sep='\t')
        w=d['Wavelength'].to_numpy(); r=d[f'{s}_20-45'].to_numpy()
        assert len(w)==461 and np.all(np.diff(w)==5) and np.isfinite(r).all()
        spectra[s]=(w,r); qc.append([s,len(w),w.min(),w.max(),np.diff(w).min(),int(np.isnan(r).sum())])
    pd.DataFrame(qc,columns=['sample','n','min_nm','max_nm','step_nm','missing']).to_csv(OUT/'quality_control.csv',index=False)
    pd.DataFrame({'wavelength_nm':spectra[SAMPLES[0]][0],**{s:spectra[s][1] for s in SAMPLES}}).to_csv(OUT/'spectra.csv',index=False)
    print('Step 1: four spectra validated'); return spectra

def step2(spectra):
    """绘制完整光谱，检查五个中心波长。"""
    fig,ax=plt.subplots(figsize=(9,4.5))
    for s,(w,r) in spectra.items(): ax.plot(w,r,label=s)
    for c in BANDS: ax.axvline(c,ls=':',color='gray',alpha=.5)
    ax.set(xlabel='Wavelength (nm)',ylabel='Reflectance'); ax.legend(); save(fig,'spectra')
    print('Step 2: spectra plotted')

def response(x,c,b,method):
    if method=='Gaussian': return np.exp(-.5*((x-c)/(b/np.sqrt(8*np.log(2))))**2)
    return (np.abs(x-c)<=b/2).astype(float)

def sample_band(w,r,c,b,method):
    """中心点 / 高斯加权积分 / 矩形积分，分母为权重积分。"""
    if method=='point': return np.interp(c,w,r)
    if method=='rectangular':
        lo,hi=c-b/2,c+b/2
        x=np.r_[lo,w[(w>lo)&(w<hi)],hi]; y=np.interp(x,w,r)
        weights=np.ones_like(x)
    else:
        x=w; y=r; weights=response(x,c,b,method)
    return integrate(y*weights,x)/integrate(weights,x)

def step3(spectra):
    rows=[]
    for s,(w,r) in spectra.items():
        for m in METHODS:
            rows.append({'sample':s,'method':m,**{f'R{c}':sample_band(w,r,c,b,m) for c,b in BANDS.items()}})
    df=pd.DataFrame(rows); df.to_csv(OUT/'band_reflectance.csv',index=False)
    x=np.linspace(730,770,801); fig,axs=plt.subplots(1,3,figsize=(11,3),sharey=True)
    axs[0].vlines(750,0,1); axs[0].scatter([750],[1]); axs[0].set_title('Point')
    for ax,m in zip(axs[1:],METHODS[1:]): ax.plot(x,response(x,750,10,m)); ax.set_title(m)
    for ax in axs: ax.set(xlabel='Wavelength (nm)',ylim=(-.03,1.1),xlim=(730,770))
    axs[0].set_ylabel('Relative weight'); save(fig,'methods')
    fig,axs=plt.subplots(2,1,figsize=(9,5),sharex=True)
    for ax,m in zip(axs,METHODS[1:]):
        for c,b in BANDS.items():
            x=np.linspace(c-3*b,c+3*b,1201); ax.plot(x,response(x,c,b,m),label=str(c))
        ax.set_ylabel(m+' weight')
    axs[0].legend(ncol=5); axs[1].set_xlabel('Wavelength (nm)'); save(fig,'bands')
    w,r=spectra['10084']; mask=(w>=745)&(w<=755); x=w[mask]; y=r[mask]
    fig,ax=plt.subplots(); ax.plot(x,y,'o-'); ax.axhline(sample_band(w,r,750,10,'rectangular'),ls='--',label='Band mean'); ax.set(xlabel='Wavelength (nm)',ylabel='Reflectance'); ax.legend(); save(fig,'trapezoid')
    print('Step 3: 12 band sets calculated'); return df

def step4(df):
    """Lucey + Pieters；反射率为小数，Is/FeO 回归使用百分数。"""
    rows=[]
    for a in df.to_dict('records'):
        x=a['R750']; q=a['R950']/x
        tf=-np.arctan2(q-1.19,x-.08); tt=np.arctan2(a['R415']/x-.42,x)
        fe=17.427*tf-7.565; ti=3.708*tt**5.979; om=np.hypot(x-.08,q-1.19)
        ism=10**(-20*x+16.1*a['R950']+1.8*a['R1000']+1.96)
        ref=REF[a['sample']]
        rows.append(dict(a,theta_Fe=tf,theta_Ti=tt,FeO=fe,TiO2=ti,OMAT=om,IsFeO=ism,OMAT_Adams_sensitivity=np.hypot(x-.01,q-1.26),FeO_ref=ref[0],TiO2_ref=ref[1],IsFeO_ref=ref[2],FeO_error=fe-ref[0],TiO2_error=ti-ref[1],IsFeO_error=ism-ref[2]))
    result=pd.DataFrame(rows); result.to_csv(OUT/'results.csv',index=False,float_format='%.9f')
    print(result[['sample','method']+METRICS].round(4).to_string(index=False))
    old=pd.read_csv(ROOT/'reference'/'LSCC_four_sample_results.csv',dtype={'sample':str})
    assert result[['sample','method']].equals(old[['sample','method']])
    np.testing.assert_allclose(result.select_dtypes('number'),old.select_dtypes('number'),rtol=0,atol=5.1e-10)
    print('Step 4: matches archived V4 numerical CSV to 9 decimals'); return result

def step5(df):
    """参考值对比、FeO 残差、成熟度关系及几何原点。"""
    d=df[df.method=='rectangular'].set_index('sample').loc[SAMPLES]
    fig,axs=plt.subplots(1,3,figsize=(12,4))
    for ax,k,label in zip(axs,['FeO','TiO2','IsFeO'],['FeO (wt.%)','TiO₂ (wt.%)','Iₛ/FeO']):
        x=np.arange(4); ax.bar(x-.18,d[k],.36,label='Estimated'); ax.bar(x+.18,d[k+'_ref'],.36,label='Laboratory'); ax.set(xticks=x,xticklabels=SAMPLES,ylabel=label); ax.legend(fontsize=8)
    save(fig,'comparison')
    fig,ax=plt.subplots(); ax.bar(SAMPLES,d.FeO_error,color=['#c48535' if v>0 else '#315d87' for v in d.FeO_error]); ax.axhline(0,color='gray'); ax.set(ylabel='Estimated − reference FeO (wt.% points)',xlabel='Sample ID'); save(fig,'residual')
    for name,x,y,xlab,ylab in [('maturity',d.IsFeO_ref,d.OMAT,'Laboratory Iₛ/FeO','Estimated OMAT'),('selection',d.IsFeO_ref,d.TiO2_ref,'Laboratory Iₛ/FeO','Laboratory TiO₂ (wt.%)')]:
        fig,ax=plt.subplots(); ax.scatter(x,y)
        for s,a,b in zip(SAMPLES,x,y): ax.annotate(s,(a,b),xytext=(5,5),textcoords='offset points')
        ax.set(xlabel=xlab,ylabel=ylab); save(fig,name)
    fig,ax=plt.subplots(); ax.scatter([.08],[1.19],label='Reference origin')
    for s,a in d.iterrows():
        x=a.R750; y=a.R950/x; ax.plot([.08,x],[1.19,y],'o-'); ax.annotate(s,(x,y))
    ax.set(xlabel='R750',ylabel='R950 / R750'); ax.legend(); save(fig,'geometry')
    print('Step 5: validation figures plotted')

def step6(df):
    """单点基准：正文绝对差值；附录相对差值。"""
    p=df[df.method=='point'].set_index('sample').loc[SAMPLES]; colors=['#d39a42','#398c75']
    fig,axs=plt.subplots(2,2,figsize=(10,6)); rows=[]
    for m,col in zip(METHODS[1:],colors):
        d=df[df.method==m].set_index('sample').loc[SAMPLES]
        for ax,k,label in zip(axs.flat,METRICS,LABELS):
            ax.plot(SAMPLES,d[k]-p[k],'o-',color=col,label=m); ax.axhline(0,color='gray',lw=.7); ax.set_title(label); ax.set_ylabel('Difference from point'); ax.set_xlabel('Sample ID')
        for s in SAMPLES:
            for k in R_COLS+METRICS:
                delta=d.loc[s,k]-p.loc[s,k]; rows.append([s,m,k,delta,100*delta/p.loc[s,k]])
    axs[0,0].legend(); save(fig,'sensitivity')
    sd=pd.DataFrame(rows,columns=['sample','method','quantity','difference','relative_percent']); sd.to_csv(OUT/'sensitivity.csv',index=False)
    for s in SAMPLES:
        fig,axs=plt.subplots(2,1,figsize=(8,6))
        for ax,ks,labels in zip(axs,[R_COLS,METRICS],[[str(c) for c in BANDS],LABELS]):
            for m,col in zip(METHODS[1:],colors):
                sub=sd[(sd['sample']==s)&(sd.method==m)].set_index('quantity'); ax.plot(labels,sub.loc[ks,'relative_percent'],'o-',color=col,label=m)
            ax.axhline(0,color='gray',lw=.7); ax.set_ylabel('Relative change (%)'); ax.legend()
        axs[0].set_xlabel('Wavelength (nm)'); axs[1].set_xlabel('Parameter'); fig.suptitle(s); save(fig,'appendix_'+s)
    print('Step 6: sensitivity figures and CSV generated')

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--step',type=int,choices=range(1,7),default=6,help='Run from step 1 through this step'); args=ap.parse_args()
    s=step1()
    if args.step>=2: step2(s)
    if args.step>=3: b=step3(s)
    if args.step>=4: d=step4(b)
    if args.step>=5: step5(d)
    if args.step>=6: step6(d)
if __name__=='__main__': main()
