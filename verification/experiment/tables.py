#!/usr/bin/env python3
"""Regenerate the tables, figure and point estimates used in the PDF."""
import sys,math,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import ScalarFormatter
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
pre='--partial' in sys.argv
d=Path('preliminary' if pre else 'results')
f=pd.read_csv(d/'intervals.csv').set_index(['label','L'])
br=pd.read_csv(d/'half.csv').set_index(['label','r'])
band=pd.read_csv(d/'bands.csv')
pr=pd.read_csv(d/'profiles.csv')
data=band[band.u==1/256].set_index(['key','r'])
whole=[8,12,16,24,32,48,64];matched=[8,12,16,24,32]
def v(key,L,c='mean'):return f.loc[(key,L),c]
def floor(z,p=3):return math.floor(z*10**p)*10**(-p)
def ceil(z,p=3):return math.ceil(z*10**p)*10**(-p)
def inter(label,L):
    x=f.loc[(label,L)]
    return f"[{floor(x.lo):.3f}, {ceil(x.hi):.3f}]"
def half(label,r):
    x=br.loc[(label,r)]
    return f"{x.interp*1e3:.3f} & [{floor(x.lower*1e3):.3f}, {ceil(x.upper*1e3):.3f}]"
def number(x):return str(int(x)) if isinstance(x,(int,np.integer)) else f'{x:.3f}'
def table(name,rows):
    Path(name+'.tex').write_text('\n'.join(' & '.join(number(x) if not isinstance(x,str) else x for x in r)+r' \\' for r in rows)+'\n')
table('half_rows',[[r,half('whole',r),half('center',r) if r<=32 else r'-- & --',
                    half('corners',r) if r<=32 else r'-- & --'] for r in whole])
table('slope_rows',[[r,int(v('whole1',r,'n')),v('whole1',r),inter('whole1',r),
                     v('whole4',r),inter('whole4',r),r*br.loc[('whole',r),'interp']] for r in whole])
table('position_rows',[
    [r,v('whole1',r),v('w2_center6',2*r),v('w2_corners6',2*r),
     v('w2_placement',2*r), inter('w2_placement',2*r),v('w4_center8',4*r) if r<=16 else '--'] for r in matched])
table('mixed_rows',[
    [r,v('w2_center6',2*r),v('w2_inside',2*r),v('w2_outside',2*r),v('w2_mixed',2*r),
     inter('w2_mixed',2*r),floor(v('w2_jointlower',2*r,'lo'))] for r in matched])
table('band_rows',[
    [r,int(v('far_D',2*r,'n')),v('all_D',2*r),v('far_D',2*r),inter('far_D',2*r),
     floor(data.loc[('all',r),'mass_lower']),floor(data.loc[('far',r),'mass_lower'])] for r in matched])
table('far_rows',[
    [r, *[v('far'+k,2*r) for k in ['00','01','10','11']],
     v('far_remotechange',2*r),inter('far_remotechange',2*r),v('far_remotehigh',2*r)] for r in matched])
table('orbit_rows',[[L,int(v('orbit_cut',L,'n')),v('orbit_homogeneous',L),v('orbit_cut',L),v('orbit_difference',L),inter('orbit_difference',L)] for L in (8,16,24,32,48,64) if ('orbit_cut',L) in f.index])
bmax=(lambda x:math.exp(-x/16)-math.exp(-16*x))(math.log(256)/(16-1/16))
minD=min(v('far_D',2*r,'lo') for r in matched)
loss=max(minD/bmax**2,min(v('far_remotechange',2*r,'lo') for r in matched)/bmax)
max_ratio=max(br.loc[('center',r),'upper']/br.loc[('whole',r),'lower'] for r in matched)
min_position=min(v('w2_placement',2*r,'lo') for r in matched)
facts=dict(FarMinimum=f"{floor(minD):.3f}",Additive=f"{floor(minD/bmax**2):.3f}",Loss=f"{floor(loss):.3f}",
           MinJoint=f"{floor(min(v('w2_jointlower',2*r,'lo') for r in matched)):.3f}",
           FarBand=f"{floor(min(data.loc[('far',r),'mass_lower'] for r in matched)):.3f}",
           FreeBand=f"{floor(min(data.loc[('all',r),'mass_lower'] for r in matched)):.3f}",
           RatioBound=f"{ceil(max_ratio):.3f}",MinPosition=f"{floor(min_position):.3f}",
           MinMinority=f"{floor(((1-1/64)*loss-4*.025*.975)/(1-4*.025*.975)):.3f}",
           LastWhole=f"{v('whole1',64):.3f}",LastCenter=f"{v('w2_center6',64):.3f}",
           BiggestFar=f"{v('far_D',64):.3f}",BiggestFarInt=inter('far_D',64),CountStats=str(len(f)),
           WholeFirst=f"{v('whole4',8):.3f}",WholeLast=f"{v('whole4',64):.3f}",
           WholeLastHalf=f"{br.loc[('whole',64),'interp']:.7f}",
           RangeLower=f"{min(v('whole1',r) for r in whole):.3f}",RangeUpper=f"{max(v('whole1',r) for r in whole):.3f}")
if not pre:
    assert max_ratio<1 and minD>0 and min_position>0
    assert int(f.loc['whole1'].n.sum())==86000 and int(f.loc['far_D'].n.sum())==40000
effects=pd.read_csv(d/'effects.csv')
pool=f.loc[('collar_pooled',0)]
gain0=max(0,pool.lo)*min(e.tlo/(-math.log1p(-e.p)) for e in effects.itertuples())
ratio0=1+math.exp(-(1+1/math.log(2))*effects.thi.max())*2*gain0/math.log(2)
table('collar_rows',[
    [int(e.r),int(e.n),v('collar',int(e.L)),e.change,inter('collar_change',int(e.L)),f"{floor(e.gain_at_half,4):.4f}",f"{floor(e.half_ratio,4):.4f}"]
    for e in effects.itertuples()])
assert pre or int(effects.n.sum())==66000
facts.update({'MeanChange':f"{pool['mean']:.4f}",'MeanCI':f"[{floor(pool.lo,4):.4f}, {ceil(pool.hi,4):.4f}]",
              'MeanGain':f"{floor(gain0,4):.4f}",'MeanFactor':f"{floor(ratio0,4):.4f}"})


Path('facts.tex').write_text('\n'.join('\\newcommand{\\'+k+'}{'+v+'}' for k,v in facts.items())+'\n')
print(facts)
plt.rcParams.update({'font.size':9.0,'pdf.fonttype':42,'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','axes.edgecolor':'#222222',
                     'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,'axes.labelsize':9,
                     'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.titleweight':'bold','text.color':'black'})
fig,axes=plt.subplots(1,2,figsize=(7.7,3.12))
fig.subplots_adjust(left=.073,bottom=.18,right=.988,top=.865,wspace=.28)
for ax,ticks in zip(axes,[whole,matched]):
    ax.set_xscale('log',base=2); ax.set_xticks(ticks,labels=[str(x) for x in ticks])
    ax.set_xticks([],minor=True);ax.tick_params(width=.65,length=3)
    ax.grid(axis='y',linewidth=.36,color='#bbbbbb');ax.set_axisbelow(True)
    ax.set_xlabel('Window side  $r$',labelpad=5)
def curve(ax,sizes,key,factor,label,marker,style,fill,shift=0):
    x=np.array(sizes,dtype=float)*np.exp(shift)
    vals=np.array([[v(key,factor*r,k) for r in sizes] for k in ['mean','lo','hi']])
    ax.errorbar(x,vals[0],yerr=[vals[0]-vals[1],vals[2]-vals[0]],fmt=marker,ls=style,
           color='black',elinewidth=.72,capthick=.65,capsize=2.4,fillstyle='full',mfc=fill,ms=4.4,lw=.9,label=label)
ax=axes[0];ax.set_title('A   Whole square',loc='left',fontsize=10,pad=6)
ax.set_ylabel('Response');ax.set_ylim(.12,.64);ax.set_xlim(7,74)
curve(ax,whole,'whole1',1,r'$0.7\,r^{-1.85}$','o','-','black',-.014)
curve(ax,whole,'whole4',1,r'$0.12/r$','s','--','white',.014)
ax.legend(frameon=False,loc='lower left',handlelength=2,borderpad=.3)
ax=axes[1];ax.set_title('B   Two noisy regions',loc='left',fontsize=10,pad=6)
ax.set_ylabel('Mixed difference');ax.set_ylim(.02,.5);ax.set_xlim(7.1,36)
curve(ax,matched,'all_D',2,'All exterior bonds','o','-','black',-.013)
curve(ax,matched,'far_D',2,'Beyond a quiet strip','s','--','white',.013)
ax.legend(frameon=False,loc='lower left',handlelength=2,borderpad=.3)
fig.savefig('response.pdf')
plt.close(fig)
