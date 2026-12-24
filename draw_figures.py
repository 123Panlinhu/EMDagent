"""Redraw SI figures 1–31 and copy the two original image files for Fig. 32.
Run python draw_figures.py for all figures or python draw_figures.py 1 15 29 30 31 for a subset.
Figures 29 and 30 use the unmodified image layers and colour keys from slides 6 and 7.
Figure 31 uses the archived RDKit SVGs of the same 12 molecules.
"""
from pathlib import Path
import csv, json, sys, os, argparse
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--data',type=Path,default=here)
parser.add_argument('--out',type=Path,default=here/'redrawn')
parser.add_argument('figures',type=int,nargs='*')
opts=parser.parse_args()
src,out=opts.data,opts.out
out.mkdir(exist_ok=True, parents=True)
K='#20282D'
H='#17667A'
T='#AF502C'
S='#3E658A'
O='#B05231'
G='#687986'
P='#655883'
L='#C7CED1'
Z='#E1E6E8'
bluegray='#ABBEC9'
mpl.rcParams.update({
    'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
    'font.size':9,'text.color':K,'axes.labelsize':9.3,'axes.labelpad':4,
    'axes.edgecolor':'#40484D','axes.labelcolor':K,'axes.linewidth':.65,
    'axes.spines.top':False,'axes.spines.right':False,'axes.axisbelow':True,
    'xtick.color':K,'ytick.color':K, 'xtick.labelsize':8.45, 'ytick.labelsize':8.45,
    'xtick.major.size':2.7, 'ytick.major.size':2.7,'xtick.major.width':.6,'ytick.major.width':.6,
    'legend.frameon':False,'legend.fontsize':8.6, 'legend.handletextpad':.52,
    'axes.unicode_minus':True,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white',
    'figure.facecolor':'white','lines.linewidth':1.25,'lines.markersize':4.4,
    'lines.solid_capstyle':'round','figure.dpi':144,'savefig.dpi':600,
})
def read(f,**kw):
    with (src/(f+'.csv')).open(encoding='utf-8-sig',newline='')as fh:
        return [r for r in csv.DictReader(fh) if all(r[k]==v for k,v in kw.items())]
def bench(f,**kw):return read('benchmark/'+f,**kw)
def long(f,**kw):return read('long_runs/'+f,**kw)
def col(r,k):return np.array([float(t[k]) for t in r])
def grid(h=2.55,n=2,l=.117,b=.25,t=.79,w=.43,r=.975,rows=1,hs=.58):
    fig,axes=plt.subplots(rows,n,figsize=(6.65,h),squeeze=False)
    fig.subplots_adjust(left=l,right=r,bottom=b,top=t,wspace=w,hspace=hs)
    return fig,axes.ravel()
def head(ax,i,title):
    ax.annotate(chr(97+i),xy=(0,1),xycoords='axes fraction',xytext=(-12,8),textcoords='offset points',
                ha='left',va='baseline',fontsize=11.4,fontweight='bold',color='#111719',annotation_clip=False)
    ax.annotate(title,xy=(0,1),xycoords='axes fraction',xytext=(1,8),textcoords='offset points',
                ha='left',va='baseline',fontsize=9.7,color='#111719',annotation_clip=False)
def note(fig,names,colors,y=.995,ncol=None):
    styles=['-','--','-.'] if len(names)==2 else ['-','-','--']
    h=[Line2D([0],[0],lw=1.4,color=c,marker='o^s'[n] if len(names)==3 else 'os'[n],
              markersize=4.1,ls=styles[n]) for n,c in enumerate(colors)]
    fig.legend(h,names,loc='upper center',bbox_to_anchor=(.5,y),ncol=ncol or len(names),
               borderaxespad=.05,columnspacing=1.9,handletextpad=.6,handlelength=2.1)
def dash(ax,v=0,vertical=False):
    (ax.axvline if vertical else ax.axhline)(v,ls=(0,(3.5,2.5)),color='#81898D',lw=.8,zorder=1)
def ylabels(ax,ys,names,fs=8.65):
    ax.set_yticks(ys,names,fontsize=fs)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.spines['left'].set_visible(False)
def guide(ax,dim='y'):
    ax.grid(True,axis=dim,color=Z,lw=.5,zorder=-1)
def save(fig,i):
    p=out/('FigS%02d'%i)
    fig.canvas.draw()
    fig.savefig(p.with_suffix('.pdf'))
    fig.savefig(p.with_suffix('.svg'))
    fig.savefig(p.with_suffix('.png'),dpi=600)
    plt.close(fig)

def f1():
    from matplotlib.patches import Patch
    fig,(a,b)=grid(2.73,t=.758,b=.203,w=.19,l=.108,r=.984)
    names=['Direct transfer','Two-stage transfer']
    cols=[S,O]
    fig.legend(handles=[Patch(facecolor=c,label=t)for c,t in zip(cols,names)],loc='upper center',
               ncol=2,bbox_to_anchor=(.524,1.01),columnspacing=2.3,handlelength=1.25,handletextpad=.56)
    batches=[sorted(read('transfer/by_seed',route=r),key=lambda x:int(x['sample_seed'])) for r in ('one_transfer','two_transfer')]
    assert [r['sample_seed']for r in batches[0]]==[r['sample_seed']for r in batches[1]]
    assert all(int(r['attempts'])==512 for rows in batches for r in rows)
    for i,(ax,field,title) in enumerate([(a,'valid','Strictly valid'),(b,'connected','Valid and connected')]):
        head(ax,i,title)
        for j,rows in enumerate(batches):
            pos=np.arange(1,6)+(j-.5)*.419
            nums=col(rows,field)
            ax.bar(pos,nums,width=.342,color=cols[j],zorder=2)
            for x,y in zip(pos,nums):
                ax.annotate(str(int(y)),(x,y),xytext=(0,2.5),textcoords='offset points',ha='center',va='bottom',color=K,fontsize=8.05)
        ax.set(xlim=(.46,5.54),xticks=np.arange(1,6),xlabel='Sampling batch',ylim=(0,344),yticks=[0,100,200,300])

        if i==0:ax.set_ylabel('Count per 512 attempts')
    save(fig,1)

def labels(a,x,y,fmt='.0f',pad=3,fs=8.3,c=K):
    for u,v in zip(x,y):
        a.annotate(format(v,fmt),(u,v),xytext=(0,pad),textcoords='offset points',ha='center',va='bottom',fontsize=fs,color=c)

def f2():
    fig,(a,b)=grid(2.85,t=.831,b=.192,w=.37,l=.105,r=.982)
    head(a,0,'Mean similarity to nearest match');head(b,1,'Distance to test distribution')
    routes=['one_transfer','two_transfer']
    raw=[sorted(read('transfer/test_similarity',route=r),key=lambda x:int(x['sample_seed'])) for r in routes]
    rows=[read('transfer/alignment',route=r)[0]for r in routes]
    mat=np.column_stack([np.r_[col(rr,'nearest_test_mean'),float(q['sample_to_test'])] for rr,q in zip(raw,rows)])
    cmap=LinearSegmentedColormap.from_list('sim',['#F4F8FB','#CDE3EC','#4A849F','#0A4766'])
    a.imshow(mat,aspect='auto',vmin=.270,vmax=.319,cmap=cmap,interpolation='nearest')
    for (y,x),v in np.ndenumerate(mat):
        a.text(x,y,f'{v:.4f}',va='center',ha='center',fontsize=9.15,color='white'if v>=.2985 else '#152F40',fontweight='bold'if y==5 else 'normal')
    a.axhline(4.5,lw=1.8,color='white')
    a.axvline(.5,lw=.78,color='white')
    a.set_xticks([0,1],['Direct','Two-stage'],fontsize=8.8)
    a.set_yticks(np.arange(6),['Batch '+str(j) for j in range(1,6)]+['Pooled'],fontsize=8.25)
    a.get_yticklabels()[-1].set_fontweight('bold')
    a.get_xticklabels()[0].set_color(S);a.get_xticklabels()[1].set_color(O)
    for lab in a.get_xticklabels():lab.set_fontweight('bold')
    a.spines[:].set_visible(False);a.tick_params(length=0,pad=4.7)
    keys=['rings','logP','heavy_atoms','molecular_weight','TPSA']
    gains=np.array([100*(1-float(rows[1][k])/float(rows[0][k]))for k in keys])
    x=np.arange(5)
    b.bar(x,gains,width=.59,color=H,zorder=2)
    labels(b,x,gains,'.1f',2.8,8.55)

    b.set(ylim=(0,40),yticks=[0,10,20,30,40],xlim=(-.56,4.56),ylabel='Reduction in distance (%)')
    b.set_xticks(x,['Rings','logP','Heavy\natoms','Mol.\nweight','Polar\narea'],fontsize=8.15)
    save(fig,2)

def f3():
    fig,axs=grid(2.72,l=.098,t=.806,b=.245,w=.39)
    d=bench('seed_contrasts')
    for j,(a,k,s) in enumerate(zip(axs,['agent_htvs','parent_allocation'],['EMDagent vs HTVS','Parent vs allocation'])):
        head(a,j,s);x=col(d,k+'_records');y=col(d,k+'_groups')
        dash(a);dash(a,0,True)
        vals,cnt=np.unique(np.stack([x,y],axis=1),axis=0,return_counts=True)
        a.scatter(vals[:,0],vals[:,1],s=25*cnt,c=[H if i*v>0 and i>0 else G for i,v in vals],edgecolors='white',linewidths=.55,alpha=.91,zorder=2)
        a.set_xlabel('Difference in records');a.set_ylabel('Difference in groups')
        a.set(xlim=(-17,98),xticks=[0,20,40,60,80],ylim=(-14,27),yticks=[-10,0,10,20])
    save(fig,3)
def f4():
    fig,axs=grid(3.62,t=.882,b=.169,l=.218,w=.176,r=.976)
    ids=['htvs','deterministic','allocation_only','parent_only','no_source_feedback','permuted_source_feedback','random_random','exp3_ucb','ts_ei','ts_llm_parent','ucb1_diversity']
    labels=['HTVS','Fixed rules','Allocation only','Parent only','Feedback removed','Feedback swapped','Random','EXP3/UCB','TS/EI','TS/LLM','UCB1/diversity']
    for j,(a,k)in enumerate(zip(axs,['records','groups'])):
        head(a,j,['Qualified records','Structural groups'][j])
        rows=sorted(bench('simultaneous',metric=k),key=lambda r:ids.index(r['comparator']))
        u=col(rows,'mean');lo=col(rows,'simultaneous_low');hi=col(rows,'simultaneous_high')
        dash(a,0,True)
        for idx,(p,q,s) in enumerate(zip(u,lo,hi)):
            c=H if q>0 else O if s<0 else G
            a.errorbar(p,idx,xerr=[[p-q],[s-p]],fmt='o' if c==H else 's' if c==O else 'D',mfc='white' if c==G else c,color=c,ms=4.3,capsize=2.3,lw=1.05)
        ylabels(a,range(len(ids)),labels if j==0 else ['']*11,8.6)
        guide(a)
        a.set_ylim(len(ids)-.45,-.55);a.set_xlabel('Mean paired difference')
        a.xaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
        a.margins(x=.069)
    save(fig,4)
def f5():
    fig,(a,b)=grid(2.9,t=.744,b=.245,w=.4)
    head(a,0,'Records by counting limit');head(b,1,'Parent selection minus allocation')
    for arm,c,m in [('full',O,'o'),('deterministic',S,'s'),('htvs',G,'^'),('exp3_ucb',P,'D')]:
        v=bench('group_cap',task='HT',arm=arm);a.plot(range(6),col(v,'pooled'),c=c,marker=m,ms=4.1,ls={'o':'-','s':'--','^':'-.','D':':'}[m])
    v=bench('decision_caps');u=col(v,'mean')
    b.errorbar(np.arange(6),u,yerr=[u-col(v,'lo'),col(v,'hi')-u],fmt='o-',ms=4.5,capsize=3,color=H,lw=1.3)
    b.set_ylim(-1,max(col(v,'hi'))+2);dash(b)
    a.set_ylabel('Total records counted');b.set_ylabel('Mean paired difference')
    for ax in [a,b]:ax.set_xticks(range(6),['1','2','3','5','10','All']);ax.set_xlabel('Members counted per group');ax.set_xlim(-.35,5.35)
    a.yaxis.set_major_locator(MaxNLocator(5,integer=True))
    a.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    hh,la=[],['EMDagent','Fixed rules','HTVS','EXP3/UCB']
    fig.legend(a.lines,la,ncol=4,loc='upper center',bbox_to_anchor=(.5,1.01),columnspacing=1.5,handletextpad=.6)
    save(fig,5)
def f6():
    from matplotlib.patches import Patch
    fig,axs=grid(2.95,t=.762,b=.176,w=.22,l=.104,r=.98)
    fig.legend(handles=[Patch(color=c,label=v)for c,v in [(bluegray,'One per group'),(H,'Additional members')]],loc='upper center',ncol=2,bbox_to_anchor=(.5,1.01))
    for j,(a,st,s) in enumerate(zip(axs,['qc','other'],['In the database','Outside the database'])):
        head(a,j,s);rows=bench('library_totals',task='H_plus_T')
        ss=[next(x for x in rows if x['arm']==k)for k in ['htvs','deterministic','full']]
        y=col(ss,st+'_groups');w=col(ss,st+'_extra')
        a.bar(range(3),y,.57,color=bluegray);a.bar(range(3),w,.57,color=H,bottom=y)
        for k,(p,q)in enumerate(zip(y,w)):
            a.text(k,p/2,f'{p:,.0f}',va='center',ha='center',fontsize=8.4,color=K)
            if q>60:a.text(k,p+q/2,f'{q:,.0f}',va='center',ha='center',fontsize=8.4,color='white')
            else:a.text(k,p+q+225,'1 extra',ha='center',va='bottom',fontsize=8.1,color=H)
        labels(a,range(3),y+w,',.0f',2)
        a.set_xticks(range(3),['HTVS','Fixed rules','EMDagent'],fontsize=8.3);a.set_ylim(0,1820);a.set_yticks(range(0,1601,400));a.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        if j==0:a.set_ylabel('Qualified records')
    save(fig,6)

def f7():
    fig,axs=grid(2.78,l=.105,t=.843,b=.211,w=.356)
    for j,(a,t,c)in enumerate(zip(axs,'HT',[H,T])):
        r=bench('time_pairs',task=t);x=col(r,'fixed_s')/60;y=col(r,'full_s')/60
        high=max(x.max(),y.max())*1.08
        head(a,j,'Task '+t+'  (n = '+str(len(x))+')');a.plot([0,high],[0,high],color=G,ls='--',lw=1)
        a.scatter(x,y,s=24,c=c,marker='os'[j],alpha=.83,edgecolor='white',lw=.45)
        a.set_aspect('equal', adjustable='box')
        a.set(xlim=(0,high),ylim=(0,high),xlabel='Fixed rules (min)',ylabel='EMDagent (min)')
        for xx in (a.xaxis,a.yaxis):xx.set_major_locator(MaxNLocator(5))
    save(fig,7)
def f8():
    from matplotlib.patches import Patch
    ar=read('quantum/structural_counts',descriptor='heavy_atoms')
    br=read('quantum/structural_counts',descriptor='rings')
    cr=read('quantum/group_counts');dr=read('quantum/family_classes')
    fig,axs=grid(4.54,2,l=.158,r=.976,t=.910,b=.125,w=.472,rows=2,hs=.710)
    a,b,c,d=axs
    for j,(ax,title)in enumerate(zip(axs,['Molecular size','Ring count','Functional groups','Variation within families'])):
        ax.tick_params(labelsize=8.4,pad=3)
        head(ax,j,title)
    x=col(ar,'value');y=col(ar,'molecules')
    a.fill_between(x,0,y,step='mid',color='#A5C4CB',alpha=.85);a.step(x,y,where='mid',lw=1.05,color=H)
    a.set(xlabel='Heavy atoms per molecule',ylabel='Molecules',xlim=(3,65.5),xticks=[5,15,25,35,45,55,65],ylim=(0,140),yticks=[0,40,80,120])
    a.set_xlabel('Heavy atoms (median 18)')
    x=col(br,'value');y=col(br,'molecules')
    b.bar(x,y,width=.56,color=H);labels(b,x,y,pad=1,fs=7.8)
    b.set(xlabel='Rings per molecule',ylabel='Molecules',xlim=(-.62,6.62),xticks=np.arange(7),ylim=(0,810),yticks=[0,200,400,600,800])
    y=np.arange(len(cr));v=100*col(cr,'any')/1551
    c.barh(y,v,height=.46,color=H)
    for i,z in enumerate(v):c.text(z+2,i,'%.1f'%z,va='center',fontsize=8.1,color=K)
    c.set_yticks(y,['C–NO₂','Amino N–H','N–NO₂','Aromatic N-oxide','O–NO₂'],fontsize=8.15,fontfamily=['Arial','DejaVu Sans'])
    c.set(xlabel='Molecules (%)',xlim=(0,92),xticks=[0,20,40,60,80],ylim=(4.6,-.6));c.tick_params(axis='y',length=0,pad=5)
    for offset,color,row in zip([-.17,.17],[H,O],dr):
        freqs=[100*int(row[k])/int(row['families']) for k in ['different_types','counts_only','same_profile']]
        d.barh(np.arange(3)+offset,freqs,height=.297,color=color)
        for i,z in enumerate(freqs):d.text(z+1.4,i+offset,'%.1f'%z,va='center',fontsize=7.6,color=K)
    d.set_yticks([0,1,2],['Types differ','Counts only','Same profile'],fontsize=8.15)
    d.tick_params(axis='y',length=0,pad=5)
    d.set(xlabel='Scaffold families (%)',xlim=(0,92),xticks=[0,20,40,60,80],ylim=(2.5,-.5))
    d.legend(handles=[Patch(color=H,label='All (224)'),Patch(color=O,label='Matched (85)')],loc='center right',bbox_to_anchor=(.99,.35),fontsize=7.5,handletextpad=.44,handlelength=.85,labelspacing=.48,borderaxespad=.2)
    save(fig,8)

def f9():
    fig,(a,b)=grid(3.03,t=.756,b=.205,l=.107,w=.46)
    note(fig,['Task H','Task T'],[H,T])
    head(a,0,'First appearances');head(b,1,'Retained scaffolds')
    for t,c in zip('HT',[H,T]):
        d=long('by_round',set=t);x=col(d,'round');y=col(d,'added_absent')
        a.scatter(x,y,s=5.3,c=c,marker='o' if t=='H' else 's',alpha=.46,edgecolors='none')
        a.plot(x[9:],np.convolve(y,np.ones(10)/10,'valid'),c=c,lw=1.45,ls='-' if t=='H' else '--')
        v=col(long('retained_first_seen',task=t),'scaffolds_retained')
        b.plot(x,np.cumsum(v)/v.sum()*100,color=c,lw=1.45,ls='-' if t=='H' else '--')
    for p in [a,b]:p.set(xlabel='Round',xticks=[0,25,50,75,100],xlim=(-1,102))
    a.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'));a.set_ylabel('New non-reference scaffolds');a.set_ylim(bottom=0);a.yaxis.set_major_locator(MaxNLocator(5))
    b.set(ylabel='Retained scaffolds seen to date (%)',ylim=(0,105),yticks=[0,25,50,75,100])
    save(fig,9)
def f10():
    from matplotlib.colors import PowerNorm
    d=json.loads((src/'long_runs/out.json').read_text(encoding='utf-8-sig'))
    fig,axs=grid(2.86,3,l=.083,t=.81,b=.336,w=.38)
    cm=LinearSegmentedColormap.from_list('occ',['#F7F9FA','#B5D8DE','#3B9EAA','#126277','#133447'])
    for j,(a,k,t) in enumerate(zip(axs,['Reference','H','T'],['Reference','Task H','Task T'])):
        head(a,j,t);v=np.array(d['pca'][k]).reshape(48,2,48,2).sum(axis=(1,3))
        im=a.imshow(v.T/v.sum()*100,extent=sum(d['range'],[]),origin='lower',interpolation='nearest',norm=PowerNorm(.50,0,.8),cmap=cm,aspect='auto')
        a.set_xticks([-3,-1,1,3]);a.set_yticks([-2,0,2]);a.tick_params(labelsize=8.3)
        if j==0:a.set_ylabel('PC2 (3.7%)')
        if j==1:a.set_xlabel('PC1 (5.6%)',labelpad=1)
    ax=fig.add_axes([.45,.081,.408,.044]);cb=fig.colorbar(im,cax=ax,orientation='horizontal',ticks=[0,.05,.2,.45,.8],extend='max')
    cb.ax.tick_params(labelsize=8.1,pad=2);fig.text(.397,.1,'Share per bin (%)',ha='right',va='center',fontsize=8.8)
    save(fig,10)
def f11():
    fig,axs=grid(4.61,l=.104,r=.976,b=.128,t=.85,w=.42,rows=2,hs=.97)
    for j,(a,ft,lb,limits)in enumerate(zip(axs,['size_dist','ring_dist'],['Heavy atoms','Rings'],[(0,73),(-.4,12.4)])):
        head(a,j,['Molecular size','Ring count'][j])
        for k,c in zip(['ref','H','T'],[G,H,T]):
            v=long('histograms',set=k,feature=ft);a.plot(col(v,'value'),col(v,'percent_of_set'),c=c,lw=1.25,ls={'ref':':','H':'-','T':(0,(4,1.8))}[k],marker={'ref':'^','H':'o','T':'s'}[k] if j else None,ms=3.3)
        a.set(xlabel=lb,ylabel='Molecules (%)',xlim=limits);a.set_ylim(bottom=0);a.yaxis.set_major_locator(MaxNLocator(4));a.xaxis.set_major_locator(MaxNLocator(6,integer=True))
    for j,(a,k,l)in enumerate(zip(axs[2:],['ref_to_search','search_to_ref'],['Reference as query','Search as query'])):
        head(a,j+2,l)
        for t,c in zip(['HT','H','T'],[K,H,T]):
            d=long('similarity',set=t,direction=k);a.plot(col(d,'minimum_tanimoto'),col(d,'percent'),color=c,ls={'HT':'-.','H':'-','T':(0,(4,1.8))}[t],lw=1.32)
        a.set(xlabel='Minimum Tanimoto similarity',ylabel='Queries matched (%)',xlim=(0,1),ylim=(-3,104),yticks=[0,25,50,75,100])
    fig.legend([*axs[0].lines,axs[2].lines[0]],['Reference','Task H','Task T','Pooled searches'],loc='upper center',ncol=4,bbox_to_anchor=(.51,1.005),columnspacing=1.3,handletextpad=.62)
    save(fig,11)
def f12():
    fig,axs=grid(2.94,l=.107,b=.23,t=.745,w=.425)
    note(fig,['Task H','Task T','Pooled searches'],[H,T,K])
    for j,(a,metric,title,ylabel) in enumerate(zip(axs,['expected_matched_scaffolds','exp_pct_050'],['Exact scaffold matches','Molecular neighbours'],['Scaffolds recovered','Reference molecules (%)'])):
        head(a,j,title)
        for k,c,m in zip(['H','T','HT'],[H,T,K],['o','^','s']):
            d=long('sample_size',set=k);assert np.all(col(d,'draw_size')>0);a.plot(col(d,'draw_size')/1000,col(d,metric),color=c,marker=m,markersize=4,ls='--' if k=='HT'else'-',lw=1.3)
        a.set_xscale('log');a.set_xlim(1.4,1070);a.set_xticks([2,10,50,200,800],['2','10','50','200','800']);a.set_xlabel('Molecules sampled (thousands)');a.set_ylabel(ylabel)
        a.set_ylim(0,470 if j==0 else 101)
    save(fig,12)
def f13():
    fig,(a,b)=grid(2.82,t=.805,b=.235,w=.4,l=.108)
    d=long('shared_counts');h=col(d,'H_records');t=col(d,'T_records')
    head(a,0,'Records per shared scaffold');head(b,1,'Scaffolds by task')
    vals,n=np.unique(np.stack([h,t],axis=1),axis=0,return_counts=True)
    a.scatter(vals[:,0],vals[:,1],s=12*n,c=H,alpha=.78,edgecolors='white',linewidth=.65,zorder=2)
    assert np.all(h>0) and np.all(t>0)
    a.set(xlabel='Task H records',ylabel='Task T records',xscale='log',yscale='log',xlim=(.76,25),ylim=(.75,12))
    a.set_xticks([1,2,3,5,10,20],['1','2','3','5','10','20']);a.set_yticks([1,2,3,5,10],['1','2','3','5','10']);a.minorticks_off()
    rr=[sum((h==1)&(t==1)),sum((h>1)&(t==1)),sum((h==1)&(t>1)),sum((h>1)&(t>1))]
    b.bar(range(4),rr,width=.55,color=H);b.set_xticks(range(4),['Neither','H only','T only','Both'],fontsize=8.6)
    labels(b,range(4),rr);b.set_ylim(0,23);b.set_ylabel('Number of scaffolds');b.set_xlabel('Tasks with multiple members')
    save(fig,13)
def f14():
    from matplotlib.colors import TwoSlopeNorm
    fig,(a,b)=grid(3.25,t=.789,b=.135,l=.104,w=.305,r=.979)
    rr=read('quantum/pair_differences')
    for j,(ax,fs,names,title) in enumerate([(a,['d_HOMO_eV','d_LUMO_eV'],['HOMO','LUMO'],'Orbital shifts (eV)'),(b,['d_mid_eV','d_gap_eV'],['Midpoint','Gap'],'Midpoint and gap (eV)')]):
        head(ax,j,title)
        m=np.array([col(rr,k)for k in fs]).T
        color=LinearSegmentedColormap.from_list('shift',['#105B72','#FAFAF9','#A94327'])
        ax.imshow(m,norm=TwoSlopeNorm(0,vmin=-3,vmax=3),cmap=color,aspect='auto')
        ax.set_xticks([0,1],names);ax.set_yticks(range(6),['Pair '+str(y+1)for y in range(6)],fontsize=8.6)
        ax.tick_params(length=0,pad=5);ax.spines[:].set_visible(False)
        for r in range(6):
            for k in range(2):
                v=m[r,k]
                ax.text(k,r,('%+.2f'%v).replace('-','−'),fontsize=9.2,color='white' if v<-1.70 else K,va='center',ha='center',weight='normal')
    scale_ax=fig.add_axes([.406,.943,.35,.035])
    cb=fig.colorbar(a.images[0],cax=scale_ax,orientation='horizontal',ticks=[-3,-2,-1,0,1,2,3])
    cb.ax.tick_params(labelsize=8.15,pad=1.7,length=2)
    cb.outline.set_linewidth(.36)
    fig.text(.373,.96,'H − T (eV)',ha='right',va='center',fontsize=9.1,color=K)
    save(fig,14)

def f15():
    fig,axs=grid(3.08,l=.103,t=.841,b=.226,w=.34,r=.98)
    for j,(a,ft,title,c)in enumerate(zip(axs,['gap','mid'],['Orbital gap','Orbital midpoint'],[H,T])):
        head(a,j,title);v=read('quantum/comparisons',metric=ft);m=col(v,'estimate')*100;low=col(v,'lower_95')*100;high=col(v,'upper_95')*100
        x=np.arange(4);a.bar(x,m,color=c,width=.565)
        a.errorbar(x,m,yerr=[m-low,high-m],fmt='none',ecolor=K,lw=1.05,capsize=3)
        for k,(y,u)in enumerate(zip(m,high)):a.text(k,u+2.5,f'{y:.1f}',fontsize=8.8,va='bottom',ha='center',color=K,weight='normal')
        a.set_xticks(x,['All','Largest\nomitted','≥3 per\ngroup','Size\nmatched'],fontsize=8.0)
        a.set(ylim=(0,78),yticks=range(0,71,15),ylabel='Within-family reduction (%)')
    save(fig,15)

def pairkey(fig,names,colors,markers=None,styles=None):
    marks=markers or ['o']*len(names)
    sty=styles or ['None']*len(names)
    hh=[Line2D([],[],color=c,marker=m,linestyle=l,ms=5.3,lw=1.45) for c,m,l in zip(colors,marks,sty)]
    fig.legend(hh,names,ncol=len(hh),loc='upper center',bbox_to_anchor=(.5,.988),columnspacing=1.55,handletextpad=.45,handlelength=1.45,borderaxespad=.2)
def f16():
    fig,(a,b)=grid(h=3.20,l=.101,r=.982,b=.23,t=.773,w=.32)
    colors=[S,O]
    pairkey(fig,['Direct transfer','Two-stage transfer'],colors,['o','s'],['-','-'])
    head(a,0,'Validity during training');head(b,1,'Outcomes at epoch 59')
    for j,route in enumerate(['one_transfer','two_transfer']):
        q=read('transfer/training',route=route)
        a.plot(col(q,'epoch'),100*col(q,'valid')/col(q,'attempts'),color=colors[j],marker='os'[j],ms=4.1)
        k=q[-1]
        v=[100*int(k[name])/int(k['attempts'])for name in ['valid','relaxed','connected']]+[100*int(k['novel_target'])/int(k['unique_relaxed'])]
        xx=np.arange(4)+(j-.5)*.39
        b.bar(xx,v,width=.314,color=colors[j])
        for x,y in zip(xx,v):b.text(x,y+2.1,f'{y:.0f}',ha='center',va='bottom',fontsize=8.1,color=K)
    a.set(xlim=(1,62),xticks=[4,14,24,34,44,54,59],xlabel='Epoch index',ylim=(0,70),yticks=[0,15,30,45,60],ylabel='Strict validity (%)')
    b.set(ylim=(0,116),yticks=range(0,101,20),ylabel='Fraction (%)',xlim=(-.53,3.53))
    b.set_xticks(np.arange(4),['Strict','Charge-\naware','Single\ncomponent','Novelty'],fontsize=7.9)
    save(fig,16)
def f17():
    fig,(a,b)=grid(3.12,t=.76,b=.209,w=.68,l=.105,r=.977)
    pairkey(fig,['Direct transfer','Two-stage transfer'],[S,O],['o','s'],['-','-'])
    head(a,0,'Molecules after each check');head(b,1,'Nearest-neighbour similarity')
    d={e['metric']:e for e in read('transfer/export_check')}
    keys=['valid_export_count','connected_export_count','eligible_export_count','novel_common_union_count']
    sims=['snn_target_valid','snn_target_train','snn_intermediate_train']
    for j,rt in enumerate(['one_transfer','two_transfer']):
        y=[int(d[k][rt])for k in keys]
        a.plot(range(4),y,marker='os'[j],color=[S,O][j],ms=4.8)
        for m,v in enumerate(y):a.text(m,v+(-2.0 if j==0 else 1.7),str(v),color=[S,O][j],weight='bold',va='top'if j==0 else 'bottom',ha='center',fontsize=8.4)
    a.set_xticks(range(4),['Parsed','One\npart','Eligible','New to\nboth'],fontsize=8.05)
    a.set(ylabel='Count per 128 attempts',ylim=(39,73),xlim=(-.29,3.29),yticks=[40,50,60,70])
    vv=np.array([[float(d[k][r])for r in ['one_transfer','two_transfer']] for k in sims])
    b.imshow(vv,aspect='auto',cmap=LinearSegmentedColormap.from_list('mono',['#f2f7fa','#72a9ba','#145672']),vmin=.26,vmax=.40)
    b.set_yticks(range(3),['Target\nvalidation','Target\ntraining','Intermediate\ntraining'],fontsize=8.35)
    b.set_xticks(range(2),['Direct','Two-stage'],fontsize=8.35);b.spines[:].set_visible(False);b.tick_params(length=0,pad=5)
    for (i,j),v in np.ndenumerate(vv):b.text(j,i,'%.3f'%v,color=K if v<.345 else 'white',fontsize=9.6,weight='normal',ha='center',va='center')
    save(fig,17)


def f18():
    fig,(a,b)=grid(h=3.13,l=.104,r=.976,b=.224,t=.768,w=.39)
    colors=[H,G]
    pairkey(fig,['Strict','Charge-aware'],colors,['o','s'],['None','None'])
    head(a,0,'Connected molecules');head(b,1,'Two-stage minus direct')
    for j,name in enumerate(['connected','relaxed_connected']):
        v=np.array([col(read('transfer/by_seed',route=r),name)for r in ['scratch','one_transfer','two_transfer']])
        xx=np.arange(3)+(j-.5)*.39
        a.bar(xx,100*v.sum(axis=1)/2560,color=colors[j],width=.315)
        labels(a,xx,100*v.sum(axis=1)/2560,".1f",2,7.9)
        xx=np.arange(1,6)+(j-.5)*.15
        if j==0: prev=v[2]-v[1]
        else:
            for m,lo,hi in zip(xx,prev,v[2]-v[1]): b.plot([m-.15,m],[lo,hi],color='#B4C2CD',lw=1.0,zorder=0)
        b.plot(xx,v[2]-v[1],marker='os'[j],ls='None',color=colors[j],ms=4.8)
    a.set(ylim=(0,68),yticks=[0,15,30,45,60],ylabel='Connected yield (%)')
    a.set_xticks([0,1,2],['From\nscratch','Direct','Two-stage'],fontsize=8.6)
    b.set(xlim=(.68,5.32),xticks=range(1,6),ylim=(0,65),yticks=range(0,61,15),xlabel='Sampling batch',ylabel='Gain per 512 attempts')
    save(fig,18)
names19=['Density','Detonation velocity','Decomposition temp.','Detonation pressure','Impact sensitivity','Formation enthalpy','Melting point']
def f19():
    fig,(a,b)=grid(h=4.04,l=.269,r=.969,b=.167,t=.79,w=.22)
    pairkey(fig,['Split 7','Split 42','Split 66','Mean'],[S,O,P,K],['o','s','^','D'])
    head(a,0,'Change in MAE');head(b,1,'Loss in R²')
    rows=read('predictors/paired_changes')
    for j,(ax,fld,xlab,lims,ticks)in enumerate([(a,'mae_change_pct','Relative change (%)',(-6.0,27.0),[-5,0,5,10,15,20,25]),(b,'r2_loss','Full minus reduced',(-.022,.108),[-.02,0,.02,.04,.06,.08,.10])]):
        ar=col(rows,fld).reshape(7,3)
        y=np.arange(7)[::-1]
        dash(ax,0,True)
        ax.axhline(3.5,c='#ADB8BC',lw=.7,zorder=0)
        for yy in [.5,1.5,2.5,4.5,5.5]:ax.axhline(yy,color=Z,lw=.4,zorder=0)
        ax.spines['left'].set_visible(False)
        for k,c in enumerate([S,O,P]):
            ax.scatter(ar[:,k],y+[.345,.115,-.115][k],s=17.5,color=c,marker='os^'[k],edgecolors='white',linewidths=.33,zorder=3)
        ax.scatter(ar.mean(axis=1),y-.345,marker='D',s=17.5,facecolor=K,edgecolor='white',linewidth=.45,zorder=4)
        ax.set(ylim=(-.60,6.6),xlabel=xlab,xlim=lims,xticks=ticks)
        ax.set_yticks(y,names19 if not j else ['']*7,fontsize=8.7)
        ax.tick_params(axis='y',length=0,pad=6);ax.tick_params(axis='x',labelsize=7.9)
        if j:ax.set_xticklabels(['−0.02','0','0.02','0.04','0.06','0.08','0.10'])
    save(fig,19)
def f20():
    fig,(a,b)=grid(h=3.46,l=.266,r=.982,b=.177,t=.845,w=.26)
    head(a,0,'Descriptor attribution');head(b,1,'Error after removal')
    summ=read('predictors/group_summary')
    v=col(summ,'selected_share_pct')
    idx=np.argsort(-v)
    runs=col(read('predictors/attribution_runs'),'selected_share_pct').reshape(7,2)[idx]
    v=v[idx];w=col(summ,'mean_mae_change_pct')[idx]
    y=np.arange(7)[::-1]
    a.hlines(y,runs.min(axis=1),runs.max(axis=1),color=K,lw=.96,zorder=1)
    for x1,x2,yy in zip(runs.min(axis=1),runs.max(axis=1),y):
        a.vlines([x1,x2],yy-.10,yy+.10,lw=.85,color=K)
    a.scatter(v,y,color=H,marker='o',s=15,zorder=3)
    b.barh(y,w,color=H,height=.415)
    for i,yy in enumerate(y):
        a.text(max(runs[i])+1.65,yy,f'{v[i]:.1f}',fontsize=8.4,color=K,ha='left',va='center')
        b.text(w[i]+.55,yy,f'{w[i]:.1f}',fontsize=8.4,color=K,ha='left',va='center')
    a.set(xlim=(28,77),xticks=[30,40,50,60,70],xlabel='Share of absolute SHAP (%)')
    b.set(xlim=(0,21),xticks=[0,5,10,15,20],xlabel='Mean MAE increase (%)')
    for j,ax in enumerate([a,b]):
        ax.set(ylim=(-.55,6.55))
        ax.set_yticks(y,[names19[i] for i in idx]if j==0 else ['']*7,fontsize=8.7)
        ax.tick_params(axis='y',length=0,pad=6)
    save(fig,20)


def f21():
    fig,axs=grid(3.06,t=.827,l=.144,r=.973,b=.2,w=.27)
    colors=[G,S,O]
    for j,(a,t) in enumerate(zip(axs,'HT')):
        head(a,j,'Task '+t)
        for i,arm in enumerate(['htvs','deterministic','full']):
            y=2-i;row=bench('counts',task=t,arm=arm)
            xx=col(row,'qualified')
            parts=a.violinplot([xx],positions=[y],widths=.72,**({'orientation':'horizontal'} if tuple(map(int,mpl.__version__.split('.')[:2]))>=(3,10) else {'vert':False}),showextrema=False,points=90,bw_method=.33)
            for pc in parts['bodies']:
                pc.set_facecolor(colors[i]);pc.set_alpha(.23);pc.set_edgecolor('none')
                for p in pc.get_paths():p.vertices[:,1]=np.maximum(y,p.vertices[:,1])
            vals=sorted(xx);cc={}
            for v in vals:
                order=cc.get(v,0);cc[v]=order+1
                a.plot(v,y-.085-.049*order,'o',ms=2.5,color=colors[i],alpha=.94,markeredgewidth=0)
            md=np.median(xx)
            a.plot([md,md],[y,y+.34],color=K,lw=1.6)
            a.text(.997,y+.11,f'{md:g}',ha='right',va='center',transform=a.get_yaxis_transform(),color=K,weight='bold',fontsize=9)
        a.text(.997,1.05,'Median',transform=a.transAxes,ha='right',va='bottom',fontsize=8.5)
        a.set(xlim=(0,110),xticks=[0,20,40,60,80,100],ylim=(-.62,2.59),xlabel='Qualified records per run')
        a.set_yticks([2,1,0],['HTVS','Fixed rules','EMDagent']if j==0 else ['']*3,fontsize=8.7)
        a.tick_params(axis='y',length=0,pad=5);a.spines['left'].set_visible(False)
    save(fig,21)
def f22():
    fig,axs=grid(3.15,t=.76,l=.115,r=.98,b=.206,w=.35)
    cc=[S,G,P,O];names=['Fixed rules','Allocation only','Parent only','EMDagent']
    pairkey(fig,names,cc,['o','s','^','D'],['--','-',':','-'])
    for j,(a,t)in enumerate(zip(axs,'HT')):
        head(a,j,'Task '+t)
        for k,label in enumerate(names):
            r=bench('member_counts',task=t,policy=label);n=col(r,'members');v=col(r,'records')
            xx=np.arange(1,13);yy=[v[n>=z].sum()/v.sum()*100 for z in xx]
            a.plot(xx,yy,ls=['--','-',':','-'][k],marker='os^D'[k],ms=3.6,color=cc[k],markeredgecolor='white',mew=.33)
        a.set(xlim=(.65,12.35),xticks=[1,2,4,6,8,10,12],ylim=(0,107),yticks=[0,25,50,75,100],xlabel='Minimum group size',ylabel='Share of records (%)')
    save(fig,22)
def f23():
    fig,axs=grid(5.38,n=1,rows=2,hs=.455,l=.219,r=.978,t=.813,b=.109)
    cmap=LinearSegmentedColormap.from_list('diverging',['#144F7D','#8EBACD','#FAFAF8','#D89978','#A1331F'],N=257)
    for j,(a,t)in enumerate(zip(axs,'HT')):
        r=bench('record_changes',task=t);ls=list(dict.fromkeys(x['policy']for x in r))
        m=col(r,'difference').reshape(11,40)
        head(a,j,'Task '+t)
        im=a.imshow(m,aspect='auto',vmin=-40,vmax=40,cmap=cmap,interpolation='nearest')
        a.set_xticks([0,4,9,14,19,24,29,34,39]);a.set_yticks(range(11),ls,fontsize=8.1)
        a.spines[:].set_visible(False);a.tick_params(axis='y',length=0,pad=4);a.tick_params(axis='x',length=2,pad=2,labelsize=8.15)
        for x in [4.5,9.5,14.5,19.5,24.5,29.5,34.5]:a.axvline(x,color='white',lw=.65)
    axs[-1].set_xlabel('Matched seed index')
    bar=fig.add_axes([.574,.948,.395,.023])
    cb=fig.colorbar(im,cax=bar,orientation='horizontal',ticks=[-40,-20,0,20,40],extend='both')
    cb.outline.set_linewidth(.4)
    cb.ax.tick_params(pad=2,length=2,labelsize=8.2)
    cb.ax.set_xticklabels(['−40','−20','0','+20','+40'])
    fig.text(.526,.958,'Qualified records per seed, EMDagent − comparator',ha='right',va='center',fontsize=8.85)
    save(fig,23)
def f24():
    fig,(a,b)=grid(3.15,t=.763,l=.122,r=.974,b=.222,w=.435)
    pairkey(fig,['Task H','Task T'],[H,T],['o','s'],['-','-'])
    head(a,0,'Scaffolds outside the reference');head(b,1,'Scaffolds retained at round 100')
    for j,task in enumerate('HT'):
        r=long('block_counts',task=task)
        v=col(r,'per_1000');x=np.arange(4)+.395*(j-.5);c=[H,T][j]
        a.bar(x,v,width=.315,color=c)
        labels(a,x,v,'.0f',2,7.6)
        y=col(r,'retained_first_seen')
        first=col(long('by_25_rounds',set=task),'added_scaffolds')
        b.plot(np.arange(4),1000*y/first,marker='os'[j],color=c,ms=4.8)
    a.set(ylim=(0,560),yticks=range(0,501,100),ylabel='Scaffolds per 1,000 molecules')
    a.set_xticks(range(4),['1–25','26–50','51–75','76–100'],fontsize=7.8);a.set_xlabel('Rounds')
    b.set_xticks(range(4),['1–25','26–50','51–75','76–100'],fontsize=7.8)
    b.set(xlim=(-.28,3.28),ylim=(0,18),yticks=[0,4,8,12,16],xlabel='Rounds of first appearance',ylabel='Retained per 1,000 scaffolds')
    save(fig,24)
def f25():
    fig,(a,b)=grid(3.12,t=.803,l=.103,r=.98,b=.208,w=.39)
    head(a,0,'Reference recovery');head(b,1,'Scaffold counts')
    rr=long('reference_intersections');x=np.arange(4);v=col(rr,'recovery_pct')
    a.bar(x,v,color=H,width=.54)
    labels(a,x,v,'.1f',2,8.6)
    a.set_xticks(x,['1','2','3–5','≥6']);a.set(ylim=(0,108),ylabel='Scaffolds recovered (%)',yticks=range(0,101,20),xlabel='Reference molecules per scaffold')
    m=np.array([col(rr,k)for k in ['h_only','shared','t_only','missed']])
    b.set(ylim=(3.5,-.5),xlim=(-.5,3.5))
    b.set_yticks(x,['H only','Both','T only','Neither'],fontsize=8.8)
    b.set_xticks(x,['1','2','3–5','≥6'])
    b.set_xlabel('Reference molecules per scaffold')
    b.tick_params(length=0,pad=5)
    b.spines['left'].set_visible(False)
    for yy in [-.5,.5,1.5,2.5]:
        b.axhline(yy,c=K if yy<0 else L,lw=.62 if yy<0 else .5,clip_on=False)
    for (i,j),val in np.ndenumerate(m):
        b.text(j,i,str(int(val)),ha='center',va='center',fontsize=9.2,color=K)
    save(fig,25)
def f26():
    fig,(a,)=grid(3.08,n=1,t=.876,b=.145,l=.105,r=.989)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor=c,label=l)for c,l in zip([H,T],['Task H','Task T'])],loc='upper center',ncol=2,bbox_to_anchor=(.5,1.015),borderaxespad=.3)

    rows=read('quantum/pair_values')
    for r in rows:
        c=H if r['task']=='H' else T
        p=int(r['pair']);x=p+(-.186 if r['task']=='H'else .186)
        h,l,g=[float(r[k])for k in ['homo_eV','lumo_eV','gap_eV']]
        a.fill_between([x-.151,x+.151],h,l,color=c,alpha=.075,lw=0)
        a.hlines([h,l],x-.151,x+.151,lw=1.55,color=c)
        a.text(x,(h+l)*.5,'%.2f'%g,color=K,va='center',ha='center',fontsize=8.45)
    for x in np.arange(1.5,6,1):a.axvline(x,color=Z,lw=.7,zorder=0)
    a.set(ylabel='Energy (eV)',xlim=(.5,6.5),ylim=(-10.05,-1),yticks=[-10,-8,-6,-4,-2])
    a.set_xticks(range(1,7),[f'Pair {k}' for k in range(1,7)]);a.tick_params(axis='x',length=0,pad=6);a.spines['bottom'].set_visible(False)
    save(fig,26)
def f27():
    fig,(a,b)=grid(3.36,t=.761,l=.106,r=.977,b=.207,w=.415)
    rr=read('quantum/family_profiles')
    m=col(rr,'members');ind=np.argsort(-m,kind='stable');rank=np.arange(1,len(m)+1)
    pairkey(fig,['Molecules','Within-family pairs','Size-matched pairs'],[G,H,T],['o','s','^'],['-','-','--'])
    head(a,0,'Cumulative share by family size');head(b,1,'Pairs per family')
    for key,c,marker,ls in zip(['members','pairs','matched_pairs'],[G,H,T],'os^',['-','-','--']):
        v=col(rr,key)[ind]
        a.plot(rank,100*np.cumsum(v)/sum(v),c=c,lw=1.45,ls=ls,marker=marker,markevery=[0,5,19,99,223],ms=4)
    a.set(xscale='log',xlim=(.88,257),ylim=(-2,105),yticks=[0,25,50,75,100],ylabel='Cumulative share (%)',xlabel='Families, largest first')
    a.set_xticks([1,3,10,30,100,224],['1','3','10','30','100','224'],fontsize=8);a.minorticks_off()
    for key,c,mk in zip(['pairs','matched_pairs'],[H,T],'s^'):
        ar=col(rr,key);u,nn=np.unique(np.array([m,ar]).T,axis=0,return_counts=True)
        u=u[u[:,1]>0]
        b.scatter(u[:,0],u[:,1],color=c,marker=mk,s=22,alpha=.88,edgecolor='white',lw=.32,zorder=3)
    b.set(xscale='log',yscale='log',xlim=(1.72,172),ylim=(.69,16500),xlabel='Molecules in family',ylabel='Distinct pairs')
    b.set_xticks([2,5,10,20,50,100],['2','5','10','20','50','100'],fontsize=8.2);b.set_yticks([1,10,100,1000,10000],['1','10','100','1,000','10,000'],fontsize=8.1)
    b.minorticks_off()
    save(fig,27)
def f28():
    fig,axs=grid(5.14,n=2,rows=2,l=.123,r=.973,t=.858,b=.117,w=.34,hs=.634)
    labs=['Acyclic','Singleton','Recurring']
    cc=[G,P,H]
    pairkey(fig,['Acyclic (70)','Singleton (419)','Recurring (1,062)'],cc,['s','^','o'],[':','--','-'])
    for j,(a,k,title,unit)in enumerate(zip(axs,['homo_eV','lumo_eV','gap_eV','dipole_debye'],['HOMO','LUMO','Orbital gap','Dipole moment'],['Energy (eV)','Energy (eV)','Gap (eV)','Dipole moment (D)'])):
        head(a,j,title)
        for l,clr,m,ls in zip(labs,cc,'s^o',[':','--','-']):
            row=read('quantum/class_quantiles',population=l,descriptor=k)
            a.plot(col(row,'value'),col(row,'percentile'),color=clr,ls=ls,lw=1.32,marker=m,ms=4.8,markevery=[9])
        a.set(xlabel=unit,ylim=(0,100),yticks=[0,25,50,75,100])
        if j%2==0:a.set_ylabel('Percentile')
        a.xaxis.set_major_locator(MaxNLocator(nbins=5));a.tick_params(labelsize=8.35)
    save(fig,28)



def map_plate(kind,number):
    """Place the original presentation maps at their relative sizes, with shared scales."""
    import matplotlib.image as mpimg
    folder=src/'quantum/ppt_maps'
    spec=json.loads((folder/'layout.json').read_text(encoding='utf-8'))[kind]
    vals={f"{int(r['pair']):02d}"+r['task']:r for r in read('quantum/pair_values')}
    esp=kind=='esp'
    w=6.65
    h=8.17
    fig=plt.figure(figsize=(w,h))
    def text_at(x,y,s,fs=9,ha='center',weight='normal',color=K):
        fig.text(x/w,1-y/h,s,fontsize=fs,ha=ha,va='center',weight=weight,color=color)
    def image_at(name,x,y,iw,ih):
        ax=fig.add_axes([(x-iw/2)/w,1-(y+ih/2)/h,iw/w,ih/h],frameon=False)
        ax.set_axis_off()
        ax.imshow(mpimg.imread(folder/name),interpolation='none',aspect='equal')
    def rule(y):
        fig.add_artist(Line2D([.017,.987],[1-y/h]*2,transform=fig.transFigure,color=L,lw=.55))
    if esp:
        text_at(.13,.143,'Electron density, ρ = 0.001 a.u.',9.6,'left')
        for x,clr,title in [(.186,'#10ABCB','Local minimum'),(1.897,'#EA9706','Local maximum')]:
            fig.add_artist(Line2D([x/w],[1-.416/h],color=clr,marker='o',markersize=5.2,ls='none',transform=fig.transFigure))
            text_at(x+.11,.416,title,9.0,'left')
        scale=r'Electrostatic potential (kcal mol$^{-1}$)'
        ticks=['−70','0','+70']
        bar='potential.png'
    else:
        text_at(.13,.143,'Nucleus-independent chemical shift',9.6,'left')
        text_at(.13,.416,'Values below the maps are ring means (ppm).',8.95,'left')
        scale='NICS(1)'+r'$_{\mathsf{zz}}$'+' (ppm)'
        ticks=['≤−50','0','≥+50']
        bar='nicsbar.png'
    text_at(5.245,.113,scale,9.15)
    image_at(bar,5.245,.282,2.176,2.176*82/1800)
    for xx,txt in zip([4.157,5.245,6.333],ticks):text_at(xx,.448,txt,8.75)
    rule(.611)
    rule(4.379)
    centers=[1.356,3.426,5.496]
    for row in [0,1]:
        top=.64+3.77*row
        for col,centre in enumerate(centers):
            n=1+col+row*3
            text_at(centre,top+.133,'Pair '+str(n),10.45,weight='bold')
            for j,task in enumerate('HT'):
                cy=top+1.018+1.684*j
                if col==0:
                    text_at(.136,cy,task,11.7,weight='bold',color=H if j==0 else T)
                key=f'{n:02d}'+task
                data=spec[key]
                rec=vals[key]
                printed=(f"{float(rec['ESP_min_kcal_mol']):.1f} to {float(rec['ESP_max_kcal_mol']):+.1f}" if esp else f"{float(rec['mean_NICS_1zz_ppm']):.2f}").replace('-','−')
                assert printed==data['label']
                # One scaling factor per plate preserves the magnification of each H/T pair.
                factor=1.385/2425700 if esp else 1.396/2489200
                image_at(data['image'],centre,cy,data['ppt_cx']*factor,data['ppt_cy']*factor)
                text_at(centre,cy+.815,printed,9.1)
    save(fig,number)

def f29():map_plate('esp',29)
def f30():map_plate('nics',30)


def structure_layer(fig, name, x, y, width):
    """Place one RDKit SVG as vector paths. Coordinates in inches, measured from top left."""
    from xml.etree import ElementTree as ET
    from fontTools.pens.recordingPen import RecordingPen
    from fontTools.svgLib.path import parse_path
    from matplotlib.path import Path as MplPath
    from matplotlib.patches import PathPatch
    svg=ET.parse(src/name).getroot()
    left,top,w,h=map(float,svg.attrib['viewBox'].split())
    assert left==top==0
    height=width*h/w
    fw,fh=fig.get_size_inches()
    ax=fig.add_axes([x/fw,1-(y+height)/fh,width/fw,height/fh],frameon=False)
    ax.set_xlim(0,w)
    ax.set_ylim(h,0)
    ax.set_axis_off()
    for e in svg:
        if e.tag.endswith('}rect'):
            continue
        assert e.tag.endswith('}path')
        style=dict(part.split(':',1) for part in e.get('style','').split(';') if ':' in part)
        pen=RecordingPen()
        parse_path(e.attrib['d'],pen)
        codes=[]
        pts=[]
        for op,args in pen.value:
            if op=='endPath':
                continue
            if op=='closePath':
                codes.append(MplPath.CLOSEPOLY)
                pts.append((0,0))
                continue
            what={'moveTo':MplPath.MOVETO,'lineTo':MplPath.LINETO,'qCurveTo':MplPath.CURVE3,'curveTo':MplPath.CURVE4}[op]
            codes.extend([what]*len(args))
            pts.extend(args)
        path=MplPath(pts,codes)
        fill=style.get('fill',e.get('fill','none'))
        stroke=style.get('stroke','none')
        thick=float(style.get('stroke-width','0').removesuffix('px'))*width*72/w
        ax.add_patch(PathPatch(path,facecolor=fill,edgecolor=stroke,linewidth=thick,joinstyle='miter',capstyle='butt'))

def f31():
    """Structures, task labels and candidate codes in the same order as Figs. 29 and 30."""
    rows=read('quantum/six_pair_structures')
    assert len(rows)==12
    idx={r['label']:r for r in rows}
    fig=plt.figure(figsize=(6.65,8.44))
    w,h=fig.get_size_inches()
    def txt(x,y,s,size,clr=K,bold=False,align='center'):
        fig.text(x/w,1-y/h,s,fontsize=size,va='center',ha=align,
                 fontweight='bold' if bold else 'normal',color=clr)
    def rule(y):
        fig.add_artist(Line2D([.01,.99],[1-y/h]*2,transform=fig.transFigure,color=L,lw=.6))
    for group in range(2):
        top=group*4.26
        if group:rule(top-.061)
        for col,cx in enumerate([1.13,3.325,5.52]):
            num=str(group*3+col+1)
            txt(cx,top+.139,'Pair '+num,10.5,bold=True)
            for j,task in enumerate('HT'):
                rec=idx[task+num]
                yy=top+.324+j*1.905
                structure_layer(fig,rec['drawing'],cx-1.067,yy,2.134)
                label_y=yy+1.706
                txt(cx-.095,label_y,rec['label'],9.6,H if j==0 else T,bold=True,align='right')
                txt(cx-.005,label_y,rec['candidate_code'],8.65,align='left')
    save(fig,31)



def f32():
    """Copy both panels of the archived artwork without rerunning any model."""
    import shutil
    for name in ("FigS32a-d.png", "FigS32e.png"):
        shutil.copyfile(src/"supplement"/name, out/name)


if __name__=='__main__':
    for i in (opts.figures or list(range(1,33))):
        globals()['f'+str(i)]()
        print('Done',i,flush=True)


