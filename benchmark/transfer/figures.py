"""Regenerate Figures 6 and S7–S9 from the accompanying public-data extracts."""
import argparse,os
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from skimage.segmentation import find_boundaries
from matplotlib.colors import ListedColormap

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("results",type=Path)
parser.add_argument("output",type=Path)
parser.add_argument('--only',nargs='+')
args=parser.parse_args()
w=args.results
d=args.output
d.mkdir(exist_ok=True,parents=True)
plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","DejaVu Sans"],"font.size":8,
    "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.65,"axes.titleweight":"bold",
    "axes.titlesize":9,"xtick.labelsize":7,"ytick.labelsize":7,"svg.fonttype":"none","pdf.fonttype":42,
    "text.color":"#182C36","axes.labelcolor":"#182C36","axes.edgecolor":"#4E636D",
    "xtick.color":"#334C56","ytick.color":"#334C56","legend.frameon":False,"legend.fontsize":7.5})
navy="#264966";teal="#007B78";orange="#C65824";blue="#375CB2";grey="#899298";ink='#182C36'
def save(fig,name):
    fig.canvas.draw()
    if os.getenv("FIGURE_QA"):
        from audit_panel_alignment import require_matplotlib_panel_alignment
        folder=Path(os.environ["FIGURE_QA"])
        folder.mkdir(exist_ok=True,parents=True)
        layout=dict(panel_ids=list("ABCDE"),row_groups=[list('ABCD')]) if name in ('Figure_S7','Figure_S9') else {}
        require_matplotlib_panel_alignment(fig,**layout,json_out=folder/(name+".json"))
        fig.savefig(folder/(name+".png"),dpi=300)
    for ext,dpi in [('pdf',500),('svg',450),('png',450)]:
        fig.savefig(d/(name+"."+ext),dpi=dpi)
    plt.close(fig)
def axis(ax,key,title):
    ax.set_title(title,pad=7)
    ax.text(-.005,1.04,key,transform=ax.transAxes,fontsize=11,fontweight="bold",va="bottom",ha="left")
def grid(ax,which='y'):
    ax.set_axisbelow(True);ax.grid(axis=which,lw=.5,color='#DAE2E6')
    ax.tick_params(length=2.4,width=.5)
def light(x):
    a,b=np.percentile(x,[1,99.8])
    return np.clip((x-a)/max(1.,b-a),0.,1.)**.65
def tonsil():
    folder=w/'aguado'
    scores=pd.read_csv(folder/'instances.csv')
    keys=sorted(p for p in scores.field.unique() if p!='Pooled')+['Pooled']
    fig=plt.figure(figsize=(7,4.15))
    with np.load(folder/'packed'/(keys[0]+'.npz')) as z:
        nuc=light(z['x'][6]);mem=np.max([light(x) for x in z['x'][:6]],axis=0)
        c=np.clip(np.stack([.23*nuc+.12*mem,.42*nuc+.62*mem,.93*nuc+.32*mem],-1),0,1)
        for i,(k,label) in enumerate(zip(['ref','cellsam','cpsam','watershed'],['Manual','CellSAM','Cellpose-SAM','Watershed'])):
            ax=fig.add_axes([.023+.243*i,.551,.222,.374])
            im=c.copy();im[find_boundaries(z[k],mode='inner')]=[1,.84,.20]
            ax.imshow(im,interpolation='nearest')
            ax.set_axis_off();axis(ax,"ABCD"[i],label)
    ax=fig.add_axes([.092,.102,.872,.302])
    axis(ax,'E','Instance agreement with the manual cell labels')
    xs=np.arange(len(keys))
    ax.axvspan(9.49,10.46,color='#EEF3F6',lw=0)
    for k,name,m,col,offset in [('cellsam','CellSAM','o',teal,-.16),('cpsam','Cellpose-SAM','s',blue,0),('watershed','Watershed','^',orange,.16)]:
        y=scores[scores.method==k].set_index('field').loc[keys,'f1']
        ax.scatter(xs+offset,y,s=21,marker=m,label=name,color=col,edgecolor='white',linewidth=.35)
    ax.set(xticks=xs,xticklabels=[str(n+1) for n in xs[:-1]]+['Pooled'],xlim=(-.55,10.48),ylim=(0,1),ylabel='Instance F1')
    ax.set_yticks([0,.2,.4,.6,.8,1]);grid(ax)
    ax.legend(loc='upper center',bbox_to_anchor=(.51,1.026),ncol=3,handletextpad=.25,columnspacing=2,borderaxespad=0)
    save(fig,'Figure_S7')

def tissue():
    fig=plt.figure(figsize=(7,4.32))
    pal=['#F1F4F5',orange,blue,teal]
    for i,(folder,key,label) in enumerate([('twi','hhg','HHGM'),('lung','3756068','3756068'),('lung','3756275','3756275'),('lung','3756001','3756001')]):
        ax=fig.add_axes([.024+.243*i,.592,.222,.338])
        with np.load(w/folder/(key+'_masks.npz')) as z:
            def a(n):return np.unpackbits(z[n],count=int(np.prod(z['shape']))).reshape(z['shape'])
            mask=a('reference')+2*a('final')
            size=max(mask.shape)
            pad=[((size-len_ )//2,size-len_-(size-len_)//2) for len_ in mask.shape]
            ax.imshow(np.pad(mask,pad),vmin=0,vmax=3,cmap=ListedColormap(pal),interpolation='nearest')
        ax.set_axis_off();axis(ax,"ABCD"[i],label)
    fig.legend(handles=[Patch(fc=c,label=name) for c,name in zip([teal,orange,blue],['Overlap','Reference only','Step 2 only'])],
               ncol=3,loc='center',bbox_to_anchor=(.5,.545),handlelength=1)
    ax=fig.add_axes([.094,.115,.872,.30])
    t=pd.read_csv(w/'lung/lung.csv').pivot(index='image',columns='stage',values='dice').sort_values('final')
    x=np.arange(1,33)
    for k,label,c,m in [('otsu','Otsu',grey,'^'),('final','Step 2',teal,'o')]:
        ax.scatter(x,t[k],s=19,marker=m,label=label,color=c,edgecolor='white',linewidth=.35)
    ax.vlines(x,t.otsu,t.final,colors='#BDCBD2',zorder=0,lw=.9)
    ax.set(xlim=(.3,32.7),ylim=(0,1.05),xticks=[1,4,8,12,16,20,24,28,32],ylabel='Dice',xlabel='PD-L1 lung slides in order of final Step 2 Dice')
    axis(ax,'E','Tissue overlap on 32 slides')
    ax.legend(loc='lower right',ncol=2,borderaxespad=.2)
    grid(ax);save(fig,'Figure_S9')


def immune():
    src=w/'immunet'
    q="matching=='one_to_one' and px==7"
    main=pd.read_csv(src/'pooled.csv').query(q).set_index(['model','units'])
    ci=pd.read_csv(src/'intervals.csv').query(q+" and metric=='macro_F1'").set_index(['model','units'])
    fig,axes=plt.subplots(1,2,figsize=(7,2.96))
    fig.subplots_adjust(left=.093,right=.971,top=.842,bottom=.244,wspace=.335)
    a,b=axes
    axis(a,'A','T/B macro F1')
    axis(b,'B','Calls at reference points')
    keys=['raw','p99','otsu']
    x=np.arange(3)
    for m,name,col,off,glyph in [('cellsam','CellSAM',teal,-.10,'o'),('cpsam','Cellpose-SAM',blue,.10,'s')]:
        yy=main.loc[m].loc[keys].macro_F1.values
        c=ci.loc[m].loc[keys]
        a.errorbar(x+off,yy,yerr=[yy-c.lo.values,c.hi.values-yy],color=col,lw=1.25,capsize=2.8,fmt=glyph,ms=4.3,label=name)
    a.set(ylim=(.5,.90),yticks=np.arange(.5,.91,.10),ylabel='Macro F1')
    for k,name,col,off in [('correct_fraction','Correct T or B',teal,-.175),('negative_call_fraction','T/B at negative',orange,.175)]:
        y=main.loc['cellsam'].loc[keys][k].values*100
        b.bar(x+off,y,.32,color=col,label=name)
        for xx,v in zip(x+off,y):b.text(xx,v+2,f'{v:.1f}',ha='center',va='bottom',fontsize=7,color=ink)
    b.set(ylim=(0,100),ylabel='Fraction of reference group (%)')
    for ax in axes:
        grid(ax);ax.set(xlim=(-.5,2.5),xticks=x,xticklabels=['Raw','P99','Otsu'])
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.16),ncol=2,handlelength=1.05,handletextpad=.5,columnspacing=1.2)
    save(fig,'Figure_6')

def sensitivity():
    from matplotlib.colors import LinearSegmentedColormap
    src=w/'immunet'
    q="matching=='one_to_one' and px==7"
    t=pd.read_csv(src/'by_tissue.csv').query(q)
    a=pd.read_csv(src/'pooled.csv')
    keys=[(m,u) for m in ['cellsam','cpsam'] for u in ['raw','p99','otsu']]
    rows=[]
    for m,u in keys:
        v=a[(a.model==m)&(a.units==u)].set_index(['matching','px']).macro_F1
        rows.append([v.loc['one_to_one',r] for r in (5,7,10)]+[v.loc['unique_xy',7],v.loc['nearest_named',7]])
    tissue=t.pivot(index=['model','units'],columns='tissue',values='macro_F1').loc[keys,['tonsils','bladder','melanoma','lung-bcell']]
    fig,aa=plt.subplots(1,2,figsize=(7,2.6))
    fig.subplots_adjust(left=.192,right=.985,top=.795,bottom=.15,wspace=.135)
    for ax,z,l,title,labels in zip(aa,[tissue.values,np.array(rows)],'AB',['Source tissue','Matching rule'],[['Tonsil','Bladder','Melanoma','Lung'],['5 px','7 px','10 px','Unique','Nearest']]):
        cmap=LinearSegmentedColormap.from_list('F1',['#F3F6F6','#9ACDCA','#007772','#133E52'])
        ax.imshow(z,aspect='auto',cmap=cmap,vmin=.50,vmax=.93)
        for (r,c),v in np.ndenumerate(z):
            ax.text(c,r,f'{v:.3f}',ha='center',va='center',fontsize=7.4,color='white' if v>.728 else ink)
        ax.set(xticks=np.arange(len(labels)),xticklabels=labels,yticks=np.arange(6))
        ax.set_yticklabels(['CellSAM   Raw','P99','Otsu','Cellpose-SAM   Raw','P99','Otsu'] if ax==aa[0] else [])
        ax.tick_params(length=0,pad=5)
        for spine in ax.spines.values():spine.set_visible(False)
        ax.axhline(2.5,color='white',lw=2)
        axis(ax,l,title)
    save(fig,'Figure_S8')

for key,func in [('S7',tonsil),('S9',tissue),('6',immune),('S8',sensitivity)]:
    if not args.only or key in args.only:func()
