"""Recreate paired examples from the published label maps and point counts."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
from skimage.segmentation import find_boundaries
import tifffile as tif
from score import compare

base=Path(__file__).resolve().parent/"results"
v=base/"validation_primary"
colors=['#f3f6f8','#c14456','#385fad','#007f78']
def save(fig,name):
    fig.savefig(out/(name+'.png'),dpi=170,bbox_inches='tight')
    plt.close(fig)

def tissue():
    frame=pd.read_csv(v/'twi_lung/metrics.csv').query("stage=='final'").sort_values('dice')
    # Apply annotation geometry checks only to the two illustrations.
    audit = pd.read_csv(v/'twi_lung/extents.csv')
    frame = frame.merge(audit[['image','outside','identical_rings']], on='image',
                        how='left', validate='one_to_one')
    if frame[['outside','identical_rings']].isna().any().any():
        raise ValueError("Incomplete annotation audit")
    frame = frame.query('outside == 0 and identical_rings == 0').sort_values(['dice','image'])
    fig,ax=plt.subplots(1,2,figsize=(11,4.9),layout='constrained')
    for a,i in zip(ax,[-1,0]):
        row=frame.iloc[i]
        with np.load(base/'transfer/lung'/f'{row.image}_masks.npz') as z:
            shape=z['shape']
            r,p=[np.unpackbits(z[k],count=int(shape.prod())).reshape(shape) for k in ['reference','final']]
        assert abs(row.dice-2*(r*p).sum()/(r.sum()+p.sum()))<1e-8
        a.imshow(r+2*p,cmap=ListedColormap(colors),interpolation='nearest',vmin=0,vmax=3)
        a.set_title(f'MSKCC {row.image}    Dice {row.dice:.3f}',pad=10)
        a.axis('off')
    fig.suptitle(f"TwI lung tissue masks   |   Highest and lowest Dice among {len(frame)} slides without annotation flags",weight="bold",fontsize=13)
    fig.legend(handles=[Patch(color=colors[i],label=k) for i,k in [(3,'Overlap'),(1,'Reference only'),(2,'Prediction only')]],ncol=3,loc='outside lower center',frameon=False)
    save(fig,'tissue_cases')
    d=pd.read_csv(v/'twi_lung/metrics.csv')
    fig,ax=plt.subplots(figsize=(10.6,4.4),layout='constrained')
    for offset,(k,name,color) in enumerate([('otsu','Otsu','#99704e'),('initial','Initial tissue mask','#385fad'),('final','Final tissue mask','#137674')]):
        data=d.loc[d.stage==k,['dice','iou','sensitivity','specificity']]
        assert len(data)==32
        positions=np.arange(4)+(offset-1)*.24
        ax.boxplot(data.to_numpy(),positions=positions,widths=.18,showfliers=False,patch_artist=True,
                   boxprops=dict(facecolor=color,alpha=.22),medianprops=dict(color=color,linewidth=2))
        ax.scatter(np.repeat(positions,32)+np.tile(np.linspace(-.055,.055,32),4),
                   data.to_numpy().T.ravel(),s=7,alpha=.72,c=color,label=name)
    ax.set_xticks(range(4),['Dice','IoU','Sensitivity','Specificity'])
    ax.set_xlim(-.5,3.5)
    ax.set_ylim(0,1.19)
    ax.set_yticks(np.arange(0,1.1,.2))
    ax.legend(frameon=False,ncol=3,loc='upper center')
    ax.set_title('TwI lung tissue masks   |   32 slides',loc='left',weight='bold')
    ax.spines[['top','right']].set_visible(False)
    save(fig,'twi_lung_tissue_summary')

def breast():
    table=pd.read_csv(v/'comet_breast/metrics.csv')
    method=table.groupby('method').f1.mean().idxmax()
    t=table.loc[table.method==method].sort_values('f1')
    fig,axes=plt.subplots(2,2,figsize=(10,9),layout='constrained')
    with np.load(v/'comet_breast/labels.npz') as masks:
        for rowidx,idx in enumerate([-1,0]):
            row=t.iloc[idx]
            stem=Path(row.relative_path).stem
            ref=tif.imread(base/'he'/(stem+'_GTLabelImage.tif'))
            key='NS'+stem[-2:]
            p=masks[key+'_'+method]
            for ax,m,n,name,num in zip(axes[rowidx],[ref,p],[p,ref],['Reference','Prediction'],[1,2]):
                stats,ids,hits=compare(m,n)
                assert stats['tp']==row.tp
                block=np.where(m>0,num,0)
                block[np.isin(m,ids[hits])]=3
                block[find_boundaries(m,mode='inner')]=0
                ax.imshow(block,vmin=0,vmax=3,cmap=ListedColormap(colors),interpolation='nearest')
                ax.set_title(f'{key}   {name}   |   F1 {row.f1:.3f}')
                ax.axis('off')
    fig.suptitle('COMET breast   |   '+{'cellpose_sam':'Cellpose-SAM'}.get(method,method)+'   |   IoU > 0.50',weight="bold")
    fig.legend(handles=[Patch(color=colors[i],label=k) for i,k in [(3,'Matched'),(1,'Missed reference'),(2,'Unmatched prediction')]],loc='outside lower center',ncol=3,frameon=False)
    save(fig,'cell_cases')
    a=pd.read_csv(base/'supplementary/segmentation_marker_variants_scores.csv').query("field=='Pooled'").set_index('support')
    a=a.loc[['zero','CD45','CK','ECAD'],['precision','recall','f1','mean_iou','dice']]
    a.index=['Nuclear only','CD45','CK','E-cadherin']
    a.columns=['Precision','Recall','Instance F1','Matched IoU','Foreground Dice']
    fig,ax=plt.subplots(figsize=(10.8,4.8),layout='constrained')
    a.T.plot.bar(ax=ax,rot=0,width=.78,color=['#708397','#126f68','#bf5926','#385fad'])
    ax.set_ylim(0,1);ax.legend(frameon=False,ncol=4,loc='upper center')
    ax.set_title('CellSAM v1.2   |   Support channels across 1,434 reference cells',loc='left',weight='bold')
    ax.spines[['top','right']].set_visible(False)
    save(fig,'support_channels')

def typing():
    root=base/'transfer/immunet'
    df=pd.read_csv(root/'by_tile.csv').query("model=='cellsam' and units=='raw' and tissue=='tonsils' and matching=='one_to_one' and px==7 and refT>=5 and refB>=5").sort_values('macro_F1')
    assert len(df)==15
    cm=pd.read_csv(root/'confusion.csv').query("model=='cellsam' and units=='raw' and matching=='one_to_one'")
    fig,axes=plt.subplots(1,2,figsize=(11,3.9),layout='constrained')
    for ax,i in zip(axes,[-1,0]):
        r=df.iloc[i]
        tab=cm.loc[cm.tile==r.tile].copy()
        tab['reference']=tab.reference.replace({'Other cell':'Other points','No cell':'Other points','Tumor cell':'Other points'})
        z=tab.groupby(['reference','call']).n.sum().unstack().reindex(index=['T cell','B cell','Other points'],columns=['T','B','Unknown','No match']).fillna(0).to_numpy(dtype=int)
        assert z.sum()==r.n and z[0,0]+z[1,1]==r.correct
        frac=z/z.sum(1,keepdims=True).clip(min=1)
        ax.imshow(frac,cmap='GnBu',vmin=0,vmax=1,aspect='auto')
        for (y,x),n in np.ndenumerate(z):
            ax.text(x,y,str(n),ha='center',va='center',color='white' if frac[y,x]>.6 else '#163344',weight='bold',fontsize=15)
        ax.set_xticks(range(4),['T','B','Unknown','No match'])
        ax.set_yticks(range(3),['T cell','B cell','Other points'])
        ax.set_title(f'{r.tile}   |   Macro F1 {r.macro_F1:.3f}   |   n = {r.n}')
        ax.set_xlabel('CELESTA assignment')
    fig.suptitle('ImmuNet tonsil   |   CellSAM v1.2, raw intensity, 7 px',weight='bold')
    save(fig,'phenotype_cases')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    out=p.parse_args().output
    out.mkdir(parents=True,exist_ok=True)
    tissue()
    breast()
    typing()
    print("Tissue, cell and phenotype examples agree with the underlying counts")
