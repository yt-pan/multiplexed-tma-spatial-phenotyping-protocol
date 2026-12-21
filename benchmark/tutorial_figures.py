"""Figures for the Core03 tutorial, drawn from Step 1–11 results."""
import argparse, json
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
import tifffile
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from skimage.segmentation import find_boundaries

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('run',type=Path,help='Manual watershed run')
parser.add_argument('out',type=Path)
args=parser.parse_args()
run=args.run
args.out.mkdir(parents=True,exist_ok=True)
summary=json.loads((run/'summary.json').read_text())
assert summary['mode']=='crop' and summary['final_method']=='watershed'
stem='DUCHINI2026/DUCHINI2026_core03crop.tiff'
image=tifffile.imread(run/'01_input'/stem)
assert image.shape==(16,960,960)
tissue=tifffile.imread(run/'02_tissue'/stem)[-1]>0
with np.load(next((run/'02_qc').glob('*stages.npz'))) as z:
    initial=z['initial']
    np.testing.assert_array_equal(tissue,initial & ~z['blur'])
labels=tifffile.imread(next((run/'04_cells/watershed').glob('*cell_mask.tiff')))
with tifffile.TiffFile(run/'05_merged'/stem) as f:
    names=[v.attrib['Name'] for v in ET.fromstring(f.ome_metadata).findall('.//{*}Channel')]
    np.testing.assert_array_equal(labels,f.series[0].pages[names.index('cell_mask')].asarray())
    np.testing.assert_array_equal(tissue,f.series[0].pages[names.index('tissue_mask')].asarray())
fg=pd.read_csv(run/'07_features/singlecell_top_50_mean.csv')
kept=pd.read_csv(run/'08_qc/filtered_singlecell.csv')
features=pd.read_csv(run/'09_prepared/celesta_input.csv',index_col=0)
sp=pd.read_csv(run/'spatial_phenotypes.csv')
assert set(sp.unique_cell_id)==set(kept.unique_cell_id)==set(features.index)
assert len(fg)==summary['segmented_cells'] and len(sp)==summary['retained_cells']
blue='#305986'
green='#00786d'
red='#bf513d'
def fig(n=1,size=(10.6,4.6)):
    f,axes=plt.subplots(1,n,figsize=size,layout='constrained',squeeze=False)
    return f,axes[0]
def save(f,name):
    f.savefig(args.out/('core03_'+name+'.png'),dpi=160)
    plt.close(f)
def plane(i):
    a=image[i].astype(float)
    return np.clip(a/max(1,np.percentile(a,99.8)),0,1)
rgb=np.stack([plane(11),plane(13),plane(0)],axis=2)
def photo(ax,x,title):
    ax.imshow(x)
    ax.plot([44,44+50/.28],[896,896],color='white',lw=2.4)
    ax.text(44,867,'50 µm',color='white',size=10)
    ax.set_title(title,size=12)
    ax.axis('off')
f,axes=fig(3,(11.5,4))
for a,x,k in zip(axes,[plane(0),plane(13),rgb],['0   DAPI','13   CD45','DAPI · CD45 · CD20 (red)']):
    photo(a,np.repeat(x[...,None],3,axis=2) if x.ndim==2 else x,k)
save(f,'step01_input')
f,axes=fig(3,(11.5,4))
outlined=rgb.copy()
outlined[find_boundaries(tissue)]=[.2,1,.5]
excluded=rgb.copy()
excluded[~tissue]=.52*excluded[~tissue]+.48*np.array([1,.35,.1])
for a,x,k in zip(axes,[rgb,excluded,outlined],['Fluorescence','Excluded pixels (orange)','Final tissue boundary']):
    photo(a,x,k)
save(f,'step02_tissue')
boundary=rgb.copy()
boundary[find_boundaries(labels,mode='inner')]=[1,.84,.31]
f,axes=fig(2,(10,5))
photo(axes[0],rgb,'DAPI · CD45 · CD20')
photo(axes[1],boundary,f'Seeded watershed   |   {len(fg):,} instances')
save(f,'step04_downstream_cells')
f,axes=fig(3,(11.6,4))
for a,x,k in zip(axes,[outlined,boundary,find_boundaries(labels)],['16   Tissue label','18   Cell label outlines','19   Cell boundaries']):
    photo(a,x if x.ndim==3 else np.repeat(x[...,None],3,axis=2).astype(float),k)
save(f,'step05_merged')
f,axes=fig(2,(10.8,4.3))
for ax,i in zip(axes,[0,13]):
    x=image[i]
    bins=np.linspace(0,np.percentile(x,99.9),65)
    for select,name,c in [(~tissue,'Outside tissue',red),(tissue,'Inside tissue',green)]:
        values=x[select]
        ax.hist(np.minimum(values,bins[-1]),bins=bins,weights=np.ones(len(values))/len(values),color=c,histtype='step',lw=2,label=name)
    ax.set_title(names[i])
    ax.set_xlabel('Intensity (upper 0.1% in final bin)')
    ax.set_ylabel('Pixel fraction')
    ax.legend(frameon=False)
save(f,'step06_background_qc')
def spatialaxes(a):
    a.set(xlim=(0,960*.28),ylim=(960*.28,0),xlabel='x (µm)',ylabel='y (µm)')
    a.set_aspect('equal')
f,axes=fig(2,(10,4.5))
for a,k in zip(axes,['CD45 - TRITC','CD20 - TRITC']):
    c=fg[k]
    pts=a.scatter(fg.centroid_x*.28,fg.centroid_y*.28,c=c,s=9,vmin=0,vmax=c.quantile(.99),cmap='viridis')
    spatialaxes(a)
    a.set_title(k.split(' - ')[0]+'   |   Top-half mean')
    f.colorbar(pts,ax=a,shrink=.78)
save(f,'step07_features')
f,axes=fig(1,(9,3.8))
a=axes[0]
edges=np.geomspace(1,fg.cell_area.max()+1,50)
a.hist([kept.cell_area,fg[~fg.cell_id.isin(kept.cell_id)].cell_area],bins=edges,stacked=True,color=[green,red],label=['Retained','Excluded'])
for limit in [34,2024]:
    a.axvline(limit,ls='--',color='#183451')
a.set(xscale='log',xlabel='Cell area (px², log scale)',ylabel='Number of objects')
a.legend(frameon=False)
save(f,'step08_cell_qc')
f,axes=fig(1,(11,4.7))
a=axes[0]
data=features.iloc[:,2:]
assert data.shape==(len(sp),15)
a.boxplot(np.log1p(data.values),showfliers=False)
a.set_xticks(range(1,16),[s.split(' - ')[0] for s in data.columns],rotation=35,ha='right')
a.set_ylabel('log(1 + intensity) for display')
a.set_title(f'CELESTA input   |   {len(data):,} cells, 15 protein markers',loc='left')
save(f,'step09_celesta_input')
def phenotypes(df,filename,title):
    counts=df['Final cell type'].value_counts()
    colors=dict(zip(counts.index,plt.get_cmap('tab10').colors))
    colors['Unknown']='#8996a8'
    f,axes=fig(1,(10,4.3))
    a=axes[0]
    bars=a.barh(counts.index,counts.values,color=[colors[s] for s in counts.index])
    a.invert_yaxis()
    a.bar_label(bars,labels=[f'{n:,} ({n/len(df):.1%})' for n in counts],padding=4)
    a.set_xlim(0,counts.max()*1.4)
    a.set_xlabel('Retained cells')
    a.set_title(title,loc='left')
    save(f,filename)
    f,axes=fig(1,(9.3,5))
    a=axes[0]
    for k,n in counts.items():
        part=df[df['Final cell type']==k]
        a.scatter(part.centroid_x*.28,part.centroid_y*.28,s=10,color=colors[k],label=f'{k} ({n})')
    a.legend(frameon=False,bbox_to_anchor=(1.02,.5),loc='center left',markerscale=1.8)
    spatialaxes(a)
    a.set_title(title)
    save(f,'step11_spatial_export' if filename.startswith('step') else 'cellsam_spatial')
phenotypes(sp,'step10_phenotypes','Core03   |   Seeded watershed')
phenotypes(pd.read_csv(Path(__file__).resolve().parents[1]/'examples/core03/reference/spatial_phenotypes.csv'),'cellsam_phenotypes','Core03   |   CellSAM v1.2')
f,axes=fig(1,(9.5,3))
a=axes[0]
n=[len(fg),len(kept),int((sp['Final cell type']!='Unknown').sum()),int((sp['Final cell type']=='Unknown').sum())]
bars=a.barh(['Segmented','Retained','Named','Unassigned'],n,color=[blue,green,green,'#8996a8'])
a.invert_yaxis()
a.bar_label(bars,padding=5)
a.set_xlim(0,max(n)*1.11)
a.set_xlabel('Number of cells')
save(f,'current_summary')
tab=[]
for method in ['sum','mean','median','top_50_mean']:
    d=pd.read_csv(run/f'07_features/singlecell_{method}.csv').set_index('cell_id').loc[kept.cell_id]
    for channel in ['DAPI','CD45 - TRITC','CD20 - TRITC','vimentin - TRITC']:
        tab.append((method,channel,len(d),d[channel].median(),int((d[channel]==0).sum())))
pd.DataFrame(tab,columns=['method','channel','n','median','zeros']).to_csv(args.out/'intensity_summary.csv',index=False)
print('Verified Core03 tissue, cell labels and phenotype IDs. Saved figures and intensity summaries.')
