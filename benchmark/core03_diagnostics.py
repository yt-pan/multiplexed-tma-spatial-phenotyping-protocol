"""Core03 diagnostic refit. Call phenotypes before cell area filtering for comparison only."""
import argparse
from pathlib import Path
import os, sys, subprocess, json
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import tifffile
from skimage.segmentation import find_boundaries

repo=Path(__file__).resolve().parents[1]
ex=repo/'examples/core03'
def analyze(run, out, rscript):
    out.mkdir(parents=True)
    raw=run/'07_features/singlecell_top_50_mean.csv'
    prep=out/'all_input'
    calls=out/'all_calls'
    subprocess.run([sys.executable,repo/'scripts/step09_prepare_celesta/scripts/prepare_celesta_input.py',
        '--singlecell_csv',raw,'--signature_matrix',ex/'signature.csv','--output_dir',prep],check=True)
    subprocess.run([rscript,repo/'scripts/step10_celesta/run_celesta.R','--input_table',prep/'celesta_input.csv',
        '--signature_matrix',prep/'celesta_signature_matrix.csv','--output_dir',calls,'--project_title','before_filtering',
        '--seed','17','--max_iteration','10','--cell_change_threshold','0.01'],check=True)
    cells=pd.read_csv(raw).set_index('unique_cell_id',verify_integrity=True)
    spatial=pd.read_csv(run/'spatial_phenotypes.csv').set_index('unique_cell_id',verify_integrity=True)
    pred=pd.read_csv(calls/'celesta_cell_assignments.csv').set_index('cell_id',verify_integrity=True)['Final cell type']
    assert set(cells.index)==set(pred.index)
    kept=cells.index.isin(spatial.index)
    panel=json.loads((ex/'panel.json').read_text())
    assert np.array_equal(kept,cells.cell_area.between(panel['min_area_px'],panel['max_area_px']))
    table=pd.crosstab(pred.reindex(cells.index),np.where(kept,'Retained','Removed')).reindex(columns=['Removed','Retained'],fill_value=0)
    table['Total']=table.sum(axis=1)
    table['Removed_fraction']=table.Removed/table.Total
    table.sort_values('Total',ascending=False).to_csv(out/'area_filter_by_candidate.csv')
    pd.crosstab(pred.loc[spatial.index].rename('Before'),spatial['Final cell type'].rename('After')).to_csv(out/'refit_transitions.csv')
    retained=cells.loc[spatial.index]
    markers=list(pd.read_csv(prep/'celesta_signature_matrix.csv').columns[2:])
    assert len(markers)==15
    cls=spatial['Final cell type']
    xy=spatial[['centroid_x','centroid_y']].to_numpy()
    idx=cKDTree(xy).query(xy,k=6)[1]
    idx=np.array([row[row!=i][:5] for i,row in enumerate(idx)])
    unknown=(cls=='Unknown').to_numpy()
    status=np.where(unknown,'Unknown','Named')
    d=retained[['DAPI','cell_area']].copy()
    d['unknown_neighbours']=unknown[idx].mean(axis=1)
    g=d.groupby(status)
    diag=g.median()[['DAPI','cell_area']]
    diag['n']=g.size()
    diag['mean_unknown_neighbours']=g.unknown_neighbours.mean()
    diag['random_expectation']=[(unknown.sum()-int(k=='Unknown'))/(len(status)-1) for k in diag.index]
    diag.to_csv(out/'unassigned.csv')
    print(table.to_string(),diag.to_string(),sep='\n')
    overlap=pd.read_csv(run/'tissue_overlap.csv').set_index('unique_cell_id').loc[spatial.index]
    sensitivity=pd.concat([cls.value_counts(),cls[overlap.fraction_inside_tissue>0].value_counts(),
        cls[overlap.fraction_inside_tissue>=.5].value_counts(),cls[overlap.centroid_inside_tissue].value_counts()],axis=1)
    sensitivity.columns=['all','any_overlap','at_least_half','centroid_inside']
    sensitivity.fillna(0).astype(int).to_csv(out/'boundary_sensitivity.csv')
    marks=retained[markers].groupby(cls).median().reindex(cls.value_counts().index)
    marks.to_csv(out/'median_expression.csv')
    scale=retained[markers].quantile(.99).replace(0, np.nan)
    relative=marks.div(scale).clip(0,1)
    fig,ax=plt.subplots(figsize=(12.2,5.3), layout='constrained')
    im=ax.imshow(relative,aspect='auto',cmap='viridis',vmin=0,vmax=1)
    ax.set_yticks(range(len(marks)),[k+'  ('+str(cls.value_counts()[k])+')' for k in marks.index])
    ax.set_xticks(range(15),[k.split(' - ')[0] for k in markers],rotation=35,ha='right')
    ax.set_title('Core03   |   Median marker intensity by assigned phenotype',loc='left',pad=14)
    fig.colorbar(im,ax=ax,label='Median / marker p99',shrink=.78)
    fig.savefig(out/'marker_heatmap.png',dpi=165)
    plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(12.6,4.5),layout='constrained')
    image=tifffile.imread(ex/'crop.ome.tif')
    mask=tifffile.imread(next((run/'04_cells').glob('*/*_cell_mask.tiff')))
    for ax,(k,channel) in zip(axes,[('CD20+ B cells',11),('CD66+ myeloid-like cells',10),('Unknown',13)]):
        def norm(i):
            a=image[i].astype(float)
            return np.clip(a/max(np.percentile(a,99.8),1),0,1)
        rgb=np.stack([norm(0)*.35,norm(channel),norm(0)],axis=-1)
        pos=np.isin(mask,retained.loc[cls==k,'cell_id'].to_numpy())
        rgb[find_boundaries(mask,mode='inner') & pos]=[1,.64,.17]
        ax.imshow(rgb)
        ax.plot([40,40+50/.28],[901,901],color='white',lw=2)
        ax.text(40,873,'50 µm',color='white')
        ax.set_title(k+'   |   '+str((cls==k).sum()),fontsize=11)
        ax.set_xlabel('DAPI  +  '+['CD20','CD66','CD45'][[11,10,13].index(channel)])
        ax.set_xticks([]);ax.set_yticks([])
    fig.savefig(out/'phenotype_overlay.png',dpi=190)
    plt.close(fig)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('run',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--rscript',default='Rscript')
    a=p.parse_args()
    analyze(a.run.resolve(),a.output.resolve(),a.rscript)
