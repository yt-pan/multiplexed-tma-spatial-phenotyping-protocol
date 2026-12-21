"""Regenerate the public-example figures, using only measured intensities and labeled masks."""
import argparse,os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib import patheffects as pe
from skimage.segmentation import find_boundaries
from scipy import ndimage as ndi
import tifffile as tif
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("work",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
w=a.work
d=a.output
d.mkdir(exist_ok=True,parents=True)
crop=w/"reference"
bundled=w.resolve()==(Path(__file__).resolve().parent/"results")
if bundled:crop=Path(__file__).resolve().parents[1]/"examples/core03/reference"
plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","DejaVu Sans"],"font.size":8,"font.weight":"normal","axes.spines.top":False,
 "axes.spines.right":False,"axes.linewidth":.65,"axes.titleweight":"bold","axes.titlesize":9,"xtick.labelsize":7,
 "ytick.labelsize":7,"svg.fonttype":"none","pdf.fonttype":42,"ps.fonttype":42,"text.color":"#182C36","axes.labelcolor":"#182C36",
 "axes.edgecolor":"#4E636D","xtick.color":"#334C56","ytick.color":"#334C56"})
navy="#264966";teal="#007B78";orange="#C65824";blue="#375CB2";grey="#899298"
from refit import LABELS as names
pal=[teal,orange,"#882255","#AA4499","#998833","#44AA99",blue,"#74468F",grey]
short=["B","CK8+ E-cad.+","CD1c+ CD206+","CD66+","Podoplanin+","αSMA+","Other CD45+","Other non-leukocytes","Unknown"]
grad=LinearSegmentedColormap.from_list("signal",["#F2F6F6","#98CEC8","#007D7C","#123D53"])
def save(fig,name):
    fig.canvas.draw()
    if os.getenv("FIGURE_QA"):
        from audit_panel_alignment import require_matplotlib_panel_alignment
        folder=Path(os.environ["FIGURE_QA"])
        folder.mkdir(exist_ok=True,parents=True)
        require_matplotlib_panel_alignment(fig,json_out=folder/(name+".json"))
    fig.savefig(d/(name+".svg"),dpi=450)
    fig.savefig(d/(name+".pdf"),dpi=500)
    fig.savefig(d/(name+".png"),dpi=450)
    if os.getenv("FIGURE_QA"):fig.savefig(folder/(name+".png"),dpi=300)
    plt.close(fig)
def panel(ax,l,title):
    ax.set_title(title,pad=7,loc="center")
    ax.text(-.01,1.04,l,transform=ax.transAxes,fontsize=11,fontweight="bold",va="bottom",ha="left")
def scale(ax,n,um,px):
    y=n*.934
    x=n*.94
    stroke=[pe.withStroke(linewidth=2,foreground="black")]
    ax.plot([x-um/px,x],[y,y],lw=1.8,color="white",solid_capstyle="butt",path_effects=stroke)
    ax.text(x-um/px/2,y-n*.03,f"{um} µm",color="white",ha="center",va="bottom",fontsize=7,path_effects=stroke)
def disp(x):
    lo,hi=np.percentile(x,[1,99.8])
    return np.clip((x.astype(float)-lo)/max(1,hi-lo),0,1)**.65
def rgb(n,b,c):
    n,b,c=map(disp,(n,b,c))
    return np.clip(np.stack([.22*n+.94*c,.52*n+.9*b,.96*n+.28*b+.3*c],-1),0,1)
def show(ax,x,border=None,bar=50,px=.28):
    im=x.copy()
    if border is not None:
        edge=find_boundaries(border,mode="inner")
        if x.shape[0]>500:edge=ndi.binary_dilation(edge,iterations=3)
        im[edge]=[1,.87,.28]
    ax.imshow(im,interpolation="nearest")
    ax.set_axis_off()
    scale(ax,len(im),bar,px)
def image_grid(n,m,ht):
    f,aa=plt.subplots(n,m,figsize=(7,ht),squeeze=False)
    f.subplots_adjust(left=.024,right=.976,bottom=.04,top=1-.28/ht,wspace=.075,hspace=.23)
    return f,aa
x=tif.imread(crop.parent/"crop.ome.tif" if bundled else next((crop/"01_input").rglob("*.tiff")))
base=rgb(x[0],x[13],x[11])
stages=np.load(crop/"mask_stages.npz" if bundled else next((crop/"02_qc").glob("*.npz")))
labels=tif.imread(crop/"instances.tiff" if bundled else next((crop/"04_cells/cellsam").rglob("*.tiff")))
spatial=pd.read_csv(crop/"spatial_phenotypes.csv")
fig,axes=image_grid(1,3,2.59)
excluded=base.copy()
excluded[~stages["initial"]]=excluded[~stages["initial"]]*.4+np.array([.55,.22,.04])
edge=stages["initial"]&~stages["final"]
excluded[edge]=[1,.15,.78]
for ax,letter,title,img in zip(axes.flat,"ABC",["COMET signal","Excluded pixels","Retained tissue"],[base,excluded,base]):
    panel(ax,letter,title)
    show(ax,img,stages["final"] if letter=="C" else None)
save(fig,"Figure_1")
fig,aa=image_grid(2,3,5.05)
for j,name in enumerate(["NS22","NS58"]):
    planes=np.load(w/f"fields/{name}.npz")
    composite=rgb(planes["nuclear"],planes["CD45"],planes["CK"])
    truth=tif.imread(w/f"he/Lunaphore-Breast Cancer_NS-{name[-2:]}_GTLabelImage.tif")
    sl=np.s_[384:640,384:640]
    for i,(title,mask) in enumerate(zip([name+" reference","CellSAM","Cellpose-SAM"],
            [truth,tif.imread(w/f"sam/{name}_CD45.tif"),tif.imread(w/f"cp/{name}_CD45.tif")])):
        ax=aa[j,i]
        panel(ax,"ABCDEF"[3*j+i],title)
        show(ax,composite[sl],mask[sl],bar=20,px=.390625)
save(fig,"Figure_2")
tab=pd.read_csv(crop/("singlecell_top_50_mean.csv" if bundled else "07_features/singlecell_top_50_mean.csv"))
sens=pd.read_csv(w/"sens17/sensitivity.csv").set_index("aggregation")
fig,axes=plt.subplots(1,2,figsize=(7,2.9))
fig.subplots_adjust(left=.092,right=.975,top=.86,bottom=.21,wspace=.49)
ax=axes[0];panel(ax,"A","Area before QC")
areas=tab.cell_area*.28**2
ax.hist(areas,bins=np.arange(0,171,5),color=navy,linewidth=0)
for cut,align,offset in [(34,"left",2),(2024,"right",-2)]:
    val=cut*.28**2
    ax.axvline(val,color=orange,ls="--",lw=1.25)
    ax.text(val+offset,ax.get_ylim()[1]*.92,f"{val:.2f}",ha=align,color=orange,fontsize=7.5)
ax.set(xlim=(0,170),xlabel="Mask area (µm²)",ylabel="Objects per 5 µm²")
ax=axes[1];panel(ax,"B","Change in assigned label")
ys=[2,1,0]
v=sens.loc[["mean","median","unfiltered"],"changed"].to_numpy()
ax.barh(ys,100*v/len(spatial),color=[teal,teal,navy],height=.52)
for yy,n in zip(ys,v):
    ax.text(100*n/len(spatial)+.5 if np.isfinite(n) else .5,yy,str(int(n)) if np.isfinite(n) else "Fit failed",va="center")
ax.set(yticks=ys,yticklabels=["Mean","Median","Before QC"],xlim=(0,max(25,np.nanmax(v)*120/len(spatial))),ylim=(-.6,2.6),xlabel="Retained objects with a different label (%)")
ax.tick_params(axis="y",length=0)
save(fig,"Figure_3")
fig,axes=plt.subplots(1,2,figsize=(10,5.4))
fig.subplots_adjust(left=.085,right=.93,bottom=.28,top=.89,wspace=.60)
ax=axes[0];panel(ax,"A","Core03 phenotypes")
def plotmap(ax,compact=False):
    for label,col in zip(names,pal):
        grp=spatial[spatial["Final cell type"]==label]
        ax.scatter(grp.centroid_x*.28,grp.centroid_y*.28,color=col,s=3.6 if not compact else 2,linewidths=0)
    ax.set(xlim=(0,268.8),ylim=(268.8,0),aspect="equal",xticks=[0,100,200],yticks=[0,100,200])
    if compact:ax.set_axis_off()
    else:ax.set(xlabel="Local x (µm)",ylabel="Local y (µm)")
plotmap(ax)
heat=pd.read_csv(w/"sens17/phenotypes.csv",index_col=0).loc[names]
ax=axes[1];panel(ax,"B","Marker intensity")
data=heat.drop(columns=["cell_area","n","percent"]).T
z=np.log1p(data.T.to_numpy())
im=ax.imshow(z,cmap=grad,vmin=0,vmax=z.max(),aspect="auto",interpolation="nearest")
fig.colorbar(im,ax=ax,fraction=.047,pad=.035,label="ln(1 + median intensity)")
ax.set_xticks(range(len(data)),[s.split(" - ")[0] for s in data.index],rotation=55,ha="right")
ax.set_yticks(range(len(names)),short)
for i,c in enumerate(pal):ax.get_yticklabels()[i].set_color(c)
ax.tick_params(length=0)
for sp in ax.spines.values():sp.set_visible(False)
fig.legend([Line2D([],[],marker="o",ms=5,color=c,ls="") for c in pal],
           [f"{l}   {int(n):,} ({100*n/len(spatial):.1f}%)" for l,n in zip(short,heat.n)],
           loc="lower center",ncol=3,frameon=False,fontsize=7.5,bbox_to_anchor=(.52,-.005),columnspacing=3,handletextpad=.3)
save(fig,"Figure_4")
fig,axes=plt.subplots(1,2,figsize=(7,3.32))
fig.subplots_adjust(left=.206,right=.98,bottom=.19,top=.865,wspace=.16)
methods=["CellSAM","Cellpose-SAM","Cellpose","StarDist","MEDIAR","InstanSeg","Watershed"]
scores=pd.read_csv(w/"scores.csv")
for i,fields in enumerate([["NS22","NS58","NS93","Pooled"],["Prec.","Recall","PQ","Dice"]]):
    ax=axes[i]
    panel(ax,"AB"[i],["COMET breast  |  Instance F1","Pooled across three fields"][i])
    if i:
        grid=scores.query("field=='Pooled'").set_index("method").loc[methods,["precision","recall","pq","dice"]].to_numpy()
    else:
        grid=scores.pivot(index="method",columns="field",values="f1").loc[methods,fields].to_numpy()
    if not np.isfinite(grid).all():raise ValueError("Incomplete benchmark")
    ax.imshow(grid,cmap=grad,vmin=.20,vmax=.90,aspect="auto",interpolation="nearest")
    for r in range(len(methods)):
        for c in range(4):
            v=grid[r,c]
            ax.text(c,r,f"{v:.3f}",ha="center",va="center",color="white" if v>.59 else "#071C24",fontsize=7.4,fontweight="bold" if not i and c==3 else "normal")
    ax.set_xticks(range(4),fields)
    ax.set_yticks(range(len(methods)),["CellSAM","Cellpose-SAM","Cellpose","StarDist","MEDIAR","InstanSeg","Watershed"] if not i else [""]*len(methods))
    ax.tick_params(length=0)
    for sp in ax.spines.values():sp.set_visible(False)
    if not i:ax.axvline(2.5,color="white",lw=1.7)
fig.text(.545,.028,"Instance matching at IoU > 0.50     •     Dice measures foreground overlap",ha="center",fontsize=8)
save(fig,"Figure_5")
fig,axes=plt.subplots(1,3,figsize=(7,3.42))
fig.subplots_adjust(left=.025,right=.975,bottom=.20,top=.82,wspace=.10)
fig.text(.5,.92,"From multiplexed COMET images to spatial phenotype tables",ha="center",fontsize=11,weight="bold")
show(axes[0],base,stages["final"])
show(axes[1],base[320:640,320:640],labels[320:640,320:640],bar=20)
plotmap(axes[2],True)
for ax,title,count in zip(axes,["Tissue selection","CellSAM masks","CELESTA labels"],
           ["960 × 960 px crop",f"{len(tab):,} objects",f"{len(spatial):,} rows, {int(heat.loc['Unknown','n'])} unassigned"]):
    ax.text(.5,-.09,title,transform=ax.transAxes,weight="bold",ha="center",va="top",fontsize=9)
    ax.text(.5,-.18,count,transform=ax.transAxes,ha="center",va="top",fontsize=7.6)
save(fig,"Graphical_abstract")



# All completely lost objects in the COMET tissue-retention stress test.
fig,axes=image_grid(2,3,4.98)
for i,(field,cell,x0,y0) in enumerate([("22",322,540,512),("58",3,109,23)]):
    data=np.load(w/f"fields/NS{field}.npz")
    ref=tif.imread(w/f"he/Lunaphore-Breast Cancer_NS-{field}_GTLabelImage.tif")
    keep=np.load(next((w/f"tissue/{field}").glob("*.npz")))["final"]
    assert np.any(ref==cell) and not np.any(keep[ref==cell])
    s=np.s_[y0:y0+192,x0:x0+192]
    base1=rgb(data["nuclear"],data["CD45"],data["CK"])[s]
    for j,(title,border) in enumerate([(f"NS{field} signal",None),(f"Reference ID {cell}",ref[s]==cell),("Tissue decision",keep[s])]):
        ax=axes[i,j]
        panel(ax,"ABCDEF"[i*3+j],title)
        pic=base1.copy()
        if j==2:
            pic[~keep[s]]=pic[~keep[s]]*.53+[.35,.08,.12]
            pic[find_boundaries(ref[s]==cell,mode="inner")]=[.2,1,1]
        show(ax,pic,border,bar=20,px=.390625)
save(fig,"Figure_S1")
# Same field, different display channels. Outline colors encode assigned labels.
fig,axes=image_grid(1,3,2.66)
s=np.s_[0:256,224:480]
pic=rgb(x[0],x[13],x[11])[s]
pic2=rgb(x[0],x[5],x[11])[s]
pic3=np.repeat((.45*disp(x[0])[s])[...,None],3,axis=-1)
for key,col in zip(names,pal):
    relabel=labels[s].copy()
    relabel[~np.isin(relabel,spatial.loc[spatial["Final cell type"]==key,"cell_id"])]=0
    pic3[find_boundaries(relabel,mode="inner")]=matplotlib.colors.to_rgb(col)
for ax,letter,title,v in zip(axes.flat,"ABC",["DAPI / CD45 / CD20","DAPI / E-cad. / CD20","Assigned regions"],[pic,pic2,pic3]):
    panel(ax,letter,title)
    show(ax,v,bar=20)
save(fig,"Figure_S2")

# RNA check on independently generated COMET masks.
if not (w/"projectRNA/detection.csv").is_file():
    print("Figure S3 needs projectRNA/detection.csv. Run project_rna.py with all three masks.")
    raise SystemExit(0)
proj=pd.read_csv(w/"projectRNA/detection.csv").query('quality=="QV20"').copy()
proj["percent"]=100*proj.positive/proj.n
fig,axes=plt.subplots(1,3,figsize=(7,2.94))
fig.subplots_adjust(left=.171,right=.977,top=.80,bottom=.316,wspace=.22)
for i,(key,title) in enumerate([("crop","Crop · CellSAM"),("full","Core · CellSAM"),("swap","Crop · CP")]):
    ax=axes[i]
    panel(ax,"ABC"[i],title)
    for j,(name,gene) in enumerate(zip([names[0],names[6],names[1]],["B_RNA","T_myeloid_RNA","Epithelial_RNA"])):
        tmp=proj[(proj.run==key)&(proj.phenotype==name)&(proj.module==gene)]
        observed=(tmp.dx==0)&(tmp.dy==0)
        if tmp.empty:
            ax.text(3,2-j,"No cells",va="center")
            continue
        original=tmp.loc[observed,"percent"].item()
        shifted=tmp.loc[~observed,"percent"].to_numpy()
        assert len(shifted)==4
        ax.plot([shifted.min(),shifted.max()],[2-j,2-j],lw=2.4,color="#6D757A",solid_capstyle="round",zorder=2)
        ax.scatter(shifted,[2-j]*4,s=13,c="#6D757A",zorder=3)
        ax.scatter([original],[2-j],s=37,edgecolors="white",linewidths=.55,marker="D",color=pal[[0,6,1][j]],zorder=4)
    ax.set_axisbelow(True)
    ax.set_xlim(-5,105);ax.set_ylim(-.44,2.45)
    ax.set_xticks([0,25,50,75,100])
    ax.set_yticks([2,1,0],["B candidate","Other CD45+","E-cadherin+"] if i==0 else [""]*3)
    ax.tick_params(axis='y',length=0)
    ax.grid(axis='x',color="#DDE4E5",lw=.65)
    ax.spines["left"].set_visible(False)
fig.text(.575,.146,"Objects with matching RNA detected (%)",ha="center",fontsize=8)
fig.legend(handles=[Line2D([],[],ls="",marker="D",color=teal,markersize=5,label="Registered positions"),
        Line2D([],[],lw=2,marker="o",color="#6D757A",markersize=3,label="Four 14 µm shifts")],
        loc="lower center",ncol=2,frameon=False,bbox_to_anchor=(.57,-.017),fontsize=7.7)
save(fig,"Figure_S3")

# Sensitivity to segmentation and spatial coordinates.
extra=w/"extended"
if not (extra/"pairs.csv").is_file():
    print("Run qa_tables.py before drawing Figures S4 and S5.")
    raise SystemExit(0)
pairs=pd.read_csv(extra/"pairs.csv")
fits=pd.read_csv(extra/"refits.csv").query("permutation_seed>0")
fig,axes=plt.subplots(1,2,figsize=(7,2.76))
fig.subplots_adjust(left=.087,right=.975,top=.83,bottom=.215,wspace=.36)
ax=axes[0]
panel(ax,"A","Shared neighbors")
for k,offset,color,title in [("paired",-.18,teal,"Paired only"),("all",.18,navy,"All retained")]:
    ax.bar(np.arange(6)+offset,np.bincount(pairs[k+"_common"],minlength=6)*100/len(pairs),.35,color=color,label=title)
ax.set(xticks=np.arange(6),xlabel="Common IDs among five nearest",ylabel="Matched objects (%)",ylim=(0,85))
ax.legend(frameon=False,loc="upper left",fontsize=7.2)
ax=axes[1]
panel(ax,"B","Coordinate refits")
for i,tag in enumerate(["full","crop","swap"]):
    y=100*fits.loc[fits.run==tag,"fraction"].to_numpy()
    ax.scatter(i+np.linspace(-.22,.22,len(y)),y,s=10,color=[teal,blue,orange][i],alpha=.77,edgecolors="none")
    ax.plot([i-.29,i+.29],[np.median(y)]*2,lw=1.4,color="#152632")
ax.set(xlim=(-.55,2.55),ylim=(0,max(1,115*fits.fraction.max())),ylabel="Changed assignments (%)")
ax.set_xticks([0,1,2],["Full core","Crop","Crop CP"])
save(fig,"Figure_S4")

fig,axes=plt.subplots(1,2,figsize=(7,2.92))
fig.subplots_adjust(left=.105,right=.976,top=.83,bottom=.22,wspace=.35)
ax=axes[0]
panel(ax,"A","Unassigned by site")
grid=pd.read_csv(extra/"strata.csv").query("run=='full' and variable=='grid_yx'")
z=np.full((4,4),np.nan)
for record in grid.itertuples():
    z[tuple(map(int,record.bin.split(",")))]=100*record.rate
if not np.isfinite(z).all():raise ValueError("Empty subregion")
ax.imshow(z,cmap=grad,aspect="auto",vmin=0,vmax=50,interpolation="nearest")
for (r,c),v in np.ndenumerate(z):
    ax.text(c,r,f"{v:.1f}%",fontsize=7.5,va="center",ha="center",color="white" if v>28 else "#142F36")
ax.set(xticks=np.arange(4),yticks=np.arange(4),xlabel="Core column",ylabel="Core row")
ax.tick_params(length=0)
for sp in ax.spines.values():sp.set_visible(False)
ax=axes[1]
panel(ax,"B","DAPI intensity")
q=pd.read_csv(extra/"strata.csv").query("variable=='DAPI'")
for tag,color,style,title in [("full",teal,"o","Full core"),("crop",blue,"s","Crop"),("swap",orange,"^","Crop CP")]:
    y=100*q.loc[q.run==tag,"rate"].to_numpy()
    ax.plot([1,2,3,4],y,marker=style,ms=4,color=color,lw=1.2,label=title)
ax.set(xlim=(.8,4.2),ylim=(0,max(41,q.rate.max()*115)),xticks=[1,2,3,4],xlabel="Within-run quartile (low to high)",ylabel="Unassigned (%)")
ax.legend(frameon=False,fontsize=7.3)
save(fig,"Figure_S5")

# Geometry examples selected by fixed flags, window containment and area, without using intensities.
geo=pd.read_csv(extra/"crop_qc.csv")
paired=set(pd.read_csv(extra/"pairs.csv").cellsam)
cp_mask=np.load(w/"tonsil/swap.npz")["mask"]
cp_ids=pd.read_csv(extra/"swap_qc.csv").cell_id.to_numpy()
cp_mask=np.where(np.isin(cp_mask,cp_ids),cp_mask,0)
assert len(geo)==len(spatial) and paired.issubset(set(geo.cell_id))
fig,axes=image_grid(3,3,7.18)
for row,subset in enumerate([geo[~geo.multi & ~geo.centroid_out & geo.cell_id.isin(paired)],
                            geo[geo.multi & geo.outside_largest_10pct & geo.centroid_out],
                            geo[~geo.multi & geo.centroid_out]]):
    for cell in subset.assign(diff=abs(subset.area-subset.area.median())).sort_values(["diff","cell_id"]).itertuples():
        cx,cy=int(np.rint(cell.centroid_x)),int(np.rint(cell.centroid_y))
        if min(cx,cy,960-cx,960-cy)<40:continue
        win=np.s_[cy-40:cy+40,cx-40:cx+40]
        obj=labels[win]==cell.cell_id
        if obj.sum()==cell.area:break
    else:raise ValueError("No complete illustration")
    print("S6",cell.cell_id,cx,cy,cell.area,cell.components,cell.largest,cell.centroid_label)
    for col,title in enumerate(["Source signal",f"CellSAM ID {cell.cell_id}","Cellpose-SAM"]):
        ax=axes[row,col]
        panel(ax,"ABCDEFGHI"[3*row+col],title)
        region=base[win].copy()
        if col==1:
            region[~obj]*=.28
            region[find_boundaries(obj,mode="inner")]=[1,.86,.16]
        show(ax,region,cp_mask[win] if col==2 else None,bar=5)
        if col:
            ax.plot(40,40,marker="+",color="white",ms=9,mew=1.2,
                    path_effects=[pe.withStroke(linewidth=2.5,foreground="black")])
save(fig,"Figure_S6")
