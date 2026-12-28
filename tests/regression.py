"""Run in the image environment. Optional background test creates its own calibrated controls."""
import os,sys,subprocess,tempfile,json,importlib.util,unittest
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile as tif
from scipy.optimize import linear_sum_assignment
ROOT=Path(__file__).resolve().parents[1]
def script(i):
    return next((ROOT/"scripts").glob(f"step{i:02}*/scripts/*.py"))
def load(p):
    spec=importlib.util.spec_from_file_location(p.stem,p)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
score=load(ROOT/"benchmark/score.py")
features=load(script(7))
merge=load(script(5))

class Checks(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.w=Path(self.tmp.name)
    def job(self,i,*args,error=None):
        if i==11:cmd=[os.getenv("R_SCRIPT_BIN","Rscript"),next((ROOT/"scripts").glob("step11*/*.R"))]
        else:cmd=[sys.executable,script(i)]
        r=subprocess.run([*cmd,*args],capture_output=True,text=True,encoding="utf8",errors="replace",env=dict(os.environ,MPLBACKEND="Agg"))
        log=r.stdout+r.stderr
        if error:
            self.assertNotEqual(r.returncode,0,log)
            self.assertIn(error,log)
        else:self.assertEqual(r.returncode,0,log)
    def image(self):
        x=np.arange(3*64*75,dtype=np.uint16).reshape(3,64,75)
        x[2]=8000
        tif.imwrite(self.w/"source.tiff",x,ome=True,photometric="minisblack",metadata={
            "axes":"CYX","Channel":{"Name":["DAPI","CD45","TRITC"]},"PhysicalSizeX":.3,"PhysicalSizeY":.25})
        return x
    def crop(self,rows,error=None,allow=False):
        (self.w/"Slide.csv").write_text("Core ID,y,x\n"+rows)
        self.job(1,"--slide_image_path",self.w/"source.tiff","--dearray_coor_csv_path",self.w/"Slide.csv",
                 "--output_dir",self.w/"raw",*(["--allow-overlap"] if allow else []),error=error)
    def test_custom_panel_names(self):
        self.assertEqual(features.canonical_channel_name(" #946;Probe"), "βProbe")
        self.assertEqual(features.canonical_channel_name("Signal_outline"), "Signal_outline")
        self.assertEqual(merge.load_dye_map(None), {})
        for i, name in enumerate(["DNA_A", "DNA_B"]):
            tif.imwrite(self.w/f"sample_{i}.tiff", np.zeros((2,32,32), np.uint16),
                        ome=True, photometric="minisblack",
                        metadata={"axes":"CYX","Channel":{"Name":[name,"Membrane"]}})
        self.job(2, "--input_dir",self.w,"--output_dir",self.w/"out",
                 "--n_workers","1",error="Channel order or panel differs")

    def test_segmentation_spacing_and_indices(self):
        runner=ROOT/"scripts/step03_cell_segmentation/scripts/run_segmentation_benchmark.py"
        tif.imwrite(self.w/"custom_mask.tif",np.zeros((3,32,32),np.uint16),
                    metadata={"axes":"CYX"},photometric="minisblack")
        for options,message in [
            (["--methods","instanseg"],"positive --pixel-size"),
            (["--methods","watershed","--metrics","cse","--evaluator-python",sys.executable],"positive --pixel-size"),
            (["--methods","watershed","--input-has-tissue-mask","--support-index","2"],"selects the tissue mask")]:
            result=subprocess.run([sys.executable,runner,"--input-dir",self.w,"--output-dir",self.w/"out",*options],
                                  text=True,capture_output=True)
            self.assertNotEqual(result.returncode,0)
            self.assertIn(message,result.stderr)

    def test_crop(self):
        x=self.image()
        self.crop("00,,\n01,2:51,1:54\n02,0:64,0:75\n",allow=True)
        np.testing.assert_array_equal(tif.imread(self.w/"raw/Slide/Slide_01.tiff"),x[:,2:51,1:54])
        np.testing.assert_array_equal(tif.imread(self.w/"raw/Slide/Slide_02.tiff"),x)
    def test_reject_bad_coordinates(self):
        self.image()
        for rows,msg in [("A,0:2,2:5\na,0:1,2:5","Duplicate"),("A,0:65,2:5","Invalid bounds"),
                         ("A,1:4,","both coordinate"),("A,2:1,1:2","Invalid bounds"),("../,2:4,1:2","Invalid core")]:
            self.crop(rows,msg)
    def test_overlap_guard(self):
        self.image()
        self.crop("A,0:25,0:24\nB,23:30,22:34",error="Overlapping")
        self.crop("A,0:25,0:24\nB,25:30,0:24")

    def test_nuclear_ids_survive(self):
        self.image()
        self.crop("01,0:64,0:75")
        for f in ["cell","nuclei","tissue"]:
            (self.w/f).mkdir()
        labels=np.ones((64,75),dtype="uint16")
        nuclei=np.zeros(labels.shape,dtype="uint32")
        nuclei[3:11,7:21]=82001
        tif.imwrite(self.w/"cell/Slide_01_cellsam_mask.tiff",labels)
        tif.imwrite(self.w/"nuclei/Slide_01_nucleus_mask.tiff",nuclei)
        tif.imwrite(self.w/"tissue/Slide_01_tissue_mask.tiff",labels)
        self.job(5,"--raw_core_dir",self.w/"raw/Slide","--tissue_dir",self.w/"tissue","--cell_mask_dir",self.w/"cell",
                 "--nucleus_mask_dir",self.w/"nuclei","--output_dir",self.w/"out","--dye_map_json",ROOT/"data/input/metadata/dye_map_none.json","--n_workers","1")
        z=tif.imread(self.w/"out/Slide_01.tiff")
        np.testing.assert_array_equal(z[5],nuclei)
        np.testing.assert_array_equal(z[7],labels)

    def test_uint32_and_background(self):
        x=self.image()
        self.crop("01,0:64,0:75")
        for folder in ["mask","tissue"]:(self.w/folder).mkdir()
        m=np.zeros(x.shape[1:],"uint32")
        m[1:17,1:15]=65535
        m[23:41,5:16]=70001
        tif.imwrite(self.w/"mask/Slide_01_cellsam_mask.tiff",m)
        tif.imwrite(self.w/"tissue/Slide_01_tissue_mask.tiff",np.ones_like(m,dtype="uint8"))
        mapping=self.w/"map.json"
        mapping.write_text('{"CD45":"TRITC"}')
        out=self.w/"merged/Slide"
        self.job(5,"--raw_core_dir",self.w/"raw/Slide","--tissue_dir",self.w/"tissue","--cell_mask_dir",self.w/"mask",
                 "--output_dir",out,"--dye_map_json",mapping,"--n_workers","1")
        with tif.TiffFile(out/"Slide_01.tiff") as f:
            z=f.asarray()
            self.assertEqual(z.dtype,np.uint32)
            self.assertEqual(f.series[0].axes,"CYX")
            self.assertIn('PhysicalSizeY="0.25"',f.ome_metadata)
        np.testing.assert_array_equal(z[:3],x)
        np.testing.assert_array_equal(z[5],m)
        np.testing.assert_array_equal(z[-1],np.maximum(x[1].astype(int)-8000,0))
        self.job(6,"--input_dir",out,"--output_dir",self.w/"bg","--dye_map_json",mapping,"--n_workers","1")
        self.job(7,"--input_dir",out,"--output_dir",self.w/"features",
                 "--aggregations","mean,top_50_mean,median","--n_workers","1")
        table=pd.read_csv(self.w/"features/singlecell_top_50_mean.csv",dtype={"core_id":str})
        self.assertEqual(table.cell_id.tolist(),[65535,70001])
        self.assertEqual(table.core_id.tolist(),["01","01"])
        self.assertTrue({"DAPI", "CD45", "TRITC", "CD45_bgsubv1"}.issubset(table.columns))
        for _,r in table.iterrows():
            v=np.sort(z[-1][m==r.cell_id])
            self.assertAlmostEqual(r.CD45_bgsubv1,v[len(v)//2:].mean())
    def test_limits(self):
        for i,d in [(65535,"uint16"),(65536,"uint32")]:
            self.assertEqual(merge.pick_target_dtype("uint16",np.array([i])),np.dtype(d))
        for x in [[-1],[1.2],[2**32]]:
            with self.assertRaises(ValueError):merge.pick_target_dtype("uint16",np.array(x))
    def test_arithmetic(self):
        self.assertEqual(features.per_label_top_stats(np.array([1]),[0],[5],np.array([1,8,2,9,7]),.5,"mean")[0],8)
        coords=np.array([[1,1],[1,2]])
        self.assertTrue(np.isnan(features.calculate_bcv(np.zeros(2),coords,(1,1),16)))
        self.assertAlmostEqual(features.calculate_bcv(np.ones(2),coords,(1,1),16),np.sqrt(15))
    def test_metrics(self):
        a=np.array([[70000,70000,2,2,0]])
        b=np.array([[1,2,3,3,0]])
        self.assertEqual(score.compare(a,b)[0]["tp"],1)
        self.assertEqual(score.compare(a,b)[0]["split_ref"],1)
        self.assertEqual(score.compare(b,a)[0]["merged_pred"],1)
        self.assertEqual(score.compare(a,a*0)[0]["fn"],2)
        self.assertTrue(np.isnan(score.metrics(score.compare(a*0,a*0)[0])["f1"]))
        self.assertEqual(score.compare(np.ones_like(a),np.ones_like(a))[0]["tp"],1)
        with self.assertRaises(ValueError):score.compare(a,b.T)
    def test_hungarian(self):
        rng=np.random.default_rng(42)
        for _ in range(100):
            a=rng.integers(0,7,(9,11))
            b=np.where(rng.random(a.shape)<rng.uniform(),a,rng.integers(0,6,a.shape))
            overlap=np.zeros((7,7),int)
            np.add.at(overlap,(a,b),1)
            union=overlap.sum(1)[:,None]+overlap.sum(0)-overlap
            iou=(overlap/np.maximum(1,union))[1:,1:]
            r,c=linear_sum_assignment(-(iou>.5).astype(int))
            hit=iou[r,c][iou[r,c]>.5]
            d=score.compare(a,b)[0]
            self.assertEqual(len(hit),d["tp"])
            self.assertAlmostEqual(sum(hit),d["iou_sum"])
    def test_filter(self):
        data=self.w/"cells.csv"
        data.write_text("slide_id,core_id,cell_id,cell_area,A,B\nS,01,1,49,2,3\nS,01,2,50,1,3\nS,01,3,3000,2,0\nS,01,4,3001,3,2\nS,01,5,85,,inf\n")
        args=["--input_csv",data,"--output_dir",self.w/"qc","--min_area","50","--max_area","3000","--marker_columns"]
        self.job(8,*args,"A,B")
        kept=pd.read_csv(self.w/"qc/filtered_singlecell.csv",dtype={"core_id":str})
        self.assertEqual(kept.core_id.tolist(),["01","01"])
        self.assertEqual(kept.cell_id.tolist(),[2,3])
        self.job(8,*args,"A,Z",error="Missing or duplicate")
    def test_prepare(self):
        data=self.w/"cells.csv"
        sig=self.w/"signature.csv"
        sig.write_text("Cell_type,Lineage_level,B,A\nType,1_0_1,1,0\n")
        args=["--singlecell_csv",data,"--signature_matrix",sig,"--output_dir",self.w/"qc","--marker_columns","A,B"]
        header="slide_id,core_id,cell_id,centroid_x,centroid_y,A,B\nS,01,001,1,2,3,4\n"
        for row,err in [("S,1,002,1,2,3,4","one slide/core"),("S,01,001,1,2,3,4","unique"),
                        ("S,01,002,inf,2,3,4","finite X"),("S,01,002,1,2,,4","Missing or nonfinite")]:
            data.write_text(header+row)
            self.job(9,*args,error=err)
        self.job(9,*args,"--fill_missing","0")
        ready=pd.read_csv(self.w/"qc/celesta_input.csv",dtype=str)
        self.assertEqual(ready.columns[1:].tolist(),["Y","X","B","A"])
        self.assertEqual(ready.iloc[:,0].tolist(),["001","002"])
        np.testing.assert_allclose(ready.iloc[:,1:].astype(float),[[2,1,4,3],[2,1,4,0]])
        self.assertEqual(json.loads((self.w/"qc/step09_summary.json").read_text())["imputed_measurements_by_marker"],{"A":1})
    def test_marker_scale_cli(self):
        sig=self.w/"sig.csv"
        sig.write_text("Cell_type,Lineage_level,A,B\nT,1_0_1,1,0\n")
        cells=self.w/"cells.csv"
        x=pd.DataFrame(dict(slide_id="S",core_id="01",cell_id=range(12),Y=1,X=2,A=np.arange(12.),B=np.arange(12.)/12345.))
        x.to_csv(cells,index=False)
        args=["--singlecell_csv",cells,"--signature_matrix",sig,"--output_dir",self.w/"fit","--marker_units","p99"]
        self.job(9,*args)
        got=pd.read_csv(self.w/"fit/celesta_input.csv")
        np.testing.assert_allclose(got.A,got.B)
        self.assertAlmostEqual(got.A.quantile(.99),1000.)
        self.assertGreater(got.A.max(),1000.)
        info=json.loads((self.w/"fit/step09_summary.json").read_text())
        self.assertAlmostEqual(info['marker_multipliers']['B']/info['marker_multipliers']['A'],12345)
        x['B']=0
        x.to_csv(cells,index=False)
        self.job(9,*args,error='fresh preparation directory')
        args[5]=self.w/'invalid'
        self.job(9,*args,error='Nonpositive')
    def test_marker_scale_limits(self):
        scale=load(script(9)).marker_units
        x=pd.DataFrame({'A':[-1.,0,1,2,3],'B':np.arange(5.)})
        raw,f=scale(x,'raw')
        pd.testing.assert_frame_equal(raw,x)
        a,_=scale(x,'p99')
        b,_=scale(x*[1e-4,3e6],'p99')
        np.testing.assert_allclose(a,b,atol=1e-10)
        for frame in [x*0,x.assign(A=np.nan),x.assign(B=-1),x.assign(B=np.inf)]:
            with self.assertRaises(ValueError):scale(frame,'p99')
    def test_point_match(self):
        sys.path.insert(0,str(ROOT/'benchmark/transfer'))
        from immune_score import match,counts
        # With a greedy closest pair only one of these two references would be covered.
        r=match(np.array([[0,0],[2,0]]),np.array([[1,0],[-2,0]]),2)
        np.testing.assert_array_equal(r,[1,0])
        r=match(np.array([[0,0],[2,0],[19,9]]),np.array([[1,0]]),1)
        self.assertEqual((r>=0).sum(),1)
        s=counts(np.array([0,1,0,0,2,3,4]),np.array([1,0,2,4,1,0,4]))
        self.assertEqual([s[i] for i in ['correct','missed','unknown','wrong','negative_called']],[1,1,1,1,1])
    def test_discrimination(self):
        sys.path.insert(0,str(ROOT/'benchmark/transfer'))
        from measure import discrimination
        y=pd.Series([0,1,0,1,2,np.nan])
        auc,ap=discrimination(y,[0,1,1,2,10,15])
        self.assertAlmostEqual(auc,.875)
        self.assertAlmostEqual(ap,(1+2/3)/2)
        self.assertTrue(np.isnan(discrimination(pd.Series([1,1]),[2,3])[0]))
    def test_identifiers_in_filenames(self):
        folder=self.w/"aug"/"Slide"
        folder.mkdir(parents=True)
        x=np.ones((2,32,32),"uint16")
        x[1]=0;x[1,2:13,4:19]=1
        ids=["A1","QC01","mask04","overlay7","boundary-11","001"]
        for key in ids:
            tif.imwrite(folder/f"Slide_{key}.tiff",x,ome=True,photometric="minisblack",
                        metadata={"axes":"CYX","Channel":{"Name":["DAPI","cell_mask"]}})
        args=["--input_dir",folder.parent,"--output_dir",self.w/"results","--dye_channels","DAPI",
              "--protein_channels=","--aggregations","top_50_mean","--n_workers","1"]
        self.job(7,*args)
        table=pd.read_csv(self.w/"results/singlecell_top_50_mean.csv",dtype=str)
        self.assertEqual(set(table.core_id),set(ids))
        self.assertEqual(len(table),6)
        self.assertTrue(table.unique_cell_id.is_unique)
        manifest=pd.read_csv(self.w/"results/step07_feature_manifest.csv",dtype=str)
        self.assertEqual(set(manifest.core_id),set(ids))
        self.assertTrue((manifest.status=="ok").all())
        self.job(7,*args,error="fresh feature output")
    def test_bad_augmented_input(self):
        d=self.w/"aug";d.mkdir()
        (d/"S_QC01.tiff").write_bytes(b"invalid")
        self.job(7,"--input_dir",d,"--output_dir",self.w/"features","--n_workers","1",error="Incomplete feature extraction")
        self.assertTrue((self.w/"features/step07_feature_manifest.csv").exists())
        self.assertFalse((self.w/"features/singlecell_top_50_mean.csv").exists())
    def test_core_metadata_required(self):
        sig=self.w/"sig.csv"
        sig.write_text("Cell_type,Lineage_level,A,B\nType,1_0_1,1,0\n")
        f=self.w/"input.csv"
        df=pd.DataFrame(dict(slide_id=["S","S"],core_id=["01","02"],unique_cell_id=["S_01_1","S_02_1"],
                             centroid_y=[1,2],centroid_x=[2,1],A=[1,0],B=[0,1]))
        for cols in [[],["slide_id"],["core_id"],["slide_id","core_id"]]:
            df.drop(columns=cols).to_csv(f,index=False)
            self.job(9,"--singlecell_csv",f,"--signature_matrix",sig,"--output_dir",self.w/"prep",
                     error="Provide both" if cols else "one slide/core")
        self.assertFalse((self.w/"prep/celesta_input.csv").exists())
    def test_instance_geometry(self):
        geom=load(script(4)).instance_geometry
        m=np.zeros((8,8),dtype=np.uint32)
        m[1,1]=m[1,5]=2**32-2;m[1,3]=1;m[5,5]=m[6,6]=99
        g=geom(m).set_index("cell_id")
        self.assertEqual(g.loc[99,"components"],1)
        self.assertEqual(g.loc[2**32-2,"components"],2)
        self.assertEqual(g.loc[2**32-2,"largest_fraction"],.5)
        self.assertTrue(g.loc[2**32-2,"centroid_other"])
        self.assertTrue(geom(np.zeros_like(m)).empty)
        with self.assertRaises(ValueError):geom(-np.ones((5,5),dtype=int))
    def test_combined_exports(self):
        combine=load(ROOT/"examples/core03/combine.py").combine
        a=self.w/"a.csv";b=self.w/"b.csv"
        d=pd.read_csv(ROOT/"examples/core03/reference/spatial_phenotypes.csv",nrows=3)
        d.to_csv(a,index=False)
        with self.assertRaisesRegex(ValueError,"Repeated"):combine([a,a])
        d["core_id"]="001";d.to_csv(b,index=False)
        with self.assertRaisesRegex(ValueError,"global"):combine([a,b])
        d.unique_cell_id="S_001_"+d.cell_id.astype(str)
        d.to_csv(b,index=False)
        z=combine([a,b])
        self.assertEqual(len(z),6)
        self.assertEqual(z.iloc[-1].core_id,"001")
        d.loc[0,"centroid_x"]=np.inf;d.to_csv(b,index=False)
        with self.assertRaisesRegex(ValueError,"Nonfinite"):combine([a,b])
    def test_coordinate_roundtrip(self):
        s=pd.read_csv(ROOT/"examples/core03/reference/spatial_phenotypes.csv")
        for axis,off in [("x",650),("y",1510)]:
            px=s["source_core_"+axis+"_px"]
            np.testing.assert_allclose(px,s["centroid_"+axis]+off,atol=1e-8,rtol=0)
            np.testing.assert_allclose(s["source_core_"+axis+"_um"],px*.28,atol=1e-8,rtol=0)
    def test_inference_inputs(self):
        from types import SimpleNamespace
        m=load(ROOT/"scripts/step03_cell_segmentation/scripts/cellsam_segment_mirrored.py")
        opt=SimpleNamespace(nuclear_index=0,membrane_index=-2,tissue_mask_index=-1,input_has_tissue_mask_channel=True,
                            use_tissue_mask_roi=True,min_tissue_pixels=100,tissue_bbox_padding=2)
        x=np.zeros((4,32,47),np.uint16)
        x[0]=12;x[2]=33;x[3,4:18,8:36]=1
        def write(v,axis):
            f=self.w/"test.tif"
            tif.imwrite(f,v,metadata={"axes":axis},photometric="minisblack")
            return f
        f=write(x,"CYX")
        self.assertEqual(m.inspect_tiff(f,opt)["membrane_index_resolved"],2)
        a=m.load_cellsam_input(f,opt)
        b=m.load_cellsam_input(write(np.moveaxis(x,0,-1),"YXC"),opt)
        self.assertEqual(a.keys(),b.keys())
        for key in a:np.testing.assert_equal(a[key],b[key])
        with self.assertRaisesRegex(ValueError,"axes"):m.inspect_tiff(write(x,"ZYX"),opt)
        opt.membrane_index=-1
        with self.assertRaisesRegex(ValueError,"tissue channel"):m.inspect_tiff(write(x,"CYX"),opt)
        opt.membrane_index=2
        x[-1]=2
        with self.assertRaisesRegex(ValueError,"binary"):m.load_cellsam_input(write(x,"CYX"),opt)
        x[-1]=0
        with self.assertRaisesRegex(ValueError,"too few"):m.load_cellsam_input(write(x,"CYX"),opt)
    def test_no_proposals_and_inference_error(self):
        from types import SimpleNamespace
        from unittest.mock import patch
        m=load(ROOT/"scripts/step03_cell_segmentation/scripts/cellsam_segment_mirrored.py")
        x=np.ones((32,32,3))
        wsi=SimpleNamespace(segment_chunk=None,segment_cellular_image=lambda chunk,model,**kw:model.predict())
        def run(**kw):return wsi.segment_chunk(x,model=model)
        def fail():raise RuntimeError("device failure")
        with patch.dict(sys.modules,{"cellSAM":SimpleNamespace(wsi=wsi),"cellSAM.wsi":wsi}):
            model=SimpleNamespace(predict=lambda:(None,)*4)
            (mask,_),log=m.checked_predict(run,use_wsi=True)
            self.assertEqual(log[0]["status"],"no_proposals")
            self.assertEqual(mask.sum(),0)
            model.predict=fail
            with self.assertRaisesRegex(RuntimeError,"device failure"):m.checked_predict(run,use_wsi=True)
            self.assertIsNone(wsi.segment_chunk)
            self.assertIs(model.predict,fail)
            x.fill(0)
            (mask,_),log=m.checked_predict(run,use_wsi=True)
            self.assertEqual((mask.sum(),log[0]["status"]),(0,"blank"))
            x.fill(1)
            wsi.segment_cellular_image=lambda chunk,model,**kw:model.predict(np.zeros_like(chunk))
            (mask,_),log=m.checked_predict(run,use_wsi=True)
            self.assertEqual((mask.sum(),log[0]["status"]),(0,"blank"))
    def test_join(self):
        f=self.w/"f.csv";a=self.w/"a.csv"
        f.write_text("cell_id,X,Y,core_id\n001,1,2,A\n002,3,4,A\n")
        for rows in ["001,T\n002,B","001,T","001,T\n001,B","001,T\n003,B"]:
            a.write_text("cell_id,Final cell type\n"+rows)
            self.job(11,"--cell_assignment_csv",a,"--singlecell_csv",f,"--output_dir",self.w/"out",
                     error=None if "002" in rows else "unique")
            if "002" in rows:self.assertIn("001",(self.w/"out/scope_input.csv").read_text())
    def test_immunet_uses_complete_marker_signature(self):
        signature=pd.read_csv(ROOT/"benchmark/transfer/immunet_signature.csv")
        self.assertEqual(list(signature.columns[2:]),["CD3","FOXP3","CD20","CD45RO","CD8"])
        self.assertEqual(signature.Cell_type.tolist(),["T_Thelp","T_Treg","T_Tcyt","T_Tmemory","B"])
        self.assertFalse(signature.iloc[:,2:].isna().all(axis=1).any())
if __name__=="__main__": unittest.main(verbosity=2)
