# Reproducing the comparisons

Run from Protocol. Set IM, SAM, CP and R_LIBS_USER as in [INSTALL.md](../docs/INSTALL.md). The commands below use Bash and absolute paths outside the package. Use a separate new workspace for each repetition. Keep each model on one GPU, one process at a time.

See [cross-platform checks](transfer/README.md) for Figure 6, Figures S7–S9, the additional masks, point matching, comparisons across measurement units and the tissue series.

## Offline audit

~~~bash
"$IM" benchmark/offline.py
"$IM" benchmark/figures.py benchmark/results ../redrawn
~~~

The first command checks six source label maps, repeats seeded watershed, matches instances from both networks, rechecks the stratified errors and recalculates the CODEX patient bootstrap in temporary storage. The second rebuilds the graphical abstract, Figures 1–5 and Figures S1–S6 in SVG, PDF and PNG. Neither requires a model download. The source data are the files under results plus the image and reference outputs in examples/core03. Rendering may differ with installed fonts. Arial was used on Windows.

The tutorial uses the Step 3 predictions in `results/validation_primary/comet_breast/labels.npz`. Each array is a two-dimensional instance map keyed by field and method, for example `NS22_cellsam`. The offline audit recalculates all 21 scores and their arithmetic means. The separate pooled comparison in `results/scores.csv` combines counts across fields and uses the preprocessing in `models.py` and `score.py`. Differences in scaling and watershed settings can change the predictions.

## Fresh inference and independent scoring

~~~bash
W="$(cd .. && pwd)/comparison"
mkdir "$W"
"$IM" benchmark/prepare.py "$W/he" "$W/fields"
"$IM" benchmark/prepare.py "$W/he" "$W/mm" --melanoma
"$SAM" benchmark/models.py cellsam "$W/fields" "$W/sam"
"$CP" benchmark/models.py cpsam "$W/fields" "$W/cp"
"$SAM" benchmark/models.py cellsam "$W/mm" "$W/mmsam"
"$CP" benchmark/models.py cpsam "$W/mm" "$W/mmcp"
# Use the distributed Cellpose, StarDist, MEDIAR and InstanSeg masks
# for the same three fields. To regenerate them, see docs/SEGMENTATION_INSTALL.md.
cp -R benchmark/results/methods_cd45 "$W/"
"$IM" benchmark/score.py "$W"
"$IM" benchmark/score.py "$W" --melanoma
"$IM" benchmark/stratify.py "$W"
"$IM" benchmark/tissue.py "$W/he" "$W/tissue"
"$IM" benchmark/texture.py "$W" "$W/texture" --jobs 1
~~~

prepare.py retrieves the selected source TIFFs with curl and checks size, MD5 and channel identity. If necessary, place files from [Brown et al.](https://zenodo.org/records/21892721) with original names in the he folder. The tissue and texture stress tests need the original multichannel images. texture.py reruns Step 2 after replacing the central 512-pixel square of each plane with a Gaussian-smoothed copy (σ = 3 and 6 pixels). It discards a 48-pixel collar on both sides. The denominator includes only annotated cell pixels inside the original initial selection. Low texture and initial exclusion can overlap. Use excluded_final for their union. This artificial perturbation cannot stand in for expert annotation of naturally defocused tissue. To repeat only the network and watershed comparisons offline with cached weights, copy results/fields, results/mm and results/he to the new workspace in place of the two preparation commands. Skip tissue.py and texture.py in this offline mode. Do not write into results.

The primary public segmentation comparison uses the same two-channel input for all methods, with nuclear signal followed by CD45. The main table reports one CellSAM run using CD45 together with Cellpose-SAM, Cellpose, StarDist, MEDIAR, InstanSeg and seeded watershed. The supplementary results compare support channels with the same CellSAM v1.2 checkpoint. Keep all predictions and references, including border objects. Identity matching requires strictly more than half of the union. See [DESIGN.md](DESIGN.md) and supplemental Methods S1 and S2. Tissue selection runs separately, with no effect on instance scores. Intensity strata overlap. A reference object is merge-linked when it contributes ≥10% of a prediction with two or more such contributors. Neither the frame nor the double-low stratum provides a histological annotation.

## Propagate segmentation and intensity choices

~~~bash
export PATH="$COMET_TMA_ENV_ROOT/celesta/bin:$PATH"
"$IM" examples/core03/replay.py --output "$W/reference" --final-method cellsam
"$IM" examples/core03/fetch.py "$W/core03.ome.tif"
"$IM" examples/core03/replay.py --source "$W/core03.ome.tif" --full --output "$W/full" --final-method cellsam
"$IM" examples/core03/compare.py "$W/reference"
"$IM" benchmark/sensitivity.py "$W/reference" "$W/sens17"
"$IM" benchmark/aggregation.py "$W/reference" "$W/agg"
"$CP" benchmark/swap.py "$W/reference" "$W/swap"
"$IM" benchmark/downstream.py "$W/reference" "$W/swap"
"$IM" benchmark/figures.py "$W" "$W/figures"
~~~

Use a fresh reference run or copy a completed crop run to the reference folder. The last command requires the segmentation and tissue analyses above. Figure S3 requires the same-mask RNA check below. Figures S4–S6 use the extended tables. Figure S6 also uses tonsil/swap.npz. Rerun figures.py when all three projected runs are available. The base table includes DAPI and all 15 proteins. The aggregation control examines six channels. The median-based VEGF mixture failed for all five initializations. We report that failure and leave the corresponding assignment counts undefined. Compare errors on common IDs after QC. In the swap, pair regions by overlap because model IDs have no intrinsic correspondence.

The supplementary median-intensity fit on the crop exhausted all five mixture initializations for VEGF. The sensitivity table marks this fit as failed and leaves the change count empty. The standard top-half mean analysis completed for all 1,575 retained cells.

## External phenotype checks

The provider-mask RNA comparison uses `benchmark/shared_three_marker_signature.csv` for its CD45, CD20 and E-cadherin measurements. This separate analysis does not use CellSAM masks.

~~~bash
"$IM" benchmark/colon.py "$W/CRC_clusters_neighborhoods_markers.csv" "$W/CRC17" --jobs 2
"$IM" benchmark/rna.py "$W/Cell_quantifications.zip" "$W/rna17"
"$IM" benchmark/rna.py "$W/Cell_quantifications.zip" "$W/rna17s" --sensitivity
"$IM" benchmark/stability.py "$W"
~~~

colon.py checks the SHA-256 of the original [Schürch et al. table](https://data.mendeley.com/datasets/mpjzbtfgfr/1) and attempts retrieval if absent. If the service requires a browser, obtain CRC_clusters_neighborhoods_markers.csv there first. The source type is used only for evaluation. A separate CELESTA fit is made per region. The mapping in colon.py and original-label table in results/CRC17 keep the out-of-scope cohort visible. Use --evaluate on an existing complete run to repeat scoring only.

Obtain [Cell_quantifications.zip](https://zenodo.org/records/21713660) and place that unmodified archive in the workspace. The RNA check uses protein means and centroids on the published Xenium masks, then counts objects with at least one transcript from each module. The sensitivity analysis excludes all-zero protein rows. The stability analysis requires the original crop and rna17 runs. It varies the starting mixture seed across five choices and checks for the two observed Core04 failures. Nonzero status in those rows means the five allowed mixture initializations were exhausted. Never treat them as zero agreement. Every primary analysis uses seed 17. Inspect the saved successful seed per marker after retries.

## Data files

- scores.csv and mmscores.csv store per-field and pooled counts, IoU sums, panoptic quality, instance F1, mean IoU, foreground Dice and foreground IoU. Rows named Pooled are summaries. Do not sum them again.
- strata.csv, stratified_errors.csv and tissue/retention.csv provide diagnostic denominators. The annotations label objects only. Missing reference coverage may affect precision.
- sens17, agg and swap contain the feature, selection and model-replacement comparisons. CRC17, rna17, rna17s and stability hold the external checks. Runtime files record a single run and are independent of accuracy.
- The full input manifest includes unscored MIBI breast pairs for traceability. We could not verify their image-to-reference transforms. The scored subset consists of six fields with 3,370 annotated objects. No model was tuned on this set.
## Exploratory same-mask RNA check

This extension tests transcript detection on the actual COMET instance maps. It was designed after examining the default-mask RNA summaries. It does not change the class rules or fit the protein classifier again. Use Python 3.13 with pyarrow 20.0.0 for this optional analysis. Download UnumLocalia.zip from [the source record](https://zenodo.org/records/21713660) and extract its UnumLocalia/core03_tonsil folder into the comparison workspace. Retain the xenium and comet subdirectories. The script verifies all five selected source files. To reproduce the entire table use the crop, alternate segmentation and full-core commands above and the full run in the [example guide](../examples/core03/README.md) with `--final-method cellsam`.

~~~bash
"$IM" -m pip install --no-deps pyarrow==20.0.0
"$IM" benchmark/project_rna.py "$W/UnumLocalia/core03_tonsil" "$W/projectRNA" --crop "$W/reference" --full "$W/full" --swap "$W/swap"
~~~

For crop-only analysis omit --full and --swap and use a separate output directory. The supplied detection.csv covers all three runs. The script uses the inverse transform supplied with the original images and the 0.2125 µm Xenium coordinate scale. It checks the landmark residuals and the projected cell vertices. These checks establish the coordinate convention. They cannot certify registration at locations without landmarks. Project positions before subtracting the crop origin. For the primary check keep QV ≥20 and for sensitivity repeat with all transcripts. Use only the genes in Table S4. The four translated controls move transcripts by 50 pixels in one direction at a time, with no wrapping. Neither the shifts nor the two nested fields are independent biological replicates. The release includes the aggregated measurements used by Figure S3. See [UnumLocalia](https://github.com/Felixillion/UnumLocalia/tree/c420beb40703f8e33f9217b535dae1466546691f) for the source data conventions.

## Core03 RNA cross-tabulations

Use the same raw inputs and completed runs as for project_rna.py above. The following rebuilds the compact inputs and results in a new directory. The offline check compares all module counts to the bundled detection table. A different model or fit may fail that strict comparison. See [PUBLIC_DESIGN.md](PUBLIC_DESIGN.md) for assumptions and evaluation rules.

    "$IM" benchmark/tonsil.py --build "$W/UnumLocalia/core03_tonsil" --crop "$W/reference" --full "$W/full" --swap "$W/swap" --output "$W/tonsil"

For a local verification, run python benchmark/tonsil.py --check from Protocol. No raw download, GPU, PyArrow or R is needed for this check. It begins with the projected positions, masks and frozen calls. The full rebuild above also checks source hashes, matrix direction and alignment.

The points.npz arrays store integer projected (x,y) pairs, zero-based gene indices into names, and q20 flags. Each run archive stores mask, retained ids and corresponding labels. The *_QV20.csv files give within-object transcript counts at the supplied alignment. Join only by run and id. counts.csv lists all cross-tabulations. contrast.csv gives restricted group sizes, coverage among all retained objects, the two fractions called B and their difference. dx and dy are COMET pixels. Values for mixed and insufficient evidence are never counted as negative cases.


See [extended public analyses](EXTENDED.md) for the paired neighborhood, 16-channel, CODEX, focus and permutation controls.
