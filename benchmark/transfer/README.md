# Cross-platform checks

Use the [design and timing note](DESIGN.md) to distinguish exploratory work from specified checks. Run the commands below from the Protocol root in a Bash-compatible Linux environment with absolute paths. Set IM, CP, SAM and R_LIBS_USER as in [installation](../../docs/INSTALL.md). Keep the three Python installations separate. Use a fresh work directory. The image environment uses Python 3.10. For CELESTA fits, set `export R_SCRIPT_BIN="$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"` or put Rscript on PATH.

## Start from the packaged measurements

~~~bash
T=benchmark/transfer
D=benchmark/results/transfer
W="$(cd .. && pwd)/transfer-run"
mkdir "$W"
"$IM" "$T/offline.py"
"$IM" "$T/figures.py" "$D" "$W/figures"
"$IM" "$T/refit_points.py" "$D/immunet" "$W/refits" 2
~~~

For a separate evaluation, run "$IM" "$T/crosscheck.py" to check the same primary point associations with a sparse solver, reconstruct the confusion tables and check label pairs by direct intersection. The first two commands above need neither R nor a GPU. The third repeats all 392 individual CELESTA fits on 98 eligible tiles and checks every call. It requires the tested R library. Class labels and annotation coordinates are excluded from fitting. The four aggregate Pan-M tables are checked for accounting and internal consistency offline. Regenerating signal rankings requires the original archive.

## Regenerate from the providers

Follow [source and use terms](../../NOTICE.md). The first downloader retrieves the pinned Pan-M ZIP, the ImmuNet training and validation annotation files and the two TwI examples. Downloads need network access. Some distributors throttle large files. The two large Zenodo transfers use checked HTTP ranges and can resume in the same source folder. Use a fresh directory if checksum verification fails. The original ImmuNet and QualIFAI archives alone occupy 27.4 GB. Allow additional space for model weights, input planes, masks, intermediate R outputs and the brightfield slides. Run each GPU command separately. The driver isolates CellSAM fields in fresh processes and uses batches of at most 15 for Cellpose-SAM. Rerun the identical command after a failure. It checks input and output hashes before reusing completed batches and keeps failed logs in batches/. Use a new folder for different inputs or software. Allow enough free host memory for dense regions. A concurrent run with four R workers failed to allocate one 4.35 GiB array in CellSAM. Run CPU refits and GPU inference separately. Inference across 108 tiles can take hours.

~~~bash
S="$W/source"
"$IM" "$T/sources.py" "$S"
"$IM" "$T/panm.py" "$S/gold.zip" "$W/panm"
"$IM" "$T/tonsil_masks.py" prepare "$S" "$W/aguado"
"$SAM" "$T/run_network.py" cellsam "$W/aguado/fields" "$W/aguado/cellsam"
"$CP" "$T/run_network.py" cpsam "$W/aguado/fields" "$W/aguado/cpsam"
"$IM" "$T/tonsil_masks.py" score "$S" "$W/aguado"

"$IM" "$T/acquire.py" immune "$S" 2
"$IM" "$T/tiles.py" "$S" "$W/immune"
"$IM" "$T/archives.py" immune "$S" "$W/audit"
"$SAM" "$T/run_network.py" cellsam "$W/immune/inputs" "$W/immune/cellsam"
"$CP" "$T/run_network.py" cpsam "$W/immune/inputs" "$W/immune/cpsam"
"$IM" "$T/immune_fit.py" "$W/immune" 2
"$IM" "$T/immune_score.py" pack "$S" "$W/immune" "$W/immunet"
"$IM" "$T/immune_score.py" compact "$W/immunet" "$W/summary"

"$IM" "$T/tissue.py" "$S" "$W/twi"
"$IM" "$T/lung_data.py" "$W/lung"
"$IM" "$T/lung.py" "$W/lung" "$W/lung_test" 2
"$IM" "$T/lung_audit.py" "$W/lung" "$W/lung_test" "$W/lung_audit"
"$IM" "$T/acquire.py" qual "$S" 2
"$IM" "$T/archives.py" qual "$S" "$W/audit"
"$IM" "$T/resolution.py" "$S" "$W/resolution"
~~~

The archive audit uses the sibling immune/tiles.csv for ImmuNet. Check complete and matched_validation_files in audit/immune.json. For QualIFAI inspect complete, any interruption and the actual inventory in audit/qual.json and audit/qual_members.csv before using any file. The original QualIFAI file matched its published MD5 but failed both Python decompression and gzip -t. The resolution check reads only five individually hashed, complete DAPI files from its readable prefix and stops before the damaged member. It measures between-scale consistency. No reference annotations were available in the nine complete members. The lung downloader reads the Zenodo metadata workbook and verifies the individual ZIP members against the central directory CRC. Compare SHA-256 values with lung/lung_files.csv. It does not obtain unrelated slides or check an entire multipart deposit.

## File guide

* **panm** contains field inventories, marker-level denominators and rankings, fit summaries and full pattern-by-call counts. Positive and negative are activity 1 and 0. Other codes and missing labels are reported separately. Ties in the ranking receive half credit for AUROC. Average precision sums precision at each distinct threshold times its recall increment. Empty classes yield missing scores. The included signature is benchmark/shared_three_marker_signature.csv, with ECAD mapped to E-cadherin. The source field identifiers are retained.
* **aguado** includes ten NPZ files with the original seven planes x, whole-cell ref, nuclear nuc and three output label maps. channels.csv is a retrospective pixel ranking check. instances.csv includes border counts. Predicted masks were cropped before scoring.
* **immunet** contains tile keys, TIFF digests, all point rows, per-fit settings and per-model NPZ files. All 108 tiles contribute to localization.csv. The ten prostate tiles (CD56 in plane 3) have id and xy only. They are excluded from all two-class analyses. See the [original panels](https://github.com/jtextor/immunet/blob/142522f3f53daae5aa741e40f6e8e3c776fa9d6f/data/panels.json). Each eligible tile prefix (e.g. t000_) precedes id, xy (x then y, zero-based), area, DAPI and the five panel-marker features CD3, FOXP3, CD20, CD45RO and CD8, followed by raw or p99 calls. CELESTA uses the complete `immunet_signature.csv`, which defines four T-cell subtypes and B. T subtypes are collapsed to T only when reporting the two-class endpoint. Codes are 0 unassigned, 1 T, 2 B, 3 fit failure. The raw_subtype and p99_subtype arrays retain the corresponding pre-collapse labels, coded 0 for Unknown and 1–5 in signature row order. Each pairings.csv row links one model, tile and source point index to a primary matched object or 0 for no match. Unmatched points retain no distance. confusion.csv retains all source types. matched_markers.csv scores signal only on matched CD3 and CD20 points. by_tile, by_tissue, pooled, intervals and paired_change use the same point denominators within a matching rule. Intervals resample slide keys, not points. Otsu uses the same object means with strict greater-than thresholds. The unique_xy analysis removes repeated positions before matching. nearest_named permits reuse of a prediction and ignores unknown calls. Its unmatched count therefore includes abstention. The original model's separate evaluation is not reproduced.
* **twi** and **lung** include packed masks, image shapes and counts. Use numpy.unpackbits with count equal to the product of shape and then reshape to shape. For raw reruns lung_test/ID/masks.npz corresponds to lung/ID_masks.npz. Slide 3756068 occurs in both folders. Count it once. Polygon holes are subtracted. The low-texture step can only remove pixels. The folder lung/xml retains the source annotations. extents.csv identifies out-of-frame vertices and identical coordinate sequences across files. In 3756001, 274 of 2,522 vertices extend beyond the raster and 18 rings are shared with 3756290. Scores use the supplied polygons clipped to the image. Do not attribute the full discrepancy to the method.
* **resolution** contains bit-packed Step 2 masks at 4- and 8-fold downsampling, original shapes, retained fractions and between-grid Dice.
* **audit** records archive-level digests, member counts and whether reading to the end succeeded. The ImmuNet tile manifest provides the individual hashes of the 108 analyzed TIFF members. prediction_sha256.csv records the SHA-256 digest of each of the 236 prediction TIFFs. The digest covers the TIFF including padding on the ten small fields. The scores use only the original field. Compare the files after raw inference with the following commands. Differences in encoders can affect bytes without a change in label values.

~~~bash
"$IM" "$T/mask_check.py" aguado "$W/aguado"
"$IM" "$T/mask_check.py" immunet "$W/immune"
~~~

## Changing marker units

Step 9 defaults to raw. For a single field, set --marker_units p99 to multiply each marker by 1000 divided by its linear 99th percentile across the submitted rows. Zero stays zero and the upper tail is uncapped. The transfer programs call the same function once per field or tile before fitting. Do not pool fields with different units. Nonpositive or nonfinite denominators preclude this option. An absent marker dominated by background can be amplified. Check measurement units, cofactor, distributions, controls, unassigned counts and negative-point calls before interpreting labels. Use the original units for Core03. The optional B1 workflow requires the provider image.
