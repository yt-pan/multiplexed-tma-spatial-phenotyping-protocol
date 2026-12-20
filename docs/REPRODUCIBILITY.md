# Reproduction record

## Scope

The end-to-end runs used preprocessed COMET images on one Windows workstation. The small example and full Core03 are nested regions of the same tonsil. The lung slide provides a distinct whole-slide test. The annotated breast and melanoma fields evaluate instance segmentation only. The colorectal CODEX and paired protein/RNA data evaluate assignment on existing measurements. No external user, unseen laboratory, clinical endpoint or prospective deployment was tested.

## Controls and checkpoints

| Test | Passing condition |
|---|---|
| Fresh crop | Exact tissue and instance label arrays, equal input and output tables within specified tolerances |
| Full tonsil | 14,009,919 tissue pixels, maximum ID 79,460, uint32 merge, 243 small objects removed |
| Lung B1 | 21 original channels, 22 after Step 2 and 25 after Step 5, maximum ID 10,285, 69 small and 4 large objects removed |
| ID continuity | Every original intensity and instance pixel preserved in the merge. Areas and positive IDs matched to features. Exactly one assignment per retained ID |
| No-proposal tiles | Full tonsil 27/144, B1 10/72. Inspect signal counts. Unexpected exceptions must halt inference |
| Annotated fields | 15 CellSAM and 6 Cellpose-SAM predictions with identical TIFFs after independent Python environment rebuilds on the test workstation |
| R reconstruction | Exact assignment files for all three example tables with the restored package library |
| CODEX | All 140 region-level assignment files agreed between two fresh installations from R-sources.csv. Only mapped records count in the bootstrap |
| Mixture sensitivity | 23 successful fits and two exhausted initializations on Core04. Failure is recorded explicitly |

The original local R installation had the same reported versions but different binary builds. Its two repeats agreed with each other. Compared with the rebuilt library, nine of 258,385 assignments changed across nine regions despite identical inputs and mixture seeds. The archived build gave 72,563 agreements among 91,912 named calls in 178,075 mapped records. The earlier build gave 72,565 agreements among 91,915 named calls. Both yielded 40.7% overall agreement. We use the rebuilt results for the article. No specific library is implicated by this comparison.

Each summary in examples/core03/reference contains per-stage seconds and sampled process-tree RSS in MiB. Memory is sampled every 0.2 s, can include shared pages more than once and excludes GPU allocation. Input fetching, preparation of an isolated core and final readback are excluded. Concurrent processes affect timing. GPU allocation in benchmark runtime files covers the active PyTorch process. Output sizes vary with metadata and compression.

## Adapting the workflow

Use registered CYX, one time and z plane, uint16 intensity images with distinct OME channel names, isotropic pixel spacing in µm, upper-left origin and no inferred channel reordering. Review upstream background processing. The two test panels are fixed examples. For a new panel use the scripts under scripts/ with the run logs as command templates, substituting the new panel, tissue indices, channel names, signature and geometry. Do not bypass checksum verification to pass a new image off as Core03. Record the calibration and transformation in a new configuration.

1. Inspect full-resolution bounds and overlaps before extraction. Missing positions have two empty bounds. For split or irregular cores, inspect each region and store its original offset. Do not relabel the same tissue as two independent cores.
2. Inspect all exclusions against the original signal. A nearly circular mask may omit an outlying fragment or include an empty area. The low-texture mask measures local variation. It cannot determine whether a region is biologically negative. In Step 3 the support channel must match the panel after appending tissue. Inspect views with missing proposals or seam artifacts.
3. Skip subtraction for the two example panels. For intensity-matched background pairs, the test below generates its own comparison dataset and runs Steps 5–7. Its JSON map pairs CD45 with TRITC. The result is max(CD45 − TRITC, 0) under the name CD45_bgsubv1. Replace that mapping only after confirming the background acquisition.
4. Keep the area thresholds in physical units when changing pixel size, review excluded objects, and measure the effect of intensity aggregation. Quantile or DAPI-based filters are outside the example. Missing and nonfinite intensities stop Step 9 unless replacement is explicitly requested and logged. The supplied examples use no replacement.
5. Fit each core separately and use unique slide/core/label combinations. Inspect nearly constant markers and all-zero rows before refitting. Do not silently discard a failed core, retry to optimize agreement or treat an unknown category as marker-negative without checking the signature.

~~~bash
python tests/regression.py Checks.test_uint32_and_background
~~~

The 22 regression tests cover marker scaling, sparse point matching, tied signal rankings, file accounting, coordinate errors, high IDs, clipped subtraction, empty and ambiguous matches, sector summaries, area limits, input axes, no-proposal tiles versus exceptions, mixed cores and export joins. One group independently checks sparse instance matching against a Hungarian assignment on 100 random pairs. Use the [offline audit](../benchmark/README.md) for public-field results.

## rc.3 scope

The retained full Core03 and B1 Step 3 and Step 5 images were used to rerun revised Step 4 and Steps 7–11. This checks the changed paths without repeating those two upstream inferences. Step 4 now also exports geometry. Stage timing tables in the supplement refer to the earlier profiling runs. The separate rc.3 crop replay and regression tests were retained as comparisons. See [additional analyses](../benchmark/EXTENDED.md).


## rc.4 scope

The new Step 9 option is opt-in. The default preserves raw values. The Core03 and B1 control settings, signatures, crop pixels and reference files remain unchanged. The full Core03 and lung B1 runs reused retained Step 3 and 5 images for reruns of Steps 4 and 7–11. See the [transfer checks](../benchmark/transfer/README.md) for the independent external measurements. The three additional comparisons use different endpoints.

* Whole-cell labels in ten additional tonsil crops test instance agreement, including frame-touching cells.
* A fixed-mask marker evaluation covers all 15 Pan-M fields. Only the separate ImmuNet comparison uses T and B points as references. It includes all 98 CD20 tiles. Ten CD56 tiles contribute only to localization. The trial tests two classes and sparse annotation positions.
* The 32-slide tissue test is brightfield, and a second example is rendered HHGM. Five DAPI images support only a downsampling check. Never equate prediction consistency, fluorescence focus discrimination, tissue Dice and artifact detection.

The same workstation was used for all replays. GPU results and mixture assignments can depend on software and hardware. Preserve the input axes, marker order, numerical units, mask settings, seeds, weights and runtime versions before comparing a new installation. The comparison code retains unknown calls and reports missed annotations. The design note records the panel correction and the post hoc slide-coordinate audit.


## rc.6 scope

Step 3 now provides an optional multi-method cell-segmentation benchmark. It supports deterministic subsets or full input, records package and checkpoint identities, computes instance metrics when ground truth is supplied, and can call the retained CellSegmentationEvaluator adapter. The registered methods include ordinary Cellpose with the Cellpose 3.x `cyto3` model and Cellpose-SAM with Cellpose 4.x. Step 4 reuses complete matching Step 3 masks and computes only missing inputs for a partial benchmark. The audited Core03 crop replay with the default CellSAM path remains exactly equal to the retained tissue map, instance map and six reference tables.

## rc.7 scope

The release adds a selective installation guide and a method selector script. Model weights remain opt-in. CelloType is documented using the official verified downloader and its platform-specific inference requirements. The registry records the available CelloType checkpoint hashes while keeping the COMET runner's channel-contract decision explicit.
