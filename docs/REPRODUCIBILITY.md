# Reproduction record

## Scope

The release-level analyses use public COMET images and public reference tables. The small example and full Core03 are nested regions of the same tonsil. B1 is an optional whole-slide example requiring a separate download. The annotated breast and melanoma fields evaluate instance segmentation only. The colorectal CODEX and paired protein/RNA data evaluate assignment on existing measurements. No external user, unseen laboratory, clinical endpoint or prospective deployment was tested.

## Custom image checks

The Linux checks for this revision used two synthetic cores in a five-channel slide with DNA at index 2, a surface channel at index 1 and square 0.47 µm pixels. The identifiers contain QC, mask and boundary. The tests check software behaviour only. These images provide no biological accuracy estimate.

To reproduce the check, run the commands from the protocol root in a fresh workspace with no existing `../study` or `../analysis`. The first command creates a synthetic slide, coordinates, signatures, background mapping and example external masks.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python tests/own_images.py prepare ..
```

Run the [own-image commands](OWN_DATA.md), including the optional mask comparison. For the first run, omit Step 6. For a second run in a separate workspace, append `--sample-size 1` to Step 3, `--reuse-from ../analysis/03_benchmark` to Step 4 and `--dye_map_json ../study/dye_map.json` to Step 5. Include Step 6. Use `Epithelial_bgsubv1,Stromal` in Step 8 and `../study/corrected.csv` for the signature. After each run, check the exported identifiers, raw planes, spacing and any corrected intensities.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python tests/own_images.py verify ..
```

Both runs yielded 132 cells per core. A separate check selected the external masks and completed Steps 3–11 without installing the example or benchmark directories. It used the two Step 2 stacks and skipped the optional background assessment. In the second run, Step 4 reused one mask and segmented the other image. The updated workflow also reproduced the Core03 watershed outputs and all 21 breast scores from the archived model predictions. The public model predictions were generated in the previous candidate. The [command hashes](linux/tutorial_commands.csv) describe this revision of the website. They record command text, not execution status.

## Linux execution

The original full model comparison was evaluated with isolated Mamba 2.1.1 environments and a new home directory on Ubuntu 22.04 (WSL 2, x86-64, two visible CPUs on an i5-13600K, 32 GiB RAM, RTX 4070 with 12 GiB VRAM). The [Linux installation](INSTALL.md) specifies the image, CELESTA and model packages. The R environment uses R 4.5.3, source archive hashes, the CELESTA commit and a seed of 17. Older Windows version inventories describe earlier observations.

The source images, annotation archives and some model weights were already available from the providers. Their digests were verified before use. These runs test fresh analysis from the images, including new segmentations and marker measurements. They do not test access to every download from an empty cache or independent reproduction at a second laboratory.

| Input and method | Before area filtering | Retained | Unassigned | Merge |
|---|---:|---:|---:|---|
| Core03 crop, seeded watershed | 1,062 | 793 | 79 | uint16 |
| Core03 crop, InstanSeg | 1,358 | 1,356 | 141 | uint16 |
| Core03 crop, CellSAM v1.2 | 1,624 | 1,575 | 165 | uint16 |
| Full Core03, CellSAM v1.2 | 27,290 | 27,059 | 4,417 | uint32 |

See [stage timings](linux/workflow_timings.csv). In the watershed example, Step 2 took 26.94 s and Step 7 took 3.22 s. On the full image these stages took 622.46 s and 72.96 s respectively, and CellSAM took 439.13 s. Memory is sampled process-tree RSS in MiB. It can double-count shared pages and excludes GPU allocation. Input fetching, initial staging and final readback are excluded. Concurrent processes affect timing.

## What to check

1. Follow the [tutorial](https://yt-pan.github.io/comet_website/tutorials/pipeline_steps.html) in a fresh analysis directory. The watershed comparison checks two independent output trees, tissue and instance pixels and six tables. The CellSAM crop adds a comparison with the packaged reference labels. For the full core the check compares summary values and verifies that the input intensities and labels survive the merge. Its highest identifier is 79,239.
2. Run the two regression suites. The 25 workflow and 11 segmentation tests cover coordinate bounds, overlapping regions, channel ordering, large identifiers, paired masks, missing or ambiguous files, selection across comparable fields, partial mask reuse, joins and sparse matching. Step 10 also accepts newly created relative and absolute directories with spaces.
3. Use the [offline audit](../benchmark/README.md) to recalculate scores from archived predictions. After new inference use `benchmark/verify_tutorial.py` with the work directory and one or more of `crop`, `breast`, `tissue`, `immune`. Reproducing the archived numbers is a stringent within-environment check. Hardware, image decoding and model dependencies can affect individual predictions. Report discrepancies instead of substituting stored outputs.
4. The seven-method COMET breast comparison uses the mean across the same three fields. The pooled comparisons in the supplementary folder combine counts and use different preprocessing. The two reductions are not interchangeable. CellSegmentationEvaluator requires paired masks and fluorescence intensities. A missing nuclear mask is recorded separately from a failed measurement.
5. See [dataset scope](VALIDATION_DATASETS.md) for the point-level, instance-level and tissue-level denominators. The 15-marker Core03 assignments are hypotheses based on marker patterns. The optional background example uses a synthetic matched control. No matched control is inferred for Core03.

## Adapting the workflow

Use registered CYX, one time and z plane, uint16 intensity images with distinct OME channel names, isotropic pixel spacing in µm, upper-left origin and no inferred channel reordering. Review upstream background processing. The two test panels are fixed examples. For a new panel use the scripts under scripts/ with the run logs as command templates, substituting the new panel, tissue indices, channel names, signature and geometry. Do not bypass checksum verification to pass a new image off as Core03. Record the calibration and transformation in a new configuration.

1. Inspect full-resolution bounds and overlaps before extraction. Missing positions have two empty bounds. For split or irregular cores, inspect each region and store its original offset. Do not relabel the same tissue as two independent cores.
2. Inspect all exclusions against the original signal. A nearly circular mask may omit an outlying fragment or include an empty area. The low-texture mask measures local variation. It cannot determine whether a region is biologically negative. In Step 3 the support channel must match the panel after appending tissue. Inspect views with missing proposals or seam artifacts.
3. Skip subtraction for the two example panels. For intensity-matched background pairs, the test below generates its own comparison dataset and runs Steps 5–7. Its JSON map pairs CD45 with TRITC. The result is max(CD45 − TRITC, 0) under the name CD45_bgsubv1. Replace that mapping only after confirming the background acquisition.
4. Keep the area thresholds in physical units when changing pixel size, review excluded objects, and measure the effect of intensity aggregation. Quantile or DAPI-based filters are outside the example. Missing and nonfinite intensities stop Step 9 unless replacement is explicitly requested and logged. The supplied examples use no replacement.
5. Fit each core separately and use unique slide/core/label combinations. Inspect nearly constant markers and all-zero rows before refitting. Do not silently discard a failed core, retry to optimize agreement or treat an unknown category as marker-negative without checking the signature.

~~~bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python tests/regression.py Checks.test_uint32_and_background
~~~
