import os
import glob
import re
import tifffile as tiff
import numpy as np
import pandas as pd
import cv2
import scipy.ndimage
from skimage import exposure, filters, morphology, segmentation, measure, feature, color
import matplotlib.pyplot as plt
import matplotlib.patches
from joblib import Parallel, delayed
import argparse
import sys
from xml.etree import ElementTree as ET


def parse_args():
    parser = argparse.ArgumentParser(
        description="Segment tissue in dearrayed core TIFF files and append or save tissue masks."
    )
    parser.add_argument(
        "--input_dir", 
        type=str,
        required=True,
        help="Root directory containing dearrayed core TIFF files."
    )
    parser.add_argument(
        "--output_dir", 
        type=str,
        default=None,
        help="Required output root, separate from the original input images."
    )
    parser.add_argument(
        "--blur_threshold", 
        type=float, default=0.005,
        help="Blur artifact threshold. Lower values flag fewer initial low-texture pixels."
    )
    parser.add_argument(
        "--max_tissue_fraction_sauvola",
        type=float, default=0.85,
        help="Maximum allowed tissue fraction for Sauvola+Circle before it is rejected."
    )
    parser.add_argument(
        "--dapi_index",
        type=int, default=0,
        help="Nuclear index in legacy three-plane mode. Use --tissue_channel_indices for all other panels."
    )
    parser.add_argument(
        "--tritc_index",
        type=int, default=None,
        help="Channel index used as TRITC for tissue-channel construction."
    )
    parser.add_argument(
        "--cy5_index",
        type=int, default=None,
        help="Channel index used as Cy5 for tissue-channel construction."
    )
    parser.add_argument(
        "--use_all_channels_for_tissue",
        action="store_true",
        help="Combine selected channels after percentile normalization (default unless both legacy dye indices are provided)."
    )
    parser.add_argument(
        "--tissue_channel_indices",
        type=str,
        default=None,
        help="Optional comma-separated channel indices for all-channel tissue mode. Default: all channels."
    )
    parser.add_argument(
        "--tissue_percentile_low",
        type=float,
        default=1.0,
        help="Low percentile for per-channel normalization in all-channel tissue mode."
    )
    parser.add_argument(
        "--tissue_percentile_high",
        type=float,
        default=99.0,
        help="High percentile for per-channel normalization in all-channel tissue mode."
    )
    parser.add_argument(
        "--tissue_channel_aggregation",
        choices=["rms", "mean", "max"],
        default="rms",
        help="How to combine normalized channels in all-channel tissue mode."
    )
    parser.add_argument(
        "--file_pattern",
        type=str, default="*.tif*",
        help="TIFF filename glob pattern to process."
    )
    parser.add_argument(
        "--no_recursive",
        action="store_true",
        help="Only process TIFF files directly inside input_dir."
    )
    parser.add_argument(
        "--standalone_mask_tiff",
        action="store_true",
        help="With output_dir, save only mask TIFFs named *_tissue_mask.tiff instead of full channel stacks."
    )
    parser.add_argument(
        "--qc_dir",
        type=str,
        default=None,
        help="Optional QC image output root. Defaults to output_dir/qc_images or input_dir/qc_images."
    )
    parser.add_argument(
        "--n_workers", 
        type=int, default=-1,
        help="Number of parallel workers. Default (-1) uses all available CPUs."
    )
    args = parser.parse_args()
    if args.output_dir is None or os.path.realpath(args.output_dir)==os.path.realpath(args.input_dir):
        parser.error("Use --output_dir separate from the input directory.")
    if args.output_dir is None and args.standalone_mask_tiff:
        parser.error("--standalone_mask_tiff requires --output_dir.")
    return args


def process_single_core(
    core_image,
    core_image_path,
    core_id,
    prefix,
    qc_output_dir,
    output_path,
    standalone_mask_tiff,
    blur_threshold,
    max_tissue_fraction_sauvola,
    dapi_index,
    tritc_index,
    cy5_index,
    use_all_channels_for_tissue=False,
    tissue_channel_indices=None,
    tissue_percentile_low=1.0,
    tissue_percentile_high=99.0,
    tissue_channel_aggregation="rms",
):
    """
    Processes a single multi-channel core image to segment tissue, detect artifacts,
    and generate detailed Quality Control (QC) plots.
    """
    print(f"--- Processing Core: {prefix}_{core_id} ---")
    os.makedirs(qc_output_dir, exist_ok=True)


    def calculate_core_area(img):
        h, w = img.shape
        radius = min(h, w) // 2
        y, x = np.ogrid[:h, :w]
        center = (h / 2, w / 2)
        mask = (x - center[1])**2 + (y - center[0])**2 <= radius**2
        return np.sum(mask)

    def robust_rescale(img, p_low=1, p_high=99):
        img = img.astype(np.float32)
        lo, hi = np.percentile(img, (p_low, p_high))
        if hi <= lo: hi = img.max()
        out = (img - lo) / (hi - lo + 1e-8)
        return np.clip(out, 0, 1)


    def create_tissue_mask_otsu(img):
        img_smooth = filters.gaussian(img, sigma=1, preserve_range=True)
        thresh = filters.threshold_otsu(img_smooth)
        binary_mask = img_smooth > thresh
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=10)
        binary_mask = morphology.binary_closing(binary_mask, morphology.disk(25))
        binary_mask = scipy.ndimage.binary_fill_holes(binary_mask)
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=int(0.0001 * binary_mask.size))
        tissue_area = np.sum(binary_mask)
        return binary_mask, tissue_area

    def create_tissue_mask_triangle(img):
        img_smooth = filters.gaussian(img, sigma=1, preserve_range=True)
        thresh = filters.threshold_triangle(img_smooth)
        binary_mask = img_smooth > thresh
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=10)
        binary_mask = morphology.binary_closing(binary_mask, morphology.disk(25))
        binary_mask = scipy.ndimage.binary_fill_holes(binary_mask)
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=int(0.0001 * binary_mask.size))
        tissue_area = np.sum(binary_mask)
        return binary_mask, tissue_area

    def create_tissue_mask_niblack(img):
        img_smooth = filters.gaussian(img, sigma=1, preserve_range=True)
        window_size = max(25, int(min(img.shape[0], img.shape[1]) * 0.4))
        window_size = window_size + 1 if window_size % 2 == 0 else window_size
        thresh = filters.threshold_niblack(img_smooth, window_size=window_size)
        binary_mask = img_smooth > thresh
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=10)
        binary_mask = morphology.binary_closing(binary_mask, morphology.disk(25))
        binary_mask = scipy.ndimage.binary_fill_holes(binary_mask)
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=int(0.0001 * binary_mask.size))
        tissue_area = np.sum(binary_mask)
        return binary_mask, tissue_area

    def create_tissue_mask_sauvola(img):
        img_smooth = filters.gaussian(img, sigma=1, preserve_range=True)
        window_size = max(25, int(min(img.shape[0], img.shape[1]) * 0.4))
        window_size = window_size + 1 if window_size % 2 == 0 else window_size
        thresh = filters.threshold_sauvola(img_smooth, window_size=window_size)
        binary_mask = img_smooth > thresh
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=10)
        binary_mask = morphology.binary_closing(binary_mask, morphology.disk(10))
        binary_mask = scipy.ndimage.binary_fill_holes(binary_mask)
        binary_mask = morphology.remove_small_objects(binary_mask, min_size=int(0.0001 * binary_mask.size))
        tissue_area = np.sum(binary_mask)
        return binary_mask, tissue_area

    def create_tissue_mask_watershed(img):
        img_smooth = filters.gaussian(img, sigma=1, preserve_range=True)
        thresh = filters.threshold_triangle(img_smooth)
        binary_mask = img_smooth > thresh
        distance = scipy.ndimage.distance_transform_edt(binary_mask)

        footprint_size = max(3, int(min(img.shape[0], img.shape[1]) * 0.002))
        footprint_size = footprint_size + 1 if footprint_size % 2 == 0 else footprint_size
        peak_coords = feature.peak_local_max(distance,
                                             footprint=np.ones((footprint_size, footprint_size)),
                                             labels=binary_mask)
        local_maxi = np.zeros_like(binary_mask, dtype=bool)
        if len(peak_coords) > 0:
            local_maxi[peak_coords[:, 0], peak_coords[:, 1]] = True
        markers = measure.label(local_maxi)
        labels_ws = segmentation.watershed(-distance, markers, mask=binary_mask)
        region_props = measure.regionprops(labels_ws)
        if len(region_props) > 0:

            top_regions = sorted(region_props, key=lambda r: r.area, reverse=True)

            tissue_mask = np.zeros_like(labels_ws, dtype=bool)
            min_area_threshold = 0.001 * binary_mask.size

            for region in top_regions:
                if region.area >= min_area_threshold:
                    tissue_mask |= (labels_ws == region.label)
        else:
            tissue_mask = binary_mask


        tissue_mask = morphology.binary_closing(tissue_mask, morphology.disk(25))
        tissue_mask = scipy.ndimage.binary_fill_holes(tissue_mask)
        tissue_mask = morphology.remove_small_objects(tissue_mask, min_size=int(0.0001 * tissue_mask.size))
        tissue_area = np.sum(tissue_mask)
        return tissue_mask, tissue_area


    def calculate_circularity(mask):
        if not np.any(mask): return 0
        area = np.sum(mask)
        perimeter = measure.perimeter(mask)
        if perimeter == 0: return 0
        return 4 * np.pi * area / (perimeter ** 2)

    def fit_circle_to_mask(mask):

        contours, _ = cv2.findContours(mask.astype(np.uint8),
                                    cv2.RETR_EXTERNAL,
                                    cv2.CHAIN_APPROX_SIMPLE)

        if not contours:
            return None, None, None


        largest_contour = max(contours, key=cv2.contourArea)

        (center_x, center_y), radius = cv2.minEnclosingCircle(largest_contour)
        return (int(round(center_x)), int(round(center_y))), int(np.ceil(radius)), largest_contour

    def create_circular_prior(center, radius, shape):
        """Create circular mask"""
        y, x = np.ogrid[:shape[0], :shape[1]]
        dist_from_center = np.sqrt((x - center[0])**2 + (y - center[1])**2)
        return dist_from_center <= radius

    def fill_pseudo_holes(mask, gap_size_threshold=0.005):
        """Fill holes connected to outside through tiny gaps"""


        gap_size = max(3, int(min(mask.shape) * gap_size_threshold))
        closing_kernel = morphology.disk(gap_size)
        closed_mask = morphology.binary_closing(mask, closing_kernel)


        filled_mask = scipy.ndimage.binary_fill_holes(closed_mask)


        dilated_original = morphology.binary_dilation(mask, morphology.disk(gap_size // 2))


        final_mask = filled_mask & (dilated_original | mask)

        return final_mask

    def apply_active_contour_refinement(mask, img, center, radius, active_contour_iterations=100):
        """Apply active contour to refine boundary using initial mask as starting point"""
        try:

            initial_level_set = mask.astype(float)


            img_smooth = filters.gaussian(img, sigma=1)
            edges = filters.sobel(img_smooth)
            edge_map = 1.0 / (1.0 + edges)


            y, x = np.ogrid[:img.shape[0], :img.shape[1]]
            dist_from_center = np.sqrt((x - center[0])**2 + (y - center[1])**2)


            circular_guidance = (dist_from_center - radius) / radius


            alpha = 0.3
            combined_field = (1 - alpha) * edge_map + alpha * (1.0 / (1.0 + np.abs(circular_guidance)))


            refined_mask = segmentation.morphological_geodesic_active_contour(
                combined_field,
                num_iter=active_contour_iterations,
                init_level_set=initial_level_set,
                smoothing=2,
                balloon=0,
                threshold=0.5
            )


            refined_mask = fill_pseudo_holes(refined_mask, gap_size_threshold=0.005)


            max_constraint = create_circular_prior(center, int(radius * 1.2), img.shape)
            refined_mask = refined_mask & max_constraint

            return refined_mask

        except Exception as e:
            print(f"Active contour failed: {e}")

            return mask

    def handle_scattered_components(mask, center, fitted_radius, scatter_radius_multiplier=1.05):
        """Handle scattered core components"""

        labeled_components = measure.label(mask)
        component_props = measure.regionprops(labeled_components)

        if len(component_props) <= 1:
            return mask, []


        main_component = max(component_props, key=lambda x: x.area)
        main_mask = (labeled_components == main_component.label)


        satellite_components = []
        final_mask = main_mask.copy()

        for prop in component_props:
            if prop.label == main_component.label:
                continue


            centroid_dist = np.sqrt((prop.centroid[1] - center[0])**2 +
                                (prop.centroid[0] - center[1])**2)

            within_radius = centroid_dist <= scatter_radius_multiplier * fitted_radius
            min_size = 0.01 * main_component.area

            if within_radius and prop.area >= min_size:
                component_mask = (labeled_components == prop.label)
                final_mask |= component_mask
                satellite_components.append({
                    'label': prop.label,
                    'area': prop.area,
                    'centroid': prop.centroid,
                    'distance': centroid_dist
                })

        return final_mask, satellite_components


    def apply_circle_fit_pipeline(base_segmentation_func, img,
                                  scatter_radius_multiplier=1.05,
                                  active_contour_iterations=100):
        initial_mask, initial_tissue_area = base_segmentation_func(img)
        if not np.any(initial_mask):
            return initial_mask, initial_tissue_area, {'error': 'No initial tissue detected'}

        center, fitted_radius, main_contour = fit_circle_to_mask(initial_mask)
        if center is None:
            return initial_mask, initial_tissue_area, {'error': 'Circle fitting failed'}


        constrained_mask = initial_mask


        refined_mask = apply_active_contour_refinement(constrained_mask, img, center, fitted_radius, active_contour_iterations)


        final_mask, satellites = handle_scattered_components(refined_mask, center, fitted_radius, scatter_radius_multiplier)


        final_tissue_area = np.sum(final_mask)
        final_circularity = calculate_circularity(final_mask)


        metadata = {
            'initial_area': initial_tissue_area,
            'final_area': final_tissue_area,
            'fitted_center': center,
            'fitted_radius': fitted_radius,
            'final_circularity': final_circularity,
            'satellite_components': satellites,
            'n_satellites': len(satellites)
        }

        return final_mask, final_tissue_area, metadata


    def create_fold_mask(img, disk_size=15, brightness_percentile=99.7):
        footprint = morphology.disk(disk_size)
        white_tophat = morphology.white_tophat(img, footprint)
        bright_threshold = np.percentile(img, brightness_percentile)
        tophat_threshold = 0
        if np.any(white_tophat > 0): tophat_threshold = filters.threshold_otsu(white_tophat[white_tophat > 0])
        fold_mask = (white_tophat > tophat_threshold) & (img > bright_threshold)
        fold_mask = morphology.binary_closing(fold_mask, morphology.disk(3))
        fold_mask = morphology.remove_small_objects(fold_mask, min_size=50)
        return fold_mask

    def create_dark_artifact_mask(img, disk_size=25, low_intensity_thresh=0.1):
        footprint = morphology.disk(disk_size)
        black_tophat = morphology.black_tophat(img, footprint)
        tophat_threshold = 0
        if np.any(black_tophat > 0): tophat_threshold = filters.threshold_otsu(black_tophat[black_tophat > 0])
        dark_mask = (black_tophat > tophat_threshold) & (img < low_intensity_thresh)
        dark_mask = scipy.ndimage.binary_fill_holes(dark_mask)
        dark_mask = morphology.remove_small_objects(dark_mask, min_size=100)
        return dark_mask

    def create_bright_artifact_mask(img, disk_size=15, brightness_percentile=99.7):
        """
        Identifies bright artifacts like tissue folds and in-focus bubbles,
        which are common in fluorescence imaging.
        
        This uses a white top-hat transform to find bright features smaller than the disk_size.
        """
        img_size = img.shape[0] * img.shape[1]
        footprint = morphology.disk(disk_size)
        white_tophat = morphology.white_tophat(img, footprint)


        bright_threshold = np.percentile(img, brightness_percentile)


        tophat_threshold = 0
        if np.any(white_tophat > 0):
            tophat_threshold = filters.threshold_otsu(white_tophat[white_tophat > 0])

        artifact_mask = (white_tophat > tophat_threshold) & (img > bright_threshold)


        artifact_mask = morphology.binary_closing(artifact_mask, morphology.disk(3))
        artifact_mask = morphology.remove_small_objects(artifact_mask, min_size=int(0.0001 * img_size),
                                                        connectivity=2)
        return artifact_mask

    def create_blur_mask(img, blur_threshold=0.1, window_size=15):
        """
        Identifies blurry regions using Laplacian variance. Low variance
        corresponds to out-of-focus areas or smooth bubbles.
        
        Uses scipy.ndimage for compatibility across different scikit-image versions.
        """

        img_size = img.shape[0] * img.shape[1]
        lap = filters.laplace(img)
        lap_abs = np.abs(lap)


        local_mean = scipy.ndimage.uniform_filter(lap_abs.astype(np.float32), size=window_size)
        local_mean_sq = scipy.ndimage.uniform_filter((lap_abs**2).astype(np.float32), size=window_size)
        local_variance = local_mean_sq - local_mean**2


        variance_normalized = robust_rescale(local_variance, p_low=0, p_high=100)


        blur_mask = variance_normalized < blur_threshold


        blur_mask = morphology.remove_small_objects(blur_mask, 200)
        blur_mask = morphology.remove_small_objects(blur_mask, min_size=int(0.0001 * img_size),
                                                        connectivity=2)
        return blur_mask

    def create_blur_mask(img, blur_threshold=0.01, sigma=-1, window_size=-1, open_close_radius=-1):
        """Identify low-texture regions using normalized local Laplacian-of-Gaussian variance."""
        if sigma <= 0:
            sigma = max(2, int(max(img.shape) * 0.001))

        if window_size <= 0:
            window_size = max(50, 10*sigma)
            window_size = window_size + 1 if window_size % 2 == 0 else window_size

        if open_close_radius <= 0:
            open_close_radius = max(3, int(max(img.shape) * 0.001))


        log_filtered = filters.laplace(filters.gaussian(img, sigma=sigma))


        log_abs = np.abs(log_filtered)


        local_mean = scipy.ndimage.uniform_filter(log_abs.astype(np.float32), size=window_size)
        local_mean_sq = scipy.ndimage.uniform_filter((log_abs**2).astype(np.float32), size=window_size)
        local_variance = local_mean_sq - local_mean**2


        if np.max(local_variance) > 0:
            variance_normalized = local_variance / np.max(local_variance)
        else:
            variance_normalized = local_variance

        initial_blur_mask = variance_normalized < blur_threshold
        footprint = morphology.disk(open_close_radius)
        opened_mask = morphology.opening(initial_blur_mask, footprint)
        closed_mask = morphology.closing(opened_mask, footprint)


        blur_mask = morphology.remove_small_objects(closed_mask,
                                                    min_size=int(0.0001 * img.shape[0] * img.shape[1]))
        return blur_mask


    def create_blur_mask_log(img, blur_threshold=0.02, sigma=2, window_size=15):
        """Method 1: Laplacian-of-Gaussian based blur detection"""
        log_filtered = filters.laplace(filters.gaussian(img, sigma=sigma))
        log_abs = np.abs(log_filtered)
        local_mean = scipy.ndimage.uniform_filter(log_abs.astype(np.float32), size=window_size)
        local_mean_sq = scipy.ndimage.uniform_filter((log_abs**2).astype(np.float32), size=window_size)
        local_variance = local_mean_sq - local_mean**2
        if np.max(local_variance) > 0:
            variance_normalized = local_variance / np.max(local_variance)
        else:
            variance_normalized = local_variance
        blur_mask = variance_normalized < blur_threshold
        blur_mask = morphology.remove_small_objects(blur_mask, 200)
        blur_mask = morphology.binary_closing(blur_mask, morphology.disk(10))
        blur_mask = morphology.remove_small_objects(blur_mask,
                                                    min_size=int(0.0001 * img.shape[0] * img.shape[1]),
                                                    connectivity=2)
        return blur_mask

    def create_blur_mask_gradient(img, blur_threshold=0.05, window_size=15):
        """Method 2: Gradient magnitude based blur detection"""

        gradient = filters.sobel(img)


        local_grad = scipy.ndimage.uniform_filter(gradient, size=window_size)


        if np.max(local_grad) > 0:
            grad_normalized = local_grad / np.max(local_grad)
        else:
            grad_normalized = local_grad

        blur_mask = grad_normalized < blur_threshold
        blur_mask = morphology.remove_small_objects(blur_mask, 100)
        blur_mask = morphology.binary_closing(blur_mask, morphology.disk(8))
        blur_mask = morphology.remove_small_objects(blur_mask,
                                                    min_size=int(0.0001 * img.shape[0] * img.shape[1]),
                                                    connectivity=2)
        return blur_mask

    def create_blur_mask_contrast(img, contrast_threshold=0.1, window_size=21):
        """Method 3: Local contrast based blur detection"""

        local_mean = scipy.ndimage.uniform_filter(img, size=window_size)
        local_mean_sq = scipy.ndimage.uniform_filter(img**2, size=window_size)
        local_std = np.sqrt(local_mean_sq - local_mean**2)


        if np.max(local_std) > 0:
            contrast_normalized = local_std / np.max(local_std)
        else:
            contrast_normalized = local_std

        blur_mask = contrast_normalized < contrast_threshold
        blur_mask = morphology.remove_small_objects(blur_mask, 150)
        blur_mask = morphology.binary_closing(blur_mask, morphology.disk(8))
        blur_mask = morphology.remove_small_objects(blur_mask,
                                                    min_size=int(0.0001 * img.shape[0] * img.shape[1]),
                                                    connectivity=2)
        return blur_mask

    def create_bubble_mask_circular(img, min_radius=10, max_radius=100, sensitivity=0.3):
        """Method 4: Circular/blob detection for round bubbles"""

        img_uint8 = (img * 255).astype(np.uint8)


        img_blur = cv2.GaussianBlur(img_uint8, (5, 5), 0)


        circles = cv2.HoughCircles(
            img_blur, cv2.HOUGH_GRADIENT, dp=1, minDist=min_radius*2,
            param1=50, param2=int(30 * sensitivity),
            minRadius=min_radius, maxRadius=max_radius
        )


        bubble_mask = np.zeros_like(img, dtype=bool)
        if circles is not None:
            circles = np.round(circles[0, :]).astype("int")
            for (x, y, r) in circles:

                y_coords, x_coords = np.ogrid[:img.shape[0], :img.shape[1]]
                circle_mask = (x_coords - x)**2 + (y_coords - y)**2 <= r**2
                bubble_mask |= circle_mask

        bubble_mask = morphology.remove_small_objects(bubble_mask,
                                                    min_size=int(0.0001 * img.shape[0] * img.shape[1]),
                                                    connectivity=2)
        return bubble_mask

    def create_bubble_mask_rings(img, ring_thickness=3, min_radius=15, max_radius=80):
        """Method 5: Ring detection for bubble edges/boundaries"""

        img_smooth = filters.gaussian(img, sigma=1)


        gradient = filters.sobel(img_smooth)


        ring_mask = np.zeros_like(img, dtype=bool)


        for radius in range(min_radius, max_radius, 5):

            outer_disk = morphology.disk(radius + ring_thickness)
            inner_disk = morphology.disk(max(1, radius - ring_thickness))
            ring_element = outer_disk.astype(bool)
            if inner_disk.shape[0] < outer_disk.shape[0]:

                start_row = (outer_disk.shape[0] - inner_disk.shape[0]) // 2
                start_col = (outer_disk.shape[1] - inner_disk.shape[1]) // 2
                ring_element[start_row:start_row + inner_disk.shape[0],
                           start_col:start_col + inner_disk.shape[1]] &= ~inner_disk


            ring_response = cv2.filter2D(gradient, -1, ring_element.astype(np.float32))


            ring_thresh = filters.threshold_otsu(ring_response[ring_response > 0]) if np.any(ring_response > 0) else 0
            ring_mask |= ring_response > ring_thresh


        ring_mask = morphology.remove_small_objects(ring_mask, 100)
        ring_mask = morphology.binary_closing(ring_mask, morphology.disk(5))
        ring_mask = morphology.remove_small_objects(ring_mask,
                                                    min_size=int(0.0001 * img.shape[0] * img.shape[1]),
                                                    connectivity=2)
        return ring_mask

    def create_comprehensive_artifact_mask(img):
        """Combine all detection methods with individual results"""

        blur_log = create_blur_mask_log(img, blur_threshold=blur_threshold)
        blur_grad = create_blur_mask_gradient(img)
        blur_contrast = create_blur_mask_contrast(img)
        bubble_circular = create_bubble_mask_circular(img)
        bubble_rings = create_bubble_mask_rings(img)


        combined_blur = blur_log | blur_grad | blur_contrast
        combined_bubbles = bubble_circular | bubble_rings
        combined_all = combined_blur | combined_bubbles

        return {
            'blur_log': blur_log,
            'blur_gradient': blur_grad, 
            'blur_contrast': blur_contrast,
            'bubble_circular': bubble_circular,
            'bubble_rings': bubble_rings,
            'combined_blur': combined_blur,
            'combined_bubbles': combined_bubbles,
            'combined_all': combined_all
        }


    max_channel = core_image.shape[0] - 1
    if use_all_channels_for_tissue:
        if tissue_channel_indices:
            selected_indices = [int(x.strip()) for x in tissue_channel_indices.split(",") if x.strip()]
        else:
            selected_indices = list(range(core_image.shape[0]))
        selected_indices = [i if i >= 0 else core_image.shape[0] + i for i in selected_indices]
        bad_indices = [i for i in selected_indices if i < 0 or i > max_channel]
        if bad_indices:
            raise ValueError(f"All-channel tissue indices outside image channel range 0-{max_channel}: {bad_indices}")
        if not selected_indices:
            raise ValueError("No channels selected for all-channel tissue mode.")

        if not 0 <= tissue_percentile_low < tissue_percentile_high <= 100:
            raise ValueError("Require 0 <= low < high <= 100")
        if len(selected_indices)!=len(set(selected_indices)):
            raise ValueError("Duplicate tissue channel")
        tissue_channel = None
        for i in selected_indices:
            v = robust_rescale(core_image[i], p_low=tissue_percentile_low, p_high=tissue_percentile_high)
            if tissue_channel_aggregation=="rms":
                v = v**2
            if tissue_channel is None:
                tissue_channel = v.copy()
            elif tissue_channel_aggregation=="max":
                np.maximum(tissue_channel,v,out=tissue_channel)
            else:
                tissue_channel += v
        del v
        if tissue_channel_aggregation in ("mean","rms"):
            tissue_channel /= len(selected_indices)
        if tissue_channel_aggregation=="rms":
            np.sqrt(tissue_channel,out=tissue_channel)
        dapi_channel = tissue_channel
        tritc_channel = tissue_channel
        cy5_channel = tissue_channel
        channel_label = (
            f"All channels ({len(selected_indices)}) "
            f"{tissue_channel_aggregation.upper()} P{tissue_percentile_low:g}-P{tissue_percentile_high:g}"
        )
    else:
        for channel_name, channel_index in {
            "DAPI": dapi_index,
            "TRITC": tritc_index,
            "Cy5": cy5_index,
        }.items():
            if channel_index < 0 or channel_index > max_channel:
                raise ValueError(
                    f"{channel_name} channel index {channel_index} is outside image channel range 0-{max_channel}"
                )

        dapi_channel = robust_rescale(core_image[dapi_index])
        tritc_channel = robust_rescale(core_image[tritc_index])
        cy5_channel = robust_rescale(core_image[cy5_index])
        tissue_channel = np.sqrt((dapi_channel**2 + tritc_channel**2 + cy5_channel**2) / 3)
        channel_label = f"R channel {cy5_index}, G channel {tritc_index}, B channel {dapi_index}"
    tissue_channel = exposure.rescale_intensity(tissue_channel)


    core_area = calculate_core_area(tissue_channel)

    binary_mask_otsu, tissue_area_otsu = create_tissue_mask_otsu(tissue_channel)
    binary_mask_triangle, tissue_area_triangle = create_tissue_mask_triangle(tissue_channel)
    binary_mask_niblack, tissue_area_niblack = create_tissue_mask_niblack(tissue_channel)
    binary_mask_sauvola, tissue_area_sauvola = create_tissue_mask_sauvola(tissue_channel)
    binary_mask_ws, tissue_area_ws = create_tissue_mask_watershed(tissue_channel)

    binary_mask_triangle_c, tissue_area_triangle_c, metadata_triangle_c = apply_circle_fit_pipeline(create_tissue_mask_triangle, tissue_channel)
    binary_mask_otsu_c, tissue_area_otsu_c, metadata_otsu_c = apply_circle_fit_pipeline(create_tissue_mask_otsu, tissue_channel)
    binary_mask_sauvola_c, tissue_area_sauvola_c, metadata_sauvola_c = apply_circle_fit_pipeline(create_tissue_mask_sauvola, tissue_channel)

    masks_data = [
        ('Triangle', binary_mask_triangle, tissue_area_triangle, None),
        ('Otsu', binary_mask_otsu, tissue_area_otsu, None),
        ('Sauvola', binary_mask_sauvola, tissue_area_sauvola, None),
        ('Watershed', binary_mask_ws, tissue_area_ws, None),
        ('Triangle+Circle', binary_mask_triangle_c, tissue_area_triangle_c, metadata_triangle_c),
        ('Otsu+Circle', binary_mask_otsu_c, tissue_area_otsu_c, metadata_otsu_c),
        ('Sauvola+Circle', binary_mask_sauvola_c, tissue_area_sauvola_c, metadata_sauvola_c)
    ]


    def identify_best_method(masks_data, core_area, max_tissue_fraction_sauvola=0.85):
        """Select the most circular valid circle-fit mask, falling back to non-circle masks."""
        valid_circle_methods = []
        for i, (name, mask, area, meta) in enumerate(masks_data):

            if "+Circle" in name and meta and 'error' not in meta:

                if name == 'Sauvola+Circle':
                    tissue_fraction = area / core_area if core_area > 0 else 0
                    if tissue_fraction > max_tissue_fraction_sauvola:
                        continue


                valid_circle_methods.append({
                    'index': i, 
                    'circ': meta['final_circularity']
                })


        if valid_circle_methods:

            best_method = max(valid_circle_methods, key=lambda x: x['circ'])
            return best_method['index']


        best_fallback_idx = -1
        best_fallback_circ = -1.0
        for i, (name, mask, area, meta) in enumerate(masks_data):
            if "+Circle" not in name and np.any(mask): 
                circ = calculate_circularity(mask)
                if circ > best_fallback_circ:
                    best_fallback_circ = circ
                    best_fallback_idx = i

        return best_fallback_idx

    best_method_idx = identify_best_method(
        masks_data,
        core_area,
        max_tissue_fraction_sauvola=max_tissue_fraction_sauvola,
    )

    if best_method_idx == -1:
        print(f"WARNING: No suitable initial segmentation found for {prefix}_{core_id}. Using empty mask.")
        best_method_name = "None"
        best_initial_mask = np.zeros(tissue_channel.shape, dtype=bool)
    else:
        best_method_name, best_initial_mask, _, _ = masks_data[best_method_idx]

    bright_artifact_mask = create_bright_artifact_mask(tissue_channel)
    blur_artifact_mask = create_blur_mask(tissue_channel, blur_threshold=blur_threshold)

    combined_artifact_mask = blur_artifact_mask
    final_clean_mask = best_initial_mask & ~combined_artifact_mask
    np.savez_compressed(os.path.join(qc_output_dir, f"{prefix}_{core_id}_mask_stages.npz"),
                        initial=best_initial_mask.astype(bool), blur=combined_artifact_mask.astype(bool),
                        final=final_clean_mask.astype(bool))


    rgb_composite = np.stack([cy5_channel, tritc_channel, dapi_channel], axis=-1)


    fig1, axes1 = plt.subplots(2, 4, figsize=(16, 8))
    axes1 = axes1.flatten()


    def draw_circle_on_axis(ax, center, radius, color='yellow', linewidth=2):
        circle = matplotlib.patches.Circle(center, radius, fill=False, color=color, linewidth=linewidth)
        ax.add_patch(circle)


    axes1[0].imshow(rgb_composite)
    axes1[0].set_title(f'{prefix}_{core_id}\n{channel_label}')
    axes1[0].axis('off')


    for i, (method_name, mask, tissue_area, metadata) in enumerate(masks_data, 1):
        ax = axes1[i]
        ax.axis('off')  


        if metadata is not None and 'error' in metadata:
            ax.text(0.5, 0.5, f'{method_name}\n\nError:\n{metadata["error"]}', 
                   transform=ax.transAxes, ha='center', va='center', fontsize=10,
                   bbox=dict(boxstyle="round,pad=0.3", facecolor="lightcoral"))
            continue


        overlay = color.label2rgb(mask, image=tissue_channel,
                                 alpha=0.3, bg_label=0, colors=['red'])
        ax.imshow(overlay)


        if metadata is not None and 'fitted_center' in metadata and 'fitted_radius' in metadata:
            center = metadata['fitted_center']
            radius = metadata['fitted_radius']
            if center is not None and radius is not None:
                draw_circle_on_axis(ax, center, radius, color='yellow', linewidth=2)

            initial_fraction = metadata['initial_area'] / core_area
            final_fraction = tissue_area / core_area
            circularity = metadata['final_circularity']

            ax.text(0.01, 0.99, f'{method_name}\nTissue: {initial_fraction:.3f}→{final_fraction:.3f}\nCirc: {circularity:.3f}',
                transform=ax.transAxes, va='top', ha='left', fontsize=9,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.8))


        else:
            tissue_fraction = tissue_area / core_area
            ax.text(0.01, 0.99, f'{method_name}\nTissue: {tissue_fraction:.3f}',
                transform=ax.transAxes, va='top', ha='left', fontsize=9,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.8))

    plt.tight_layout()

    if best_method_idx != -1:
        best_ax = axes1[best_method_idx + 1]
        bbox = best_ax.get_position()
        border_rect = matplotlib.patches.Rectangle(
            (bbox.x0 - 0.005, bbox.y0 - 0.005),
            bbox.width + 0.01, bbox.height + 0.01,
            transform=fig1.transFigure,
            fill=False,
            edgecolor='lime', 
            linewidth=4
        )
        fig1.patches.append(border_rect)

    plot1_path = os.path.join(qc_output_dir, f"{prefix}_{core_id}_segmentation_comparison.png")
    plt.savefig(plot1_path, bbox_inches='tight', dpi=300)
    plt.close(fig1)


    fig2, axes2 = plt.subplots(2, 3, figsize=(15, 10))
    axes2 = axes2.flatten()
    fig2.suptitle(f'Artifact Removal for {prefix}_{core_id} (Best Method: {best_method_name})', fontsize=16)


    axes2[0].imshow(rgb_composite)
    axes2[0].set_title('RGB Composite')
    axes2[0].axis('off')


    initial_overlay = color.label2rgb(best_initial_mask, tissue_channel, alpha=0.4, bg_label=0, colors=['cyan'])
    axes2[1].imshow(initial_overlay)
    axes2[1].set_title(f'Best Initial Mask')
    axes2[1].axis('off')


    axes2[2].imshow(bright_artifact_mask, cmap='hot')
    axes2[2].set_title(f'Bright Artifacts (Folds/Bubbles)')
    axes2[2].axis('off')


    axes2[3].imshow(blur_artifact_mask, cmap='hot')
    axes2[3].set_title(f'Blurry Artifacts (Low Focus)')
    axes2[3].axis('off')


    axes2[4].imshow(combined_artifact_mask, cmap='hot')
    axes2[4].set_title(f'Combined Artifacts')
    axes2[4].axis('off')


    final_fraction = np.sum(final_clean_mask) / core_area if core_area > 0 else 0
    final_overlay = color.label2rgb(final_clean_mask, tissue_channel, alpha=0.4, bg_label=0, colors=['lime'])
    axes2[5].imshow(final_overlay)
    axes2[5].set_title(f'Final Clean Mask (Fraction: {final_fraction:.3f})')
    axes2[5].axis('off')

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plot2_path = os.path.join(qc_output_dir, f"{prefix}_{core_id}_artifact_removal_steps.png")
    plt.savefig(plot2_path, dpi=200)
    plt.close(fig2)


    print(f"--- Saving tissue mask output for Core: {prefix}_{core_id} ---")

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    mask_to_save = final_clean_mask.astype(np.uint8)

    if standalone_mask_tiff:
        tiff.imwrite(output_path, mask_to_save, imagej=True)
        saved_mode = "standalone_mask"
    else:
        mask_channel = mask_to_save.astype(core_image.dtype, copy=False)[np.newaxis, :, :]
        output_stack = np.concatenate([core_image, mask_channel], axis=0)
        write_path = output_path
        if os.path.abspath(output_path) == os.path.abspath(core_image_path):
            write_path = output_path + ".tmp"
        tiff.imwrite(write_path, output_stack, photometric="minisblack", ome=False, metadata={"axes": "CYX"})
        if write_path != output_path:
            os.replace(write_path, output_path)
        saved_mode = "full_stack_with_tissue_mask_channel"

    return {
        "input_path": core_image_path,
        "output_path": output_path,
        "saved_mode": saved_mode,
        "best_method": best_method_name,
        "tissue_fraction": float(np.sum(final_clean_mask) / core_area) if core_area > 0 else np.nan,
        "tissue_pixels": int(np.count_nonzero(final_clean_mask)),
        "image_pixels": int(final_clean_mask.size),
        "tissue_fraction_of_image": float(np.count_nonzero(final_clean_mask) / final_clean_mask.size),
        "tissue_channel_mode": "all_channels" if use_all_channels_for_tissue else "three_channel",
        "tissue_channel_label": channel_label,
    }


def main():
    args = parse_args()
    if args.tritc_index is None and args.cy5_index is None:
        args.use_all_channels_for_tissue = True
    elif args.tritc_index is None or args.cy5_index is None or args.use_all_channels_for_tissue or args.tissue_channel_indices:
        raise ValueError("Use --tissue_channel_indices or specify both legacy dye indices, not a mixture")

    if not os.path.exists(args.input_dir):
        print(f"Error: input_dir {args.input_dir} does not exist!")
        sys.exit(1)

    n_workers = args.n_workers if args.n_workers > 0 else -1
    print(f"Using {n_workers} parallel workers.")
    print(f"Input directory: {args.input_dir}")
    print(f"Output directory: {args.output_dir if args.output_dir else '[in-place append mode]'}")
    print(f"Standalone mask TIFF mode: {args.standalone_mask_tiff}")
    print(f"Blur threshold: {args.blur_threshold}")
    print(f"Max Sauvola+Circle tissue fraction: {args.max_tissue_fraction_sauvola}")
    if args.use_all_channels_for_tissue:
        print(
            "Tissue channel mode: all selected channels "
            f"(indices={args.tissue_channel_indices or 'all'}, "
            f"percentiles={args.tissue_percentile_low}-{args.tissue_percentile_high}, "
            f"aggregation={args.tissue_channel_aggregation})"
        )
    else:
        print(f"Tissue channel indices: DAPI={args.dapi_index}, TRITC={args.tritc_index}, Cy5={args.cy5_index}")

    if args.output_dir:
        os.makedirs(args.output_dir, exist_ok=True)

    qc_root = args.qc_dir
    if qc_root is None:
        qc_root = os.path.join(args.output_dir if args.output_dir else args.input_dir, "qc_images")
    os.makedirs(qc_root, exist_ok=True)

    glob_pattern = os.path.join(args.input_dir, args.file_pattern)
    image_paths = glob.glob(glob_pattern)
    if not args.no_recursive:
        recursive_pattern = os.path.join(args.input_dir, "**", args.file_pattern)
        image_paths = glob.glob(recursive_pattern, recursive=True)
    image_paths = sorted(set(image_paths))
    image_paths = [
        p for p in image_paths
        if os.path.isfile(p)
        and os.path.splitext(p)[1].lower() in (".tif", ".tiff")
    ]
    tasks = []
    # Numerical channel selection is valid only for a consistent acquisition panel.
    panel = None
    for path in image_paths:
        with tiff.TiffFile(path) as image:
            series = image.series[0]
            if series.axes not in ("CYX", "YXC"):
                raise ValueError(f"Expected CYX or YXC, found {series.axes} in {path}")
            channels = series.shape[series.axes.index("C")]
            names = ()
            if image.ome_metadata:
                pixels = ET.fromstring(image.ome_metadata).find(".//{*}Pixels")
                names = tuple(c.get("Name", "").strip() for c in pixels.findall("{*}Channel"))
                if len(names) != channels or not all(names) or len(set(n.casefold() for n in names)) != channels:
                    raise ValueError(f"Provide distinct OME channel names in {path}")
            if panel is None:
                panel = channels, names
            elif panel != (channels, names):
                raise ValueError(f"Channel order or panel differs in {path}. Process each panel separately.")

    if not image_paths:
        raise SystemExit(f"No TIFF files found in {args.input_dir}. Please check the path.")
    else:
        print(f"Found {len(image_paths)} core images to process.")

        for path in image_paths:
            try:
                basename = os.path.basename(path)
                filename_no_ext = os.path.splitext(basename)[0]

                match = re.match(r'^(.*?)_([A-Z]\d{1,2})$', filename_no_ext)
                if match:
                    prefix, core_id = match.groups()
                else:
                    parts = filename_no_ext.rsplit('_', 1)
                    prefix = parts[0]
                    core_id = parts[1] if len(parts) > 1 else 'core'

                rel_path = os.path.relpath(path, args.input_dir)
                rel_dir = os.path.dirname(rel_path)
                qc_output_dir = os.path.join(qc_root, rel_dir)

                if args.output_dir:
                    out_dir = os.path.join(args.output_dir, rel_dir)
                    if args.standalone_mask_tiff:
                        output_name = f"{filename_no_ext}_tissue_mask.tiff"
                    else:
                        output_name = basename
                    output_path = os.path.join(out_dir, output_name)
                else:
                    output_path = path


                tasks.append({
                    'path': path,
                    'core_id': core_id,
                    'prefix': prefix,
                    'output_path': output_path,
                    'qc_output_dir': qc_output_dir,
                })
            except Exception as e:
                print(f"Error parsing filename {basename}: {e}")

    def run_task(task):
        try:
            with tiff.TiffFile(task['path']) as source:
                series = source.series[0]
                core_image = series.asarray()
                if series.axes == "YXC":
                    core_image = np.moveaxis(core_image, -1, 0)

            results = process_single_core(
                core_image=core_image,
                core_image_path=task['path'],
                core_id=task['core_id'],
                prefix=task['prefix'],
                qc_output_dir=task['qc_output_dir'],
                output_path=task['output_path'],
                standalone_mask_tiff=args.standalone_mask_tiff,
                blur_threshold=args.blur_threshold,
                max_tissue_fraction_sauvola=args.max_tissue_fraction_sauvola,
                dapi_index=args.dapi_index,
                tritc_index=args.tritc_index,
                cy5_index=args.cy5_index,
                use_all_channels_for_tissue=args.use_all_channels_for_tissue,
                tissue_channel_indices=args.tissue_channel_indices,
                tissue_percentile_low=args.tissue_percentile_low,
                tissue_percentile_high=args.tissue_percentile_high,
                tissue_channel_aggregation=args.tissue_channel_aggregation,
            )
            return results
        except Exception as e:
            print(f"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
            print(f"ERROR processing {os.path.basename(task['path'])}: {e}")
            print(f"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")

    if tasks:
        print(f"\nStarting parallel processing of {len(tasks)} tasks...")
        results = Parallel(n_jobs=n_workers, verbose=10)(
            delayed(run_task)(task) for task in tasks
        )
        successful = [r for r in results if r is not None]
        failed = len(results) - len(successful)
        if successful:
            summary_path = os.path.join(qc_root, "tissue_segmentation_summary.csv")
            pd.DataFrame(successful).to_csv(summary_path, index=False)
            print(f"Saved QC summary: {summary_path}")
        print(f"Successful cores: {len(successful)}")
        print(f"Failed cores: {failed}")
        if failed:
            sys.exit(1)
        print("\nProcessing complete.")


if __name__ == "__main__":
    main()
