import argparse
import os
import sys

from pyometiff import OMETIFFReader, OMETIFFWriter
import numpy as np
import pandas as pd
from joblib import Parallel, delayed

def parse_args():
    """Parses command-line arguments."""  
    parser = argparse.ArgumentParser(
        description="Parser for slide image dearraying using the correct pyometiff pattern."  
    )
    parser.add_argument("--slide_image_path", type=str, required=True, help="Path to the slide image file.")  
    parser.add_argument("--dearray_coor_csv_path", type=str, required=True, help="Path to the dearray coordinates CSV file.")  
    parser.add_argument("--output_dir", type=str, required=True, help="Directory to store the output files.")  
    parser.add_argument("--n_workers", type=int, default=-1, help="Number of parallel workers. Default (-1) uses all available CPUs.")  
    return parser.parse_args()

def read_slide_image_and_metadata(image_path):
    """  
    Reads the TIFF slide image and its metadata dictionary using OMETIFFReader.
    """  
    if not os.path.exists(image_path):
        raise FileNotFoundError(f"Slide image file {image_path} not found.")
    try:
        reader = OMETIFFReader(fpath=image_path)

        image, metadata, _ = reader.read()


        return image, metadata
    except Exception as e:
        raise RuntimeError(f"Error reading slide image with pyometiff: {e}")

def read_dearray_coordinates(csv_path):
    """Read core coordinates from the CSV file."""
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"Coordinates CSV file {csv_path} not found.")
    try:
        df = pd.read_csv(csv_path)
        prefix = os.path.splitext(os.path.basename(csv_path))[0]
        coordinates = []
        for _, row in df.iterrows():
            core_id = row['Core ID']  
            if pd.isna(row['x']) or pd.isna(row['y']):  
                continue
            x_min, x_max = map(int, row['x'].split(':'))  
            y_min, y_max = map(int, row['y'].split(':'))  
            coordinates.append({'core_id': core_id, 'x_min': x_min, 'x_max': x_max, 'y_min': y_min, 'y_max': y_max})  
        return prefix, coordinates
    except Exception as e:
        raise RuntimeError(f"Error reading coordinates CSV: {e}")

def dearray_cores_to_list(whole_slide_image, coordinates):
    """Extract cores from the whole-slide image."""
    print(f"Dearraying {len(coordinates)} cores into memory...")
    core_list = []

    for core in coordinates:
        core_id = core['core_id']  
        x_min, x_max = core['x_min'], core['x_max']  
        y_min, y_max = core['y_min'], core['y_max']  


        core_image = whole_slide_image[:, y_min:y_max, x_min:x_max]
        if core_image.size == 0:
            print(f"Warning: Core {core_id} at x:({x_min},{x_max}), y:({y_min},{y_max}) has zero size. Skipping.")
            continue

        core_list.append((core_id, core_image))

    print(f"Dearraying complete! Extracted {len(core_list)} valid cores.")
    return core_list

def save_single_core_tiff(core_id, core_image, prefix, prefix_output_dir, original_metadata):
    """  
    Saves a single extracted core as a valid OME-TIFF using the documented
    OMETIFFWriter pattern.
    """  
    try:
        output_filename = f"{prefix}_{core_id}.tiff"
        output_path = os.path.join(prefix_output_dir, output_filename)


        writer = OMETIFFWriter(
            fpath=output_path,
            dimension_order="CYX",      
            array=core_image,
            metadata=original_metadata,
        )


        writer.write()

    except Exception as e:
        print(f"Error saving core {core_id} with pyometiff: {e}")

def main():
    """Main execution function."""  
    args = parse_args()

    print("--- Starting Dearraying Pipeline (with pyometiff) ---")  
    if not os.path.exists(args.slide_image_path):
        sys.exit(f"Error: slide_image_path {args.slide_image_path} does not exist!")
    if not os.path.exists(args.dearray_coor_csv_path):
        sys.exit(f"Error: dearray_coor_csv_path {args.dearray_coor_csv_path} does not exist!")

    print(f"Loading whole slide image and metadata: {args.slide_image_path}...")

    whole_slide_image, slide_metadata = read_slide_image_and_metadata(args.slide_image_path)
    print(f"Loaded slide image with shape: {whole_slide_image.shape}")
    print(f"Memory usage: {whole_slide_image.nbytes / (1024**3):.2f} GB")

    print(f"Loading coordinates: {args.dearray_coor_csv_path}...")
    prefix, coordinates = read_dearray_coordinates(args.dearray_coor_csv_path)

    prefix_output_dir = os.path.join(args.output_dir, prefix)
    os.makedirs(prefix_output_dir, exist_ok=True)
    print(f"Output will be saved in: {prefix_output_dir}")

    core_list = dearray_cores_to_list(whole_slide_image, coordinates)

    print(f"Freeing {whole_slide_image.nbytes / (1024**3):.2f} GB of whole slide image memory...")
    del whole_slide_image

    n_workers = args.n_workers
    print(f"Using {n_workers} parallel workers to save {len(core_list)} cores...")

    Parallel(n_jobs=n_workers, verbose=10)(
        delayed(save_single_core_tiff)(
            core_id, core_image, prefix, prefix_output_dir, slide_metadata
        )
        for core_id, core_image in core_list
    )

    print(f"--- Processing complete! All cores for prefix '{prefix}' saved with metadata. ---")

if __name__ == "__main__":  
    main()
