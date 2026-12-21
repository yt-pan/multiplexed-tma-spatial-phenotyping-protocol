"""Write the paired nuclear and CD45 planes for the three-field Step 3 comparison."""
import argparse
from pathlib import Path

import numpy as np
import tifffile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    for field in ("22", "58", "93"):
        with np.load(Path(__file__).parent / f"results/fields/NS{field}.npz") as data:
            stack = np.stack([data["nuclear"], data["CD45"]])
        path = args.output / f"Lunaphore-Breast Cancer_NS-{field}.tif"
        tifffile.imwrite(path, stack, metadata={"axes": "CYX"})
        print(path, stack.shape)


if __name__ == "__main__":
    main()
