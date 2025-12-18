import os
from pathlib import Path
import tifffile
import numpy as np
import cv2


# =============================
# CONFIG
# =============================
IN_DIR = Path("data/raw/he_original")
OUT_DIR = Path("data/processed/he_downsampled")

# Create output folder if needed
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Choose downsampling factor (same as before)
DOWNSAMPLE_FACTOR = 6


def downsample_image(input_path, output_path):
    print(f"\n📂 Loading: {input_path}")
    img = tifffile.imread(input_path)
    print("   🔍 Original shape:", img.shape)

    # Downsample
    h, w = img.shape[:2]
    new_w = w // DOWNSAMPLE_FACTOR
    new_h = h // DOWNSAMPLE_FACTOR
    print(f"   ➡️  Downsampling to: {new_w} × {new_h}")

    img_small = cv2.resize(img, (new_w, new_h), interpolation=cv2.INTER_AREA)

    # Save
    tifffile.imwrite(output_path, img_small)
    print(f"   💾 Saved: {output_path}")


def main():
    # List all .tif files in input folder
    he_files = sorted([f for f in IN_DIR.iterdir() if f.suffix.lower() == ".tif"])

    print(f"Found {len(he_files)} H&E images to downsample.")

    # Process each file
    for he_path in he_files:
        out_path = OUT_DIR / he_path.name   # keep same filename
        downsample_image(he_path, out_path)

    print("\n🎉 DONE — All H&E images downsampled.")


if __name__ == "__main__":
    main()
