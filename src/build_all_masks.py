import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from build_maldi_pc1_mask import generate_maldi_pca_map   # your exact function
import tifffile
import numpy as np



# Folder containing your CSVs
CSV_DIR = Path("data/processed/")
OUT_DIR = Path("data/processed/maldi_masks/")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main():
    # Get all CSV files in folder
    csv_files = sorted(CSV_DIR.glob("*.csv"))

    print("\n📌 Found CSV files:")
    for csv in csv_files:
        print("   -", csv.name)

    print("\n🚀 Generating MALDI masks...\n")

    for csv_path in csv_files:
        # Tissue ID = filename without extension
        tissue_id = csv_path.stem

        print(f"➡️  Processing: {tissue_id}")

        # Load CSV
        df = pd.read_csv(csv_path)

        # Generate mask (uses your exact logic)
        mask = generate_maldi_pca_map(
            data=df,
            sample_id=tissue_id,
            log_trans=False,
            resolution=5,
            pad=20,
        )
        if tissue_id == "118_sub_nedc_2":
            print("   🔄 Applying horizontal flip for 118_sub_nedc_2")
            mask = np.fliplr(mask)


        # Save TIFF
        out_path = OUT_DIR / f"{tissue_id}_mask.tif"
        tifffile.imwrite(out_path, mask.astype("uint8"))
        print(f"   ✔ Saved mask: {out_path}\n")


    print("🎉 All masks generated!")


if __name__ == "__main__":
    main()
