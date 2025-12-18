import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import tifffile


# ============================================================
# CONFIG
# ============================================================
BASE_DIR = os.path.dirname(__file__)

CSV_DIR = os.path.join(BASE_DIR, "..", "data", "processed")
OUT_DIR = os.path.join(BASE_DIR, "..", "ion_images")

os.makedirs(OUT_DIR, exist_ok=True)

# CORRECT metabolite names from your CSV
METABOLITES = {
    "PE": "PE.16.0.22.6.5Z.7Z.10Z.13Z.16Z.19Z..OH.4.._1",
    "SG": "X3.O.Sulfogalactosylceramide..d18.1.24.1.15Z.._1"
}

# Binning resolution (same as PC1)
RESOLUTION = 5
PADDING = 20


# ============================================================
# FUNCTION TO MAKE A SINGLE ION IMAGE
# ============================================================
def generate_maldi_ion_image(df, sample_id, metabolite_col, resolution=5, pad=20):

    # Filter to this slice
    df_slice = df.loc[df["tissue_id"] == sample_id].copy()

    # Compute grid indices (same as PC1 function)
    x_idx = ((df_slice['x'] - df_slice['x'].min()) / resolution).astype(int)
    y_idx = ((df_slice['y'] - df_slice['y'].min()) / resolution).astype(int)

    vals = df_slice[metabolite_col].astype(float).values

    # Create empty grid
    img_h = y_idx.max() + 1
    img_w = x_idx.max() + 1
    image = np.zeros((img_h, img_w), dtype=np.float32)

    # Fill grid
    for xi, yi, v in zip(x_idx, y_idx, vals):
        image[yi, xi] = v

    # Normalize valid pixels only
    valid_mask = image != 0
    norm_img = np.ones_like(image, dtype=np.uint8) * 255  # white background

    if np.any(valid_mask):
        v = image[valid_mask]
        scaled = ((v - v.min()) / (v.max() - v.min() + 1e-6)) * 255
        norm_img[valid_mask] = scaled.astype(np.uint8)

    # Pad with white
    norm_img = np.pad(
        norm_img,
        pad_width=((pad, pad), (pad, pad)),
        mode="constant",
        constant_values=255
    )

    return norm_img


# ============================================================
# MAIN LOOP FOR ALL CSVs
# ============================================================
if __name__ == "__main__":
    print("\n🔍 Searching for MALDI CSVs in:", CSV_DIR)

    for csv_file in sorted(os.listdir(CSV_DIR)):
        if not csv_file.endswith(".csv"):
            continue

        csv_path = os.path.join(CSV_DIR, csv_file)
        prefix = csv_file.replace(".csv", "")

        print(f"\n📄 Processing CSV → {prefix}")

        # Load CSV
        try:
            df = pd.read_csv(csv_path, low_memory=False)
        except:
            print("❌ Could not read CSV:", csv_file)
            continue

        # Check required columns
        if not {"x", "y", "tissue_id"}.issubset(df.columns):
            print(f"❌ Missing columns in {csv_file}")
            continue

        # Ensure integer coords
        df = df.dropna(subset=["x", "y"])
        df["x"] = df["x"].astype(int)
        df["y"] = df["y"].astype(int)

        sample_id = prefix  # tissue_id matches CSV filename

        # --------------------------
        # Generate both metabolites
        # --------------------------
        for tag, colname in METABOLITES.items():

            if colname not in df.columns:
                print(f"⚠️ Column NOT found in {csv_file}: {colname}")
                continue

            print(f"   → Generating ion image for {tag} ({colname})")

            try:
                ion_img = generate_maldi_ion_image(
                    df=df,
                    sample_id=sample_id,
                    metabolite_col=colname,
                    resolution=RESOLUTION,
                    pad=PADDING
                )
            except Exception as e:
                print(f"❌ Error generating {tag} for {prefix}:", e)
                continue

            # Save TIFF
            out_path = os.path.join(OUT_DIR, f"ion_{tag}_{prefix}.tif")
            tifffile.imwrite(out_path, ion_img)
            print(f"      ✔ Saved: {out_path}")

    print("\n🎉 ALL ION IMAGES GENERATED SUCCESSFULLY!\n")
