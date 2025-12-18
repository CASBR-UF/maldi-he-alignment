import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import tifffile

# =====================================================
# CONFIG
# =====================================================
CSV_PATH = "data/processed/124_sub_nedc_4.csv"
OUTPUT_DIR = "heatmaps/124_sub_nedc_4"
RESOLUTION = 5     # same as your PCA code
PADDING = 20       # same as PCA code
CMAP = "viridis"       # color map (jet, viridis, hot, plasma, etc.)

os.makedirs(OUTPUT_DIR, exist_ok=True)


# =====================================================
# HELPER — Generate heatmap for ONE metabolite column
# =====================================================
def generate_heatmap(df, sample_id, metabolite_col, cmap="jet", resolution=5, pad=20):

    df_slice = df.loc[df["tissue_id"] == sample_id].copy()

    # Downsample coordinates
    x_idx = ((df_slice["x"] - df_slice["x"].min()) / resolution).astype(int)
    y_idx = ((df_slice["y"] - df_slice["y"].min()) / resolution).astype(int)
    values = df_slice[metabolite_col].astype(float).values

    # Build empty grayscale image
    img_h = int(y_idx.max()) + 1
    img_w = int(x_idx.max()) + 1
    img = np.zeros((img_h, img_w), dtype=float)

    # Fill with metabolite intensities
    for xi, yi, v in zip(x_idx, y_idx, values):
        img[yi, xi] = v

    # Normalize tissue values only
    valid = img != 0
    img_norm = np.zeros_like(img, dtype=float)

    if np.any(valid):
        v = img[valid]
        img_norm[valid] = (img[valid] - v.min()) / (v.max() - v.min() + 1e-6)

    # Padding
    img_norm = np.pad(
        img_norm,
        pad_width=((pad, pad), (pad, pad)),
        mode="constant",
        constant_values=0  # still zero = background
    )

    # --- Convert to RGBA heatmap ---
    cmap_fn = plt.colormaps.get_cmap(cmap)
    rgba = cmap_fn(img_norm)                # (H, W, 4)

    # --- Make ALL zero pixels white ---
    zero_mask = img_norm == 0
    rgba[zero_mask, 0:3] = 1.0              # RGB → white
    rgba[zero_mask, 3] = 1.0                # alpha → fully opaque

    # --- Orientation fixes ---
    # rgba = np.rot90(rgba, 2)
    rgba = np.flipud(rgba)

    return rgba




# =====================================================
# MAIN SCRIPT — ONE CSV
# =====================================================
df = pd.read_csv(CSV_PATH, low_memory=False)

# Extract CSV name → tissue_id
sample_id = os.path.basename(CSV_PATH).replace(".csv", "")

# Identify metabolite columns (everything AFTER 'tissue_id')
start_idx = list(df.columns).index("tissue_id") + 1
metabolite_cols = df.columns[start_idx:]

print(f"\n🔍 Found {len(metabolite_cols)} metabolite columns in {sample_id}")

# Generate heatmap for each metabolite column
for col in metabolite_cols:
    print(f"   → Generating heatmap for: {col}")

    try:
        heatmap = generate_heatmap(
            df=df,
            sample_id=sample_id,
            metabolite_col=col,
            cmap=CMAP,
            resolution=RESOLUTION,
            pad=PADDING
        )

        out_path = os.path.join(OUTPUT_DIR, f"{sample_id}_{col}.png")
        plt.imsave(out_path, heatmap)
        print(f"      ✔ Saved: {out_path}")

    except Exception as e:
        print(f"      ❌ Error on {col}: {e}")

print("\n🎉 ALL HEATMAPS GENERATED FOR THIS CSV!\n")