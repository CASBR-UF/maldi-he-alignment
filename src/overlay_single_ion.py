import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import tifffile
from skimage.transform import resize
from pathlib import Path

# ---------------------------
# CONFIG
# ---------------------------
CSV_PATH = "data/processed/118_sub_nedc_4.csv"
WARPED_HE_PATH = "results/warped_he_color_118_sub_nedc_4.tif"
OUT_PATH = "overlay_single_molecule/overlay_118sub_4_PE_16_0_22_6.png"

Path(OUT_PATH).parent.mkdir(parents=True, exist_ok=True)

TARGET_COLUMN = "PE.16.0.22.6.5Z.7Z.10Z.13Z.16Z.19Z..OH.4.._1"

RESOLUTION = 5
PAD = 20
CMAP = "viridis"
ALPHA = 0.6

# ---------------------------
# Load MALDI CSV
# ---------------------------
df = pd.read_csv(CSV_PATH, low_memory=False)
df = df[df["tissue_id"] == "118_sub_nedc_4"].copy()

if TARGET_COLUMN not in df.columns:
    raise ValueError(f"{TARGET_COLUMN} not found in CSV")

values = df[TARGET_COLUMN].astype(float).values
print(f"Using ion channel: {TARGET_COLUMN}")

# ---------------------------
# Build ion image
# ---------------------------
x_idx = ((df["x"] - df["x"].min()) / RESOLUTION).astype(int)
y_idx = ((df["y"] - df["y"].min()) / RESOLUTION).astype(int)

h = y_idx.max() + 1
w = x_idx.max() + 1
img = np.zeros((h, w), dtype=float)

for xi, yi, v in zip(x_idx, y_idx, values):
    img[yi, xi] = v

# Normalize (tissue only)
mask = img > 0
img_norm = np.zeros_like(img)
img_norm[mask] = (img[mask] - img[mask].min()) / (np.ptp(img[mask]) + 1e-6)

# Pad
img_norm = np.pad(
    img_norm,
    ((PAD, PAD), (PAD, PAD)),
    mode="constant",
    constant_values=0
)

# ---------------------------
# Load warped H&E (COLOR)
# ---------------------------
he_rgb = tifffile.imread(WARPED_HE_PATH) / 255.0

# ---------------------------
# Resize ion map to H&E shape
# ---------------------------
img_norm = resize(
    img_norm,
    he_rgb.shape[:2],
    order=1,
    preserve_range=True,
    anti_aliasing=True
)
img_norm = np.clip(img_norm, 0, 1)
img_norm = np.fliplr(img_norm)


# ---------------------------
# Overlay (COLOR H&E)
# ---------------------------
cmap = plt.colormaps.get_cmap(CMAP)
ion_rgb = cmap(img_norm)[..., :3]

overlay = he_rgb.copy()
overlay[img_norm > 0] = (
    (1 - ALPHA) * he_rgb[img_norm > 0] +
    ALPHA * ion_rgb[img_norm > 0]
)

# ---------------------------
# Save
# ---------------------------
plt.figure(figsize=(6, 6))
plt.imshow(overlay)
plt.axis("off")
plt.tight_layout()
plt.savefig(OUT_PATH, dpi=300, bbox_inches="tight")
plt.close()

print("Saved overlay:", OUT_PATH)


# import numpy as np
# import pandas as pd
# import matplotlib.pyplot as plt
# import tifffile
# from pathlib import Path

# # ---------------------------
# # CONFIG
# # ---------------------------
# CSV_PATH = "data/processed/118_sub_nedc_4.csv"
# WARPED_HE_PATH = "results_new/warped_he_color_118_sub_nedc_4.tif"
# OUT_PATH = "results_latest/overlay_118sub_4_PE_16_0_22_6.png"

# Path(OUT_PATH).parent.mkdir(parents=True, exist_ok=True)

# TARGET_COLUMN = "PE.16.0.22.6.5Z.7Z.10Z.13Z.16Z.19Z..OH.4.._1"
# TISSUE_ID = "118_sub_nedc_4"

# RESOLUTION = 5      # MALDI pixel size (µm)
# ALPHA = 0.7
# CMAP = "viridis"
# POINT_SIZE = 8     # controls MALDI pixel size

# # ---------------------------
# # Load warped H&E
# # ---------------------------
# he_rgb = tifffile.imread(WARPED_HE_PATH).astype(np.float32) / 255.0
# h, w, _ = he_rgb.shape

# # ---------------------------
# # Load MALDI CSV
# # ---------------------------
# df = pd.read_csv(CSV_PATH, low_memory=False)
# df = df[df["tissue_id"] == TISSUE_ID].copy()

# if TARGET_COLUMN not in df.columns:
#     raise ValueError(f"{TARGET_COLUMN} not found in CSV")

# # ---------------------------
# # Extract MALDI coordinates
# # ---------------------------
# # Convert physical coords → pixel coords in warped H&E space
# x = ((df["x"] - df["x"].min()) / RESOLUTION).values
# y = ((df["y"] - df["y"].min()) / RESOLUTION).values

# ion = df[TARGET_COLUMN].astype(float).values

# # Keep only valid signal
# mask = ion > 0
# x = x[mask]
# y = y[mask]
# # x = w - x
# ion = ion[mask]
# x = w - x

# # Normalize ion intensities
# ion = (ion - ion.min()) / (ion.ptp() + 1e-6)

# # ---------------------------
# # Plot overlay (CORRECT WAY)
# # ---------------------------
# plt.figure(figsize=(6, 6))
# plt.imshow(he_rgb)
# plt.scatter(
#     x,
#     y,
#     c=ion,
#     cmap=CMAP,
#     s=POINT_SIZE,
#     alpha=ALPHA,
#     edgecolors="none"
# )

# plt.axis("off")
# plt.tight_layout()
# plt.savefig(OUT_PATH, dpi=300, bbox_inches="tight")
# plt.close()

# print("✅ Saved correctly aligned overlay:")
# print(OUT_PATH)
