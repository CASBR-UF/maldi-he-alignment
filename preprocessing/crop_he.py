import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import PolygonSelector
from PIL import Image
from skimage.draw import polygon
import os

# -----------------------------
# CONFIG
# -----------------------------
INPUT_PATH = "data/processed/he_downsampled/Image_V2-124_E-1_sub_NEDC - 40x_BF_01.vsi_raw.ome.tif"
OUTPUT_PATH = "data/processed/he/124_sub_nedc_4.tif"

# -----------------------------
# Load image
# -----------------------------
img = np.array(Image.open(INPUT_PATH))
coords = []

fig, ax = plt.subplots(figsize=(10, 10))
ax.imshow(img)
ax.set_title("Draw polygon around region.\nClick to add points, press ENTER to finish.")
plt.axis("off")

# -----------------------------
# Polygon drawing capture
# -----------------------------
def onselect(verts):
    global coords
    coords = verts

selector = PolygonSelector(ax, onselect)

def on_key(event):
    if event.key == "enter":
        plt.close()

fig.canvas.mpl_connect('key_press_event', on_key)
plt.show()

# -----------------------------
# Process crop
# -----------------------------
if len(coords) == 0:
    print("⚠️ No polygon drawn — exiting.")
    exit()

coords = np.array(coords)
rr, cc = polygon(coords[:, 1], coords[:, 0], img.shape[:2])

mask = np.zeros(img.shape[:2], dtype=bool)
mask[rr, cc] = True

# Tight bounding box ONLY around polygon
rows = np.any(mask, axis=1)
cols = np.any(mask, axis=0)
rmin, rmax = np.where(rows)[0][[0, -1]]
cmin, cmax = np.where(cols)[0][[0, -1]]

# Crop original image & mask
img_cropped = img[rmin:rmax+1, cmin:cmax+1]
mask_cropped = mask[rmin:rmax+1, cmin:cmax+1]

# Apply mask — keep only polygon pixels
if img.ndim == 2:
    out = np.where(mask_cropped, img_cropped, 255)  # white background
else:
    out = img_cropped.copy()
    for ch in range(out.shape[2]):
        out[..., ch] = np.where(mask_cropped, out[..., ch], 0)  # white background

# Save output
os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)
Image.fromarray(out).save(OUTPUT_PATH)

print(f"✅ Clean cropped region saved to {OUTPUT_PATH}")

# Show result
plt.figure(figsize=(8, 8))
plt.imshow(out)
plt.title("Clean Cropped Region (No Background)")
plt.axis("off")
plt.show()
