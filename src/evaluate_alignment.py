import os
import numpy as np
import cv2
from tifffile import imread
from scipy.signal import correlate2d
import pandas as pd

# ------------------------------------------------------
# Paths
# ------------------------------------------------------
BASE_DIR = os.path.dirname(__file__)

result_dir = os.path.join(BASE_DIR, "..", "results")
maldi_dir  = os.path.join(BASE_DIR, "..", "data", "processed", "maldi_masks")


# ------------------------------------------------------
# Helper: Normalized Mutual Information (NMI)
# ------------------------------------------------------
def compute_NMI(img1, img2, bins=64):
    # Joint histogram
    hgram, _, _ = np.histogram2d(img1.ravel(), img2.ravel(), bins=bins)
    p_xy = hgram / np.sum(hgram)

    # Marginals
    p_x = np.sum(p_xy, axis=1)
    p_y = np.sum(p_xy, axis=0)

    # Entropies
    H_x = -np.sum(p_x * np.log2(p_x + 1e-12))
    H_y = -np.sum(p_y * np.log2(p_y + 1e-12))
    H_xy = -np.sum(p_xy * np.log2(p_xy + 1e-12))

    NMI = (H_x + H_y) / H_xy
    return NMI

# ------------------------------------------------------
# Helper: Gradient correlation (structure alignment)
# ------------------------------------------------------
def compute_gradient_correlation(img1, img2):
    # Ensure float32 for OpenCV Sobel
    img1 = img1.astype(np.float32)
    img2 = img2.astype(np.float32)

    # Compute gradients
    gx1 = cv2.Sobel(img1, cv2.CV_32F, 1, 0, ksize=3)
    gy1 = cv2.Sobel(img1, cv2.CV_32F, 0, 1, ksize=3)
    grad1 = np.sqrt(gx1**2 + gy1**2)

    gx2 = cv2.Sobel(img2, cv2.CV_32F, 1, 0, ksize=3)
    gy2 = cv2.Sobel(img2, cv2.CV_32F, 0, 1, ksize=3)
    grad2 = np.sqrt(gx2**2 + gy2**2)

    # Normalize
    g1 = (grad1 - grad1.min()) / (grad1.max() - grad1.min() + 1e-12)
    g2 = (grad2 - grad2.min()) / (grad2.max() - grad2.min() + 1e-12)

    # Correlation
    corr = np.corrcoef(g1.ravel(), g2.ravel())[0, 1]
    return corr



# ------------------------------------------------------
# Evaluate each warped image
# ------------------------------------------------------
scores = []

for fname in sorted(os.listdir(result_dir)):
    if not fname.startswith("warped_he_") or fname.startswith("warped_he_color_") or not fname.endswith(".tif"):
        continue


    prefix = fname.replace("warped_he_", "").replace(".tif", "")
    print(f"Evaluating {fname}...")

    # Load warped H&E
    warped = imread(os.path.join(result_dir, fname)).astype(float)
    warped = warped / 255.0

    # Load MALDI mask
    maldi_file = f"{prefix}_mask.tif"  # your naming pattern
    maldi_path = os.path.join(maldi_dir, maldi_file)

    if not os.path.exists(maldi_path):
        print(f"⚠️ Missing MALDI mask for {prefix}")
        continue

    maldi = imread(maldi_path).astype(float)
    maldi = maldi / 255.0


    # Resize MALDI if needed
    if maldi.shape != warped.shape:
        maldi = cv2.resize(maldi, (warped.shape[1], warped.shape[0]))

    # ---- Compute metrics ----
    nmi_score = compute_NMI(warped, maldi)
    grad_corr = compute_gradient_correlation(warped, maldi)

    scores.append((prefix, nmi_score, grad_corr))


# ------------------------------------------------------
# Print summary
# ------------------------------------------------------
print("\n==============================")
print("     Alignment Evaluation     ")
print("==============================")
print(f"{'Slice':25s} {'NMI':>8s} {'GradCorr':>12s}")
print("----------------------------------------------")

for prefix, nmi, gcorr in scores:
    print(f"{prefix:25s} {nmi:8.3f} {gcorr:12.3f}")


# -------------------------------
# Export results to CSV
# -------------------------------
csv_path = os.path.join(result_dir, "alignment_quality.csv")

df = pd.DataFrame(scores, columns=["slice", "NMI", "GradCorr"])
df.to_csv(csv_path, index=False)

print("\n📁 Saved CSV:", csv_path)

