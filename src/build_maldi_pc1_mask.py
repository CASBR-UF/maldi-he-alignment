import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import tifffile  # only needed if saving TIFFs


def generate_maldi_pca_map(data, sample_id, log_trans=False, resolution=50, pad=20, output_path='maldi_expression_map.tif'):
    # Subset the data
    sample_df = data.loc[data['tissue_id'] == sample_id].copy()

    # Compute spatial indices
    x_idx = ((sample_df['x'] - sample_df['x'].min()) / resolution).astype(int)
    y_idx = ((sample_df['y'] - sample_df['y'].min()) / resolution).astype(int)

    # Compute average expression per pixel
    # feature_df = sample_df.iloc[:, 7:]
    # Find metabolite columns dynamically (everything after 'tissue_id')
    start = list(sample_df.columns).index("tissue_id") + 1
    feature_df = sample_df.iloc[:, start:]

    X = feature_df.values

    ## log trans
    if log_trans:
        X = np.log1p(X)

    ## Scale
    X_scaled = StandardScaler().fit_transform(X)

    # PCA: get PC1 scores
    pca = PCA(n_components=1)
    pc1 = pca.fit_transform(X_scaled)[:, 0]

    # Define image size
    img_height = y_idx.max() + 1
    img_width = x_idx.max() + 1
    image = np.zeros((img_height, img_width), dtype=np.float32)

    # Fill expression values
    for xi, yi, val in zip(x_idx, y_idx, pc1):
        image[yi, xi] = val

    # Normalize only valid pixels
    valid_mask = image != 0
    norm_image = np.ones_like(image, dtype=np.uint8) * 255  # default white

    if np.any(valid_mask):
        vals = image[valid_mask]
        min_val, max_val = vals.min(), vals.max()
        norm_vals = ((vals - min_val) / (max_val - min_val + 1e-6)) * 255
        norm_image[valid_mask] = norm_vals.astype(np.uint8)

    # Padding (white)
    norm_image = np.pad(
        norm_image, 
        pad_width=((pad, pad), (pad, pad)),
        mode="constant",
        constant_values=255
    )

    # Display (exact same as notebook)
    plt.imshow(norm_image, cmap='gray')
    plt.axis('off')

    # If you want TIFF save, uncomment:
    # tifffile.imwrite(output_path, norm_image, imagej=True)
    # print("Saved:", output_path, "| Shape:", norm_image.shape)

    return norm_image


if __name__ == "__main__":
    # Example usage (just like notebook)
    df = pd.read_csv("data/processed/maldi_118_sub_nedc_2.csv", index_col=0)
    generate_maldi_pca_map(df, "118_sub_nedc_2", log_trans=False, resolution=5, pad=20)
    plt.show()
