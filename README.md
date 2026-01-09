# MALDI–H&E Alignment Pipeline

This repository contains a **complete, end-to-end pipeline** for preprocessing MALDI mass-spectrometry data and H&E histology images, generating MALDI masks/ion maps, and performing **non-linear registration (ANTs SyN)** between MALDI and H&E.

The goal is to produce:
- Aligned H&E → MALDI overlays
- Quantitative alignment evaluation
- Single-molecule (ion) overlays on warped H&E

This README is written so **a new collaborator can clone the repo and run everything without guessing paths or logic**.

---

## 1. Environment Setup

### 1.1 Create virtual environment
```bash
python3 -m venv venv
source venv/bin/activate
```

### 1.2 Create Virtal Environment and Install Dependencies
```bash
python3 -m venv venv
source/bin/activate(mac)
pip install -r requirements.txt
```
## 3. Step-by-Step Pipeline

---

### STEP 1 — Extract tissue-specific MALDI CSVs

📄 **Script:** `preprocessing/filter_maldi_csv.py`

**Purpose:**  
Splits a very large MALDI CSV into one CSV per tissue.

**What to edit in the file:**
```python
BIG_CSV = Path("data/raw/maldi/<BIG_MALDI_CSV>.csv")

TISSUES = [
    "118_sub_nedc_4",
    "123_sub_nedc_4",
    ...
]

OUT_DIR = Path("data/processed/")
```
**Run**
```python
python preprocessing/filter_maldi_csv.py
```

**Output**
```python
data/processed/<tissue_id>.csv
```

### STEP 2 — Downsample H&E images

📄 **Script:** `preprocessing/downsample_hne.py`

**Purpose:**  
Reduces resolution of large H&E images to make interactive cropping and registration feasible.

**What to edit in the file:**
```python
IN_DIR = Path("data/raw/he_original")
OUT_DIR = Path("data/processed/he_downsampled")
DOWNSAMPLE_FACTOR = 6
```
**Run**
```python
python preprocessing/downsample_hne.py
```

### STEP 3 — Crop region of interest (manual)

📄 **Script:** `preprocessing/crop_he.py`

**Purpose:**  
Manually draw a polygon around the tissue region and save a clean cropped H&E image.

**What to edit in the file:**
```python
INPUT_PATH = "data/processed/he_downsampled/<image>.tif"
OUTPUT_PATH = "data/processed/he/<tissue_id>.tif"
```
**Run**
```python
python preprocessing/crop_he.py
```

Press ENTER after finishing polygon selection.

### STEP 4 — Generate MALDI PC1 masks

📄 **Script:** `src/build_maldi_pc1_mask.py
src/build_all_masks.py`

**Purpose:**  
Creates PC1-based MALDI masks used as the fixed image during registration.

**What to check:**
- CSV files must be in data/processed/
- tissue_id must match CSV filename
**Run**
```python
python src/build_all_masks.py
```

**Output**
```python
data/processed/maldi_masks/<tissue_id>_mask.tif
```

### STEP 5 — H&E ↔ MALDI registration (main pipeline)

📄 **Script:** `src/ants_registration.py`

**Purpose:**  
Registers cropped H&E to MALDI masks using ANTs SyN, then:
- Saves warped grayscale H&E
- Saves warped color H&E
- Saves RGB overlay

**Expected Inputs:**
```python
data/processed/he/<tissue_id>.tif
data/processed/maldi_masks/<tissue_id>_mask.tif
```
**Run**
```python
python src/ants_registration.py
```

**Output**
```python
results/
├── warped_he_<tissue_id>.tif
├── warped_he_color_<tissue_id>.tif
├── overlay_<tissue_id>.tif
└── alignment_<tissue_id>.png

```

## 4. Post-processing & Analysis

### 4.1 Evaluate alignment quality
📄 **Script:** `src/evaluate_alignment.py`

**Metrics:**  
Normalized Mutual Information (NMI)
Gradient correlation

**Run**
```python
python src/evaluate_alignment.py
```

**Output**
```python
results/alignment_quality.csv
```
### 4.2 Generate ion images (per metabolite)
📄 **Script:** `src/generate_ion_images.py`

**What to edit:**  
```python
METABOLITES = {
    "PE": "<column_name>",
    "SG": "<column_name>"
}
```

**Run**
```python
python src/generate_ion_images.py
```

**Output**
```python
data/ion_images/ion_<METABOLITE>_<tissue>.tif
```

### 4.3 Overlay a single ion on warped H&E
📄 **Script:** `src/overlay_single_ion.py`

**What to edit:**  
```python
CSV_PATH = "data/processed/<tissue>.csv"
WARPED_HE_PATH = "results/warped_he_color_<tissue>.tif"
TARGET_COLUMN = "<metabolite_column>"
```

**Run**
```python
python src/overlay_single_ion.py
```

**Output**
```python
overlay_single_molecule/*.png
```
### 4.4 Generate Maldi heatmaps
📄 **Script:** `src/heatmap.py`

**What it does:**
Generates per-metabolite spatial heatmaps for each CSV.

**What to edit:**  
```python
CSV_PATH = "data/processed/<tissue>.csv"
OUTPUT_DIR = "heatmaps/<tissue>"
```

**Run**
```python
python src/heatmap.py
```

**Output**
```python
heatmaps/<tissue>/<tissue>_<metabolite>.png
```

## 5.Notes for New Users
- File naming matters: 
tissue_id must match across:
CSV filename
H&E filename
MALDI mask filename
- Orientation fixes: 
Some tissues may require flips (np.fliplr / np.flipud). These are applied explicitly where needed.
