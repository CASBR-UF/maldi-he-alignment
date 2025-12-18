import pandas as pd
from pathlib import Path
from typing import List, Union

# ==========================================================
# CONFIGURATION
# ==========================================================
BIG_CSV = Path("data/raw/maldi/20251201_cochlea_nedc_sub_v_spray_5um_cvk_list_ticnorm.csv")

# OPTION A: Single tissue as a string
# TISSUES = "118_sub_nedc_2"

# OPTION B: Multiple tissues as a list
TISSUES = [
    "124_spray_nedc_3",
    "118_spray_nedc_1",
    "124_sub_nedc_4",
    "123_sub_nedc_4",
    "118_sub_nedc_4",
]

OUT_DIR = Path("data/processed/")
CHUNK = 300_000


# ==========================================================
# HELPER
# ==========================================================
def normalize_tissue_list(tissues: Union[str, List[str]]) -> List[str]:
    """
    Ensure we always work with a list of tissue IDs.
    Accepts string (single tissue) or list of strings (multiple tissues).
    """
    if isinstance(tissues, str):
        return [tissues]
    return tissues


# ==========================================================
# MAIN EXTRACTION FUNCTION
# ==========================================================
def extract_tissues(big_csv: Path, tissues: List[str], out_dir: Path, chunk_size: int = 100_000):
    out_dir.mkdir(parents=True, exist_ok=True)

    # Track headers and row counts
    first_write = {t: True for t in tissues}
    counts = {t: 0 for t in tissues}

    print(f"\n📌 Extracting tissues: {tissues}")
    print(f"📁 Output directory: {out_dir}")
    print("--------------------------------------------------")

    for chunk in pd.read_csv(big_csv, chunksize=chunk_size):
        # Filter for *any* tissue we're interested in
        filtered = chunk[chunk["tissue_id"].isin(tissues)]
        if filtered.empty:
            continue

        # Save each tissue separately
        for t in tissues:
            sub = filtered[filtered["tissue_id"] == t]
            if sub.empty:
                continue

            out_path = out_dir / f"{t}.csv"

            sub.to_csv(
                out_path,
                mode="w" if first_write[t] else "a",
                header=first_write[t],
                index=False
            )

            first_write[t] = False
            counts[t] += len(sub)

    # PRINT SUMMARY
    print("\n✨ Extraction completed.")
    for t in tissues:
        print(f"  • {t}: {counts[t]} rows → {out_dir}/{t}.csv")
    print("--------------------------------------------------\n")


# ==========================================================
# RUN SCRIPT
# ==========================================================
if __name__ == "__main__":
    tissue_list = normalize_tissue_list(TISSUES)
    extract_tissues(BIG_CSV, tissue_list, OUT_DIR, chunk_size=CHUNK)
