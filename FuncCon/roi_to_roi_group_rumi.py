# 9/7/26 RL: created
# 11/8/26 RL: averaging subsystem stuff added
# 11/15/26 RL: changed input path
# 11/25/26 RL: group subsystem heatmaps and participant summary
# 11/25/26 RL: entire makeover after adding subsystem stuff in the roi_to_roi_rumi.py
# 12/1/26 RL: made some changes bc removed HC body

# Average ROI-to-ROI Fisher z matrices across subjects
# and generate group-level connectivity outputs.

import glob
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# Define input and output folders
base_dir = Path("~/Desktop/mac_roi_results/roi_to_roi_rumi_11-15_V2").expanduser() #CHANGE PATH!!!!
group_dir = base_dir / "group"
group_dir.mkdir(exist_ok=True, parents=True)


# -------------------------------------------------------
# 1. Load participant Fisher z matrices
# -------------------------------------------------------

# Find all subject Fisher z matrices
files = sorted(glob.glob(
    str(base_dir / "sub-*" / "sub-*_roi_to_roi_fisher_z.csv")
))

print(f"Found {len(files)} subjects")

if not files:
    raise FileNotFoundError("No participant Fisher z matrices found.")

matrices = []
subject_ids = []
roi_names = None

for file in files:

    df = pd.read_csv(file, index_col=0)
    subject_id = Path(file).parent.name

    # Check that ROI names and ordering match
    if roi_names is None:
        roi_names = list(df.columns)

    if (list(df.index) != roi_names or
        list(df.columns) != roi_names):
        raise ValueError(f"ROI mismatch in {file}")

    if df.shape != (38, 38): #MAKE SURE ITS RIGHT
        raise ValueError(f"Expected 38x38 matrix in {file}")

    matrices.append(df.values)
    subject_ids.append(subject_id)

if len(subject_ids) != len(set(subject_ids)):
    raise ValueError("Duplicate subject IDs found.")


# -------------------------------------------------------
# 2. Group mean Fisher z matrix
# -------------------------------------------------------

group_mean = np.nanmean(
    np.stack(matrices),
    axis=0
)

group_mean_df = pd.DataFrame(
    group_mean,
    index=roi_names,
    columns=roi_names
)

group_mean_df.to_csv(
    group_dir / "group_mean_fisher_z.csv"
)

print("Saved group mean Fisher z matrix")


# -------------------------------------------------------
# 3. Function for plotting group heatmaps
# -------------------------------------------------------

def plot_heatmap(matrix, row_names, col_names,
                 title, filename, figsize=(12, 10),
                 show_values=True, boundaries=None):

    fig, ax = plt.subplots(figsize=figsize)

    im = ax.imshow(
        matrix,
        cmap="coolwarm",
        vmin=-1,
        vmax=1,
        aspect="auto"
    )

    # Add Fisher z values to cells
    if show_values:
        for i in range(len(row_names)):
            for j in range(len(col_names)):
                value = matrix[i, j]

                if not np.isnan(value):
                    ax.text(
                        j, i,
                        f"{value:.2f}",
                        ha="center",
                        va="center",
                        fontsize=8
                    )

    ax.set_xticks(range(len(col_names)))
    ax.set_xticklabels(col_names, rotation=90)

    ax.set_yticks(range(len(row_names)))
    ax.set_yticklabels(row_names)

    # Add separator lines for full matrix
    if boundaries is not None:
        for boundary in boundaries:
            ax.axhline(
                boundary - 0.5,
                color="black",
                linewidth=1.5
            )
            ax.axvline(
                boundary - 0.5,
                color="black",
                linewidth=1.5
            )

    plt.colorbar(im, ax=ax, label="Mean Fisher z")

    ax.set_title(title)

    plt.tight_layout()
    plt.savefig(group_dir / filename, dpi=300)
    plt.close()

    print(f"Saved {filename}")


# -------------------------------------------------------
# 4. Full group heatmap w all rois
# -------------------------------------------------------

plot_heatmap(
    matrix=group_mean,
    row_names=roi_names,
    col_names=roi_names,
    title=f"Group Mean ROI-to-ROI Connectivity (N={len(files)})",
    filename="group_mean_heatmap.png",
    figsize=(12, 10),
    show_values=False,
    boundaries=[4, 13, 22, 28] #MAKE SURE ITS CORRECT
)


# -------------------------------------------------------
# 5. Four group HC x network heatmaps
# -------------------------------------------------------

hip_rois = [
    name for name in roi_names
    if name.startswith(("LH_hip_", "RH_hip_"))
]

subsystems = {
    "DefaultA": [
        n for n in roi_names if "_DefaultA_" in n
    ],
    "DefaultB": [
        n for n in roi_names if "_DefaultB_" in n
    ],
    "DefaultC": [
        n for n in roi_names if "_DefaultC_" in n
    ],
    "Visual": [
        n for n in roi_names
        if "_VisCent_" in n or "_VisPeri_" in n
    ]
}

for subsystem, regions in subsystems.items():

    # Extract HC x subsystem values from group matrix
    subset = group_mean_df.loc[hip_rois, regions]

    # Generate rectangular heatmap
    plot_heatmap(
        matrix=subset.values,
        row_names=hip_rois,
        col_names=regions,
        title=f"Group Mean HC x {subsystem} Connectivity (N={len(files)})",
        filename=f"group_hip_to_{subsystem}_heatmap.png",
        figsize=(10, 5),
        show_values=True
    )


# -------------------------------------------------------
# 6. Load participant HC x subsystem average CSVs
# -------------------------------------------------------

tables = {}

expected_cols = [
    "DefaultA",
    "DefaultB",
    "DefaultC",
    "DMN_Overall",
    "Visual"
]

for subject_id in subject_ids:

    file = (
        base_dir / subject_id /
        f"{subject_id}_hip_to_subsystem_mean_fisher_z.csv"
    )

    if not file.exists():
        raise FileNotFoundError(f"Missing subsystem table: {file}")

    df = pd.read_csv(file, index_col=0)

    # Check that ROI names and columns match
    if (list(df.index) != hip_rois or
        list(df.columns) != expected_cols):
        raise ValueError(f"Subsystem table mismatch: {file}")

    tables[subject_id] = df


# -------------------------------------------------------
# 7. Group HC x subsystem mean Fisher z CSV (6 x 5)
# -------------------------------------------------------

group_subsystems = pd.DataFrame(
    np.nanmean(
        np.stack([table.values for table in tables.values()]),
        axis=0
    ),
    index=hip_rois,
    columns=expected_cols
)

group_subsystems.index.name = "Hippocampal_ROI"

group_subsystems.to_csv(
    group_dir / "group_hip_to_subsystem_mean_fisher_z.csv"
)

print("Saved group HC x subsystem mean CSV")


# -------------------------------------------------------
# 8. Participant-level connectivity summary
# -------------------------------------------------------

participant_rows = []

for subject_id, table in tables.items():

    row = {"Subject": subject_id}

    # Save connectivity for all six individual HC ROIs
    for hip_roi in hip_rois:
        for subsystem in expected_cols:

            row[f"{hip_roi}_{subsystem}"] = (
                table.loc[hip_roi, subsystem]
            )

    participant_rows.append(row)


participant_summary = pd.DataFrame(participant_rows)

participant_summary.to_csv(
    group_dir / "participant_connectivity_summary.csv",
    index=False
)

print("Saved participant connectivity summary")
print("Done!")
