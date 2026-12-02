# 9/6/26 RL: created
# 9/9/26 RL: adjust low+high pass
#9/17/26 RL: add smoothing, add fisher z to each square in matrix, changed standardize= to get rid of error messages, changed the path where filt confounds are located
#10/4/26 RL: changed order of roi masks in roi_files so heatmap will be pretty
#11/8/26 RL: adding ROIs belonging to subsystem ABC and visual system, will also generate a csv containing mean connectivity for each subsystem
#11/11/26 RL: changing path for HC masks
#11/15/26 RL: making big matrix prettier, adding mean across subsystems col in hiptosubsystem csv, making 4 subsystem connectivity matrices, change output path, organize outputs into sub id folder
#12/1/26 RL: removed HC body

# ROI-to-ROI functional connectivity

import os
import sys
import glob
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from nilearn.maskers import NiftiLabelsMasker


class ROIConnectivity():

    def __init__(
        self,
        sub_id: int = 5159,
        bold_path: str = "../../R01-fmri/fmriprep_pepolar/",
        roi_path: str = "ROI_masks"
    ):

        self.ID = sub_id

        # define gw bold data file (entire study phase)
        self.func_filename = os.path.join(
            bold_path,
            f"sub-{self.ID}",
            "ses-3",
            "func",
            f"sub-{self.ID}_ses-3_task-StudyGW_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz"
        )

        # define filtered confounds file
        self.confound_filename = os.path.join(
            "results",
            "filt_confounds_rumi", #changed
            f"sub-{self.ID}_ses-3_task-StudyGW_desc-confounds_timeseries_filtered.tsv"
        )

        # define folder containing all the roi masks
        self.roi_path = Path(roi_path)

        # define output folder
        self.output_dir = Path.cwd() / "results" / "roi_to_roi_rumi" / f"sub-{self.ID}" #11/15 RL
        self.output_dir.mkdir(exist_ok=True, parents=True)

        print(f"Subject: {self.ID}")
        print(f"ROI folder: {self.roi_path}")
        print(f"Output will be saved to: {self.output_dir}")


    def get_roi_files(self):
        """
        Finds all .nii.gz ROI masks in the ROI folder
        and arranges them so that roi_files is in a specified order (10/4/26 RL).
        """
        roi_order = [
            #HC
            "LH_hip_ant",
            "RH_hip_ant",
            #"LH_hip_body",
            #"RH_hip_body",
            "LH_hip_tail",
            "RH_hip_tail",

            #DMN A
            "17Networks_LH_DefaultA_IPL_mask",
            "17Networks_RH_DefaultA_IPL_mask",
            "17Networks_LH_DefaultA_pCunPCC_mask",
            "17Networks_RH_DefaultA_pCunPCC_mask",
            "17Networks_LH_DefaultA_PFCd_mask",
            "17Networks_RH_DefaultA_PFCd_mask",
            "17Networks_LH_DefaultA_PFCm_mask",
            "17Networks_RH_DefaultA_PFCm_mask",
            "17Networks_RH_DefaultA_Temp_mask",

            #DMN B
            "17Networks_LH_DefaultB_IPL_mask",
            "17Networks_RH_DefaultB_AntTemp_mask",
            "17Networks_LH_DefaultB_PFCd_mask",
            "17Networks_RH_DefaultB_PFCd_mask",
            "17Networks_LH_DefaultB_PFCl_mask",
            "17Networks_LH_DefaultB_PFCv_mask",
            "17Networks_RH_DefaultB_PFCv_mask",
            "17Networks_LH_DefaultB_Temp_mask",
            "17Networks_RH_DefaultB_Temp_mask",

            #DMN C
            "17Networks_LH_DefaultC_IPL_mask",
            "17Networks_RH_DefaultC_IPL_mask",
            "17Networks_LH_DefaultC_PHC_mask",
            "17Networks_RH_DefaultC_PHC_mask",
            "17Networks_LH_DefaultC_Rsp_mask",
            "17Networks_RH_DefaultC_Rsp_mask",

            #Visual (central)
            "17Networks_LH_VisCent_ExStr_mask",
            "17Networks_RH_VisCent_ExStr_mask",
            "17Networks_LH_VisCent_Striate_mask",
            "17Networks_RH_VisCent_Striate_mask",

            #Visual (peripheral)
            "17Networks_LH_VisPeri_ExStrInf_mask",
            "17Networks_RH_VisPeri_ExStrInf_mask",
            "17Networks_LH_VisPeri_ExStrSup_mask",
            "17Networks_RH_VisPeri_ExStrSup_mask",
            "17Networks_LH_VisPeri_StriCal_mask",
            "17Networks_RH_VisPeri_StriCal_mask"
        ]

        #RL 11/11: for the hippocampal masks, look in another directory (DMN_HCP_ROI-ROI_masks)
        roi_files = []

        for roi in roi_order:
            if roi.startswith(("LH_hip_", "RH_hip_")):
                roi_file = Path("DMN_HCP_ROI-ROI_masks") / f"{roi}.nii.gz"
            else:
                roi_file = self.roi_path / f"{roi}.nii.gz"

            roi_files.append(str(roi_file))

        # make sure all expected masks actually exist
        for roi_file in roi_files:
            if not os.path.exists(roi_file):
                raise FileNotFoundError(
                    f"ROI mask not found: {roi_file}"
                )

        print(f"Found {len(roi_files)} ROI masks.")

        return roi_files


    def make_roi_masker(self, roi_file):
        """
        Makes a masker for one ROI.

        Because the ROI mask is treated as one label,
        fit_transform() returns one average time series
        across all voxels in that ROI.
        """

        roi_masker = NiftiLabelsMasker(
            labels_img=roi_file,
            smoothing_fwhm=4,
            detrend=True,
            standardize="zscore_sample", #9/17 RL: changed
            standardize_confounds=True,
            low_pass=0.09,
            high_pass=0.008,
            t_r=2,
        )

        return roi_masker


    def extract_roi_timeseries(self):
        """
        Loops through every ROI mask and extracts one mean
        BOLD time series for each ROI.

        Returns:
            roi_names: list of ROI names
            roi_timeseries: array of shape (n_TRs, n_ROIs)

        combines get_subco_seed() and fit_seed() functions from RP script
        """

        roi_files = self.get_roi_files()

        roi_names = []
        timeseries_list = []

        for roi_file in roi_files:

            # get roi name from mask file name:
            # ex: 17Networks_LH_DefaultA_IPL_mask.nii.gz --> LH_DefaultA_IPL
            roi_name = (
                Path(roi_file).name
                .removeprefix("17Networks_")
                .removesuffix(".nii.gz")
                .removesuffix("_mask")
            )

            print(f"Extracting ROI: {roi_name}")

            roi_masker = self.make_roi_masker(roi_file) #make masker

            roi_ts = roi_masker.fit_transform( #find ROI, extract time series, average across all vox in ROI, regress out confounds, etc.
                self.func_filename,
                confounds=[self.confound_filename]
            )

            if roi_ts.shape[1] != 1: #CHECK THAT IT'S ONLY 1 COLUMN (1 TIME SERIES)
                raise ValueError(
                    f"{roi_name} returned {roi_ts.shape[1]} time series instead of 1."
                )

            # NiftiLabelsMasker should return n_TRs x 1, so index first col
            roi_ts = roi_ts[:, 0]

            roi_names.append(roi_name)
            timeseries_list.append(roi_ts)

        # Each list element is one ROI.
        # Stack so columns = ROIs and rows = TRs.
        roi_timeseries = np.column_stack(timeseries_list)

        #check 11/15 RL
        if not np.isfinite(roi_timeseries).all():
            raise ValueError("ROI time series contain NaN or infinite values.")
        if np.any(np.std(roi_timeseries, axis=0) == 0):
            raise ValueError("One or more ROI time series have zero variance.")

        print(
            f"ROI time-series matrix shape: "
            f"{roi_timeseries.shape}"
        )

        return roi_names, roi_timeseries


    def calculate_connectivity(self, roi_timeseries):
        """
        Calculates ROI-to-ROI Pearson correlation matrix
        and Fisher z transformed matrix.

        conceptually does get_seed_voxel_correlations() and get_ROI_to_ROI_fisher_z() from RP script
        """

        # Rows = TRs, Columns = ROIs
        # np.corrcoef(..., rowvar=False) correlates columns
        r_matrix = np.corrcoef(
            roi_timeseries,
            rowvar=False
        )

        # Avoid arctanh(1) = infinity on the diagonal.
        # Clip only for numerical stability.
        r_for_z = np.clip(
            r_matrix,
            -0.999999,
            0.999999
        )

        z_matrix = np.arctanh(r_for_z) #convert r to z

        # Self-correlation is not meaningful for ROI-to-ROI FC.
        np.fill_diagonal(z_matrix, np.nan)

        return r_matrix, z_matrix


    def save_connectivity_matrices(
        self,
        roi_names,
        r_matrix,
        z_matrix
    ):
        """
        Saves Pearson r and Fisher z matrices as CSV files.
        """

        r_df = pd.DataFrame(
            r_matrix,
            index=roi_names,
            columns=roi_names
        )

        z_df = pd.DataFrame(
            z_matrix,
            index=roi_names,
            columns=roi_names
        )

        r_outfile = (
            self.output_dir /
            f"sub-{self.ID}_roi_to_roi_r.csv"
        )

        z_outfile = (
            self.output_dir /
            f"sub-{self.ID}_roi_to_roi_fisher_z.csv"
        )

        r_df.to_csv(r_outfile)
        z_df.to_csv(z_outfile)

        print(f"Saved Pearson r matrix: {r_outfile}")
        print(f"Saved Fisher z matrix: {z_outfile}")


    def save_subsystem_averages(self, roi_names, z_matrix): #11/8 RL

        z_df = pd.DataFrame(
            z_matrix,
            index=roi_names,
            columns=roi_names
        )

        hip_rois = [
            name for name in roi_names
            if name.startswith(("LH_hip_", "RH_hip_"))
        ]

        subsystems = {
            "DefaultA": [
                name for name in roi_names
                if "_DefaultA_" in name
            ],
            "DefaultB": [
                name for name in roi_names
                if "_DefaultB_" in name
            ],
            "DefaultC": [
                name for name in roi_names
                if "_DefaultC_" in name
            ],
            "Visual": [
                name for name in roi_names
                if "_VisCent_" in name or "_VisPeri_" in name
            ]
        }

        averages = pd.DataFrame(index=hip_rois)

        for subsystem, regions in subsystems.items():
            averages[subsystem] = (
                z_df.loc[hip_rois, regions].mean(axis=1)
            )


        # Mean connectivity across all DMN regions (A, B, C) calculated by taking all 24 individual DMN ROIs. 11/15 RL
        all_dmn_rois = (
            subsystems["DefaultA"]
            + subsystems["DefaultB"]
            + subsystems["DefaultC"]
        )
        averages.insert(
            3,
            "DMN_Overall",
            z_df.loc[hip_rois, all_dmn_rois].mean(axis=1)
        )


        averages.index.name = "Hippocampal_ROI"

        output_file = (
            self.output_dir /
            f"sub-{self.ID}_hip_to_subsystem_mean_fisher_z.csv"
        )

        averages.to_csv(output_file)

        print(f"Saved subsystem averages: {output_file}")


    def plot_connectivity(self, z_matrix, roi_names):
        """
        Creates and saves a heatmap of the Fisher-z
        ROI-to-ROI connectivity matrix.

        Uses the same color scale for all subjects.
        """

        fig, ax = plt.subplots(figsize=(12, 10))

        im = ax.imshow(
            z_matrix,
            cmap="coolwarm",
            vmin=-1, #adjusting the scale!!! maybe change...?
            vmax=1
        )
 
        # # add Fisher z value to each cell (commented out 11/15 RL)
        # for i in range(len(roi_names)):
        #     for j in range(len(roi_names)):
        #         if not np.isnan(z_matrix[i, j]):
        #             ax.text(
        #                 j, i,
        #                 f"{z_matrix[i, j]:.2f}",
        #                 ha="center",
        #                 va="center",
        #                 fontsize=7
        #             )

        ax.set_xticks(range(len(roi_names)))
        ax.set_xticklabels(roi_names, rotation=90)

        ax.set_yticks(range(len(roi_names)))
        ax.set_yticklabels(roi_names)


        # Add separator lines between ROI groups 11/15 RL
        boundaries = [4, 13, 22, 28] #MAKE SURE ITS RIGHT
        for boundary in boundaries:
            ax.axhline(boundary - 0.5, color="black", linewidth=1.5)
            ax.axvline(boundary - 0.5, color="black", linewidth=1.5)


        plt.colorbar(
            im,
            ax=ax,
            label="Fisher z"
        )

        ax.set_title(
            f"Subject {self.ID} ROI-to-ROI Connectivity"
        )

        plt.tight_layout()

        output_file = (
            self.output_dir /
            f"sub-{self.ID}_roi_to_roi_heatmap.png"
        )

        plt.savefig(output_file, dpi=300)
        plt.close()

        print(f"Saved heatmap: {output_file}")



    def plot_subsystem_connectivity(self, z_matrix, roi_names): #11/15 RL
        """
        Creates four rectangular heatmaps: HC x DefaultA, DefaultB, DefaultC, and Visual.
        easier to see and doesn't show samexsame relations
        """

        # Convert Fisher z matrix to DataFrame
        z_df = pd.DataFrame(
            z_matrix,
            index=roi_names,
            columns=roi_names
        )

        # Identify hippocampal ROIs
        hip_rois = [
            name for name in roi_names
            if name.startswith(("LH_hip_", "RH_hip_"))
        ]

        # Identify ROIs belonging to each subsystem
        subsystems = {
            "DefaultA": [
                name for name in roi_names
                if "_DefaultA_" in name
            ],
            "DefaultB": [
                name for name in roi_names
                if "_DefaultB_" in name
            ],
            "DefaultC": [
                name for name in roi_names
                if "_DefaultC_" in name
            ],
            "Visual": [
                name for name in roi_names
                if "_VisCent_" in name or "_VisPeri_" in name
            ]
        }

        # Create one heatmap for each subsystem
        for subsystem, regions in subsystems.items():

            # Select HC rows and subsystem columns
            subset = z_df.loc[hip_rois, regions]

            fig, ax = plt.subplots(figsize=(10, 5))

            im = ax.imshow(
                subset.values,
                cmap="coolwarm",
                vmin=-1,
                vmax=1,
                aspect="auto"
            )

            # Add Fisher z values to cells
            for i in range(len(hip_rois)):
                for j in range(len(regions)):
                    value = subset.iloc[i, j]

                    if not np.isnan(value):
                        ax.text(
                            j, i,
                            f"{value:.2f}",
                            ha="center",
                            va="center",
                            fontsize=9
                        )

            # Axis labels
            ax.set_xticks(range(len(regions)))
            ax.set_xticklabels(regions, rotation=90)

            ax.set_yticks(range(len(hip_rois)))
            ax.set_yticklabels(hip_rois)

            # Colorbar
            plt.colorbar(
                im,
                ax=ax,
                label="Fisher z"
            )

            ax.set_title(
                f"Subject {self.ID}: HC x {subsystem} Connectivity"
            )

            plt.tight_layout()

            # Save heatmap
            output_file = (
                self.output_dir /
                f"sub-{self.ID}_hip_to_{subsystem}_heatmap.png"
            )

            plt.savefig(output_file, dpi=300)
            plt.close()

            print(f"Saved {subsystem} heatmap: {output_file}")



    def run_roi_to_roi(self):
        """
        Main ROI-to-ROI workflow.
        """

        roi_names, roi_timeseries = (
            self.extract_roi_timeseries()
        )

        r_matrix, z_matrix = (
            self.calculate_connectivity(
                roi_timeseries
            )
        )

        self.save_connectivity_matrices(
            roi_names,
            r_matrix,
            z_matrix
        )

        self.save_subsystem_averages( #11/8 RL
            roi_names,
            z_matrix
        )

        self.plot_connectivity(
            z_matrix,
            roi_names
        )

        # Generate four HC x subsystem heatmaps 11/15 RL
        self.plot_subsystem_connectivity(
            z_matrix,
            roi_names
        )


if __name__ == "__main__":

    sub_id = sys.argv[1]

    FC = ROIConnectivity(
        sub_id=int(sub_id),
        roi_path="yeo17_masks/DMN_vis_masks" #change to where masks are
    )

    FC.run_roi_to_roi()

    print("All done!")
