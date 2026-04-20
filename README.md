# Nonlinear KCCA in fMRI Activation Analysis

**Author:** Chendi Han  
**Date:** April 2026  
**Contact:** cdhan@asu.edu  
**Website:** https://hanchendi.github.io/  

---

## Overview

This repository provides MATLAB code for the paper:

**“Nonlinear KCCA in fMRI Activation Analysis: Self-Supervised Optimization and Robust Back-Reconstruction.”**

The implementation focuses on nonlinear Kernel Canonical Correlation Analysis (KCCA) for fMRI activation detection, including:
- Self-supervised optimization
- Two back-reconstruction algorithms
- Robust evaluation via voxel shuffling

---

## Key Variables

- **Y**: Preprocessed fMRI data (`T × 91 × 109 × 91`)  
- **YA**: fMRI data after steerable filters  
- **Y_ch**: Data after full voxel shuffling within clusters  
- **Y_ch_small**: Data after boundary-based voxel shuffling  
- **F_gather**: Steerable filters (`7 × 7 × 7 × 7`)  
- **mask_signal**: Binary mask in MNI space  
- **cur_kernel**: Kernel name (string)  
- **xres, yres, zres**: Spatial dimensions  
- **tdim**: Time series length  
- **Q**: Total number of voxels (`91 × 109 × 91`)  
- **Kx**: Linear kernel from `X_eff`  
- **X_eff**: Effective design signal  
- **parameters**: Optimization parameters  
- **wx, wy**: KCCA outputs  
- **beta**: Equivalent to α̃ in the paper  
- **r**: Correlation from KCCA  
- **sign_corr**: Sign of correlation  
- **Alpha**: Final activation map  
- **Alpha_ch, Alpha_ch_small**: Activation after shuffling  
- **c1T1**: Gray matter probability (>0.5 indicates gray matter)  
- **Activation**: Ground truth activation (binary)  
- **FPR, TPR**: ROC metrics  
- **AUC**: Area under ROC curve  
- **AUC01**: AUC with restricted FPR  
- **sub_name**: Subject identifier  
- **flag_final**: Save results if true  
- **Ky_linear**: Linear kernel on `YA`  
- **Ky_s**: Squared kernel on `YA`  

---

## Data Generation Functions

- **A1_generate_folder** — Create directories for saving outputs  
- **A2_Generate_kernel** — Generate smoothing kernels  
- **A3_Generate_data** — Generate `mask_signal`, `Y`, `YA`  
- **A4_Generate_Xeff** — Compute effective design signal  
- **A5_Generate_gray** — Generate imaging parameters (T1, c1T1)  
- **A6_Generate_kernel** — Compute kernels (`Ky_linear`, `Ky_s`) and normalization  

---

## Core Functions

### Back-Reconstruction

- **Compute_derivative**  
  Second back-reconstruction method:
  1. Compute kernel matrix  
  2. Run KCCA  
  3. Reconstruct activation (`Alpha`) via derivative mapping  

- **Compute_inverse**  
  First back-reconstruction method  

---

### Evaluation

- **Compute_ROC_ch** — Overlap between original and shuffled activation  
- **Compute_ROC_gr** — Gray matter overlap  
- **Compute_ROC_tr** — Ground truth ROC evaluation  
- **Compute_single_voxel** — GLM with Gaussian smoothing  

---

## Main Pipelines

- **Gather_derivative**  
  Main pipeline using the second back-reconstruction method  

- **Gather_inverse**  
  Same pipeline using the first method  

- **Gather_sv**  
  Baseline GLM with Gaussian smoothing  

---

## Loss Functions

- **Real_Loss_fun_derivative**  
  - No absolute value on activation  
  - Includes two shuffling strategies  
  - Combines AUC metrics into final loss  
  - Saves results if `flag_final = true`  

- **Real_Loss_fun_inverse**  
  Same as above with first reconstruction method  

- **Simulate_Loss_fun_derivative / Simulate_Loss_fun_inverse**  
  Same as above but uses absolute values  

---

## Voxel Shuffling

- Two types:
  - Full shuffling (global voxel reordering)  
  - Small shuffling (near decision boundaries)  

- Two modes:
  - Without `abs`: 2 clusters, 1 boundary  
  - With `abs`: 4 clusters, 2 boundaries  

---

## Notes

- The “Real” version does not use absolute values, while “Simulate” does  
- This differs slightly from the paper implementation  
- To fully match the paper:
  - Replace gray matter overlap with ground truth overlap in final evaluation  

---

## Usage

1. Generate data and preprocessing:
   ```matlab
   A3_Generate_data
   A4_Generate_Xeff
   ```

2. Run main pipeline:
   ```matlab
   Gather_derivative
   ```

3. Evaluate results:
   - ROC metrics
   - Gray matter overlap
   - Ground truth overlap

---

## Citation

If you use this code, please cite the corresponding paper.
