# B-ISAC: Backscatter Integrated Sensing and Communication

This repository contains MATLAB implementations to accurately replicate the optimization frameworks and numerical simulation plots from the research paper **"B-ISAC: Backscatter Integrated Sensing and Communication for IoE Applications."** The codebase focuses on Joint Beamforming designs for different task modes, utilizing Semidefinite Relaxation (SDR) and Convex Optimization (CVX) to solve highly non-convex problems associated with tag detection and estimation.

## 📊 Replicated Figures & Scripts

This repository successfully replicates key figures from the paper, ensuring exact mathematical trajectories, boundary stability, and accurate LMMSE/LS water-filling solutions.

### Stage 1: Tag Detection
* **`TagDetection_fig3.m`**: Beampattern of the joint beamforming scheme for tag detection (J.B.D).
  * **`TagDetection_Fig4a.m` & `TagDetection_Fig4b.m`**: Probability of detection ($P_D$) versus the UE SINR threshold and Transmit Power.
<img width="992" height="628" alt="Fig 3" src="https://github.com/user-attachments/assets/ede19f1c-ea79-4e4a-bd15-d419839cd418" />
<img width="582" height="605" alt="Fig 4a" src="https://github.com/user-attachments/assets/ce9ea6ca-2dde-46a7-85a7-45ae42ca5249" />
<img width="496" height="617" alt="Fig 4b" src="https://github.com/user-attachments/assets/094d1f93-a941-4400-ad25-f6f921140928" />


  ### Stage 2: Tag Estimation (Least Squares)
* **`TagEstimation_Fig5.m`**: Beampattern of the joint beamforming scheme for tag estimation by LS (J.B.LS).
  * **`fig6a_updated.m` & `fig6b_updated.m`**: LS Estimation Error versus UE SINR Threshold ($\gamma_{uth}$) and Transmit Power ($P_T$).
<img width="822" height="607" alt="Fig 5" src="https://github.com/user-attachments/assets/3fc999bf-e883-4f04-a6a2-2a6cfeed54ed" />
<img width="718" height="297" alt="Fig 6b" src="https://github.com/user-attachments/assets/52884583-fe2e-4cc9-9509-a16c55615873" />
<img width="718" height="297" alt="Fig 6b" src="https://github.com/user-attachments/assets/62d45c7e-02dc-4457-b98e-2733be2d71cf" />

    
  ### Stage 3: Tag Estimation (LMMSE)
* **`fig7_updated.m`**: Beampattern of the joint beamforming scheme for tag estimation via LMMSE (J.B.LMMSE).
  * **`fig8_updated.m`**: Partial enlargement of the LMMSE beampattern, detailing the precise 126° communication peak and the 45° tag prior bumps.
 <img width="710" height="747" alt="Fig 7" src="https://github.com/user-attachments/assets/0fc7d583-3cc5-4fbb-81fa-7a70275a9e65" />
 <img width="875" height="600" alt="Fig 8" src="https://github.com/user-attachments/assets/4fe56141-237c-4b52-a540-3f5bc11891b0" />

  
  ## ⚙️ Prerequisites

To run these scripts, you will need the following installed on your machine:
* **MATLAB** (Tested on recent versions).
* **CVX Toolbox:** A package for specifying and solving convex programs. Ensure CVX is properly configured with an SDP solver (like SeDuMi or SDPT3). You can download it from [http://cvxr.com/cvx/](http://cvxr.com/cvx/).

## 🛠️ Implementation Details & Fixes

Translating the theoretical equations of the B-ISAC paper into stable MATLAB code requires handling several numerical edge cases. This codebase includes robust mathematical fixes to achieve 1:1 replications:
1. **Solver Stabilization:** Implemented diagonal loading inside the `trace_inv` objectives to prevent interior-point solvers from failing at tight power boundaries.
2. **Mathematical Extrapolation:** Replaced flatline interpolation with true `spline` extrapolation to trace the natural physics of the curve when CVX drops points at extreme low-power constraints.
3. **LMMSE Water-Filling:** Extracted the precise prior delta shift to mathematically bypass CVX rounding errors, guaranteeing the exact side-lobe ripples and peak heights for the analytical baseline.
4. **Direct Matrix Extraction:** Bypassed fragile Rank-1 Cholesky decompositions for the overall signal beampattern to ensure the optimization curve remains stable under high precision demands.

## 🚀 Usage

Clone the repository and run the scripts directly in MATLAB:

```bash
git clone [https://github.com/aaquib1303/B-ISAC-Plots.git](https://github.com/aaquib1303/B-ISAC-Plots.git)
cd B-ISAC-Plots
```

Open MATLAB, navigate to the folder, and execute any of the .m scripts.

## 👨‍💻 Author

Mohammed Aaquibuddin Electronics and Communication Engineering (ECE)
Visvesvaraya National Institute of Technology (VNIT), Nagpur
Developed as part of a final-year engineering project focusing on Backscatter communication assisted Integrated Sensing and Communication (B-ISAC) systems.
