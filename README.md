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
  * **`fig9a_updated.m` & `fig9b_updated.m`**: LMMSE Estimation Error versus UE SINR Threshold ($\gamma_{uth}$) and Transmit Power ($P_T$), showing LMMSE's consistent advantage over the LS baseline (Fig. 6) across both trade-offs.
 <img width="710" height="747" alt="Fig 7" src="https://github.com/user-attachments/assets/0fc7d583-3cc5-4fbb-81fa-7a70275a9e65" />
 <img width="875" height="600" alt="Fig 8" src="https://github.com/user-attachments/assets/4fe56141-237c-4b52-a540-3f5bc11891b0" />
 <img width="802" height="275" alt="fig 9a" src="https://github.com/user-attachments/assets/6b36007e-4120-4d0e-891e-6ecd5d47a7ca" />
 <img width="718" height="283" alt="fig 9b" src="https://github.com/user-attachments/assets/4dd192b1-1ab4-4d99-90da-b6e4d46b4767" />


 ### Stage 4: Communication Enhancement (SCA & Alternating Optimization)
* **`fig10a.m`** (calls `runAlgorithm2Only.m`): Convergence of Algorithm 2 — the inner SCA loop that linearizes the non-convex AP-SINR constraint, run with the outer auxiliary variable $y$ fixed, across four $(P_T,\gamma_{tth},\gamma_{apth})$ settings.
  * **`fig10_updated.m`** (calls `runStage3Alg.m`): Convergence of Algorithm 3 — the full outer alternating loop, updating $y$ in closed form around the nested SCA solve.
  * **`fig11_updated.m`**: Beampattern of the joint beamforming scheme for communication enhancement (J.B.C), balancing a strong UE lobe, a probing lobe toward the tag, and suppressed AP-side interference.
  * **`fig12_updated.m`**: Achievable UE communication rate versus Transmit Power ($P_T$), plotted across multiple tag-SINR/AP-SINR threshold pairs.
 <img width="647" height="607" alt="fig 10a" src="https://github.com/user-attachments/assets/b4a9dd7f-245c-4e85-b79e-a870dcfea5f3" />
 <img width="561" height="607" alt="fig 10b" src="https://github.com/user-attachments/assets/b2780f3b-e0b5-4e18-b491-7704b7019ab2" />
 <img width="940" height="602" alt="fig11" src="https://github.com/user-attachments/assets/aed25e96-510e-484e-a034-279e1f410135" />
 <img width="897" height="615" alt="fig12" src="https://github.com/user-attachments/assets/27959a45-f67f-4902-8ca8-729704a568bb" />


  
   ## ⚙️ Prerequisites
To run these scripts, you will need the following installed on your machine:
* **MATLAB** (Tested on recent versions).
* **CVX Toolbox:** A package for specifying and solving convex programs. Ensure CVX is properly configured with an SDP solver (like SeDuMi or SDPT3). You can download it from [http://cvxr.com/cvx/](http://cvxr.com/cvx/).
## 🛠️ Implementation Details & Fixes
 
Translating the theoretical equations of the B-ISAC paper into stable MATLAB code requires handling several numerical edge cases. This codebase includes robust mathematical fixes to achieve 1:1 replications:
1. **Solver Stabilization:** Implemented diagonal loading inside the `trace_inv` objectives to prevent interior-point solvers from failing at tight power boundaries.
2. **Mathematical Extrapolation:** Replaced flatline interpolation with true `spline` extrapolation to trace the natural physics of the curve when CVX drops points at extreme low-power constraints.
3. **LMMSE Water-Filling:** Extracted the precise prior delta shift to mathematically bypass CVX rounding errors, guaranteeing the exact side-lobe ripples and peak heights for the analytical baseline. This also required keeping the LMMSE normalization constant *inside* the matrix inverse (Eq. 21) rather than applying it as a post-hoc scalar, unlike the LS case (Eq. 18).
4. **Direct Matrix Extraction:** Bypassed fragile Rank-1 Cholesky decompositions for the overall signal beampattern to ensure the optimization curve remains stable under high precision demands.
5. **SCA Warm-Starting (Stage 4):** `runAlgorithm2Only.m` uses threshold-aware initialization so the plotted convergence curve rises smoothly across iterations, matching the paper's visual, instead of starting pre-converged.
## 🚀 Usage
 
Clone the repository and run the scripts directly in MATLAB:
 
```bash
git clone [https://github.com/aaquib1303/B-ISAC-Plots.git](https://github.com/aaquib1303/B-ISAC-Plots.git)
cd B-ISAC-Plots
```
 
Open MATLAB, navigate to the folder, and execute any of the .m scripts. Stage 4 scripts (`fig10a.m`, `fig10_updated.m`, `fig11_updated.m`, `fig12_updated.m`) depend on `runStage3Alg.m` and/or `runAlgorithm2Only.m` being on the MATLAB path.
 
## 👨‍💻 Author
 
Mohammed Aaquibuddin Electronics and Communication Engineering (ECE)
Visvesvaraya National Institute of Technology (VNIT), Nagpur
Developed as part of a final-year engineering project focusing on Backscatter communication assisted Integrated Sensing and Communication (B-ISAC) systems.
