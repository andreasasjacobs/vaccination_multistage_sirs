This repository contains the MATLAB code corresponding to the manuscript  
*"A Vaccination Strategy for a Multistage Compartmental Model of Infection"*

---

#  Files Included

## 1. `LYAPUNOV_COEFFICIENT_SOLVER.m`
- Computes the positive coefficients for the candidate Lyapunov functions.
- INPUT: the number of stages (n=1 and 2), Type of equilibrium (DFE or EE)
- OUTPUT: The possitive coefficients for the Lyapunov functions and the derivative of the Lyapunov functions.

## 2. `Simulation_One_Stage.m`
- Generates simulation results for the one stage SIRS model with vaccination. 
- INPUT: System parameters. The basic simulation corresponds to the values in Table 1 of the manuscript.
- OUTPUT: Simulation results for the two-stage SIRS model, including graphs for the DFE and EE and varrying vaccination rate.

## 4. `Simulation_Two_Stages.m`
- Generates simulation results for the two-stage SIRS model. 
- INPUT: System parameters. The basic simulation corresponds to the values in Table 1 of the manuscript.
- OUTPUT: Simulation results for the two-stage SIRS model, including graphs for the DFE and EE and varrying vaccination rate.

## 5. Diphtheria_Outbreak
- This folder contains the MATLAB files used to perform parameter estimation, fit the single-stage and two-stage models to the reported global diphtheria case data, and generate the corresponding figures presented in Section 6 of the manuscript.

---

# Notes
- The original computations and simulations were performed using MATLAB Live Scripts (`.mlx`), which allow mathematical expressions and symbolic results to be displayed in a more readable format.
- The scripts are provided in standard MATLAB script format (`.m`) for easier viewing and accessibility on GitHub.


