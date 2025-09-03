# Fin Heat Transfer Analysis: Analytical vs Numerical (Thomas Algorithm)

## 📌 Project Overview
This project presents a comparative study of fin heat transfer for multiple materials (Aluminum, Stainless Steel, Glass).  
The analysis solves the 1D fin equation with convection at the base and convective tip condition, comparing analytical solutions with numerical solutions obtained using the Thomas algorithm (tridiagonal matrix solver).  
A grid independence study is performed to ensure numerical accuracy.

## 🛠️ Methods
- Governing equation: 1D steady heat conduction in a fin with convection.  
- Base condition: prescribed temperature at the root.  
- Tip condition: convection (Robin boundary condition).  
- Numerical implementation:
  - Discretized using central finite differences.  
  - Solved with Thomas Algorithm.  
  - Grid refinement performed until convergence of tip temperature and heat loss.  
- Analytical solution:
  - Closed-form solution for temperature distribution using standard fin relations.  
  - Heat loss estimated from analytical fin efficiency formulas.  

## 📊 Key Features
- Automated grid independence study.  
- Comparison of:
  - Dimensionless tip temperature  
  - Heat loss  
- Error percentages reported between analytical and numerical results.  
- Plots generated for:
  - Grid independence (tip temperature and heat loss vs grid size)  
  - Temperature distribution (dimensional and dimensionless)
