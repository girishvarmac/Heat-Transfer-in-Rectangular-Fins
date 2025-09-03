# Fin Heat Transfer Analysis: Analytical vs Numerical (Thomas Algorithm)

## 📌 Project Overview
This project presents a **comparative study of fin heat transfer** for multiple materials (Aluminum, Stainless Steel, Glass).  
The analysis solves the 1D fin equation with **convection at the base and convective tip condition**, comparing **analytical solutions** with **numerical solutions** obtained using the **Thomas algorithm (tridiagonal matrix solver)**.  
A **grid independence study** is performed to ensure numerical accuracy.

## 🛠️ Methods
- **Governing Equation**  

  $$
  \frac{d^2 \theta}{dx^2} - m^2 \theta = 0
  $$

  with boundary conditions:  

  - Base condition (Dirichlet):  
    $$
    \theta(0) = 1
    $$
  
  - Tip condition (Robin):  
    $$
    -kA \frac{dT}{dx}\Big|_{x=L} = h_e A \big(T(L) - T_\infty\big)
    $$

- **Numerical Implementation**
  - Discretized using central finite differences.
  - Solved with **Thomas Algorithm** for efficiency.
  - Iterative grid refinement until convergence in:
    - Dimensionless tip temperature $\theta_{tip}$  
    - Heat loss $q$.

- **Analytical Solution**
  - Derived closed-form solution for $\theta(x)$ using hyperbolic functions.  
  - Heat loss computed using fin efficiency relations.

- **Materials Considered**
  - Aluminum ($k = 237$ W/m·K)  
  - Stainless Steel ($k = 17$ W/m·K)  
  - Glass ($k = 0.8$ W/m·K)  

## 📊 Key Features
- Grid independence study with automated refinement until tolerance criteria are satisfied.  
- Comparison of:
  - Dimensionless tip temperature $\theta_{tip}$  
  - Heat loss $q$  
- Error (%) reported between analytical and numerical results.  
- Distinct plots:
  - Grid independence curves (tip temperature & heat loss vs. grid size).  
  - Temperature distribution (dimensional and dimensionless).  
