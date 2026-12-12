# Finite Difference Methods for PDEs

C implementations and Jupyter notebooks for Assignment 2 in CANM 2. The work compares finite difference schemes for advection, Burgers' equation, diffusion, and convection-diffusion problems.

## Contents

| Folder | Problem | Implementation |
| --- | --- | --- |
| `Problem 1/` | Two-dimensional linear advection with a Gaussian initial condition and periodic boundaries; compares FTBS and Lax-Friedrichs. | C solver and plotting notebook |
| `Problem 2/` | Inviscid Burgers' equation with flux `f(u) = u^2 / 2`, solved with Lax-Friedrichs. | C solver and plotting notebook |
| `Problem 3/` | Two-dimensional diffusion with variable diffusivity, solved using an ADI method with Dirichlet boundaries. | C solver and plotting notebook |
| `Problem 4/` | One-dimensional periodic advection-diffusion; compares FTCS upwind, BTCS upwind, and Crank-Nicolson. | C solver and plotting notebook |
| `Problem 5/PART A/` | Steady one-dimensional convection-diffusion; compares central and upwind differences with the exact solution. | C solver and plotting notebook |
| `Problem 5/PART B/` | Transient one-dimensional convection-diffusion using Crank-Nicolson, with solution and error data. | C solver and plotting notebook |
| `Report/` | Assignment report. | PDF |

Each problem folder contains its C source, a plotting notebook, and an `Outputs/` directory with generated or supplied `.dat` files.

## Requirements

- GCC or another C compiler that supports C99
- The C math library (`libm`), usually available with GCC
- Jupyter Notebook or JupyterLab to run the plotting notebooks
- Python with the plotting libraries imported by the notebooks

## Build and run

Compile and run each program from its own problem folder so its relative output paths resolve correctly. For example, from the repository root in PowerShell:

```powershell
Set-Location 'Problem 1'
gcc CO24BTECH11012_A2Q1.c -O2 -Wall -Wextra -lm -o problem1.exe
.\problem1.exe
```

Use the corresponding source file in each folder:

| Problem | Source file |
| --- | --- |
| 1 | `CO24BTECH11012_A2Q1.c` |
| 2 | `CO24BTECH11012_A2Q2.c` |
| 3 | `CO24BTECH11012_A2Q3.c` |
| 4 | `CO24BTECH11012_A2Q4.c` |
| 5 Part A | `CO24BTECH11012_A2Q5_A.c` |
| 5 Part B | `CO24BTECH11012_A2Q5_B.c` |

For Problem 5, change into `Problem 5/PART A` or `Problem 5/PART B` before compiling. Open the matching `.ipynb` file in Jupyter to plot the data. Re-run the C program first if you want to regenerate its output files.

## Output notes

The programs write numerical results as plain-text `.dat` files under their problem's `Outputs/` folder. The plotting notebooks read those files using relative paths, so run the notebooks with the corresponding problem folder as the working directory.

Problem 3's source currently writes to a lowercase `outputs/` path, while the checked-in folder is named `Outputs/`. Windows treats these as the same path; on case-sensitive systems, change the source path to `Outputs/` or rename the directory before running that program.
