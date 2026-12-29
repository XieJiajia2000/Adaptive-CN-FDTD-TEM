# Adaptive CN-FDTD for 3D TEM | Model 1

This example computes the transient electromagnetic response at the center of a square transmitter loop over a homogeneous half-space. It illustrates the adaptive time-stepping strategy in *Efficient Variable Time-stepping Adaptive Crank-Nicolson Methods for 3D Transient Electromagnetic Forward Modeling*.

**Scope.** This example covers the default adaptive run for Model 1 only. It excludes the empirical time-stepping run, parameter sweeps, and Models 2–8.

## Model and solver

| Setting | Value |
| --- | --- |
| Transmitter | 110 m × 110 m square loop, 1 A, ideal step-off |
| Receiver | Loop center at the ground surface |
| Earth and air conductivities | 0.01 S/m and 0.000001 S/m |
| Mesh | 27 × 27 × 26 cells, minimum spacing 10 m |
| Source discretization | 11 × 11 subloops with a side length of 10 m |
| Final time | 0.01 s |
| Initial time-step coefficient | 0.4 |
| Adaptive parameters | Initial scale 1, minimum scale after initialization 1.5, threshold 10 V/(A·m²·s), safety coefficient 0.45, onset time 10 µs |
| Linear solver | BiCGSTAB, relative residual tolerance 1e-10, maximum 100 iterations |

## Files

- `Main.f90` sets the current and runs the simulation.
- `Ex1_Homogeneous_half_space.dat` specifies the grid, simulation time, and conductivity regions.
- `Exam.f90` reads the input and constructs the nonuniform grid.
- `Mod_Parameters.f90` defines the model parameters and field arrays.
- `TEM_FDTD_CN.f90` implements initialization, CN-FDTD, adaptive stepping, and the reference calculation.
- `Lin_Solvers.f90` contains the BiCGSTAB routine used in this example.

## Build and run

Use an Intel Fortran compiler and Intel oneMKL with the Fortran sparse BLAS interface. The compiler and libraries must be installed separately. Run the program from the folder containing the input file. The program expects an existing `Data` directory and replaces earlier output files in that directory.

For Windows, open an Intel oneAPI x64 command prompt, change to the repository folder, and use the following example commands. The oneMKL include directory must contain `mkl_spblas.f90`. If your installation supplies a compatible precompiled `mkl_spblas.mod`, use its module search path and omit the interface source from the compiler command.

```bat
if not exist Data mkdir Data
ifx /O2 /heap-arrays /Qmkl /I"%MKLROOT%\include" "%MKLROOT%\include\mkl_spblas.f90" Mod_Parameters.f90 Lin_Solvers.f90 TEM_FDTD_CN.f90 Exam.f90 Main.f90 /exe:Model1.exe
Model1.exe
```

Alternatively, add the five project source files to an Intel Fortran console project, enable oneMKL, and make the sparse BLAS interface available. Set the working directory to the folder containing the input file and create its `Data` subfolder before running.

## Compare the response

Read the two whitespace-delimited files below by matching row numbers. Times are in seconds. The signal is the vertical magnetic flux density derivative for the 1 A source.

| Output in `Data/` | Columns, in order |
| --- | --- |
| `t_dt_CN_Adapt.txt` | Time, proposed time step, fictitious permittivity |
| `DBZ_DT_CN_Adapt.txt` | Numerical dBz/dt, analytical reference magnitude, relative magnitude error in percent |
| `Iter_linear_Adapt.txt` | BiCGSTAB iteration count for each completed interval |
| `lambda_Adapt.txt` | Time-step scaling factor |
| `NonUniformGrid.txt` | Cell widths, center spacings and grid coordinates |
| `Run_time_CN_Adapt.txt` | Timing, number of unknowns and iteration statistics |

The numerical source is square. The included analytical routine uses the radius of an equal-area circle, 110/√π m. The relative error compares magnitudes. When checking the results, restrict the time column to 1e-5 through 1e-2 s. Earlier samples are outside the reported comparison window. The final stored time can exceed the target slightly.

The manuscript reports 52,676 electric-field unknowns and approximately 3.91 BiCGSTAB iterations on average for the default adaptive calculation. These are comparison values from the manuscript. Numerical results can vary with compiler and arithmetic settings.

If using archived response files in `benchmark/`, compare them with the newly generated files in `Data/`. Match times before comparing values if the adaptive grids differ.
