# Compressible Flow Through a De Laval Nozzle
**OpenFOAM 12 · Python · ParaView**

## Overview
CFD simulation of compressible, subsonic-to-supersonic flow through a
converging-diverging (de Laval) nozzle. Results are validated against
isentropic flow theory using a custom Python post-processing pipeline.

## Physics
- Inlet velocity: 300 m/s, T = 300 K, p = 101325 Pa
- Outlet pressure: 50,000 Pa (under-expanded condition)
- Flow transitions from M < 1 to M > 1 at the throat (x = 0.4 m)
- Solver: compressible PIMPLE (foamRun, OpenFOAM 12)
- Gas model: perfect gas, γ = 1.4, R = 287 J/kg·K

## Results
![Validation Plot](results/validation_plot.png)

The CFD Mach profile follows the isentropic S-curve closely through
the throat. The deviation at the outlet is physical — the imposed
pressure boundary condition creates a non-isentropic region near exit,
consistent with real nozzle behaviour under imperfect expansion.

## Repo Structure
```
case/
  0/                  # initial conditions (U, p, T)
  constant/           # physicalProperties, momentumTransport
  system/             # blockMeshDict, controlDict, fvSchemes
postprocess/
  postprocess.py      # isentropic solver + CFD comparison plots
results/
  validation_plot.png # Mach, pressure, temperature profiles
```

## How to Run
```bash
# 1. Generate mesh
blockMesh

# 2. Run solver
foamRun | tee log.foamRun

# 3. Post-process
python3 postprocess/postprocess.py
```

## Skills Demonstrated
- OpenFOAM 12 compressible solver setup and meshing
- Boundary condition design for supersonic internal flow
- Python numerical methods (Newton-Raphson isentropic solver)
- CFD validation against analytical theory
- Reproducible scientific workflow on GitHub
