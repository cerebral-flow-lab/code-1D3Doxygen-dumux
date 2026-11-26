# Mixed-dimensional oxygen transport in realistic microvascular networks

Summary
=======

This repository contains the DuMu<sup>x</sup> module `Stievano2026a`, which implements a
mixed-dimensional (1D–3D) model for oxygen transport in realistic microvascular networks
(MVNs). Blood vessels are represented as one-dimensional segments embedded in a
three-dimensional tissue domain, and oxygen exchange is described between three
compartments: **red blood cells (RBCs)**, **plasma**, and **tissue**.

The model is developed and maintained by the
[Cerebral Flow Lab](https://github.com/cerebral-flow-lab) (ARTORG Center for Biomedical
Engineering, University of Bern) and is used in several publications. The list of
publications using this code is given below; each publication refers to the version of
the code used to produce its results.

Publications
============

1. G. Stievano, D. Campbell-Pitt, G. Barra, T. Koch, F. Schmid,
   *Mass Transfer Formulations Shape Oxygen Transport and Tissue Oxygenation in
   Microvascular Networks*, bioRxiv preprint (2026).
   [doi:10.64898/2026.11.19.767880](https://www.biorxiv.org/content/10.64898/2026.11.19.767880v1)

If you use this code, please cite the relevant publication(s) above as well as DuMu<sup>x</sup>:

> T. Koch, D. Gläser, K. Weishaupt, et al., *DuMux 3 – an open-source simulator for solving
> flow and transport problems in porous media with a focus on model coupling*, Computers &
> Mathematics with Applications 81 (2021) 423–443. doi:10.1016/j.camwa.2020.02.012

```bibtex
@article{Stievano2026,
  author  = {Stievano, Gaia and Campbell-Pitt, Dominic and Barra, Giorgia and Koch, Timo and Schmid, Franca},
  title   = {Mass Transfer Formulations Shape Oxygen Transport and Tissue Oxygenation in Microvascular Networks},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.19.767880},
  note    = {Preprint}
}
```

Model overview
==============

The full model description is given in the Methods section of the publications above.
In short:

- **Vascular compartment (1D).** Steady-state advection–reaction equations for the
  plasma oxygen partial pressure *P*<sub>pl</sub>, the RBC oxygen partial pressure
  *P*<sub>RBC</sub>, and the hemoglobin oxygen saturation *S*. Hemoglobin binding and
  release follow a one-step kinetic law consistent with the Hill equation.
  Oxygen exchange between RBCs and plasma is described by a mass transfer coefficient
  (MTC) *K*<sub>cell</sub>.
- **Tissue compartment (3D).** Diffusion–reaction equation for the tissue oxygen
  partial pressure *P*<sub>T</sub>, with Michaelis–Menten oxygen consumption and
  no-flux boundary conditions on the outer tissue boundary.
- **Transmural exchange.** Plasma–tissue flux across the capillary wall (simplified
  Kedem–Katchalsky formulation), distributed on the lateral vessel surface with a
  projection-based 1D–3D coupling.
- **Exchange formulations.**
  - *Single-Flux Model*: RBC → plasma → tissue, with three RBC–plasma MTC
    formulations: constant, hematocrit-dependent (based on Lücker et al.), and
    hematocrit- and saturation-dependent (based on Vadapalli et al.).
  - *Double-Flux Model*: additionally includes a direct RBC → tissue flux, with the
    capillary exchange surface partitioned according to the tube hematocrit.
- **Numerics.** Cell-centered finite volume discretization (two-point flux
  approximation), monolithic Newton solver with projection of the primary variables
  onto physically admissible bounds (0 ≤ *S* ≤ 1, non-negative partial pressures).

Blood flow, discharge hematocrit, and blood velocity in the vessels are inputs to the
oxygen transport model. In the publications above they were computed with the
open-source blood flow solver [microBlooM](https://github.com/Franculino/microBlooM).

Installation
============

The easiest way to install this module and all its dependencies is to use the
installation script provided in this repository. Create a new folder, download the
script and run it:

```bash
mkdir oxygen-transport && cd oxygen-transport
wget https://raw.githubusercontent.com/cerebral-flow-lab/code-1D3Doxygen-dumux/main/install_Stievano2026a.py
python3 install_Stievano2026a.py
```

The script downloads DUNE, DuMu<sup>x</sup>, and this module, checks out the exact versions
listed below, applies the required patches to DuMu<sup>x</sup>, and configures and builds
all modules with `dunecontrol`.

**Requirements:** a C++17 compiler (e.g. GCC or Clang), CMake ≥ 3.16, Git, Python 3,
and pkg-config. See the
[DuMu<sup>x</sup> installation notes](https://dumux.org/docs/doxygen/master/installation.html)
for further details.

Used versions
-------------

| module              | branch          | commit                                     |
|---------------------|-----------------|--------------------------------------------|
| dune-common         | releases/2.9    | ad69f2ab2d78313e1111069fdd2539104fc4dab1   |
| dune-geometry       | releases/2.9    | 7d5b1d81ad997f81637ac97f753f80a64ff9cdb0   |
| dune-grid           | releases/2.9    | 75b66b0ebf0656e21af08798188b3d2848c9574d   |
| dune-localfunctions | releases/2.9    | f2c7cfb96327fbfd29744dccf5eac015a1dfa06f   |
| dune-istl           | releases/2.9    | 1582b9e200ad098d0f00de2c135f9eed38508319   |
| dune-alugrid        | releases/2.9    | ce66ce4d260ba371d730e38cff33eb27d4a19507   |
| dune-foamgrid       | releases/2.9    | 2bf9fe68e6ccaa389adbdbdeff41557b99ed0375   |
| dumux               | releases/3.8    | c8f61c1f81ca511415c656e834cc0ded17572025   |

Local modifications to DuMu<sup>x</sup> 3.8 (in `dumux/io/vtkoutputmodule.hh` and
`dumux/multidomain/embedded/`) are applied automatically as patches by the
installation script.

### Note for macOS (Apple Silicon)

If compilation fails with `error: unknown target CPU 'apple-a12'`, remove the
`-march=native` flag from the options file and reconfigure:

```bash
sed -e 's/-march=native//g' dumux/cmake.opts > mac.opts
rm -rf Stievano2026a/build-cmake
./dune-common/bin/dunecontrol --opts=mac.opts --only=Stievano2026a all
```

Running the example
===================

After installation, build and run the example application:

```bash
cd DUMUX/Stievano2026a/build-cmake/appl/Microstroke_MTC_Hematocrit
make example_microstroke_MTC_hematocrit
./example_microstroke_MTC_hematocrit params.input
```

The provided input file `params.input` runs a simulation on `Network_1.dgf`, a realistic
microvascular network of 400 × 400 × 400 µm³ (about 1000 capillaries) extracted from the
vibrissa primary sensory cortex of the mouse. With the 3D grid resolution of 2.5 µm used in
the publications (`[Tissue.Grid] Cells = 160 160 160`), a single simulation takes
approximately **20 minutes** on a standard laptop.

Input network
-------------

The network file `Network_1.dgf` (DUNE Grid Format) contains, besides the vessel geometry,
the hemodynamic quantities used as input for the oxygen transport model. These were computed
with the blood flow solver [microBlooM](https://github.com/Franculino/microBlooM). For each
vessel segment the file stores, among others, the vessel radius and diameter, the discharge
hematocrit, the blood flow rate, the RBC velocity, and the vessel type (pial artery,
descending arteriole, capillary, ascending venule, pial vein); the blood pressure is stored
at the network nodes. Other networks can be used by changing `[Network.Grid] File` in
`params.input`, provided they follow the same format.

Choosing the model variant
--------------------------

All model parameters are set in `params.input`. The two main switches are:

| parameter                         | value      | meaning                                                               |
|-----------------------------------|------------|-----------------------------------------------------------------------|
| `[Oxygen] TsoukiasKType`          | `1`        | constant RBC–plasma MTC (value given by `[Oxygen] TsoukiasMTC`)       |
|                                   | `2`        | hematocrit-dependent MTC (based on Lücker et al.)                     |
|                                   | `3`        | hematocrit- and saturation-dependent MTC (based on Vadapalli et al.)  |
| `[RBCMembrane] RBCDiameter`       | `0.0`      | Single-Flux Model (direct RBC–tissue flux deactivated)                |
|                                   | `6.0e-6`   | Double-Flux Model: direct RBC–tissue flux active in vessels with diameter ≤ 6 µm |

Other parameter groups in `params.input`:

- `[Tissue.Problem]`: maximal tissue oxygen consumption rate (Michaelis–Menten).
- `[Network.SpatialParams]`: Hill equation parameters (*P*<sub>50</sub>, Hill exponent).
- `[Oxygen]`: diffusion coefficients, solubilities, hemoglobin binding parameters.
- `[RBCMembrane]`: RBC membrane properties used for the direct RBC–tissue flux.
- `[VesselWall]`: capillary wall thickness, diffusivity and oxygen solubility.
- `[Network.Boundaries]`: inflow oxygen partial pressures in plasma and RBCs
  (inflow saturations are computed from the Hill equation).
- `[Network.Initial]`, `[Tissue.Initial]`: initial guesses for the nonlinear solver.
- `[Tissue.Grid]`: size and resolution of the 3D tissue domain.
- `[Newton]`, `[LinearSolver]`: solver settings.

The name of the output files is set by `[Problem] Name`.

Results are written in VTK format and can be visualized, for example, with
[ParaView](https://www.paraview.org/).

Repository structure
====================

```
Stievano2026a/
├── install_Stievano2026a.py
├── dune.module
├── CMakeLists.txt
├── cmake/
└── appl/
    └── Microstroke_MTC_Hematocrit/
        ├── main.cc
        ├── params.input
        ├── Network_1.dgf
        ├── problem.hh
        ├── spatialparams.hh
        ├── properties.hh
        ├── volumevariables.hh
        ├── localresidual.hh
        ├── diffusiveflux.hh
        ├── embeddedoxygenfluidsystem.hh
        ├── indices.hh
        ├── iofields.hh
        ├── oxygencouplingmanager.hh
        ├── MultidomainChoppedNewtonSolver.hh
        ├── solver.hh
        └── bloodflow.hh
```

Funding
=======

This work was supported by the Swiss National Science Foundation (Grant No. 202192).
