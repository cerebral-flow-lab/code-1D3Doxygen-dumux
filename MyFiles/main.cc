// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*****************************************************************************
 *   See the file COPYING for full copying permissions.                      *
 *                                                                           *
 *   This program is free software: you can redistribute it and/or modify    *
 *   it under the terms of the GNU General Public License as published by    *
 *   the Free Software Foundation, either version 3 of the License, or       *
 *   (at your option) any later version.                                     *
 *                                                                           *
 *   This program is distributed in the hope that it will be useful,         *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of          *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the            *
 *   GNU General Public License for more details.                            *
 *                                                                           *
 *   You should have received a copy of the GNU General Public License       *
 *   along with this program.  If not, see <http://www.gnu.org/licenses/>.   *
 *****************************************************************************/
// # The main file (`main.cc`)
//
// This file contains the `main` function and implements the main program
// flow. We initialize the simulation framework, initialize parameters,
// create the grids (using parameters from the configuration file `params.input`),
// create vector to store the primary and secondary variables, construct an
// assembler that can assembly the residual (discrete equations) and
// the system matrix (Jacobian of the residual), and create a linear solver
// that solves the linear system arising in each time step. The time loop
// implements a simple time stepping scheme with constant time step size.
//
// [[content]]
//
// ### Included header files
// [[details]] includes
// [[codeblock]]
#include <config.h>

#include <vector>
#include <numeric>

#include <memory>
#include <iomanip>
#include <dune/grid/io/file/vtk.hh>

#include <dune/common/timer.hh>
#include <dune/common/fvector.hh>
#include <dumux/common/exceptions.hh>
#include <dumux/common/timeloop.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/initialize.hh>

#include <dumux/assembly/fvassembler.hh>
#include <dumux/assembly/diffmethod.hh>
#include <dumux/discretization/method.hh>

#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/container.hh>
#include <dumux/io/format.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/io/grid/gridmanager_foam.hh>

#include <dumux/multidomain/traits.hh>
#include <dumux/multidomain/fvassembler.hh>

#include <dumux/linear/seqsolverbackend.hh>
//#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/linearsolvertraits.hh>

#include <dumux/multidomain/embedded/couplingmanager1d3d.hh>

#include "bloodflow.hh"
#include "properties.hh"
#include "MultidomainChoppedNewtonSolver.hh"

// [[/codeblock]]
// [[/details]]
//
// ## The main function
// We will now discuss the main program flow implemented within the `main` function.
// At the beginning of each program using Dune, an instance of `Dune::MPIHelper` has to
// be created. Moreover, we parse the run-time arguments from the command line and the
// input file:
int main(int argc, char** argv) {
    // enable all symbols of the Dumux namespace without having to prefix with ``Dumux::``
    using namespace Dumux;
    //
    // ### initialization and parameter setup
    // [[codeblock]]
    // initialize (e.g. multi-threading backend)
    initialize(argc, argv);

    // parse command line arguments and input file
    Parameters::init(argc, argv);
    // [[/codeblock]]

    // Define the sub problem type tags (collection of model properties)
    using Model3D = Properties::TTag::TissueTransportModel;
    using Model1D = Properties::TTag::NetworkTransportModel;

    // Start the timer (to measure code execution time)
    Dune::Timer timer;

    // ### Grid setup
    // [[codeblock]]
    // Create grids (see input file groups "[Tissue.Grid]" and "[Network.Grid]")
    // See properties.hh for the types of Grid
    using Grid3D = GetPropType<Model3D, Properties::Grid>;
    GridManager<Grid3D> gridManager3D;
    gridManager3D.init("Tissue");

    using Grid1D = GetPropType<Model1D, Properties::Grid>;
    GridManager<Grid1D> gridManager1D;
    gridManager1D.init("Network");

    // get data from grid file like vessel radii and fluxes in the network
    auto gridData1D = gridManager1D.getGridData();

    // we compute on the leaf grid view (the refined elements)
    const auto& gridView3D = gridManager3D.grid().leafGridView();
    const auto& gridView1D = gridManager1D.grid().leafGridView();

    // create the finite volume grid geometries on top of the grid
    // this enables us to iterate over (sub-)control-volumes and faces
    using GridGeometry3D = GetPropType<Model3D, Properties::GridGeometry>;
    using GridGeometry1D = GetPropType<Model1D, Properties::GridGeometry>;
    auto gridGeometry3D = std::make_shared<GridGeometry3D>(gridView3D);
    auto gridGeometry1D = std::make_shared<GridGeometry1D>(gridView1D);

    //added later
    //using GridView = typename GridGeometry3D::GridView;
    //using Element = typename GridView::template Codim<0>::Entity;
    //using FVElementGeometry = typename GridGeometry3D::LocalView;
    //using SubControlVolume = typename GridGeometry3D::SubControlVolume;
    //using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;

    // print info about the grid setup time
    const auto gridSetupTime = timer.elapsed();
    std::cout << "Setting up grid geometry took " << gridSetupTime << " seconds." << std::endl;
    // [[/codeblock]]
    //
    // ### Coupling manager
    //
    // [[codeblock]]
    // the mixed dimension type traits (create coupled model properties)
    using CoupledModelTraits = MultiDomainTraits<Model3D, Model1D>;
    constexpr auto domain3D = CoupledModelTraits::template SubDomain<0>::Index();
    constexpr auto domain1D = CoupledModelTraits::template SubDomain<1>::Index();

    // the coupling manager (handles data mapping between 1D and 3D domains)
    using CouplingManager = Properties::CouplingTransport;
    auto couplingManager = std::make_shared<CouplingManager>(gridGeometry3D, gridGeometry1D);

    // the problem (initial and boundary conditions, source and coupling terms)
    // these class are defined in `problem.hh` and then defines as "properties" in `properties.hh`
    // the constructor is whatever is defined as a constructor in `problem.hh`, so the user is
    // free to change this to whatever works. Here we added the argument `gridData1D` to hand
    // the grid parameters read from the grid file to the problem class instance
    using TransportProblem3D = GetPropType<Model3D, Properties::Problem>;
    using TransportProblem1D = GetPropType<Model1D, Properties::Problem>;
    auto transportProblem3D = std::make_shared<TransportProblem3D>(gridGeometry3D, couplingManager, "Tissue");
    auto transportProblem1D = std::make_shared<TransportProblem1D>(gridGeometry1D, couplingManager, gridData1D, "Network");


    // solve blood flow problem to obtain volume fluxes
    auto bloodVolumeFluxes = computeBloodVolumeFluxes(gridGeometry1D, gridData1D); //on sub control volume faces (scvf)
    auto MicrobloomFluxes = transportProblem1D->spatialParams().getFlowRate(); //on sub control volumes (scv)
    std::cout<< "  " << std::endl;
    std::cout<< " BLOOD FLOW COMPUTED " << std::endl;
    std::cout<< "  " << std::endl;

    ///ATTENTION
    /// bloodVolumeFluxes are evaluated on the scv faces (that's why to print it I need to define the vector 'vol',
    /// that defines the flux inside the scv and not on the faces)
    ///

    using Scalar = GetPropType<Model1D, Properties::Scalar>;
    std::vector<Scalar> DumuxVol_scv; //describe the flux on sub control volumes (all positive), required for output
    std::vector<Scalar>  DifferenceVolFlux_scv; //describe the difference between the volume flux computed by Dumux and Microbloom, required for output
    std::vector<Scalar> MicrobloomFluxes_scvf;
    DumuxVol_scv.resize(gridGeometry1D->numDofs());
    DifferenceVolFlux_scv.resize(gridGeometry1D->numDofs());
    MicrobloomFluxes_scvf.resize((gridGeometry1D->numDofs())*2);
    for (const auto& element : elements(gridGeometry1D->gridView()))
    {
        auto fvGeometry = localView(*gridGeometry1D);
        fvGeometry.bindElement(element);
        //auto old_scvf_Idx = -1;
        for (auto&& scvf : scvfs(fvGeometry))
        {
            const auto scvf_Idx = scvf.index(); //The global index of this sub control volume face
            const auto scv_Idx = scvf.insideScvIdx(); //The global index of the sub control volume
            //auto oldbloodPressureScvf = transportProblem1D->bloodPressureScvf(old_scvf_Idx);
            //auto bloodPressureScvf = transportProblem1D->bloodPressureScvf(scvf_Idx);
            //if (scvf_Idx % 2 == 1)
            //{
            //    std::cout<< "old " << oldbloodPressureScvf << " new" << bloodPressureScvf << std::endl;
            //    if(oldbloodPressureScvf >bloodPressureScvf)
            //    {
                    //inflow --> negative flux
            //        MicrobloomFluxes_scvf[old_scvf_Idx] = - abs(MicrobloomFluxes[scv_Idx]);
                    //outflow --> positive flux
            //        MicrobloomFluxes_scvf[scvf_Idx] = abs(MicrobloomFluxes[scv_Idx]);
            //    }
            //    else if(oldbloodPressureScvf < bloodPressureScvf)
            //    {
                    //outflow --> positive flux
            //        MicrobloomFluxes_scvf[old_scvf_Idx] = abs(MicrobloomFluxes[scv_Idx]);
                    //inflow --> negative flux
            //        MicrobloomFluxes_scvf[scvf_Idx] = - abs(MicrobloomFluxes[scv_Idx]);
            //    }
            //}
            //if (scvf_Idx % 2 == 0)
            //{
            //    old_scvf_Idx = scvf_Idx;
            //}

            if (bloodVolumeFluxes[scvf_Idx]>=0)
            {
                DumuxVol_scv[scv_Idx] = bloodVolumeFluxes[scvf_Idx];
                MicrobloomFluxes_scvf[scvf_Idx] = abs(MicrobloomFluxes[scv_Idx]);
            }
            else
            {
                DumuxVol_scv[scv_Idx] = -bloodVolumeFluxes[scvf_Idx];
                MicrobloomFluxes_scvf[scvf_Idx] = - abs(MicrobloomFluxes[scv_Idx]);
            }

            DifferenceVolFlux_scv[scv_Idx] = abs(DumuxVol_scv[scv_Idx]-MicrobloomFluxes[scv_Idx])/DumuxVol_scv[scv_Idx];

            //if (abs(MicrobloomFluxes_scvf[scvf_Idx])== 0)
            //{
            //     bloodVolumeFluxes[scvf_Idx]=0;
            //     DumuxVol_scv[scv_Idx]=0;
                 //FilteredDumuxVol_scv[scv_Idx] =0;
            //}
        }
    }

    ////////////////////////////
    ////Set volume fluxes
    ////////////////////////////
    const auto& transportFluxes = MicrobloomFluxes_scvf;   // or bloodVolumeFluxes (if you want to use Dumux flux)
    transportProblem1D->spatialParams().setVolumeFluxes(transportFluxes);


    // [[/codeblock]]
    //
    // ### Solution vector
    //
    // [[codeblock]]
    // the solution vector (here: mole fractions of the transported solute)
    CoupledModelTraits::SolutionVector sol;
    transportProblem3D->applyInitialSolution(sol[domain3D]);
    transportProblem1D->applyInitialSolution(sol[domain1D]);

    // [[/codeblock]]
    //
    // ### Coupling manager
    //
    // [[codeblock]]
    // initialize coupling
    couplingManager->init(transportProblem3D, transportProblem1D, sol);
    // in the case of 1D-3D the coupling needs point sources to be enabled for both sub-problems
    // each point sources constitutes an integration point for the coupling operator
    transportProblem3D->computePointSourceMap();
    transportProblem1D->computePointSourceMap();

    // the grid variables (secondary variables and caching of computed variables)
    // for instance the effective diffusion coefficient that is computed from
    // the free diffusion coefficient (fluid system) and the porosity and tortuosity (spatial parameter)
    using GridVariables3D = GetPropType<Model3D, Properties::GridVariables>;
    auto gridVariables3D = std::make_shared<GridVariables3D>(transportProblem3D, gridGeometry3D);
    gridVariables3D->init(sol[domain3D]);
    using GridVariables1D = GetPropType<Model1D, Properties::GridVariables>;
    auto gridVariables1D = std::make_shared<GridVariables1D>(transportProblem1D, gridGeometry1D);
    gridVariables1D->init(sol[domain1D]);
    // [[/codeblock]]
    //
    // ### VTK output
    //
    // [[codeblock]]
    // initialize the VTK output

    using Solution3D = std::decay_t<decltype(sol[domain3D])>;
    VtkOutputModule<GridVariables3D, Solution3D> vtkWriter3D(*gridVariables3D, sol[domain3D], transportProblem3D->name());
    GetPropType<Model3D, Properties::IOFields>::initOutputModule(vtkWriter3D);
    using Solution1D = std::decay_t<decltype(sol[domain1D])>;
    VtkOutputModule<GridVariables1D, Solution1D> vtkWriter1D(*gridVariables1D, sol[domain1D], transportProblem1D->name());
    GetPropType<Model1D, Properties::IOFields>::initOutputModule(vtkWriter1D);

    // we compute with mole fraction as primary variables because they are continuous across material interfaces
    // for the output, we compute fluid concentration c = rho*x and total/voxel concentration ct = porosity*c
    // mmol/l is equivalent to mol/m^3, the balance equation is in mol/s (change of tracer amount per time)

    //vtkWriter1D.addVolumeVariable( [](const auto& v){ return v.hematocrit(); }, "prova");
    //vtkWriter3D.addVolumeVariable( [](const auto& v){ return v.partialPressure()*v.OxygenSolubilityTissue()*v.porosity(); }, "c total");
    vtkWriter3D.addVolumeVariable( [&](const auto& v){ return transportProblem3D->Mich_Menten(v.partialPressure(),v.OxygenConsumption()); }, "MichMentenSource");
    vtkWriter3D.addVolumeVariable( [&](const auto& v){ return transportProblem3D->ConstConsumption(); }, "ConstConsumption");
    vtkWriter1D.addVolumeVariable( [&](const auto& v){ return transportProblem1D->ClarkReactionRate(v.OxygenPartialPressureInRBC(), v.saturation(), v.P50InRBC(), 44.0, v.HillExponent()); }, "clark");
    vtkWriter1D.addVolumeVariable( [&](const auto& v){ return transportProblem1D->TransMembraneFlux(v.element_index(), sol[domain1D], *gridVariables1D);}, "TransMembraneFlux");
    vtkWriter1D.addVolumeVariable( [&](const auto& v){ return transportProblem1D->RBCPlasmaFlux(v.element_index(), sol[domain1D], *gridVariables1D);}, "RBCPlasmaFlux");  // NEW FUNCTION!
    vtkWriter1D.addVolumeVariable( [&](const auto& v){ return transportProblem1D->K_Luc(v.hematocrit(),v.capillary_diameter());}, "K_Luc");  // NEW FUNCTION!
    // Only valid if the method used is Vadapalli for the RBC-Plasma flux since the K_cell depends on saturation
    vtkWriter1D.addVolumeVariable( [&](const auto& v){ return transportProblem1D->conversionHdHt(v.hematocrit(),v.capillary_diameter());}, "ht");
    vtkWriter1D.addVolumeVariable( [&](const auto& v){ return transportProblem1D->K_Vad(v.saturation(),v.hematocrit(),v.capillary_diameter());}, "K_Vad"); // NEW FUNCTION!
    vtkWriter1D.addVolumeVariable( [&](const auto& v){ return v.OxygenPartialPressureInRBC() - v.OxygenPartialPressureInPlasma();}, "EAT");

    //vtkWriter3D.addField(transportProblem3D->spatialParams().distance(), "distance from center(m)");
    vtkWriter3D.addField(transportProblem3D->spatialParams().x(), "x_center");
    vtkWriter3D.addField(transportProblem3D->spatialParams().y(), "y_center");
    vtkWriter3D.addField(transportProblem3D->spatialParams().z(), "z_center");

    // // MICHAELIS-MENTEN KINETIC with 1mmHg reaction rate coefficient
    // moleFraction must be multiplied by rho/alfa (molar_density/solubility) to obtain the partial pressure
    // vtkWriter3D.addVolumeVariable( [](const auto& v){ return -1e-3*v.moleFraction(0,0)*v.molarDensity() / 3.89e-5*(1.0 + v.molarDensity()*v.moleFraction(0,0)/3.89e-5); }, "source (mol/(s*m^3))");
    // for the network domain we want to output the vessel lumen radius for visualization
    // and the outer vessel radius (where we couple with the tissue domain)
    vtkWriter1D.addField(transportProblem1D->spatialParams().getConnectivities_0(), "connectivities_0");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getConnectivities_1(), "connectivities_1");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getGeneration(), "generation");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getAV_factor(), "AV_factor");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getQxHD(), "QxHD");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getVesselRadii(), "vessel radius (m)");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getVesselDiameter(), "vessel diameter (m)");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getIndex(), "index");
    //vtkWriter1D.addField(transportProblem1D->spatialParams().getTubeHematocrit(), "tube_hematocrit");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getDischargeHematocrit(), "hd");
    //vtkWriter1D.addField(transportProblem1D->spatialParams().getOuterRadii(), "outer radius (m)");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getVesselSegmentLengths(), "length");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getFlowRate(), "MicroBloom Volume Flux (m^3/s)");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getRBCVelocity(), "RBC velocity (m/s)");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getNkind(), "nkind");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getInflowP_rbcCapillaries(), "InflowCapillaries");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getBloodPressure(), "BloodPressure");
    vtkWriter1D.addField(transportProblem1D->spatialParams().getBoundaryPressure(), "BoundaryPressure");
    vtkWriter1D.addField(DumuxVol_scv, "Original Dumux Volume Flux");
    vtkWriter1D.addField(DifferenceVolFlux_scv, "Relative Volume Flux Difference");
    //vtkWriter1D.addVolumeVariable( [](const auto& v){ return v.OxygenPartialPressureInPlasma()*v.OxygenSolubilityPlasma(); }, "c_plasma");
    //vtkWriter1D.addVolumeVariable( [](const auto& v){ return v.OxygenPartialPressureInRBC()*v.OxygenSolubilityRBC(); }, "c_RBC");
    vtkWriter1D.addField(transportProblem1D->spatialParams().distance(), "distance from center(m)");
    vtkWriter1D.addField(transportProblem1D->spatialParams().x(), "x_center");
    vtkWriter1D.addField(transportProblem1D->spatialParams().y(), "y_center");
    vtkWriter1D.addField(transportProblem1D->spatialParams().z(), "z_center");
    vtkWriter1D.addField(transportProblem1D->getBoundaryFlags(), "boundaryFlag");



    // write out initial solution
    vtkWriter3D.write(0.0, Dune::VTK::OutputType::appendedraw);
    vtkWriter1D.write(0.0, Dune::VTK::OutputType::appendedraw);
    // [[/codeblock]]
    //
    // ### Configuration of assembler and linear/non-linear solver
    ////////////////////////////////////////////////////////////

    // the assembler with time loop for a coupled transient problem
    using Assembler = MultiDomainFVAssembler<CoupledModelTraits, CouplingManager, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(
        std::make_tuple(transportProblem3D, transportProblem1D),
        std::make_tuple(gridGeometry3D, gridGeometry1D),
        std::make_tuple(gridVariables3D, gridVariables1D),
        couplingManager);


    // construct the linear solver (see solver.hh)
    //using LinearSolver = BlockDiagILU0BiCGSTABSolver;
    //using LinearSolver = UMFPackIstlSolver<SeqLinearSolverTraits, LinearAlgebraTraitsFromAssembler<Assembler>>;
    using LinearSolver = BlockDiagAMGBiCGSTABSolver;
    auto linearSolver = std::make_shared<LinearSolver>();

    assembler->assembleResidual(sol);
    const auto& res = assembler->residual();

// Check vessel domain
    const auto& resVessel = std::get<1>(res);
    for (std::size_t i = 0; i < resVessel.size(); i++)
    {
        for (int j = 0; j < 3; j++)
        {
            if (std::isnan(resVessel[i][j]) || std::isinf(resVessel[i][j]))
                std::cout << "NaN/Inf in vessel residual: dof=" << i
                          << " eq=" << j
                          << " val=" << resVessel[i][j] << "\n";
        }
    }

// Check tissue domain
    const auto& resTissue = std::get<0>(res);
    for (std::size_t i = 0; i < resTissue.size(); i++)
    {
        if (std::isnan(resTissue[i][0]) || std::isinf(resTissue[i][0]))
            std::cout << "NaN/Inf in tissue residual: dof=" << i
                      << " val=" << resTissue[i][0] << "\n";
    }


    //the non-linear solver before adding the chopped version
    //using NewtonSolver = MultiDomainNewtonSolver<Assembler, LinearSolver, CouplingManager>;
    using NewtonSolver = MultidomainChoppedNewtonSolver<Assembler, LinearSolver, CouplingManager>;
    NewtonSolver nonLinearSolver(assembler, linearSolver, couplingManager);


    // [[/codeblock]]

    // ### Solve the non-linear system
    nonLinearSolver.solve(sol);
    //std::cout << " solution " << sol;

    //output the source terms
    transportProblem3D->computeSourceIntegral(sol[domain3D], *gridVariables3D);
    transportProblem1D->computeSourceIntegral(sol[domain1D], *gridVariables1D);
    transportProblem3D->computeConsumptionIntegral(sol[domain3D], *gridVariables3D);
    transportProblem3D->computeSolutionIntegral(sol[domain3D], *gridVariables3D);
    transportProblem1D->computeSolutionIntegral(sol[domain1D], *gridVariables1D);
    transportProblem1D->computeBoundaryOxygenFlux(sol[domain1D], *gridVariables1D, transportFluxes);
    transportProblem1D->computeBoundaryFlags(sol[domain1D], *gridVariables1D);


    // write vtk output
    vtkWriter3D.write(1.0, Dune::VTK::OutputType::appendedraw);
    vtkWriter1D.write(1.0, Dune::VTK::OutputType::appendedraw);

    // ### Finalize
    //
    // [[codeblock]]

    // output (manual) timings
    std::cout << "Transport computation took " << timer.elapsed() - gridSetupTime << " seconds." << std::endl;
    std::cout << "Simulation took " << timer.elapsed() << " seconds." << std::endl;

    // Print used/unused parameters at the end (good for debugging)
    //Parameters::print();

    return 0;
}
// [[/codeblock]]
// [[/content]]
