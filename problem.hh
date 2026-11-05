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

#ifndef DUMUX_TISSUE_NETWORK_TRANSPORT_PROBLEMS_HH
#define DUMUX_TISSUE_NETWORK_TRANSPORT_PROBLEMS_HH

// # Initial, boundary conditions and sources (`problem.hh`)
//
// This file contains the __problem classes__ which defines the initial and boundary
// conditions and implements the coupling source terms. The file contains two
// problem classes: `TissueTransportProblem` and `NetworkTransportProblem` for the
// respective subdomains. The subdomain problem classes specify boundary and initial
// conditions for the subdomains separately. For this setup, we specify boundary fluxes
// (Neumann or Robin-type boundary conditions, weakly imposed) called
//--somewhat not general enough--`Neumann` in DuMu<sup>x</sup>.
//
// The subdomain problems are coupled to each other. This is evident from the
// coupling manager pointer that is stored in each subdomain problem (and the
// interface function `couplingManager()` giving access to the coupling manager object).
// This access is used in the `addPointSources()` and `pointSource(...)` functions.
// One point source (in this context) represents a quadrature point for the coupling
// condition integral. This means, we implement
//
// ```math
// \vert P \vert C_M D \bar{\varrho} (x^\bigcirc_\mathrm{T} - x_\mathrm{B}) w_i \mathrm{d}s_i
// ```
//
// where $`w_i`$ is the weight and $`\mathrm{d}s_i`$ (units of m) the integration element at
// the quadrature point. The units of the resulting term is mol/s (tracer amount per meter and second),
// which are the units of the one-dimensional balance equation integrated over one dimensional control volumes.
// We are integrating conceptually over the surface of the vessel. The quantity
// $`x^\bigcirc_\mathrm{T}`$ is the perimeter average of the 3D mole fraction field. This is not
// directly visible in the code since the chosen coupling manager determined what to return here
// for the 1D and 3D mole fraction depending on the coupling scheme.
//
// [[content]]
//
// ### Include headers
// We use properties (compile-time parameterization) and parameters (run-time parameterization).
// Moreover, we need array types and the problem base class for porous medium problems.
#include <cmath>
#include <random> //to extract random numbers from gaussian distribution
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/boundarytypes.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/porousmediumflow/problem.hh>
#include "indices.hh"
//
// # The `TissueTransportProblem` class
// We start with the tissue transport with boundary, initial condition and sources.
// To set the initial condition, the problem reads some parameters from the configuration file
// `params.input`. Concentration is defined by $`c = \varrho x`$. This is usually a more
// convenient quantity which is why we read this from the configuration file.
// (What we read from the configuration file is entirely up to us. You can simply swap
// the parameter name in the `getParam` command and adapt the configuration file to provide the parameter.)
//
// [[codeblock]]
namespace Dumux {
template <class TypeTag>
class TissueTransportProblem : public PorousMediumFlowProblem<TypeTag>
{
// [[/codeblock]]
// [[details]] alias definitions and local variables
// [[codeblock]]
    using ParentType = PorousMediumFlowProblem<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GridView = typename GridGeometry::GridView;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;

    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using ResidualVector = Dumux::NumEqVector<PrimaryVariables>;
    using BoundaryTypes = Dumux::BoundaryTypes<PrimaryVariables::size()>;
    using PointSource = GetPropType<TypeTag, Properties::PointSource>;

    static constexpr int dim = GridView::dimension;
    static constexpr int dimworld = GridView::dimensionworld;

    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;

    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;

    static constexpr int phaseIdx = 0;
    static constexpr int compIdx = 0;

    static constexpr auto lowDimIdx = typename CouplingManager::MultiDomainTraits::template SubDomain<1>::Index();

// [[/codeblock]]
// [[/details]]
// [[codeblock]]
public:
    TissueTransportProblem(std::shared_ptr<const GridGeometry> gridGeometry,
                           std::shared_ptr<CouplingManager> couplingManager,
                           const std::string& paramGroup = "")
    : ParentType(gridGeometry, paramGroup)
    , couplingManager_(couplingManager)
    {
        //read parameters from input file
        name_ = getParam<std::string>("Problem.Name") + "_3d_transport";

        diffusionCoefficient_ = getParam<Scalar>("Oxygen.OxygenDiffusionCoefficientTissue", 2.41e-5);
        InitialTissuePO2_ = getParam<Scalar>("Tissue.Initial.InitialTissuePO2", 35.0); // mmHg from oxygen model


        //sourceFactor_.resize(gridGeometry->gridView().size(0), 1.0);
        oxygenConsumption_ =  getParam<Scalar>("Tissue.Problem.OxygenConsumption", 1e-3); // microm^3/microm^3/s
        OxygenSolubilityTissue_ = getParam<Scalar>("Oxygen.OxygenSolubilityTissue", 3.89e-5); // ml O2/(mmHg cm^3)
        wallThickness_ = getParam<Scalar>("VesselWall.Thickness", 1e-6); // m
        wallDiffCoeff_ = getParam<Scalar>("VesselWall.DiffusionCoefficientCapillaryWall", 8.73e-10)/wallThickness_;
        solubilityWall_ = getParam<Scalar>("VesselWall.OxygenSolubility", 3.89e-5); // ml O2/(mmHg cm^3)

    }


    // name (used for output)
    const std::string& name() const
    { return name_; }
    // [[/codeblock]]
    //
    // We set the initial condition as a Gaussian
    //
    // ```math
    // x(t=0) = \frac{c}{\varrho} \operatorname{exp}\left( -\frac{x-x_0}{2 \sigma_x^2}
    // -\frac{y-y_0}{2 \sigma_y^2}-\frac{z-z_0}{2 \sigma_z^2} \right)
    //```
    //
    // if the Gaussian is very wide, this essentially corresponds to a constant value.
    //
    // [[codeblock]]
    // initial conditions (called when setting initial solution)
    PrimaryVariables initialAtPos(const GlobalPosition& globalPos) const
    { return PrimaryVariables({InitialTissuePO2_}); }
    //PrimaryVariables initialAtPos(const GlobalPosition& globalPos) const
    //{
    //    return PrimaryVariables({0.001/1000*0.018*std::exp(-(globalPos[0] - 100e-6)*(globalPos[0] - 100e-6)/(2*1*1)-(globalPos[1] - 100e-6)*(globalPos[1] - 100e-6)/(2*1*1)-(globalPos[2] - 100e-6)*(globalPos[2] - 100e-6)/(2*1*1))});
    //}

    // [[/codeblock]]

    // We set the boundary condition to boundary flux (or Neumann conditions)
    // and specify zero flux everywhere for the tissue domain
    //
    // [[codeblock]]
    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        BoundaryTypes values;
        values.setAllNeumann();
        //if (globalPos[0] < 1e-7)
        //    values.setAllDirichlet();
        //else
        //    values.setAllNeumann();
        return values;
    }

    // flux boundaries (called for Neumann boundaries)
    template<class ElementVolumeVariables, class ElementFluxVarsCache>
    ResidualVector neumann(const Element& element,
                           const FVElementGeometry& fvGeometry,
                           const ElementVolumeVariables& elemVolVars,
                           const ElementFluxVarsCache& fluxCache,
                           const SubControlVolumeFace& scvf) const
    {
        // no-flow conditions / symmetry conditions
        ResidualVector values(0.0);
        //values[TissueIndices::plasmaEqIdx] = 1e-6;
        return values;
    }

    ResidualVector dirichletAtPos(const GlobalPosition& globalPos) const
    {
        ResidualVector values(0.0);
        //values[TissueIndices::plasmaEqIdx] = 5;
        return values;
    }

    // [[/codeblock]]

    // Now follows the implementation of the point sources. The point sources
    // are obtained from (and computed by) the coupling manager. The function
    // `addPointSources` is called when we call `problem->computePointSourceMap()`
    // in the `main.cc`. The mechanism is provided by the base problem we inherit
    // from. Essentially all point sources computed by the coupling manager are
    // located and assigned to the respective control volume. Finally, the
    // function `pointSource` implements the actual value of the point source.
    // (While this is linear in the primary variable here, note that you can
    // also implement non-linear relations here, provided that a Newton solver
    // is used in the main program.) The `source(...)` function allows to
    // specify additional volumetric source terms (in units of mol/s/m^3),
    // for example, some metabolic demand.
    //
    // [[codeblock]]
    // this is needed for the 1d-3d coupling (realized via point source interface)
    void addPointSources(std::vector<PointSource>& pointSources) const
    { pointSources = this->couplingManager().bulkPointSources(); }

    // called for every point source (coupling term integration point)
    template<class ElementVolumeVariables>
    void pointSource(PointSource& source,
                     const Element &element,
                     const FVElementGeometry& fvGeometry,
                     const ElementVolumeVariables& elemVolVars,
                     const SubControlVolume &scv) const
    {
        ResidualVector values(0.0);
        // compute source at every integration point
        const Scalar pO21D = this->couplingManager().lowDimPriVars(source.id())[0];
        const Scalar pO23D = this->couplingManager().bulkPriVars(source.id())[0];
        //const Scalar pO2RBC1D = this->couplingManager().lowDimPriVars(source.id())[1];


        // get the segment radius (outer radius) --> lumen radius + 1um wall thickness (defined in spatial params)
        const Scalar radius = this->couplingManager().radius(source.id());
        //////////////////////////
        //// WARNING ////////
        /////// In order to do this I added the function hematocrit() in the file
        ////// dumux/multidomain/embedded/couplingmanager1d3d_average.hh (since I'm using the average coupling manager)
        ////// Lines 428-432
        //////    //! Return a reference to the bulk problem
        //    Scalar hematocrit(std::size_t id) const
        //    {
        //        const auto& data = this->pointSourceData()[id];
        //        return this->problem(lowDimIdx).spatialParams().Grid_Discharge_hematocrit(data.lowDimElementIdx());
        //    }
        ///////

        //const Scalar hd = this->couplingManager().hematocrit(source.id());
        // diffusive flux across membrane
        auto transMembraneFlux = -2*M_PI*radius*wallDiffCoeff_*solubilityWall_*(pO23D - pO21D); //- 0.9*2*hd*M_PI*radius*wallDiffCoeff_*solubilityWall_*(pO23D - pO2RBC1D);
        transMembraneFlux *= source.quadratureWeight()*source.integrationElement();
        values[0] = transMembraneFlux;
        //values[0]=0;
        source = values;
        //source = 0;
    }

    // additional volumetric source term in mol/(s*m^3), i.e. metabolic consumption
    // positive value means production into tissue, negative value means extraction from tissue


    template<class ElementVolumeVariables>
    ResidualVector source(const Element &element,
                          const FVElementGeometry& fvGeometry,
                          const ElementVolumeVariables& elemVolVars,
                          const SubControlVolume &scv) const
    {
        //return {0.0};
        ResidualVector source(0.0);
        // Michaelis menten kinetic with 1mmHg reaction rate coefficient
        // x02 must be multiplied by rho/alfa (molar_density/solubility)
        // to obtain the partial pressure
        const auto volVars = elemVolVars[scv];
        const auto PO2 = volVars.partialPressure();
        //source[0] = Smooth_Oxygen_Consumption(PO2, oxygenConsumption_);
        //source[0]=ConstConsumption();
        //source[0]=0;
        source[0]= Mich_Menten(PO2, oxygenConsumption_);
        //const auto sourceFactor = sourceFactor_[scv.elementIndex()];
        return source;
    }

    Scalar Mich_Menten(Scalar PO2, Scalar oxygenConsumption) const
    { return -oxygenConsumption*(PO2 / (1.0 + PO2)); // m^3 O2/m^3/
    }

    Scalar ConstConsumption() const
    { return -1e-6; // m^3 O2/m^3/
    }

    Scalar Smooth_Oxygen_Consumption(Scalar PO2, Scalar oxygenConsumption) const
    {
        Scalar y = std::min(std::max(0.0,PO2/5.0),1.0);
        //std::cout << " y " << y << " PO2 " << PO2 << " source " << -oxygenConsumption*( 3 * std::pow(y,2) - 2 * std::pow(y,3) ) * (PO2 / (50.0 + PO2)) << "\n";
        return -oxygenConsumption*( 3 * std::pow(y,2) - 2 * std::pow(y,3) ) * (PO2 / (50.0 + PO2)); // m^3 O2/m^3/
    }

    Scalar Step_Oxygen_Consumption(Scalar PO2, Scalar oxygenConsumption) const
    {
        if (PO2 < 0.0)
            return 0.0;
        else
            return -oxygenConsumption*(PO2 / (1.0 + PO2)); // m^3 O2/m^3/
    }

    // [[/codeblock]]

    // restrict volume fraction available for diffusion by a network geometry
    //template<class NetworkGeometry>
    //void maskNetworkGeometry(const NetworkGeometry& networkGeometry)
    //{
    //    const auto& gg = this->gridGeometry();
    //    for (const auto& element : elements(gg.gridView()))
    //    {
    //        const auto eIdx = gg.elementMapper().index(element);
    //        const bool inside = networkGeometry.contains(element.geometry().center());
    //        if (inside)
    //            sourceFactor_[eIdx] = 0.0;
    //    }

    //    this->spatialParams().maskNetworkGeometry(networkGeometry);
    //}


    // Compute the current contrast agent amount in mole in the whole tissue
    // This function is used from the main file to write output.
    //
    // [[codeblock]]
    template<class SolutionVector, class GridVariables>
    Scalar computeTracerAmount(const SolutionVector& sol, const GridVariables& gridVars)
    {
        Scalar totalAmount(0.0);
        auto fvGeometry = localView(this->gridGeometry());
        auto elemVolVars = localView(gridVars.curGridVolVars());
        for (const auto& element : elements(this->gridGeometry().gridView()))
        {
            fvGeometry.bindElement(element);
            elemVolVars.bindElement(element, fvGeometry, sol);

            for (const auto& scv : scvs(fvGeometry))
            {
                const auto& volVars = elemVolVars[scv];
                const auto localAmount = volVars.porosity()
                    *volVars.partialPressure()*volVars.OxygenSolubilityTissue()
                    *scv.volume()*volVars.extrusionFactor();
                totalAmount += localAmount;
            }
        }

        return totalAmount;
    }
    // [[/codeblock]]

    //! Called after every time step
    //! Output the total global exchange term
    //taken from oxygen model
    template<class SolutionVector, class GridVariables>
    void computeSourceIntegral(const SolutionVector& sol, const GridVariables& gridVars)
    {
        PrimaryVariables source(0.0);
        for (const auto& element : elements(this->gridGeometry().gridView()))
        {
            auto fvGeometry = localView(this->gridGeometry());
            fvGeometry.bindElement(element);

            auto elemVolVars = localView(gridVars.curGridVolVars());
            elemVolVars.bindElement(element, fvGeometry, sol);

            for (auto&& scv : scvs(fvGeometry))
            {
                auto pointSources = this->scvPointSources(element, fvGeometry, elemVolVars, scv);
                pointSources *= scv.volume()*elemVolVars[scv].extrusionFactor();
                source += pointSources;
            }
        }

        std::cout << "-- Tissue: Integral flux vessel->tissue: " << std::scientific << source << " (m^3/s)\n";
    }


    template<class SolutionVector, class GridVariables>
    void computeSolutionIntegral(const SolutionVector& sol, const GridVariables& gridVars)
    {
        PrimaryVariables source(0.0);
        PrimaryVariables average(0.0);
        const auto& gg = this->gridGeometry();
        //const auto numElements = gg.gridView().size(0);
        for (const auto& element : elements(gg.gridView()))
        {
            auto fvGeometry = localView(this->gridGeometry());
            fvGeometry.bindElement(element);

            auto elemVolVars = localView(gridVars.curGridVolVars());
            elemVolVars.bindElement(element, fvGeometry, sol);

            for (auto&& scv : scvs(fvGeometry))
            {
                const auto volVars = elemVolVars[scv];
                auto pointSources = volVars.partialPressure()*volVars.OxygenSolubilityTissue();
                pointSources *= scv.volume()*volVars.extrusionFactor();
                source += pointSources;
                //average += volVars.partialPressure();
            }
        }

        std::cout << "-- Tissue: Oxygen Amount: " << std::scientific << source << " \n";
        //std::cout << "Average P_T " << average/numElements << " \n";
    }

    //! Called after every time step
    //! Output the total global exchange term
    //taken from oxygen model
    template<class SolutionVector, class GridVariables>
    void computeConsumptionIntegral(const SolutionVector& sol, const GridVariables& gridVars)
    {
        PrimaryVariables source(0.0);
        for (const auto& element : elements(this->gridGeometry().gridView()))
        {
            auto fvGeometry = localView(this->gridGeometry());
            fvGeometry.bindElement(element);

            auto elemVolVars = localView(gridVars.curGridVolVars());
            elemVolVars.bindElement(element, fvGeometry, sol);

            for (auto&& scv : scvs(fvGeometry))
            {
                auto sources = this->source(element, fvGeometry, elemVolVars, scv);
                sources *= scv.volume()*elemVolVars[scv].extrusionFactor();
                source += sources;
            }
        }

        std::cout << "-- Tissue: Oxygen Consumed: " << std::scientific << source << " (m^3/s)\n";
    }

// [[details]] coupling manager interface function and private variables
// [[codeblock]]
    // Get the coupling manager
    const CouplingManager& couplingManager() const
    { return *couplingManager_; }

private:
    static constexpr Scalar eps_ = 1.5e-7;
    std::string name_;

    Scalar diffusionCoefficient_, wallThickness_, wallDiffCoeff_, solubilityWall_, InitialTissuePO2_ ;
    Scalar oxygenConsumption_, OxygenSolubilityTissue_;
    //std::vector<Scalar> sourceFactor_;
    std::shared_ptr<CouplingManager> couplingManager_;
};
// [[/codeblock]]
// [[/details]]
//
// # The `NetworkTransportProblem` class
// We continue with the network transport with boundary, initial condition and sources.
// The implementation is quite similar to the tissue domain.
// This time the boundary function is more complex as we also take into account
// advective transport over the network boundaries to blood flow.
//
// [[codeblock]]
template <class TypeTag>
class NetworkTransportProblem : public PorousMediumFlowProblem<TypeTag>
{
// [[/codeblock]]
// [[details]] alias definitions and local variables
// [[codeblock]]
    using ParentType = PorousMediumFlowProblem<TypeTag>;

    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using PointSource = GetPropType<TypeTag, Properties::PointSource>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using ResidualVector = Dumux::NumEqVector<PrimaryVariables>;
    using BoundaryTypes = Dumux::BoundaryTypes<PrimaryVariables::size()>;

    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GridView = typename GridGeometry::GridView;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;

    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;

    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;

    static constexpr int dim = GridView::dimension;
    static constexpr int dimworld = GridView::dimensionworld;
    static constexpr int compIdx = 0;
    static constexpr int phaseIdx = 0;
// [[/codeblock]]
// [[/details]]
// [[codeblock]]
public:
    // initialize problem instance
    template<class GridData>
    NetworkTransportProblem(std::shared_ptr<const GridGeometry> gridGeometry,
                          std::shared_ptr<CouplingManager> couplingManager,
                          std::shared_ptr<GridData> gridData,
                          const std::string& paramGroup = "")
    : ParentType(gridGeometry, paramGroup)
    , couplingManager_(couplingManager)
    {
        //read parameters from input file
        name_ = getParam<std::string>("Problem.Name") + "_1d_transport";
        hdThreshold = getParam<Scalar>("Oxygen.hdThreshold", 1e-3);
        tsoukiasKType_ = getParam<int>("Oxygen.TsoukiasKType", 1); // 1=constant, 2=Lucker, 3=Vadapalli
        K_floor = getParam<Scalar>("Oxygen.K_floor", 0.065);
        eps = getParam<Scalar>("Oxygen.eps", 0.01);

        wallThickness_ = getParam<Scalar>("VesselWall.Thickness", 1e-6); // m
        wallDiffCoeff_ = getParam<Scalar>("VesselWall.DiffusionCoefficientCapillaryWall", 8.73e-10)/wallThickness_; // cm/s
        solubilityWall_ = getParam<Scalar>("VesselWall.OxygenSolubility", 3.89e-5); // ml O2/(mmHg cm^3)
        dissRate_ = getParam<Scalar>("Oxygen.DissociationRate", 44.0); //s^-1  from Lücker
        OxygenMolarVolume_ = getParam<Scalar>("Oxygen.OxygenMolarVolume", 2.54e-2);
        OxygenBindingCapacity_ = getParam<Scalar>("Oxygen.MolarDensityHeme", 2.03e+1)*OxygenMolarVolume_;
        Beta_ = getParam<Scalar>("Oxygen.GouldBindingCapacity", 5.2e-1); // mL Oxygen/(mL RBC) from Gould
        //K_f = getParam<Scalar>("Oxygen.GouldForwardRate", 50.0); //s^-1 from Gould
        K_cell = getParam<Scalar>("Oxygen.TsoukiasMTC", 1e-4); //ml O_2 s^-1 Torr^-1 m^-2 from Vadapalli et al.
        OxygenSolubilityPlasma_ = getParam<Scalar>("Oxygen.OxygenSolubilityPlasma", 2.82e-5); // m^3 O2 /(mmHg m^3) Lücker
        OxygenSolubilityRBC_ = getParam<Scalar>("Oxygen.OxygenSolubilityRBC", 3.38e-5); // m^3 O2 /(mmHg m^3) Lücker
        HillExponent_ = getParam<Scalar>("Network.SpatialParams.HillExponent", 2.65);
        P50InRBC_ = getParam<Scalar>("Network.SpatialParams.P50InRBC", 47.9);

        // initial conditions
        InitialPlasmaPO2_ = getParam<Scalar>("Network.Initial.InitialPlasmaPO2", 40.0); // mmHg from Lücker
        InitialRBCPO2_ = getParam<Scalar>("Network.Initial.InitialRBCPO2", 90.0); // mmHg from Lücker
        InitialSaturationHb_ = getParam<Scalar>("Network.Initial.InitialHemoglobinSaturation", 0.9); //equilibrium with oxygen

        // boundary conditions
        inflowPlasmaPO2_ = getParam<Scalar>("Network.Boundaries.InflowPlasmaPO2", 40.0); // mmHg from Lücker
        inflowRBCPO2DA_ = getParam<Scalar>("Network.Boundaries.InflowRBCPO2DA", 0.761);
        inflowRBCPO2AV_ = getParam<Scalar>("Network.Boundaries.InflowRBCPO2AV", 0.347);

        // clearance at sides by diffusion
        // a boundaryMembraneCoefficient_ of zero means zero gradient / zero diffusive flux
        // we can still have advective transport
        farFieldConcentration_ = getParam<Scalar>("Network.Problem.FarFieldConcentration", 0.0); // mmol/l
        boundaryMembraneCoefficient_ = getParam<Scalar>("Network.Problem.BoundaryMembraneCoefficient", 0.0); // dimensionless

        const auto& gg = this->gridGeometry();
        const auto numElements = gg.gridView().size(0);
        boundaryFlags_.assign(numElements, 0);

        this->spatialParams().readGridParams(*gridData);
        setPressureForAllScvf_(*gridData);
    }

    // name (used for output)
    const std::string& name() const
    { return name_; }
    // [[/codeblock]]
    // initial conditions (called when setting initial solution)
    // convert concentration to mole fraction
    // [[codeblock]]
    PrimaryVariables initialAtPos(const GlobalPosition &globalPos) const
    { return PrimaryVariables({InitialPlasmaPO2_, InitialRBCPO2_, InitialSaturationHb_}); }
    // [[/codeblock]]
    /*!
     * \name Boundary conditions
     */
        // \{

        /*!
          * \brief Specifies which kind of boundary condition should be
          *        used for which equation on a given boundary segment.
          *
          * \param globalPos The global position
          */
    BoundaryTypes boundaryTypes(const Element &element, const SubControlVolumeFace& scvf) const
    {
        BoundaryTypes bcTypes;
        bcTypes.setAllNeumann();
        return bcTypes;
    }


        /*!
    * \brief Evaluate the boundary conditions for a neumann
    *        boundary segment.
    *
    * For this method, the \a priVars parameter stores the mass flux
    * in normal direction of each component. Negative values mean
    * influx.
    */
    template<class ElementVolumeVariables, class ElementFluxVarsCache>
    ResidualVector neumann(const Element& element,
                        const FVElementGeometry& fvGeometry,
                        const ElementVolumeVariables& elemVolVars,
                        const ElementFluxVarsCache& elemFluxVarsCache,
                        const SubControlVolumeFace& scvf) const
    {
        ResidualVector values(0.0);
        const auto volumeFlux = this->spatialParams().volumeFlux(element, fvGeometry, elemVolVars, scvf);
        const auto& volVars = elemVolVars[scvf.insideScvIdx()];
        // Ricava l'indice dell'elemento nella griglia
        //const auto elemIdx = scvf.insideScvIdx();

        // Controlla se la faccia è di bordo
        //if (scvf.boundary())
        //{
        //    if (volumeFlux > 0)        // outflow
        //        boundaryFlags_[elemIdx] = 1;
        //    else if (volumeFlux < 0)   // inflow
        //        boundaryFlags_[elemIdx] = -1;
        //}

        if (volumeFlux > 0) // outflow
        {
            values[0] = volumeFlux*volVars.OxygenPartialPressureInPlasma()*volVars.OxygenSolubilityPlasma()*(1-volVars.hematocrit())/(volVars.extrusionFactor());
            values[1] = volumeFlux*volVars.OxygenPartialPressureInRBC()*volVars.OxygenSolubilityRBC()*volVars.hematocrit()/(volVars.extrusionFactor());
            values[2] = volumeFlux*volVars.saturation()/(volVars.extrusionFactor());

            //const Scalar TotalOutflow = (values[0] + values[1] + volVars.hematocrit()*OxygenBindingCapacity_*values[2])*volVars.extrusionFactor();
            //std::cout << "\n  cv_index_outflow " << scvf.insideScvIdx() << "Total Outflow " << TotalOutflow <<" \n";
        }
        else // inflow
        {
            if (volVars.nkind()==2) //Descending artery (DA)
            {
                const auto inflowSatDA_ = Hill_Equation(HillExponent_, P50InRBC_, inflowRBCPO2DA_);
                values[0] = volumeFlux*inflowPlasmaPO2_*volVars.OxygenSolubilityPlasma()*(1-volVars.hematocrit())/(volVars.extrusionFactor());
                values[1] = volumeFlux*inflowRBCPO2DA_*volVars.OxygenSolubilityRBC()*volVars.hematocrit()/(volVars.extrusionFactor());
                values[2] = volumeFlux*inflowSatDA_/(volVars.extrusionFactor());
            }
            else if (volVars.nkind()==3) // Ascending vein (AV)
            {
                const auto inflowSatAV_ = Hill_Equation(HillExponent_, P50InRBC_, inflowRBCPO2AV_);
                values[0] = volumeFlux*inflowPlasmaPO2_*volVars.OxygenSolubilityPlasma()*(1-volVars.hematocrit())/(volVars.extrusionFactor());
                values[1] = volumeFlux*inflowRBCPO2AV_*volVars.OxygenSolubilityRBC()*volVars.hematocrit()/(volVars.extrusionFactor());
                values[2] = volumeFlux*inflowSatAV_/(volVars.extrusionFactor());
            }
            else if (volVars.nkind()==4)// Capillaries
            {
                //Select in spatialparams the distribution for the capillary inflow
                const auto InflowPRBC = volVars.InflowP_rbcCapillaries();
                const auto InflowS = Hill_Equation(HillExponent_, P50InRBC_, InflowPRBC);
                values[0] = volumeFlux*inflowPlasmaPO2_*volVars.OxygenSolubilityPlasma()*(1-volVars.hematocrit())/(volVars.extrusionFactor());
                values[1] = volumeFlux*InflowPRBC*volVars.OxygenSolubilityRBC()*volVars.hematocrit()/(volVars.extrusionFactor());
                values[2] = volumeFlux*InflowS/(volVars.extrusionFactor());
            }
            //const Scalar TotalInflow= -(values[0] + values[1] + volVars.hematocrit()*OxygenBindingCapacity_*values[2])*volVars.extrusionFactor();
            //std::cout << "\n  cv_index_inflow " << scvf.insideScvIdx() << " Total Inflow " << TotalInflow << " \n";
        }
        return values;
    }

    //Given th epartial pressure in RBCs returns the correspondent saturation for the given parameters n, P_50
    Scalar Hill_Equation(Scalar n, Scalar P50, Scalar P_rbc) const
    {
        return std::pow(P_rbc,n) / (std::pow(P_rbc,n) + std::pow(P50,n));
    }


    //
    // The point source implementation is symmetric to the implementation of the
    // tissue domain. This is important such that the coupling condition is implemented
    // in a mass-conservative way.
    //
    // [[codeblock]]
    // this is needed for the 1d-3d coupling (realized via point source interface)
    void addPointSources(std::vector<PointSource>& pointSources) const
    { pointSources = this->couplingManager().lowDimPointSources(); }

    // called for every point source (coupling term integration point)
    template<class ElementVolumeVariables>
    void pointSource(PointSource& source,
                     const Element& element,
                     const FVElementGeometry& fvGeometry,
                     const ElementVolumeVariables& elemVolVars,
                     const SubControlVolume& scv) const
    {
        ResidualVector values(0.0);
        // compute source at every integration point
        const Scalar pO21D = this->couplingManager().lowDimPriVars(source.id())[0];
        const Scalar pO23D = this->couplingManager().bulkPriVars(source.id())[0];
        //const Scalar pO2RBC1D = this->couplingManager().lowDimPriVars(source.id())[1];


        // get the segment radius (outer radius) --> lumen radius + 1um wall thickness (defined in spatial params)
        const Scalar radius = this->couplingManager().radius(source.id());
        //const auto volVars = elemVolVars[scv];
        //const Scalar hd = volVars.hematocrit();

        // diffusive flux across membrane
        auto transMembraneFlux = 2*M_PI*radius*wallDiffCoeff_*solubilityWall_*(pO23D - pO21D); //+ 0.9*2*hd*M_PI*radius*wallDiffCoeff_*solubilityWall_*(pO23D - pO2RBC1D);
        transMembraneFlux *= source.quadratureWeight()*source.integrationElement();
        //std::cout << "\n  pointsource " << " wallDiffCoeff " << wallDiffCoeff_ << " pO23D - pO21D " << pO23D - pO21D << " source " << transMembraneFlux << " MPI radius" << M_PI << radius << solubilityWall_ << "\n";
        values[0] = transMembraneFlux;
        //values[0] = 0;
        source = values;
        //source = 0;
    }

    // additional volumetric source term in mol/(s*m^3), i.e. metabolic consumption
    // positive value means production into blood, negative value means extraction from blood
    template<class ElementVolumeVariables>
    ResidualVector source(const Element &element,
                          const FVElementGeometry& fvGeometry,
                          const ElementVolumeVariables& elemVolVars,
                          const SubControlVolume &scv) const
    {
        // Clark reaction rate for a given pO2 and a hemoglobin saturation
        const auto volVars = elemVolVars[scv];
        ResidualVector source(0.0);
        const auto PO2_RBC = volVars.OxygenPartialPressureInRBC();
        const auto PO2_Plasma = volVars.OxygenPartialPressureInPlasma();
        const auto S = volVars.saturation();
        const auto hillCoeff = volVars.HillExponent();
        const auto P50 = volVars.P50InRBC();
        const auto H = volVars.hematocrit();
        const auto diam = volVars.capillary_diameter();
        const auto Surface_To_Volume_factor = 2.0 / (diam / 2.0);
        const auto ClarkRate = ClarkReactionRate(PO2_RBC, S, P50, dissRate_, hillCoeff);

        //To compute the Tsoukias term you can choose between 3 functions:
        //- constant value (K_cell) --> Oxygen.TsoukiasKType: 1
        //- Vadapalli function (K_Vad(S,H,diam)) --> Oxygen.TsoukiasKType: 2
        //- Lucker function (K_Luc(H,diam)) --> Oxygen.TsoukiasKType: 3
        //Accordingly to the functions described below

        Scalar K_tsoukias = 0.0;
        switch (tsoukiasKType_)
        {
            case 1: K_tsoukias = K_cell; break;
            case 2: K_tsoukias = K_Luc(H, diam); break;
            case 3: K_tsoukias = K_Vad(S, H, diam); break;
            default: DUNE_THROW(Dune::InvalidStateException, "Invalid Oxygen.TsoukiasKType = " << tsoukiasKType_ << ". Valid values: 1 (constant), 2 (Lucker), 3 (Vadapalli).");
        }

        //############################################
        //Nuovo tentativo
        //############################################
        // When H < hdThreshold, force P_RBC -> P_pl with large K
        // and switch off Clark (no RBCs, no oxygen binding)
        //if (H < hdThreshold)
        //    K_tsoukias = (diam / 2.0) / 2.0; // large value, e.g. 1.0

        //const Scalar ClarkRate_eff = (H < hdThreshold) ? 0.0 : ClarkRate;

        const auto TsoukiasRate = TsoukiasReactionRate(K_tsoukias, PO2_RBC, PO2_Plasma, Surface_To_Volume_factor);

        // Sources — same form always
        source[0] =  TsoukiasRate;
        source[1] =  OxygenBindingCapacity_ * H * ClarkRate - TsoukiasRate;
        source[2] = - ClarkRate;

        //############################################
        //Formulazione originale
        //############################################
        //const auto TsoukiasRate = TsoukiasReactionRate(K_tsoukias, PO2_RBC, PO2_Plasma, Surface_To_Volume_factor);

        //source[0] = 0.0 + TsoukiasRate; //plasma equation
        //source[1] = OxygenBindingCapacity_*H*ClarkRate - TsoukiasRate; //RBC equation
        //source[2] = 0.0 - ClarkRate;

        //############################################
        //Il metodo qui sotto funziona ma non è bilanciato siccome il termine degenerato
        // non ha unità consistenti con il resto
        //############################################
        //const auto TsoukiasRate = TsoukiasReactionRate(K_tsoukias, PO2_RBC, PO2_Plasma, Surface_To_Volume_factor);
        //const Scalar alpha = std::min(H / hdThreshold, 1.0); // 0 when Hd=0, 1 when Hd>=threshold

        // standard source
        //const Scalar s0_full = TsoukiasRate;
        //const Scalar s1_full = OxygenBindingCapacity_*H*ClarkRate - TsoukiasRate;
        //const Scalar s2_full = -ClarkRate;

        // source variation
        //const Scalar s1_deg = (PO2_Plasma - PO2_RBC);

        // blending
        //source[0] = alpha * s0_full;
        //source[1] = alpha * s1_full + (1.0 - alpha) * s1_deg;
        //source[2] = alpha * s2_full;

        return source;
    }

    //!Clark model
    // compute the reaction rate for a given pO2 and a hemoglobin saturation
    // f(P,S) in Lücker 2017 PhD thesis

    Scalar ClarkReactionRate(Scalar PO2, Scalar S, Scalar P50, Scalar dissRate, Scalar hillCoeff) const
    {
        const auto safeS = std::min(S, 1.0);
        return dissRate*(safeS - (1-safeS)*std::pow(PO2/P50, hillCoeff));
    }

    //!Gould model
    // compute a first-order reversible reaction describing the flux from RBCs to plasma inside the network

    Scalar GouldReaction(Scalar H, Scalar K_f, Scalar K_eq, Scalar C_RBC, Scalar C_pl) const
    {
        //std::cout << "\n  Gould " << " C_pl " << C_pl << " Kf " << K_f << " C_RBC-K_eq*C_pl " << C_RBC-K_eq*C_pl << " C_RBC " << C_RBC <<"\n";
        return H*K_f*(C_RBC-K_eq*C_pl);
    }

    //!Tsoukias model
    Scalar TsoukiasReactionRate(Scalar K_cell, Scalar P_RBC, Scalar P_pl, Scalar Surface_To_Volume_factor) const
    {
        return K_cell*Surface_To_Volume_factor*(P_RBC-P_pl);
    }

    //!Functions to compute Tsoukias term
    // Convert the values from Hd to Ht in order to use the formulas for the
    // mass transfer coefficient extrapolated from Vadapalli and Lucker
    Scalar conversionHdHt(Scalar H, Scalar diam) const
    {
        Scalar diam_mic; //vessel diameter in microns
        Scalar a;   // variable that depend only on the diameter
        Scalar Ht;  // tube hematocrit

        diam_mic = diam*1e6;  // the Pries' formula needs the diameter in um
        a = 1 + 1.7 * std::exp(-0.415*diam_mic) - 0.6 * std::exp(-0.011*diam_mic); // formula from Pries et al. 1990
        Ht = std::pow(H,2)*(1-a) + a*H;
        return Ht;
    }

    // Function that decribes the mass transfer coeffient as a function of H_t
    // extrapolated from data available form Luecker thesis
    Scalar K_Luc(Scalar H,Scalar diam) const
        {

            const Scalar lH = 0.4972249752229931;   // last available value of Ht from Lucker dataset

            Scalar Ht; // tube hematocrit
            Scalar k;   // final k
            Ht = conversionHdHt(H,diam); // the model works with Hd but Luecker presents the data in relation with Ht

            // it is necessary to add a point to the function extrapolated to garantee
            // that the oxygen exhange is null when Ht = 0
            //if (Ht == 0){
            //    k = 1e-4;
            //}
            //else
            if (Ht < lH){

                k =  - 394.354 * std::pow(Ht, 5)
                     + 380.475 * std::pow(Ht, 4)
                     - 132.173  * std::pow(Ht, 3)
                     + 36.737  * std::pow(Ht, 2)
                     + 1.804    * Ht
                     + 0.065;
            }
            else{

                //! First option: Set a constant value for H > lH
                // k =  - 394.354 * std::pow(lH, 5) + 380.475 * std::pow(lH, 4) - 132.173  * std::pow(lH, 3)
                // + 36.737  * std::pow(lH, 2) + 1.804 * lH + 0.065;

                //! Second option: Extend the function with the tangent line
                k = 6.8690 * Ht + 1.6518;

            }
            return k*1e-8;
        }

    // Function that decribes the mass transfer coeffient as a function of H_t and S
    // extrapolated from data available form Vadapalli et al. 2009
    Scalar K_Vad(Scalar S, Scalar H, Scalar diam) const
        {
            const Scalar k_min = 1e-4; // set a low threshold of k in order to avoid convergency problems
            Scalar Ht;  // tube hematocrit
            Scalar k;   // final k
            Scalar exponent;
            Ht = conversionHdHt(H,diam); // the model works with Hd but Luecker presents the data in relation with Ht

            exponent = -13.63 + 0.877*S + 0.971* std::pow(S,2) - 3.048*std::pow(S,3);
            k = std::exp(exponent)* (1 + 6.632e06*Ht - 8925498.038*S*Ht + 3345256.030*std::pow(S,2)*Ht + 4628384.157*std::pow(S,3)*Ht);

            // smooth max con floor = K_Luc minimum (0.065)
            k = 0.5 * (k + K_floor + std::sqrt((k - K_floor)*(k - K_floor) + eps*eps));

            return k * 1e-8;

            //if (k > k_min){
            //return k * 1e-08;
            //}
            //else{
            //    return k_min*1e-08;
            //}

            //if (Ht < hdThreshold){
            //    return 1e-4 * 1e-08;
            //}
            //else if (k > k_min){
            //    return k * 1e-08;
            //}
            //else{
            //    return k_min * 1e-08;
            //}


            // invece di if/else, usa una smooth max:
            //k = 0.5 * (k + threshold + std::sqrt((k - threshold)*(k - threshold) + 1e-6));
            //return k * 1e-8;
        }

    Scalar bloodPressureScvf(std::size_t scvfIndex) const
    {
        return bloodPressureScvf_[scvfIndex];
    }

    template<class IndexType, class SolutionVector, class GridVariables>
    Scalar TransMembraneFlux(IndexType element_index, const SolutionVector& sol, const GridVariables& gridVars)
    {
        ResidualVector source(0.0);
        Scalar final_value(0.0);

        const auto& gridView = this->gridGeometry().gridView();
        const auto& indexSet = gridView.indexSet();

        // Find element by index
        for (const auto& element : elements(gridView)) {
            if (indexSet.index(element) == element_index) {
                auto fvGeometry = localView(this->gridGeometry());
                fvGeometry.bindElement(element);

                auto elemVolVars = localView(gridVars.curGridVolVars());
                elemVolVars.bindElement(element, fvGeometry, sol);

                for (const auto& scv : scvs(fvGeometry))
                {
                    auto pointSources = this->scvPointSources(element, fvGeometry, elemVolVars, scv);
                    pointSources *= scv.volume()*elemVolVars[scv].extrusionFactor();
                    source += pointSources;
                }

                break; // done!
            }
        }
        final_value = source[0];
        return final_value;
    }

    template<class IndexType, class SolutionVector, class GridVariables>
    Scalar RBCPlasmaFlux(IndexType element_index, const SolutionVector& sol, const GridVariables& gridVars)
    {
        PrimaryVariables source(0.0);
        Scalar final_value(0.0);

        const auto& gridView = this->gridGeometry().gridView();
        const auto& indexSet = gridView.indexSet();

        for (const auto& element : elements(gridView)) {
            if (indexSet.index(element) == element_index) {
                auto fvGeometry = localView(this->gridGeometry());
                fvGeometry.bindElement(element);

                auto elemVolVars = localView(gridVars.curGridVolVars());
                elemVolVars.bindElement(element, fvGeometry, sol);

                for (auto&& scv : scvs(fvGeometry))
                {
                    auto sources = this->source(element, fvGeometry, elemVolVars, scv);
                    sources *= scv.volume()*elemVolVars[scv].extrusionFactor();
                    source += sources;
                }

                break;
            }
        }
        final_value = source[0];  // ONLY DIFFERENCE HERE! since [0] refers to the plasma,
        // and for plasma the only source is the flux coming from the RBC
        // (since the flux leaving to the tissue is a point source)
        return final_value;
    }

    template<class SolutionVector, class GridVariables>
    void computeBoundaryFlags(const SolutionVector& sol,
                              const GridVariables& gridVars)
    {
        // Assicurati che il vettore sia inizializzato
        const auto& gg = this->gridGeometry();
        const auto numElements = gg.gridView().size(0);
        boundaryFlags_.assign(numElements, -1000);

        // Loop su tutti gli elementi
        for (const auto& element : elements(gg.gridView()))
        {
            const auto elemIdx = gg.elementMapper().index(element);
            auto fvGeometry = localView(this->gridGeometry());
            fvGeometry.bindElement(element);

            auto elemVolVars = localView(gridVars.curGridVolVars());
            elemVolVars.bindElement(element, fvGeometry, sol);

            for (const auto& scvf : scvfs(fvGeometry))
            {
                if (scvf.boundary())
                {
                    const auto volumeFlux = this->spatialParams().volumeFlux(element, fvGeometry, elemVolVars, scvf);

                    if (volumeFlux > 0) //outflow
                        boundaryFlags_[elemIdx] = 1;
                    else if (volumeFlux < 0) //inflow
                        boundaryFlags_[elemIdx] = 0;
                }
            }
        }
    }

    const std::vector<Scalar>& getBoundaryFlags() const { return boundaryFlags_; }

    //! Called after every time step
    //! Output the total global exchange term
    //taken from oxygen model
    template<class SolutionVector, class GridVariables>
    void computeSourceIntegral(const SolutionVector& sol, const GridVariables& gridVars)
    {
        PrimaryVariables source(0.0);
        for (const auto& element : elements(this->gridGeometry().gridView()))
        {
            auto fvGeometry = localView(this->gridGeometry());
            fvGeometry.bindElement(element);

            auto elemVolVars = localView(gridVars.curGridVolVars());
            elemVolVars.bindElement(element, fvGeometry, sol);

            for (auto&& scv : scvs(fvGeometry))
            {
                auto pointSources = this->scvPointSources(element, fvGeometry, elemVolVars, scv);
                pointSources *= scv.volume()*elemVolVars[scv].extrusionFactor();
                source += pointSources;
            }
        }

        std::cout << "-- Vessel: Integral flux vessel->tissue: " << std::scientific << source << " (m^3/s)\n";
    }

        template<class SolutionVector, class GridVariables>
        void computeSolutionIntegral(const SolutionVector& sol, const GridVariables& gridVars)
        {
            PrimaryVariables source1(0.0);
            PrimaryVariables source2(0.0);
            PrimaryVariables source3(0.0);
            for (const auto& element : elements(this->gridGeometry().gridView()))
            {
                auto fvGeometry = localView(this->gridGeometry());
                fvGeometry.bindElement(element);

                auto elemVolVars = localView(gridVars.curGridVolVars());
                elemVolVars.bindElement(element, fvGeometry, sol);

                for (auto&& scv : scvs(fvGeometry))
                {
                    const auto volVars = elemVolVars[scv];
                    auto pointSources1 = volVars.OxygenPartialPressureInPlasma()*volVars.OxygenSolubilityPlasma()*(1 - volVars.hematocrit());
                    auto pointSources2 = volVars.OxygenPartialPressureInRBC()*volVars.OxygenSolubilityRBC()*volVars.hematocrit();
                    auto pointSources3 = volVars.hematocrit()*OxygenBindingCapacity_*volVars.saturation();
                    pointSources1 *= scv.volume()*volVars.extrusionFactor();
                    pointSources2 *= scv.volume()*volVars.extrusionFactor();
                    pointSources3 *= scv.volume()*volVars.extrusionFactor();
                    source1 += pointSources1;
                    source2 += pointSources2;
                    source3 += pointSources3;
                }
            }

            std::cout << "-- Vessel: Oxygen Amount (P_pl + P_rbc): " << std::scientific << source1 + source2 << " \n";
            std::cout << "-- Vessel: Oxygen Amount (S): " << std::scientific << source3 << " \n";
            std::cout << "-- Vessel: Total Oxygen Amount: " << std::scientific << source1 + source2 + source3 << " \n";
        }

        template<class SolutionVector, class GridVariables, class BloodFlowVector>
        void computeBoundaryOxygenFlux(const SolutionVector& sol, const GridVariables& gridVars, const BloodFlowVector& bloodFlow)
        {
            double totalBoundaryFlux_in = 0.0;
            double totalBoundaryFlux_out = 0.0;
            double totalBloodFlow_in = 0.0;
            double totalBloodFlow_out = 0.0;
            double totalBloodFlow_hd_in = 0.0;
            double totalBloodFlow_hd_out = 0.0;
            double totalBoundaryFlux_in_pl_rbc = 0.0;
            double totalBoundaryFlux_out_pl_rbc = 0.0;
            double totalBoundaryFlux_in_s = 0.0;
            double totalBoundaryFlux_out_s = 0.0;
            double Flow_Difference = 0.0;
            double BloodFlow_Difference = 0.0;
            double BloodFlow_Difference_hd = 0.0;
            double Oxygen_Consumed = 0.0;
            double Relative_Error = 0.0;
            double Relative_Error_bis = 0.0;
            PrimaryVariables source(0.0);

            for (const auto& element : elements(this->gridGeometry().gridView()))
            {
                // Setup geometria e variabili
                auto fvGeometry = localView(gridVars.gridGeometry());
                fvGeometry.bindElement(element);

                auto elemVolVars = localView(gridVars.curGridVolVars());
                elemVolVars.bindElement(element, fvGeometry, sol);

                for (auto&& scv : scvs(fvGeometry))
                {
                    auto pointSources = this->scvPointSources(element, fvGeometry, elemVolVars, scv);
                    pointSources *= scv.volume()*elemVolVars[scv].extrusionFactor();
                    source += pointSources;
                }

                // Verifica se l'elemento ha almeno un'interfaccia di bordo
                bool isOnBoundary = false;
                for (const auto& intersection : intersections(this->gridGeometry().gridView(), element))
                {
                    if (intersection.boundary())
                    {
                        isOnBoundary = true;
                        break;
                    }
                }

                if (!isOnBoundary)
                    continue; // salta se non è un elemento di bordo

                for (auto&& scvf : scvfs(fvGeometry))
                {
                    if (!scvf.boundary())
                        continue;

                    const auto& volVars = elemVolVars[scvf.insideScvIdx()];
                    const auto scvfIdx = scvf.index();  // indice globale del SCVF
                    double flow = bloodFlow[scvfIdx];  // blood flow associato a questo SCVF

                    double plasma = 0;
                    double rbc = 0;
                    double S = 0;

                    if (flow>0)
                    {
                        plasma =  volVars.OxygenPartialPressureInPlasma()*volVars.OxygenSolubilityPlasma()*(1 - volVars.hematocrit());
                        rbc = volVars.OxygenPartialPressureInRBC()*volVars.OxygenSolubilityRBC()*volVars.hematocrit();
                        S = OxygenBindingCapacity_*volVars.saturation()*volVars.hematocrit();
                        totalBoundaryFlux_out += flow * (plasma + rbc + S);
                        totalBoundaryFlux_out_pl_rbc += flow * (plasma + rbc);
                        totalBoundaryFlux_out_s += flow * S;
                        totalBloodFlow_hd_out += flow * volVars.hematocrit();
                        totalBloodFlow_out += flow;
                    }
                    else
                    {
                        plasma =  inflowPlasmaPO2_*volVars.OxygenSolubilityPlasma()*(1 - volVars.hematocrit());
                        if (volVars.nkind()==2) // Descending artery (DA)
                        {
                            rbc = inflowRBCPO2DA_*volVars.OxygenSolubilityRBC()*volVars.hematocrit();
                            inflowSatDA_ = Hill_Equation(HillExponent_, P50InRBC_, inflowRBCPO2DA_);
                            S = inflowSatDA_*OxygenBindingCapacity_*volVars.hematocrit();
                        }
                        else if (volVars.nkind()==3) // Ascending vein (AV)
                        {
                            rbc = inflowRBCPO2AV_*volVars.OxygenSolubilityRBC()*volVars.hematocrit();
                            inflowSatAV_ = Hill_Equation(HillExponent_, P50InRBC_, inflowRBCPO2AV_);
                            S = inflowSatAV_*OxygenBindingCapacity_*volVars.hematocrit();
                        }
                        else if (volVars.nkind()==4)// Capillaries
                        {
                            const auto InflowS = Hill_Equation(HillExponent_, P50InRBC_, volVars.InflowP_rbcCapillaries());
                            rbc = volVars.InflowP_rbcCapillaries()*volVars.OxygenSolubilityRBC()*volVars.hematocrit();
                            S = InflowS*OxygenBindingCapacity_*volVars.hematocrit();
                        }
                        totalBoundaryFlux_in += -flow * (plasma + rbc + S);
                        totalBoundaryFlux_in_pl_rbc += -flow * (plasma + rbc);
                        totalBoundaryFlux_in_s += -flow * S;
                        totalBloodFlow_hd_in += -flow * volVars.hematocrit();
                        totalBloodFlow_in += -flow;
                    }
                }
            }
            Flow_Difference = totalBoundaryFlux_in-totalBoundaryFlux_out;
            BloodFlow_Difference_hd = abs(totalBloodFlow_hd_in-totalBloodFlow_hd_out);
            BloodFlow_Difference = abs(totalBloodFlow_in-totalBloodFlow_out);
            Oxygen_Consumed = - source[0];
            Relative_Error = abs(Flow_Difference)/Oxygen_Consumed;
            Relative_Error_bis = abs(Flow_Difference-Oxygen_Consumed)/Oxygen_Consumed;
            std::cout << "-- Total boundary oxygen flux out: " << std::scientific << totalBoundaryFlux_out << "\n";
            std::cout << "-- Total boundary oxygen flux in: " << std::scientific << totalBoundaryFlux_in << "\n";
            std::cout << "-- Total boundary oxygen flux out_pl_prbc: " << std::scientific << totalBoundaryFlux_out_pl_rbc << "\n";
            std::cout << "-- Total boundary oxygen flux in_pl_prbc: " << std::scientific << totalBoundaryFlux_in_pl_rbc << "\n";
            std::cout << "-- Total boundary oxygen flux out_S: " << std::scientific << totalBoundaryFlux_out_s << "\n";
            std::cout << "-- Total boundary oxygen flux in_S: " << std::scientific << totalBoundaryFlux_in_s << "\n";
            std::cout << "-- Flow Difference: " << std::scientific << Flow_Difference << "\n";
            std::cout << "-- Blood Flow (hd) Relative Error: " << std::scientific << BloodFlow_Difference_hd/totalBloodFlow_hd_out << "\n";
            std::cout << "-- Blood Flow Relative Error: " << std::scientific << BloodFlow_Difference/totalBloodFlow_out << "\n";
            std::cout << "-- Relative Error (Flow Difference/consumed oxygen): " << std::scientific << Relative_Error << "\n";
            std::cout << "-- Relative Error ((Flow Difference-consumed oxygen)/consumed oxygen): " << std::scientific << Relative_Error_bis << "\n";
            std::cout << "-- Relative Error ((Flow Difference-consumed oxygen)/totalBoundaryFlux_in): " << std::scientific << abs(Flow_Difference-Oxygen_Consumed)/totalBoundaryFlux_in << "\n";

        }

        // [[/codeblock]]
// [[details]] coupling manager function and internal variables (visibility: private)
// [[codeblock]]
    // The coupling manager
    const CouplingManager& couplingManager() const
    { return *couplingManager_; }

private:
        template<class GridData>
        void setPressureForAllScvf_(const GridData& gridData)
        {
            const auto& gg = this->gridGeometry();
            bloodPressureScvf_.resize(gg.numScvf(), std::numeric_limits<Scalar>::quiet_NaN());
            auto fvGeometry = localView(gg);
            for (const auto& element : elements(gg.gridView()))
            {
                fvGeometry.bindElement(element);
                for (const auto& intersection : intersections(gg.gridView(), element))
                {
                    // go up to the 0 level vertex
                    auto level0element = intersection.inside();
                    while (level0element.hasFather())
                        level0element = level0element.father();
                        for (const auto& scvf : scvfs(fvGeometry))
                            {
                                if (Dune::FloatCmp::eq(scvf.unitOuterNormal() * intersection.centerUnitOuterNormal(), 1.0, 1e-7))
                                {
                                    const auto vertex = level0element.template subEntity<dim>(intersection.indexInInside());
                                    bloodPressureScvf_[scvf.index()] = gridData.parameters(vertex)[0];
                                }
                            }
                }
            }
        }

    std::string name_;

    // parameters
    int tsoukiasKType_;
    std::vector<Scalar> bloodPressureScvf_, boundaryFlags_;
    Scalar K_floor, eps, initialNetworkConcentration_, hdThreshold, wallDiffCoeff_, solubilityWall_, wallThickness_, dissRate_, OxygenBindingCapacity_, OxygenMolarVolume_, Beta_, K_f, K_cell;
    Scalar farFieldConcentration_, InitialPlasmaPO2_, InitialRBCPO2_, InitialSaturationHb_, inflowPlasmaPO2_, inflowRBCPO2_, inflowSatDA_, inflowSatAV_, inflowRBCPO2DA_, inflowRBCPO2AV_;
    Scalar boundaryMembraneCoefficient_, inflowSaturationHb_, Surface_To_Volume_factor, OxygenSolubilityPlasma_, OxygenSolubilityRBC_;
    Scalar P50InRBC_, HillExponent_;

    std::shared_ptr<CouplingManager> couplingManager_;

};

} //end namespace Dumux
// [[/codeblock]]
// [[/details]]
// [[/content]]
#endif
