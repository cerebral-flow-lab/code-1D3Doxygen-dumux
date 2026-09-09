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

#ifndef DUMUX_NETWORK_TISSUE_SPATIAL_PARAMS_HH
#define DUMUX_NETWORK_TISSUE_SPATIAL_PARAMS_HH

// # Spatial parameters (`spatialparams.hh`)
//
// This file contains the __Spatial parameter classes__ for each of the
// sub-problems. This header implements two classes: `TissueSpatialParams`
// and `NetworkSpatialParams`.
//
// [[content]]
//
// ### Include headers
//
#include <dune/common/fvector.hh>
#include <dumux/common/parameters.hh>
#include <dumux/porousmediumflow/properties.hh>
#include <dumux/porousmediumflow/fvspatialparams1p.hh>
#include <random> //to extract random numbers from gaussian distribution
//
// # The `TissueSpatialParams` class
//
// The tissue spatial parameter are relatively simple.
// All parameters are constant and are configured via the configuration file.
// This means the parameters can be changed at runtime (after compilation).
//
// [[codeblock]]
namespace Dumux {
template<class FVGridGeometry, class Scalar>
class TissueSpatialParams
: public FVPorousMediumFlowSpatialParamsOneP<FVGridGeometry, Scalar, TissueSpatialParams<FVGridGeometry, Scalar>>
{
// [[/codeblock]]
// [[details]] alias definitions
// [[codeblock]]
    using ThisType = TissueSpatialParams<FVGridGeometry, Scalar>;
    using ParentType = FVPorousMediumFlowSpatialParamsOneP<FVGridGeometry, Scalar, ThisType>;
    using GridView = typename FVGridGeometry::GridView;
    using FVElementGeometry = typename FVGridGeometry::LocalView;
    using SubControlVolume = typename FVGridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename FVGridGeometry::SubControlVolumeFace;
    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
// [[/codeblock]]
// [[/details]] alias definitions
    //
    // We read parameter from the configuration file. In this case
    // all parameters are constants and are configurable at runtime
    // through the configuration file.
    //
    // [[codeblock]]
public:
    TissueSpatialParams(std::shared_ptr<const FVGridGeometry> fvGridGeometry)
    : ParentType(fvGridGeometry), distance_(fvGridGeometry->gridView().size(0), 0.0),
    x_coord(fvGridGeometry->gridView().size(0), 0.0), y_coord(fvGridGeometry->gridView().size(0), 0.0), z_coord(fvGridGeometry->gridView().size(0), 0.0)
    {
        porosity_ = getParam<Scalar>("Tissue.SpatialParams.Porosity");
        fluidDensity_ = getParam<Scalar>("Fluid.LiquidDensity", 1000);
        fluidMolarMass_ = getParam<Scalar>("Fluid.AverageMolarMass", 0.018);
        membraneDiffusionFactor_ = getParam<Scalar>("Tracer.MembraneDiffusionFactor", 1e4); // 1/m

        oxygenConsumption_ = getParam<Scalar>("Tissue.Problem.OxygenConsumption", 1e-3); // m^3/m^3/s
        OxygenSolubilityTissue_ = getParam<Scalar>("Oxygen.OxygenSolubilityTissue", 3.89e-5); //(from Lücker)

        //diffusiveVolumeFraction_.resize(fvGridGeometry->gridView().size(0), 1.0);

        for (const auto& element : elements(fvGridGeometry->gridView()))
        {
            const auto eIdx = fvGridGeometry->elementMapper().index(element);
            const auto globalPos = element.geometry().center();
            distance_[eIdx] = std::sqrt(std::pow(globalPos[0] - 100e-6, 2) + std::pow(globalPos[1] - 100e-6, 2) + std::pow(globalPos[2] - 100e-6, 2));
            x_coord[eIdx]=globalPos[0];
            y_coord[eIdx]=globalPos[1];
            z_coord[eIdx]=globalPos[2];
        }
    }

    // porosity of the tissue
    Scalar porosityAtPos(const GlobalPosition& globalPos) const
    { return porosity_; }
    // [[/codeblock]]
    //
    // The volume flux (interstitial fluid flow) is zero
    // because we assume no relevant advection takes place.
    //
    // [[codeblock]]
    template<class ElementVolumeVariables>
    Scalar volumeFlux(const Element &element,
                      const FVElementGeometry& fvGeometry,
                      const ElementVolumeVariables& elemVolVars,
                      const SubControlVolumeFace& scvf) const
    {
        return 0.0;
    }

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
    //            diffusiveVolumeFraction_[eIdx] = 1e-5;
    //    }
    //}

    // [[/codeblock]]
    //
    // The following interfaces are needed by the (relatively general)
    // tracer model to compute the fluid state and the variables needed
    // to evaluate the discrete model equation in the local residual.
    // The constant temperature is needed for isothermal problem since
    // some interfaces (generic material interfaces) sometimes require temperature
    // as input. However, this does not mean that this temperature is in
    // fact used.
    //
    // [[details]] fluid density, molar mass, temperature and private variables
    // [[codeblock]]
    // fluid density
    Scalar fluidDensity(const Element& element, const SubControlVolume& scv) const
    { return fluidDensity_; }

    // The membrane diffusion factor (1/m) to be multiplied with the free diffusion coefficient
    Scalar membraneFactor(std::size_t) const
    { return membraneDiffusionFactor_; }

    // fluid molar mass
    Scalar fluidMolarMass(const Element& element, const SubControlVolume& scv) const
    { return fluidMolarMass_; }

    Scalar OxygenMolarDensity() const
    { return fluidDensity_/fluidMolarMass_; }

    Scalar OxygenSolubilityTissue() const
    { return OxygenSolubilityTissue_; }

    Scalar OxygenConsumption() const
    { return oxygenConsumption_; }

    // This unused here but a required interface for isothermal problems
    // passed to fluid property interfaces that may in general depend on temperature
    Scalar temperature() const
    { return 273.15 + 37.0; }

    // Get the distance from the central axis of the cuboid
    const std::vector<Scalar>& distance() const
    { return distance_; }

    // Get the x coordinate of the cell center
    const std::vector<Scalar>& x() const
    { return x_coord; }

    // Get the y coordinate of the cell center
    const std::vector<Scalar>& y() const
    { return y_coord; }

    // Get the x coordinate of the cell center
    const std::vector<Scalar>& z() const
    { return z_coord; }

private:
    Scalar porosity_, membraneDiffusionFactor_, oxygenConsumption_;
    Scalar fluidDensity_, fluidMolarMass_, OxygenSolubilityTissue_;
    std::vector<Scalar> distance_, x_coord, y_coord, z_coord ;
    //std::vector<Scalar> diffusiveVolumeFraction_;
};
//[[/codeblock]]
//[[/details]]
//
// # The `NetworkSpatialParams` class
//
// The network parameters contain two additional interfaces.
// First, the parameters from the grid are read in `readGridParams`
// called by the problem class that stores an owning point to the
// spatial parameters object. Second, the `extrusionFactor` interface
// is used to implement extrusion of a line to a cylinder by multiplying
// all areas with the cross-sectional area. Since the cross-sectional
// are depends on the radius this is a spatially-varying parameter.
// `extrusionFactor` always exists as a member function of the base class
// `FVPorousMediumFlowSpatialParamsOneP` and defaults to $`1.0`$ (no extrusion).
//
// [[codeblock]]
template<class GridGeometry, class Scalar>
class NetworkSpatialParams
: public FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, NetworkSpatialParams<GridGeometry, Scalar>>
{
    // [[/codeblock]]
    //
    // [[details]] alias definitions
    // [[codeblock]]
    using ThisType = NetworkSpatialParams<GridGeometry, Scalar>;
    using ParentType = FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, ThisType>;
    using GridView = typename GridGeometry::GridView;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
    static constexpr int dimWorld = GridView::dimensionworld;
    static constexpr int dim = GridView::dimension;
    // [[/codeblock]]
    // [[/details]]
    //
    // In the constructor, read several parameters from the configuration file
    // [[codeblock]]
public:
    NetworkSpatialParams(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry), distance_(gridGeometry->gridView().size(0), 0.0),
      x_coord(gridGeometry->gridView().size(0), 0.0), y_coord(gridGeometry->gridView().size(0), 0.0), z_coord(gridGeometry->gridView().size(0), 0.0)
    {
        fluidDensity_ = getParam<Scalar>("Fluid.LiquidDensity", 1000);
        fluidMolarMass_ = getParam<Scalar>("Fluid.AverageMolarMass", 0.018);

        P50InRBC_= getParam<Scalar>("Network.SpatialParams.P50InRBC", 47.9); //mmHg (from Lücker)
        HillExponent_ = getParam<Scalar>("Network.SpatialParams.HillExponent", 2.64); //(from Lücker)
        OxygenSolubilityPlasma_ = getParam<Scalar>("Oxygen.OxygenSolubilityPlasma", 2.82e-5); //(from Lücker)
        OxygenSolubilityRBC_ = getParam<Scalar>("Oxygen.OxygenSolubilityRBC", 3.38e-5); //(from Lücker)
        OxygenSolubilityTissue_ = getParam<Scalar>("Oxygen.OxygenSolubilityTissue", 3.89e-5); //(from Lücker)


        for (const auto& element : elements(gridGeometry->gridView()))
        {
            const auto eIdx = gridGeometry->elementMapper().index(element);
            const auto globalPos = element.geometry().center();
            // distance_[eIdx] = std::sqrt(std::pow(globalPos[0] - 100e-6, 2) + std::pow(globalPos[1] - 100e-6, 2) + std::pow(globalPos[2] - 100e-6, 2));
            distance_[eIdx] = std::sqrt(std::pow(globalPos[0] - 200e-6, 2) + std::pow(globalPos[1] - 200e-6, 2) + std::pow(globalPos[2] - 200e-6, 2));
            x_coord[eIdx]=globalPos[0];
            y_coord[eIdx]=globalPos[1];
            z_coord[eIdx]=globalPos[2];
        }
    }
    // [[/codeblock]]
    //
    // Some interface functions that can be used, for example, in the problem class, to
    // access spatial parameter. The interface `radius` is required by the 1D-3D coupling
    // manager and is used to create the integration points for the coupling term
    //
    // [[codeblock]]
    // this is used in the coupling so we use the outer radius of the network
    Scalar radius(std::size_t eIdxGlobal) const
    { return outerRadius_[eIdxGlobal];}

    // the vessel radius (as given in the grid data)
    Scalar vesselRadius(std::size_t eIdxGlobal) const
    { return vesselRadius_[eIdxGlobal];}

    Scalar vesselDiameter(std::size_t eIdxGlobal) const
    { return vesselDiameter_[eIdxGlobal];}

    // the hematocrit (as given in the grid data)
    Scalar tube_hematocrit(std::size_t eIdxGlobal) const
    { return tube_hematocrit_[eIdxGlobal];}

    // the discharge hematocrit (computed from tube)
    //Scalar compute_discharge_hematocrit(std::size_t eIdxGlobal) const
    //    {
    //        const auto ht = tube_hematocrit(eIdxGlobal);  // Tube haematocrit
    //        const auto diameter_um = 1.e6 * vesselDiameter_[eIdxGlobal];  // Vessel diameter in micro meters
    //        using std::exp;
    //        auto x_tmp = 1. + 1.7 * exp(-0.35 * diameter_um) - 0.6 * exp(-0.01 * diameter_um);
    //        auto x_bound = x_tmp;
    //        if (x_tmp > 0.99) // Bound x to values < 1. Equation in paper is only valid for x < 1.
    //            x_bound = 0.99;
    //        using std::sqrt;
    //        auto hd = -x_bound / (2 - 2 * x_bound) + sqrt( (x_bound / (2 - 2 * x_bound)) * (x_bound / (2 - 2 * x_bound)) + ht / (1 - x_bound));
    //        if (hd > 0.99)
    //            hd = 0.99;
    //        return hd;
    //    }

    // the hd hematocrit (as given in the grid data)
    Scalar Grid_Discharge_hematocrit(std::size_t eIdxGlobal) const
    { return Grid_Discharge_hematocrit_[eIdxGlobal];}

    // the nkind (as given in the grid data)
    Scalar Nkind(std::size_t eIdxGlobal) const
    { return nkind_[eIdxGlobal];}

    // the inflow P_rbc for capillaries extracted from Gaussian Distribution with stddev=10
    // and mean from Lyons2016 depending on hematocrit range (computed in the grid data)
    Scalar InflowP_rbcCapillaries(std::size_t eIdxGlobal) const
    { return InflowP_rbcCapillaries_[eIdxGlobal];}

    // The blood volume flux (m^3/s)
    Scalar volumeFlux(std::size_t scvfIndex) const
    { return volumeFluxes_[scvfIndex]; }


    // All space is available for flow
    Scalar porosityAtPos(const GlobalPosition& globalPos) const
    { return 1.0; }

    // This unused here but a required interface for isothermal problems
    // passed to fluid property interfaces that may in general depend on temperature
    Scalar temperature() const
    { return 273.15 + 37.0; }

    // fluid density
    Scalar fluidDensity(const Element& element, const SubControlVolume& scv) const
    { return fluidDensity_; }

    // fluid molar mass
    Scalar fluidMolarMass(const Element& element, const SubControlVolume& scv) const
    { return fluidMolarMass_; }
    // [[/codeblock]]

    Scalar OxygenMolarDensity() const
    { return fluidDensity_/fluidMolarMass_; }

    Scalar P50InRBC() const
    { return P50InRBC_; }

    Scalar HillExponent() const
    { return HillExponent_; }

    Scalar OxygenSolubilityPlasma() const
    { return OxygenSolubilityPlasma_; }

    Scalar OxygenSolubilityRBC() const
    { return OxygenSolubilityRBC_; }

    Scalar OxygenSolubilityTissue() const
    { return OxygenSolubilityTissue_; }

    // Cross-sectional area of network (computed via vessel lumen cross-sectional area)
    // [[codeblock]]
    template<class ElementSolution>
    Scalar extrusionFactor(const Element& element,
                           const SubControlVolume& scv,
                           const ElementSolution& elemSol) const
    {
        const auto eIdx = this->gridGeometry().elementMapper().index(element);
        const auto lumenRadius = vesselRadius(eIdx);
        return M_PI*lumenRadius*lumenRadius;
    }
    // [[/codeblock]]
    //
    // The following interface functions are used in the `main.cc` file
    // for VTK output. For visualization in ParaView, it is nice to
    // write out the vessel radius for ParaView's `Tube` filter.
    //
    // [[codeblock]]
    // Get the vessel lumen radii for output
    const std::vector<Scalar>& getVesselRadii() const
    { return vesselRadius_; }

    const std::vector<Scalar>& getVesselDiameter() const
    { return vesselDiameter_; }

    const std::vector<Scalar>& getFlowRate() const
    { return flowrate_; }

    // Get the index for output
    const std::vector<Scalar>& getIndex() const
    { return index_dgf_; }

    const std::vector<Scalar>& getRBCVelocity() const
    { return rbc_velocity_; }

    // Get the nkind for output
    const std::vector<Scalar>& getNkind() const
    { return nkind_; }

    // Get the InflowP_rbcCapillaries for output
    const std::vector<Scalar>& getInflowP_rbcCapillaries() const
    { return InflowP_rbcCapillaries_; }

    // Get the connectivities for output
    const std::vector<Scalar>& getConnectivities_0() const
    { return connectivity_0; }

    const std::vector<Scalar>& getConnectivities_1() const
    { return connectivity_1; }

    const std::vector<Scalar>& getGeneration() const
    { return generation; }

    const std::vector<Scalar>& getAV_factor() const
    { return AV_factor; }

    // Get qxhd for output
    const std::vector<Scalar>& getQxHD() const
    { return QxHD_; }

    // Get the hematocrit for output
    //const std::vector<Scalar>& getTubeHematocrit() const
    //{ return tube_hematocrit_; }

    // Get the hematocrit for output
    const std::vector<Scalar>& getDischargeHematocrit() const
    { return Grid_Discharge_hematocrit_;
        //return discharge_hematocrit_;
    }

    // Get vessel segment length (for post-processing)
    const std::vector<Scalar>& getVesselSegmentLengths() const
    { return vesselSegmentLength_; }

    // Get the outer radii for output
    const std::vector<Scalar>& getOuterRadii() const
    { return outerRadius_; }

    const std::vector<Scalar>& getBloodPressure() const
    { return BloodPressure_; }

    const std::vector<Scalar>& getBoundaryPressure() const
    { return BoundaryPressure_; }
    // [[/codeblock]]

    // Get the distance from the central axis of the cuboid
    const std::vector<Scalar>& distance() const
    { return distance_; }

    // Get the x coordinate of the cell center
    const std::vector<Scalar>& x() const
    { return x_coord; }

    // Get the y coordinate of the cell center
    const std::vector<Scalar>& y() const
    { return y_coord; }

    // Get the x coordinate of the cell center
    const std::vector<Scalar>& z() const
    { return z_coord; }


    // Read params from dgf
    // the grid file contains the vessel radius for each element
    // [[codeblock]]
    template<class GridData>
    void readGridParams(const GridData& gridData)
    {
        const auto& gg = this->gridGeometry();
        const auto numElements = gg.gridView().size(0);
        vesselRadius_.resize(numElements);
        vesselDiameter_.resize(numElements);
        // the vessel segment length
        vesselSegmentLength_.resize(numElements);
        // outer radius including layers outside lumen that are considered part of the membrane
        outerRadius_.resize(numElements);
        index_dgf_.resize(numElements);
        //tube_hematocrit_.resize(numElements);
        flowrate_.resize(numElements);
        //discharge_hematocrit_.resize(numElements);
        Grid_Discharge_hematocrit_.resize(numElements);
        rbc_velocity_.resize(numElements);
        nkind_.resize(numElements);
        connectivity_0.resize(numElements);
        connectivity_1.resize(numElements);
        generation.resize(numElements);
        AV_factor.resize(numElements);
        QxHD_.resize(numElements);
        InflowP_rbcCapillaries_.resize(numElements);
        BloodPressure_.resize(gg.gridView().size(dim));
        BoundaryPressure_.resize(gg.gridView().size(dim));

        for (const auto& vertex : vertices(gg.gridView()))
        {
            const auto vIdx = gg.vertexMapper().index(vertex);
            BloodPressure_[vIdx] = gridData.parameters(vertex)[0];
            BoundaryPressure_[vIdx] = gridData.parameters(vertex)[0];
        }
        // The grid view is a leafGridView. Parameters are only set on level 0.
        // Elements have to inherit spatial parameters from their father.
        for (const auto& element : elements(gg.gridView()))
        {
            auto level0element = element;
            while (level0element.hasFather())
                level0element = level0element.father();

            const auto eIdx = gg.elementMapper().index(element);
            vesselRadius_[eIdx] = gridData.parameters(level0element)[0];
            vesselDiameter_[eIdx] = gridData.parameters(level0element)[1];
            vesselSegmentLength_[eIdx] = element.geometry().volume();
            index_dgf_[eIdx] = gridData.parameters(level0element)[2];
            //tube_hematocrit_[eIdx] = gridData.parameters(level0element)[3];
            //discharge_hematocrit_[eIdx] = compute_discharge_hematocrit(eIdx);
            QxHD_[eIdx] = abs(gridData.parameters(level0element)[4]*gridData.parameters(level0element)[3]);
            //if (gridData.parameters(level0element)[4]< 1e-18)
            //    flowrate_[eIdx] = 1e-18;
            //else
            flowrate_[eIdx] = gridData.parameters(level0element)[4];
            Grid_Discharge_hematocrit_[eIdx] = gridData.parameters(level0element)[3];
            rbc_velocity_[eIdx] = gridData.parameters(level0element)[5];
            nkind_[eIdx] = gridData.parameters(level0element)[6];
            AV_factor[eIdx] = gridData.parameters(level0element)[7];
            generation[eIdx] = gridData.parameters(level0element)[8];
            connectivity_0[eIdx] = gridData.parameters(level0element)[9];
            connectivity_1[eIdx] = gridData.parameters(level0element)[10];

            //Assigns a P_rbc inflow (only for the elements on the boundaries)
            //The choice is between the 2 functions:
            // CapillaryInflowGaussianDistribution_Lyons2016 and CapillaryInflowDistribution_Lyons2016 defined below
            InflowP_rbcCapillaries_[eIdx] = -1;
            for (const auto& intersection : intersections(gg.gridView(), element))
            {
                if (intersection.boundary())
                {
                    InflowP_rbcCapillaries_[eIdx] =  CapillaryInflowDistribution_Lyons2016(Grid_Discharge_hematocrit_[eIdx]);
                    //InflowP_rbcCapillaries_[eIdx] =  25;
                    break;
                }
                else
                    BoundaryPressure_[gg.vertexMapper().subIndex(element, intersection.indexInInside(), dim)] = -1;
            }
        }

        // outer radius adding endothelium and basement membrane
        for (std::size_t eIdx = 0; eIdx < gg.gridView().size(0); ++eIdx)
        {
            outerRadius_[eIdx] = vesselRadius_[eIdx]+1e-6;
        }
    }

    //Assigns a random P_rbc inflow extracted from a gaussian distribution
    // which mean depends on the hematocrit range (following the datas from Lyons2016)
    Scalar CapillaryInflowGaussianDistribution_Lyons2016(Scalar H) const
    {
        Scalar mean = 0.0;
        const auto std_dev = 10.0;
        if (H<=0.2)
            mean= 48;
        else if (H<=0.4)
            mean= 59;
        else if (H<=0.6)
            mean= 66;
        else
            mean= 70;

        // Generator of random numbers with normal distribution
        //static std::mt19937 gen(42); // to use to fix the random seed of the generator
        static std::random_device rd;
        static std::mt19937 gen(rd());
        std::normal_distribution<> dist(mean, std_dev);

        return dist(gen);
    }

    //Assigns a specific P_rbc inflow depending on the hematocrit range (following the datas from Lyons2016)
    Scalar CapillaryInflowDistribution_Lyons2016(Scalar H) const
    {
        if (H<=0.2)
            return 48;
        else if (H<=0.4)
            return 59;
        else if (H<=0.6)
            return 66;
        else
            return 70;
    }
    // [[/codeblock]]
    //
    // The blood volume flux for each (sub)-control-volume face
    // is provided from the outside (from a blood-flow solver).
    // The advection-diffusion model requires a volume flux
    // at each (sub)-control-volume face. In case, for example,
    // a velocity field is given instead, volume fluxes can be
    // computed using the normal vector `scvf.unitOuterNormal()`
    // of the (sub)-control-volume face.
    //
    // [[codeblock]]
    // set the volume fluxes computed by a blood flow model

    void setVolumeFluxes(const std::vector<Scalar>& fluxes)
        { volumeFluxes_ = fluxes; }


    ///ATTENTION:
    /// Here is defined the volume flux passed directly to the AdvectionType in m3/s
    /// In our case StationaryVelocityField
    template<class ElementVolumeVariables>
    Scalar volumeFlux(const Element &element,
                      const FVElementGeometry& fvGeometry,
                      const ElementVolumeVariables& elemVolVars,
                      const SubControlVolumeFace& scvf) const
    {
        assert(!volumeFluxes_.empty());
        //if(scvf.insideScvIdx()>25878 & scvf.insideScvIdx()<26064)
        //    std::cout << "indice scvf " << scvf.index() << "indice element " << scvf.insideScvIdx() << "flux " << volumeFluxes_[scvf.index()] << " ";
        return volumeFluxes_[scvf.index()];
    }




    // [[/codeblock]]
    //
// [[details]] private member variables
// [[codeblock]]
private:
    Scalar porosity_, OxygenSolubilityPlasma_, OxygenSolubilityRBC_, OxygenSolubilityTissue_;
    Scalar fluidDensity_, fluidMolarMass_, P50InRBC_, HillExponent_;
    std::vector<GlobalPosition> orientation_;
    std::vector<Scalar> vesselRadius_, QxHD_;
    std::vector<Scalar> vesselSegmentLength_;
    std::vector<Scalar> index_dgf_, tube_hematocrit_, vesselDiameter_, flowrate_, discharge_hematocrit_, Grid_Discharge_hematocrit_, rbc_velocity_;
    std::vector<Scalar> outerRadius_;
    std::vector<Scalar> volumeFluxes_, nkind_, connectivity_0, connectivity_1, InflowP_rbcCapillaries_, AV_factor, generation;
    std::vector<Scalar> distance_, x_coord, y_coord, z_coord, Volume_prova, BloodPressure_, BoundaryPressure_;
};

} // end namespace Dumux
// [[/codeblock]]
// [[/details]]
// [[/content]]
#endif
