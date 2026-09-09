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
/*!
 * \file
 * \author Gaia Stievano
 * \ingroup Microcirculation
 * \brief Quantities required by the oxygen model in a control volume.
 */
#ifndef DUMUX_MICROCIRCULATION_EMBEDDED_TISSUE_OXYGEN_VOLUME_VARIABLES_HH
#define DUMUX_MICROCIRCULATION_EMBEDDED_TISSUE_OXYGEN_VOLUME_VARIABLES_HH

#include <array>
#include <cmath>
#include <type_traits>

#include <dune/common/std/type_traits.hh>
#include <dumux/porousmediumflow/volumevariables.hh>
#include <dumux/material/solidstates/updatesolidvolumefractions.hh>

namespace Dumux {
    template <class Traits>
    class EmbeddedOxygenVolumeVariables
            : public PorousMediumFlowVolumeVariables<Traits>
    {
        using ParentType = PorousMediumFlowVolumeVariables<Traits>;
        using Scalar = typename Traits::PrimaryVariables::value_type;

    public:
        //! Export fluid system type
        using FluidSystem = typename Traits::FluidSystem;
        using SolidState = typename Traits::SolidState;

        /*!
         * \brief Updates all quantities for a given control volume.
         *
         * \param elemSol A vector containing all primary variables connected to the element
         * \param problem The object specifying the problem which ought to
         *                be simulated
         * \param element An element which contains part of the control volume
         * \param scv The sub-control volume
         */
        template<class ElemSol, class Problem, class Element, class Scv>
        void update(const ElemSol &elemSol,
                    const Problem &problem,
                    const Element &element,
                    const Scv &scv)
        {
            ParentType::update(elemSol, problem, element, scv);

            storedElementIndex_ = problem.gridGeometry().gridView().indexSet().index(element);

            OxygenPartialPressureInPlasma_= this->priVars()[0];
            OxygenPartialPressureInRBC_= this->priVars()[1];
            Saturation_= this->priVars()[2];
            //hematocrit_ = problem.spatialParams().compute_discharge_hematocrit(scv.elementIndex());
            hematocrit_ = problem.spatialParams().Grid_Discharge_hematocrit(scv.elementIndex());
            capillary_diameter_ = problem.spatialParams().vesselDiameter(scv.elementIndex());
            nkind_ = problem.spatialParams().Nkind(scv.elementIndex());
            InflowP_rbcCapillaries_ = problem.spatialParams().InflowP_rbcCapillaries(scv.elementIndex());
            OxygenDiffCoeffInTissue_ = FluidSystem::binaryDiffusionCoefficient(0, problem, element, scv);
            OxygenSolubilityTissue_ = problem.spatialParams().OxygenSolubilityTissue();
            OxygenSolubilityPlasma_ = problem.spatialParams().OxygenSolubilityPlasma();
            OxygenSolubilityRBC_ = problem.spatialParams().OxygenSolubilityRBC();
            HillExponent_= problem.spatialParams().HillExponent();
            P50InRBC_ = problem.spatialParams().P50InRBC();
            PowP50InRBC_ = pow(P50InRBC_,HillExponent_);
            PowPartialPressureInRBC_ = pow(OxygenPartialPressureInRBC_,HillExponent_);
        }

        /*!
         * \brief Returns the phase state for the control volume.
         */
        const SolidState &solidState() const
        { return solidState_; }

        /*!
         * \brief Returns the binary diffusion coefficient \f$\mathrm{[m^2/s]}\f$ in the fluid.
         */
        Scalar diffusionCoefficient() const
        { return OxygenDiffCoeffInTissue_; }

        /*!
         * \brief Returns the solubility of oxygen in the tissue, plasma and RBC.
         */
        Scalar OxygenSolubilityTissue() const
        { return OxygenSolubilityTissue_; }

        Scalar OxygenSolubilityPlasma() const
        { return OxygenSolubilityPlasma_; }

        Scalar OxygenSolubilityRBC() const
        { return OxygenSolubilityRBC_; }

        /*!
        * \brief Returns the value of hematocrit
        */
        Scalar hematocrit() const
        { return hematocrit_; }

         /*!
         * \brief Returns the value of radius
         */
        Scalar capillary_diameter() const
        { return capillary_diameter_; }

         /*!
         * \brief Returns the value of P50
         */
        Scalar P50InRBC() const
        { return P50InRBC_; }

        Scalar nkind() const
        { return nkind_; }

        Scalar InflowP_rbcCapillaries() const
        { return InflowP_rbcCapillaries_; }


        /*!
         * \brief Returns the value of hill coefficient
         */
        Scalar HillExponent() const
        { return HillExponent_; }


        /*!
         * \brief Returns the partial pressure
         */
        Scalar OxygenPartialPressureInPlasma() const
        { return OxygenPartialPressureInPlasma_; }

        Scalar OxygenPartialPressureInRBC() const
        { return OxygenPartialPressureInRBC_; }

        /*!
         * \brief Returns the saturation
         */
        Scalar saturation() const
        { return Saturation_; }

        /*!
         * \brief Returns the saturation in equilibrium
         */
        Scalar SaturationInEquilibrium() const
        { return PowPartialPressureInRBC_/(PowPartialPressureInRBC_+PowP50InRBC_); }


        /*!
         * \brief Return the average porosity \f$\mathrm{[-]}\f$ within the control volume.
         */
        Scalar porosity() const
        { return solidState_.porosity(); }

        int element_index() const
        {
            return storedElementIndex_;
        }


    protected:
        SolidState solidState_;
        int storedElementIndex_;
        Scalar P50InRBC_, PowP50InRBC_,HillExponent_, hematocrit_, capillary_diameter_, OxygenPartialPressureInRBC_, OxygenPartialPressureInPlasma_, nkind_, InflowP_rbcCapillaries_;
        Scalar OxygenDiffCoeffInTissue_, PowPartialPressureInRBC_, Saturation_, OxygenSolubilityTissue_, OxygenSolubilityPlasma_, OxygenSolubilityRBC_;
    };

    template <class Traits>
    class TissueVolumeVariables
            : public PorousMediumFlowVolumeVariables<Traits>
    {
        using ParentType = PorousMediumFlowVolumeVariables<Traits>;
        using Scalar = typename Traits::PrimaryVariables::value_type;
        static constexpr int numFluidComps = ParentType::numFluidComponents();

    public:
        //! Export the fluid system type
        using FluidSystem = typename Traits::FluidSystem;
        //! Export the solid state type
        using SolidState = typename Traits::SolidState;

        /*!
         * \brief Updates all quantities for a given control volume.
         *
         * \param elemSol A vector containing all primary variables connected to the element
         * \param problem The object specifying the problem which ought to
         *                be simulated
         * \param element An element which contains part of the control volume
         * \param scv The sub-control volume
         */
        template<class ElemSol, class Problem, class Element, class Scv>
        void update(const ElemSol &elemSol,
                    const Problem &problem,
                    const Element &element,
                    const Scv &scv)
        {
            // update parent type sets primary variables
            ParentType::update(elemSol, problem, element, scv);

            updateSolidVolumeFractions(elemSol, problem, element, scv, solidState_, numFluidComps);

            // the spatial params special to the tracer model
            storedElementIndex_ = problem.gridGeometry().gridView().indexSet().index(element);

            fluidDensity_ = problem.spatialParams().fluidDensity(element, scv);
            fluidMolarMass_ = problem.spatialParams().fluidMolarMass(element, scv);
            partialPressure_= this->priVars()[0];
            diffCoeff_ = FluidSystem::binaryDiffusionCoefficient(0, problem, element, scv);
            OxygenSolubilityTissue_ = problem.spatialParams().OxygenSolubilityTissue();
            oxygenConsumption_ = problem.spatialParams().OxygenConsumption();

        }

        /*!
         * \brief Returns the density \f$\mathrm{[kg/m^3]}\f$ the of the fluid phase.
         *
         * We always forward to the fluid state with the phaseIdx property (see class description).
         *
         * \param phaseIdx The phase index
         */
        Scalar density(int phaseIdx = 0) const
        { return fluidDensity_; }

        /*!
         * \brief Returns the average molar mass \f$\mathrm{[kg/mol]}\f$ of the fluid phase.
         *
         * \param phaseIdx The phase index
         */
        Scalar averageMolarMass(int phaseIdx = 0) const
        { return fluidMolarMass_; }

        /*!
         * \brief Returns the phase state for the control volume.
         */
        const SolidState &solidState() const
        { return solidState_; }

        /*!
        * \brief Returns the partial pressure \f$\mathrm{[mmHg]}\f$ or \f$\mathrm{[Pa]}\f$
        */
        Scalar partialPressure() const
        { return partialPressure_; }

        /*!
        * \brief Returns the oxygen consumption in the tissue
        */
        Scalar OxygenConsumption() const
        { return oxygenConsumption_; }

        /*!
         * \brief Returns the solubility of oxygen in the tissue.
         */
        Scalar OxygenSolubilityTissue() const
        { return OxygenSolubilityTissue_; }
        /*!
         * \brief Returns the molar density \f$\mathrm{[mol/m^3]}\f$ the of the fluid phase.
         */
        Scalar molarDensity() const
        { return fluidDensity_/fluidMolarMass_; }

        /*!
         * \brief Returns the binary diffusion coefficients for a phase in \f$[m^2/s]\f$.
         */
        Scalar diffusionCoefficient() const
        { return diffCoeff_; }

        /*!
         * \brief Return the average porosity \f$\mathrm{[-]}\f$ within the control volume.
         */
        Scalar porosity() const
        { return solidState_.porosity(); }

        int element_index() const
        {
            return storedElementIndex_;
        }

    protected:
        SolidState solidState_;
        int storedElementIndex_;
        Scalar fluidDensity_, fluidMolarMass_, diffCoeff_, partialPressure_, OxygenSolubilityTissue_, oxygenConsumption_;
    };
} // end namespace Dumux

#endif
