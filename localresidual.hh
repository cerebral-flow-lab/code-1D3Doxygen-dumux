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
 * \brief Local element-wise residual of the oxygen model
 */
#ifndef DUMUX_MICROCIRCULATION_TISSUE_OXYGEN_LOCAL_RESIDUAL_HH
#define DUMUX_MICROCIRCULATION_TISSUE_OXYGEN_LOCAL_RESIDUAL_HH

#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/discretization/method.hh>
#include <dumux/discretization/extrusion.hh>

namespace Dumux {

/*!
 * \ingroup Microcirculation
 * \brief Local element-wise residual of the oxygen model for the TISSUE
 */
    template<class TypeTag>
    class TissueOxygenLocalResidual : public GetPropType<TypeTag, Properties::BaseLocalResidual>
    {
        using ParentType = GetPropType<TypeTag, Properties::BaseLocalResidual>;
        using Problem = GetPropType<TypeTag, Properties::Problem>;
        using Scalar = GetPropType<TypeTag, Properties::Scalar>;
        using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
        using FVElementGeometry = typename GridGeometry::LocalView;
        using SubControlVolume = typename GridGeometry::SubControlVolume;
        using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
        using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
        using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
        using FluxVariables = GetPropType<TypeTag, Properties::FluxVariables>;
        using ElementFluxVariablesCache = typename GetPropType<TypeTag, Properties::GridFluxVariablesCache>::LocalView;
        using GridView = typename GridGeometry::GridView;
        using Element = typename GridView::template Codim<0>::Entity;
        using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
        using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;

        static constexpr int phaseIdx = 0;

    public:
        using ParentType::ParentType;

        /*!
         * \brief Evaluates the amount of all conservation quantities
         *        (e.g. phase mass) within a sub-control volume.
         *
         * The result should be averaged over the volume (e.g. phase mass
         * inside a sub control volume divided by the volume)
         *
         * \param problem The problem
         * \param scv The sub control volume
         * \param volVars The primary and secondary varaibles on the scv
         */
        NumEqVector computeStorage(const Problem& problem,
                                   const SubControlVolume& scv,
                                   const VolumeVariables& volVars) const
        {
            NumEqVector storage(0.0);
            return storage;
        }

        /*!
         * \brief Evaluates the total flux of all conservation quantities
         *        over a face of a sub-control volume.
         *
         * \param problem The problem
         * \param element The element
         * \param fvGeometry The finite volume geometry context
         * \param elemVolVars The volume variables for all flux stencil elements
         * \param scvf The sub control volume face
         * \param elemFluxVarsCache The cache related to flux compuation
         */
        NumEqVector computeFlux(const Problem& problem,
                                const Element& element,
                                const FVElementGeometry& fvGeometry,
                                const ElementVolumeVariables& elemVolVars,
                                const SubControlVolumeFace& scvf,
                                const ElementFluxVariablesCache& elemFluxVarsCache) const
        {
            FluxVariables fluxVars;
            fluxVars.init(problem, element, fvGeometry, elemVolVars, scvf, elemFluxVarsCache);

            const auto diffusiveFluxes = fluxVars.molecularDiffusionFlux(0);

            NumEqVector flux(0.0);
            flux[0] += diffusiveFluxes[0];

            return flux;
        }
    };


    /*!
 * \ingroup Microcirculation
 * \brief Local element-wise residual of the oxygen model for the NETWORK
 */

    template<class TypeTag>
    class EmbeddedOxygenLocalResidual : public GetPropType<TypeTag, Properties::BaseLocalResidual>
    {
        using ParentType = GetPropType<TypeTag, Properties::BaseLocalResidual>;
        using Problem = GetPropType<TypeTag, Properties::Problem>;
        using Scalar = GetPropType<TypeTag, Properties::Scalar>;
        using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
        using FVElementGeometry = typename GridGeometry::LocalView;
        using SubControlVolume = typename GridGeometry::SubControlVolume;
        using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
        using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
        using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
        using FluxVariables = GetPropType<TypeTag, Properties::FluxVariables>;
        using ElementFluxVariablesCache = typename GetPropType<TypeTag, Properties::GridFluxVariablesCache>::LocalView;
        using GridView = typename GridGeometry::GridView;
        using Element = typename GridView::template Codim<0>::Entity;
        using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
        using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;

        static constexpr int phaseIdx = 0;

    public:
        using ParentType::ParentType;

        /*!
         * \brief Evaluates the amount of all conservation quantities
         *        (e.g. phase mass) within a sub-control volume.
         *
         * The result should be averaged over the volume (e.g. phase mass
         * inside a sub control volume divided by the volume)
         *
         * \param problem The problem
         * \param scv The sub control volume
         * \param volVars The primary and secondary varaibles on the scv
         */
        NumEqVector computeStorage(const Problem& problem,
                                   const SubControlVolume& scv,
                                   const VolumeVariables& volVars) const
        {
            NumEqVector storage(0.0);
            storage[0] = 0;
            storage[1] = 0;
            storage[2] = 0;
            return storage;
        }

        /*!
         * \brief Evaluates the total flux of all conservation quantities
         *        over a face of a sub-control volume.
         *
         * \param problem The problem
         * \param element The element
         * \param fvGeometry The finite volume geometry context
         * \param elemVolVars The volume variables for all flux stencil elements
         * \param scvf The sub control volume face
         * \param elemFluxVarsCache The cache related to flux compuation
         */
        NumEqVector computeFlux(const Problem& problem,
                                const Element& element,
                                const FVElementGeometry& fvGeometry,
                                const ElementVolumeVariables& elemVolVars,
                                const SubControlVolumeFace& scvf,
                                const ElementFluxVariablesCache& elemFluxVarsCache) const
        {
            FluxVariables fluxVars;
            fluxVars.init(problem, element, fvGeometry, elemVolVars, scvf, elemFluxVarsCache);
            //const auto& insideScv = fvGeometry.scv(scvf.insideScvIdx());
            //const auto& insideVolVars = elemVolVars[insideScv];

            NumEqVector flux(0.0);

            // the physical quantities for which we perform upwinding
            auto upwindTerm_plasma = [](const auto& volVars)
            { return volVars.OxygenSolubilityPlasma()*volVars.OxygenPartialPressureInPlasma()*(1-volVars.hematocrit()); };

            auto upwindTerm_rbc = [](const auto& volVars)
            { return volVars.OxygenSolubilityRBC()*volVars.OxygenPartialPressureInRBC()*volVars.hematocrit(); };

            auto upwindTerm_saturation = [](const auto& volVars)
            { return volVars.saturation(); };

            // advective fluxes
            flux[0] += fluxVars.advectiveFlux(phaseIdx, upwindTerm_plasma);
            flux[1] += fluxVars.advectiveFlux(phaseIdx, upwindTerm_rbc);
            flux[2] += fluxVars.advectiveFlux(phaseIdx, upwindTerm_saturation);

            return flux;

        }
    };

} // end namespace Dumux


#endif
