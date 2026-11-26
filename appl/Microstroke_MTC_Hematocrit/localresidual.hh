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

            NumEqVector flux(0.0);

            // advected quantities: dissolved O2 per unit blood volume (plasma, RBC), S per RBC
            auto upwindTerm_plasma = [](const auto& volVars)
            { return volVars.OxygenSolubilityPlasma()*volVars.OxygenPartialPressureInPlasma()*(1.0 - volVars.hematocrit()); };

            auto upwindTerm_rbc = [](const auto& volVars)
            { return volVars.OxygenSolubilityRBC()*volVars.OxygenPartialPressureInRBC()*volVars.hematocrit(); };

            auto upwindTerm_saturation = [](const auto& volVars)
            { return volVars.saturation(); };

            // non-branching faces and boundaries: no phase separation, H_d is the same on
            // both sides, so the standard DuMux upwind is consistent for all three equations
            if (scvf.numOutsideScvs() == 1)
            {
                flux[0] += fluxVars.advectiveFlux(phaseIdx, upwindTerm_plasma);
                flux[1] += fluxVars.advectiveFlux(phaseIdx, upwindTerm_rbc);
                flux[2] += fluxVars.advectiveFlux(phaseIdx, upwindTerm_saturation);
                return flux;
            }

            // ---- branching point ----
            using AdvectionType = typename FluxVariables::AdvectionType;
            using std::signbit;

            const auto& insideVolVars = elemVolVars[scvf.insideScvIdx()];
            const auto Q_inside = AdvectionType::flux(problem, element, fvGeometry, elemVolVars,
                                                      scvf, phaseIdx, elemFluxVarsCache);

            // Q_inside >= 0: the inside edge flows into the node (it is upstream):
            // plain upwind with its own values
            if (!signbit(Q_inside))
            {
                flux[0] += Q_inside*upwindTerm_plasma(insideVolVars);
                flux[1] += Q_inside*upwindTerm_rbc(insideVolVars);
                flux[2] += Q_inside*upwindTerm_saturation(insideVolVars);
                return flux;
            }

            // Q_inside < 0: the inside edge is fed by the node.
            // S and partial pressures are mixed over the inflowing edges, each weighted
            // with the flux of the phase that carries it
            Scalar numS   = 0.0;
            Scalar denS  = 0.0;
            Scalar numQS  = 0.0;
            Scalar denQ  = 0.0;
            Scalar numRbc = 0.0;
            Scalar numPl  = 0.0;
            Scalar denPl = 0.0;

            for (unsigned int i = 0; i < scvf.numOutsideScvs(); ++i)
            {
                const auto outsideScvIdx = scvf.outsideScvIdx(i);
                const auto outsideElement = fvGeometry.gridGeometry().element(outsideScvIdx);
                const auto& flippedScvf = fvGeometry.flipScvf(scvf.index(), i);
                const auto Q_k = AdvectionType::flux(problem, outsideElement, fvGeometry, elemVolVars,
                                                     flippedScvf, phaseIdx, elemFluxVarsCache);

                // only edges flowing into the node (Q_k >= 0 from the outside perspective)
                if (signbit(Q_k))
                    continue;

                const auto& v = elemVolVars[outsideScvIdx];
                const Scalar wRbc = Q_k*v.hematocrit();
                const Scalar wPl  = Q_k*(1.0 - v.hematocrit());

                numS   += wRbc*v.saturation();
                denS  += wRbc; //same for denRbc
                numRbc += wRbc*v.OxygenPartialPressureInRBC();
                numPl  += wPl*v.OxygenPartialPressureInPlasma();
                denPl += wPl;
                numQS  += Q_k*v.saturation();
                denQ  += Q_k;
            }

            // mixed values at the node (S and partial pressures are continuous across the node)
            Scalar S_n = 0.0;
            if (denS > 0.0)
                S_n = numS/denS;      // standard case
            else if (denQ > 0.0)
                S_n = numQS/denQ;     // all inflowing edges have H_d = 0

            // if no RBCs enter the node, H_d of the inside edge is 0 and flux[1] vanishes anyway
            const Scalar P_rbc_n = (denS  > 0.0) ? numRbc/denS : 0.0;
            const Scalar P_pl_n  = (denPl > 0.0) ? numPl/denPl  : 0.0;

            // fluxes into the inside edge, with the hematocrit of that edge
            const Scalar Hd_in = insideVolVars.hematocrit();
            flux[0] += Q_inside*(1.0 - Hd_in)*insideVolVars.OxygenSolubilityPlasma()*P_pl_n;
            flux[1] += Q_inside*Hd_in*insideVolVars.OxygenSolubilityRBC()*P_rbc_n;
            flux[2] += Q_inside*S_n;

            return flux;
        }
    };

} // end namespace Dumux


#endif
