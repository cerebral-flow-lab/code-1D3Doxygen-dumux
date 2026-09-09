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

#ifndef DUMUX_EMBEDDED_OXYGEN_FLUID_SYSTEM_HH
#define DUMUX_EMBEDDED_OXYGEN_FLUID_SYSTEM_HH

#include <dumux/io/name.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/material/fluidsystems/base.hh>

namespace Dumux  {

template<class Scalar>
class EmbeddedOxygenFluidSystem
: public FluidSystems::Base<Scalar, EmbeddedOxygenFluidSystem<Scalar>>
{
public:
    // If the fluid system only contains tracer components
    static constexpr bool isTracerFluidSystem() { return true; }

    // The number of components
    static constexpr int numComponents = 3;

    //! Index of plasma eq
    static constexpr int PlasmaPhaseIdx = 0;
    //! Index of RBC eq
    static constexpr int RBCPhaseIdx = 1;
    //! Index of saturation eq
    static constexpr int SatPhaseIdx = 2;


    // Human readable phase name (liquid)
    static std::string phaseName(int phaseIdx = 0) { return "liq"; }

    // Human readable component name
    static std::string componentName(int compIdx)
    {
        assert(0 <= compIdx && compIdx < numComponents);
        switch(compIdx)
        {
            case PlasmaPhaseIdx: return "plasma"; break;
            case RBCPhaseIdx: return "RBC"; break;
            case SatPhaseIdx: return "saturation"; break;
            default: DUNE_THROW(Dune::InvalidStateException, "Invalid component index");
        }

    }

    // Molar mass in kg/mol of the component with index compIdx
    //! Ignore molar mass in this simulation -> 1.0
    static Scalar molarMass(int compIdx)
    {
        return 1.0;
    }

    // binary diffusion coefficient
    template<class Problem, class Element, class SubControlVolume>
    static Scalar binaryDiffusionCoefficient(int compIdx,
                                             const Problem& problem,
                                             const Element& element,
                                             const SubControlVolume& scv)
    {
        static const Scalar D = getParam<Scalar>("Oxygen.OxygenDiffusionCoefficientPlasma", 2.18e-5);
        return D;
    }

};

// A simple fluid system with one tracer component
template<class Scalar>
class TracerTissueFluidSystem
        : public FluidSystems::Base<Scalar, TracerTissueFluidSystem<Scalar>>
{
public:
    // If the fluid system only contains tracer components
    static constexpr bool isTracerFluidSystem() { return true; }

    // The number of components
    static constexpr int numComponents = 1;

    // Human readable phase name (liquid)
    static std::string phaseName(int phaseIdx = 0) { return "l"; }

    // Human readable component name
    static std::string componentName(int compIdx = 0)
    {
        return "oxygen";
    }

    // Molar mass in kg/mol of the component with index compIdx
    //! Ignore molar mass in this simulation -> 1.0
    static Scalar molarMass(int compIdx)
    {
        return 1.0;
    }

    // binary diffusion coefficient
    template<class Problem, class Element, class SubControlVolume>
    static Scalar binaryDiffusionCoefficient(int compIdx,
                                             const Problem& problem,
                                             const Element& element,
                                             const SubControlVolume& scv)
    {
        static const Scalar D = getParam<Scalar>("Oxygen.OxygenDiffusionCoefficientTissue", 2.41e-5);
        return D;
    }
};


} // end namespace Dumux

#endif
