// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightInfo: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
#ifndef DUMUX_MULTIDOMAIN_COUPLINGMANAGER_OXYGEN_HH
#define DUMUX_MULTIDOMAIN_COUPLINGMANAGER_OXYGEN_HH

#include <dumux/multidomain/embedded/couplingmanager1d3d.hh>

namespace Dumux {

    template<class MDTraits, class CouplingMode>
    class OxygenCouplingManager : public Embedded1d3dCouplingManager<MDTraits, CouplingMode>
    {
        using ParentType = Embedded1d3dCouplingManager<MDTraits, CouplingMode>;
        template<std::size_t id> using SubDomainTypeTag = typename MDTraits::template SubDomain<id>::TypeTag;
        template<std::size_t id> using ModelTraits = GetPropType<SubDomainTypeTag<id>, Properties::ModelTraits>;

    public:
        using ParentType::ParentType; // same constructor as parent

        static constexpr auto tissueDomainIdx = typename MDTraits::template SubDomain<0>::Index();
        static constexpr auto vesselDomainIdx = typename MDTraits::template SubDomain<1>::Index();
        using TissueIndices = typename ModelTraits<tissueDomainIdx>::Indices;
        using VesselIndices = typename ModelTraits<vesselDomainIdx>::Indices;
    };

    template<class MDTraits>
    struct CouplingManagerSupportsMultithreadedAssembly<OxygenCouplingManager<MDTraits, Embedded1d3dCouplingMode::Surface>>
    : public std::true_type {};

} // end namespace Dumux

#endif