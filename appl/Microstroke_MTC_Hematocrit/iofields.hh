// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightInfo: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup EmbeddedOxygenModel
 * \brief Adds I/O fields specific to the model.
 */

#ifndef DUMUX_EMBEDDED_OXYGEN_IO_FIELDS_HH
#define DUMUX_EMBEDDED_OXYGEN_IO_FIELDS_HH

#include <string>

#include <dumux/io/name.hh>


namespace Dumux {

/*!
 * \ingroup EmbeddedOxygenModel
 * \brief Adds I/O fields specific to the model.
 */
class EmbeddedOxygenIOFields
{
public:
    template <class OutputModule>
    static void initOutputModule(OutputModule& out)
    {
        using VolumeVariables = typename OutputModule::VolumeVariables;
        using FluidSystem = typename VolumeVariables::FluidSystem;

        // register standardized out output fields
        for (int compIdx = 0; compIdx < VolumeVariables::numFluidComponents(); ++compIdx)
        {
            if(compIdx==0)
               out.addVolumeVariable([](const auto& v){ return v.OxygenPartialPressureInPlasma(); },
                              "P_" + FluidSystem::componentName(compIdx));
            if(compIdx==1)
               out.addVolumeVariable([](const auto& v){ return v.OxygenPartialPressureInRBC(); },
                              "P_" + FluidSystem::componentName(compIdx));
            if(compIdx==2)
               out.addVolumeVariable([](const auto& v){ return v.saturation(); },
                              "S");
        }
    }
};

class TissueIOFields
{
public:
    template <class OutputModule>
    static void initOutputModule(OutputModule& out)
    {
        using VolumeVariables = typename OutputModule::VolumeVariables;
        using FluidSystem = typename VolumeVariables::FluidSystem;
        int compIdx = 0;

        // register standardized out output fields
        out.addVolumeVariable([](const auto& v){ return v.partialPressure(); },
            "P_" + FluidSystem::componentName(compIdx));
    }
};
} // end namespace Dumux

#endif

