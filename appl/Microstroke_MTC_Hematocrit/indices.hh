// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightInfo: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup EmbeddedOxygenModel
 * \brief Defines the primary variable and equation indices used by the model.
 */

#ifndef DUMUX_EMBEDDED_OXYGEN_INDICES_HH
#define DUMUX_EMBEDDED_OXYGEN_INDICES_HH

namespace Dumux {

// \{

/*!
 * \ingroup EmbeddedOxygenModel
 * \brief Defines the primary variable and equation indices used by the model.
 */
struct EmbeddedOxygenIndices
{
    // primary variable indices
    static constexpr int plasmapressureIdx = 0;
    static constexpr int rbcpressureIdx = 1;
    static constexpr int saturation = 2;

    // equation indices
    static constexpr int plasmaEqIdx = 0;
    static constexpr int rbcEqIdx = 1;
    static constexpr int saturationEqIdx = 2;
};

struct TissueIndices
{
    // primary variable indices
    static constexpr int plasmapressureIdx = 0;

    // equation indices
    static constexpr int plasmaEqIdx = 0;
};

// \}
}

#endif

