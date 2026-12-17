// =============================================================================
// This file is part of FFDevel.
//    Copyright (C) 2026 Petr Kulhanek, kulhanek@chemi.muni.cz
//
// FFDevel is free software: you can redistribute it and/or modify it under
// the terms of the GNU General Public License as published by the Free Software
// Foundation, either version 3 of the License, or (at your option) any later
// version.
//
// FFDevel is distributed in the hope that it will be useful, but WITHOUT ANY
// WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
// FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with FFDevel. If not, see <http://www.gnu.org/licenses/>.
// =============================================================================

#include <boost/random/sobol.hpp>
#include <cstdint>

//==============================================================================
//------------------------------------------------------------------------------
//==============================================================================

// Each consecutive block of ndim values is one column of the Fortran array.
extern "C" int genpoints_fill_sobol(int ndim, int nbits, const int* shift, double* output)
{
    if (ndim > boost::random::default_sobol_table::max_dimension) return 1;
    try {
        boost::random::sobol_engine<std::uint32_t, 32> engine(ndim);
        const int count = 1 << nbits;
        const double scale = 1.0 / count;
        for (int i = 0; i < count; ++i) {
            for (int j = 0; j < ndim; ++j) {
                // Boost skips the origin. Restore it for a complete power-of-two net.
                const auto x = i == 0 ? 0u : engine() >> (32 - nbits);
                *output++ = (x ^ shift[j]) * scale;
            }
        }
    } catch (...) {
        return 2;
    }
    return 0;
}

//==============================================================================