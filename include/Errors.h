#pragma once

#include <cstdint>

namespace MonteCarlo 
{
    enum class ErrorCodes : uint8_t { NONE = 0, NOT_KONVERGED, MAX_SWEEPS_EXCEEDED }; 
    
}
