#pragma once

#include <cstdint>
#include <iostream>

namespace MonteCarlo 
{
    enum class ErrorCodes : uint8_t { NONE = 0, NOT_KONVERGED, MAX_SWEEPS_EXCEEDED }; 

    inline std::ostream& operator<<(std::ostream& os, const ErrorCodes& errCode ) 
    { 
        os << "ErrorCode: ";
        switch (errCode) 
        {
        case ErrorCodes::NONE:
            os << "NONE"; break;
        case ErrorCodes::NOT_KONVERGED:
            os << "NOT_KONVERGED"; break;
        case ErrorCodes::MAX_SWEEPS_EXCEEDED:
            os << "MAX_SWEEPS_EXCEEDED"; break;
        default:
            os << static_cast<uint8_t>(errCode);
        }
        return os << "\n"; 
    }
    
}
