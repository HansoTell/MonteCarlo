#pragma once

#include "Volume.h"
#include <cstddef>

namespace MonteCarlo 
{
    struct SimulationState
    {
        BoxVolume m_Volume;
        double m_Temperatur;
        double BoltzmanFaktor;
        std::vector<Vec3D> m_EntityPositions; 
        size_t NumEntitys;
    };
    
}
