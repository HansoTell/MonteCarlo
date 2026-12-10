#pragma once

#include "Volume.h"
#include <cstddef>

namespace MonteCarlo 
{
    struct SimulationState
    {
        std::shared_ptr<IVolume> m_Volume;
        double m_Temperatur;
        double BoltzmanFaktor;
        std::vector<Vec3D> m_EntityPositions; 
        size_t NumEntitys;
    };
    
}
