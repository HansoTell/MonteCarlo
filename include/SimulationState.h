#pragma once

#include "Volume.h"
#include <cstddef>
#include <memory>

namespace MonteCarlo 
{
    class IPotential;
    struct SimulationState
    {
        BoxVolume m_Volume;
        double m_Temperatur;
        double BoltzmanFaktor;
        std::vector<Vec3D> m_EntityPositions; 
        size_t NumEntitys;
        std::unique_ptr<IPotential> m_Potential;
    };
    
}
