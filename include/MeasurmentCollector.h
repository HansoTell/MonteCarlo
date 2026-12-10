#pragma once

#include "SimulationState.h"
#include "Potential.h"
#include "Random.h"

namespace MonteCarlo 
{
void CollectSampels( std::vector<double>& outSampels, SimulationState& State, std::shared_ptr<IPotential> Potential, size_t NumSampels, RandomNumbers& random );
}
