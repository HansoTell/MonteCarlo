#pragma once

#include "SimulationState.h"
#include "Random.h"
#include "Potential.h"

namespace MonteCarlo 
{

auto AcceptanceProbability( const SimulationState& State, const double EnergyDiffrence ) -> double;
auto isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool ;
auto AttemptMove( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random ) -> double;
auto Sweep( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random) -> double;
    
}
