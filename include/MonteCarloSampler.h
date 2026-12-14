#pragma once

#include "SimulationState.h"
#include "Random.h"
#include "Potential.h"
#include "Volume.h"

#include <memory>
#include <span>

namespace MonteCarlo 
{

class MonteCarloSampler
{
public:
    virtual ~MonteCarloSampler() = default;

    virtual auto AttemptMove( std::span<Vec3D> EntityPositions, double KompositionEnergy, RandomNumbers& random ) -> double = 0;
    virtual auto Sweep(  std::span<Vec3D> EntityPositions, double KompositionEnergy, RandomNumbers& random) -> double
    {
        double EnergyNew = KompositionEnergy;
        for( size_t i = 0; i < EntityPositions.size(); ++i )
            EnergyNew = AttemptMove(EntityPositions, EnergyNew, random);

        return EnergyNew;
    }
};

auto AcceptanceProbability( const SimulationState& State, double EnergyDiffrence ) -> double;
auto isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool ;
auto AttemptMove( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random ) -> double;
auto Sweep( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random) -> double;
    
}
