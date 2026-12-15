#include "MeasurmentCollector.h"

#include "MonteCarloSampler.h"

namespace MonteCarlo 
{
void CollectSampels( std::vector<double>& outSampels, SimulationState& State, std::shared_ptr<IPotential> Potential, size_t NumSampels, RandomNumbers& random, std::shared_ptr<MonteCarloSampler> Sampler )
{
    double PrevEnergy = Potential->getPotentialEnergy(State)/static_cast<double>(State.m_EntityPositions.size());
    while( outSampels.size() < NumSampels )
    {
        auto NewEnergy = Sampler->Sweep(State, PrevEnergy, random);

        outSampels.push_back(NewEnergy);
        PrevEnergy = NewEnergy;
    }
}
}
