#include "MeasurmentCollector.h"

#include "MonteCarloSampler.h"
#include <cstddef>

namespace MonteCarlo 
{
void CollectSampels( std::vector<double>& outSampels, SimulationState& State, size_t NumSampels, RandomNumbers& random, std::shared_ptr<MonteCarloSampler> Sampler )
{
    double PrevEnergy = Sampler->TotalEnergy(State);
    size_t SampelsToCollect = outSampels.size() + NumSampels;
    while( outSampels.size() < SampelsToCollect )
    {
        auto NewEnergy = Sampler->Sweep(State, PrevEnergy, random);

        outSampels.push_back(NewEnergy);
        PrevEnergy = NewEnergy;
    }
}
}
