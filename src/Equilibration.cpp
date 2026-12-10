#include "Equilibration.h"

#include "MonteCarloSampler.h"
#include "MeasurmentCollector.h"


namespace MonteCarlo 
{
auto Equilibriung( SimulationState& StartingSimulationState, std::shared_ptr<IPotential> Potential, RandomNumbers& random, const Math::Toleranz<double>& Errors, uint64_t ChunkSize ) -> std::vector<double> 
{
    //Beides Heuristisch gewählt
    constexpr uint16_t CancelationLimit = 5;
    constexpr uint64_t NUM_CHUNKS_TO_COLELCT_FOR_MEAN = 10;

    ConvergenceMonitor Monitor(ChunkSize, CancelationLimit, Errors);

    double PrevEnergy = Potential->getPotentialEnergy(StartingSimulationState)/static_cast<double>(StartingSimulationState.m_EntityPositions.size());
    Monitor.AddSample(PrevEnergy);

    while ( !Monitor.Converged() ) 
    {
        auto NewEnergy = Sweep(StartingSimulationState, PrevEnergy, Potential, random);

        Monitor.AddSample(NewEnergy);
        PrevEnergy = NewEnergy;
    }

    std::vector<double> CollectedEnergys;
    CollectedEnergys.reserve(NUM_CHUNKS_TO_COLELCT_FOR_MEAN * ChunkSize);
    CollectSampels(CollectedEnergys, StartingSimulationState, Potential, NUM_CHUNKS_TO_COLELCT_FOR_MEAN * ChunkSize, random);

    return CollectedEnergys;
}
}
