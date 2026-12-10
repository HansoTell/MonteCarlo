#include "Simulation.h"
#include <cstddef>
#include <memory>


namespace MonteCarlo 
{

MonteCarloSimulation::MonteCarloSimulation( std::shared_ptr<IVolume> Volume, std::shared_ptr<IPotential> Potential, double Temperatur, size_t NumEntitys, size_t seed, Math::Toleranz<double> Toleranz, size_t MaxSweeps )
 :  m_Toleranz(Toleranz), seed_generator({seed}), m_MaxSweeps(MaxSweeps)
{
    init(Volume,  Potential, Temperatur, NumEntitys);
}

void MonteCarloSimulation::init( std::shared_ptr<IVolume> Volume, std::shared_ptr<IPotential> Potential, double Temperatur, size_t NumEntitys )
{
    std::array<uint32_t, NUM_THREADS> seeds_for_threads;
    seed_generator.generate(seeds_for_threads.begin(), seeds_for_threads.end());

    for( size_t i = 0; i < NUM_THREADS; ++i )
    {
        RandomGenerators[i] = RandomNumbers
            {
                .generator=std::mt19937(seeds_for_threads[i]), 
                .ProbabilityDistribution=std::uniform_real_distribution<>(0.0, 1.0),
                .EntityDistribution=std::uniform_int_distribution<>(0, static_cast<int>(NumEntitys)-1),
            };

        States[i] = SimulationState { .m_Volume=Volume->clone(), .m_Temperatur=Temperatur, .BoltzmanFaktor=1/(Temperatur*kb), .m_EntityPositions=std::vector<Vec3D>(NumEntitys) };
        generateInitialKomposition(States[i], RandomGenerators[i]);

        StateCollectedSampels[i].reserve( EXPECTED_CHUNKS_TO_COLLECT * Chunk);
    }
}

void MonteCarloSimulation::generateInitialKomposition( SimulationState& State, RandomNumbers& random )
{
    for( auto& Entity : State.m_EntityPositions )
        Entity = State.m_Volume->getRandomPointInVolume(random.generator);
}

}
