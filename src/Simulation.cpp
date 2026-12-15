#include "Simulation.h"
#include "Equilibration.h"
#include "MeasurmentCollector.h"
#include "PeriodicBorderConditions.h"
#include "SimulationState.h"
#include "Volume.h"

#include <cstddef>
#include <memory>
#include <random>
#include <utility>
#include <vector>
#include <format>
#include <thread>

namespace MonteCarlo 
{
using namespace Math;

MonteCarloSimulation::MonteCarloSimulation(BoxVolume Volume,
                                           std::unique_ptr<IPotential> Potential,
                                           double Temperatur, size_t NumEntitys, size_t seed)
    : m_State({.m_Volume = std::move(Volume),
               .m_Temperatur = Temperatur,
               .BoltzmanFaktor = 1 / (kb * Temperatur),
               .m_EntityPositions = std::vector<Math::Vec3D>(NumEntitys),
               .NumEntitys = NumEntitys, 
               .m_Potential=std::move(Potential)}),
      seed_generator({seed}){}

void MonteCarloSimulation::init()
{
    std::array<uint32_t, NUM_THREADS> seeds_for_threads;
    seed_generator.generate(seeds_for_threads.begin(), seeds_for_threads.end());

    for( size_t i = 0; i < NUM_THREADS; ++i )
    {
        RandomGenerators[i] = RandomNumbers
            {
                .generator=std::mt19937(seeds_for_threads[i]), 
                .ProbabilityDistribution=std::uniform_real_distribution<>(0.0, 1.0),
                .EntityDistribution=std::uniform_int_distribution<>(0, static_cast<int>(m_State.NumEntitys)-1),
            };

        States[i] = SimulationState{ .m_Volume=m_State.m_Volume, .m_Temperatur=m_State.m_Temperatur, .BoltzmanFaktor=m_State.BoltzmanFaktor, .m_EntityPositions=m_State.m_EntityPositions, .NumEntitys=m_State.NumEntitys, .m_Potential=m_State.m_Potential->clone() };
        generateInitialKomposition(States[i], RandomGenerators[i]);

        m_Sampler[i] = std::make_shared<PeriodicBorderConditions>(States[i].m_Volume, m_State.m_Potential->clone());

        StateCollectedSampels[i].reserve( EXPECTED_CHUNKS_TO_COLLECT * Chunk);
    }
}

void MonteCarloSimulation::generateInitialKomposition( SimulationState& State, RandomNumbers& random )
{
    for( auto& Entity : State.m_EntityPositions )
        Entity = State.m_Volume.getRandomPointInVolume(random.generator);
}

auto MonteCarloSimulation::isAccurateEnough( StatisticResult<double> EnergyStats, Toleranz<double> MaxError ) -> bool
{
    double desired_Uncertainty = MaxError.Absolute_Toleranz + (MaxError.Relativ_Toleranz * std::abs(EnergyStats.Mean_Value));

    return EnergyStats.Uncertainty < desired_Uncertainty;
}

void MonteCarloSimulation::Clear()
{
    //Clearing of all Containers
}

[[nodiscard]]
auto MonteCarloSimulation::Simulate( size_t MaxSweeps, Math::Toleranz<double> Toleranz ) -> Result<Math::StatisticResult<double>>
{
    init();

    //EquilibriumPhase
    std::array<std::vector<double>, NUM_THREADS> EquilibriumResults;
    for( size_t k = 0; k < Num_EquilibriumRetrys; ++k )
    {
        {
            std::array<std::jthread, NUM_THREADS> Threads;
            for( size_t i = 0; i < NUM_THREADS; ++i )
                Threads[i] = std::jthread([&, i] () { EquilibriumResults[i] = Equilibriung(States[i], RandomGenerators[i], Toleranz, (k+1) * Chunk, m_Sampler[i]); });
        }

        if( Math::areMarkovChainsKonverged(EquilibriumResults) ) break;
        if( k+1 == Num_EquilibriumRetrys )
            return Error::make_error(ErrorCodes::NOT_KONVERGED, std::format("Max Number of Equilibrium Retrys({}) Exceeded.", Num_EquilibriumRetrys));
    }

    //Collection Phase
    size_t SweepCounter = 0;
    Math::StatisticResult<double> MeanEnergy;
    do {
        {
            std::array<std::jthread, NUM_THREADS> Threads;
            for( size_t i = 0; i < NUM_THREADS; ++i )
                Threads[i] = std::jthread([&, i](){ CollectSampels(StateCollectedSampels[i], States[i], Chunk, RandomGenerators[i], m_Sampler[i]);});
        }

        MeanEnergy = CombineSampels<double>(StateCollectedSampels);

        SweepCounter += NUM_THREADS * Chunk;

        if( SweepCounter > MaxSweeps )
            return Error::make_error(ErrorCodes::MAX_SWEEPS_EXCEEDED, std::format(
                "Desired Uncertainty Could not be reached in Maximum Allowed Sweeps({}).\n"
                "Reached Values Mean: {}, Uncertainty: {}\n", MaxSweeps, MeanEnergy.Mean_Value, MeanEnergy.Uncertainty));

    }while ( !isAccurateEnough(MeanEnergy, Toleranz) );

    Clear();

    return MeanEnergy;
}
} 
