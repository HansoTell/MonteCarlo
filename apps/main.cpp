#include <array>
#include <format>
#include <cstdint>
#include <span>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <random>
#include <thread>
#include <vector>
#include <cfenv>

#include "Volume.h"
#include "Constants.h"
#include "Statistics.h"
#include "SimulationState.h"
#include "Potential.h"
#include "Result.h"
#include "Errors.h"
#include "MeasurmentCollector.h"
#include <Random.h>
#include "Equilibration.h"

using namespace MonteCarlo;
using namespace Math;

template<typename T>
using Result  = Error::Result<T, ErrorCodes>;

void generateInitialKomposition( SimulationState& State, RandomNumbers& random )
{
    for( auto& Entity : State.m_EntityPositions )
        Entity = State.m_Volume->getRandomPointInVolume(random.generator);
}

auto isAccurateEnough( StatisticResult<double> EnergyStats, Toleranz<double> MaxError ) -> bool
{
    double desired_Uncertainty = MaxError.Absolute_Toleranz + (MaxError.Relativ_Toleranz * std::abs(EnergyStats.Mean_Value));

    return EnergyStats.Uncertainty < desired_Uncertainty;
}

[[nodiscard]]
auto Simulate( std::shared_ptr<IVolume> Volume, double Temperatur, size_t NumEntitys, size_t seed, std::shared_ptr<IPotential> Potential, Toleranz<double> Errors, size_t Max_Sweeps ) -> Result<StatisticResult<double>>
{
    //Completle Heuristic
    constexpr uint64_t Chunk = 1000;
    constexpr uint64_t EXPECTED_CHUNKS_TO_COLLECT = 50;
    constexpr size_t NUM_THREADS = 2;
    assert(NumEntitys > 0);

    std::array<RandomNumbers, NUM_THREADS> RandomGenerators;
    std::array<SimulationState, NUM_THREADS> States;
    std::array<std::vector<double>, NUM_THREADS> StateCollectedSampels{};

    std::seed_seq seed_generator{seed};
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
    //////////////////////////////

    //Equilibrium Phase
    constexpr size_t Num_EquilibriumRetrys = 5;
    std::array<std::vector<double>, NUM_THREADS> EquilibriumResults;
    for( size_t k = 0; k < Num_EquilibriumRetrys; ++k )
    {
        {
            std::array<std::jthread, NUM_THREADS> Threads;
            for( size_t i = 0; i < NUM_THREADS; ++i )
                Threads[i] = std::jthread([&] () { EquilibriumResults[i] = Equilibriung(States[i], Potential, RandomGenerators[i], Errors, (k+1) * Chunk); });
        }

        if( areMarkovChainsKonverged(EquilibriumResults) ) break;
        if( k+1 == Num_EquilibriumRetrys )
            return Error::make_error(ErrorCodes::NOT_KONVERGED, std::format("Max Number of Equilibrium Retrys({}) Exceeded.", Num_EquilibriumRetrys));
    }

    //Collection Phase
    size_t SweepCounter = 0;
    StatisticResult<double> MeanEnergy;
    do {
        {
            std::array<std::jthread, NUM_THREADS> Threads;
            for( size_t i = 0; i < NUM_THREADS; ++i )
                Threads[i] = std::jthread([&](){ CollectSampels(StateCollectedSampels[i], States[i],  Potential, Chunk, RandomGenerators[i]);});
        }

        MeanEnergy = CombineSampels<double>(StateCollectedSampels);

        SweepCounter += NUM_THREADS * Chunk;

        if( SweepCounter > Max_Sweeps )
            return Error::make_error(ErrorCodes::MAX_SWEEPS_EXCEEDED, std::format(
                "Desired Uncertainty Could not be reached in Maximum Allowed Sweeps({}).\n"
                "Reached Values Mean: {}, Uncertainty: {}\n", Max_Sweeps, MeanEnergy.Mean_Value, MeanEnergy.Uncertainty));

    }while ( !isAccurateEnough(MeanEnergy, Errors) );

    return MeanEnergy;
}

int main( int argc, char* argv[] )
{
    feenableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
    assert(argc >= 2);
    assert(std::atoi(argv[1]) > 0);

    auto NumEntitys = static_cast<size_t>(std::atoi(argv[1]));
    auto seed = static_cast<size_t>(std::atoi(argv[2]));

    if( seed == 0 ) 
    {
        std::random_device rd;
        seed = rd();
    }

    double Temperatur = 0.0;
    std::shared_ptr<IVolume> volume = std::make_shared<BoxVolume>(Vec3D{ 0.0, 0.0, 0.0}); 
    std::shared_ptr<IPotential> Potential = std::make_shared<LennardJonesPotential>(0.0, 0.0);
    Toleranz<double> Errors { .Absolute_Toleranz=1e-3, .Relativ_Toleranz=1e-3 };

    auto erg = Simulate(volume, Temperatur, NumEntitys, seed, std::move(Potential), Errors, 200000);

    std::cout << "Avergae Potential Energy: "<< erg.value().Mean_Value << "\n";

    return 0;
}
