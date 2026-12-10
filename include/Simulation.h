#pragma once

#include "Random.h"
#include "SimulationState.h"
#include "Potential.h"
#include "Statistics.h"
#include "Result.h"
#include "Errors.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace MonteCarlo 
{
template<typename T>
using Result  = Error::Result<T, ErrorCodes>;

class MonteCarloSimulation
{
private:
    static constexpr uint64_t Chunk = 1000;
    static constexpr uint64_t EXPECTED_CHUNKS_TO_COLLECT = 50;
    static constexpr size_t NUM_THREADS = 2;
    static constexpr size_t Num_EquilibriumRetrys = 5;
public:
    [[nodiscard]]
    auto Simulate( std::shared_ptr<IVolume> Volume, double Temperatur, size_t NumEntitys, size_t seed, std::shared_ptr<IPotential> Potential, Math::Toleranz<double> Errors, size_t Max_Sweeps ) -> Result<Math::StatisticResult<double>>;

public:
    MonteCarloSimulation( std::shared_ptr<IVolume> Volume, std::shared_ptr<IPotential> Potential, double Temperatur, size_t NumEntitys, size_t seed, Math::Toleranz<double> Toleranz, size_t MaxSweeps );
    MonteCarloSimulation( const MonteCarloSimulation& ) = delete;
    MonteCarloSimulation(MonteCarloSimulation&&) = delete;
    ~MonteCarloSimulation() = default;
private:
    void init( std::shared_ptr<IVolume> Volume, std::shared_ptr<IPotential> Potential, double Temperatur, size_t NumEntitys );
    void generateInitialKomposition( SimulationState& State, RandomNumbers& random );
private:
    Math::Toleranz<double> m_Toleranz;

    std::array<RandomNumbers, NUM_THREADS> RandomGenerators;
    std::array<SimulationState, NUM_THREADS> States;
    std::array<std::vector<double>, NUM_THREADS> StateCollectedSampels{};

    std::seed_seq seed_generator;

    size_t m_MaxSweeps;
};
}
