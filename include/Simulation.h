#pragma once

#include "Random.h"
#include "SimulationState.h"
#include "Potential.h"
#include "Statistics.h"
#include "Result.h"
#include "Errors.h"
#include "Volume.h"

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
    auto Simulate( size_t MaxSweeps, Math::Toleranz<double> Toleranz ) -> Result<Math::StatisticResult<double>>;

    void setTemperatur( double NewTemperatur ){ m_State.m_Temperatur = NewTemperatur; }
    void setPotential( std::shared_ptr<IPotential> Potential ) { m_Potential = Potential; }
    void setVolume ( BoxVolume Volume ) { m_State.m_Volume = std::move(Volume); }
    void setNumEntitys( size_t NumEntitys ) { m_State.NumEntitys = NumEntitys; }
public:
    MonteCarloSimulation( BoxVolume Volume, std::shared_ptr<IPotential> Potential, double Temperatur, size_t NumEntitys, size_t seed );
    MonteCarloSimulation( const MonteCarloSimulation& ) = delete;
    MonteCarloSimulation(MonteCarloSimulation&&) = delete;
    ~MonteCarloSimulation() = default;
private:
    void init();
    void generateInitialKomposition( SimulationState& State, RandomNumbers& random );
    auto isAccurateEnough( Math::StatisticResult<double> EnergyStats, Math::Toleranz<double> MaxError ) -> bool;
    void Clear();
private:
    SimulationState m_State;
    std::shared_ptr<IPotential> m_Potential;

    std::array<RandomNumbers, NUM_THREADS> RandomGenerators;
    std::array<SimulationState, NUM_THREADS> States;
    std::array<std::vector<double>, NUM_THREADS> StateCollectedSampels{};

    std::seed_seq seed_generator;
};
}
