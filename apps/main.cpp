#include <array>
#include <cstdint>
#include <optional>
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
#include "Vector.h"
#include "Constants.h"
#include "Statistics.h"
#include "Simulation.h"
#include "Potential.h"
#include "Result.h"

using namespace MonteCarlo;
using namespace Math;



enum class ErrorCodes : uint8_t { NONE = 0, NOT_KONVERGED, MAX_SWEEPS_EXCEEDED }; 

template<typename T>
using Result  = Error::Result<T, ErrorCodes>;

struct RandomNumbers
{
    std::mt19937 generator;
    std::uniform_real_distribution<> ProbabilityDistribution;
    std::uniform_int_distribution<> EntityDistribution;
};

auto AcceptanceProbability( const SimulationState& State, const double EnergyDiffrence ) -> double
{
    double BoltzmanPropability = std::exp(-1 * State.BoltzmanFaktor * EnergyDiffrence);
    return std::min(1.0, BoltzmanPropability); 
}

auto isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool 
{ 
    double prob = AcceptanceProbability(State, EnergyDiffrence);

    if( prob == 1.0 )
        return true;

    double rndm_Number = random.ProbabilityDistribution(random.generator);

    return rndm_Number <= prob;
}

void generateInitialKomposition( SimulationState& State, RandomNumbers& random )
{
    for( auto& Entity : State.m_EntityPositions )
        Entity = State.m_Volume->getRandomPointInVolume(random.generator);
}

auto AttemptMove( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random ) -> double
{
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));
    Vec3D PositionPrev = State.m_EntityPositions[randomEntity];
    double EntityEnergyPrev = Potential->getEntityPotentialEnergy(State, randomEntity);

    auto NumEntitys = static_cast<double>(State.m_EntityPositions.size());

    State.m_EntityPositions[randomEntity] = State.m_Volume->getRandomPointInVolume(random.generator);
    double EntityEnergynew = Potential->getEntityPotentialEnergy(State, randomEntity);

    double EnergyDelta = EntityEnergynew - EntityEnergyPrev;

    if( isChangeAccepted(State, EnergyDelta, random) )
        KompositionEnergy += (EnergyDelta/NumEntitys);
    else 
        State.m_EntityPositions[randomEntity] = PositionPrev;

    return KompositionEnergy;
}

auto Sweep( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random) -> double
{
    double EnergyNew = KompositionEnergy;
    for( size_t i = 0; i < State.m_EntityPositions.size(); ++i )
        EnergyNew = AttemptMove(State, EnergyNew, Potential, random);

    return EnergyNew;
}

class ConvergenceMonitor
{
public:
    ConvergenceMonitor( uint64_t Chunk, uint16_t CancelationLimit, Toleranz<double> Errors ) : m_ChunkSize(Chunk), m_CancelationLimit(CancelationLimit), m_Errors(Errors)
    {
        m_SweepEnergys.reserve(m_ChunkSize);
    }
public:
    void AddSample(double Energy)
    {
        m_SweepEnergys.push_back(Energy);

        if( m_SweepEnergys.size()%m_ChunkSize == 0)
            EvaluateChunk();
    }

    [[nodiscard]] auto Converged() const -> bool { return m_CancelationLimit <= m_KonvergenceCounter; }
private:
    void EvaluateChunk()
    {
        const double AveragePotentialEnergy = Mean<double>(std::span<const double>(m_SweepEnergys));

        if(m_LastAvrage.has_value())
            m_KonvergenceCounter = (std::abs(AveragePotentialEnergy- *m_LastAvrage) < m_Errors.Absolute_Toleranz + (m_Errors.Relativ_Toleranz * std::max(std::abs(*m_LastAvrage), std::abs(AveragePotentialEnergy))) ) ? ++m_KonvergenceCounter : 0;

        m_LastAvrage = AveragePotentialEnergy;

        m_SweepEnergys.clear();
    }

private:
    std::vector<double> m_SweepEnergys;
    std::optional<double> m_LastAvrage;
    uint16_t m_KonvergenceCounter = 0;

    const uint64_t m_ChunkSize;
    const uint16_t m_CancelationLimit;
    const Toleranz<double> m_Errors;
};

void CollectSampels( std::vector<double>& outSampels, SimulationState& State, std::shared_ptr<IPotential> Potential, size_t NumSampels, RandomNumbers& random )
{
    double PrevEnergy = Potential->getPotentialEnergy(State)/static_cast<double>(State.m_EntityPositions.size());
    while( outSampels.size() < NumSampels )
    {
        auto NewEnergy = Sweep(State, PrevEnergy, Potential, random);

        outSampels.push_back(NewEnergy);
        PrevEnergy = NewEnergy;
    }
}

auto Equilibriung( SimulationState& StartingSimulationState, std::shared_ptr<IPotential> Potential, RandomNumbers& random, const Toleranz<double>& Errors, uint64_t ChunkSize ) -> std::vector<double> 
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
            return Error::make_error(ErrorCodes::NOT_KONVERGED, "Max Number of Equilibrium Retrys Exceeded");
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
            return Error::make_error(ErrorCodes::MAX_SWEEPS_EXCEEDED, "Desired Uncertainty Could not be reached in Maximum Allowed Sweeps");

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
