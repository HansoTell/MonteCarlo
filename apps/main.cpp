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

using namespace MonteCarlo;
using namespace Math;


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

void generateInitialKomposition( std::vector<Vec3D>& outPositions, std::shared_ptr<IVolume> Volume, RandomNumbers& random )
{
    for( auto& Entity : outPositions )
        Entity = Volume->getRandomPointInVolume(random.generator);
}

auto AttemptMove( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random ) -> double
{
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));
    Vec3D PositionPrev = State.m_EntityPositions[randomEntity];

    State.m_EntityPositions[randomEntity] = State.m_Volume->getRandomPointInVolume(random.generator);
    double EnergyNew = Potential->getPotentialEnergy(State) / static_cast<double>(State.m_EntityPositions.size());

    double EnergyDelta = EnergyNew - KompositionEnergy;

    if( isChangeAccepted(State, EnergyDelta, random) )
        KompositionEnergy = EnergyNew;
    else 
        State.m_EntityPositions[randomEntity] = PositionPrev;

    return KompositionEnergy;
}


class ConvergenceMonitor
{
public:
    ConvergenceMonitor( size_t NumEntitys, uint64_t Chunk, uint16_t CancelationLimit, Toleranz<double> Errors ) : m_ChunkSize(Chunk), m_CancelationLimit(CancelationLimit), m_Errors(Errors), m_NumEntitys(NumEntitys) 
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
    const size_t m_NumEntitys;
};

void CollectSampels( std::vector<double>& outSampels, SimulationState& State, std::shared_ptr<IPotential> Potential, size_t NumSampels, RandomNumbers& random )
{
    double PrevEnergy = Potential->getPotentialEnergy(State);
    while( outSampels.size() < NumSampels )
    {
        auto NewEnergy = AttemptMove(State, PrevEnergy, Potential, random);

        outSampels.push_back(NewEnergy);
        PrevEnergy = NewEnergy;
    }
}

auto Equilibriung( SimulationState& StartingSimulationState, std::shared_ptr<IPotential> Potential, RandomNumbers& random, const Toleranz<double>& Errors, uint64_t ChunkSize ) -> StatisticResult<double> 
{
    //Beides Heuristisch gewählt
    constexpr uint16_t CancelationLimit = 5;
    constexpr uint64_t NUM_CHUNKS_TO_COLELCT_FOR_MEAN = 10;

    ConvergenceMonitor Monitor(StartingSimulationState.m_EntityPositions.size(), ChunkSize, CancelationLimit, Errors);

    double PrevEnergy = Potential->getPotentialEnergy(StartingSimulationState);
    Monitor.AddSample(PrevEnergy);

    while ( !Monitor.Converged() ) 
    {
        auto NewEnergy = AttemptMove(StartingSimulationState, PrevEnergy, Potential, random);

        Monitor.AddSample(NewEnergy);
        PrevEnergy = NewEnergy;
    }

    std::vector<double> CollectedEnergys;
    CollectedEnergys.reserve(NUM_CHUNKS_TO_COLELCT_FOR_MEAN * ChunkSize);
    CollectSampels(CollectedEnergys, StartingSimulationState, Potential, NUM_CHUNKS_TO_COLELCT_FOR_MEAN * ChunkSize, random);

    return getMean<double>(CollectedEnergys);
}

auto isAccurateEnough( std::span<const double> EnergyValues, double MeanEnergy, size_t NumEntitys, Toleranz<double> MaxError ) -> bool
{
    double NewStd = StandartDevience(EnergyValues, MeanEnergy);

    double KorrelationFaktor = IntegratedAutoCorrelation(EnergyValues, MeanEnergy );
    double EffektiveSampels = static_cast<double>(EnergyValues.size()) / (2*KorrelationFaktor);

    double Effektive_Uncertainty = NewStd / (std::sqrt(EffektiveSampels));

    double desired_Uncertainty = MaxError.Absolute_Toleranz + (MaxError.Relativ_Toleranz * std::abs(MeanEnergy));

    return Effektive_Uncertainty < desired_Uncertainty;
}

[[nodiscard]]
auto Simulate( std::shared_ptr<IVolume> Volume, double Temperatur, size_t NumEntitys, size_t seed, std::shared_ptr<IPotential> Potential, Toleranz<double> Errors ) -> double
{
    //Completle Heuristic
    constexpr uint64_t Chunk = 1000;
    constexpr uint64_t EXPECTED_CHUNKS_TO_COLLECT = 50;
    constexpr size_t NUM_THREADS = 2;
    assert(NumEntitys > 0);

    RandomNumbers random1
        { 
            .generator=std::mt19937(seed), 
            .ProbabilityDistribution=std::uniform_real_distribution<>(0.0, 1.0),
            .EntityDistribution=std::uniform_int_distribution<>(0, static_cast<int>(NumEntitys)-1),
        };
    RandomNumbers random2
        { 
            .generator=std::mt19937(seed), 
            .ProbabilityDistribution=std::uniform_real_distribution<>(0.0, 1.0),
            .EntityDistribution=std::uniform_int_distribution<>(0, static_cast<int>(NumEntitys)-1),
        };

    SimulationState State1 { .m_Volume=Volume, .m_Temperatur=Temperatur, .BoltzmanFaktor=1/(Temperatur*kb), .m_EntityPositions=std::vector<Vec3D>(NumEntitys) };
    SimulationState State2 { .m_Volume=Volume->clone(), .m_Temperatur=Temperatur, .BoltzmanFaktor=1/(Temperatur*kb), .m_EntityPositions=std::vector<Vec3D>(NumEntitys) };

    generateInitialKomposition(State1.m_EntityPositions, State1.m_Volume, random1);
    generateInitialKomposition(State2.m_EntityPositions, State2.m_Volume, random2);

    StatisticResult<double> EquibilierungsResults1; 
    StatisticResult<double> EquibilierungsResults2;
    double mean_Energy_Diffrence; 
    double uncertanty_of_Diffrence;
    //Problem an diesem Ansatz wie stellen wir die Diagnose. So Machen wir ja nichts als immer weider zu starten -> Zudem wäre eine Error nachricht schön
    do {
        {
            std::jthread t1([&] () { EquibilierungsResults1 = Equilibriung(State1, Potential, random1, Errors, Chunk); });
            std::jthread t2([&] () { EquibilierungsResults2 = Equilibriung(State2, Potential, random2, Errors, Chunk); });
        }

        mean_Energy_Diffrence = std::abs(EquibilierungsResults1.Mean_Value - EquibilierungsResults2.Mean_Value);
        uncertanty_of_Diffrence = std::sqrt((EquibilierungsResults1.Uncertainty * EquibilierungsResults1.Uncertainty) + (EquibilierungsResults2.Uncertainty* EquibilierungsResults2.Uncertainty));

    }while (mean_Energy_Diffrence > uncertanty_of_Diffrence);

    double MeanEnergy = 0.0;
    std::vector<double> ResultEnergys;
    ResultEnergys.reserve(EXPECTED_CHUNKS_TO_COLLECT * Chunk);

    std::vector<double> ChunkCollectedSampels1;
    std::vector<double> ChunkCollectedSampels2;
    ChunkCollectedSampels1.reserve(Chunk);
    ChunkCollectedSampels2.reserve(Chunk);
    do {
        {
            std::jthread t1([&](){ CollectSampels(ChunkCollectedSampels1, State1,  Potential, Chunk, random1);});
            std::jthread t2([&](){ CollectSampels(ChunkCollectedSampels2, State2,  Potential, Chunk, random2);});
        }

        ResultEnergys.insert(ResultEnergys.end(), ChunkCollectedSampels1.begin(), ChunkCollectedSampels1.end());
        ResultEnergys.insert(ResultEnergys.end(), ChunkCollectedSampels2.begin(), ChunkCollectedSampels2.end());

        ChunkCollectedSampels1.clear();
        ChunkCollectedSampels2.clear();

        MeanEnergy = Mean<double>(ResultEnergys);

    }while (!isAccurateEnough(ResultEnergys, MeanEnergy, NumEntitys, Errors));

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

    double erg = Simulate(volume, Temperatur, NumEntitys, seed, std::move(Potential), Errors);

    std::cout << "Avergae Potential Energy: "<< erg << "\n";

    return 0;
}
