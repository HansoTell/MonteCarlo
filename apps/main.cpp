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

void generateInitialKomposition( SimulationState& State, RandomNumbers& random )
{
    for( auto& Entity : State.m_EntityPositions )
        Entity = State.m_Volume->getRandomPointInVolume(random.generator);
}

//Attempt Move return only an Energy delta 
auto AttemptMove( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random ) -> double
{
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));
    Vec3D PositionPrev = State.m_EntityPositions[randomEntity];

    auto NumEntitys = static_cast<double>(State.m_EntityPositions.size());

    State.m_EntityPositions[randomEntity] = State.m_Volume->getRandomPointInVolume(random.generator);
    double EnergyNew = Potential->getPotentialEnergy(State) / static_cast<double>(State.m_EntityPositions.size());
    //Brauchen hier Methode die Energy Von einem Entity berechnet. Dann einmal mit pposition davor berechnen dann einmal mit position danach berechnen und abziehen
    //Das ist dann das gesamt ernergy delta das wir auch in is chaneg accepted reingeben. aber aufaddieren tuen wir das energy delta per entity

    double EnergyDelta = EnergyNew - KompositionEnergy;

    if( isChangeAccepted(State, NumEntitys * EnergyDelta, random) )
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
    double PrevEnergy = Potential->getPotentialEnergy(State)/static_cast<double>(State.m_EntityPositions.size());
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

    double PrevEnergy = Potential->getPotentialEnergy(StartingSimulationState)/static_cast<double>(StartingSimulationState.m_EntityPositions.size());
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

    std::array<RandomNumbers, NUM_THREADS> RandomGenerators;
    std::array<SimulationState, NUM_THREADS> States;
    std::array<std::vector<double>, NUM_THREADS> StateCollectedSampels{};

    for( size_t i = 0; i < NUM_THREADS; ++i )
    {
        RandomGenerators[i] = RandomNumbers
            {
                .generator=std::mt19937(seed+i), 
                .ProbabilityDistribution=std::uniform_real_distribution<>(0.0, 1.0),
                .EntityDistribution=std::uniform_int_distribution<>(0, static_cast<int>(NumEntitys)-1),
            };

        States[i] = SimulationState { .m_Volume=Volume->clone(), .m_Temperatur=Temperatur, .BoltzmanFaktor=1/(Temperatur*kb), .m_EntityPositions=std::vector<Vec3D>(NumEntitys) };
        generateInitialKomposition(States[i], RandomGenerators[i]);

        StateCollectedSampels[i].reserve(Chunk);
    }


    std::array<StatisticResult<double>, NUM_THREADS> EquilibriumResults;

    double mean_Energy_Diffrence; 
    double uncertanty_of_Diffrence;
    //Problem an diesem Ansatz wie stellen wir die Diagnose. So Machen wir ja nichts als immer weider zu starten -> Zudem wäre eine Error nachricht schön
    do {
        {
            std::array<std::jthread, NUM_THREADS> Threads;
            for( size_t i = 0; i < NUM_THREADS; ++i )
                Threads[i] = std::jthread([&] () { EquilibriumResults[i] = Equilibriung(States[i], Potential, RandomGenerators[i], Errors, Chunk); });
        }

        //TODO: Temporary
        mean_Energy_Diffrence = std::abs(EquilibriumResults[0].Mean_Value - EquilibriumResults[1].Mean_Value);
        uncertanty_of_Diffrence = std::sqrt((EquilibriumResults[0].Uncertainty * EquilibriumResults[1].Uncertainty) + (EquilibriumResults[0].Uncertainty* EquilibriumResults[1].Uncertainty));

    }while (mean_Energy_Diffrence > uncertanty_of_Diffrence);

    double MeanEnergy = 0.0;
    std::vector<double> ResultEnergys;
    ResultEnergys.reserve(EXPECTED_CHUNKS_TO_COLLECT * NUM_THREADS *  Chunk);

    do {
        {
            std::array<std::jthread, NUM_THREADS> Threads;
            for( size_t i = 0; i < NUM_THREADS; ++i )
                Threads[i] = std::jthread([&](){ CollectSampels(StateCollectedSampels[i], States[i],  Potential, Chunk, RandomGenerators[i]);});
        }


        for ( size_t i = 0; i < NUM_THREADS; ++i )
        {
            ResultEnergys.insert(ResultEnergys.end(), StateCollectedSampels[i].begin(), StateCollectedSampels[i].end());

            StateCollectedSampels[i].clear();
        }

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
