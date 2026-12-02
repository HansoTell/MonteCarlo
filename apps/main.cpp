#include <array>
#include <cstdint>
#include <functional>
#include <numeric>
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

#include "Vector.h"

using Vec3D = Math::Vec3D;


constexpr double kb = 1.380649e-23;
constexpr size_t Dim = 3;

struct Result
{
    double Mean_Value;
    double Std;
};

struct RandomNumbers
{
    std::mt19937 generator;
    std::uniform_real_distribution<> ProbabilityDistribution;
    std::uniform_int_distribution<> EntityDistribution;
    std::array<std::uniform_real_distribution<>, Dim> VolumeDistributions;
};

struct Toleranz{ double Absolute_Toleranz, Relativ_Tolerenz; };

struct Volume{ Vec3D Extent; };

struct SimulationState
{
    Volume m_Volume;
    double m_Temperatur;
    double BoltzmanFaktor;
    std::vector<Vec3D> m_EntityPositions; 
};

class IPotential
{
public:
    virtual ~IPotential() = default;
    virtual auto getPotentialEnergy( const SimulationState& ) -> double = 0;
};

class LennardJonesPotential : public IPotential
{
    static constexpr double LJExponent = 6.0;
public:
    auto getPotentialEnergy( const SimulationState& State ) -> double override
    {
        const auto& Positions = State.m_EntityPositions;
        double ResultingEnergy = 0.0;
        for( size_t i = 0; i < Positions.size(); ++i )
        {
            for( size_t j = i+1; j < Positions.size(); ++j )
            {
                const double distance = (Positions[j] - Positions[i]).EukNorm();
                const double LJConstant = m_sigma / distance;
                ResultingEnergy += 4 * m_epsilon * ( std::pow(LJConstant, 2 * LJExponent) - std::pow(LJConstant, LJExponent) );
            }
        }

        return ResultingEnergy;
    }
public:
    LennardJonesPotential( double epsilon, double sigma ) : m_epsilon(epsilon), m_sigma(sigma) {}
private:
    double m_epsilon;
    double m_sigma;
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

void generateInitialKomposition( std::vector<Vec3D>& outPositions, RandomNumbers& random )
{
    for( auto& Entity : outPositions )
        for( size_t koord = 0; koord < Dim; ++koord )
            Entity[koord] = random.VolumeDistributions[koord](random.generator);
}

auto generateNewPosition( RandomNumbers& random ) -> Vec3D
{
    Vec3D res;
    for( size_t i = 0; i < Dim; ++i )
        res[i] = random.VolumeDistributions[i](random.generator);

    return res;
}

auto AveragePotentialEnergys( std::span<const double> Energys ) -> double
{
    double erg = 0.0;
    for( const auto& E : Energys )
        erg += E;

    return erg / (double) Energys.size();
}

auto Sweep( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random ) -> std::optional<double>
{
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));
    Vec3D PositionPrev = State.m_EntityPositions[randomEntity];

    State.m_EntityPositions[randomEntity] = generateNewPosition(random);
    double EnergyNew = Potential->getPotentialEnergy(State);

    double EnergyDelta = EnergyNew - KompositionEnergy;

    if( isChangeAccepted(State, EnergyDelta, random) )
    {
        KompositionEnergy = EnergyNew;
        return KompositionEnergy;
    }

    State.m_EntityPositions[randomEntity] = PositionPrev;
    return std::nullopt;
}


class ConvergenceMonitor
{
private:
    static constexpr uint64_t NUM_CHUNKS_TO_COLELCT_FOR_MEAN = 5;
    static constexpr size_t EXPECTED_CHUNKS_TO_COLLECT_IN_EQUILIBRIUNG = 20;
public:
    ConvergenceMonitor( size_t NumEntitys, uint64_t Chunk, uint16_t CancelationLimit, Toleranz Errors ) : m_ChunkSize(Chunk), m_CancelationLimit(CancelationLimit), m_Errors(Errors), m_NumEntitys(NumEntitys) 
    {
        m_SweepEnergys.reserve(EXPECTED_CHUNKS_TO_COLLECT_IN_EQUILIBRIUNG * m_ChunkSize);
    }
public:
    void AddSample(double Energy)
    {
        m_SweepEnergys.push_back(Energy);

        if( !isEquibriliert && m_SweepEnergys.size()%m_ChunkSize == 0)
            EvaluateChunk();
    }

    [[nodiscard]] auto Converged() const -> bool { return m_CancelationLimit <= m_KonvergenceCounter; }
private:
    void EvaluateChunk()
    {
        const double Average = AveragePotentialEnergys(std::span<const double>(m_SweepEnergys).last(m_ChunkSize));
        const double AveragePerEntity = Average/static_cast<double>(m_NumEntitys);

        if(m_LastAvrage.has_value())
            m_KonvergenceCounter = (std::abs(Average - *m_LastAvrage) < m_Errors.Absolute_Toleranz + (m_Errors.Relativ_Tolerenz * std::max(std::abs(*m_LastAvrage), std::abs(AveragePerEntity))) ) ? ++m_KonvergenceCounter : 0;

        m_LastAvrage = AveragePerEntity;
    }

private:
    std::vector<double> m_SweepEnergys;
    std::optional<double> m_LastAvrage;
    uint16_t m_KonvergenceCounter = 0;

    const uint64_t m_ChunkSize;
    const uint16_t m_CancelationLimit;
    const Toleranz m_Errors;
    const size_t m_NumEntitys;

    bool isEquibriliert = false;
};

auto StandartDevience( std::span<const double> Values, double Mean ) -> double
{
    const double sq_sum = std::transform_reduce(Values.begin(), Values.end(), 0.0, std::plus<>{}, [Mean](double x)->double{ return (x - Mean)*(x - Mean); });

    return std::sqrt( sq_sum / (static_cast<double>(Values.size() - 1 )));
}

auto Mean( std::span<const double> Values, double init ) -> double { return std::reduce(Values.begin(), Values.end(), init)/static_cast<double>(Values.size()); }

auto getMean( std::span<const double> Values ) -> Result
{
    auto mean = Mean(Values, 0.0);
    auto std = StandartDevience(Values, mean);

    return { .Mean_Value=mean, .Std=std };
} 

void CollectSampels( std::vector<double>& outSampels, SimulationState& State, std::shared_ptr<IPotential> Potential, size_t NumSampels, RandomNumbers& random )
{
    double PrevEnergy = Potential->getPotentialEnergy(State);
    while( outSampels.size() < NumSampels )
    {
        auto NewEnergy = Sweep(State, PrevEnergy, Potential, random);

        if(!NewEnergy.has_value())
            continue;

        outSampels.push_back(*NewEnergy);
        PrevEnergy = *NewEnergy;
    }
}

auto Equilibriung( SimulationState& StartingSimulationState, std::shared_ptr<IPotential> Potential, RandomNumbers& random, const Toleranz& Errors, uint64_t ChunkSize ) -> Result 
{
    //Beides Heuristisch gewählt
    constexpr uint16_t CancelationLimit = 5;
    constexpr uint64_t NUM_CHUNKS_TO_COLELCT_FOR_MEAN = 10;

    ConvergenceMonitor Monitor(StartingSimulationState.m_EntityPositions.size(), ChunkSize, CancelationLimit, Errors);

    double PrevEnergy = Potential->getPotentialEnergy(StartingSimulationState);
    Monitor.AddSample(PrevEnergy);

    while ( !Monitor.Converged() ) 
    {
        auto NewEnergy = Sweep(StartingSimulationState, PrevEnergy, Potential, random);

        if(!NewEnergy.has_value())
            continue;

        Monitor.AddSample(*NewEnergy);
        PrevEnergy = *NewEnergy;
    }

    std::vector<double> CollectedEnergys;
    CollectedEnergys.reserve(NUM_CHUNKS_TO_COLELCT_FOR_MEAN * ChunkSize);
    CollectSampels(CollectedEnergys, StartingSimulationState, Potential, NUM_CHUNKS_TO_COLELCT_FOR_MEAN * ChunkSize, random);

    return getMean(CollectedEnergys);
}

auto AutoKorrelation( std::span<const double> Energys, double NormValue, double MeanEnergy, size_t k ) -> double
{
    double erg = 0.0;

    for( size_t i = 0; i < Energys.size()-k; ++i )
        erg += (Energys[i] - MeanEnergy) * (Energys[i+k] - MeanEnergy);

    return erg/NormValue;
}

auto IntegratedAutoCorrelation( std::span<const double> Energys, double Mean ) -> double
{
    double NormVal = std::transform_reduce(Energys.begin(), Energys.end(), 0.0, std::plus<>{}, [&Mean](double x)
                                           -> double {
                                               return (x - Mean)*(x - Mean);
                                           });
    double integratedCorrelation = 0.5;
    for( size_t i = 1; i < Energys.size(); ++i )
        integratedCorrelation += AutoKorrelation( Energys, NormVal, Mean, i);

    return integratedCorrelation;
}

auto isAccurateEnough( std::span<const double> EnergyValues, double MeanEnergy, size_t NumEntitys, Toleranz MaxError ) -> bool
{
    double NewStd = StandartDevience(EnergyValues, MeanEnergy);

    double KorrelationFaktor = IntegratedAutoCorrelation(EnergyValues, MeanEnergy );
    double EffektiveSampels = static_cast<double>(EnergyValues.size()) / (2*KorrelationFaktor);

    double Effektive_Uncertainty = NewStd / (std::sqrt(EffektiveSampels));

    double desired_Uncertainty = MaxError.Absolute_Toleranz + (MaxError.Relativ_Tolerenz * std::abs(MeanEnergy/static_cast<double>(NumEntitys)));

    return Effektive_Uncertainty < desired_Uncertainty;
}

[[nodiscard]]
auto Simulate( Volume volume, double Temperatur, size_t NumEntitys, size_t seed, std::shared_ptr<IPotential> Potential, Toleranz Errors ) -> double
{
    //Completle Heuristic
    constexpr uint64_t Chunk = 1000;
    constexpr uint64_t EXPECTED_CHUNKS_TO_COLLECT = 50;
    constexpr size_t NUM_THREADS = 2;

    RandomNumbers random
        { 
            .generator=std::mt19937(seed), 
            .ProbabilityDistribution=std::uniform_real_distribution<>(0.0, 1.0),
            .EntityDistribution=std::uniform_int_distribution<>(0, static_cast<int>(NumEntitys)),
            .VolumeDistributions={
                std::uniform_real_distribution<> (0.0, volume.Extent[0]),
                std::uniform_real_distribution<> (0.0, volume.Extent[1]),
                std::uniform_real_distribution<> (0.0, volume.Extent[2])
            }
        };

    SimulationState State1 { .m_Volume=volume, .m_Temperatur=Temperatur, .BoltzmanFaktor=1/(Temperatur*kb), .m_EntityPositions=std::vector<Vec3D>(NumEntitys) };
    SimulationState State2 { .m_Volume=volume, .m_Temperatur=Temperatur, .BoltzmanFaktor=1/(Temperatur*kb), .m_EntityPositions=std::vector<Vec3D>(NumEntitys) };

    generateInitialKomposition(State1.m_EntityPositions, random);
    generateInitialKomposition(State2.m_EntityPositions, random);

    Result EquibilierungsResults1; 
    Result EquibilierungsResults2;
    double mean_Energy_Diffrence; 
    double uncertanty_of_Diffrence;
    //Problem an diesem Ansatz wie stellen wir die Diagnose. So Machen wir ja nichts als immer weider zu starten -> Zudem wäre eine Error nachricht schön
    do {
        {
            std::jthread t1([&] () { EquibilierungsResults1 = Equilibriung(State1, Potential, random, Errors, Chunk); });
            std::jthread t2([&] () { EquibilierungsResults2 = Equilibriung(State2, Potential, random, Errors, Chunk); });
        }

        mean_Energy_Diffrence = std::abs(EquibilierungsResults1.Mean_Value - EquibilierungsResults2.Mean_Value);
        uncertanty_of_Diffrence = std::sqrt((EquibilierungsResults1.Std * EquibilierungsResults1.Std) + (EquibilierungsResults2.Std * EquibilierungsResults2.Std));

    }while (mean_Energy_Diffrence > uncertanty_of_Diffrence);

    double MeanEnergy = 0.0;
    std::vector<double> ResultEnergys;
    std::span<double> ResultEnergysSpan(ResultEnergys); 
    ResultEnergys.reserve(EXPECTED_CHUNKS_TO_COLLECT * Chunk);

    std::vector<double> ChunkCollectedSampels1;
    std::vector<double> ChunkCollectedSampels2;
    ChunkCollectedSampels1.reserve(Chunk);
    ChunkCollectedSampels2.reserve(Chunk);
    do {
        {
            std::jthread t1([&](){ CollectSampels(ChunkCollectedSampels1, State1,  Potential, Chunk, random);});
            std::jthread t2([&](){ CollectSampels(ChunkCollectedSampels2, State2,  Potential, Chunk, random);});
        }

        ResultEnergys.insert(ResultEnergys.end(), ChunkCollectedSampels1.begin(), ChunkCollectedSampels1.end());
        ResultEnergys.insert(ResultEnergys.end(), ChunkCollectedSampels2.begin(), ChunkCollectedSampels2.end());

        ChunkCollectedSampels1.clear();
        ChunkCollectedSampels2.clear();

        MeanEnergy = Mean(ResultEnergysSpan.last(NUM_THREADS * Chunk), MeanEnergy);

    }while (!isAccurateEnough(ResultEnergysSpan, MeanEnergy, NumEntitys, Errors));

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
    Volume volume { Vec3D{0.0, 0.0, 0.0} };
    std::shared_ptr<IPotential> Potential = std::make_shared<LennardJonesPotential>(0.0, 0.0);
    Toleranz Errors { .Absolute_Toleranz=1e-3, .Relativ_Tolerenz=1e-3 };

    double erg = Simulate(volume, Temperatur, NumEntitys, seed, std::move(Potential), Errors);

    std::cout << "Avergae Potential Energy: "<< erg << "\n";

    return 0;
}
