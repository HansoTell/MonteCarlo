#include "PeriodicBorderConditions.h"
#include "SimulationState.h"
#include "Volume.h"
#include <cmath>
#include <cstddef>


namespace MonteCarlo 
{
PeriodicBorderConditions::PeriodicBorderConditions( BoxVolume Volume ) : m_SystemVolume(std::move(Volume)), m_MovementSuggestionVolume(Vec3D{ InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius }){}

PeriodicBorderConditions::PeriodicBorderConditions(const PeriodicBorderConditions& other ) : m_SystemVolume(other.m_SystemVolume), m_MovementSuggestionVolume(other.m_MovementSuggestionVolume) {}

auto PeriodicBorderConditions::Sweep( SimulationState& State, double KompositionEnergy, RandomNumbers& random) -> double 
{
    double SweepEnergy = MonteCarloSampler::Sweep(State, KompositionEnergy, random );

    RecalculateSuggestionVolume();

    return SweepEnergy;
}

auto PeriodicBorderConditions::AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double 
{
    std::span<Vec3D> EntityPositions = State.m_EntityPositions;
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));

    auto OldPosition = EntityPositions[randomEntity];
    auto NewPosition = ProposeDisplacement(EntityPositions, randomEntity, random.generator);

    double OldEnergy = CalculateEnergy(EntityPositions, randomEntity, random.generator);
    EntityPositions[randomEntity] = NewPosition;
    double NewEnergy = CalculateEnergy(EntityPositions, randomEntity, random.generator);

    double DeltaEnergy = NewEnergy - OldEnergy;
    
    if( isChangeAccepted(State, DeltaEnergy, random) )
    {
        ++m_AcceptedMoves;
        KompositionEnergy += (DeltaEnergy/static_cast<double>(EntityPositions.size()));
    }
    else 
        EntityPositions[randomEntity] = OldPosition;

    ++m_OverallMoves;

    return KompositionEnergy;
}

auto PeriodicBorderConditions::ProposeDisplacement( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> Vec3D
{
    auto Displacement = m_MovementSuggestionVolume.getRandomPointInVolume(generator);

    auto NewPosition = EntityPositions[EntityIdx] + Displacement;

    m_SystemVolume.ClipPointToVolume(NewPosition);

    return NewPosition;
}

auto PeriodicBorderConditions::CalculateEnergy( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> double
{
    double CutoffRadius = m_Potential->getCutOffRadius();
    const Vec3D& ChangedEntityPosition = EntityPositions[EntityIdx];
    double CutoffEnergy = m_Potential->getPotentialEnergy(CutoffRadius);
    double Energy = 0.0;
    for( size_t j = 0; j < EntityPositions.size(); ++j )
    {
        if( j == EntityIdx )
            continue;

        //Mic Distance
        Vec3D distanceVec;
        for( size_t Axis = 0; Axis < distanceVec.size(); ++Axis )
        {
            double KoordDistance = ChangedEntityPosition[Axis] - EntityPositions[j][Axis];
            double BoxLenght = 2 * m_SystemVolume.getHalfExtent()[Axis];
            distanceVec[Axis] = KoordDistance -  (BoxLenght * std::round(KoordDistance/BoxLenght)); 
        }
        double MicDistance = distanceVec.EukNorm();

        if( MicDistance > CutoffRadius )
            continue;

        Energy += (m_Potential->getPotentialEnergy(MicDistance) - CutoffEnergy);
    }

    return Energy;
}

auto PeriodicBorderConditions::AcceptanceProbability( const SimulationState& State, double EnergyDiffrence ) -> double
{
    double BoltzmanPropability = std::exp(-1 * State.BoltzmanFaktor * EnergyDiffrence);
    return std::min(1.0, BoltzmanPropability); 
}
auto PeriodicBorderConditions::isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool 
{ 
    double prob = AcceptanceProbability(State, EnergyDiffrence);

    if( prob == 1.0 )
        return true;

    double rndm_Number = random.ProbabilityDistribution(random.generator);

    return rndm_Number <= prob;
}

auto PeriodicBorderConditions::RecalculateSuggestionVolume() -> Vec3D 
{
    double AcceptancePropability = static_cast<double>(m_AcceptedMoves)/static_cast<double>(m_OverallMoves);

    Vec3D NewHeight = m_MovementSuggestionVolume.getHalfExtent() * std::exp(Gamma * (AcceptancePropability - TargetAcceptancePropability)); 

    return NewHeight;
}
}
