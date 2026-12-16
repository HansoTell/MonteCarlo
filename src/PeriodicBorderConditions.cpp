#include "PeriodicBorderConditions.h"
#include "Constants.h"
#include "SimulationState.h"
#include "Volume.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <memory>


namespace MonteCarlo 
{
PeriodicBorderConditions::PeriodicBorderConditions( BoxVolume Volume, std::unique_ptr<IPotential> Potential ) 
    : m_SystemVolume(std::move(Volume)), 
    m_Potential(std::move(Potential)),
    m_MovementSuggestionVolume(Vec3D{ InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius }){}

PeriodicBorderConditions::PeriodicBorderConditions(const PeriodicBorderConditions& other ) 
    : m_SystemVolume(other.m_SystemVolume), 
    m_Potential(other.m_Potential->clone()),
    m_MovementSuggestionVolume(other.m_MovementSuggestionVolume),
    m_WindowAcceptedMoves(other.m_WindowAcceptedMoves),
    m_OverallMoves(other.m_OverallMoves){}

auto PeriodicBorderConditions::Sweep( SimulationState& State, double KompositionEnergy, RandomNumbers& random) -> double 
{
    double SweepEnergy = MonteCarloSampler::Sweep(State, KompositionEnergy, random );

    if( m_isAdaptive )
        RecalculateSuggestionVolume();

    return SweepEnergy;
}

auto PeriodicBorderConditions::AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double 
{
    std::span<Vec3D> EntityPositions = State.m_EntityPositions;
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));

    auto OldPosition = EntityPositions[randomEntity];
    auto NewPosition = ProposeDisplacement(EntityPositions, randomEntity, random.generator);

    double OldEnergy = CalculateEntityEnergy(EntityPositions, randomEntity);
    EntityPositions[randomEntity] = NewPosition;
    double NewEnergy = CalculateEntityEnergy(EntityPositions, randomEntity);

    double DeltaEnergy = NewEnergy - OldEnergy;
    
    if( isChangeAccepted(State, DeltaEnergy, random) )
    {
        ++m_WindowAcceptedMoves;
        KompositionEnergy += (DeltaEnergy/static_cast<double>(State.NumEntitys));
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

auto PeriodicBorderConditions::CalculateEntityEnergy( std::span<const Vec3D> EntityPositions, size_t EntityIdx ) const -> double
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

void PeriodicBorderConditions::RecalculateSuggestionVolume()  
{
    assert(m_WindowAcceptedMoves != 0);
    assert(m_OverallMoves != 0);

    double AcceptancePropability = static_cast<double>(m_WindowAcceptedMoves)/static_cast<double>(m_OverallMoves);
    double factor = std::exp(Gamma * (AcceptancePropability - TargetAcceptancePropability)); 
    Vec3D MomExtent = m_MovementSuggestionVolume.getHalfExtent();
    Vec3D VolumeExtent = m_SystemVolume.getHalfExtent();
    for( size_t Axis = 0; Axis < Dim; ++Axis )
        MomExtent[Axis] = std::clamp(MomExtent[Axis] * factor, MinStep, VolumeExtent[Axis]);

    m_MovementSuggestionVolume.setHalfExtent(MomExtent);

    m_WindowAcceptedMoves = 0;
    m_OverallMoves = 0;
}

auto PeriodicBorderConditions::TotalEnergy( const SimulationState& State ) const -> double 
{
    double TotalEnergy = 0.0;
    for( size_t i = 0; i < State.NumEntitys; ++i )
        TotalEnergy += CalculateEntityEnergy(State.m_EntityPositions, i);

    return TotalEnergy/static_cast<double>(State.NumEntitys);
}
}
