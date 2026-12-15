#pragma once

#include "MonteCarloSampler.h"
#include "Potential.h"
#include "SimulationState.h"
#include "Volume.h"

#include <cstddef>
#include <memory>
#include <random>
#include <span>

namespace MonteCarlo 
{
class PeriodicBorderConditions : public MonteCarloSampler
{
private:
    static constexpr double InitialSuggestionVolumeRadius = 1.0;
    static constexpr double TargetAcceptancePropability = 0.4;
    static constexpr double Gamma = 0.5;
public:
    auto AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double override;
    auto Sweep( SimulationState& State, double KompositionEnergy, RandomNumbers& random) -> double override;
public:
    PeriodicBorderConditions( BoxVolume Volume );
    PeriodicBorderConditions(const PeriodicBorderConditions& );
    PeriodicBorderConditions( PeriodicBorderConditions&& ) noexcept = default;
    ~PeriodicBorderConditions() override = default;
private:
    auto ProposeDisplacement( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> Vec3D;
    auto CalculateEnergy( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> double;
    auto AcceptanceProbability( const SimulationState& State, double EnergyDiffrence ) -> double;
    auto isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool ;
    auto RecalculateSuggestionVolume() -> Vec3D;
private:
    BoxVolume m_SystemVolume;
    std::shared_ptr<IPotential> m_Potential;

    BoxVolume m_MovementSuggestionVolume;
    size_t m_AcceptedMoves;
    size_t m_OverallMoves;
};
}
