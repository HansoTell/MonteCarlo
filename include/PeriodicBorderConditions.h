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
    static constexpr double MinStep = 1e-4;
public:
    auto AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double override;
    auto Sweep( SimulationState& State, double KompositionEnergy, RandomNumbers& random) -> double override;
    [[nodiscard]] 
    auto TotalEnergy( const SimulationState& State ) const -> double override;
    void SetAdaptive(bool isAdaptive ) override{ m_isAdaptive = isAdaptive; }
public:
    PeriodicBorderConditions( BoxVolume Volume, std::unique_ptr<IPotential> Potential );
    PeriodicBorderConditions(const PeriodicBorderConditions& );
    PeriodicBorderConditions( PeriodicBorderConditions&& ) noexcept = default;
    ~PeriodicBorderConditions() override = default;
private:
    auto ProposeDisplacement( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> Vec3D;
    auto CalculateEntityEnergy( std::span<const Vec3D> EntityPositions, size_t EntityIdx ) const -> double;
    auto AcceptanceProbability( const SimulationState& State, double EnergyDiffrence ) -> double;
    auto isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool ;
    void RecalculateSuggestionVolume();
private:
    BoxVolume m_SystemVolume;
    std::unique_ptr<IPotential> m_Potential;

    BoxVolume m_MovementSuggestionVolume;
    size_t m_WindowAcceptedMoves{0};
    size_t m_OverallMoves{0};

    bool m_isAdaptive{true};
};
}
