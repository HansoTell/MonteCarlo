#pragma once

#include "MonteCarloSampler.h"
#include "Potential.h"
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
public:
    auto AttemptMove( std::span<Vec3D> EntityPositions, double KompositionEnergy, RandomNumbers& random ) -> double override;
public:
    PeriodicBorderConditions( BoxVolume Volume );
    PeriodicBorderConditions(const PeriodicBorderConditions& );
    PeriodicBorderConditions( PeriodicBorderConditions&& ) noexcept = default;
    ~PeriodicBorderConditions() override = default;
private:
    auto ProposeDisplacement( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> Vec3D;
    auto CalculateEnergy( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> double;
    
private:
    BoxVolume m_SystemVolume;
    std::shared_ptr<IPotential> m_Potential;

    //Volume in dem Das Vorgeschlagen wird -> brauchen initial radius
    BoxVolume m_MovementSuggestionVolume;
    //Daran anpassen ob größer ider kleiner machen
    double m_AcceptanceProbability;
};
}
