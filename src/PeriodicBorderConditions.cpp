#include "PeriodicBorderConditions.h"
#include "Volume.h"
#include <memory>


namespace MonteCarlo 
{
PeriodicBorderConditions::PeriodicBorderConditions( std::shared_ptr<IVolume> Volume ) : m_SystemVolume(std::move(Volume)), m_MovementSuggestionVolume(std::make_unique<BoxVolume>(Vec3D{ InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius })){}

PeriodicBorderConditions::PeriodicBorderConditions(const PeriodicBorderConditions& other ) : m_SystemVolume(other.m_SystemVolume->clone()) {}

auto PeriodicBorderConditions::ProposeDisplacement( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) const -> Vec3D
{
    auto Displacement = m_MovementSuggestionVolume->getRandomPointInVolume(generator);

    auto NewPosition = EntityPositions[EntityIdx] + Displacement;

    if( m_SystemVolume->isPointInVolume(NewPosition) )
        return Displacement;

}
    
}
