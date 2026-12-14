#include "PeriodicBorderConditions.h"
#include "Volume.h"


namespace MonteCarlo 
{
PeriodicBorderConditions::PeriodicBorderConditions( BoxVolume Volume ) : m_SystemVolume(std::move(Volume)), m_MovementSuggestionVolume(Vec3D{ InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius }){}

PeriodicBorderConditions::PeriodicBorderConditions(const PeriodicBorderConditions& other ) : m_SystemVolume(other.m_SystemVolume), m_MovementSuggestionVolume(other.m_MovementSuggestionVolume) {}

auto PeriodicBorderConditions::ProposeDisplacement( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> Vec3D
{
    auto Displacement = m_MovementSuggestionVolume.getRandomPointInVolume(generator);

    auto NewPosition = EntityPositions[EntityIdx] + Displacement;

    m_SystemVolume.ClipPointToVolume(NewPosition);

    return NewPosition;
}

auto PeriodicBorderConditions::CalculateEnergyDifference( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) -> double
{
    //Energy berechnen mit dem min image kriterium und cutoff. Mit der Alten Energy vergleiche oder so -> + Ist schwierig das jetzt so komishc zu machen das ist shcon anstrengend
    //sollte erst den rahmen setzten 





}

}
