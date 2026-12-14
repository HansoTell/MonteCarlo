#include "PeriodicBorderConditions.h"
#include "Volume.h"
#include <cmath>
#include <cstddef>


namespace MonteCarlo 
{
PeriodicBorderConditions::PeriodicBorderConditions( BoxVolume Volume ) : m_SystemVolume(std::move(Volume)), m_MovementSuggestionVolume(Vec3D{ InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius, InitialSuggestionVolumeRadius }){}

PeriodicBorderConditions::PeriodicBorderConditions(const PeriodicBorderConditions& other ) : m_SystemVolume(other.m_SystemVolume), m_MovementSuggestionVolume(other.m_MovementSuggestionVolume) {}

auto PeriodicBorderConditions::AttemptMove( std::span<Vec3D> EntityPositions, double KompositionEnergy, RandomNumbers& random ) -> double 
{
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));

    auto OldPosition = EntityPositions[randomEntity];
    auto NewPosition = ProposeDisplacement(EntityPositions, randomEntity, random.generator);

    double OldEnergy = CalculateEnergy(EntityPositions, randomEntity, random.generator);
    EntityPositions[randomEntity] = NewPosition;
    double NewEnergy = CalculateEnergy(EntityPositions, randomEntity, random.generator);

    double DeltaEnergy = NewEnergy - OldEnergy;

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

        Energy += m_Potential->getPotentialEnergy(MicDistance);
    }

    return Energy;
}

//Attempt Move
    //isChange Ok
    //Monitoring und anpassung vorschlagsgröße

}
