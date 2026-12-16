#include "MonteCarloSampler.h"

namespace MonteCarlo
{
auto StandartSamplerFunctinoal::AcceptanceProbability( const SimulationState& State, const double EnergyDiffrence ) -> double
{
    if( EnergyDiffrence <= 0 ) return 1.0;

    double BoltzmanPropability = std::exp(-1 * State.BoltzmanFaktor * EnergyDiffrence);
    return BoltzmanPropability; 
}

auto StandartSamplerFunctinoal::isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool 
{ 
    double prob = AcceptanceProbability(State, EnergyDiffrence);

    if( prob == 1.0 )
        return true;

    double rndm_Number = random.ProbabilityDistribution(random.generator);

    return rndm_Number < prob;
}
auto StandartSamplerFunctinoal::AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double
{
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));
    Vec3D PositionPrev = State.m_EntityPositions[randomEntity];
    double EntityEnergyPrev = m_Potential->getEntityPotentialEnergy(State, randomEntity);

    auto NumEntitys = static_cast<double>(State.m_EntityPositions.size());

    State.m_EntityPositions[randomEntity] = State.m_Volume.getRandomPointInVolume(random.generator);
    double EntityEnergynew = m_Potential->getEntityPotentialEnergy(State, randomEntity);

    double EnergyDelta = EntityEnergynew - EntityEnergyPrev;

    if( isChangeAccepted(State, EnergyDelta, random) )
        KompositionEnergy += (EnergyDelta/NumEntitys);
    else 
        State.m_EntityPositions[randomEntity] = PositionPrev;

    return KompositionEnergy;
}
auto StandartSamplerFunctinoal::TotalEnergy( const SimulationState& State ) const -> double  
{
    return m_Potential->getPotentialEnergy(State)/static_cast<double>(State.m_EntityPositions.size());
} 
}
