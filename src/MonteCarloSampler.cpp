#include "MonteCarloSampler.h"



namespace MonteCarlo
{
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
auto AttemptMove( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random ) -> double
{
    auto randomEntity = static_cast<size_t>(random.EntityDistribution(random.generator));
    Vec3D PositionPrev = State.m_EntityPositions[randomEntity];
    double EntityEnergyPrev = Potential->getEntityPotentialEnergy(State, randomEntity);

    auto NumEntitys = static_cast<double>(State.m_EntityPositions.size());

    State.m_EntityPositions[randomEntity] = State.m_Volume->getRandomPointInVolume(random.generator);
    double EntityEnergynew = Potential->getEntityPotentialEnergy(State, randomEntity);

    double EnergyDelta = EntityEnergynew - EntityEnergyPrev;

    if( isChangeAccepted(State, EnergyDelta, random) )
        KompositionEnergy += (EnergyDelta/NumEntitys);
    else 
        State.m_EntityPositions[randomEntity] = PositionPrev;

    return KompositionEnergy;
}

auto Sweep( SimulationState& State, double KompositionEnergy, std::shared_ptr<IPotential> Potential, RandomNumbers& random) -> double
{
    double EnergyNew = KompositionEnergy;
    for( size_t i = 0; i < State.m_EntityPositions.size(); ++i )
        EnergyNew = AttemptMove(State, EnergyNew, Potential, random);

    return EnergyNew;
}
}
