#pragma once

#include "SimulationState.h"
#include "Random.h"
#include "Potential.h"
#include <memory>
#include <utility>

namespace MonteCarlo 
{

class MonteCarloSampler
{
public:
    virtual ~MonteCarloSampler() = default;

    virtual auto AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double = 0;
    virtual auto Sweep( SimulationState& State, double KompositionEnergy, RandomNumbers& random) -> double
    {
        double EnergyNew = KompositionEnergy;
        for( size_t i = 0; i < State.m_EntityPositions.size(); ++i )
            EnergyNew = AttemptMove(State, EnergyNew, random);

        return EnergyNew;
    }
};

class StandartSamplerFunctinoal : public MonteCarloSampler
{
public:
    auto AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double override;
public:
    StandartSamplerFunctinoal( std::shared_ptr<IPotential> Potential) : m_Potential(std::move(Potential)) {}
    StandartSamplerFunctinoal(const StandartSamplerFunctinoal&) = default;
    StandartSamplerFunctinoal(StandartSamplerFunctinoal&&) noexcept = default;
    ~StandartSamplerFunctinoal() override = default;
private:
    auto AcceptanceProbability( const SimulationState& State, double EnergyDiffrence ) -> double;
    auto isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool ;
private:
    std::shared_ptr<IPotential> m_Potential;
};
}
