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
    [[nodiscard]] virtual auto TotalEnergy( const SimulationState& State ) const -> double = 0; 
    virtual void SetAdaptive(bool isAdaptive ){}
};

class StandartSamplerFunctinoal : public MonteCarloSampler
{
public:
    auto AttemptMove( SimulationState& State, double KompositionEnergy, RandomNumbers& random ) -> double override;
    [[nodiscard]] 
    auto TotalEnergy( const SimulationState& State ) const -> double override;  
public:
    StandartSamplerFunctinoal( std::unique_ptr<IPotential> Potential) : m_Potential(std::move(Potential)) {}
    StandartSamplerFunctinoal(const StandartSamplerFunctinoal&) = delete;
    StandartSamplerFunctinoal(StandartSamplerFunctinoal&&) noexcept = default;
    ~StandartSamplerFunctinoal() override = default;
private:
    auto AcceptanceProbability( const SimulationState& State, double EnergyDiffrence ) -> double;
    auto isChangeAccepted( const SimulationState& State, double EnergyDiffrence,  RandomNumbers& random ) -> bool ;
private:
    std::unique_ptr<IPotential> m_Potential;
};
}
