#pragma once

#include "Simulation.h"

#include <cmath>


namespace MonteCarlo 
{
class IPotential
{
public:
    virtual ~IPotential() = default;
    [[nodiscard]] virtual auto getPotentialEnergy( const SimulationState& ) const -> double = 0;
};

class LennardJonesPotential : public IPotential
{
    static constexpr double LJExponent = 6.0;
public:
    [[nodiscard]] 
    auto getPotentialEnergy( const SimulationState& State ) const -> double override
    {
        const auto& Positions = State.m_EntityPositions;
        double ResultingEnergy = 0.0;
        for( size_t i = 0; i < Positions.size(); ++i )
        {
            for( size_t j = i+1; j < Positions.size(); ++j )
            {
                const double distance = (Positions[j] - Positions[i]).EukNorm();
                const double LJConstant = m_sigma / distance;
                ResultingEnergy += 4 * m_epsilon * ( std::pow(LJConstant, 2 * LJExponent) - std::pow(LJConstant, LJExponent) );
            }
        }

        return ResultingEnergy;
    }
public:
    LennardJonesPotential( double epsilon, double sigma ) : m_epsilon(epsilon), m_sigma(sigma) {}
private:
    double m_epsilon;
    double m_sigma;
};
    
}
