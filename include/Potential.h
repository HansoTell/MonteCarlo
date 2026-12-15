#pragma once

#include "SimulationState.h"
#include "Volume.h"

#include <cmath>
#include <cstddef>
#include <memory>
#include <span>


namespace MonteCarlo 
{
class IPotential
{
public:
    virtual ~IPotential() = default;
    [[nodiscard]] virtual auto getPotentialEnergy( const SimulationState& ) const -> double = 0;
    [[nodiscard]] virtual auto getPotentialEnergy( std::span<const Vec3D> EntityPositions, size_t i, size_t j ) const -> double = 0;
    [[nodiscard]] virtual auto getPotentialEnergy( double distance ) const -> double = 0;
    [[nodiscard]] virtual auto getEntityPotentialEnergy( const SimulationState&, size_t index ) const -> double = 0;
    [[nodiscard]] virtual auto getCutOffRadius() const -> double = 0;
    [[nodiscard]] virtual auto clone() const -> std::unique_ptr<IPotential> = 0;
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

    [[nodiscard]] auto getPotentialEnergy( std::span<const Vec3D> EntityPositions, size_t i, size_t j ) const -> double override 
    {
        auto distance = EntityPositions[i] - EntityPositions[j];

        return EnergyFunction(distance.EukNorm());

    }

    [[nodiscard]] auto getPotentialEnergy( double distance ) const -> double override { return EnergyFunction(distance); }

    [[nodiscard]] auto getEntityPotentialEnergy( const SimulationState& State, size_t index ) const -> double override
    {
        const auto& Positions = State.m_EntityPositions;
        const auto& EntityPosition = Positions[index];
        double ResulitingEnergy = 0.0;
        for( size_t i = 0; i < Positions.size(); ++i )
        {
            if( i == index )
                continue;
            const double distance = (EntityPosition - Positions[i]).EukNorm();
            ResulitingEnergy += EnergyFunction(distance);
        }

        return ResulitingEnergy;
    }
    [[nodiscard]] auto getCutOffRadius() const -> double override { return 2.5 * m_sigma; }
    [[nodiscard]] auto clone() const -> std::unique_ptr<IPotential> override{ return std::make_unique<LennardJonesPotential>(m_epsilon, m_sigma); } 
public:
    LennardJonesPotential( double epsilon, double sigma ) : m_epsilon(epsilon), m_sigma(sigma) {}
private:
    [[nodiscard]] auto EnergyFunction( double distance ) const -> double
    { 
        double LJConstant = m_sigma/distance;
        return 4 * m_epsilon * ( std::pow(LJConstant, 2 * LJExponent) - std::pow(LJConstant, LJExponent) ); 
    }
private:
    double m_epsilon;
    double m_sigma;
};
    
}
