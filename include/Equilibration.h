#pragma once

#include "Potential.h"
#include "SimulationState.h"
#include "Random.h"
#include "Statistics.h"
#include "MonteCarloSampler.h"

#include <optional>
#include <memory>


namespace MonteCarlo
{
class ConvergenceMonitor
{
public:
    ConvergenceMonitor( uint64_t Chunk, uint16_t CancelationLimit, Math::Toleranz<double> Errors ) : m_ChunkSize(Chunk), m_CancelationLimit(CancelationLimit), m_Errors(Errors)
    {
        m_SweepEnergys.reserve(m_ChunkSize);
    }
public:
    void AddSample(double Energy)
    {
        m_SweepEnergys.push_back(Energy);

        if( m_SweepEnergys.size()%m_ChunkSize == 0)
            EvaluateChunk();
    }

    [[nodiscard]] auto Converged() const -> bool { return m_CancelationLimit <= m_KonvergenceCounter; }
private:
    void EvaluateChunk()
    {
        const auto AveragePotentialEnergy = Math::Mean<double>(std::span<const double>(m_SweepEnergys));

        if(m_LastAvrage.has_value())
        {
            if(std::abs(AveragePotentialEnergy- *m_LastAvrage) < m_Errors.Absolute_Toleranz + (m_Errors.Relativ_Toleranz * std::max(std::abs(*m_LastAvrage), std::abs(AveragePotentialEnergy))) )
                ++m_KonvergenceCounter;
            else 
                m_KonvergenceCounter = 0;
        }

        m_LastAvrage = AveragePotentialEnergy;

        m_SweepEnergys.clear();
    }

private:
    std::vector<double> m_SweepEnergys;
    std::optional<double> m_LastAvrage;
    uint16_t m_KonvergenceCounter = 0;

    const uint64_t m_ChunkSize;
    const uint16_t m_CancelationLimit;
    const Math::Toleranz<double> m_Errors;
};

auto Equilibriung( SimulationState& StartingSimulationState, RandomNumbers& random, const Math::Toleranz<double>& Errors, uint64_t ChunkSize, std::shared_ptr<MonteCarloSampler> Sampler ) -> std::vector<double>; 
}
