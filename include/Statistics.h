#pragma once

#include <cassert>
#include <numeric>
#include <span>
#include <cmath>
#include <type_traits>
#include <vector>

namespace Math 
{
template<typename T>
concept Arithmetic = std::is_arithmetic_v<T>;

template<typename T>
concept FloatingPoint = std::is_floating_point_v<T>;

template<Arithmetic T>
struct StatisticResult
{
    T Mean_Value;
    T Uncertainty;
};

template<Arithmetic T>
struct Toleranz
{
    T Absolute_Toleranz;
    T Relativ_Toleranz;
};

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto StandartDevience( std::span<const T> Values, ReturnVal Mean ) ->ReturnVal 
{
    assert(Values.size() > 1);
    const double sq_sum = std::transform_reduce(Values.begin(), Values.end(), T{0}, std::plus<>{}, [Mean](T x)->ReturnVal{ return (x - Mean)*(x - Mean); });

    return std::sqrt( sq_sum / (static_cast<ReturnVal>(Values.size() - 1 )));
}

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto Mean( std::span<const T> Values ) ->ReturnVal  {  assert(Values.size()>0); return std::reduce(Values.begin(), Values.end(), T{0})/static_cast<ReturnVal>(Values.size()); }

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto AutoKorrelation( std::span<const T> Energys, ReturnVal MeanEnergy, size_t k ) -> double
{
    assert(k < Energys.size());

    ReturnVal NormVal = std::transform_reduce(Energys.begin(), Energys.end(), T{0}, std::plus<>{}, [&MeanEnergy](T x)
                                           -> ReturnVal {
                                               return (x - MeanEnergy)*(x - MeanEnergy);
                                           });
    ReturnVal erg = ReturnVal{0};

    for( size_t i = 0; i < Energys.size()-k; ++i )
        erg += (Energys[i] - MeanEnergy) * (Energys[i+k] - MeanEnergy);

    return erg/NormVal;
}

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto IntegratedAutoCorrelation( std::span<const T> Energys, ReturnVal Mean ) -> double
{
    ReturnVal integratedCorrelation = 0.5;
    for( size_t i = 1; i < Energys.size(); ++i )
        integratedCorrelation += AutoKorrelation<T, ReturnVal>( Energys, Mean, i);

    return integratedCorrelation;
}

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto getMean( std::span<const T> Values ) -> StatisticResult<ReturnVal>
{
    auto mean = Mean<T, ReturnVal>(Values);
    auto std = StandartDevience<T, ReturnVal>(Values, mean);

    auto KorrelationFaktor = IntegratedAutoCorrelation<T, ReturnVal>(Values, mean);
    auto EffektiveSampels = static_cast<ReturnVal>(Values.size()) / (2*KorrelationFaktor);

    ReturnVal Effektive_Uncertainty = std / (std::sqrt(EffektiveSampels));

    return { .Mean_Value=mean, .Uncertainty=Effektive_Uncertainty };
} 

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto CombineSampels( std::span<const std::vector<T>> SampelSeries ) -> StatisticResult<ReturnVal>
{
    ReturnVal combined_Mean_Times_Inverse_Uncertainty_Squared = ReturnVal{0};
    ReturnVal combined_Uncertainty_Inverse_Squared = ReturnVal{0};

    for( const auto& Series : SampelSeries )
    {
        auto Stats = getMean<T, ReturnVal>(Series);
        auto SeriesUncertaintySquared = Stats.Uncertainty * Stats.Uncertainty;

        combined_Mean_Times_Inverse_Uncertainty_Squared += Stats.Mean_Value/SeriesUncertaintySquared;
        combined_Uncertainty_Inverse_Squared += 1/SeriesUncertaintySquared;
    }

    auto combined_Mean = combined_Mean_Times_Inverse_Uncertainty_Squared / combined_Uncertainty_Inverse_Squared;
    auto combined_Uncertainty = 1/std::sqrt(combined_Uncertainty_Inverse_Squared);

    return { combined_Mean, combined_Uncertainty };
}
}
