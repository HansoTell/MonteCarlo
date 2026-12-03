#pragma once

#include <cassert>
#include <numeric>
#include <span>
#include <cmath>
#include <type_traits>

namespace Math 
{
template<typename T>
concept Arithmetic = std::is_arithmetic_v<T>;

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

template<Arithmetic T>
auto StandartDevience( std::span<const T> Values, T Mean ) -> double
{
    assert(Values.size() > 1);
    const double sq_sum = std::transform_reduce(Values.begin(), Values.end(), T{0}, std::plus<>{}, [Mean](T x)->double{ return (x - Mean)*(x - Mean); });

    return std::sqrt( sq_sum / (static_cast<double>(Values.size() - 1 )));
}

template<Arithmetic T>
auto Mean( std::span<const T> Values ) -> double {  assert(Values.size()>0); return std::reduce(Values.begin(), Values.end(), T{0})/static_cast<double>(Values.size()); }

template<Arithmetic T>
auto getMean( std::span<const T> Values ) -> StatisticResult<T>
{
    auto mean = Mean(Values, T{0});
    auto std = StandartDevience(Values, mean);

    return { .Mean_Value=mean, .Uncertainty=std };
} 

template<Arithmetic T>
auto AutoKorrelation( std::span<const T> Energys, T MeanEnergy, size_t k ) -> double
{
    assert(k < Energys.size());

    T NormVal = std::transform_reduce(Energys.begin(), Energys.end(), T{0}, std::plus<>{}, [&MeanEnergy](T x)
                                           -> T {
                                               return (x - MeanEnergy)*(x - MeanEnergy);
                                           });
    T erg = 0.0;

    for( size_t i = 0; i < Energys.size()-k; ++i )
        erg += (Energys[i] - MeanEnergy) * (Energys[i+k] - MeanEnergy);

    return erg/NormVal;
}

template<Arithmetic T>
auto IntegratedAutoCorrelation( std::span<const T> Energys, T Mean ) -> double
{
    double integratedCorrelation = 0.5;
    for( size_t i = 1; i < Energys.size(); ++i )
        integratedCorrelation += AutoKorrelation<T>( Energys, Mean, i);

    return integratedCorrelation;
}
}
