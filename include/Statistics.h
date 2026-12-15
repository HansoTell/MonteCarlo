#pragma once

#include <cassert>
#include <cstddef>
#include <span>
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
auto StandartDevienceSquared( std::span<const T> Values, ReturnVal Mean ) -> ReturnVal;

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto StandartDevience( std::span<const T> Values, ReturnVal Mean ) ->ReturnVal; 

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto Mean( std::span<const T> Values ) ->ReturnVal;

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto AutoKorrelation( std::span<const T> Energys, ReturnVal MeanEnergy, size_t k ) -> ReturnVal;

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto IntegratedAutoCorrelation( std::span<const T> Energys, ReturnVal Mean ) -> ReturnVal; 

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto NeedleManWunschIntegratedAutokorrelation( std::span<const T> Energys, ReturnVal Mean ) -> ReturnVal; 

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto getMean( std::span<const T> Values ) -> StatisticResult<ReturnVal>;

template<Arithmetic T, FloatingPoint ReturnVal = double>
auto CombineSampels( std::span<const std::vector<T>> SampelSeries ) -> StatisticResult<ReturnVal>;

auto GelmanRubingStatistic( std::span<const std::vector<double>> MarkovChains ) -> double;

auto areMarkovChainsKonverged( std::span<const std::vector<double>> MarkovChains ) -> bool;
}
