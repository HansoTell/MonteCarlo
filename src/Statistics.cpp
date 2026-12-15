#include "Statistics.h"

#include <cmath>
#include <numeric>
#include <ranges>

namespace Math 
{

template<Arithmetic T, FloatingPoint ReturnVal>
auto StandartDevienceSquared( std::span<const T> Values, ReturnVal Mean ) -> ReturnVal
{
    assert(Values.size() > 1);
    const double sq_sum = std::transform_reduce(Values.begin(), Values.end(), T{0}, std::plus<>{}, [Mean](T x)->ReturnVal{ return (x - Mean)*(x - Mean); });

    return  sq_sum / (static_cast<ReturnVal>(Values.size() - 1 ));
}

template<Arithmetic T, FloatingPoint ReturnVal>
auto StandartDevience( std::span<const T> Values, ReturnVal Mean ) ->ReturnVal
{
    return std::sqrt(StandartDevienceSquared<T, ReturnVal>(Values, Mean));
}

template<Arithmetic T, FloatingPoint ReturnVal>
auto Mean( std::span<const T> Values ) ->ReturnVal  {  assert(Values.size()>0); return std::reduce(Values.begin(), Values.end(), T{0})/static_cast<ReturnVal>(Values.size()); }
    
template<Arithmetic T, FloatingPoint ReturnVal>
auto AutoKorrelation( std::span<const T> Energys, ReturnVal MeanEnergy, size_t k ) -> ReturnVal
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

template<Arithmetic T, FloatingPoint ReturnVal>
auto IntegratedAutoCorrelation( std::span<const T> Energys, ReturnVal Mean ) -> ReturnVal 
{
    ReturnVal integratedCorrelation = 0.5;
    for( size_t i = 1; i < Energys.size(); ++i )
        integratedCorrelation += AutoKorrelation<T, ReturnVal>( Energys, Mean, i);

    return integratedCorrelation;
}

template<Arithmetic T, FloatingPoint ReturnVal>
auto NeedleManWunschIntegratedAutokorrelation( std::span<const T> Energys, ReturnVal Mean ) -> ReturnVal 
{
    size_t k = 0;
    size_t half = Energys.size()/2;

    ReturnVal integratedAutoKorrelation = -0.5;
    for( ; k < half; k ++)
    {
        ReturnVal Autokorrelation1 = AutoKorrelation<T, ReturnVal>(Energys, Mean, 2*k);
        ReturnVal Autokorrelation2 = AutoKorrelation<T, ReturnVal>(Energys, Mean, (2*k)+1);

        ReturnVal AutokKorrelationSum = Autokorrelation1 + Autokorrelation2;
        if( AutokKorrelationSum < ReturnVal{0} )
            break;

        integratedAutoKorrelation += AutokKorrelationSum; 
    }

    return integratedAutoKorrelation;
}

template<Arithmetic T, FloatingPoint ReturnVal>
auto getMean( std::span<const T> Values ) -> StatisticResult<ReturnVal>
{
    auto mean = Mean<T, ReturnVal>(Values);
    auto std = StandartDevience<T, ReturnVal>(Values, mean);

    auto KorrelationFaktor = NeedleManWunschIntegratedAutokorrelation<T, ReturnVal>(Values, mean);
    auto EffektiveSampels = static_cast<ReturnVal>(Values.size()) / (2*KorrelationFaktor);

    ReturnVal Effektive_Uncertainty = std / (std::sqrt(EffektiveSampels));

    return { .Mean_Value=mean, .Uncertainty=Effektive_Uncertainty };
} 

template<Arithmetic T, FloatingPoint ReturnVal>
auto CombineSampels( std::span<const std::vector<T>> SampelSeries ) -> StatisticResult<ReturnVal>
{
    auto combined_Mean_Times_Inverse_Uncertainty_Squared = ReturnVal{0};
    auto combined_Uncertainty_Inverse_Squared = ReturnVal{0};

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

auto GelmanRubingStatistic( std::span<const std::vector<double>> MarkovChains ) -> double
{
    assert(MarkovChains.size() > 1);
    for( const auto& vec : MarkovChains ) assert(vec.size() == MarkovChains[0].size());

    size_t J = MarkovChains.size();
    size_t NumSampelsPerChain = MarkovChains[0].size();

    std::vector<double> MarkovChainsMeanValue(J);
    for( size_t i = 0; i < J; ++i ) 
        MarkovChainsMeanValue[i] = Mean<double>(MarkovChains[i]);

    auto MeanofMarkovChainMeans = Mean<double>(MarkovChainsMeanValue);

    //B
    auto VarianceOfMeansOfChains =  static_cast<double>(NumSampelsPerChain) * StandartDevienceSquared<double>(MarkovChainsMeanValue, MeanofMarkovChainMeans);

    //W
    auto MarkovChainStandartDevience = std::views::iota(size_t{0}, MarkovChains.size()) | std::views::transform([&]( size_t i ){
        return StandartDevienceSquared<double>(MarkovChains[i], MarkovChainsMeanValue[i]);
    });
    double MeanVarianceOfAllChains = std::accumulate(MarkovChainStandartDevience.begin(), MarkovChainStandartDevience.end(), 0.0) / (static_cast<double>(J));

    auto NumSampelsPerChainD = static_cast<double>(NumSampelsPerChain);
    double R = (((NumSampelsPerChainD-1)/NumSampelsPerChainD) * MeanVarianceOfAllChains + (1/NumSampelsPerChainD) * VarianceOfMeansOfChains)/MeanVarianceOfAllChains;

    return std::sqrt(R);
}

auto areMarkovChainsKonverged( std::span<const std::vector<double>> MarkovChains ) -> bool
{
    constexpr double KonvergenceUpperBound = 1.01;
    std::vector<std::vector<double>> HalfChains;
    for( const auto& chain : MarkovChains )
    {
        size_t half = chain.size()/2;
        HalfChains.emplace_back(chain.begin(), chain.begin() + half);
        HalfChains.emplace_back(chain.end(), chain.end() - half);
    }
    double R = GelmanRubingStatistic(HalfChains);

    return R < KonvergenceUpperBound;
}

template auto CombineSampels<double, double>(
    std::span<const std::vector<double>>
) -> StatisticResult<double>;
}
