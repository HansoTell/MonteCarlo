#pragma once

#include <random>

namespace MonteCarlo 
{
    struct RandomNumbers
    {
        std::mt19937 generator;
        std::uniform_real_distribution<> ProbabilityDistribution;
        std::uniform_int_distribution<> EntityDistribution;
    };
    
}
