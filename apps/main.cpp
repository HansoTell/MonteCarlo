#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <random>
#include <cfenv>

#include "Volume.h"
#include "Statistics.h"
#include "Potential.h"
#include "Result.h"
#include "Errors.h"
#include <Random.h>
#include "Simulation.h"

using namespace MonteCarlo;
using namespace Math;

template<typename T>
using Result  = Error::Result<T, ErrorCodes>;

int main( int argc, char* argv[] )
{
    feenableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
    assert(argc >= 2);
    assert(std::atoi(argv[1]) > 0);

    auto NumEntitys = static_cast<size_t>(std::atoi(argv[1]));
    auto seed = static_cast<size_t>(std::atoi(argv[2]));

    if( seed == 0 ) 
    {
        std::random_device rd;
        seed = rd();
    }

    double Temperatur = 0.0;
    std::shared_ptr<IVolume> volume = std::make_shared<BoxVolume>(Vec3D{ 0.0, 0.0, 0.0}); 
    std::shared_ptr<IPotential> Potential = std::make_shared<LennardJonesPotential>(0.0, 0.0);
    Toleranz<double> Errors { .Absolute_Toleranz=1e-3, .Relativ_Toleranz=1e-3 };


    MonteCarloSimulation Simulation(volume, Potential, Temperatur, NumEntitys, seed);

    auto erg = Simulation.Simulate( 200000, Errors );

    if(erg.isOK())
        std::cout << "Avergae Potential Energy: "<< erg.value().Mean_Value << " +- " << erg.value().Uncertainty << "\n";
    else 
        std::cout << "Error Occured In Simulation: " << erg.error() << "\n";

    return 0;
}
