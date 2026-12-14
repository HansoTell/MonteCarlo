#pragma once
#include "Vector.h"
#include "Constants.h"

#include <cstddef>
#include <random>

using Vec3D = Math::Vec3D;

namespace MonteCarlo 
{

class BoxVolume 
{
public:
    [[nodiscard]] 
    auto getVolume() const -> double 
    { 
        double erg = 8.0; 
        for( size_t i = 0; i < m_HalfExtent.size(); ++i) 
            erg *= m_HalfExtent[i]; 

        return erg;
    }

    [[nodiscard]] 
    auto getHalfExtent() const -> Vec3D { return m_HalfExtent; }
    void setHalfExtent( Vec3D HalfExtent ) 
    {
        m_HalfExtent = std::move(HalfExtent);

        for( size_t i = 0; i < Dim; ++i )
            m_RndmDistros[i] = std::uniform_real_distribution<>(-m_HalfExtent[i], m_HalfExtent[i]); 
    }
    [[nodiscard]] 
    auto getRandomPointInVolume( std::mt19937& generator) -> Vec3D 
    {
        Vec3D erg;

        for( size_t koord = 0; koord < Dim; ++koord )
            erg[koord] = m_RndmDistros[koord](generator);

        return erg;
    }
    [[nodiscard]] 
    auto isPointInVolume( const Vec3D& Point ) -> bool 
    {
        for( size_t i = 0; i < Point.size(); ++i )
            if( Point[i] > m_HalfExtent[i] || Point[i] < -m_HalfExtent[i] )
                return false;

        return true;
    }
    void ClipPointToVolume( Vec3D& Point )
    {
        for( size_t i = 0; i < Point.size(); ++i )
        {
            if( Point[i] > m_HalfExtent[i] )
               Point[i] -= 2*m_HalfExtent[i]; 
            if( Point[i] < -m_HalfExtent[i] )
               Point[i] += 2*m_HalfExtent[i]; 
        }
    }
public:
    BoxVolume() = default;
    BoxVolume( Vec3D HalfExtent ) : m_HalfExtent(std::move(HalfExtent))
    {
        for( size_t i = 0; i < Dim; ++i )
            m_RndmDistros[i] = std::uniform_real_distribution<>(-m_HalfExtent[i], m_HalfExtent[i]); 
    } 
    BoxVolume( const BoxVolume& other ) = default;
    BoxVolume( BoxVolume&& )  noexcept = default;
    ~BoxVolume() = default;
    auto operator=(BoxVolume& other) -> BoxVolume& = default;
    auto operator=(BoxVolume&& other) -> BoxVolume& = default;

private:
    Vec3D m_HalfExtent;
    std::array<std::uniform_real_distribution<>, Dim> m_RndmDistros;
};
}
