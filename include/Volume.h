#pragma once
#include "Vector.h"
#include "Constants.h"

#include <cstddef>
#include <memory>
#include <random>

using Vec3D = Math::Vec3D;

namespace MonteCarlo 
{

class IVolume
{
public:
    virtual ~IVolume() = default;

    [[nodiscard]] virtual auto getVolume() const -> double = 0;
    [[nodiscard]] virtual auto clone() const -> std::shared_ptr<IVolume> = 0;
    [[nodiscard]] virtual auto getRandomPointInVolume(std::mt19937& generator) -> Vec3D = 0;
    [[nodiscard]] virtual auto isPointInVolume( const Vec3D& Point ) -> bool = 0;
};

class BoxVolume : public IVolume
{
public:
    [[nodiscard]] auto getVolume() const -> double override 
    { 
        double erg = 8.0; 
        for( size_t i = 0; i < m_HalfExtent.size(); ++i) 
            erg *= m_HalfExtent[i]; 

        return erg;
    }
    [[nodiscard]] auto getRandomPointInVolume(std::mt19937& generator) -> Vec3D override 
    {
        Vec3D erg;

        for( size_t koord = 0; koord < Dim; ++koord )
            erg[koord] = m_RndmDistros[koord](generator);

        return erg;
    }
    [[nodiscard]] auto isPointInVolume( const Vec3D& Point ) -> bool override 
    {
        for( size_t i = 0; i < Point.size(); ++i )
            if( Point[i] > m_HalfExtent[i] || Point[i] < -m_HalfExtent[i] )
                return false;

        return true;
    }

    [[nodiscard]] auto clone() const -> std::shared_ptr<IVolume> override { return std::make_shared<BoxVolume>(m_HalfExtent); }

public:
    BoxVolume( Vec3D HalfExtent ) : m_HalfExtent(std::move(HalfExtent))
    {
        for( size_t i = 0; i < Dim; ++i )
            m_RndmDistros[i] = std::uniform_real_distribution<>(-m_HalfExtent[i], m_HalfExtent[i]); 
    } 
    BoxVolume( const BoxVolume& ) = default;
    BoxVolume( BoxVolume&& )  noexcept = default;
    ~BoxVolume() override = default;

private:
    Vec3D m_HalfExtent;
    std::array<std::uniform_real_distribution<>, Dim> m_RndmDistros;
};
    
}
