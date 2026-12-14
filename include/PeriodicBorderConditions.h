#pragma once

#include "Volume.h"

#include <cstddef>
#include <memory>
#include <random>
#include <span>

//Soll nicht wahrschienlichkeit monitoren oder doch?? Speichern hier ja schon das Volumen in dem der versetzungsvorshclag gemacht wird. Wäre schon nc8iht dumm hier alles in einem zu machen
//Könnten das auch als überding machen das darunter die akkzeptence dinger gemacht werden
//Problem wie bekommen wir info ob change akzeptiert oder nicht??? Also entweder wir verlagern die Logik hier rein oder K.A
//Muss in jedem fall conencted sein mit dem Accapatnce monitoring
//
//Ablufa:
//
//-> Methoden aufurf ChangeSuggestion o.Ä
//-->Generiert ZufälligenPunkt im kleinem Volumen ->
//-->Cheked gegen Ob der Verschobene Entity Noch in der Box liegt oder außerhalb ->
//--> Wennaußerhalb die ganzen bedingungen anwenden und neuen verschiebungsvektor bestimmen
//--> Und die anderen sachen machen Minimum IMage Konvention + Lennard Jones Cutoff was auch immer das bedeutet
//-> Methode ProposeChange
//-->Ber3echnet ob der verschobene change akzeptiert wurde
//-->Aktuallisiert Chhange Monotoring
//-->Akutallisiert die Vorschlagsgröße eventuell
//
//Die Frage trennen wie die Bewiden Methoden haben wir eine OPber methode
//packen wir die unter dinge in eigene Klassen oder sowas iwiwe Change Monitoring oder sowas oder alssen wir beides offen???
namespace MonteCarlo 
{
class PeriodicBorderConditions
{
private:
    static constexpr double InitialSuggestionVolumeRadius = 1.0;
public:
    auto ProposeDisplacement( std::span<const Vec3D> EntityPositions, size_t EntityIdx, std::mt19937& generator ) const -> Vec3D;
public:
    PeriodicBorderConditions( std::shared_ptr<IVolume> Volume );
    PeriodicBorderConditions(const PeriodicBorderConditions& );
    PeriodicBorderConditions( PeriodicBorderConditions&& ) noexcept = default;
    ~PeriodicBorderConditions() = default;
private:
    std::shared_ptr<IVolume> m_SystemVolume;




    //Volume in dem Das Vorgeschlagen wird -> brauchen initial radius
    std::unique_ptr<IVolume> m_MovementSuggestionVolume;
    //Daran anpassen ob größer ider kleiner machen
    double m_AcceptanceProbability;
};
}
