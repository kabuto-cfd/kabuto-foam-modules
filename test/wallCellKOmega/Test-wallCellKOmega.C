/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026 Kabuto CFD
-------------------------------------------------------------------------------
License
    This file is part of kabuto-foam-modules, add-on libraries for OpenFOAM,
    distributed under the GNU General Public License version 3 or later.

Application
    Test-wallCellKOmega

Description
    Checks the near-wall profile of fv::wallCellKOmega (k+ and nut+ against
    y+, src/wallFunctions/wallCellKOmega): positive, rising through the
    buffer layer, near k+ ~ y+^3 below it, continuous between the points of
    the table, held at its ends, and in constant stress with the velocity
    of a smooth wall. Exits with status 1 on a failure.

\*---------------------------------------------------------------------------*/

#include "wallCellKOmega.H"
#include "wallLaw.H"
#include "IOstreams.H"

using namespace Foam;

namespace
{

label nFailed = 0;

void check(const bool ok, const char* what)
{
    Info<< (ok ? "    ok    " : "    FAIL  ") << what << nl;
    if (!ok) nFailed++;
}

} // End anonymous namespace


int main()
{
    Info<< "the profile of k+ and nut+" << nl;

    scalar k, nut, kOld = 0, nutOld = 0;
    bool positive = true, risesToBuffer = true;
    scalar jump = 0;
    for (scalar yPlus = 1; yPlus < 60; yPlus *= 1.001)
    {
        fv::wallCellKOmega::profile(yPlus, k, nut);
        positive = positive && k > 0 && nut > 0;
        if (kOld > 0)
        {
            risesToBuffer =
                risesToBuffer && nut > nutOld && (yPlus > 30 || k > kOld);
            // A step of 0.1 % in y+ moves neither by more than y+^6 would
            jump = max(jump, max(mag(k/kOld - 1), mag(nut/nutOld - 1)));
        }
        kOld = k;
        nutOld = nut;
    }
    check(positive, "positive from y+ = 1 to 60");
    check(risesToBuffer, "nut+ rises throughout, k+ to y+ = 30");
    check(jump < 0.006, "no jump between the points of the table");

    {
        scalar k1, k2, nut1, nut2;
        fv::wallCellKOmega::profile(1, k1, nut1);
        fv::wallCellKOmega::profile(2, k2, nut2);
        const scalar order = Foam::log(k2/k1)/Foam::log(scalar(2));
        check(order > 2.8 && order < 3.4, "k+ ~ y+^3 below the buffer layer");
    }
    {
        scalar k1, k2, nut1, nut2;
        fv::wallCellKOmega::profile(0.01, k1, nut1);
        fv::wallCellKOmega::profile(1, k2, nut2);
        const bool low = k1 == k2 && nut1 == nut2;
        fv::wallCellKOmega::profile(500, k1, nut1);
        fv::wallCellKOmega::profile(60, k2, nut2);
        check(low && k1 == k2 && nut1 == nut2, "held at the table's ends");
    }

    // The velocity from (1 + nut+) dU+/dy+ = 1, against Spalding's law
    {
        scalar Uplus = 1, worst = 0;
        const scalar f = 1.0005;
        for (scalar yPlus = 1; yPlus < 30; yPlus *= f)
        {
            fv::wallCellKOmega::profile(yPlus*Foam::sqrt(f), k, nut);
            Uplus += yPlus*(f - 1)/(1 + nut);
            worst = max
            (
                worst,
                mag(Uplus/wallLaw::spaldingUPlus(yPlus*f, 0.41, 9.8) - 1)
            );
        }
        Info<< "    U+ at y+ = 30: " << Uplus << ", farthest from Spalding's "
            << "law from 1 to 30: " << 100*worst << " %" << nl;
        check(worst < 0.1, "the velocity it gives is a smooth wall's");
    }

    Info<< nl << (nFailed ? "FAILED" : "passed") << nl;
    return nFailed ? 1 : 0;
}


// ************************************************************************* //
