/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026 Kabuto CFD
-------------------------------------------------------------------------------
License
    This file is part of kabuto-foam-modules, add-on libraries for OpenFOAM.

    It is free software: you can redistribute it and/or modify it under the
    terms of the GNU General Public License as published by the Free Software
    Foundation, either version 3 of the License, or (at your option) any later
    version.

    It is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with it.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "wallCellKOmega.H"
#include "momentumTransportModel.H"
#include "nutkWallFunctionFvPatchScalarField.H"
#include "wallFvPatch.H"
#include "fvMatrix.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(wallCellKOmega, 0);
    addToRunTimeSelectionTable
    (
        fvConstraint,
        wallCellKOmega,
        dictionary
    );

    // kOmegaSST's own k+ and nut+ against y+ in a fully developed channel
    // resolved to y+ ~ 1 (the geometric mean of two, Re_tau 290 and 1200)
    static const label nProfile = 24;
    static const scalar yPlusProfile[nProfile] =
    {
        1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9, 10,
        12, 14, 16, 18, 20, 23, 26, 30, 35, 40, 50, 60
    };
    static const scalar kPlusProfile[nProfile] =
    {
        0.001259, 0.004245, 0.01005, 0.01962, 0.03399, 0.0951, 0.2128,
        0.389, 0.6106, 0.9025, 1.179, 1.391, 1.819, 2.084, 2.302, 2.437,
        2.539, 2.65, 2.715, 2.77, 2.806, 2.812, 2.797, 2.755
    };
    static const scalar nutPlusProfile[nProfile] =
    {
        1.482e-05, 9.531e-05, 0.000357, 0.0009942, 0.002306, 0.01107,
        0.03776, 0.09499, 0.1903, 0.3473, 0.5394, 0.7333, 1.226, 1.737,
        2.307, 2.882, 3.486, 4.425, 5.367, 6.632, 8.205, 9.725, 12.71, 15.56
    };
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fv::wallCellKOmega::readCoeffs(const dictionary& dict)
{
    kName_ = dict.lookupOrDefault<word>("k", "k");
    omegaName_ = dict.lookupOrDefault<word>("omega", "omega");
    yPlusMin_ = dict.lookupOrDefault<scalar>("yPlusMin", 3);
    yPlusMax_ = dict.lookupOrDefault<scalar>("yPlusMax", 30);
}


void Foam::fv::wallCellKOmega::checkNut(const volScalarField& nut) const
{
    forAll(nut.boundaryField(), patchi)
    {
        const fvPatchScalarField& nutp = nut.boundaryField()[patchi];

        if (isA<nutkWallFunctionFvPatchScalarField>(nutp))
        {
            FatalErrorInFunction
                << "patch " << nutp.patch().name() << " has " << nutp.type()
                << " for " << nut.name() << ", which takes the wall cell's k"
                << " for that of a log layer; " << typeName << " holds k at"
                << " its lower near-wall value and the wall shear stress would"
                << " come out too low." << nl
                << "Use nutUSpaldingWallFunction." << exit(FatalError);
        }
    }

    checked_ = true;
}


void Foam::fv::wallCellKOmega::cellValues
(
    labelList& cells,
    scalarField& k,
    scalarField& omega
) const
{
    const momentumTransportModel& mtm =
        mesh().lookupType<momentumTransportModel>();
    if (!checked_)
    {
        checkNut(mtm.nut()());
    }

    const volVectorField& U = mtm.U();
    const volScalarField::Boundary& yb = mtm.yb();

    // Area-weighted sums over the wall faces of each cell
    scalarField sumA(mesh().nCells(), 0);
    scalarField sumUTau2(mesh().nCells(), 0);
    scalarField sumY(mesh().nCells(), 0);
    scalarField sumNu(mesh().nCells(), 0);

    forAll(mesh().boundary(), patchi)
    {
        const fvPatch& patch = mesh().boundary()[patchi];

        if (!isA<wallFvPatch>(patch))
        {
            continue;
        }

        const scalarField nuw(mtm.nu(patchi));
        const scalarField nutw(mtm.nut(patchi));
        const fvPatchVectorField& Uw = U.boundaryField()[patchi];
        const vectorField Uc(Uw.patchInternalField());
        const vectorField nf(patch.nf());
        const scalarField& y = yb[patchi];
        const scalarField& magSf = patch.magSf();
        const labelUList& faceCells = patch.faceCells();

        forAll(faceCells, facei)
        {
            vector dU = Uc[facei] - Uw[facei];
            dU -= nf[facei]*(nf[facei] & dU);

            const label celli = faceCells[facei];
            const scalar A = magSf[facei];

            sumA[celli] += A;
            sumUTau2[celli] +=
                A*(nuw[facei] + nutw[facei])*mag(dU)/max(y[facei], vSmall);
            sumY[celli] += A*y[facei];
            sumNu[celli] += A*nuw[facei];
        }
    }

    DynamicList<label> dCells;
    DynamicList<scalar> dK, dOmega;

    forAll(sumA, celli)
    {
        if (sumA[celli] <= 0)
        {
            continue;
        }

        const scalar uTau2 = sumUTau2[celli]/sumA[celli];
        const scalar y = sumY[celli]/sumA[celli];
        const scalar nu = sumNu[celli]/sumA[celli];
        const scalar yPlus = y*sqrt(uTau2)/nu;

        if (yPlus < yPlusMin_ || yPlus > yPlusMax_)
        {
            continue;
        }

        scalar kPlus, nutPlus;
        profile(yPlus, kPlus, nutPlus);

        dCells.append(celli);
        dK.append(kPlus*uTau2);
        dOmega.append(kPlus/nutPlus*uTau2/nu);
    }

    cells.transfer(dCells);
    k = scalarField(dK);
    omega = scalarField(dOmega);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::wallCellKOmega::wallCellKOmega
(
    const word& name,
    const word& modelType,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    fvConstraint(name, modelType, mesh, dict),
    checked_(false)
{
    readCoeffs(coeffs(dict));
}


// * * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

void Foam::fv::wallCellKOmega::profile
(
    const scalar yPlus,
    scalar& kPlus,
    scalar& nutPlus
)
{
    const scalar yp =
        min(max(yPlus, yPlusProfile[0]), yPlusProfile[nProfile - 1]);

    label i = 0;
    while (i < nProfile - 2 && yPlusProfile[i + 1] < yp)
    {
        i++;
    }

    const scalar w =
        log(yp/yPlusProfile[i])/log(yPlusProfile[i + 1]/yPlusProfile[i]);

    kPlus = kPlusProfile[i]*pow(kPlusProfile[i + 1]/kPlusProfile[i], w);
    nutPlus =
        nutPlusProfile[i]*pow(nutPlusProfile[i + 1]/nutPlusProfile[i], w);
}


Foam::wordList Foam::fv::wallCellKOmega::constrainedFields() const
{
    return wordList({kName_, omegaName_});
}


bool Foam::fv::wallCellKOmega::constrain
(
    fvMatrix<scalar>& eqn,
    const word& fieldName
) const
{
    const bool isK = fieldName == kName_;

    if (!isK && fieldName != omegaName_)
    {
        return false;
    }

    labelList cells;
    scalarField k, omega;
    cellValues(cells, k, omega);

    eqn.setValues(cells, isK ? k : omega);

    return returnReduce(cells.size(), sumOp<label>());
}


bool Foam::fv::wallCellKOmega::read(const dictionary& dict)
{
    if (fvConstraint::read(dict))
    {
        readCoeffs(coeffs(dict));
        return true;
    }
    else
    {
        return false;
    }
}


// ************************************************************************* //
